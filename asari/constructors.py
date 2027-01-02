"""
Classes of MassGrid and CompositeMap.
"""

import os
import io
import csv
import mmap
import contextlib
import multiprocessing as mp
from sys import platform
from functools import partial

import pandas as pd
import numpy as np
from scipy import interpolate
from scipy.ndimage import maximum_filter1d
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist
from scipy.signal import find_peaks
from mass2chem.search import find_mzdiff_pairs_from_masstracks

from .mass_functions import (flatten_tuplelist,
                            landmark_guided_mapping,
                            calculate_selectivity,
                            landmark_guided_gradient_mapping,
                            auto_gradient_step,
                            nn_cluster_by_mz_seeds)
from .chromatograms import (INTENSITY_DATA_TYPE,
                            filter_rt_landmark_pairs,
                            rt_lowess_calibration_debug,
                            rt_lowess_calibration,
                            build_remap_index,
                            add_remapped_sparse_tracks)
from .peaks import (quick_detect_unique_elution_peak,
                    batch_deep_detect_elution_peaks,
                    get_gaussian_peakarea_on_intensity_list)
from .samples import SimpleSample, prefetch_sparse_masstracks

from .utils import bulk_process, fork_process_shared, FORK_SHARED, get_number_of_workers
from .tools.ms2 import rt_cluster_msms
from .tools.file_io import PEAK_HEIGHT_SUFFIX


def nearest_peak_intensity(intensity, rtimes, rt, window=5):
    """
    Height of the MS1 peak nearest to rt on a mass track (precursor intensity of an MS/MS spectrum).

    intensity : intensity array of the mass track, co-indexed with rtimes (sample scans).
    rtimes : retention times of MS1 scans in seconds, ascending.
    rt : retention time of the MS/MS spectrum, in seconds.
    window : seconds on each side of rt to search.

    Returns the intensity of the local maximum closest to rt within the window
    (the window maximum if no local maximum inside it); 0 if no signal.
    """
    lo = int(np.searchsorted(rtimes, rt - window, side='left'))
    hi = min(int(np.searchsorted(rtimes, rt + window, side='right')), len(intensity))
    if hi <= lo:
        return 0
    seg = np.asarray(intensity[lo:hi], dtype=float)
    if seg.max() <= 0:
        return 0
    if len(seg) < 3:
        return float(seg.max())
    inner = np.where((seg[1:-1] > 0) & (seg[1:-1] >= seg[:-2]) & (seg[1:-1] >= seg[2:]))[0] + 1
    if not len(inner):
        return float(seg.max())
    best = inner[np.argmin(np.abs(np.asarray(rtimes[lo:hi])[inner] - rt))]
    return float(seg[best])


def _cluster_track_ms2_worker(item, similarity_function, rt_gap, mz_tolerance, distance_threshold,
                              method='greedy', similarity_threshold=0.7, score='entropy'):
    key, track = item
    if track.get('ms2_spectra'):
        track['ms2_spectra'] = rt_cluster_msms(
            track['ms2_spectra'], similarity_function, rt_gap, mz_tolerance, distance_threshold,
            method=method, similarity_threshold=similarity_threshold, score=score
        )
    return key, track


def _calibrate_samples_RT_batch(batch):
    """
    Worker of CompositeMap.build_composite_tracks: calibrate_sample_RT on samples (by index) in FORK_SHARED,
    in a forked process. Returns per sample the results calibrate_sample_RT sets on the sample
    (rt_cal_dict, reverse_rt_cal_dict, rt_landmarks, is_rt_aligned), its rt_standards_records and printed log.
    """
    cmap, samples, cal_kwargs = FORK_SHARED['cmap'], FORK_SHARED['samples'], FORK_SHARED['cal_kwargs']
    results = []
    for ii in batch:
        SM = samples[ii]
        n_records = len(cmap.rt_standards_records)
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            cmap.calibrate_sample_RT(SM, SM.get_sparse_masstracks(),
                                     calibration_fuction=rt_lowess_calibration, **cal_kwargs)
        results.append({'rt_cal_dict': SM.rt_cal_dict, 'reverse_rt_cal_dict': SM.reverse_rt_cal_dict,
                        'rt_landmarks': SM.rt_landmarks, 'is_rt_aligned': SM.is_rt_aligned,
                        'rt_standards_records': cmap.rt_standards_records[n_records:], 'log': log.getvalue()})
    return results


def _extract_peak_areas_batch(batch):
    """
    Worker of CompositeMap.generate_feature_table: peak areas of all features in samples (by index) in
    FORK_SHARED, as in the serial path (extract_peak_area_sum_sparse for 'sum', else extract_features_per_sample).
    Returns (peak areas, peak heights) per sample; peak heights are None unless parameter peak_height is set.
    """
    cmap, samples, method, features = (FORK_SHARED['cmap'], FORK_SHARED['samples'],
                                       FORK_SHARED['method'], FORK_SHARED['features'])
    results = []
    for ii in batch:
        tracks = samples[ii].get_sparse_masstracks() if method == 'sum' or FORK_SHARED['peak_height'] else None
        if method == 'sum':
            areas = cmap.extract_peak_area_sum_sparse(samples[ii], tracks, features)
        else:
            function = {'auc': cmap.get_peak_area_auc, 'gauss': cmap.get_peak_area_gaussian}[method]
            areas = cmap.extract_features_per_sample(samples[ii], function)
        heights = cmap.extract_peak_height_sparse(samples[ii], tracks, features) if FORK_SHARED['peak_height'] else None
        results.append((areas, heights))
    return results


# data shared with forked workers of _ParallelCompositeAccumulator
_ACCUMULATOR_SHARED = {}


def _accumulate_rows_task(task):
    """
    Worker of _ParallelCompositeAccumulator: add RT remapped sparse mass tracks of one sample, from a staging slot,
    to the rows lo..hi-1 of the shared composite matrix (add_remapped_sparse_tracks).
    """
    slot, desc, lo, hi, n_src = task
    buffer = _ACCUMULATOR_SHARED['slots'][slot]
    a = {name: np.frombuffer(buffer, dtype=np.dtype(dt), count=n, offset=offset)
         for name, (dt, offset, n) in desc.items()}
    i0, i1 = np.searchsorted(a['rows'], [lo, hi])
    if i1 > i0:
        add_remapped_sparse_tracks(_ACCUMULATOR_SHARED['composite'], a['rows'][i0:i1], a['track_ids'][i0:i1],
                                   a['offsets'], a['index'], a['values'], n_src, a['dst'], a['src'])


def _staging_bytes(samples, n_rows, rt_length):
    """
    Bytes of a staging slot of _ParallelCompositeAccumulator: the largest sample's sparse mass tracks
    (bounded by its intermediate file size, or its in-memory arrays), plus rows, track_ids, dst and src.
    A sample that does not fit is added in the main process.
    """
    largest = 0
    for SM in samples:
        stored = getattr(SM, '_stored_mass_tracks', None)
        if isinstance(stored, dict) and 'values' in stored:
            size = stored['offsets'].nbytes + stored['index'].nbytes + stored['values'].nbytes
        else:
            try:
                size = os.path.getsize(SM.data_location)
            except (OSError, TypeError, AttributeError):
                size = 0
        largest = max(largest, size)
    return largest + 16 * n_rows + 16 * rt_length + 1024


class _ParallelCompositeAccumulator:
    """
    Composite mass tracks accumulated by worker processes, each on blocks of rows (MassGrid rows).
    The composite matrix and two staging slots (sample data) are shared memory (anonymous mmap), created before
    the worker processes are forked. Per sample: stage() copies the sample's sparse mass tracks to a free slot,
    launch() starts the row blocks after the previous sample is complete (wait()), so every composite cell
    receives its values in sample order and float32 sums are the same as serial addition.
    The main process prepares the next sample while workers add the current one.
    """
    def __init__(self, shape, dtype, slot_bytes, multicores):
        n_workers = get_number_of_workers(multicores)
        dtype = np.dtype(dtype)
        n = int(shape[0]) * int(shape[1])
        self._composite_buffer = mmap.mmap(-1, max(n * dtype.itemsize, 1))
        self.composite = np.frombuffer(self._composite_buffer, dtype=dtype, count=n).reshape(shape)
        self._slots = [mmap.mmap(-1, max(int(slot_bytes), 1)) for _ in range(2)]
        n_blocks = max(1, min(int(shape[0]), 2 * n_workers))         # more blocks than workers, for balance
        self._bounds = np.linspace(0, shape[0], n_blocks + 1).round().astype(int)
        self._next_slot, self._pending = 0, None
        _ACCUMULATOR_SHARED.update(composite=self.composite, slots=self._slots)
        self._pool = mp.get_context('fork').Pool(n_workers)

    def stage(self, rows, track_ids, tracks, dst, src):
        """Copy a sample to the next slot; returns its layout, or None if it does not fit (add in main process)."""
        arrays = [('rows', np.asarray(rows, dtype=np.int64)), ('track_ids', np.asarray(track_ids, dtype=np.int64)),
                  ('offsets', tracks.offsets), ('index', tracks.index), ('values', tracks.values),
                  ('dst', dst), ('src', src)]
        buffer = self._slots[self._next_slot]
        layout, offset = {}, 0
        for name, a in arrays:
            layout[name] = (a.dtype.str, offset, a.size)
            offset += -(-a.nbytes // 64) * 64
        if offset > len(buffer):
            return None
        for name, a in arrays:
            dt, off, n = layout[name]
            np.frombuffer(buffer, dtype=a.dtype, count=n, offset=off)[:] = a
        slot = self._next_slot
        self._next_slot ^= 1            # the other slot is used by the running sample
        return slot, layout, tracks.rt_length

    def launch(self, staged):
        """Add a staged sample (after wait()), rows in blocks by the worker processes."""
        slot, layout, n_src = staged
        tasks = [(slot, layout, lo, hi, n_src) for lo, hi in zip(self._bounds[:-1], self._bounds[1:])]
        self._pending = self._pool.map_async(_accumulate_rows_task, tasks, chunksize=1)

    def wait(self):
        """Wait until the launched sample is complete."""
        if self._pending is not None:
            pending, self._pending = self._pending, None
            pending.get()

    def close(self):
        try:
            self.wait()
        finally:
            self._pool.close()
            self._pool.join()
            _ACCUMULATOR_SHARED.clear()


def read_rt_standards(infile):
    """
    Read user supplied retention time alignment standards (spike-in compounds or chosen landmark features).
    Table (.tsv or .csv) with columns compound, mz, rtime (seconds) or rtime_min (minutes);
    mz and rtime are expected values, not necessarily measured in the current dataset.
    Returns list of {'compound', 'mz', 'rtime'}, rtime in seconds; rows without valid mz or rtime are skipped.
    """
    df = pd.read_csv(infile, sep=None, engine='python')
    cols = {c.strip().lower(): c for c in df.columns}
    name_col = cols.get('compound') or cols.get('name') or df.columns[0]
    if 'mz' not in cols or not ('rtime' in cols or 'rtime_min' in cols):
        raise ValueError(f"RT standards table needs columns compound, mz, rtime (seconds) or rtime_min: {infile}")
    mz = pd.to_numeric(df[cols['mz']], errors='coerce')
    rtime = pd.to_numeric(df[cols['rtime']], errors='coerce') if 'rtime' in cols \
        else 60 * pd.to_numeric(df[cols['rtime_min']], errors='coerce')
    return [{'compound': str(n), 'mz': float(m), 'rtime': float(r)}
            for n, m, r in zip(df[name_col], mz, rtime) if not (pd.isna(m) or pd.isna(r))]


def find_peaks_in_window(intensity, rtimes, target_rtime, window, min_peak_height):
    """
    All elution peaks on a mass track within target_rtime +/- window (seconds),
    height >= min_peak_height, prominence >= 1/3 of min_peak_height.
    Returns list of {'apex': scan number, 'height', 'rtime'}.
    """
    intensity = np.asarray(intensity, dtype=float)
    rtimes = np.asarray(rtimes, dtype=float)[:len(intensity)]
    peaks, _ = find_peaks(intensity[:len(rtimes)], height=min_peak_height, prominence=min_peak_height / 3)
    return [{'apex': int(p), 'height': float(intensity[p]), 'rtime': float(rtimes[p])}
            for p in peaks if abs(rtimes[p] - target_rtime) <= window]


def consensus_rtime_offset(candidate_deltas, tolerance=3.0):
    """
    Global offset (observed - expected rtime) supported by most standards.
    candidate_deltas: per standard, list of deltas of its candidate peaks.
    Each candidate delta is tried as offset; the one with most standards having a candidate within
    tolerance seconds wins (ties: smaller ``|offset|``), refined as median of those nearest candidates.
    Returns (offset, number of supporting standards); (0.0, 0) without candidates.
    """
    all_deltas = sorted({d for ds in candidate_deltas for d in ds})
    best = (0, 0.0)
    for d0 in all_deltas:
        n = sum(any(abs(d - d0) <= tolerance for d in ds) for ds in candidate_deltas)
        if n > best[0] or (n == best[0] and abs(d0) < abs(best[1])):
            best = (n, d0)
    if not best[0]:
        return 0.0, 0
    nearest = [min(ds, key=lambda d: abs(d - best[1])) for ds in candidate_deltas
               if ds and min(abs(d - best[1]) for d in ds) <= tolerance]
    return float(np.median(nearest)), best[0]


def find_peak_near_rtime(intensity, rtimes, target_rtime, window, min_peak_height):
    """
    Elution peak on a mass track nearest to target_rtime (seconds), within +/- window seconds,
    with height >= min_peak_height (prominence >= 1/3 of min_peak_height).
    Unlike landmark selection, the track may have other peaks.
    Returns {'apex': scan number, 'height', 'rtime'} or None.
    """
    intensity = np.asarray(intensity, dtype=float)
    rtimes = np.asarray(rtimes, dtype=float)[:len(intensity)]
    peaks, props = find_peaks(intensity[:len(rtimes)], height=min_peak_height, prominence=min_peak_height / 3)
    if not len(peaks):
        return None
    delta = np.abs(rtimes[peaks] - target_rtime)
    best = int(np.argmin(delta))
    if delta[best] > window:
        return None
    apex = int(peaks[best])
    return {'apex': apex, 'height': float(intensity[apex]), 'rtime': float(rtimes[apex])}


def tic_cluster_samples(registry, sample_ids, reference_sample_id, outdir,
                        n_bins=150, trim=0.02, level_weight=1.0, distance_cutoff=0.6, max_listed=10):
    """
    Group samples by their total ion chromatograms (TIC), to tell apart sample types such as
    blank controls, QC and study samples, which may align poorly when processed together.

    Each sample's TIC (sample_registry 'tic', per MS1 scan) is averaged in n_bins retention time bins
    over the RT range shared by all samples, with the run start and end trimmed by `trim` (fraction),
    and log10 transformed. The distance between two samples combines TIC shape and level::

        (1 - Pearson r of the profiles) + level_weight * |difference of median log10 TIC|

    so that a 2-fold lower TIC (e.g. blanks) adds 0.3. Samples are clustered by average linkage,
    and the tree is cut at distance_cutoff. The cut is lenient on purpose: groups are meant to
    separate samples that RT alignment cannot handle together (e.g. blanks, a different method),
    not batches of the same sample type. In test datasets, samples of one type merged at <= 0.53,
    a different LC method at 0.70 and blanks at 0.88.
    Groups are numbered by size, 1 the largest.

    Returns
    -------
    {sample name: group number}; empty if fewer than 3 samples have TIC.
    Writes tic_clustering.tsv in the output directory (sample, group, total TIC, median log10 TIC,
    mean correlation to other samples in its group).
    """
    tic_groups = {}
    sids = [sid for sid in sample_ids if registry[sid].get('tic') is not None]
    if len(sids) < 3:
        return tic_groups
    names = [registry[sid]['name'] for sid in sids]
    rtimes = [np.asarray(registry[sid]['list_retention_time'], dtype=float) for sid in sids]
    tics = [np.asarray(registry[sid]['tic'], dtype=float) for sid in sids]
    lo, hi = max(rt.min() for rt in rtimes), min(rt.max() for rt in rtimes)
    lo, hi = lo + trim * (hi - lo), hi - trim * (hi - lo)
    if hi <= lo:
        print("TIC clustering skipped: no shared retention time range.")
        return tic_groups
    edges = np.linspace(lo, hi, n_bins + 1)
    profiles = []
    for rt, tic in zip(rtimes, tics):
        idx = np.digitize(rt, edges) - 1
        ok = (idx >= 0) & (idx < n_bins)
        counts = np.bincount(idx[ok], minlength=n_bins)
        mean = np.bincount(idx[ok], tic[ok], minlength=n_bins) / np.maximum(counts, 1)
        profiles.append(np.log10(mean + 1))
    X = np.array(profiles)
    level = np.median(X, axis=1)                            # median log10 TIC per sample
    D = np.nan_to_num(pdist(X, 'correlation'), nan=1.0) \
        + level_weight * pdist(level[:, None], 'cityblock')  # constant profile: shape distance 1
    labels = fcluster(linkage(D, 'average'), distance_cutoff, 'distance')
    # number groups by size, largest first
    order = sorted(set(labels), key=lambda l: (-np.sum(labels == l), l))
    labels = np.array([order.index(l) + 1 for l in labels])
    tic_groups = dict(zip(names, labels.tolist()))

    C = np.corrcoef(X)
    rows = []
    for ii, name in enumerate(names):
        same = [jj for jj in range(len(names)) if labels[jj] == labels[ii] and jj != ii]
        rows.append((name, labels[ii], tics[ii].sum(), level[ii], np.mean(C[ii, same]) if same else np.nan))
    outfile = os.path.join(outdir, 'tic_clustering.tsv')
    with open(outfile, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['sample', 'tic_group', 'total_tic', 'median_log10_tic', 'mean_corr_in_group'])
        for name, g, total, lev, corr in rows:
            writer.writerow([name, g, f"{total:.4g}", round(lev, 3), '' if np.isnan(corr) else round(corr, 3)])

    n_groups = labels.max()
    sizes = [int(np.sum(labels == g)) for g in range(1, n_groups + 1)]
    print(f"TIC clustering of {len(names)} samples: {n_groups} group(s), sizes {sizes}.")
    ref_name = registry[reference_sample_id]['name'] if reference_sample_id in registry else ''
    for g in range(1, n_groups + 1):
        members = sorted(n for n, l in zip(names, labels) if l == g)
        total = np.median([r[2] for r in rows if r[1] == g])
        med_level = np.median([r[3] for r in rows if r[1] == g])
        listed = ', '.join(members[:max_listed]) + (f', ... ({len(members)} samples)' if len(members) > max_listed else '')
        ref = ' [includes reference sample]' if ref_name in members else ''
        print(f"  group {g}: median total TIC {total:.3g}, median log10 TIC {med_level:.2f}; {listed}{ref}")
    print(f"Written to {outfile}.\n")
    return tic_groups



class MassGrid:
    """
    MassGrid is the concept for m/z correspondence in asari.
    This shares similarity to FeatureMap in OpenMS, but the correspondence
    in asari takes adavantage of high m/z resolution first before feature detection.
    """
    def __init__(self, cmap, experiment):
        """
        Initiating MassGrid by linking to CompositeMap and ext_Experiment instances.

        Parameters
        ----------
        cmap : CompositeMap intance, optional, default: None
            CompositeMap instance.
        experiment : ext_Experiment instance, optional, default: None
            ext_Experiment instance.


        Notes
        -----
        cmap and experiment are currently optional, but cmap appears to be required.
        should refactor this if possible.
        """

        self.experiment = experiment
        self.CMAP = cmap
        self.reference_sample_instance = self.CMAP.reference_sample_instance
        self.max_ref_rtime = self.CMAP.max_ref_rtime
        self.list_sample_names = self.CMAP.list_sample_names
        self._number_of_samples_ = self.CMAP._number_of_samples_

    def build_grid_sample_wise(self):
        """
        Align one sample at a time to reference m/z grid, based on their anchor m/z tracks.
        One of the two methods to build the grid.
        This is better for reliable assembly of small number of samples.

        See also
        --------
        build_grid_by_centroiding
        """
        self._initiate_mass_grid()
        # exclude reference sample by value (sample ids are not list positions when some
        # samples failed extraction); a new list, not modifying experiment.valid_sample_ids
        sample_ids = [sid for sid in self.experiment.valid_sample_ids
                      if sid != self.experiment.reference_sample_id]
        for sid in sample_ids:
            SM = SimpleSample(self.experiment.sample_registry[sid],
                experiment=self.experiment,
                database_mode=self.experiment.database_mode,
                mode=self.experiment.mode)
            self.add_sample(SM)

    def build_grid_by_centroiding(self):
        """
        Assemble mass grid by grouping m/z values to centroids.
        Each centroid can have no more than one mass track per sample.
        One of the two methods to build the grid.
        This is more efficient for large number of samples.

        See also
        --------
        build_grid_sample_wise
        """
        all = []
        intensities = []
        for ii in range(self._number_of_samples_):
            sid = self.experiment.valid_sample_ids[ii]
            for jj in self.experiment.sample_registry[sid]['track_mzs']:
                all.append(
                    (jj[0], jj[1], ii)      # m/z, masstrack_id, sample_index
                )
            intensities.append(self.experiment.sample_registry[sid].get('track_max_intensity'))

        if not any(x is None for x in intensities):      # note `all` is a list here
            # rank of each track by max height within its sample, co-indexed with all
            ranks = []
            for x in intensities:
                r = np.empty(len(x), dtype=int)
                r[np.argsort(-np.asarray(x, dtype=float), kind='stable')] = np.arange(len(x))
                ranks.append(r)
            ranked = [(t[0], t[1], t[2], int(ranks[t[2]][t[1]])) for t in all]
            all_bins = self.bin_track_mzs_gradient(ranked)
        else:
            all.sort()
            all_bins = self.bin_track_mzs(all, self.experiment.reference_sample_id)

        # filled as a numpy array, then one DataFrame (per-cell .iloc assignment is slow)
        grid = np.full((len(all_bins), self._number_of_samples_), None, dtype=object)
        for jj in range(len(all_bins)):
            for (mz, track_id, sample_ii) in all_bins[jj][1]:
                grid[jj, sample_ii] = track_id
        self.MassGrid = pd.DataFrame(grid, columns=self.CMAP.list_sample_names)

        mz_list = [x[0] for x in all_bins]
        self.MassGrid.insert(0, "mz", mz_list)          # add extra col for mz

        # determine anchor and landmark mass tracks
        list_mass_tracks = []
        for ii in range(len(mz_list)):
            list_mass_tracks.append({'id_number': ii, 'mz': mz_list[ii],})
        self.anchor_mz_pairs = find_mzdiff_pairs_from_masstracks(
            list_mass_tracks, mz_tolerance_ppm=self.experiment.parameters['mz_tolerance_ppm']
            )
        self._mz_landmarks_ = flatten_tuplelist(self.anchor_mz_pairs)

        # make sample instances
        self.reference_sample_instance.rt_cal_dict = \
              self.reference_sample_instance.reverse_rt_cal_dict = {}
        self.experiment.all_samples.append(self.reference_sample_instance)
        for sid in self.experiment.valid_sample_ids:
            if sid != self.experiment.reference_sample_id:
                SM = SimpleSample(self.experiment.sample_registry[sid],
                    experiment=self.experiment, database_mode=self.experiment.database_mode,
                    mode=self.experiment.mode
                    )
                self.experiment.all_samples.append(SM)


    def _initiate_mass_grid(self):
        """
        Initiate self.MassGrid as pandas DataFrame.
        The reference sample is used to populate first m/z column.
        This sets 1st instance into self.experiment.all_samples.

        Updates
        -------
        self._mz_landmarks_ :
            landmark m/z values that match to 13C/12C pattern
        self.MassGrid :
            DataFrame with reference sample as first entry
        self.experiment.all_samples :
            adding 1st sample (reference)
        """
        reference_sample = self.reference_sample_instance
        reference_sample.rt_cal_dict = reference_sample.reverse_rt_cal_dict = {}
        ref_list_mass_tracks = reference_sample.list_mass_tracks

        self._mz_landmarks_ = reference_sample._mz_landmarks_
        reference_mzlist = [ x['mz'] for x in ref_list_mass_tracks ]
        # setting up DataFrame for MassGrid
        # not forcing dtype on DataFrame, to avoid unreported errors; convert to int when using MassGrid
        self.MassGrid = pd.DataFrame(
            np.full((len(reference_mzlist), 1+self._number_of_samples_), None),
            columns=['mz'] + self.list_sample_names,
        )
        # Add ref mz as a column to MassGrid; ref mzlist will be dynamic updated in MassGrid["mz"]
        self.MassGrid['mz'] = reference_mzlist
        self.MassGrid[ reference_sample.name ] = [ x['id_number'] for x in ref_list_mass_tracks ]
        # intensity per MassGrid row (max track height in samples added), for gradient m/z mapping
        self._ref_intensities = [float(np.max(x['intensity'])) if 'intensity' in x else 0.0
                                 for x in ref_list_mass_tracks]
        # weak satellite tracks per sample, {sample name: {MassGrid row: [track id_numbers]}}
        self.satellite_tracks = {}
        self.experiment.all_samples.append(reference_sample)


    def add_sample(self, sample):
        """
        This adds a sample to MassGrid, including the m/z alignment of the sample against the
        existing reference m/z values in the MassGrid.

        Parameters
        ----------
        sample : SimpleSample instance
            instance of SimpleSample class.

        Updates
        -------
        self._mz_landmarks_ :
            landmark m/z values that match to 13C/12C patterns
        self.MassGrid :
            DataFrame with reference sample as first entry
        self.experiment.all_samples :
            adding this sample
        """
        print("Adding sample to MassGrid,", sample.name)
        mzlist = [x[0] for x in sample.track_mzs]
        if sample.track_max_intensity is not None and getattr(self, '_ref_intensities', None) is not None:
            # m/z mapping from high to low intensity tracks
            new_reference_mzlist, new_reference_map2, updated_REF_landmarks, _r, self._ref_intensities, satellites = \
                landmark_guided_gradient_mapping(
                    list(self.MassGrid['mz']),
                    self._mz_landmarks_,
                    self._ref_intensities,
                    mzlist,
                    sample._mz_landmarks_,
                    sample.track_max_intensity,
                    std_ppm = self.experiment.parameters['mz_tolerance_ppm'],
                    correction_tolerance_ppm = self.experiment.parameters['correction_tolerance_ppm']
                    )
            if satellites:      # track index in sample.track_mzs is the track id_number
                self.satellite_tracks[sample.name] = {
                    row: [sample.track_mzs[jj][1] for jj in jjs] for row, jjs in satellites.items()}
        else:
            # no track intensities, e.g. older sample registry
            new_reference_mzlist, new_reference_map2, updated_REF_landmarks, _r = \
                landmark_guided_mapping(
                    list(self.MassGrid['mz']),
                    self._mz_landmarks_,
                    mzlist,
                    sample._mz_landmarks_,
                    std_ppm = self.experiment.parameters['mz_tolerance_ppm'],
                    correction_tolerance_ppm = self.experiment.parameters['correction_tolerance_ppm']
                    )

        NewGrid = pd.DataFrame(
            np.full((len(new_reference_mzlist), 1+self._number_of_samples_), None),
            columns=['mz'] + self.list_sample_names,
        )
        NewGrid[ :self.MassGrid.shape[0]] = self.MassGrid   # replicate last grid
        NewGrid['mz'] = new_reference_mzlist                # update ref m/z list
        NewGrid[ sample.name ] = new_reference_map2         # update col of this sample
        self.MassGrid = NewGrid
        self._mz_landmarks_ = updated_REF_landmarks
        sample.mz_calibration_ratio = _r                    # not used now

        self.experiment.all_samples.append(sample)


    def merge_complementary_rows(self, std_ppm=5):
        """
        Merge MassGrid rows within std_ppm of each other if no sample has a track in more than one of them.
        After m/z alignment, the same ion can end up in two close rows (e.g. within 3-4 ppm), with
        some samples mapped to one and other samples to the other, which splits its features.
        Rows are scanned in m/z order and grouped while the next row is within std_ppm of the group's
        m/z and its samples are disjoint from the group's; each group becomes one row, holding the one
        track of each sample. Rows where a sample has tracks in both are kept apart, as the sample itself
        resolved them. Run after the grid is built and before composite mass tracks.

        Updates
        -------
        self.MassGrid : merged rows, re-indexed from 0; m/z as mean of member rows weighted by sample counts.
        self._mz_landmarks_, self.satellite_tracks, self._ref_intensities : re-indexed to merged rows.
        Returns number of rows removed.
        """
        G = self.MassGrid
        samples = [c for c in G.columns if c != 'mz']
        mz = G['mz'].values.astype(float)
        present = G[samples].notna().values
        order = np.argsort(mz, kind='stable')
        groups, group, group_present, group_mz, group_n = [], [], None, 0.0, 0
        for r in order:
            n = present[r].sum()
            if group and (mz[r] - group_mz) < group_mz * std_ppm * 0.000001 and not (group_present & present[r]).any():
                group.append(r)
                group_present = group_present | present[r]
                group_mz = (group_mz * group_n + mz[r] * n) / max(group_n + n, 1)
                group_n += n
            else:
                if group:
                    groups.append(group)
                group, group_present, group_mz, group_n = [r], present[r].copy(), mz[r], n
        if group:
            groups.append(group)
        removed = len(G) - len(groups)
        if not removed:
            return 0

        groups.sort(key=min)                                    # keep original row order, reference rows first
        old_to_new = {r: ii for ii, g in enumerate(groups) for r in g}
        values = G[samples].values
        new_values = np.full((len(groups), len(samples)), None, dtype=object)
        new_mz = np.zeros(len(groups))
        for ii, g in enumerate(groups):
            counts = present[g].sum(axis=1)
            new_mz[ii] = np.average(mz[g], weights=np.maximum(counts, 1))
            for r in g:
                cols = np.flatnonzero(present[r])
                new_values[ii, cols] = values[r, cols]
        NewGrid = pd.DataFrame(new_values, columns=samples)
        NewGrid.insert(0, 'mz', new_mz)
        self.MassGrid = NewGrid
        self._mz_landmarks_ = sorted({old_to_new[r] for r in self._mz_landmarks_})
        if getattr(self, 'satellite_tracks', None):
            self.satellite_tracks = {name: {old_to_new[r]: ids for r, ids in d.items()}
                                     for name, d in self.satellite_tracks.items()}
        if getattr(self, '_ref_intensities', None) is not None:
            merged = [0.0] * len(groups)
            for r, v in enumerate(self._ref_intensities):
                merged[old_to_new[r]] = max(merged[old_to_new[r]], v)
            self._ref_intensities = merged
        print("Merged close MassGrid rows with complementary samples: %d rows removed, %d remain." % (removed, len(groups)))
        return removed

    def bin_track_mzs_gradient(self, tracks, gradient_step=None):
        """
        Bin track m/z values of all samples into MassGrid rows by intensity gradient,
        so that stronger tracks establish the bins and their consensus m/z.

        Tracks are tiered by intensity rank within their own sample (rank // gradient_step).
        Tier 0 tracks are binned by `bin_track_mzs`, consensus m/z as median of the bin.
        Each bin holds at most one track per sample: extra tracks of a sample (farther from the
        bin m/z) are deferred to the next tier. In each following tier, a track joins the nearest
        existing bin within mz_tolerance_ppm where its sample is not present yet (closest track
        first); joining does not change the bin m/z. Tracks that do not join are binned among
        themselves as new bins.

        Parameters
        ----------
        tracks : list of (m/z, masstrack_id, sample_index, rank in sample by track max intensity).
        gradient_step : int, optional, default: None. Number of tracks per sample per tier;
            None for auto_gradient_step of the median number of tracks per sample (20%, within [500, 5000]).

        Returns
        -------
        list of bins as in `bin_track_mzs`: [(consensus m/z, [(m/z, masstrack_id, sample_index), ...]), ...]
        """
        tol = 0.000001 * self.experiment.parameters['mz_tolerance_ppm']
        if not gradient_step:
            counts = np.bincount([t[2] for t in tracks]) if tracks else np.array([0])
            gradient_step = auto_gradient_step(np.median(counts[counts > 0]) if counts.any() else 0)
        n_tiers = max(t[3] for t in tracks) // gradient_step + 1 if tracks else 0
        tiers = [[] for _ in range(n_tiers)]
        for t in tracks:
            tiers[t[3] // gradient_step].append(t[:3])

        bin_mz, bin_members, bin_samples = [], [], []

        def add_new_bins(new_tracks):
            """Bin tracks among themselves; one track per sample per bin, extra tracks returned."""
            if not new_tracks:
                return []
            deferred = []
            for mz, members in self.bin_track_mzs(sorted(new_tracks)):
                closest = {}
                for m in sorted(members, key=lambda x: abs(x[0] - mz)):
                    if m[2] in closest:
                        deferred.append(m)
                    else:
                        closest[m[2]] = m
                bin_mz.append(mz)
                bin_members.append(list(closest.values()))
                bin_samples.append(set(closest))
            return deferred

        def join_bins(new_tracks):
            """Join tracks to nearest existing bins without sample conflict; return the rest."""
            if not bin_mz or not new_tracks:
                return list(new_tracks)
            order = np.argsort(bin_mz)
            sorted_mz = np.asarray(bin_mz)[order]
            candidates = []
            for t in new_tracks:
                k = int(np.searchsorted(sorted_mz, t[0]))
                for i in (k - 1, k):
                    if 0 <= i < len(sorted_mz) and abs(sorted_mz[i] - t[0]) < t[0] * tol:
                        candidates.append((abs(sorted_mz[i] - t[0]), int(order[i]), t))
            candidates.sort(key=lambda x: x[0])
            joined = set()
            for _, b, t in candidates:
                if id(t) in joined or t[2] in bin_samples[b]:
                    continue
                bin_members[b].append(t)
                bin_samples[b].add(t[2])
                joined.add(id(t))
            return [t for t in new_tracks if id(t) not in joined]

        deferred = []
        for tier in tiers:
            remaining = join_bins(tier + deferred)
            deferred = add_new_bins(remaining)
        for _ in range(10):                     # extra tracks of a sample in a bin, until all placed
            if not deferred:
                break
            deferred = add_new_bins(join_bins(deferred))
        for t in deferred:                      # unlikely: as single-track bins
            bin_mz.append(t[0])
            bin_members.append([t])
        return list(zip(bin_mz, bin_members))

    def bin_track_mzs(self, tl, reference_id=None):
        """
        Bin all track m/z values into centroids via clustering, to be used to build massGrid.

        Parameters
        ----------
        tl : list[tuple]
            sorted list of all track m/z values in experiment, [(m/z, track_id, sample_id), ...]
        reference_id: str?
            the sample_id of reference sample. Not used now.

        Returns
        -------
        list of bins:
            [ (mean_mz, [(), (), ...]), (mean_mz, [(), (), ...]), ... ]


        Note
        ----
            Because the range of each bin cannot be larger than mz_tolerance,
            and mass tracks in each sample cannot overlap within mz_tolerance,
            multiple entries from the same sample in same bin will not happen.
            Similar to nearest neighbor (NN) clustering used in initial mass track construction.
        """
        def __get_bin__(bin_data_tuples):
            return (np.median([x[0] for x in bin_data_tuples]), bin_data_tuples)

        tol_ = 0.000001 * self.experiment.parameters['mz_tolerance_ppm']
        bins_of_bins = []
        tmp = [tl[0]]
        for ii in range(1, len(tl)):
            _delta = tl[ii][0] - tl[ii-1][0]
            # bin adjacent tuples if they are within ppm tolerance
            if _delta < tol_ * tl[ii-1][0]:
                tmp.append(tl[ii])
            else:
                bins_of_bins.append(tmp)
                tmp = [tl[ii]]
        bins_of_bins.append(tmp)
        good_bins = []
        for bin_data_tuples in bins_of_bins:
            mz_range = bin_data_tuples[-1][0] - bin_data_tuples[0][0]
            mz_tolerance = bin_data_tuples[0][0] * tol_
            # important: double tol_ range here as mean_mz falls in single tol_
            if mz_range < mz_tolerance * 2:
                good_bins.append( __get_bin__(bin_data_tuples) )

            else:
                good_bins += [__get_bin__(C) for C in nn_cluster_by_mz_seeds(
                    bin_data_tuples, mz_tolerance)]

        return good_bins


    def join(self, M2):
        """
        Placeholder. Future option to join with another MassGrid via a common reference.

        Parameters
        ----------
        M2: MassGrid instance
            the mass grid to be merged with this MassGrid
        """


        pass


class CompositeMap:
    """
    Each experiment is summarized into a CompositeMap (CMAP), as a master feature map.
    The use of CompositeMap also facilitates data visualization and exploration.
    Related concepts:

    i) MassGrid: a matrix for recording correspondence of mass tracks to each sample

    ii) FeatureList: list of feature definitions, i.e. elution peaks defined on composite mass tracks.

    iii) FeatureTable: a matrix for feature intensities per sample.
    """
    def __init__(self, experiment):
        """
        Composite map of mass tracks and features, with pointers to individual samples.

        Parameters
        ----------
        experiment: ext_experiment instance
            the object representing the experiment from which to build the composite map
        """
        self.experiment = experiment
        self._number_of_samples_ = experiment.number_of_samples
        self.list_sample_names = [experiment.sample_registry[ii]['name'] for ii in experiment.valid_sample_ids]

        self.tic_clustering()

        # designated reference sample; all RT is aligned to this sample
        self.reference_sample_instance = self.reference_sample = \
            self.get_reference_sample_instance(experiment.reference_sample_id)
        self.rt_length = self.experiment.number_scans
        self.dict_scan_rtime = self.get_reference_rtimes(self.rt_length)
        self.max_ref_rtime = self.dict_scan_rtime[self.rt_length-1]

        self.MassGrid = None                        # will be pandas DataFrame, = MassGrid.MassGrid
        self.satellite_tracks = {}                  # {sample name: {MassGrid row: [weak satellite track ids]}}
        self.rt_standards_records = []              # user supplied RT standards found per sample, see add_rt_standards
        self.FeatureTable = None
        self.FeatureList = []

        self._mz_landmarks_ = []                    # m/z landmarks as index numbers
        self.good_reference_landmark_peaks = []     # used for RT alignment and m/z calibration to DB
        # self.reference_mzdict = {}
        self.composite_mass_tracks = {}             # following MassGrid indices

    def tic_clustering(self, **kwargs):
        """
        Group samples by their total ion chromatograms (TIC); see tic_cluster_samples.
        Skipped within a sample group of processing by groups (parameters['_sample_group']).
        Updates self.tic_groups, {sample name: group number}; writes tic_clustering.tsv.
        """
        self.tic_groups = {}
        if self.experiment.parameters.get('_sample_group'):
            return self.tic_groups
        self.tic_groups = tic_cluster_samples(
            self.experiment.sample_registry, self.experiment.valid_sample_ids,
            self.experiment.reference_sample_id, self.experiment.parameters['outdir'], **kwargs)
        return self.tic_groups

    def get_sample_track(self, sample_name, list_mass_tracks, row, track_number):
        """
        Mass track of a sample for a MassGrid row: the mapped track (MassGrid cell, track_number),
        with any weak satellite tracks of that row (self.satellite_tracks, from gradient m/z mapping)
        merged in: intensities summed, MS/MS spectra combined. Returns the track dict unchanged
        if there is no satellite. Used for composite mass tracks and feature quantification.
        """
        track = list_mass_tracks[int(track_number)]
        satellites = self.satellite_tracks.get(sample_name, {}).get(row)
        if not satellites:
            return track
        merged = dict(track)
        merged['intensity'] = track['intensity'] + np.sum(
            [list_mass_tracks[int(s)]['intensity'] for s in satellites], axis=0)
        merged['ms2_spectra'] = list(track.get('ms2_spectra', [])) + [
            sp for s in satellites for sp in list_mass_tracks[int(s)].get('ms2_spectra', [])]
        return merged

    def get_reference_sample_instance(self, reference_sample_id):
        """
        Wraps the reference_sample into a SimpleSample instance, so that
        it have same behaivors as other samples.

        Parameters
        ----------
        reference_sample_id: any valid sample_id
            this is used to retrieve the sample from the experiment's sample_registry

        Returns
        -------
        instance of SimpleSample class for the reference_sample.
        """
        SM = SimpleSample(self.experiment.sample_registry[reference_sample_id],
                experiment=self.experiment, database_mode=self.experiment.database_mode,
                mode=self.experiment.mode,
                is_reference=True)
        SM.list_mass_tracks = SM.get_masstracks_and_anchors()
        return SM

    def get_reference_rtimes(self, rt_length):
        """
        Extrapolate retention time on self.reference_sample_instance to max scan number in the experiment.
        This will be used to calculate retention time in the end, as intermediary steps use scan numbers.
        This step of standardization is needed because
        scan numbers may not be consistent between samples, or continuous within samples.

        Parameters
        ----------
        rt_length: int
            this represents the total number of scans

        Returns
        -------
        dictionary of scan number to retetion time in the reference_sample.
        """
        X, Y = self.reference_sample.rt_numbers, self.reference_sample.list_retention_time
        interf = interpolate.interp1d(X, Y, fill_value="extrapolate")
        newX = range(rt_length)
        newY = interf(newX)
        return dict(zip(newX, newY))

    def construct_mass_grid(self):
        """
        Constructing MassGrid for the whole experiment.
        If the sample number is no more than a predefined parameter ('project_sample_number_small', default 10),
        this is considered a small study and a pairwise alignment is performed.
        See `MassGrid.build_grid_sample_wise`, `MassGrid.add_sample`.
        Else, for a larger study, the mass alignment is performed by the same NN clustering method
        that is used in initial mass track construction.
        See `MassGrid.build_grid_by_centroiding`, `MassGrid.bin_track_mzs`.

        Updates
        -------
        self._mz_landmarks_ :
            landmark m/z values that match to 13C/12C patterns
        self.MassGrid :
            DataFrame with reference sample as first entry. Use sample name as column identifiers.


        Note
        ----
            Number of samples dictate workflow:
            build_grid_by_centroiding is fast, but build_grid_sample_wise is used for small studies
            to compensate limited size for statistical distribution.
            All mass tracks are included at this stage, regardless if peaks are detected, because
            peak detection will be an improved process on the composite tracks.
        """
        print("Constructing MassGrid, ...")
        MG = MassGrid( self, self.experiment )
        if self._number_of_samples_ <= self.experiment.parameters['project_sample_number_small']:
            print("Building Grid Sample Wise...")
            MG.build_grid_sample_wise()
        else:
            print("Building Grid by Centroiding...")
            MG.build_grid_by_centroiding()
        if self.experiment.parameters.get('merge_complementary_rows', True):
            MG.merge_complementary_rows(self.experiment.parameters['mz_tolerance_ppm'])

        self.MassGrid = MG.MassGrid
        self._mz_landmarks_ = MG._mz_landmarks_
        self.satellite_tracks = getattr(MG, 'satellite_tracks', {})
        if self.satellite_tracks:
            print("Weak satellite tracks joined to MassGrid rows: %d in %d samples." % (
                sum(len(v) for d in self.satellite_tracks.values() for v in d.values()), len(self.satellite_tracks)))

    def mock_rentention_alignment(self):
        """
        Create empty mapping dictionaries if the RT alignment fails, e.g. for blank or exogenous samples.
        """
        for sample in self.experiment.all_samples[1:]:      # first sample is reference
            sample.rt_cal_dict, sample.reverse_rt_cal_dict = {}, {}

    def build_composite_tracks(self):
        """
        Perform RT calibration then make composite tracks.
        MS2 data are retrieved and attched composite to mass tracks here,
        otherwise requiring loading data likely from disk.

        Updates
        -------
        self.good_reference_landmark_peaks :
            [{'ref_id_num': 99, 'apex': 211, 'height': 999999}, ...]
        self.composite_mass_tracks :
            dict of composite mass tracks in this experiment, by MassGrid row;
            'intensity' of each track is a row (view) of self.composite_intensity.
        self.composite_intensity :
            2D array of composite intensities, rows in MassGrid order, columns as reference scans.
        sample.rt_cal_dict and sample.reverse_rt_cal_dict for all samples.


        Note
        ----
        See calibrate_sample_RT for details in RT alignment.
        """
        print("\nBuilding composite mass tracks and calibrating retention time ...\n")

        cal_min_peak_height = self.experiment.parameters['cal_min_peak_height']
        MIN_PEAK_NUM = self.experiment.parameters['peak_number_rt_calibration']
        NUM_ITERATIONS = self.experiment.parameters['num_lowess_iterations']
        if self.experiment.parameters['max_retention_shift'] is None:
            MAX_RETENTION_SHIFT = np.inf
        else:
            MAX_RETENTION_SHIFT = self.experiment.parameters['max_retention_shift']

        self.good_reference_landmark_peaks = self.set_RT_reference(cal_min_peak_height)
        self.rt_standards_records = []
        if self.experiment.parameters.get('rt_standards'):
            self.good_reference_landmark_peaks = self.add_rt_standards(self.good_reference_landmark_peaks)

        mzDict = dict(self.MassGrid['mz'])
        mzlist = list(self.MassGrid.index)                          # this gets indices as keys, per mass track
        # LCMSMS precursor_features: MS/MS precursors per composite track, (sample, ref scan, MS1 intensity)
        collect_precursors = self.experiment.parameters.get('precursor_features', False)
        precursor_rt_window = self.experiment.parameters.get('precursor_rt_window', 5)
        self.ms2_precursors = {}
        _comp_ms2 = {k: [] for k in mzlist}

        # add to export mz and rtime of good reference landmarks
        if self.experiment.parameters['debug_rtime_align']:
            self.export_reference_sample()
        cal_kwargs = dict(cal_min_peak_height=cal_min_peak_height, MIN_PEAK_NUM=MIN_PEAK_NUM,
                          MAX_RETENTION_SHIFT=MAX_RETENTION_SHIFT, NUM_ITERATIONS=NUM_ITERATIONS)
        # RT calibration of samples in parallel (independent per sample), results applied in sample order below;
        # serial in the loop when debug_rtime_align (plots), or one core
        calibrations = {}
        to_calibrate = [SM for SM in self.experiment.all_samples if not SM.is_reference] \
            if self.experiment.parameters['rt_align_on'] else []
        if len(to_calibrate) > 1 and not self.experiment.parameters['debug_rtime_align'] \
                and get_number_of_workers(self.experiment.parameters['multicores']) > 1:
            results = fork_process_shared(_calibrate_samples_RT_batch,
                                          {'cmap': self, 'samples': to_calibrate, 'cal_kwargs': cal_kwargs},
                                          len(to_calibrate), self.experiment.parameters['multicores'])
            calibrations = {SM.name: r for SM, r in zip(to_calibrate, results)}
        #
        #  do not use bulk_process, too much slower than loading each pickle, which is limited by disk io anyway;
        #  the next sample is loaded in a background thread (prefetch_sparse_masstracks)
        #
        # one 2D array for all composite tracks, rows in MassGrid order; self.rt_length defines max rt number.
        # Accumulated by worker processes on blocks of rows (_ParallelCompositeAccumulator) if multiple cores,
        # samples in order (same float32 sums as serial), else in this process.
        accumulator = None
        multicores = self.experiment.parameters.get('multicores')
        if platform != 'win32' and len(self.experiment.all_samples) > 1 and get_number_of_workers(multicores) > 1:
            accumulator = _ParallelCompositeAccumulator(
                (len(mzlist), self.rt_length), INTENSITY_DATA_TYPE,
                _staging_bytes(self.experiment.all_samples, len(mzlist), self.rt_length), multicores)
            self.composite_intensity = accumulator.composite
        else:
            self.composite_intensity = np.zeros((len(mzlist), self.rt_length), dtype=INTENSITY_DATA_TYPE)
        # (created after the RT calibration pool: no fork while the accumulator's pool threads run)
        try:
            self._accumulate_samples(mzlist, _comp_ms2, calibrations, cal_kwargs, accumulator,
                                     collect_precursors, precursor_rt_window)
        finally:
            if accumulator is not None:
                accumulator.close()

        result = {}
        for row, k in enumerate(mzlist):
            result[k] = { 'id_number': k, 'mz': mzDict[k],
                         'intensity': self.composite_intensity[row],    # MS1 intensity vector, view of row
                         'ms2_spectra': _comp_ms2[k],   # MS2 spectra list
                          }

        self.composite_mass_tracks = result
        self.export_rt_standards_report()

    def _accumulate_samples(self, mzlist, _comp_ms2, calibrations, cal_kwargs, accumulator,
                            collect_precursors, precursor_rt_window):
        """
        Per sample, in order: apply (or run) RT calibration, add RT remapped mass tracks to self.composite_intensity,
        collect MS/MS spectra (and precursors). Part of build_composite_tracks.
        Mass tracks are added by accumulator (worker processes, rows in blocks) if given, else in this process;
        a sample is added after the previous sample is complete, so that sums are the same as serial.
        """
        row_of = {k: row for row, k in enumerate(mzlist)}
        for SM, list_mass_tracks in prefetch_sparse_masstracks(self.experiment.all_samples):
            print("   ", SM.name)

            if SM.is_reference:
                print("\t\tgood_reference_landmark_peaks: ", len(self.good_reference_landmark_peaks))
            else:
                if self.experiment.parameters['rt_align_on']:
                    if SM.name in calibrations:
                        r = calibrations[SM.name]
                        SM.rt_cal_dict, SM.reverse_rt_cal_dict = r['rt_cal_dict'], r['reverse_rt_cal_dict']
                        SM.rt_landmarks, SM.is_rt_aligned = r['rt_landmarks'], r['is_rt_aligned']
                        self.rt_standards_records += r['rt_standards_records']
                        print(r['log'], end='')
                    else:
                        if self.experiment.parameters['debug_rtime_align']:
                            cal_func = rt_lowess_calibration_debug
                        else:
                            cal_func = rt_lowess_calibration
                        self.calibrate_sample_RT(SM, list_mass_tracks, calibration_fuction=cal_func, **cal_kwargs)

            # option to skip sample if not aligned
            if not self.experiment.parameters['drop_unaligned_samples'] or SM.is_rt_aligned:
                _satellites = self.satellite_tracks.get(SM.name, {})
                # RT remap index, once per sample; equivalent to remap_intensity_track per track
                dst, src = build_remap_index(SM.rt_cal_dict, list_mass_tracks.rt_length, self.rt_length)
                # sample track per MassGrid row (positions as mzlist), NaN if none
                _col = self.MassGrid[SM.name].to_numpy(dtype=np.float64, na_value=np.nan)
                mapped = np.flatnonzero(~np.isnan(_col))
                is_satellite = np.zeros(len(mzlist), dtype=bool)
                if _satellites:
                    is_satellite[[row_of[k] for k, v in _satellites.items() if v and k in row_of]] = True
                rows = mapped[~is_satellite[mapped]]
                track_ids = _col[rows].astype(np.int64)
                # rows to visit for MS/MS spectra or satellites, in row order
                has_ms2 = np.fromiter((bool(m['ms2_spectra']) for m in list_mass_tracks.meta), dtype=bool,
                                      count=len(list_mass_tracks.meta))
                visit = mapped[is_satellite[mapped] | has_ms2[_col[mapped].astype(np.int64)]]
                satellite_rows = []
                for row in visit.tolist():
                    k = mzlist[row]
                    ref_index = int(_col[row])
                    if is_satellite[row]:
                        # merged with satellite tracks (get_sample_track), dense, added below
                        _this_track = self.get_sample_track(SM.name, list_mass_tracks, k, ref_index)
                        satellite_rows.append((row, _this_track['intensity']))
                    else:
                        _this_track = list_mass_tracks.meta[ref_index]     # track metadata only
                    if _this_track['ms2_spectra']:
                        for spec in _this_track['ms2_spectra']:
                            spec['sample'] = SM.name
                        _comp_ms2[k] += _this_track['ms2_spectra']
                        if collect_precursors:
                            if 'intensity' not in _this_track:
                                _this_track = list_mass_tracks[ref_index]
                            self.ms2_precursors.setdefault(k, []).extend(
                                self._get_precursors(SM, _this_track, precursor_rt_window))
                staged = accumulator.stage(rows, track_ids, list_mass_tracks, dst, src) \
                    if accumulator is not None and len(rows) else None
                if accumulator is not None:
                    accumulator.wait()                  # previous sample complete
                for row, intensity in satellite_rows:
                    self.composite_intensity[row][dst] += intensity[src].astype(INTENSITY_DATA_TYPE, copy=False)
                if staged is not None:
                    accumulator.launch(staged)
                else:
                    add_remapped_sparse_tracks(self.composite_intensity, rows, track_ids,
                                               list_mass_tracks.offsets, list_mass_tracks.index,
                                               list_mass_tracks.values, list_mass_tracks.rt_length, dst, src)
        if accumulator is not None:
            accumulator.wait()

    @staticmethod
    def _get_precursors(sample, track, window):
        """
        Precursors of MS/MS spectra on a sample mass track, as (sample name, reference scan, MS1 intensity).
        Reference scan is the RT-aligned scan number (sample.rt_cal_dict), MS1 intensity by nearest_peak_intensity.
        """
        rtimes = np.asarray(sample.list_retention_time)
        result = []
        for spec in track['ms2_spectra']:
            scan = int(np.argmin(np.abs(rtimes - spec['rtime'])))
            ref_scan = sample.rt_cal_dict.get(scan, scan) if sample.rt_cal_dict else scan
            result.append((sample.name, int(round(ref_scan)),
                           nearest_peak_intensity(track['intensity'], rtimes, spec['rtime'], window)))
        return result

    def get_precursor_feature_table(self):
        """
        LCMSMS feature table from MS/MS precursors, without elution peak detection (parameters['precursor_features']).

        On each composite mass track, MS/MS precursors (from all samples, RT-aligned) are grouped by RT,
        a new group when the gap exceeds parameters['ms2_rt_gap'] (default 5 seconds); each group is a feature.
        Feature intensity per sample is the height of the MS1 peak nearest to the MS/MS precursor
        (nearest_peak_intensity, within parameters['precursor_rt_window'] seconds):
        the max over the sample's own MS/MS spectra in the group; for samples without MS/MS in the group,
        at the feature RT mapped to the sample (reverse RT calibration).
        Feature rtime is the median aligned RT of precursors, rtime_left_base and rtime_right_base the range.
        peak_area is the sum of sample intensities; cSelectivity, goodness_fitting and snr are not computed (0).
        Features without MS1 signal in any sample are dropped. Feature IDs follow track m/z and RT.

        Updates self.FeatureList, self.FeatureTable.
        """
        rt_gap = self.experiment.parameters.get('ms2_rt_gap', 5)
        window = self.experiment.parameters.get('precursor_rt_window', 5)
        max_scan = self.rt_length - 1
        ref_rt = lambda scan: self.dict_scan_rtime.get(min(max(int(scan), 0), max_scan), self.max_ref_rtime)
        self.FeatureList, group_intensities = [], []
        for k in sorted(self.ms2_precursors, key=lambda x: self.composite_mass_tracks[x]['mz']):
            precursors = sorted(self.ms2_precursors[k], key=lambda x: x[1])
            groups, current = [], [precursors[0]]
            for p in precursors[1:]:
                if ref_rt(p[1]) - ref_rt(current[-1][1]) > rt_gap:
                    groups.append(current)
                    current = [p]
                else:
                    current.append(p)
            groups.append(current)
            for G in groups:
                scans = [p[1] for p in G]
                apex = int(np.median(scans))
                intensities = {}
                for sample_name, _, x in G:
                    intensities[sample_name] = max(intensities.get(sample_name, 0), x)
                self.FeatureList.append({
                    'id_number': 'F' + str(len(self.FeatureList)),
                    'parent_masstrack_id': k,
                    'mz': self.composite_mass_tracks[k]['mz'],
                    'apex': apex, 'left_base': min(scans), 'right_base': max(scans),
                    'rtime': ref_rt(apex), 'rtime_left_base': ref_rt(min(scans)), 'rtime_right_base': ref_rt(max(scans)),
                    'peak_area': 0, 'cSelectivity': 0, 'goodness_fitting': 0, 'snr': 0,
                    'number_ms2_spectra': len(G),
                })
                group_intensities.append(intensities)
        print("\n%d precursor features from %d MS/MS spectra on %d mass tracks." %(
            len(self.FeatureList), sum(len(v) for v in self.ms2_precursors.values()), len(self.ms2_precursors)))

        FeatureTable = pd.DataFrame(self.FeatureList)
        total = np.zeros(len(self.FeatureList))
        for SM in self.experiment.all_samples:
            if self.experiment.parameters['drop_unaligned_samples'] and not SM.is_rt_aligned:
                continue
            list_mass_tracks = SM.get_masstracks_and_anchors()
            rtimes = np.asarray(SM.list_retention_time)
            fList = []
            for F, intensities in zip(self.FeatureList, group_intensities):
                if SM.name in intensities:
                    fList.append(intensities[SM.name])
                    continue
                track_number = self.MassGrid[SM.name][F['parent_masstrack_id']]
                if pd.isna(track_number):
                    fList.append(0)
                    continue
                scan = SM.reverse_rt_cal_dict.get(F['apex'], F['apex']) if SM.reverse_rt_cal_dict else F['apex']
                scan = min(max(int(round(scan)), 0), len(rtimes) - 1)
                fList.append(nearest_peak_intensity(
                    self.get_sample_track(SM.name, list_mass_tracks, F['parent_masstrack_id'], track_number)['intensity'],
                    rtimes, rtimes[scan], window))
            FeatureTable[SM.name] = fList
            total += np.array(fList, dtype=float)
        FeatureTable['peak_area'] = total.round()
        keep = total > 0            # drop features without MS1 signal in any sample
        if (~keep).sum():
            print("Dropped %d precursor features without MS1 signal." %(~keep).sum())
        self.FeatureTable = FeatureTable[keep].reset_index(drop=True)
        self.FeatureList = [F for F, k in zip(self.FeatureList, keep) if k]

    def cluster_ms2_spectra(self,
                            similarity_function=None,
                            rt_gap=5,
                            mz_tolerance=0.01,
                            distance_threshold=0.8,
                            method='greedy',
                            similarity_threshold=0.7,
                            score='entropy'):
        """
        Cluster all MS/MS spectra on each mass track,
        replace track['ms2_spectra'] by cluster results (extended representative spectrum).

        similarity_function : default None uses built-in score.
        rt_gap : used to divide clusters on retention time.
        mz_tolerance : m/z tolerance used in MS/MS similarity calculation.
        distance_threshold : for method 'hcl'.
        method : 'greedy' (consensus) or 'hcl'.
        similarity_threshold, score : for method 'greedy'.
        """
        print("\nClustering MS/MS spectra per mass track (%s) ...\n" %method)
        worker = partial(_cluster_track_ms2_worker,
                         similarity_function=similarity_function,
                         rt_gap=rt_gap,
                         mz_tolerance=mz_tolerance,
                         distance_threshold=distance_threshold,
                         method=method,
                         similarity_threshold=similarity_threshold,
                         score=score)
        # only MS/MS spectra are sent to workers; intensities stay in self.composite_intensity
        results = bulk_process(worker, [(k, {'ms2_spectra': t['ms2_spectra']})
                                        for k, t in self.composite_mass_tracks.items() if t.get('ms2_spectra')])
        for k, t in results:
            self.composite_mass_tracks[k]['ms2_spectra'] = t['ms2_spectra']


    def add_rt_standards(self, good_reference_landmark_peaks):
        """
        Add user supplied RT alignment standards (parameters['rt_standards'], see read_rt_standards)
        to the landmark peaks of the reference sample. They are used in RT alignment the same way
        as the landmark peaks selected by asari.

        Each standard is located on the MassGrid row nearest to its m/z (within mz_tolerance_ppm).
        Candidate peaks on the reference sample track are those within rt_standards_window (seconds)
        of the expected rtime, height >= min_peak_height; the track may have several peaks.
        Expected rtimes may come from another run, so a global offset (observed - expected) is taken
        as the one agreed by most standards (consensus_rtime_offset), and each standard takes the
        candidate nearest to expected rtime + offset. Standards without candidates are skipped;
        a standard replaces an asari landmark on the same row.

        Returns updated good_reference_landmark_peaks; standards have 'rt_standard' (compound name).
        """
        params = self.experiment.parameters
        standards = read_rt_standards(params['rt_standards'])
        window = params.get('rt_standards_window', 30)
        min_height = params['min_peak_height']
        ppm = params['mz_tolerance_ppm']
        ref = self.reference_sample
        rtimes = ref.list_retention_time
        mz = self.MassGrid['mz'].values.astype(float)
        order = np.argsort(mz)
        sorted_mz = mz[order]

        # candidate peaks per standard: on the MassGrid row nearest to its m/z, within window of expected rtime
        candidates = {}
        for std in standards:
            k = int(np.searchsorted(sorted_mz, std['mz']))
            near = [i for i in (k - 1, k) if 0 <= i < len(sorted_mz)]
            if not near:
                continue
            i = min(near, key=lambda i: abs(sorted_mz[i] - std['mz']))
            if abs(sorted_mz[i] - std['mz']) > std['mz'] * ppm * 0.000001:
                continue
            row = int(order[i])
            track_id = self.MassGrid[ref.name][row]
            if pd.isna(track_id):
                continue
            peaks = find_peaks_in_window(ref.list_mass_tracks[int(track_id)]['intensity'], rtimes,
                                         std['rtime'], window, min_height)
            for peak in peaks:
                peak.update({'ref_id_num': row, 'rt_standard': std['compound']})
            if peaks:
                candidates[std['compound']] = peaks
        # expected rtimes may come from another run: global offset agreed by most standards,
        # then each standard takes the candidate peak nearest to expected rtime + offset
        offset, n_support = consensus_rtime_offset(
            [[p['rtime'] - s['rtime'] for p in candidates.get(s['compound'], [])] for s in standards])
        found = {}
        for std in standards:
            if std['compound'] in candidates:
                found[std['compound']] = min(candidates[std['compound']],
                                             key=lambda p: abs(p['rtime'] - std['rtime'] - offset))

        for std in standards:
            peak = found.get(std['compound'])
            self.rt_standards_records.append({
                'compound': std['compound'], 'mz': std['mz'], 'expected_rtime': std['rtime'],
                'sample': ref.name, 'is_reference': True, 'found': bool(peak),
                'rtime': peak['rtime'] if peak else None, 'height': peak['height'] if peak else None,
                'massgrid_row': peak['ref_id_num'] if peak else None})
        std_rows = {p['ref_id_num'] for p in found.values()}
        kept = [p for p in good_reference_landmark_peaks if p['ref_id_num'] not in std_rows]
        print(f"RT standards: {len(found)} of {len(standards)} found in reference sample {ref.name} "
              f"(offset to expected rtime {offset:.1f} s, agreed by {n_support}); "
              f"{len(good_reference_landmark_peaks) - len(kept)} asari landmarks replaced on the same rows.")
        result = kept + list(found.values())
        self.reference_sample.rt_landmarks = [p['apex'] for p in result]
        return result

    def export_rt_standards_report(self):
        """Write rt_standards_report.tsv: each RT standard in each sample, found or not, observed rtime and height."""
        if not getattr(self, 'rt_standards_records', None):
            return
        outfile = os.path.join(self.experiment.parameters['outdir'], 'rt_standards_report.tsv')
        df = pd.DataFrame(self.rt_standards_records)
        df['delta_expected'] = (df['rtime'] - df['expected_rtime']).round(2)
        df.to_csv(outfile, sep='\t', index=False)
        per_sample = df[~df['is_reference']].groupby('sample')['found'].sum()
        if len(per_sample):
            print(f"RT standards found per sample: median {per_sample.median():.0f}, "
                  f"min {per_sample.min()} ({per_sample.idxmin()}); report in {outfile}.")


    def calibrate_sample_RT(self,
                            sample,
                            list_mass_tracks,
                            calibration_fuction=rt_lowess_calibration,
                            cal_min_peak_height=100000,
                            MIN_PEAK_NUM=15,
                            MAX_RETENTION_SHIFT=np.inf,
                            NUM_ITERATIONS=3):
        """
        Calibrate/align retention time per sample.

        Parameters
        ----------
        sample : SimpleSample instance
            instance of SimpleSample class
        list_mass_tracks : list
            list of mass tracks in sample.
            This may not be kept in memeory with the sample instance, thus require retrieval.
        calibration_fuction : function, optional, default: rt_lowess_calibration
            RT calibration fuction to use, default to rt_lowess_calibration.
        cal_min_peak_height : float, optional, default: 100000
            minimal height required for a peak to be used for calibration.
            Only high-quality peaks unique in each mass track are used for calibration.
        MIN_PEAK_NUM : int, optional, default: 15
            minimal number of peaks required for calibration. Abort if not met.

        Updates
        -------
        sample.rt_cal_dict :
            dictionary converting scan number in sample_rt_numbers to
            calibrated integer values in self.reference_sample.
            Range matched. Only changed numbers are kept for efficiency.
        sample.reverse_rt_cal_dict :
            dictionary from ref RT scan numbers to sample RT scan numbers.
            Range matched. Only changed numbers are kept for efficiency.
        sample.rt_landmarks :
            list of apex scan numbers for the peaks used in RT calibration.

        Note
        ----
            This is based on a set of unambiguous peaks: quich peak detection on anchor mass trakcs,
            and peaks that are unique to each track are used for RT alignment.
            Only numbers different btw two samples are kept in the dictionaries for computing efficiency.
            When calibration_fuction fails, e.g. inf on lowess_predicted,
            it is assumed that this sample is not amendable to computational alignment,
            and the sample will be attached later without adjusting retention time.
            It will be good to have good_landmark_peaks to cover RT range evenly in the future.
            Using user-supplied internal standards will be an important option.
        """

        candidate_landmarks = [self.MassGrid[sample.name].values[
                                p['ref_id_num']] for p in
                                self.good_reference_landmark_peaks] # contains NaN
        good_landmark_peaks, selected_reference_landmark_peaks = [], []
        ref_rtimes = self.reference_sample.list_retention_time
        for jj in range(len(self.good_reference_landmark_peaks)):
            ii = candidate_landmarks[jj]
            ref_peak = self.good_reference_landmark_peaks[jj]
            if 'rt_standard' in ref_peak:
                # user supplied standard: peak nearest to the reference apex, other peaks allowed
                Upeak = None
                if not pd.isna(ii):
                    ii = int(ii)
                    Upeak = find_peak_near_rtime(list_mass_tracks[ii]['intensity'], sample.list_retention_time,
                                ref_rtimes[ref_peak['apex']], self.experiment.parameters.get('rt_standards_window', 30),
                                self.experiment.parameters['min_peak_height'])
                self.rt_standards_records.append({
                    'compound': ref_peak['rt_standard'], 'sample': sample.name, 'is_reference': False,
                    'found': bool(Upeak), 'rtime': Upeak['rtime'] if Upeak else None,
                    'height': Upeak['height'] if Upeak else None, 'massgrid_row': ref_peak['ref_id_num']})
            elif not pd.isna(ii):
                ii = int(ii)
                this_mass_track = list_mass_tracks[ii]
                Upeak = quick_detect_unique_elution_peak(this_mass_track['intensity'],
                            min_peak_height=cal_min_peak_height,
                            min_fwhm=3, min_prominence_threshold_ratio=0.2)
            else:
                Upeak = None
            if Upeak:
                scan_no_delta = Upeak['apex'] - ref_peak['apex']
                if abs(scan_no_delta) < MAX_RETENTION_SHIFT:
                    Upeak.update({'ref_id_num': ii})
                    good_landmark_peaks.append(Upeak)
                    selected_reference_landmark_peaks.append(ref_peak)

        # drop landmark pairs inconsistent with the sample's overall RT shift (wrong peak pairs)
        keep = filter_rt_landmark_pairs([sample.list_retention_time[p['apex']] for p in good_landmark_peaks],
                                        [ref_rtimes[p['apex']] for p in selected_reference_landmark_peaks])
        if len(keep) < len(good_landmark_peaks):
            good_landmark_peaks = [good_landmark_peaks[ii] for ii in keep]
            selected_reference_landmark_peaks = [selected_reference_landmark_peaks[ii] for ii in keep]
        _NN = len(good_landmark_peaks)
        print("\tgood_landmark_peaks: ", _NN)

        sample.rt_landmarks = [p['apex'] for p in good_landmark_peaks]
        # only do RT calibration if MIN_PEAK_NUM is met.
        if _NN >  MIN_PEAK_NUM:
            try:
                sample.rt_cal_dict, sample.reverse_rt_cal_dict = calibration_fuction(
                                        good_landmark_peaks, selected_reference_landmark_peaks,
                                        sample.rt_numbers, self.reference_sample.rt_numbers, NUM_ITERATIONS, sample.name,
                                        self.experiment.parameters['outdir'])
                sample.is_rt_aligned = True
            except OverflowError:
                pass

        if not sample.is_rt_aligned:
                sample.rt_cal_dict, sample.reverse_rt_cal_dict =  {}, {}
                print("    ~warning~ Failure in retention time alignment (%d); %s."
                                            %( _NN, sample.name))

    def set_RT_reference(self, cal_peak_intensity_threshold=100000):
        """
        Start with the referecne samples, usually set for a sample of most landmark mass tracks.
        Do a quick peak detection for good peaks; use high selectivity m/z to avoid ambiguity
        in peak definitions.

        Parameters
        ----------
        cal_peak_intensity_threshold: float, optional, default: 100000
            a peak must have an intensity above this value to be used as an RT_reference

        Returns
        -------
        good_reference_landmark_peaks: [{'ref_id_num': 99, 'apex': 211, 'height': 999999}, ...]

        Note
        ----
        Some members in good_reference_landmark_peaks may have the same RT apex.
        But the redundant numbers should be handled by rt_lowess_calibration, in which .frac is
        more important for stability.
        """
        selectivities = calculate_selectivity(self.MassGrid['mz'][self._mz_landmarks_], self.experiment.parameters['mz_tolerance_ppm'])
        good_reference_landmark_peaks = []
        ref_list_mass_tracks = self.reference_sample.list_mass_tracks

        for ii, mz_landmark in enumerate(self._mz_landmarks_):
            if selectivities[ii] > 0.99:
                ref_ii = self.MassGrid[self.reference_sample.name][mz_landmark]
                if ref_ii and not pd.isna(ref_ii):
                    this_mass_track = ref_list_mass_tracks[int(ref_ii)]
                    Upeak = quick_detect_unique_elution_peak(this_mass_track['intensity'],
                                min_peak_height=cal_peak_intensity_threshold,
                                min_fwhm=3, min_prominence_threshold_ratio=0.2)
                    if Upeak:
                        Upeak.update({'ref_id_num': self._mz_landmarks_[ii]}) # as in MassGrid index
                        good_reference_landmark_peaks.append(Upeak)

        self.reference_sample.rt_landmarks = [p['apex'] for p in good_reference_landmark_peaks]

        return good_reference_landmark_peaks


    def global_peak_detection(self):
        """
        Detects elution peaks on composite mass tracks, resulting to a list of features.
        Using peaks.batch_deep_detect_elution_peaks for parallel processing.

        Updates
        -------
        self.FeatureList :
            a list of JSON peaks
        self.FeatureTable :
            a pandas dataframe for features across all samples.


        Note
        ----
            Because the composite mass tracks ar summarized on all samples,
            the resulting elution peaks are really features at the experiment level.
            Peak area and height are cumulated from all samples,
            not average because some peaks are in only few samples.
        """
        print("\nPeak detection on %d composite mass tracks, ...\n" %len(self.composite_mass_tracks))

        self.FeatureList = batch_deep_detect_elution_peaks(
            self.composite_mass_tracks.values(),
            self.experiment.number_scans,
            self.experiment.parameters
        )
        for ii, peak in enumerate(self.FeatureList):
            peak['id_number'] = 'F'+str(ii)
            # convert scan numbers to rtime
            try:
                peak['rtime'] = self.dict_scan_rtime[peak['apex']]
            except KeyError:
                peak['rtime'] = self.max_ref_rtime                # imputed value set at max rtime
                print("Feature rtime out of bound - ", peak['id_number'], peak['apex'])
            try:
                peak['rtime_left_base'], peak['rtime_right_base'] = self.dict_scan_rtime[peak['left_base']], self.dict_scan_rtime[peak['right_base']]
            except KeyError:
                print("Feature rtime out of bound on", peak['id_number'], (peak['apex'], peak['left_base'], peak['right_base']))

        self.generate_feature_table()
        if self.experiment.parameters.get('merge_split_features', True):
            self.merge_split_features()

    def merge_split_features(self, min_intensity=1):
        """
        Merge features of one compound split over two close MassGrid rows.
        Different samples can map the mass track of the same compound to two rows within
        mz_tolerance_ppm (see MassGrid.merge_complementary_rows), giving two features with
        complementary sample presence. Features are merged if they are on different rows within
        mz_tolerance_ppm, each apex is within the other's peak boundaries, and no sample has
        intensity > min_intensity in both. Features with real signal in the same sample are kept
        apart, as distinct ions.

        The feature of largest composite peak_area is kept, with its m/z, RT and peak shape metrics;
        sample intensities are summed (filling in missing values), peak_area is summed.
        Peak heights, if present, are the larger value per sample, as the features have no signal in the same sample.
        Merged groups stay complementary, so more than two features can be merged.

        Updates
        -------
        self.FeatureTable, self.FeatureList : merged features removed. Returns number of features removed.
        """
        T = self.FeatureTable
        if T is None or len(T) < 2:
            return 0
        samples = [c for c in T.columns if c in set(self.list_sample_names)]
        ppm = self.experiment.parameters['mz_tolerance_ppm']
        values = T[samples].fillna(0).values.astype(float)
        present = values > min_intensity
        mz, rtime = T['mz'].values.astype(float), T['rtime'].values.astype(float)
        left, right = T['rtime_left_base'].values.astype(float), T['rtime_right_base'].values.astype(float)
        track = T['parent_masstrack_id'].values
        area = T['peak_area'].values.astype(float)
        by_mz = np.argsort(mz, kind='stable')
        sorted_mz = mz[by_mz]

        removed, merged_into = set(), {}
        for ii in np.argsort(-area, kind='stable'):         # keepers by composite peak area
            if ii in removed:
                continue
            group_present = present[ii].copy()
            lo = np.searchsorted(sorted_mz, mz[ii] * (1 - ppm * 0.000001), side='right')
            hi = np.searchsorted(sorted_mz, mz[ii] * (1 + ppm * 0.000001), side='left')
            candidates = sorted((jj for jj in by_mz[lo:hi] if jj != ii and jj not in removed
                                 and track[jj] != track[ii]
                                 and left[jj] <= rtime[ii] <= right[jj] and left[ii] <= rtime[jj] <= right[ii]),
                                key=lambda jj: -area[jj])
            for jj in candidates:
                if not (group_present & present[jj]).any():
                    group_present |= present[jj]
                    removed.add(jj)
                    merged_into[jj] = ii
        if not removed:
            return 0
        height_columns = [c + PEAK_HEIGHT_SUFFIX for c in samples if c + PEAK_HEIGHT_SUFFIX in T.columns]
        heights = T[height_columns].values.astype(float)
        for jj, ii in merged_into.items():
            values[ii] += values[jj]
            area[ii] += area[jj]
            heights[ii] = np.maximum(heights[ii], heights[jj])
        keep = np.array([ii not in removed for ii in range(len(T))])
        T = T.copy()
        T[samples] = values
        T['peak_area'] = area
        if height_columns:
            T[height_columns] = heights
        self.FeatureTable = T[keep].reset_index(drop=True)
        kept_ids = set(self.FeatureTable['id_number'])
        new_area = dict(zip(self.FeatureTable['id_number'], self.FeatureTable['peak_area']))
        self.FeatureList = [dict(F, peak_area=new_area[F['id_number']])
                            for F in self.FeatureList if F['id_number'] in kept_ids]
        print("Merged features split over close MassGrid rows: %d features removed, %d remain." % (
            len(removed), len(self.FeatureTable)))
        return len(removed)


    def get_peak_area_sum(self, track_intensity, left_base, right_base):
        """
        Option to calculate peak area by sum of the intensity values on the track
        within the peak boundaries.

        Parameters
        ----------
        track_intensity : np.array[dtype=INTENSITY_DATA_TYPE]
            np.array, i.e. mass_track['intensity']
        left_base : int
            index for peak left base
        right_base : int
            index for peak right base

        Returns
        -------
        Integer of peak area value
        """
        if isinstance(left_base, float):
            left_base = int(left_base)
        if isinstance(right_base, float):
            right_base = int(right_base)
        return track_intensity[left_base: right_base+1].sum()


    def get_peak_area_auc(self, track_intensity, left_base, right_base):
        """
        Option to calculate peak area as area under the curve.
        This is approximated by a maximum filter to cover potential gaps.

        Parameters
        ----------
        track_intensity : np.array[dtype=INTENSITY_DATA_TYPE]
            np.array, i.e. mass_track['intensity']
        left_base : int
            index for peak left base
        right_base : int
            index for peak right base

        Returns
        -------
        Integer of peak area value

        """
        return int(maximum_filter1d(track_intensity[left_base: right_base+1], size=2, mode='constant').sum())


    def get_peak_area_gaussian(self, track_intensity, left_base, right_base):
        """
        Option to calculate peak area by fitting the data to a gaussian model.
        This is

        Parameters
        ----------
        track_intensity : np.array[dtype=INTENSITY_DATA_TYPE]
            np.array, i.e. mass_track['intensity']
        left_base : int
            index for peak left base
        right_base : int
            index for peak right base

        Returns
        -------
        peak area, Integer value as gaussian integral.
        """
        return int(get_gaussian_peakarea_on_intensity_list(track_intensity, left_base, right_base))


    def get_DIMS_feature_table(self):
        """
        Mock DIMS feature as max intensity per mass track.
        """

        self.FeatureList = []
        for ii in self.MassGrid.index:
            self.FeatureList.append({
                'id_number': 'F'+str(ii),
                'parent_masstrack_id': ii,
                'mz': self.MassGrid['mz'][ii],
                'intensity': 0,
                'apex': 0,
                'left_base': 0,
                'right_base': 0,
                'rtime': 0,
                'rtime_left_base': 0,
                'rtime_right_base': 0,
                'peak_area': 0,
                'cSelectivity': 0,
                'goodness_fitting': 0,
                'snr': 0,
            })

        FeatureTable = pd.DataFrame(self.FeatureList)
        for sample in self.experiment.all_samples:
            ## if not self.experiment.parameters['drop_unaligned_samples'] or SM.is_rt_aligned:
            fList = []
            list_mass_tracks = sample.get_masstracks_and_anchors()
            for peak in self.FeatureList:
                track_number = self.MassGrid[sample.name][peak['parent_masstrack_id']]
                if not pd.isna(track_number):
                    mass_track = self.get_sample_track(sample.name, list_mass_tracks,
                                                       peak['parent_masstrack_id'], track_number)
                    # left_base = None
                    # right_base = None
                    peak_area = max(mass_track['intensity'])
                else:
                    peak_area = 0
                fList.append( peak_area )
            FeatureTable[sample.name] = fList
        # print("\nFeature Table: ", FeatureTable.shape)
        self.FeatureTable = FeatureTable


    def generate_feature_table(self):
        """
        Initiate and populate self.FeatureTable, each sample per column in dataframe.
        With parameter peak_height, one more column per sample, sample name + PEAK_HEIGHT_SUFFIX, follows
        all sample columns (see extract_peak_height_sparse). Peak areas are the same with or without it.
        """
        peak_area_methods = {
            'auc': self.get_peak_area_auc,
            'sum': self.get_peak_area_sum,
            'gauss': self.get_peak_area_gaussian,
        }
        peak_area_function = peak_area_methods[self.experiment.parameters['peak_area']]

        FeatureTable = pd.DataFrame(self.FeatureList)
        samples = [SM for SM in self.experiment.all_samples
                   if not self.experiment.parameters['drop_unaligned_samples'] or SM.is_rt_aligned]
        method = self.experiment.parameters['peak_area']
        peak_height = bool(self.experiment.parameters.get('peak_height'))
        features = self.get_feature_index_arrays() if method == 'sum' or peak_height else None
        heights = {}
        multicores = self.experiment.parameters.get('multicores')
        if len(samples) > 1 and get_number_of_workers(multicores) > 1:
            # samples in parallel (forked workers load their samples), columns in sample order
            results = fork_process_shared(_extract_peak_areas_batch,
                                          {'cmap': self, 'samples': samples, 'method': method, 'features': features,
                                           'peak_height': peak_height},
                                          len(samples), multicores)
            for SM, (areas, sample_heights) in zip(samples, results):
                FeatureTable[SM.name] = areas
                heights[SM.name] = sample_heights
        elif method == 'sum':
            # from sparse mass tracks, next sample loaded in a background thread
            for SM, tracks in prefetch_sparse_masstracks(samples):
                FeatureTable[SM.name] = self.extract_peak_area_sum_sparse(SM, tracks, features)
                if peak_height:
                    heights[SM.name] = self.extract_peak_height_sparse(SM, tracks, features)
        else:
            for SM in samples:
                FeatureTable[SM.name] = self.extract_features_per_sample(SM, peak_area_function)
                if peak_height:
                    heights[SM.name] = self.extract_peak_height_sparse(SM, None, features)
        if peak_height:
            height_columns = {name + PEAK_HEIGHT_SUFFIX: values for name, values in heights.items()}
            clash = set(height_columns) & set(FeatureTable.columns)
            if clash:
                raise ValueError(f"Sample names conflict with peak height columns: {sorted(clash)}")
            FeatureTable = pd.concat([FeatureTable, pd.DataFrame(height_columns, index=FeatureTable.index)], axis=1)
        # print("\nFeature Table: ", FeatureTable.shape)
        self.FeatureTable = FeatureTable

    def get_feature_index_arrays(self):
        """
        Per-feature arrays of self.FeatureList for vectorized peak area extraction, same for all samples:
        parents (parent_masstrack_id), rows (positions in MassGrid),
        unique_bases (left and right bases, unique values as list) and base_index (n x 2, into unique_bases).
        """
        parents = [peak['parent_masstrack_id'] for peak in self.FeatureList]
        rows = self.MassGrid.index.get_indexer(parents)
        if (rows < 0).any():
            raise KeyError("Feature parent_masstrack_id not in MassGrid.")
        bases = np.array([(peak['left_base'], peak['right_base']) for peak in self.FeatureList]).reshape(-1, 2)
        unique_bases, base_index = np.unique(bases.ravel(), return_inverse=True)
        return {'parents': parents, 'rows': rows,
                'unique_bases': unique_bases.tolist(), 'base_index': base_index.reshape(-1, 2)}

    def extract_peak_area_sum_sparse(self, sample, tracks=None, features=None):
        """
        Peak areas as sum of intensity (get_peak_area_sum) for all features in a sample,
        computed on sparse mass tracks without decoding to dense arrays.
        Same as extract_features_per_sample(sample, self.get_peak_area_sum), except that the sums are
        accumulated in float64 instead of float32, a difference within float32 rounding (relative ~1e-7).

        Parameters
        ----------
        sample : SimpleSample instance
            instance of SimpleSample class.
        tracks : SparseMassTracks, optional
            mass tracks of the sample, default sample.get_sparse_masstracks().
        features : dict, optional
            from get_feature_index_arrays, computed if not given.

        Returns
        -------
        np.array of peak area values (float64), co-indexed with self.FeatureList.
        """
        areas = np.zeros(len(self.FeatureList))
        if not len(areas):
            return areas
        if tracks is None:
            tracks = sample.get_sparse_masstracks()
        feature_ids, pos, seg_starts, _ = self._get_sparse_peak_segments(sample, tracks, features)
        if feature_ids.size:
            sums = np.add.reduceat(tracks.values[pos].astype(np.float64), seg_starts)
            areas += np.bincount(feature_ids, weights=sums, minlength=len(areas))
        return areas

    def extract_peak_height_sparse(self, sample, tracks=None, features=None):
        """
        Peak heights for all features in a sample: intensity at the apex scan, i.e. the scan of highest intensity
        in this sample within the feature's RT range (left_base to right_base, mapped to the sample's scans),
        on the sample's mass track. The range is the same as for peak area. The apex is found per sample, and can
        differ from the feature's apex on the composite mass track. No smoothing or baseline subtraction.
        0 if the sample has no mass track for the feature, or no signal in the range (no gap filling).
        If weak satellite tracks are merged to the MassGrid row, intensities are summed per scan before
        finding the apex, as in get_sample_track.

        Parameters are the same as in extract_peak_area_sum_sparse.

        Returns
        -------
        np.array of peak height values (float64), co-indexed with self.FeatureList.
        """
        heights = np.zeros(len(self.FeatureList))
        if not len(heights):
            return heights
        if tracks is None:
            tracks = sample.get_sparse_masstracks()
        feature_ids, pos, seg_starts, lens = self._get_sparse_peak_segments(sample, tracks, features)
        if feature_ids.size:
            values = tracks.values[pos]
            np.maximum.at(heights, feature_ids, np.maximum.reduceat(values, seg_starts))
            # features on more than one track in this sample (satellites)
            for ii in np.flatnonzero(np.bincount(feature_ids) > 1):
                segments = [slice(seg_starts[jj], seg_starts[jj] + lens[jj]) for jj in np.flatnonzero(feature_ids == ii)]
                _, scans = np.unique(np.concatenate([tracks.index[pos[s]] for s in segments]), return_inverse=True)
                heights[ii] = np.bincount(scans, weights=np.concatenate([values[s] for s in segments])).max()
        return heights

    def _get_sparse_peak_segments(self, sample, tracks, features=None):
        """
        Data points of a sample within the RT range of each feature in self.FeatureList, on sparse mass tracks.

        Returns
        -------
        feature_ids, pos, seg_starts, lens : np.arrays. Segment jj belongs to feature feature_ids[jj], and has data points
        pos[seg_starts[jj]: seg_starts[jj] + lens[jj]], positions in tracks.index and tracks.values.
        Segments without data points are left out. A feature has more than one segment if there are satellite tracks.
        """
        if features is None:
            features = self.get_feature_index_arrays()
        # sample track per feature, NaN if the sample has no track on the MassGrid row
        track_numbers = self.MassGrid[sample.name].to_numpy(dtype=np.float64, na_value=np.nan)[features['rows']]
        found = np.flatnonzero(~np.isnan(track_numbers))
        feature_ids, track_ids = found, track_numbers[found].astype(np.int64)
        # reverse RT mapping (reference scan -> sample scan) per unique base, int() as get_peak_area_sum
        reverse = sample.reverse_rt_cal_dict
        mapped = np.fromiter((int(reverse.get(b, b)) for b in features['unique_bases']),
                             dtype=np.int64, count=len(features['unique_bases']))
        starts = mapped[features['base_index'][found, 0]]
        stops = mapped[features['base_index'][found, 1]] + 1
        # satellite tracks of a row add their own sums (sum of merged track = sum of sums)
        _satellites = self.satellite_tracks.get(sample.name, {})
        if _satellites:
            parents = features['parents']
            extra = [(jj, int(t)) for jj, ii in enumerate(found) for t in (_satellites.get(parents[ii]) or [])]
            if extra:
                jj, t = np.array(extra, dtype=np.int64).T
                feature_ids = np.concatenate((feature_ids, found[jj]))
                track_ids = np.concatenate((track_ids, t))
                starts, stops = np.concatenate((starts, starts[jj])), np.concatenate((stops, stops[jj]))
        n = tracks.rt_length
        # Python slice [start:stop] on a track of length n
        starts = np.clip(np.where(starts < 0, starts + n, starts), 0, n)
        stops = np.clip(np.where(stops < 0, stops + n, stops), 0, n)
        stops = np.maximum(stops, starts)
        # positions of data points in the slices: one sorted key space, track * (n+1) + scan
        keys = np.repeat(np.arange(len(tracks), dtype=np.int64) * (n + 1), np.diff(tracks.offsets)) + tracks.index
        q0, q1 = track_ids * (n + 1) + starts, track_ids * (n + 1) + stops
        order = np.argsort(q0, kind='stable')       # sorted queries search faster
        p0, p1 = np.empty_like(q0), np.empty_like(q1)
        p0[order] = np.searchsorted(keys, q0[order], side='left')
        p1[order] = np.searchsorted(keys, q1[order], side='left')
        lens = p1 - p0
        has = np.flatnonzero(lens > 0)
        lens = lens[has]
        seg_starts = np.cumsum(lens) - lens
        pos = np.arange(int(lens.sum())) + np.repeat(p0[has] - seg_starts, lens)
        return feature_ids[has], pos, seg_starts, lens


    def extract_features_per_sample(self, sample, peak_area_function):
        """
        Extract and return peak area values in a sample,
        based on the start and end positions defined in self.FeatureList.
        A peak area could be 0 if no real peak is present for a feature in this sample.

        Parameters
        ----------
        sample : SimpleSample instance
            instance of SimpleSample class.
        peak_area_function : function
            function to be used for peak area calculation

        Returns
        -------
        A list of peak area values, for all features in a sample.
        """
        fList = []
        list_mass_tracks = sample.get_masstracks_and_anchors()
        _col = self.MassGrid[sample.name].to_dict()         # avoid per-feature pandas lookups
        for peak in self.FeatureList:
            track_number = _col[peak['parent_masstrack_id']]
            if not pd.isna(track_number):
                mass_track = self.get_sample_track(sample.name, list_mass_tracks,
                                                   peak['parent_masstrack_id'], track_number)
                left_base = sample.reverse_rt_cal_dict.get(peak['left_base'], peak['left_base'])
                right_base = sample.reverse_rt_cal_dict.get(peak['right_base'], peak['right_base'])
                peak_area = peak_area_function(mass_track['intensity'], left_base, right_base)
            else:
                peak_area = 0
            fList.append( peak_area )
        return fList

    def export_reference_sample(self):
        """Write mz and retention time of "good" ions to csv in reference sample

        Results
        -------
        mz,rtime
        84.04437446594238,196.3507106869998
        85.04770363867283,197.100775215
        90.05493021011353,160.75314731200018
        100.11204060912132,18.757312656
        101.11540949344635,19.138889808
        104.9922667145729,147.4066373920002
        105.99559181928635,147.7856911519998
        112.09949165582657,255.0619356640002
        114.06613251566887,74.11716273600001
        ......

        The file name would be reference sample name + _mz_rtime_landmarks under export dir

        """
        # extendable. could add height and other params
        mz_landmarks = [self.MassGrid['mz'].values[p['ref_id_num']] for p in self.good_reference_landmark_peaks]
        rtime_landmarks = [self.dict_scan_rtime[p['apex']] for p in self.good_reference_landmark_peaks]
        reference_sample_name = self.reference_sample.name

        # example: batch14_MT_20210808_087_mz_rtime_landmarks.csv
        reference_path = os.path.join(self.experiment.parameters['outdir'], reference_sample_name + '_mz_rtime_landmarks.csv')
        with open(reference_path, 'w', newline='') as file:
            writer = csv.writer(file)
            writer.writerow(["mz", "rtime"])  #  headers
            writer.writerows(zip(mz_landmarks, rtime_landmarks))
