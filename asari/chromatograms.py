"""
Functions related to chromatograms and mass tracks.
Use integers for RT scan numbers and intensities.
Flexible binning based on ppm accuracy.
Use mz tol (default 5 pmm) in XIC construction.
XICs without neighbors within x ppm are considered specific (i.e. high selectivity).
Low selectivity regions will be still inspected to determine the true number of XICs.
"""

from operator import itemgetter
import datetime

import numpy as np
from scipy import interpolate
from scipy.ndimage import uniform_filter1d
from statsmodels.nonparametric.smoothers_lowess import lowess

from .mass_functions import check_close_mzs
from .mzml_reader import read_mzml_spectra

INTENSITY_DATA_TYPE = np.float32

# -----------------------------------------------------------------------------
# mass Tracks
# -----------------------------------------------------------------------------

def parse_ms2_spectrum(spec, min_intensity=100):
    """
    Parse a pymzml MS2 spectrum into {'precursor_mz', 'rtime', 'peaks'}, rtime in seconds.
    Peaks below min_intensity and the precursor ion region (>= precursor_mz - 1) are excluded.
    Returns None if no precursor m/z or no peak remains.
    Peaks are kept as a list of tuples, not np.array, to be serializable for intermediate storage.
    """
    precursor_mz = spec.selected_precursors[0]['mz']
    if precursor_mz is None:
        return None
    peaks = [(mz, int(intensity)) for mz, intensity in spec.peaks('centroided')
             if intensity >= min_intensity and mz < precursor_mz-1]    # excluding precursor ion
    if not peaks:
        return None
    return {
        'precursor_mz': precursor_mz,
        'rtime': spec.scan_time_in_minutes() * 60,   # in seconds
        # 'charge': spec.selected_precursors[0]['charge'],
        'peaks': peaks
    }


def extract_ms2_spectra_(infile, min_intensity=100):
    """
    Extract only MS2 spectra from a mzML file, ignoring MS1 data. Used by the MSMS workflow.

    Returns
    -------
    Dict with keys 'ms2_spectra' (list of spectra as in parse_ms2_spectrum)
    and 'acquisition_time' (timestamp or None).
    """
    def collect(exp):
        ms2_spectra = []
        for spec in exp:
            if spec.ms_level == 2:
                ms2 = parse_ms2_spectrum(spec, min_intensity)
                if ms2:
                    ms2_spectra.append(ms2)
        return {'ms2_spectra': ms2_spectra, 'acquisition_time': _acquisition_timestamp(exp)}

    # fast reader (mzml_reader), pymzml if the file is not supported by it
    return read_mzml_spectra(infile, collect)


def _acquisition_timestamp(exp):
    """Acquisition start as Unix timestamp from reader info['start_time'], or None."""
    try:
        return int(datetime.datetime.strptime(exp.info['start_time'], "%Y-%m-%dT%H:%M:%SZ").timestamp())
    except:
        return None


def get_track_min_timepoints(min_timepoints):
    """
    Minimal data points for mass track extraction in a sample: half of min_timepoints in main parameters,
    the same number as min_fwhm in elution peak detection (peaks.stats_detect_elution_peaks).
    Points of a narrow peak can be split over 0.001 m/z bins, which are counted separately in extraction.
    The peak width is enforced later, in elution peak detection on composite mass tracks.
    """
    return max(1, round(0.5 * min_timepoints))


def extract_massTracks_(infile,
                        mz_tolerance_ppm=5, min_intensity=100, min_timepoints=5,
                        min_peak_height=1000, sparse=False):
    """
    Extract mass tracks from an object of parsed LC-MS data file.
    A mass track is an EIC for full RT range, without separating the mass traces of same m/z.
    ms2_spectra are stored from here but not used in mass track construction. 
    rt_times is only counting MS1 scans, as mass tracks use intensity vectors corresponding to rt_times. 

    Parameters
    ----------
    infile : str
        mzML file, read by mzml_reader (fast reader, pymzml if the file is not supported by it).
    mz_tolerance_ppm : float, optional, default: 5
        m/z tolerance in part-per-million. Used to seggregate m/z regsions here.
    min_intensity : float, optional, default: 100
        minimal intentsity value in MS1 and MS2 spectra, needed because some instruments keep 0s
    min_timepoints : int, optional, default: 5
        minimal consecutive scans to be considered real signal.
    min_peak_height : float, optional, default: 1000
        a bin is not considered if the max intensity < min_peak_height.

    Returns
    -------
    Dict with keys 'rt_numbers', 'rt_times', and 'tracks', each with a value that is a list of
    co-indexed rt_numbers, rt_times, and mass tracks respectively. Mass tracks are represented
    as [( mz, np.array(intensities at full rt range) ), ...]
    """
    def collect(ms_expt):
        rt_times = []           # in seconds
        ms2_spectra = []
        tic = []
        list_mz, list_scan, list_intensity = [], [], []
        ii = 0
        for spec in ms_expt:
            if spec.ms_level == 1:                         # MS Level 1
                rt_times.append(spec.scan_time_in_minutes()*60)
                intensities = spec.i.astype(INTENSITY_DATA_TYPE)
                tic.append(intensities.sum())
                good_positions = intensities > min_intensity
                list_mz.append(spec.mz[good_positions])
                list_intensity.append(intensities[good_positions])
                list_scan.append(np.full(good_positions.sum(), ii, dtype=np.int32))
                ii += 1
            elif spec.ms_level == 2:                        # MS Level 2
                ms2 = parse_ms2_spectrum(spec, min_intensity)
                if ms2:
                    ms2_spectra.append(ms2)
        return rt_times, ms2_spectra, tic, list_mz, list_scan, list_intensity, _acquisition_timestamp(ms_expt)

    # fast reader (mzml_reader), pymzml if the file is not supported by it
    rt_times, ms2_spectra, tic, list_mz, list_scan, list_intensity, timestamp = read_mzml_spectra(infile, collect)

    rt_numbers = list(range(len(rt_times)))
    rt_length = len(rt_numbers)
    tracks = []
    if list_mz:
        data = (np.concatenate(list_mz),                  # native dtype, as in per-point binning
                np.concatenate(list_scan),
                np.concatenate(list_intensity).astype(INTENSITY_DATA_TYPE))
        del list_mz, list_scan, list_intensity
        # sparse tracks: one zero buffer reused for all tracks (sparse_track_from_points)
        buffer = np.zeros(rt_length, dtype=INTENSITY_DATA_TYPE) if sparse else None
        for bin_mz, bin_scan, bin_intensity in get_thousandth_bins_array(
                *data, mz_tolerance_ppm, min_timepoints, min_peak_height):
            tracks += bin_to_mass_tracks_array(bin_mz, bin_scan, bin_intensity, rt_length, mz_tolerance_ppm, buffer)

    # merge tracks if m/z overlap
    tracks.sort(key=itemgetter(0))
    merged, to_remove = [], set()
    tracks_to_merge = check_close_mzs([x[0] for x in tracks], mz_tolerance_ppm)
    # this returns [(ii, ii-1), ...]
    for (a,b) in tracks_to_merge:
        merged.append( merge_two_mass_tracks(tracks[a], tracks[b]) )
        to_remove.update((a, b))

    updated_tracks = [tracks[ii] for ii in range(len(tracks)) if ii not in to_remove] + merged

    return {
        'rt_numbers': rt_numbers,
        'rt_times': rt_times,
        'tracks': updated_tracks,
        'ms2_spectra': ms2_spectra,
        'tic': tic,
        'acquisition_time': timestamp
    }


def get_thousandth_bins_array(mz, scan, intensity, mz_tolerance_ppm=5, min_timepoints=5, min_peak_height=1000):
    """
    Bin data points into flexible m/z bins for mass track construction, used by ``extract_massTracks_``.
    Data points (co-indexed arrays of m/z, scan number, intensity) are indexed by m/z to 0.001 amu;
    0.001 bins with at least min_timepoints points are merged if adjacent or within ppm tolerance.
    A merged bin is kept if its max intensity >= min_peak_height and,
    for small bins, it has min_timepoints scans within a short RT range.

    Yields
    ------
    (mz, scan, intensity) arrays of each good bin, sorted by m/z, which can form a single mass track,
    or span larger m/z region if the m/z values cannot be resolved into discrete tracks here.

    Note
    ----
    Data points are sorted once by m/z; 0.001 bins (truncated m/z * 1000, monotonic in m/z)
    and merged bins are then contiguous slices.
    """
    if not len(mz):
        return
    order = np.argsort(mz)
    mz, scan, intensity = mz[order], scan[order], intensity[order]
    keys = (mz * 1000).astype(np.int64)                     # truncation, as int(mz * 1000); sorted
    starts = np.concatenate(([0], np.flatnonzero(np.diff(keys)) + 1))
    counts = np.diff(np.concatenate((starts, [len(keys)])))
    uniq = keys[starts]
    keep = counts >= min_timepoints
    ks, starts, counts = uniq[keep], starts[keep], counts[keep]
    if not len(ks):
        return
    # merge adjacent bins if they are next to each other or within ppm tolerance
    # This may create bins bigger than tolerance, but will be dealt in bin_to_mass_tracks_array
    tol_ = 0.000001 * mz_tolerance_ppm
    delta = np.diff(ks)
    breaks = np.where(~((delta == 1) | (delta < tol_ * ks[1:])))[0] + 1
    gap_allowed = 2
    check_max_len = 4 * min_timepoints                       # give longer traces a pass for now
    min_check_val = gap_allowed + min_timepoints - 1         # step is 4 in five consecutive values without gap
    group_first = np.concatenate(([0], breaks))
    group_last = np.concatenate((breaks - 1, [len(ks) - 1]))
    for g0, g1 in zip(group_first.tolist(), group_last.tolist()):
        # 0.001 bins of the group, without the small bins in between (counts < min_timepoints)
        if g0 == g1 or starts[g1] - starts[g0] == counts[g0:g1].sum():
            idx = slice(starts[g0], starts[g1] + counts[g1])
        else:
            idx = np.concatenate([np.arange(starts[g], starts[g] + counts[g]) for g in range(g0, g1 + 1)])
        bin_intensity = intensity[idx]
        if bin_intensity.max() < min_peak_height:
            continue
        bin_scan = scan[idx]
        # check the presence of min consecutive RT in small traces, to filter out more noises
        if len(bin_scan) < check_max_len:
            rts = np.sort(bin_scan)
            if (rts[min_timepoints - 1:] - rts[:len(rts) - min_timepoints + 1]).min() > min_check_val:
                continue
        yield mz[idx], bin_scan, bin_intensity


def bin_to_mass_tracks_array(mz, scan, intensity, rt_length, mz_tolerance_ppm=5, buffer=None):
    """
    Mass tracks from a bin of data points, used by ``extract_massTracks_``.
    Construct mass tracks from a bin that may exceed proper m/z range (i.e. over mz_tolerance_ppm),
    by nearest m/z seed clustering (as nn_cluster_by_mz_seeds) if needed.

    Returns
    -------
    a list of massTracks as [(mz, np.array(intensities at full rt range)), ...].
    """
    if len(mz) > 1 and (np.diff(mz) < 0).any():
        # by m/z; order among equal m/z does not change results (track m/z from median and argmax)
        order = np.argsort(mz, kind='stable')
        mz, scan, intensity = mz[order], scan[order], intensity[order]
    mz_tolerance = mz[0] * 0.000001 * mz_tolerance_ppm
    # important: double tol_ range here as mean_mz falls in single tol_
    if mz[-1] - mz[0] < mz_tolerance * 2:
        return [_single_track_from_arrays(mz, scan, intensity, rt_length, buffer)]
    seeds = identify_mass_peaks_array(mz, mz_tolerance)
    if seeds is None:
        # fallback, divide by the largest m/z gap
        cut = int(np.argmax(np.diff(mz))) + 1
        clusters = [np.arange(cut), np.arange(cut, len(mz))]
    else:
        # nearest seed for each data point; on a tie, the lower seed (as np.argmin)
        j = np.clip(np.searchsorted(seeds, mz), 1, len(seeds) - 1) if len(seeds) > 1 else np.zeros(len(mz), int)
        if len(seeds) > 1:
            lower_closer = np.abs(seeds[j - 1] - mz) <= np.abs(seeds[j] - mz)
            j = np.where(lower_closer, j - 1, j)
        by_seed = np.argsort(j, kind='stable')               # keeps m/z order within each cluster
        clusters = np.split(by_seed, np.searchsorted(j[by_seed], np.arange(1, len(seeds))))
    return [_single_track_from_arrays(mz[c], scan[c], intensity[c], rt_length, buffer) for c in clusters if len(c)]


def identify_mass_peaks_array(mz, mz_tolerance):
    """
    Array version of mass_functions.identify_mass_peaks on sorted m/z values:
    peaks in the m/z distribution (at 0.0001 resolution), at least mz_tolerance apart.
    Returns np.array of seed m/z values, or None if no peak.
    """
    from scipy.signal import find_peaks
    tol4 = int(mz_tolerance * 10000)
    size = max(2, int(0.5 * tol4))
    mz4 = (mz * 10000).astype(np.int64)
    counts = np.bincount(mz4 - mz4[0])
    values = uniform_filter1d(counts, size=size, mode='nearest')
    peaks, _ = find_peaks(values, distance=tol4)
    if not len(peaks):
        return None
    return np.array([0.0001 * int(mz4[0] + ii) for ii in peaks])


def _single_track_from_arrays(mz, scan, intensity, rt_length, buffer=None):
    """
    A mass track of full RT length from data points: consensus m/z as the mean of median m/z
    and the m/z of highest intensity; max intensity when multiple data points are in the same scan.
    The intensity track is a dense array of rt_length, or if buffer (a zero array of rt_length) is given,
    (scan indices, values) of its nonzero values (sparse_track_from_points), without a dense array per track.
    """
    mz_value = 0.5 * (np.median(mz) + mz[np.argmax(intensity)])
    if buffer is not None:
        return ( mz_value, sparse_track_from_points(scan, intensity, buffer) )
    intensity_track = np.zeros(rt_length, dtype=INTENSITY_DATA_TYPE)
    np.maximum.at(intensity_track, scan, intensity)
    return ( mz_value, intensity_track )


def sparse_track_from_points(scan, intensity, buffer):
    """
    Nonzero values of a mass track as (scan indices, np.int64; values), without a dense array per track:
    the same operations as np.maximum.at on a zero track then np.flatnonzero (as encode_mass_tracks),
    on buffer, a zero array of rt_length (INTENSITY_DATA_TYPE) that is reset to zero after use.
    """
    np.maximum.at(buffer, scan, intensity)
    index = np.flatnonzero(buffer)
    values = buffer[index]
    buffer[scan] = 0
    return index, values


def sparse_track_max(track, rt_length):
    """Max of a mass track given as (scan indices, values) of its nonzero values, as dense track.max()."""
    index, values = track
    if not len(values):
        return INTENSITY_DATA_TYPE(0)
    m = values.max()
    return m if len(values) == rt_length else np.maximum(m, INTENSITY_DATA_TYPE(0))


def merge_two_mass_tracks(T1, T2):
    """
    Merge two mass tracks, each massTrack as ( mz, np.array(intensities at full rt range) ).

    Parameters
    ----------
    T1 : list
        a massTrack rerpesented as ( mz, np.array(intensities at full rt range))
    T2: list
        a massTrack rerpesented as ( mz, np.array(intensities at full rt range))

    Returns
    -------
    The merged mass track. The mz value is averaged between tracks, intensities are summed pair-wise.
    """
    if isinstance(T1[1], tuple):
        # sparse (scan indices, values): same values as the sum of dense tracks
        (i1, v1), (i2, v2) = T1[1], T2[1]
        index = np.union1d(i1, i2)
        values = np.zeros(len(index), dtype=INTENSITY_DATA_TYPE)
        values[np.searchsorted(index, i1)] = v1
        values[np.searchsorted(index, i2)] += v2
        keep = values != 0
        return ( 0.5 * (T1[0] + T2[0]), (index[keep], values[keep]) )
    return ( 0.5 * (T1[0] + T2[0]), T1[1] + T2[1] )


# -----------------------------------------------------------------------------
# retention time alignment
# -----------------------------------------------------------------------------

def rt_lowess_calibration(good_landmark_peaks,
                          selected_reference_landmark_peaks,
                          sample_rt_numbers, reference_rt_numbers,
                          num_iterations, sample_name, outdir):
    """
    This is the alignment function of retention time between samples.
    Use LOWESS, Locally Weighted Scatterplot Smoothing, to create
    correspondence between sample_rt_numbers, reference_rt_numbers.
    Predicted numbers are skipped when outside real sample boundaries.

    Parameters
    ----------
    good_landmark_peaks : list[peak]
        landmark peaks selected from this working sample.
        Landmark peaks are usually defined by 13C/12C patterns.
    selected_reference_landmark_peaks : list[peak]
        landmark peaks selected from the reference sample,
        matched and equal-length to good_landmark_peaks.
    sample_rt_numbers : list
        all scan numbers in this sample.
    reference_rt_numbers : list
        all scan numbers in the ref sample.
    sample_name : str
        sample's name

    Returns
    -------
    rt_cal_dict : dict
        dictionary converting scan number in sample_rt_numbers to calibrated integer values.
        Range matched. Only changed numbers are kept for efficiency.
    reverse_rt_cal_dict : dict
        from ref RT scan numbers to sample RT scan numbers.
        Range matched. Only changed numbers are kept for efficiency.


    Note
    ----
        LOWESS method in statsmodels.nonparametric.smoothers_lowess (statsmodels >= 0.14),
        evaluated at each sample scan number via xvals.
        https://www.statsmodels.org/stable/generated/statsmodels.nonparametric.smoothers_lowess.lowess.html
    """
    # force left and right ends, to prevent runaway curve functions
    reference_rt_bound = max(reference_rt_numbers)
    sample_rt_bound = max(sample_rt_numbers)
    # end points proportional on each axis (sample and reference can differ in scan numbers)
    xx, yy = [-0.1 * sample_rt_bound,]*3, [-0.1 * reference_rt_bound,]*3
    rt_cal = clean_rt_calibration_points(
        [(x[0]['apex'], x[1]['apex']) for x in zip(good_landmark_peaks, selected_reference_landmark_peaks)]
    )
    xx += [L[0] for L in rt_cal] + [1.1 * sample_rt_bound]*3
    yy += [L[1] for L in rt_cal] + [1.1 * reference_rt_bound]*3
    # scale frac parameter like a sigmoid of number of data points when len(rt_cal) is in (50,150).
    FRAC = 0.6 - 0.004*(len(rt_cal)-50)
    FRAC = max(0.2, min(FRAC, 0.6))    # bound frac in (0.2, 0.6)

    lowess_predicted = lowess(yy, xx, frac=FRAC, it=num_iterations, xvals=sample_rt_numbers)   # statsmodels >= 0.14
    if np.isnan(lowess_predicted).any():     # robustness iterations fail on exact fits (zero residuals)
        lowess_predicted = lowess(yy, xx, frac=FRAC, it=0, xvals=sample_rt_numbers)

    lowess_predicted = np.maximum.accumulate(lowess_predicted)     # monotonic, for a valid inverse mapping
    _x, _first = np.unique(lowess_predicted, return_index=True)    # flat stretches: first sample scan
    interf = interpolate.interp1d(_x, np.asarray(sample_rt_numbers)[_first], fill_value="extrapolate")
    ref_interpolated = interf( reference_rt_numbers )
    lowess_predicted = [int(round(ii)) for ii in lowess_predicted]

    rt_cal_dict = dict(
        [(x,y) for x,y in zip(sample_rt_numbers, lowess_predicted) if x!=y and 0<=y<=reference_rt_bound] )

    ref_interpolated = [int(round(ii)) for ii in ref_interpolated]
    reverse_rt_cal_dict = dict(
        [(x,y) for x,y in zip(reference_rt_numbers, ref_interpolated) if x!=y and 0<=y<=sample_rt_bound] )

    return rt_cal_dict, reverse_rt_cal_dict


def filter_rt_landmark_pairs(sample_rtimes, reference_rtimes, n_mad=5, min_window=5.0):
    """
    Indexes of landmark pairs consistent with the sample's overall RT shift.
    Shift = reference apex rtime - sample apex rtime (seconds) per pair; a pair is kept if its shift is
    within max(n_mad * MAD, min_window) seconds of the median shift (MAD scaled to SD by 1.4826).
    Wrong pairs (different peaks on the same mass track) are common, e.g. 5-9% of landmarks in study
    samples and 12-26% in blanks in tests, and distort the alignment where landmarks are sparse.
    In cross-validation, this reduced alignment error in blanks by 44% (mean) and did not affect others;
    filtering against a rough drift curve instead of the median shift was tested and was worse.
    """
    shift = np.asarray(reference_rtimes, dtype=float) - np.asarray(sample_rtimes, dtype=float)
    if len(shift) < 3:
        return list(range(len(shift)))
    med = np.median(shift)
    window = max(n_mad * 1.4826 * np.median(np.abs(shift - med)), min_window)
    return [ii for ii, d in enumerate(shift) if abs(d - med) <= window]


def clean_rt_calibration_points(rt_cal_pairs):
    """
    Remove redundant RT calibration data points and outliers (out of 3x stdev).
    This does not force even distribution of calibration data points.

    Parameters
    ----------
    rt_cal_pairs : list of paired scan numbers from this sample and from the reference sample.

    Returns
    -------
    rt_cal_pairs : clean and sorted version of rt_cal_pairs.
    """
    rt_cal_pairs = [(x, x[0]-x[1]) for x in set(rt_cal_pairs)]
    _deltas = [x[1] for x in rt_cal_pairs]
    m, std3x = np.mean(_deltas), np.std(_deltas) * 3
    _low, _high = m-std3x, m+std3x

    return sorted([x[0] for x in rt_cal_pairs if _low <= x[1] <= _high])     # inclusive: zero variance keeps all


def rt_lowess_calibration_debug(good_landmark_peaks,
                          selected_reference_landmark_peaks,
                          sample_rt_numbers, reference_rt_numbers, num_iterations, sample_name, outdir):
    """
    This is the debug version of rt_lowess_calibration.

    Parameters
    ----------
    good_landmark_peaks : list[peak]
        landmark peaks selected from this working sample.
        Landmark peaks are usually defined by 13C/12C patterns.
    selected_reference_landmark_peaks : list[peak]
        landmark peaks selected from the reference sample,
        matched and equal-length to good_landmark_peaks.
    sample_rt_numbers : list
        all scan numbers in this sample.
    reference_rt_numbers : list
        all scan numbers in the ref sample.
    sample_name : str
        sample's name

    Returns
    -------
    rt_cal_dict : dict
        dictionary converting scan number in sample_rt_numbers to calibrated integer values.
        Range matched. Only changed numbers are kept for efficiency.
    reverse_rt_cal_dict : dict
        from ref RT scan numbers to sample RT scan numbers.
        Range matched. Only changed numbers are kept for efficiency.

    Outputs
    -------
    A PDF file showing the LOWESS regression result.

    Note
    ----
        LOWESS method in statsmodels.nonparametric.smoothers_lowess (statsmodels >= 0.14),
        evaluated at each sample scan number via xvals.
        https://www.statsmodels.org/stable/generated/statsmodels.nonparametric.smoothers_lowess.lowess.html
    """
    import matplotlib.pyplot as plt
    import os

    # force left and right ends, to prevent runaway curve functions
    reference_rt_bound = max(reference_rt_numbers)
    sample_rt_bound = max(sample_rt_numbers)
    # end points proportional on each axis (sample and reference can differ in scan numbers)
    xx, yy = [-0.1 * sample_rt_bound,]*3, [-0.1 * reference_rt_bound,]*3
    rt_cal = clean_rt_calibration_points(
        [(x[0]['apex'], x[1]['apex']) for x in zip(good_landmark_peaks, selected_reference_landmark_peaks)]
    )
    xx += [L[0] for L in rt_cal] + [1.1 * sample_rt_bound]*3
    yy += [L[1] for L in rt_cal] + [1.1 * reference_rt_bound]*3
    # scale frac parameter like a sigmoid of number of data points when len(rt_cal) is in (50,150).
    FRAC = 0.6 - 0.004*(len(rt_cal)-50)
    FRAC = max(0.2, min(FRAC, 0.6))    # bound frac in (0.2, 0.6)

    lowess_predicted = lowess(yy, xx, frac=FRAC, it=num_iterations, xvals=sample_rt_numbers)   # statsmodels >= 0.14
    if np.isnan(lowess_predicted).any():     # robustness iterations fail on exact fits (zero residuals)
        lowess_predicted = lowess(yy, xx, frac=FRAC, it=0, xvals=sample_rt_numbers)

    lowess_predicted = np.maximum.accumulate(lowess_predicted)     # monotonic, for a valid inverse mapping
    _x, _first = np.unique(lowess_predicted, return_index=True)    # flat stretches: first sample scan
    interf = interpolate.interp1d(_x, np.asarray(sample_rt_numbers)[_first], fill_value="extrapolate")
    ref_interpolated = interf( reference_rt_numbers )
    lowess_predicted = [int(round(ii)) for ii in lowess_predicted]
    rt_cal_dict = dict(
        [(x,y) for x,y in zip(sample_rt_numbers, lowess_predicted) if x!=y and 0<=y<=reference_rt_bound] )

    ref_interpolated = [int(round(ii)) for ii in ref_interpolated]
    reverse_rt_cal_dict = dict(
        [(x,y) for x,y in zip(reference_rt_numbers, ref_interpolated) if x!=y and 0<=y<=sample_rt_bound] )

    plt.figure()
    # export result figures for lowess regression
    # Create the scatter plot and line plot
    plt.scatter(xx[3:-3], yy[3:-3], label='Landmark peaks', color='black', marker='o')
    plt.plot(sample_rt_numbers, lowess_predicted, label='Alignment function', color='red', linestyle='-')

    # Customize your plot
    plt.xlabel('Sample Retention Time (sec)')
    plt.ylabel('Reference Retention Time (sec)')
    plt.title('Retention Time Alignment')
    plt.legend()
    # Save the figure as a PNG file
    plt.savefig(os.path.join(outdir, sample_name + '_rtime_alignment_result.png'))
    return rt_cal_dict, reverse_rt_cal_dict


def savitzky_golay_spline(good_landmark_peaks, selected_reference_landmark_peaks, sample_rt_numbers, reference_rt_numbers):
    """
    Placeholder.
    Modified Savitzky-Golay filter followed by spline fitting - pls follow format in rt_lowess.
    Because our data are not equally spaced, sav-gol method may produce undesired errors. Draft::

        # UnivariateSpline can't handle redundant values -
        spl = UnivariateSpline(xx, yy, )
        sample.rt_calibration_function = spl
        # rt_remap_dict will be used for index mapping to the reference sample;
        for ii in sample.rt_numbers:
            sample.rt_remap_dict[ii] = round(spl(ii), None)
    """
    pass

def dwt_rt_calibrate(good_landmark_peaks, selected_reference_landmark_peaks, sample_rt_numbers, reference_rt_numbers):
    """
    Placeholder.
    Not implemented.
    """
    raise NotImplementedError


def remap_intensity_track(intensity_track, new, rt_cal_dict):
    """
    Remap intensity_track based on rt_cal_dict, used by constructors.MassGrid.remap_intensity_track.

    Parameters
    ----------
    intensity_track : list[int]
        list of intensity values from a mass track.
    new : np.zeros
        new copy of np.zeros of RT length, possible longer than intensity_track,
        because samples may have different RT lengthes.
    rt_cal_dict : dict
        sample specific mapping dictionary of RT.
        dictionary converting scan number in sample_rt_numbers to calibrated integer values.

    Returns
    -------
    Updated list of intensity, using coordinates in composite mass track.
    """
    new[:intensity_track.shape[0]] = intensity_track.copy()
    for k,v in rt_cal_dict.items():
        if isinstance(v, float):
            v = int(round(v))
        try:
            new[v] = intensity_track[k]
        except:
            pass
    return new


def build_remap_index(rt_cal_dict, n_src, n_dst):
    """
    Index arrays (dst, src) so that `new[dst] = intensity_track[src]` reproduces
    remap_intensity_track(intensity_track, new, rt_cal_dict) exactly, for any intensity_track
    of length n_src and `new` of zeros of length n_dst.
    The mapping depends only on rt_cal_dict and the array lengths, not on intensity values.
    It is computed once per sample by running remap_intensity_track on an index probe
    (same rounding, negative indices, skipped out-of-range keys and last write wins),
    then applied to all mass tracks of the sample by NumPy indexing.

    Parameters
    ----------
    rt_cal_dict : dict
        sample specific mapping dictionary of RT, as in remap_intensity_track.
    n_src : int
        length of sample intensity tracks.
    n_dst : int
        length of composite tracks (RT length).

    Returns
    -------
    dst, src : np.array of int, destination and source indices; dst is unique.
    """
    m = remap_intensity_track(np.arange(n_src, dtype=np.int64),
                              np.full(n_dst, -1, dtype=np.int64), rt_cal_dict)
    dst = np.flatnonzero(m >= 0)
    return dst, m[dst]


def add_remapped_sparse_tracks(composite, rows, track_ids, offsets, index, values, n_src, dst, src,
                               chunk_size=200000):
    """
    Add RT remapped sparse mass tracks of a sample to rows of a composite intensity matrix:
    composite[rows[i]] += remapped intensity of track track_ids[i], for all i.
    Exactly the same values as adding the dense remapped tracks
    (new[dst] = intensity[src], as build_remap_index), but only nonzero data points are processed,
    in chunks of tracks (small temporary arrays), without decoding the sample to dense arrays.
    Each composite cell receives at most one value per call (rows unique, dst unique), so float32 sums
    are identical to dense addition.

    Parameters
    ----------
    composite : np.array, 2D, C-contiguous
        composite intensity matrix (rows = MassGrid rows, columns = reference scans), updated in place.
    rows : list[int]
        composite rows, unique.
    track_ids : list[int]
        sample track indices, co-indexed with rows.
    offsets, index, values : np.array
        sparse mass tracks of the sample, as encode_mass_tracks.
    n_src : int
        RT length of sample tracks.
    dst, src : np.array
        RT remap index from build_remap_index(rt_cal_dict, n_src, composite.shape[1]).
    chunk_size : int
        approximate number of data points per vectorized step.
    """
    if not len(rows):
        return
    if not composite.flags.c_contiguous:
        raise ValueError("composite must be C-contiguous.")
    flat = composite.reshape(-1)                    # view
    width = composite.shape[1]
    # destination scans per sample scan: table k holds the k-th destination (-1 if none);
    # usually one table, a sample scan maps to more than one reference scan where RT is stretched
    order = np.argsort(src, kind='stable')
    src_sorted, dst_by_src = src[order], dst[order]
    first = np.searchsorted(src_sorted, np.arange(n_src), side='left')
    count = np.searchsorted(src_sorted, np.arange(n_src), side='right') - first
    tables = []
    for k in range(int(count.max()) if count.size else 0):
        table = np.full(n_src, -1, dtype=np.int64)
        has = count > k
        table[has] = dst_by_src[first[has] + k]
        tables.append(table)

    rows, track_ids = np.asarray(rows, dtype=np.int64), np.asarray(track_ids, dtype=np.int64)
    order = np.argsort(track_ids, kind='stable')    # sequential reading of sparse data
    rows, track_ids = rows[order], track_ids[order]
    starts = offsets[track_ids]
    lens = offsets[track_ids + 1] - starts
    cum = np.cumsum(lens)
    p0 = 0
    while p0 < rows.size:
        # tracks p0..p1-1, about chunk_size data points (at least one track)
        p1 = max(p0 + 1, int(np.searchsorted(cum, (cum[p0 - 1] if p0 else 0) + chunk_size, side='right')))
        n_points = lens[p0:p1]
        total = int(n_points.sum())
        if total:
            pos = np.arange(total) + np.repeat(starts[p0:p1] - (np.cumsum(n_points) - n_points), n_points)
            base = np.repeat(rows[p0:p1] * width, n_points)
            scan = index[pos]
            v = values[pos].astype(composite.dtype, copy=False)
            for table in tables:
                col = table[scan]
                ok = col >= 0
                if ok.all():
                    flat[base + col] += v
                else:
                    flat[base[ok] + col[ok]] += v[ok]
        p0 = p1


# -----------------------------------------------------------------------------
# smoothing functions
# -----------------------------------------------------------------------------

def smooth_moving_average(list_intensity, size=9):
    """
    Smooth data of a noisy mass track using simple moving average.

    Parameters
    ----------
    list_intensity : list[int]
        list of intensity values from a mass track.
    size : int, optional, default: 9
        window size for moving average.

    Returns
    -------
    New list of smoothed intensity values.


    Note
    ----
        For very noise data, one may use smooth_lowess.
    """
    return uniform_filter1d(list_intensity, size, mode='nearest')

def smooth_lowess(list_intensity, frac=0.02):
    """
    Smooth data of a very noisy mass track via LOWESS regression.

    Parameters
    ----------
    list_intensity : list[int]
        list of intensity values from a mass track.
    frac : float, optional, default: 0.02
        fraction of data used in LOWESS regression.

    Returns
    -------
    New list of smoothed intensity values.


    Note
    ----
        smooth_moving_average is preferred for most data. LOWESS is not good for small peaks.
    """
    lxy = lowess(list_intensity, range(len(list_intensity)), frac=frac, it=1)
    _, newy = list(zip(*lxy))
    return newy
