"""
Various functions for different workflows, within main Asari process or standalone.

- extracting MS2 spectra from mzML files
- matching MS2 to separate MS1 table
- ddMS2 de novo processing

Example use to matching the best to LC-MS1 features from asari::

    python3 get_ms2_data.py Feature_table.tsv \\
        ../LCMS/ddMS2_hilicpos_files/ --rt_tol 30 \\
        --output_json ms2_hilicpos_asari_project_92125241.json > processing_hilicpos_ms2_log.txt
"""

import os
import json
import numpy as np
import pymzml
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.signal import find_peaks

from asari.mass_functions import complete_mass_paired_mapping
from .file_io import read_features_from_asari_table


def extract_all_spectra_form_file(infile, min_intensity=1000, MS2_peak_limit=50):
    """
    Extract MS1 and MS2 spectra from mzML file, clean up and
    return [list of MS1, list of MS2, other spectra].

    MS2_peak_limit : filter MS2 spectra to top N peaks.

    """
    ms1_spectra, ms2_spectra, others = [], [], []
    counter = 0
    ms_expt = pymzml.run.Reader(infile)
    for spec in ms_expt:
        counter += 1
        if spec.ms_level == 2:
            precursor_mz = spec.selected_precursors[0]['mz']
            if precursor_mz is None:
                continue
            peaks = [(mz, int(intensity)) for mz, intensity in spec.peaks('centroided')
                               if intensity >= min_intensity and mz < precursor_mz-1]    # excluding precursor ion
            if peaks:
                if MS2_peak_limit:
                    peaks.sort(key=lambda x: x[1], reverse=True)
                    peaks = peaks[:MS2_peak_limit]
                ms2_spectra.append({
                        'id': 'sp'+str(counter),
                        'precursor_mz': precursor_mz,
                        'rtime': spec.scan_time_in_minutes() * 60,   # in seconds
                        # 'charge': spec.selected_precursors[0]['charge'],
                        'peaks': peaks
                })
        elif spec.ms_level == 1:
            peaks = [(mz, int(intensity)) for mz, intensity in spec.peaks('centroided')
                               if intensity >= min_intensity]
            ms1_spectra.append({
                'id': 'sp'+str(counter),
                'rtime': spec.scan_time_in_minutes() * 60,   # in seconds
                'peaks': peaks
            })
        else:
            others.append({
                'ms_level': spec.ms_level,
                'id': 'sp'+str(counter),
                'precursor_mz': precursor_mz,
                'rtime': spec.scan_time_in_minutes() * 60,   # in seconds
                'peaks': [(mz, int(intensity)) for mz, intensity in spec.peaks('centroided')
                        if intensity >= min_intensity]
            })
    return [ms1_spectra, ms2_spectra, others]


def regroup_matches_per_file(results):
    """
    Many spectra match to the same DB compound entry.
    cluster by DB compound, using INCHIKEY now; will check how complete INCHIKEY is later

    return {"DB_record": {}, "matched_spectra": [(spid, mz, rtime, score, num_matched_peaks), ...]}

    tally_db_dict is used to centralize "DB_record" to remove redundancy in records
    """
    new, tally_db_dict = {}, {}
    for R in results:
        k = R[0]['INCHIKEY']
        tally_db_dict[k] = R[0]
        if k in new:
            new[k]['matched_spectra'].append(R[1:])
        else:
            new[k] = {
                "DB_record": {'INCHIKEY': k, 'name': R[0]['NAME']},
                "matched_spectra": [R[1:]]
            }
    return new, tally_db_dict

# to get MS1 match
# Use top MS2 spectrum, find matches in mz, rt window with highest intensity
def get_ms1_match_to_ms2cluster(db_matched_cluster, list_ms1_spectra, mz_tol_ppm=5, rt_tol=1):
    """
    list_ms1_spectra can be loaded from json:
    e.g. json.load(open(workdir+'SD_250708_097_MS1.json'))

    db_matched_cluster::

        {
            'DB_record': {}, 'matched_spectra': [(), ...]
        }

    return best_ms2_spec, best_ms1_peak
    """
    best_ms2_spec = sorted(db_matched_cluster['matched_spectra'], key=lambda x: x[3], reverse=True)[0]
    # spid, mz, rtime, score, num_matched_peaks
    filtered_ms1_spectrum = [sp for sp in list_ms1_spectra if abs(sp['rtime']-best_ms2_spec[2]) <= rt_tol]
    mz_tol = mz_tol_ppm * 1e-6 * best_ms2_spec[1]
    filtered_ms1_peaks = [p for x in filtered_ms1_spectrum for p in x['peaks'] if abs(p[0]-best_ms2_spec[1])<mz_tol]
    if filtered_ms1_peaks:
        best_ms1_peak = sorted(filtered_ms1_peaks, key=lambda x: x[1])[-1]
        return best_ms2_spec, best_ms1_peak
    else:
        return best_ms2_spec, None


def export_table_ms1match_results(resultDict, cpdDict, outfile):
    """
    Table for best_ms1_peak_height per sample, per compound.

    These are sample specific in the other JSON output:
    ['matched_spectra', 'best_ms2_spec', 'score', 'matched_peaks', 'best_ms1_mz', 'best_ms1_peak_height']
    """
    list_samples = list(resultDict.keys())
    number_samples = len(list_samples)
    header1 = ['NAME', 'INCHIKEY', 'precursor_mz', 'PRECURSORTYPE', 'SMILES', 'Num Peaks']
    header2 = [x.replace('_MS2.json', '') for x in list_samples]

    s = '\t'.join(header1 + header2) + '\n'
    for inchiky, cpd in cpdDict.items():
        part1 = [cpd[x] for x in header1]
        part2 = [''] * number_samples
        for ii in range(number_samples):
            cpd_in_sample = resultDict[list_samples[ii]].get(inchiky, None)
            if cpd_in_sample:
                best_ms1_peak = cpd_in_sample['best_ms1_peak']
                if best_ms1_peak:
                    part2[ii] = best_ms1_peak[1]

        s += '\t'.join([
            str(x) for x in part1 + part2
        ]) + '\n'
    with open(outfile, 'w') as O:
        O.write(s)

#
# ----------------------
#

def _normalize_spectrum(peaks):
    a = np.array(peaks, dtype=float)
    norm = np.linalg.norm(a[:, 1])
    if norm > 0:
        a[:, 1] /= norm
    return a

def _cosine_prenormed(s1, s2, mz_tolerance):
    """Greedy cosine on already-normalized numpy arrays. Returns score in [0, 1]."""
    mz_diff = np.abs(s1[:, 0, None] - s2[None, :, 0])   # (k1, k2) broadcast
    ii, jj = np.where(mz_diff <= mz_tolerance)
    if len(ii) == 0:
        return 0.0
    prods = s1[ii, 1] * s2[jj, 1]
    order = np.argsort(-prods)
    used1, used2 = set(), set()
    score = 0.0
    for idx in order:
        i, j = ii[idx], jj[idx]
        if i not in used1 and j not in used2:
            score += prods[idx]
            used1.add(i)
            used2.add(j)
    return min(score, 1.0)

def cluster_msms_spectra(list_ms2_spectra, similarity_function=None, mz_tolerance=0.05, distance_threshold=0.8):
    """
    Cluster MS/MS spectra using cosine similarity as the distance metric.

    Builds a pairwise cosine-distance condensed vector, then applies
    agglomerative hierarchical clustering (average linkage).
    Spectra are normalized once before the O(n²) loop to avoid redundant work.

    Parameters
    ----------
    list_ms2_spectra : list of dicts
        Each dict must have a 'peaks' key with a list of (mz, intensity) tuples.
    similarity_function : callable, optional
        If provided, used instead of the built-in optimized cosine scorer.
    mz_tolerance : float
        m/z tolerance for peak matching.
    distance_threshold : float
        Linkage cut threshold; 0 means identical spectra, 1 means no similarity.

    Returns
    -------
    labels : list of int
        Zero-indexed cluster label for each input spectrum.
    representatives : list of dict
        One representative spectrum per cluster (highest total peak intensity).
    """
    n = len(list_ms2_spectra)
    if n == 0:
        return [], []
    if n == 1:
        list_ms2_spectra[0]['cluster_size'] = 1
        return [0], list_ms2_spectra[:]

    if similarity_function is None:
        normed = [_normalize_spectrum(sp['peaks']) for sp in list_ms2_spectra]
        dists = [
            1.0 - _cosine_prenormed(normed[i], normed[j], mz_tolerance)
            for i in range(n) for j in range(i + 1, n)
        ]
    else:
        dists = [
            1.0 - similarity_function(
                list_ms2_spectra[i]['peaks'], list_ms2_spectra[j]['peaks'], mz_tolerance
            )[0]
            for i in range(n) for j in range(i + 1, n)
        ]

    Z = linkage(np.array(dists), method='average')
    raw_labels = fcluster(Z, distance_threshold, criterion='distance') - 1  # 0-indexed

    representatives = []
    for c in range(max(raw_labels) + 1):
        members = [list_ms2_spectra[i] for i in range(n) if raw_labels[i] == c]
        rep = max(members, key=lambda x: sum(p[1] for p in x['peaks']))
        rep['cluster_size'] = len(members)
        representatives.append(rep)

    return raw_labels.tolist(), representatives



#
# Greedy consensus clustering of MS/MS spectra
#

def _prepare_ms2_peaks(peaks, min_rel_intensity=0.01, max_peaks=50):
    """
    Clean peaks for similarity: drop peaks < min_rel_intensity of base peak, keep top max_peaks,
    sort by m/z, normalize intensities to sum 1. Returns (k, 2) numpy array; empty if no peaks.
    """
    a = np.array(peaks, dtype=float).reshape(-1, 2)
    if len(a) == 0:
        return a
    a = a[a[:, 1] > 0]
    if len(a) == 0:
        return a
    a = a[a[:, 1] >= min_rel_intensity * a[:, 1].max()]
    if max_peaks and len(a) > max_peaks:
        a = a[np.argsort(-a[:, 1])[:max_peaks]]
    a = a[np.argsort(a[:, 0])]
    a[:, 1] /= a[:, 1].sum()
    return a


def _entropy_weighted(a):
    """Entropy intensity weighting (Li et al. 2021) on a sum-normalized (k, 2) array."""
    x = a[:, 1]
    entropy = -np.sum(x * np.log(x))
    if entropy < 3:
        x = x ** (0.25 + 0.25 * entropy)
        a = a.copy()
        a[:, 1] = x / x.sum()
    return a


def _greedy_pairs(s1, s2, mz_tolerance, weights):
    """Greedy one-to-one matching of peaks within mz_tolerance, ordered by weights (2D). Returns (ii, jj)."""
    mz_diff = np.abs(s1[:, 0, None] - s2[None, :, 0])
    ii, jj = np.where(mz_diff <= mz_tolerance)
    if len(ii) == 0:
        return ii, jj
    order = np.argsort(-weights[ii, jj])
    used1, used2, keep = set(), set(), []
    for idx in order:
        i, j = ii[idx], jj[idx]
        if i not in used1 and j not in used2:
            keep.append(idx)
            used1.add(i)
            used2.add(j)
    return ii[keep], jj[keep]


def entropy_similarity_prepared(s1, s2, mz_tolerance=0.01):
    """
    Entropy similarity (Li et al. 2021) between two entropy-weighted, sum-normalized (k, 2) arrays.
    Returns score in [0, 1].
    """
    if len(s1) == 0 or len(s2) == 0:
        return 0.0
    a, b = s1[:, 1], s2[:, 1]
    ii, jj = _greedy_pairs(s1, s2, mz_tolerance, a[:, None] + b[None, :])
    if len(ii) == 0:
        return 0.0
    x, y = a[ii], b[jj]
    xy = x + y
    score = np.sum(xy * np.log(xy) - x * np.log(x) - y * np.log(y)) / np.log(4)
    return float(min(max(score, 0.0), 1.0))


def entropy_similarity(peaks_a, peaks_b, ms2_tolerance_in_da=0.02, noise_threshold=0.01):
    """
    Entropy similarity (Li et al. 2021) between two spectra of (m/z, intensity) peaks,
    with cleaning and entropy weighting as ms_entropy.calculate_entropy_similarity
    (peaks merged within 2 * ms2_tolerance_in_da, noise below noise_threshold * base peak removed).
    Same scores as ms_entropy within float32 precision, without the dependency.
    Returns score in [0, 1].
    """
    from ..ms2batch.preprocess import clean_spectra, entropy_weight
    mz, intensity, offsets = clean_spectra([np.asarray(peaks_a, dtype=float), np.asarray(peaks_b, dtype=float)],
                                           precursor_mz=None, noise_threshold=noise_threshold,
                                           min_peak_distance=2 * ms2_tolerance_in_da)
    weighted = entropy_weight(intensity, offsets)
    s1, s2 = [np.column_stack([mz[offsets[i]:offsets[i + 1]], weighted[offsets[i]:offsets[i + 1]]]).astype(float)
              for i in (0, 1)]
    return entropy_similarity_prepared(s1, s2, ms2_tolerance_in_da)


def batch_entropy_similarity(list_peaks_a, list_peaks_b, ms2_tolerance_in_da=0.02, noise_threshold=0.01):
    """
    entropy_similarity for pairs of spectra (list_peaks_a[i], list_peaks_b[i]), co-indexed lists of (m/z, intensity)
    peaks. All spectra are cleaned and entropy weighted in one vectorized pass (clean_spectra and entropy_weight
    work per spectrum, so the results are the same as entropy_similarity on each pair). Returns a list of scores.
    """
    from ..ms2batch.preprocess import clean_spectra, entropy_weight
    n = len(list_peaks_a)
    if not n:
        return []
    mz, intensity, offsets = clean_spectra([np.asarray(p, dtype=float) for p in list_peaks_a] +
                                           [np.asarray(p, dtype=float) for p in list_peaks_b],
                                           precursor_mz=None, noise_threshold=noise_threshold,
                                           min_peak_distance=2 * ms2_tolerance_in_da)
    weighted = entropy_weight(intensity, offsets)

    def prepared(i):
        return np.column_stack([mz[offsets[i]:offsets[i + 1]], weighted[offsets[i]:offsets[i + 1]]]).astype(float)

    return [entropy_similarity_prepared(prepared(i), prepared(n + i), ms2_tolerance_in_da) for i in range(n)]


def _cosine_prepared(s1, s2, mz_tolerance=0.01):
    """Greedy cosine on sum-normalized (k, 2) arrays, with sqrt intensity."""
    if len(s1) == 0 or len(s2) == 0:
        return 0.0
    a, b = np.sqrt(s1[:, 1]), np.sqrt(s2[:, 1])
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    ii, jj = _greedy_pairs(s1, s2, mz_tolerance, a[:, None] * b[None, :])
    return float(min(np.sum(a[ii] * b[jj]), 1.0))


def consensus_ms2_spectrum(members, mz_tolerance=0.01, min_fraction=0.5, max_peaks=50):
    """
    Build a consensus spectrum from a list of prepared (sum-normalized) peak arrays.
    Peaks from all members are grouped by m/z (gap <= mz_tolerance); a group is kept if
    found in >= min_fraction of members (all groups kept if <= 2 members).
    Consensus m/z is intensity-weighted mean; intensity is the mean over members (0 if absent).
    Returns (k, 2) array, sum-normalized, sorted by m/z.
    """
    n = len(members)
    if n == 1:
        return members[0]
    pooled = np.concatenate([np.column_stack([m, np.full(len(m), ii)]) for ii, m in enumerate(members)])
    pooled = pooled[np.argsort(pooled[:, 0])]
    breaks = np.where(np.diff(pooled[:, 0]) > mz_tolerance)[0] + 1
    min_count = 1 if n <= 2 else int(np.ceil(min_fraction * n))
    result = []
    for g in np.split(pooled, breaks):
        if len(np.unique(g[:, 2])) >= min_count:
            result.append((np.average(g[:, 0], weights=g[:, 1]), g[:, 1].sum() / n))
    if not result:
        # fall back to the leader spectrum
        return members[0]
    a = np.array(result)
    if max_peaks and len(a) > max_peaks:
        a = a[np.argsort(-a[:, 1])[:max_peaks]]
        a = a[np.argsort(a[:, 0])]
    a[:, 1] /= a[:, 1].sum()
    return a


def cluster_msms_spectra_greedy(list_ms2_spectra,
                                similarity_function=None,
                                mz_tolerance=0.01,
                                similarity_threshold=0.7,
                                rt_gap=None,
                                score='entropy',
                                min_fraction=0.5,
                                min_rel_intensity=0.01,
                                max_peaks=50):
    """
    Greedy (leader) clustering of MS/MS spectra with consensus representatives.

    Spectra are visited by descending total intensity. Each spectrum is compared to the leader
    (most intense member) of existing clusters whose RT range is within rt_gap; it joins the most
    similar cluster if score >= similarity_threshold, else starts a new cluster.
    Cost is O(n x clusters in RT window), so any list size is handled and no spectrum is dropped.

    Parameters
    ----------
    list_ms2_spectra : [{precursor_mz: float, rtime: float, peaks: [(mz, intensity), ...]}, ...]
    similarity_function : optional callable(peaks1, peaks2, mz_tolerance) -> (score, ...),
        applied to raw peaks; if None, built-in score is used.
    mz_tolerance : m/z tolerance (Da) for peak matching and consensus peak grouping.
    similarity_threshold : minimal similarity to join a cluster.
    rt_gap : seconds; spectra further than this from a cluster RT range are not compared.
        None means no RT constraint.
    score : 'entropy' (entropy similarity) or 'cosine' (sqrt-intensity cosine).
    min_fraction : fraction of members a fragment must be found in to enter the consensus.
    min_rel_intensity, max_peaks : peak cleaning before similarity.

    Returns
    -------
    labels : list of int
        Zero-indexed cluster label for each input spectrum (input order).
    representatives : list of dict
        One consensus spectrum per cluster; new dicts, input spectra are not modified.
        Keys: precursor_mz, rtime (intensity-weighted means), peaks (consensus, scaled to leader),
        cluster_size, member_rtimes, leader_rtime, samples (if input spectra have 'sample').
    """
    n = len(list_ms2_spectra)
    if n == 0:
        return [], []

    prepared = [_prepare_ms2_peaks(sp['peaks'], min_rel_intensity, max_peaks) for sp in list_ms2_spectra]
    if similarity_function is None:
        if score == 'entropy':
            sim_arrays = [_entropy_weighted(a) if len(a) else a for a in prepared]
            sim = entropy_similarity_prepared
        elif score == 'cosine':
            sim_arrays = prepared
            sim = _cosine_prepared
        else:
            raise ValueError("score must be 'entropy' or 'cosine'.")
    else:
        sim_arrays = [sp['peaks'] for sp in list_ms2_spectra]
        sim = lambda x, y, tol: similarity_function(x, y, tol)[0]

    totals = [sum(p[1] for p in sp['peaks']) for sp in list_ms2_spectra]
    order = sorted(range(n), key=lambda i: -totals[i])
    labels = [-1] * n
    clusters = []               # dict: leader, members, rt_lo, rt_hi
    for i in order:
        rt = list_ms2_spectra[i]['rtime']
        best, best_score = None, similarity_threshold
        for c, C in enumerate(clusters):
            if rt_gap is not None and not (C['rt_lo'] - rt_gap <= rt <= C['rt_hi'] + rt_gap):
                continue
            s = sim(sim_arrays[i], sim_arrays[C['leader']], mz_tolerance)
            if s >= best_score:
                best, best_score = c, s
        if best is None:
            clusters.append({'leader': i, 'members': [i], 'rt_lo': rt, 'rt_hi': rt})
            labels[i] = len(clusters) - 1
        else:
            C = clusters[best]
            C['members'].append(i)
            C['rt_lo'], C['rt_hi'] = min(C['rt_lo'], rt), max(C['rt_hi'], rt)
            labels[i] = best

    representatives = []
    for C in clusters:
        leader = list_ms2_spectra[C['leader']]
        members = [i for i in C['members'] if len(prepared[i])]
        rep = {k: v for k, v in leader.items() if k not in ('peaks', 'sample')}
        if len(members) <= 1 or len(prepared[C['leader']]) == 0:
            rep['peaks'] = [(mz, intensity) for mz, intensity in leader['peaks']]
        else:
            cons = consensus_ms2_spectrum([prepared[C['leader']]] + [prepared[i] for i in members
                                                                     if i != C['leader']],
                                          mz_tolerance, min_fraction, max_peaks)
            scale = max(p[1] for p in leader['peaks']) / cons[:, 1].max()
            rep['peaks'] = [(float(mz), int(round(intensity * scale))) for mz, intensity in cons]
        w = np.array([totals[i] for i in C['members']], dtype=float)
        w = w if w.sum() > 0 else None
        rep['precursor_mz'] = float(np.average([list_ms2_spectra[i]['precursor_mz'] for i in C['members']],
                                               weights=w))
        rep['rtime'] = float(np.average([list_ms2_spectra[i]['rtime'] for i in C['members']], weights=w))
        rep['leader_rtime'] = leader['rtime']
        rep['member_rtimes'] = sorted(round(list_ms2_spectra[i]['rtime'], 2) for i in C['members'])
        rep['cluster_size'] = len(C['members'])
        samples = sorted({list_ms2_spectra[i]['sample'] for i in C['members']
                          if 'sample' in list_ms2_spectra[i]})
        if samples:
            rep['samples'] = samples
        representatives.append(rep)

    return labels, representatives


def find_track_kde_peaks(sorted_list_rtimes,
                                  distance, wlen=100, relative_height=0.1,
                              ):
    """
    Run KDE and KDE peak detection for a large list.
    Default applied to a chromatogram (typically 200 ~ 2000 seconds).

    This is used to find precursor features among redundant MS/MS spectra on a mass track.
    Not always feasible to find good elution peaks in LC-MS/MS data.

    Returns list of rtimes of apex locations.
    """
    bandwidth = 0.5     # second
    from statsmodels.nonparametric.kde import KDEUnivariate
    kde = KDEUnivariate(sorted_list_rtimes)
    kde.fit(bw=bandwidth)
    threshold = relative_height * kde.density.max()
    prominence = 0.5 * threshold
    peaks, properties = find_peaks(kde.density,
                                height=threshold,
                                distance=distance,
                                prominence=prominence,
                                wlen=wlen,
                                )
    real_apexes = [kde.support[ii] for ii in peaks]
    return real_apexes


def group_ms2_by_precursor(list_ms2_spectra, mz_tolerance_ppm=5):
    """
    Group MS/MS spectra by precursor m/z, without m/z alignment.
    Spectra are sorted by precursor_mz; a new group starts where the gap to the previous
    precursor_mz exceeds mz_tolerance_ppm.

    Returns list of groups, each a list of spectra, in increasing precursor m/z.
    """
    if not list_ms2_spectra:
        return []
    sorted_spectra = sorted(list_ms2_spectra, key=lambda x: x['precursor_mz'])
    groups, current = [], [sorted_spectra[0]]
    for spec in sorted_spectra[1:]:
        prev = current[-1]['precursor_mz']
        if spec['precursor_mz'] - prev > prev * mz_tolerance_ppm * 1e-6:
            groups.append(current)
            current = [spec]
        else:
            current.append(spec)
    groups.append(current)
    return groups


def rt_cluster_msms(
        list_ms2_spectra, similarity_function,
        rt_gap=5, mz_tolerance=0.05, distance_threshold=0.8,
        switch_list_size=100, kde_peak_window=1,
        method='greedy', similarity_threshold=0.7, score='entropy'
        ):
    """
    Cluster MS/MS spectra on a mass track.

    method 'greedy' : cluster_msms_spectra_greedy, RT-windowed greedy clustering with consensus spectra.
        Uses similarity_threshold and score; distance_threshold, switch_list_size, kde_peak_window not used.
    method 'hcl' : first by RT proximity, then by cosine similarity (hierarchical) within each RT group;
        KDE peak extraction if more than switch_list_size spectra.

    list_ms2_spectra : [{precursor_mz: float, rtime: float, peaks: [(), ...]}, ...]
    rt_gap : spectra more than this many seconds apart start a new RT group.
    mz_tolerance : m/z tolerance for similarity_function.
    distance_threshold : cosine-distance cut for within-group clustering.
    kde_peak_window : window size to find representative spectrum around a KDE peak

    Returns list of representative spectra (one per cosine cluster).
    """
    if not list_ms2_spectra:
        return []

    if method == 'greedy':
        _, reps = cluster_msms_spectra_greedy(list_ms2_spectra, similarity_function,
                                              mz_tolerance=mz_tolerance,
                                              similarity_threshold=similarity_threshold,
                                              rt_gap=rt_gap, score=score)
        return sorted(reps, key=lambda x: x['rtime'])

    if len(list_ms2_spectra) == 1:
        list_ms2_spectra[0]['cluster_size'] = 1
        return list_ms2_spectra

    clustered_results = []
    sorted_spectra = sorted(list_ms2_spectra, key=lambda x: x['rtime'])
    rtimes = np.array([sp['rtime'] for sp in sorted_spectra])

    if len(list_ms2_spectra) <= switch_list_size:
        # Do similarity clustering on small input size
        breaks = np.where(np.diff(rtimes) > rt_gap)[0] + 1
        rt_groups = [sorted_spectra[s:e] for s, e in zip(
            [0] + breaks.tolist(), breaks.tolist() + [len(sorted_spectra)]
        )]
        for group in rt_groups:
            _, reps = cluster_msms_spectra(group, similarity_function, mz_tolerance=mz_tolerance,
                                        distance_threshold=distance_threshold)
            clustered_results.extend(reps)

    else:
        # Do kernel density detection on large input size
        peak_rtimes = find_track_kde_peaks(rtimes, distance=rt_gap)
        # Select one representative spectrum per peak, by most intensity among up to 10 spectra ~ peak position.
        for this_rt in peak_rtimes:
            left, right = this_rt - kde_peak_window, this_rt + kde_peak_window
            _group = [x for x in sorted_spectra if left < x['rtime'] < right]
            if _group:
                rep = max(_group, key=lambda x: sum(p[1] for p in x['peaks']))
                # negative value in cluster_size indicates from KDE extraction, not similarity clustering
                rep['cluster_size'] = -len(_group)
                clustered_results.append(rep)

    return clustered_results


def json_ms2_to_msp(records, outfile='test.msp'):
    """Convert a JSON list of MS/MS spectra to MSP format.

    Each entry in the JSON list becomes one MSP record. The m/z values are written with
    4 decimal places and intensities as integers, matching the convention used for
    high-resolution GC-MS data.
    records = json.load(open(infile))

    Parameters
    ----------
    infile : str
        Path to the input JSON file (list of pseudospectrum dicts with keys
        ``id``, ``rtime``, ``RI``, ``peaks``, ``annotation``, etc.).
    outfile : str, optional
        Path for the output MSP file.  Defaults to ``infile`` with ``.json``
        replaced by ``.msp``.

    Returns
    -------
    str
        Path of the written MSP file.
    """
    lines = []
    for entry in records:
        peaks = entry.get('peaks', [])
        if not peaks:
            peaks = entry.get('peaks_as_features', [])
        lines.append(f"ID: {entry.get('id', '')}")
        lines.append(f"PRECURSORMZ: {entry.get('precursor_mz', '')}")
        for key in ('sample', 'cluster_size', 'parent_masstrack_id', 'parent_masstrack_mz',
                    'precursor_group_id', 'precursor_group_mz'):
            if key in entry:
                lines.append(f"{key}: {entry[key]}")
        lines.append(f"RETENTIONTIME: {entry.get('rtime', '')}")
        lines.append(f"Num Peaks: {len(peaks)}")
        for mz, intensity in peaks:
            lines.append(f"{mz:.4f} {intensity:.4f}")
        lines.append("")   # blank line between records

    with open(outfile, 'w') as fh:
        fh.write('\n'.join(lines))


#
# ----------------------
#

def extract_ms2_from_file(infile, min_intensity=1000):
    """
    Extract ms2 spectra from mzML file, clean up and return as a list of spectra.

    """
    ms2_spectra = []
    ms_expt = pymzml.run.Reader(infile)
    for spec in ms_expt:
        if spec.ms_level == 2:
            precursor_mz = spec.selected_precursors[0]['mz']
            if precursor_mz is None:
                continue
            peaks = [(mz, intensity) for mz, intensity in spec.peaks('centroided')
                               if intensity >= min_intensity and mz < precursor_mz-1]    # excluding precursor ion
            if peaks:
                ms2_spectra.append(
                    {
                        'precursor_mz': precursor_mz,
                        'rtime': spec.scan_time_in_minutes() * 60,   # in seconds
                        # 'charge': spec.selected_precursors[0]['charge'],
                        'peaks': peaks
                    }
                )
    return ms2_spectra

def get_top_n_ms2_spectra(ms2_spectra, n=5):
    """
    Get top n MS2 spectra based on the number of peaks.

    Parameters
    ----------
    ms2_spectra : list
        A list of MS2 spectra.
    n : int
        The number of top MS2 spectra to return.

    Returns
    -------
    top_n_spectra : list
        A list of top n MS2 spectra.
    """
    if len(ms2_spectra) <= n:
        return ms2_spectra
    else:
        ms2_spectra = sorted(ms2_spectra, key=lambda x: len(x['peaks']), reverse=True)
        return ms2_spectra[:n]

def get_top_n_peaks(spectrum, n=50):
    """
    Get top n peaks from a spectrum based on intensity.

    Parameters
    ----------
    spectrum : list
        A list of (mz, intensity) tuples.
    n : int
        The number of top peaks to return.

    Returns
    -------
    top_n_peaks : list
        A list of top n (mz, intensity) tuples.
    """
    if len(spectrum) <= n:
        return spectrum
    else:
        spectrum = sorted(spectrum, key=lambda x: x[1], reverse=True)
        return spectrum[:n]

def get_best_ms2_spectrum(ms2_spectra):
    """
    Get the best MS2 spectrum based on the intensity of all peaks (better after filtering for top n).

    Parameters
    ----------
    ms2_spectra : list
        A list of MS2 spectra.

    Returns
    -------
    best_spectrum : dict
        The best MS2 spectrum.
    """
    if not ms2_spectra:
        return None
    ms2_spectra = sorted(ms2_spectra, key=lambda x: sum(p[1] for p in x['peaks']), reverse=True)
    return ms2_spectra[0]

# ~~~~~~~~~~

def get_matched_ms2_ms1(LCMS1_features, list_ms2_spectra, rt_tol=30, ppm_tol=5):
    """
    Get matched MS2 spectra for each LC-MS1 feature based on retention time and m/z tolerance.
    Similar to asari.tools.match_features.list_match_lcms_features

    Parameters
    ----------
    features : list
        A list of AlignedFeature objects.
    rt_tol : float
        The retention time tolerance in seconds.
    ppm_tol : float
        The m/z tolerance in parts per million (ppm).

    Returns
    -------
    features : list
        A list of AlignedFeature objects with matched MS2 spectra.
    """
    mz_mapped = complete_mass_paired_mapping([f['mz'] for f in LCMS1_features],
                                             [f['precursor_mz'] for f in list_ms2_spectra], std_ppm=ppm_tol)[0]
    matched = [x for x in mz_mapped if abs(LCMS1_features[x[0]]['rtime'] - list_ms2_spectra[x[1]]['rtime']) <= rt_tol]
    # select the best MS2 spectrum for each feature
    feature_to_ms2 = {}
    for f_idx, ms2_idx in matched:
        if f_idx not in feature_to_ms2:
            feature_to_ms2[f_idx] = []
        feature_to_ms2[f_idx].append(list_ms2_spectra[ms2_idx])
    for f_idx in feature_to_ms2:
        feature_to_ms2[f_idx] = (get_best_ms2_spectrum(feature_to_ms2[f_idx]), len(feature_to_ms2[f_idx]))

    result = []
    for k, v in feature_to_ms2.items():
        result.append((LCMS1_features[k]['id'], v))

    return result

def match_ms2files_to_features(ms1_fulltable, list_ms2_files,
                               rt_tol=30, ppm_tol=5, output_json="matched_ms2_spectra.json"
                               ):
    """Match MS2 spectra from multiple files to MS1 features, by rtime and precursor m/z."""
    with open(ms1_fulltable) as F:
        LCMS_features = read_features_from_asari_table(F.read())[1]
    # MS2 record is updated per file, to save memory
    master_dict = {}
    for ms2_file in list_ms2_files:
        print("Processing MS2 file: %s" %ms2_file)
        ms2_spectra = extract_ms2_from_file(ms2_file)
        print("  Extracted %d MS2 spectra" %len(ms2_spectra))
        matched = get_matched_ms2_ms1(LCMS_features, ms2_spectra, rt_tol=rt_tol, ppm_tol=ppm_tol)
        print("  Found %d features with matched MS2 spectra" %len(matched))
        for feature_id, (ms2, count) in matched:
            if feature_id not in master_dict:
                master_dict[feature_id] = (ms2, count)
            else:
                new_count = master_dict[feature_id][1] + count
                new_ms2 = get_best_ms2_spectrum([master_dict[feature_id][0], ms2])
                master_dict[feature_id] = (new_ms2, new_count)

    # trim
    for feature_id, pp in master_dict.items():
        master_dict[feature_id] = (get_top_n_peaks(pp[0], 20), pp[1])

    # export JSON
    with open(output_json, "w") as fout:
        json.dump(master_dict, fout, indent=2)

    return master_dict

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(
        description='Match MS2 spectra from mzML files to LC-MS1 features from Asari result table.'
        )
    parser.add_argument('ms1_fulltable', help='Asari feature table file (tsv format).')
    parser.add_argument('ms2_dir', help='Directory containing MS2 mzML files.')
    parser.add_argument('--rt_tol', type=float, default=30, help='Retention time tolerance in seconds (default: 30).')
    parser.add_argument('--ppm_tol', type=float, default=5, help='m/z tolerance in ppm (default: 5).')
    parser.add_argument('--output_json', type=str, default="matched_ms2_spectra.json", help='Output JSON file to save matched MS2 spectra (default: matched_ms2_spectra.json).')
    args = parser.parse_args()

    files = os.listdir(args.ms2_dir)
    ms2_files = [os.path.join(args.ms2_dir, f) for f in files if f.endswith(".mzML")]

    _d_ = match_ms2files_to_features(args.ms1_fulltable,
                                     ms2_files, rt_tol=args.rt_tol, ppm_tol=args.ppm_tol,
                                     output_json=args.output_json)
