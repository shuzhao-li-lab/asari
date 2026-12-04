"""
Mass track binning (asari 2.1.9, one sort by m/z) must give the same mass tracks as the earlier
version (stable sort by 0.001 bin, then lexsort per bin by m/z, scan, intensity),
incl. ties in m/z and intensity and merged bins with small bins in between.
"""
import unittest
import numpy as np

from asari.chromatograms import (INTENSITY_DATA_TYPE, get_thousandth_bins_array, bin_to_mass_tracks_array,
                                 identify_mass_peaks_array, _single_track_from_arrays)


def _bins_v218(mz, scan, intensity, mz_tolerance_ppm=5, min_timepoints=5, min_peak_height=1000):
    # get_thousandth_bins_array of asari 2.1.8
    if not len(mz):
        return
    keys = (mz * 1000).astype(np.int64)
    order = np.argsort(keys, kind='stable')
    keys = keys[order]
    uniq, starts, counts = np.unique(keys, return_index=True, return_counts=True)
    keep = counts >= min_timepoints
    ks, starts, counts = uniq[keep], starts[keep], counts[keep]
    if not len(ks):
        return
    tol_ = 0.000001 * mz_tolerance_ppm
    delta = np.diff(ks)
    breaks = np.where(~((delta == 1) | (delta < tol_ * ks[1:])))[0] + 1
    check_max_len, min_check_val = 4 * min_timepoints, 2 + min_timepoints - 1
    for group in np.split(np.arange(len(ks)), breaks):
        idx = order[np.concatenate([np.arange(starts[g], starts[g] + counts[g]) for g in group])] \
            if len(group) > 1 else order[starts[group[0]]: starts[group[0]] + counts[group[0]]]
        bin_intensity = intensity[idx]
        if bin_intensity.max() < min_peak_height:
            continue
        bin_scan = scan[idx]
        if len(idx) < check_max_len:
            rts = np.sort(bin_scan)
            if (rts[min_timepoints - 1:] - rts[:len(rts) - min_timepoints + 1]).min() > min_check_val:
                continue
        yield mz[idx], bin_scan, bin_intensity


def _tracks_v218(mz, scan, intensity, rt_length, mz_tolerance_ppm=5):
    # bin_to_mass_tracks_array of asari 2.1.8
    order = np.lexsort((intensity, scan, mz))
    mz, scan, intensity = mz[order], scan[order], intensity[order]
    mz_tolerance = mz[0] * 0.000001 * mz_tolerance_ppm
    if mz[-1] - mz[0] < mz_tolerance * 2:
        return [_single_track_from_arrays(mz, scan, intensity, rt_length)]
    seeds = identify_mass_peaks_array(mz, mz_tolerance)
    if seeds is None:
        cut = int(np.argmax(np.diff(mz))) + 1
        clusters = [np.arange(cut), np.arange(cut, len(mz))]
    else:
        j = np.clip(np.searchsorted(seeds, mz), 1, len(seeds) - 1) if len(seeds) > 1 else np.zeros(len(mz), int)
        if len(seeds) > 1:
            lower_closer = np.abs(seeds[j - 1] - mz) <= np.abs(seeds[j] - mz)
            j = np.where(lower_closer, j - 1, j)
        by_seed = np.argsort(j, kind='stable')
        clusters = np.split(by_seed, np.searchsorted(j[by_seed], np.arange(1, len(seeds))))
    return [_single_track_from_arrays(mz[c], scan[c], intensity[c], rt_length) for c in clusters if len(c)]


def _all_tracks(bins, tracks, data, rt_length, ppm, min_timepoints, height):
    out = []
    for b in bins(*data, ppm, min_timepoints, height):
        out += tracks(*b, rt_length, ppm)
    return out


class TestMassTrackBinning(unittest.TestCase):
    def _data(self, seed, n_scans=200, n_ions=60, mz_range=(80, 1500), round_mz=None, round_intensity=None):
        rng = np.random.default_rng(seed)
        centers = np.sort(rng.uniform(*mz_range, n_ions))
        mz, scan, intensity = [], [], []
        for s in range(n_scans):
            present = rng.random(n_ions) < 0.6
            m = centers[present] * (1 + rng.normal(0, 3e-6, present.sum()))
            noise = rng.uniform(*mz_range, 30)                 # random noise points
            m = np.concatenate((m, noise))
            x = rng.lognormal(10, 2, len(m))
            if round_mz:
                m = np.round(m, round_mz)                        # ties in m/z
            if round_intensity:
                x = np.round(x, -round_intensity) + 1000         # ties in intensity
            o = np.argsort(m)                                   # spectra sorted by m/z, as in mzML
            mz.append(m[o]); intensity.append(x[o]); scan.append(np.full(len(m), s, dtype=np.int32))
        return (np.concatenate(mz), np.concatenate(scan), np.concatenate(intensity).astype(INTENSITY_DATA_TYPE))

    def test_same_tracks(self):
        cases = 0
        for seed in range(6):
            for round_mz, round_intensity in ((None, None), (4, None), (3, 4), (5, 5)):
                data = self._data(seed, round_mz=round_mz, round_intensity=round_intensity)
                for ppm, min_timepoints, height in ((5, 5, 1000), (50, 3, 100), (500, 5, 1e5)):
                    a = _all_tracks(_bins_v218, _tracks_v218, data, 200, ppm, min_timepoints, height)
                    b = _all_tracks(get_thousandth_bins_array, bin_to_mass_tracks_array, data, 200, ppm, min_timepoints, height)
                    self.assertEqual(len(a), len(b))
                    for p, q in zip(a, b):
                        self.assertEqual(p[0], q[0])
                        np.testing.assert_array_equal(p[1], q[1])
                    cases += len(a)
        self.assertGreater(cases, 1000)

    def test_unsorted_input_to_bin_to_mass_tracks(self):
        data = self._data(1, round_mz=4, round_intensity=4)
        for b in _bins_v218(*data, 50, 3, 100):
            p = _tracks_v218(*b, 200, 50)
            q = bin_to_mass_tracks_array(*b, 200, 50)       # bin not sorted by m/z
            self.assertEqual([t[0] for t in p], [t[0] for t in q])
            for x, y in zip(p, q):
                np.testing.assert_array_equal(x[1], y[1])


if __name__ == '__main__':
    unittest.main()
