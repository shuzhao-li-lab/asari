"""
Vectorized code paths must reproduce the original loops exactly:
build_remap_index vs remap_intensity_track, and compute_noise_by_flanks vs its list version.
"""
import unittest
import numpy as np

from asari.chromatograms import remap_intensity_track, build_remap_index, INTENSITY_DATA_TYPE
from asari.peaks import compute_noise_by_flanks


def _noise_by_flanks_list(peak, list_intensity, noise_data_points, min_intensity_threshold, old_noise_level):
    # original list implementation (asari <= 2.1.6)
    padding, N = 30, 100
    noise_data_points = sorted(list(noise_data_points) + [peak['apex']])
    center = noise_data_points.index(peak['apex'])
    use_index = noise_data_points[center-padding-N: center-padding] + \
                noise_data_points[center+padding: center+N+padding]
    if use_index:
        return max(min_intensity_threshold, (list_intensity[use_index]+1).mean())
    return old_noise_level


class TestRemapIndex(unittest.TestCase):
    def _check(self, rt_cal_dict, n_src, n_dst, seed=0):
        rng = np.random.default_rng(seed)
        dst, src = build_remap_index(rt_cal_dict, n_src, n_dst)
        self.assertEqual(len(set(dst.tolist())), dst.size)
        for _ in range(5):
            track = (rng.random(n_src) * 1e6).astype(INTENSITY_DATA_TYPE)
            expected = remap_intensity_track(track, np.zeros(n_dst, dtype=INTENSITY_DATA_TYPE), rt_cal_dict)
            new = np.zeros(n_dst, dtype=INTENSITY_DATA_TYPE)
            new[dst] = track[src]
            np.testing.assert_array_equal(new, expected)
            comp = (rng.random(n_dst) * 1e6).astype(INTENSITY_DATA_TYPE)
            comp_expected = comp + expected
            comp[dst] += track[src]
            np.testing.assert_array_equal(comp, comp_expected)

    def test_empty_dict(self):
        self._check({}, 80, 100)
        self._check({}, 100, 100)

    def test_shift_and_edge_cases(self):
        n = 120
        d = {k: k + 3.4 for k in range(n)}           # floats rounded, beyond-end skipped
        d.update({0: -2, 5: 7, 6: 7})                # negative index wraps, last write wins
        d[200] = 10                                  # source out of range: skipped
        d[7] = np.float64(9.6)                       # numpy float is a float
        d[8] = 1000                                  # destination out of range: skipped
        self._check(d, n, 130)
        self._check({k: max(0, k - 2) for k in range(n)}, n, n)


class TestNoiseByFlanks(unittest.TestCase):
    def test_against_list_version(self):
        rng = np.random.default_rng(3)
        for n in (50, 400, 3000):
            intensity = (rng.random(n) * 1e5).astype(INTENSITY_DATA_TYPE)
            scans = np.arange(n)
            mask = rng.random(n) > 0.3
            noise_points = scans[mask]
            for apex in list(rng.integers(0, n, 30)) + [0, n - 1]:
                peak = {'apex': int(apex)}
                expected = _noise_by_flanks_list(peak, intensity, list(noise_points), 100, 55.5)
                self.assertEqual(compute_noise_by_flanks(peak, intensity, noise_points, 100, 55.5), expected)
                self.assertEqual(compute_noise_by_flanks(peak, intensity, list(noise_points), 100, 55.5), expected)
        intensity = np.ones(10, dtype=INTENSITY_DATA_TYPE)
        self.assertEqual(compute_noise_by_flanks({'apex': 3}, intensity, [], 100, 55.5), 55.5)


if __name__ == '__main__':
    unittest.main()
