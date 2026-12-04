"""
Vectorized code paths must reproduce the original loops exactly:
build_remap_index vs remap_intensity_track, and compute_noise_by_flanks vs its list version.
"""
import unittest
from unittest.mock import patch

import numpy as np

from asari.chromatograms import remap_intensity_track, build_remap_index, INTENSITY_DATA_TYPE
from scipy.optimize import curve_fit
from asari.peaks import (compute_noise_by_flanks, fit_gaussian__, gaussian_function__,
                         evaluate_gaussian_peak_on_intensity_list, batch_deep_detect_elution_peaks,
                         stats_detect_elution_peaks, iter_peak_detection_parameters, get_ROIs)
from asari.utils import fork_process_shared, FORK_SHARED, bulk_process_files
from asari.peaks import _slice_with_inserted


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
    def test_selects_legacy_windows_without_inserting_apex(self):
        intensity = np.arange(1000, dtype=INTENSITY_DATA_TYPE) ** 2
        for count in (0, 29, 30, 31, 130, 131, 400):
            scans = np.arange(count, dtype=np.int64) * 2
            for apex in (0, 1, 28, 29, 30, 31, 59, 60, 61, 259, 260, 261, 798, 799):
                peak = {'apex': apex}
                expected = _noise_by_flanks_list(peak, intensity, scans, 100, 55.5)
                with self.subTest(count=count, apex=apex), patch.object(
                    np, 'insert', side_effect=AssertionError('The background scan array was copied')
                ):
                    self.assertEqual(compute_noise_by_flanks(peak, intensity, scans, 100, 55.5), expected)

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
        # sorted points given as known sorted
        self.assertEqual(compute_noise_by_flanks({'apex': 3}, intensity, np.arange(0, 10, 2), 0, 55.5, points_sorted=True),
                         _noise_by_flanks_list({'apex': 3}, intensity, list(range(0, 10, 2)), 0, 55.5))

    def test_slice_with_inserted(self):
        rng = np.random.default_rng(0)
        for m in (0, 1, 3, 30, 250):
            pts = np.sort(rng.choice(1000, m, replace=False)).astype(np.int64)
            for center in range(m + 1):
                full = np.insert(pts, center, 7777)
                for a in range(-m - 135, m + 135, 13):
                    for b in range(-m - 135, m + 135, 17):
                        np.testing.assert_array_equal(_slice_with_inserted(pts, center, 7777, a, b), full[a:b])


def _rois_loop(selected_scans, min_length):
    # original loop in stats_detect_elution_peaks (asari <= 2.1.7)
    ROIs = []
    tmp = [selected_scans[0]]
    for ii in selected_scans[1:]:
        if ii - tmp[-1] < 3:
            tmp += range(tmp[-1]+1, ii+1)
        else:
            ROIs.append(tmp)
            tmp = [ii]
    ROIs.append(tmp)
    return [r for r in ROIs if len(r) >= min_length]


class TestROIs(unittest.TestCase):
    def test_against_loop(self):
        rng = np.random.default_rng(4)
        cases = [np.array([0]), np.array([5]), np.array([0, 1, 2, 3, 4, 5]), np.array([0, 3, 6, 9]),
                 np.array([2, 4, 6, 8, 10, 12, 20, 21])]
        for n in (10, 100, 1000):
            for p in (0.2, 0.5, 0.9):
                cases.append(np.flatnonzero(rng.random(n) < p))
        for scans in cases:
            if not len(scans):
                continue
            for min_length in (1, 3, 5, 8):
                self.assertEqual(get_ROIs(scans, min_length), _rois_loop(scans, min_length))
        self.assertEqual(get_ROIs(np.array([], dtype=int), 1), [])


class TestGaussianFit(unittest.TestCase):
    def test_against_curve_fit(self):
        rng = np.random.default_rng(5)
        for _ in range(200):
            n = int(rng.integers(6, 40))
            xx = np.arange(n) + int(rng.integers(0, 500))
            a, mu, sigma = rng.random() * 1e6 + 1e3, xx.mean() + rng.normal() * 2, 1 + rng.random() * n / 4
            yy = gaussian_function__(xx, a, mu, sigma) * (1 + 0.1 * rng.normal(size=n)) + rng.random(n) * a * 0.05
            p0 = (yy.max(), xx[np.argmax(yy)], np.std(xx))
            expected = curve_fit(gaussian_function__, xx, yy, p0=list(p0))[0]
            got = fit_gaussian__(xx, yy, p0)
            np.testing.assert_allclose(got, expected, rtol=1e-5)

    def test_failures(self):
        with self.assertRaises(TypeError):                  # fewer points than parameters
            fit_gaussian__(np.arange(2), np.ones(2), (1, 0, 1))
        with self.assertRaises(ValueError):
            fit_gaussian__(np.arange(5), np.array([1, np.nan, 3, 2, 1]), (3, 2, 1))
        g, sigma = evaluate_gaussian_peak_on_intensity_list(np.ones(10), 1, 5, 4, 5)    # 2 points: no fit
        self.assertEqual(g, 0)


def _square(x):
    return x * x


def _batch_square(batch):
    return [FORK_SHARED['data'][ii] ** 2 for ii in batch]


class TestForkShared(unittest.TestCase):
    def test_order_and_cleanup(self):
        data = list(range(103))
        for cores in (1, 3):
            self.assertEqual(fork_process_shared(_batch_square, {'data': data}, len(data), cores),
                             [x ** 2 for x in data])
        self.assertEqual(fork_process_shared(_batch_square, {'data': []}, 0, 3), [])
        self.assertEqual(FORK_SHARED, {})

    def test_bulk_process_files_order(self):
        import tempfile, os
        with tempfile.TemporaryDirectory() as d:
            files = []
            for ii, size in enumerate((10, 5000, 300, 0, 70000)):
                f = os.path.join(d, 'f%d.txt' % ii)
                open(f, 'w').write('x' * size)
                files.append(f)
            files.append(os.path.join(d, 'missing.txt'))
            args = list(range(len(files)))
            self.assertEqual(bulk_process_files(_square, args, files, 3), [x * x for x in args])

    def test_peak_detection_parallel_equals_serial(self):
        rng = np.random.default_rng(2)
        xx = np.arange(300)
        tracks = []
        for ii in range(12):
            y = sum(gaussian_function__(xx, rng.random() * 1e7, rng.integers(20, 280), 2 + rng.random() * 4)
                    for _ in range(4)) + rng.random(300) * 1e3
            tracks.append({'id_number': ii, 'mz': 100.0 + ii, 'intensity': y.astype(INTENSITY_DATA_TYPE)})
        parameters = {'min_peak_height': 1e5, 'min_peak_ratio': 0.001, 'min_timepoints': 6, 'wlen': 25,
                      'signal_noise_ratio': 2, 'gaussian_shape': 0.5, 'min_prominence_threshold': 3e4,
                      'min_intensity_threshold': 1000, 'multicores': 3}
        serial = [p for job in iter_peak_detection_parameters(tracks, 300, parameters)
                  for p in stats_detect_elution_peaks(job)]
        self.assertTrue(len(serial) > 10)
        self.assertEqual(batch_deep_detect_elution_peaks(tracks, 300, parameters), serial)


if __name__ == '__main__':
    unittest.main()
