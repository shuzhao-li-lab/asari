"""
Peak shape evaluation (asari 2.1.10): gaussian_shape_grid (default, closed form) and the Gaussian fit.
"""
import unittest
import numpy as np

from asari.peaks import (audit_mass_track, gaussian_shape_grid, evaluate_peak_shapes, evaluate_gaussian_peak_on_intensity_list,
                         gaussian_function__, detect_evaluate_peaks_on_roi)


class TestPeakShape(unittest.TestCase):
    def test_exact_gaussian(self):
        xs, ys, apexes, sigmas = [], [], [], []
        for k, (n, sigma, shift) in enumerate(((15, 2.0, 0.0), (25, 3.5, 0.4), (12, 1.5, -0.3), (40, 6.0, 1.2))):
            x = np.arange(n) + 100 * k
            mu = x.mean() + shift
            xs.append(x); ys.append(gaussian_function__(x, 1e6, mu, sigma)); apexes.append(x[np.argmax(ys[-1])]); sigmas.append(sigma)
        goodness, sigma = gaussian_shape_grid(xs, ys, apexes)
        np.testing.assert_allclose(goodness, 1, atol=1e-6)
        np.testing.assert_allclose(sigma, sigmas, rtol=1e-3)

    def test_close_to_fit(self):
        rng = np.random.default_rng(3)
        items = []
        for _ in range(300):
            n = int(rng.integers(8, 30))
            y = gaussian_function__(np.arange(n), 1e6, n / 2 + rng.normal() * 1.5, 1 + rng.random() * n / 5)
            y = y * (1 + 0.15 * rng.normal(size=n)) + rng.random(n) * 1e5 * rng.random()
            apex = int(np.argmax(y))
            items.append((y, y[apex], apex, 0, n - 1))
        grid = np.array([g for g, _ in evaluate_peak_shapes(items, 'grid')])
        fit = np.array([g for g, _ in evaluate_peak_shapes(items, 'fit')])
        self.assertLess(np.median(np.abs(grid - fit)), 0.01)
        self.assertGreater(np.mean((grid > 0.5) == (fit > 0.5)), 0.97)

    def test_methods_and_edge_cases(self):
        y = gaussian_function__(np.arange(20), 5e5, 9.3, 2.5)
        item = (y, y[9], 9, 2, 17)
        self.assertEqual(evaluate_peak_shapes([item], 'fit'), [evaluate_gaussian_peak_on_intensity_list(*item)])
        self.assertEqual(evaluate_peak_shapes([], 'grid'), [])
        with self.assertRaises(ValueError):
            evaluate_peak_shapes([item], 'other')
        flat = np.ones(10)
        goodness, _ = gaussian_shape_grid([np.arange(10), np.arange(2)], [flat, flat[:2]], [5, 1])
        self.assertTrue((goodness == 0).all())          # constant intensity, fewer than 3 points

    def test_detect_on_roi_methods(self):
        x = np.arange(60)
        roi = gaussian_function__(x, 1e6, 20, 3) + gaussian_function__(x, 4e5, 42, 4)
        args = (roi, list(range(100, 160)), 1e4, 0.001, 3, 3e3, 25, 2, 0.5, 0.02, 100)
        for method in ('grid', 'fit'):
            peaks = detect_evaluate_peaks_on_roi(*args, shape_method=method)
            self.assertEqual([p['apex'] for p in peaks], [120, 142])
            self.assertTrue(all(p['goodness_fitting'] > 0.99 for p in peaks))



class TestAuditMassTrack(unittest.TestCase):
    """Cleaned intensities are not negative after baseline subtraction (asari 2.1.20)."""
    def test_nonnegative(self):
        rng = np.random.default_rng(3)
        x = np.arange(600)
        tracks = [
            rng.poisson(800, 600).astype(float),                                      # noisy baseline
            np.where(rng.random(600) < 0.4, 0, rng.poisson(5000, 600)).astype(float), # baseline with zeros
            2e6 + 5e3 * x + 1e7 * np.exp(-((x - 300) / 8) ** 2),                     # high median, detrended
            3e9 * np.exp(-((x - 200) / 6) ** 2) + rng.poisson(2e6, 600),               # rescaled
        ]
        for y in tracks:
            baseline, noise, scaling, min_height, cleaned = audit_mass_track(y, 3, 1000, 10000, 0.001)
            self.assertGreaterEqual(cleaned.min(), 0)
            self.assertEqual(len(cleaned), len(y))


if __name__ == '__main__':
    unittest.main()
