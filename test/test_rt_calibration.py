import unittest
import numpy as np

from asari.chromatograms import rt_lowess_calibration, filter_rt_landmark_pairs


def _calibrate(pairs, n_sample, n_ref):
    good = [{'apex': a} for a, b in pairs]
    ref = [{'apex': b} for a, b in pairs]
    return rt_lowess_calibration(good, ref, list(range(n_sample)), list(range(n_ref)), 3, 'S', '')


class TestRtCalibration(unittest.TestCase):
    def test_constant_shift(self):
        pairs = [(s, s + 4) for s in range(20, 980, 20)]
        fwd, rev = _calibrate(pairs, 1000, 1000)
        self.assertTrue(all(abs(fwd.get(s, s) - (s + 4)) <= 1 for s in range(100, 900)))
        self.assertTrue(all(abs(rev.get(r, r) - (r - 4)) <= 1 for r in range(100, 900)))

    def test_different_scan_numbers(self):
        # sample at half the scan rate of the reference: ref scan = 2 x sample scan
        pairs = [(s, 2 * s) for s in range(10, 490, 10)]
        fwd, rev = _calibrate(pairs, 500, 1000)
        for s in (20, 250, 480, 495):             # incl. near the end, beyond last landmark
            self.assertLessEqual(abs(fwd.get(s, s) - 2 * s), 3, s)

    def test_monotonic(self):
        rng = np.random.default_rng(0)
        pairs = [(s, s + int(rng.integers(-3, 4))) for s in range(5, 300, 5)] + [(40, 120), (42, 125)]   # wrong pairs
        fwd, rev = _calibrate(pairs, 300, 300)
        mapped = [fwd.get(s, s) for s in range(300)]
        self.assertTrue(all(b >= a for a, b in zip(mapped, mapped[1:]) if 0 < a and b <= 299))
        inv = [rev.get(r, r) for r in range(300)]
        self.assertFalse(any(np.isnan(inv)))

    def test_filter_landmark_pairs(self):
        sample = list(np.arange(0, 300, 5.0))
        ref = [t + 2.0 for t in sample]
        ref[10] += 40          # wrong pair
        ref[30] -= 25          # wrong pair
        ref[20] += 3           # within window
        keep = filter_rt_landmark_pairs(sample, ref)
        self.assertNotIn(10, keep)
        self.assertNotIn(30, keep)
        self.assertIn(20, keep)
        self.assertEqual(len(keep), len(sample) - 2)
        self.assertEqual(filter_rt_landmark_pairs([1, 2], [50, 2]), [0, 1])     # too few to judge


if __name__ == '__main__':
    unittest.main()
