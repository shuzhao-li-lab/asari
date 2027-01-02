import unittest

import numpy as np

from asari.chromatograms import get_thousandth_bins_array, get_track_min_timepoints


class TestTrackMinTimepoints(unittest.TestCase):

    def test_half(self):
        self.assertEqual([get_track_min_timepoints(x) for x in (1, 2, 6, 8, 10)], [1, 1, 3, 4, 5])

    def test_narrow_peak_split_over_bins(self):
        """A peak of 7 scans at 2e5, m/z on both sides of a 0.001 bin edge: kept with half of min_timepoints, whole."""
        mz = np.array([200.0998, 200.1002, 200.0997, 200.1003, 200.0999, 200.1001, 200.1002])
        scan = np.arange(50, 57)
        intensity = np.array([1e4, 5e4, 1.5e5, 2e5, 1.5e5, 5e4, 1e4])
        self.assertEqual(len(list(get_thousandth_bins_array(mz, scan, intensity, 5, 6, 1e5))), 0)
        bins = list(get_thousandth_bins_array(mz, scan, intensity, 5, get_track_min_timepoints(6), 1e5))
        self.assertEqual(len(bins), 1)
        self.assertEqual(sorted(bins[0][1]), list(scan))

    def test_scattered_points_dropped(self):
        """Three points far apart in retention time are not a mass track."""
        bins = get_thousandth_bins_array(np.full(3, 200.1002), np.array([10, 200, 400]), np.full(3, 2e5), 5, 3, 1e5)
        self.assertEqual(len(list(bins)), 0)


if __name__ == '__main__':
    unittest.main()
