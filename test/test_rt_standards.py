import os
import tempfile
import unittest
import numpy as np

from asari.constructors import (read_rt_standards, find_peaks_in_window, find_peak_near_rtime,
                                consensus_rtime_offset)


def _track(n=300, peaks=((100, 1e6),), width=3):
    x = np.arange(n)
    return sum(h * np.exp(-((x - c) / width) ** 2) for c, h in peaks)


class TestReadRtStandards(unittest.TestCase):
    def _write(self, text, suffix):
        d = tempfile.mkdtemp()
        f = os.path.join(d, 'std' + suffix)
        open(f, 'w').write(text)
        return f

    def test_seconds_tsv(self):
        f = self._write("compound\tmz\trtime\nA\t100.1\t60\nB\tx\t70\nC\t200.2\t\n", '.tsv')
        self.assertEqual(read_rt_standards(f), [{'compound': 'A', 'mz': 100.1, 'rtime': 60.0}])

    def test_minutes_csv(self):
        f = self._write("Compound,mz,rtime_min\nA,100.1,1.5\n", '.csv')
        self.assertEqual(read_rt_standards(f), [{'compound': 'A', 'mz': 100.1, 'rtime': 90.0}])

    def test_missing_columns(self):
        f = self._write("compound\tmz\nA\t100.1\n", '.tsv')
        with self.assertRaises(ValueError):
            read_rt_standards(f)


class TestFindStandards(unittest.TestCase):
    rtimes = np.arange(300) * 1.0          # 1 s per scan

    def test_peaks_in_window(self):
        t = _track(peaks=((100, 1e6), (120, 5e5), (200, 1e6), (150, 5e4)))
        found = find_peaks_in_window(t, self.rtimes, 110, 30, 1e5)
        self.assertEqual([p['apex'] for p in found], [100, 120])          # 200 out of window, 150 too low

    def test_nearest_peak(self):
        t = _track(peaks=((100, 1e6), (120, 5e5)))
        self.assertEqual(find_peak_near_rtime(t, self.rtimes, 117, 30, 1e5)['apex'], 120)
        self.assertIsNone(find_peak_near_rtime(t, self.rtimes, 170, 30, 1e5))

    def test_consensus_offset(self):
        # true offset -8 s; std 1-3 also have a decoy candidate near 0
        deltas = [[-8.1, 0.5], [-7.9, -0.3], [-8.0], [-8.2, 12.0], [0.2], []]
        offset, n = consensus_rtime_offset(deltas)
        self.assertAlmostEqual(offset, -8.05, places=2)
        self.assertEqual(n, 4)
        self.assertEqual(consensus_rtime_offset([[], []]), (0.0, 0))


if __name__ == '__main__':
    unittest.main()
