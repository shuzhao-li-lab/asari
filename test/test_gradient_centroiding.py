import io
import contextlib
import unittest
from types import SimpleNamespace

from asari.constructors import MassGrid


def _mg():
    mg = MassGrid.__new__(MassGrid)
    mg.experiment = SimpleNamespace(parameters={'mz_tolerance_ppm': 5})
    return mg


def _bins(tracks, step=2):
    with contextlib.redirect_stdout(io.StringIO()):
        return _mg().bin_track_mzs_gradient(tracks, gradient_step=step)


class TestGradientCentroiding(unittest.TestCase):
    def test_one_track_per_sample_per_bin(self):
        # sample 0 has two tracks 6 ppm apart that the old binning put in one bin
        tracks = [(300.0, 0, 0, 0), (300.0018, 1, 0, 1), (300.0009, 0, 1, 0), (300.0010, 0, 2, 0)]
        bins = _bins(tracks, step=10)
        for mz, members in bins:
            samples = [m[2] for m in members]
            self.assertEqual(len(samples), len(set(samples)))
        self.assertEqual(sum(len(m) for _, m in bins), 4)      # no track lost

    def test_strong_tracks_set_consensus(self):
        # tier 0 (strong) tracks at 300.0000/300.0002; weak tier 1 tracks at 300.0010 join, m/z unchanged
        tracks = [(300.0000, 0, 0, 0), (300.0002, 0, 1, 0),
                  (300.0010, 5, 2, 3), (300.0011, 5, 3, 3)]
        bins = _bins(tracks)
        self.assertEqual(len(bins), 1)
        self.assertAlmostEqual(bins[0][0], 300.0001)
        self.assertEqual(sorted(m[2] for m in bins[0][1]), [0, 1, 2, 3])

    def test_conflict_makes_new_bin(self):
        # weak track of sample 0 within tolerance, but sample 0 already in the bin: new bin
        tracks = [(300.0000, 0, 0, 0), (300.0002, 0, 1, 0), (300.0012, 7, 0, 3)]
        bins = _bins(tracks)
        self.assertEqual(len(bins), 2)
        self.assertEqual(sorted(len(m) for _, m in bins), [1, 2])

    def test_far_tracks_separate(self):
        tracks = [(100.0, 0, 0, 0), (200.0, 0, 1, 0), (100.0001, 1, 1, 3)]
        bins = sorted(_bins(tracks))
        self.assertEqual([len(m) for _, m in bins], [2, 1])


if __name__ == '__main__':
    unittest.main()
