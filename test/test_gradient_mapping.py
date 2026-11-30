import io
import contextlib
import unittest
import numpy as np

from asari.mass_functions import (landmark_guided_mapping, landmark_guided_gradient_mapping,
                                  complete_mass_paired_mapping)


def _synthetic(n, seed=1):
    """Reference m/z list and a sample sharing 80% of tracks (~1 ppm noise) plus 20% new tracks.
    Returns lists, landmarks, intensities and the true reference index of each sample track (-1 if new)."""
    rng = np.random.default_rng(seed)
    ref = np.sort(rng.uniform(80, 1000, n))
    i1 = rng.lognormal(10, 2, n)
    keep = np.flatnonzero(rng.random(n) > 0.2)
    new = rng.uniform(80, 1000, n // 5)
    sm = np.concatenate([ref[keep] * (1 + rng.normal(0, 1e-6, len(keep))), new])
    truth = np.concatenate([keep, -np.ones(len(new), int)])
    i2 = np.concatenate([i1[keep] * rng.lognormal(0, 0.5, len(keep)), rng.lognormal(8, 2, len(new))])
    o = np.argsort(sm)
    return (ref.tolist(), list(range(0, n, 20)), i1,
            sm[o].tolist(), list(range(0, len(sm), 20)), i2[o], truth[o])


def _quiet(f, *args, **kw):
    with contextlib.redirect_stdout(io.StringIO()):
        return f(*args, **kw)


class TestGradientMapping(unittest.TestCase):
    def test_equal_intensities_close_to_closest_mapping(self):
        # with equal intensities, ties go to the closer m/z: nearly the same as landmark_guided_mapping
        ref, lm1, i1, sm, lm2, i2, _ = _synthetic(3000)
        a = _quiet(landmark_guided_mapping, list(ref), list(lm1), list(sm), list(lm2), correction_tolerance_ppm=100)
        b = _quiet(landmark_guided_gradient_mapping, list(ref), list(lm1), np.ones(len(ref)), list(sm), list(lm2),
                   np.ones(len(sm)), correction_tolerance_ppm=100, gradient_step=10**6, satellite_ratio=0)
        pa = {(r, x) for r, x in enumerate(a[1]) if x is not None and r < len(ref)}
        pb = {(r, x) for r, x in enumerate(b[1]) if x is not None and r < len(ref)}
        self.assertGreater(len(pa & pb) / len(pa), 0.995)

    def test_auto_gradient_step(self):
        from asari.mass_functions import auto_gradient_step
        self.assertEqual([auto_gradient_step(n) for n in (0, 2500, 5000, 7500, 25000, 200000)],
                         [500, 500, 1000, 1500, 5000, 5000])

    def test_intensity_priority_mapping(self):
        from asari.mass_functions import intensity_priority_mapping
        # one ref row, two sample tracks within 5 ppm: stronger wins although farther
        self.assertEqual(intensity_priority_mapping([300.0], [1], [300.0002, 300.0009], [10, 100]), [(0, 1)])
        # equal intensities: closer wins
        self.assertEqual(intensity_priority_mapping([300.0], [1], [300.0002, 300.0009], [10, 10]), [(0, 0)])
        # one sample track, two ref rows: stronger ref row wins
        self.assertEqual(intensity_priority_mapping([300.0, 300.0012], [5, 50], [300.0004], [1]), [(1, 0)])
        # one-to-one, out of tolerance not mapped, unsorted input
        self.assertEqual(sorted(intensity_priority_mapping([500.0, 100.0], [1, 1], [100.0002, 500.01], [1, 1])), [(1, 0)])
        self.assertEqual(intensity_priority_mapping([], [], [100.0], [1]), [])

    def test_high_intensity_first(self):
        # strong ref 300.0000 should map to strong 300.0009, not to weak but closer 300.0002
        r = _quiet(landmark_guided_gradient_mapping, [100.0, 300.0], [], [1e6, 1e8],
                   [100.0, 300.0002, 300.0009], [], [1e6, 1e3, 1e8], gradient_step=2)
        mzlist, map2, _, _, intensities, satellites = r
        self.assertEqual(map2[:2], [0, 2])
        self.assertEqual(len(map2), 2)                          # weak track 300.0002 is not a new row
        self.assertEqual(satellites, {1: [1]})                  # but a satellite of row 1
        self.assertEqual(intensities, [1e6, 1e8])
        self.assertAlmostEqual(mzlist[1], 300.00045)

    def test_satellite_only_if_weak(self):
        # two tracks near 300.0 in one tier, the weaker at 50%: closer maps, the other is a new row
        r = _quiet(landmark_guided_gradient_mapping, [100.0, 300.0], [], [1e6, 1e8],
                   [100.0, 300.0002, 300.0009], [], [1e6, 5e7, 1e8], gradient_step=10)
        self.assertEqual(r[1], [0, 1, 2])
        self.assertEqual(r[5], {})
        # outside std_ppm of the mapped row: new row
        r = _quiet(landmark_guided_gradient_mapping, [100.0, 300.0], [], [1e6, 1e8],
                   [100.0, 300.0020, 300.0009], [], [1e6, 1e3, 1e8], gradient_step=2)
        self.assertEqual(r[5], {})
        self.assertEqual(len(r[1]), 3)
        # satellites disabled
        r = _quiet(landmark_guided_gradient_mapping, [100.0, 300.0], [], [1e6, 1e8],
                   [100.0, 300.0002, 300.0009], [], [1e6, 1e3, 1e8], gradient_step=2, satellite_ratio=0)
        self.assertEqual((r[1], r[5]), ([0, 2, 1], {}))

    def test_get_sample_track_merges_satellites(self):
        from types import SimpleNamespace
        from asari.constructors import CompositeMap
        tracks = [{'id_number': 0, 'mz': 300.0, 'intensity': np.array([0, 5, 9, 5, 0], np.float32), 'ms2_spectra': ['a']},
                  {'id_number': 1, 'mz': 300.0012, 'intensity': np.array([0, 0, 1, 1, 0], np.float32), 'ms2_spectra': ['b']}]
        cmap = SimpleNamespace(satellite_tracks={'S1': {7: [1]}})
        merged = CompositeMap.get_sample_track(cmap, 'S1', tracks, 7, 0)
        np.testing.assert_array_equal(merged['intensity'], [0, 5, 10, 6, 0])
        self.assertEqual(merged['ms2_spectra'], ['a', 'b'])
        self.assertIs(CompositeMap.get_sample_track(cmap, 'S1', tracks, 8, 0), tracks[0])     # no satellite
        self.assertIs(CompositeMap.get_sample_track(cmap, 'S2', tracks, 7, 0), tracks[0])
        np.testing.assert_array_equal(tracks[0]['intensity'], [0, 5, 9, 5, 0])                # not modified

    def test_accuracy_large(self):
        n = 20000
        ref, lm1, i1, sm, lm2, i2, truth = _synthetic(n)
        r = _quiet(landmark_guided_gradient_mapping, list(ref), list(lm1), i1, list(sm), list(lm2), i2)
        pairs = [(a, b) for a, b in enumerate(r[1][:n]) if b is not None]
        correct = sum(truth[b] == a for a, b in pairs)
        self.assertGreater(correct / len(pairs), 0.95)
        self.assertGreater(correct / (truth >= 0).sum(), 0.95)
        self.assertEqual(len(r[0]), len(r[1]))
        self.assertEqual(len(r[0]), len(r[4]))
        # every sample track appears exactly once, mapped, new row or satellite
        used = [b for b in r[1] if b is not None] + [jj for v in r[5].values() for jj in v]
        self.assertEqual(sorted(used), list(range(len(sm))))

    def test_complete_mapping_singletons(self):
        mapped, u1, u2 = complete_mass_paired_mapping([100.0, 200.0, 300.0], [100.0001, 250.0, 300.0002])
        self.assertEqual(mapped, [(0, 0), (2, 2)])
        self.assertEqual((u1, u2), ([1], [1]))


if __name__ == '__main__':
    unittest.main()
