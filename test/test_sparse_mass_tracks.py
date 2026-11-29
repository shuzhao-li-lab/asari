import pickle
import unittest
import numpy as np

from asari.samples import encode_mass_tracks, decode_mass_tracks


class TestSparseMassTracks(unittest.TestCase):
    def _tracks(self, rt_length=50, n=4):
        rng = np.random.default_rng(1)
        tracks = []
        for ii in range(n):
            a = np.zeros(rt_length, dtype=np.float32)
            a[rng.integers(0, rt_length, 8)] = rng.random(8).astype(np.float32) * 1e6
            tracks.append({'id_number': ii, 'mz': 100.0 + ii, 'intensity': a, 'ms2_spectra': [{'x': ii}]})
        tracks.append({'id_number': n, 'mz': 200.0, 'intensity': np.zeros(rt_length, np.float32), 'ms2_spectra': []})
        return tracks

    def _check(self, tracks):
        decoded = decode_mass_tracks(pickle.loads(pickle.dumps(encode_mass_tracks(tracks))))
        self.assertEqual(len(decoded), len(tracks))
        for d, t in zip(decoded, tracks):
            np.testing.assert_array_equal(d['intensity'], t['intensity'])
            self.assertEqual(d['intensity'].dtype, t['intensity'].dtype)
            self.assertEqual({k: v for k, v in d.items() if k != 'intensity'},
                             {k: v for k, v in t.items() if k != 'intensity'})

    def test_roundtrip(self):
        self._check(self._tracks())

    def test_long_runs_int32_index(self):
        tracks = self._tracks(rt_length=70000, n=2)
        self.assertEqual(encode_mass_tracks(tracks)['index'].dtype, np.int32)
        self._check(tracks)

    def test_empty(self):
        self.assertEqual(decode_mass_tracks(encode_mass_tracks([])), [])

    def test_dense_passthrough(self):
        tracks = self._tracks()
        self.assertIs(decode_mass_tracks(tracks), tracks)


if __name__ == '__main__':
    unittest.main()
