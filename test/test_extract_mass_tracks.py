"""
Test chromatograms.extract_massTracks_ end to end on synthetic spectra (mzML reader mocked).
"""
import unittest
from unittest import mock

import numpy as np

import asari.chromatograms as C

N_SCANS = 40
PARAMS = dict(mz_tolerance_ppm=5, min_intensity=100, min_timepoints=5, min_peak_height=1e4)


class _Spec:
    def __init__(self, level, rt_min, mz=(), i=(), precursor=None, peaks=()):
        self.ms_level = level
        self._rt = rt_min
        self.mz = np.array(mz, dtype=np.float64)
        self.i = np.array(i, dtype=np.float64)
        self.selected_precursors = [{'mz': precursor}]
        self._peaks = list(peaks)

    def scan_time_in_minutes(self):
        return self._rt

    def peaks(self, kind):
        return self._peaks


class _Reader:
    def __init__(self, spectra):
        self.spectra = spectra
        self.info = {'start_time': '2026-01-02T03:04:05Z'}

    def __iter__(self):
        return iter(self.spectra)


def _height_A(s):
    return 1e6 * np.exp(-((s - 15) / 3) ** 2)


def _spectra():
    spectra = []
    for s in range(N_SCANS):
        mz, it = [], []
        if 10 <= s <= 20:       # A: trace at 150.0, scans 10-20, small m/z jitter within one 0.001 bin
            mz.append(150.0 + 1e-5 * (s % 3))
            it.append(_height_A(s))
        if s == 15:             # duplicate point of A in the same scan, lower intensity
            mz.append(150.00002)
            it.append(5e5)
        if 10 <= s <= 20:       # B: below min_peak_height
            mz.append(300.0)
            it.append(5e3)
        if 5 <= s <= 7:         # C: fewer than min_timepoints
            mz.append(450.0)
            it.append(1e6)
        if s % 5 == 0:          # D: scattered points, not consecutive scans
            mz.append(600.0)
            it.append(1e6)
        if 20 <= s <= 30:       # E1, E2 at 1500.000 and 1500.024 (16 ppm), bridged into one wide bin
            mz += [1500.0000, 1500.0240, 1500.0080 + 1e-4 * (s % 2), 1500.0160 + 1e-4 * (s % 2)]
            it += [8e5, 4e5, 2e3, 2e3]
        mz.append(700.0)        # below min_intensity
        it.append(50.0)
        order = np.argsort(mz)
        spectra.append(_Spec(1, s * 0.01, np.array(mz)[order], np.array(it)[order]))
        if s == 16:
            spectra.append(_Spec(2, s * 0.01 + 0.005, precursor=150.0,
                                 peaks=[(60.0, 5000.0), (90.0, 50.0), (149.5, 9000.0)]))
    return spectra


class TestExtractMassTracks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with mock.patch.object(C, 'read_mzml_spectra', lambda infile, collect: collect(_Reader(_spectra()))):
            cls.result = C.extract_massTracks_('synthetic.mzML', **PARAMS)
        cls.tracks = {round(float(mz), 3): t for mz, t in cls.result['tracks']}

    def test_tracks_found(self):
        # A, E1, E2 only; B (low), C (short), D (not consecutive) and below-min_intensity data excluded
        self.assertEqual(sorted(self.tracks), [150.0, 1500.0, 1500.024])

    def test_track_intensity(self):
        t = self.tracks[150.0]
        self.assertEqual(t.dtype, C.INTENSITY_DATA_TYPE)
        self.assertEqual(len(t), N_SCANS)
        self.assertEqual(np.flatnonzero(t).tolist(), list(range(10, 21)))
        expected = np.array([_height_A(s) for s in range(10, 21)], dtype=C.INTENSITY_DATA_TYPE)
        np.testing.assert_array_equal(t[10:21], expected)       # max of duplicates at scan 15

    def test_consensus_mz(self):
        mz = [m for m, _ in self.result['tracks'] if abs(m - 150) < 0.01][0]
        mzs = [150.0 + 1e-5 * (s % 3) for s in range(10, 21)] + [150.00002]
        self.assertAlmostEqual(mz, 0.5 * (np.median(mzs) + 150.0), places=9)   # 150.0 at max intensity

    def test_mz_clustering(self):
        # the bridged bin is split by nearest m/z seed; bridge points join E1 or E2 at lower intensity
        self.assertEqual(float(self.tracks[1500.0].max()), 8e5)
        self.assertEqual(float(self.tracks[1500.024].max()), 4e5)
        self.assertEqual(np.flatnonzero(self.tracks[1500.0]).tolist(), list(range(20, 31)))

    def test_scans_and_metadata(self):
        r = self.result
        self.assertEqual(r['rt_numbers'], list(range(N_SCANS)))
        np.testing.assert_allclose(r['rt_times'], [s * 0.6 for s in range(N_SCANS)])
        self.assertEqual(len(r['tic']), N_SCANS)
        # start_time is parsed as local time (used for sample order only), so compare the same way
        import datetime
        self.assertEqual(r['acquisition_time'], int(datetime.datetime.strptime(
            '2026-01-02T03:04:05Z', "%Y-%m-%dT%H:%M:%SZ").timestamp()))

    def test_ms2(self):
        ms2 = self.result['ms2_spectra']
        self.assertEqual(len(ms2), 1)
        self.assertEqual(ms2[0]['precursor_mz'], 150.0)
        self.assertAlmostEqual(ms2[0]['rtime'], 9.9)
        self.assertEqual(ms2[0]['peaks'], [(60.0, 5000)])   # below min_intensity and precursor region removed

    @staticmethod
    def _close_spectra():
        # four traces 0.0005 apart at m/z 100 (5 ppm)
        spectra = []
        for s in range(N_SCANS):
            mz, it = [], []
            if 10 <= s <= 25:
                for j in range(4):
                    mz.append(100.0 + j * 0.0005 + 1e-4 * ((s + j) % 3 - 1))
                    it.append(1e6 / (j + 1))
            order = np.argsort(mz)
            spectra.append(_Spec(1, s * 0.01, np.array(mz)[order], np.array(it)[order]))
        return spectra

    def test_merge_close_tracks(self):
        # the wide bin is split by m/z seeds, and resulting tracks within mz_tolerance_ppm are merged (summed)
        spectra = self._close_spectra()
        with mock.patch.object(C, 'read_mzml_spectra', lambda infile, collect: collect(_Reader(spectra))), \
                mock.patch.object(C, 'merge_two_mass_tracks', wraps=C.merge_two_mass_tracks) as merge:
            r = C.extract_massTracks_('close.mzML', **PARAMS)
        self.assertTrue(merge.called)
        mzs = sorted(float(m) for m, _ in r['tracks'])
        self.assertEqual(len(mzs), 2)
        self.assertTrue(all((b - a) / b * 1e6 > PARAMS['mz_tolerance_ppm'] for a, b in zip(mzs, mzs[1:])))

    def test_sparse_tracks(self):
        # sparse=True: (scan indices, values) of the same tracks, incl. merged close tracks; encoded data identical
        from asari.samples import encode_mass_tracks, encode_sparse_mass_tracks
        for spectra in (_spectra(), self._close_spectra()):
            with mock.patch.object(C, 'read_mzml_spectra', lambda infile, collect: collect(_Reader(spectra))):
                dense = C.extract_massTracks_('x.mzML', **PARAMS)
                sparse = C.extract_massTracks_('x.mzML', sparse=True, **PARAMS)
            self.assertEqual([t[0] for t in dense['tracks']], [t[0] for t in sparse['tracks']])
            n = len(dense['rt_numbers'])
            for (_, d), (_, (index, values)) in zip(dense['tracks'], sparse['tracks']):
                np.testing.assert_array_equal(np.flatnonzero(d), index)
                np.testing.assert_array_equal(d[index], values)
                self.assertEqual(values.dtype, d.dtype)
                self.assertEqual(C.sparse_track_max((index, values), n), d.max())
            meta = [{'id_number': ii, 'mz': t[0], 'ms2_spectra': []} for ii, t in enumerate(dense['tracks'])]
            a = encode_mass_tracks([dict(m, intensity=t[1]) for m, t in zip(meta, dense['tracks'])])
            b = encode_sparse_mass_tracks(meta, [t[1] for t in sparse['tracks']], n)
            self.assertEqual(a.keys(), b.keys())
            for k in a:
                if isinstance(a[k], np.ndarray):
                    np.testing.assert_array_equal(a[k], b[k]); self.assertEqual(a[k].dtype, b[k].dtype)
                else:
                    self.assertEqual(a[k], b[k])
        self.assertEqual(encode_sparse_mass_tracks([], [], 40)['rt_length'], encode_mass_tracks([])['rt_length'])

    def test_no_data(self):
        with mock.patch.object(C, 'read_mzml_spectra',
                               lambda infile, collect: collect(_Reader([_Spec(1, 0.0, [700.0], [50.0])]))):
            r = C.extract_massTracks_('empty.mzML', **PARAMS)
        self.assertEqual(r['tracks'], [])


if __name__ == '__main__':
    unittest.main()
