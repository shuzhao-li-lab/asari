"""
Composite mass tracks and peak areas from sparse mass tracks (asari 2.1.8) must equal the dense calculations:
add_remapped_sparse_tracks, CompositeMap.build_composite_tracks (incl. satellite tracks),
CompositeMap.extract_peak_area_sum_sparse, SparseMassTracks, prefetch_sparse_masstracks.
"""
import io
import contextlib
import unittest
from types import SimpleNamespace
import numpy as np
import pandas as pd

from asari.chromatograms import (INTENSITY_DATA_TYPE, remap_intensity_track, build_remap_index,
                                 add_remapped_sparse_tracks)
from asari.constructors import CompositeMap
from asari.samples import SparseMassTracks, encode_mass_tracks, decode_mass_tracks, prefetch_sparse_masstracks


def _tracks(n_tracks, rt_length, seed, ms2=False):
    rng = np.random.default_rng(seed)
    tracks = []
    for ii in range(n_tracks):
        a = np.zeros(rt_length, dtype=INTENSITY_DATA_TYPE)
        k = rng.integers(0, rt_length // 2)
        a[rng.choice(rt_length, k, replace=False)] = (rng.random(k) * 1e7).astype(INTENSITY_DATA_TYPE)
        tracks.append({'id_number': ii, 'mz': 100 + ii,
                       'ms2_spectra': [{'rtime': 1.0, 'id': (seed, ii)}] if ms2 and ii % 3 == 0 else []})
        tracks[-1]['intensity'] = a
    return tracks


def _rt_cal(rt_length, width, seed):
    # stretches (a sample scan to two reference scans), compressions (skipped scans), shifts, out of range
    rng = np.random.default_rng(seed)
    x = np.arange(rt_length)
    y = np.round(x * 1.07 - 3 + 4 * np.sin(x / 9)).astype(int)
    d = {int(a): int(b) for a, b in zip(x, y) if a != b and 0 <= b < width}
    d[int(rng.integers(rt_length))] = width + 5           # out of range: skipped
    return d


class FakeSample(SimpleNamespace):
    def get_sparse_masstracks(self):
        return SparseMassTracks(encode_mass_tracks(self.tracks))

    def get_masstracks_and_anchors(self):
        return decode_mass_tracks(encode_mass_tracks(self.tracks))


class TestSparseMassTracks(unittest.TestCase):
    def test_indexing_equals_decode(self):
        tracks = _tracks(7, 40, 1)
        sparse = SparseMassTracks(encode_mass_tracks(tracks))
        self.assertEqual(len(sparse), 7)
        for ii in list(range(7)) + [-1, -7]:
            np.testing.assert_array_equal(sparse[ii]['intensity'], tracks[ii]['intensity'])
            self.assertEqual(sparse[ii]['intensity'].dtype, tracks[ii]['intensity'].dtype)
            self.assertEqual(sparse[ii]['id_number'], tracks[ii]['id_number'])
        with self.assertRaises(IndexError):
            sparse[7]
        self.assertEqual(len(SparseMassTracks(tracks)), 7)       # dense input is encoded

    def test_prefetch_order(self):
        samples = [FakeSample(name=str(ii), tracks=_tracks(3, 20, ii)) for ii in range(5)]
        got = [(s.name, t[1]['intensity'].sum()) for s, t in prefetch_sparse_masstracks(samples)]
        self.assertEqual(got, [(s.name, s.tracks[1]['intensity'].sum()) for s in samples])
        self.assertEqual(list(prefetch_sparse_masstracks([])), [])


class TestAddRemappedSparseTracks(unittest.TestCase):
    def test_equals_dense_remap(self):
        n_src, width, n_rows = 60, 70, 30
        tracks = _tracks(20, n_src, 2)
        sparse = SparseMassTracks(encode_mass_tracks(tracks))
        rng = np.random.default_rng(3)
        rows = list(rng.choice(n_rows, 15, replace=False))
        track_ids = list(rng.choice(20, 15, replace=False))
        for rt_cal in ({}, _rt_cal(n_src, width, 4)):
            dst, src = build_remap_index(rt_cal, n_src, width)
            base = (rng.random((n_rows, width)) * 1e6).astype(INTENSITY_DATA_TYPE)
            expected = base.copy()
            for r, t in zip(rows, track_ids):
                expected[r] += remap_intensity_track(tracks[t]['intensity'],
                                                     np.zeros(width, dtype=INTENSITY_DATA_TYPE), rt_cal)
            for chunk in (1, 7, 200000):
                got = base.copy()
                add_remapped_sparse_tracks(got, rows, track_ids, sparse.offsets, sparse.index, sparse.values,
                                           n_src, dst, src, chunk_size=chunk)
                np.testing.assert_array_equal(got, expected)


def _composite_map(samples, mass_grid, rt_length, satellites):
    cmap = CompositeMap.__new__(CompositeMap)
    cmap.experiment = SimpleNamespace(all_samples=samples, parameters={
        'cal_min_peak_height': 1e5, 'peak_number_rt_calibration': 15, 'num_lowess_iterations': 3,
        'max_retention_shift': None, 'rt_standards': None, 'precursor_features': False,
        'debug_rtime_align': False, 'rt_align_on': False, 'drop_unaligned_samples': False, 'peak_area': 'sum'})
    cmap.MassGrid = mass_grid
    cmap.rt_length = rt_length
    cmap.satellite_tracks = satellites
    cmap.set_RT_reference = lambda h: []
    cmap.export_rt_standards_report = lambda: None
    return cmap


class TestCompositeMapSparse(unittest.TestCase):
    def setUp(self):
        n_src, self.width, n_rows = 50, 58, 12
        self.samples = []
        for ii in range(3):
            self.samples.append(FakeSample(name='S%d' % ii, is_reference=ii == 0, is_rt_aligned=True,
                                           tracks=_tracks(10, n_src, 10 + ii, ms2=True),
                                           rt_cal_dict={} if ii == 0 else _rt_cal(n_src, self.width, ii),
                                           reverse_rt_cal_dict={} if ii == 0 else {5: 7, 6: 8, 30: 33, 40: -2}))
        rng = np.random.default_rng(5)
        grid = {'mz': np.arange(n_rows) + 100.0}
        for S in self.samples:
            col = np.full(n_rows, np.nan)
            col[rng.choice(n_rows, 8, replace=False)] = rng.choice(8, 8, replace=False)   # tracks 0..7 mapped
            grid[S.name] = col
        self.mass_grid = pd.DataFrame(grid, index=np.arange(n_rows) * 2 + 1)     # index ids != positions
        # satellites: tracks 8, 9 of S1 merged into a mapped row
        row = int(self.mass_grid.index[~np.isnan(self.mass_grid['S1'].to_numpy())][0])
        self.satellites = {'S1': {row: [8, 9]}}

    def test_build_composite_tracks(self):
        cmap = _composite_map(self.samples, self.mass_grid, self.width, self.satellites)
        cmap.build_composite_tracks()
        for row, k in enumerate(self.mass_grid.index):
            expected = np.zeros(self.width, dtype=INTENSITY_DATA_TYPE)
            for S in self.samples:
                t = self.mass_grid.loc[k, S.name]
                if not np.isnan(t):
                    track = CompositeMap.get_sample_track(cmap, S.name, S.tracks, k, t)
                    expected += remap_intensity_track(track['intensity'],
                                                      np.zeros(self.width, dtype=INTENSITY_DATA_TYPE), S.rt_cal_dict)
            got = cmap.composite_mass_tracks[k]
            np.testing.assert_array_equal(got['intensity'], expected)
            self.assertTrue(np.shares_memory(got['intensity'], cmap.composite_intensity))
            self.assertEqual(got['mz'], self.mass_grid.loc[k, 'mz'])
        # MS/MS spectra of mapped tracks and satellites, labeled by sample
        n_spectra = sum(len(t['ms2_spectra']) for t in cmap.composite_mass_tracks.values())
        expected_n = sum(len(CompositeMap.get_sample_track(cmap, S.name, S.tracks, k, t)['ms2_spectra'])
                         for S in self.samples for k, t in self.mass_grid[S.name].items() if not np.isnan(t))
        self.assertEqual(n_spectra, expected_n)
        self.assertTrue(all('sample' in sp for t in cmap.composite_mass_tracks.values() for sp in t['ms2_spectra']))

    def test_parallel_accumulation(self):
        # composite tracks by worker processes on row blocks (incl. satellite rows, staging overflow) equal serial
        import asari.constructors as C
        results = {}
        for label, cores, staging in (('serial', 1, None), ('parallel', 3, None), ('overflow', 3, 1)):
            cmap = _composite_map(self.samples, self.mass_grid, self.width, self.satellites)
            cmap.experiment.parameters['multicores'] = cores
            original = C._staging_bytes
            if staging is not None:
                C._staging_bytes = lambda *a: staging          # no sample fits: added in the main process
            try:
                cmap.build_composite_tracks()
            finally:
                C._staging_bytes = original
            results[label] = (cmap.composite_intensity.copy(),
                              {k: [sp['id'] for sp in t['ms2_spectra']] for k, t in cmap.composite_mass_tracks.items()})
        for label in ('parallel', 'overflow'):
            np.testing.assert_array_equal(results[label][0], results['serial'][0])
            self.assertEqual(results[label][1], results['serial'][1])
        self.assertGreater(results['serial'][0].sum(), 0)

    def test_parallel_rt_calibration(self):
        # calibrate_sample_RT in forked workers: results, rt_standards_records and log applied in sample order
        def fake_calibrate(cmap, SM, tracks, calibration_fuction=None, **kwargs):
            n = int(SM.name[1:])
            SM.rt_cal_dict = {k: k + n for k in range(5)}
            SM.reverse_rt_cal_dict = {k + n: k for k in range(5)}
            SM.rt_landmarks, SM.is_rt_aligned = [n, len(tracks)], n % 2 == 1
            cmap.rt_standards_records.append({'sample': SM.name, 'n_tracks': len(tracks)})
            print("\tgood_landmark_peaks: ", n)

        outputs = []
        for cores in (1, 3):
            samples = [FakeSample(name='S%d' % ii, is_reference=ii == 0, is_rt_aligned=ii == 0,
                                  tracks=_tracks(5, 50, ii), rt_cal_dict={}, reverse_rt_cal_dict={},
                                  rt_landmarks=[])
                       for ii in range(6)]
            grid = pd.DataFrame(dict({'mz': [100.0, 101.0]}, **{S.name: [0, 1] for S in samples}), index=[1, 3])
            cmap = _composite_map(samples, grid, 58, {})
            cmap.experiment.parameters.update({'rt_align_on': True, 'multicores': cores})
            cmap.calibrate_sample_RT = lambda SM, tracks, **kw: fake_calibrate(cmap, SM, tracks, **kw)
            log = io.StringIO()
            with contextlib.redirect_stdout(log):
                cmap.build_composite_tracks()
            outputs.append(([(S.rt_cal_dict, S.reverse_rt_cal_dict, S.rt_landmarks, S.is_rt_aligned) for S in samples],
                            cmap.rt_standards_records, log.getvalue()))
        self.assertEqual(outputs[0], outputs[1])
        self.assertEqual([r['sample'] for r in outputs[1][1]], ['S%d' % ii for ii in range(1, 6)])
        self.assertEqual(outputs[1][0][3][2], [3, 5])

    def test_extract_peak_area_sum_sparse(self):
        cmap = _composite_map(self.samples, self.mass_grid, self.width, self.satellites)
        rng = np.random.default_rng(7)
        cmap.FeatureList = []
        for ii in range(60):
            left = int(rng.integers(0, 48))
            right = left + int(rng.integers(-2, 15))         # incl. empty and beyond track end
            cmap.FeatureList.append({'id_number': 'F%d' % ii, 'parent_masstrack_id': int(rng.choice(self.mass_grid.index)),
                                     'left_base': left, 'right_base': right})
        cmap.FeatureList.append({'id_number': 'Fneg', 'parent_masstrack_id': int(self.mass_grid.index[0]),
                                 'left_base': 40, 'right_base': 45})     # reverse maps 40 -> -2
        f64_sum = lambda x, left, right: x[int(left): int(right) + 1].sum(dtype=np.float64)
        features = cmap.get_feature_index_arrays()
        for S in self.samples:
            expected = np.array(CompositeMap.extract_features_per_sample(cmap, S, f64_sum), dtype=np.float64)
            got = cmap.extract_peak_area_sum_sparse(S, S.get_sparse_masstracks(), features)
            np.testing.assert_allclose(got, expected, rtol=1e-12, atol=1e-6)
            np.testing.assert_allclose(cmap.extract_peak_area_sum_sparse(S), expected, rtol=1e-12, atol=1e-6)
        # generate_feature_table: serial (sparse path for 'sum') and parallel samples give the same table
        tables = {}
        for cores in (1, 3):
            for method in ('sum', 'auc'):
                cmap.experiment.parameters.update({'multicores': cores, 'peak_area': method})
                cmap.generate_feature_table()
                tables[(cores, method)] = cmap.FeatureTable.copy()
        self.assertTrue(tables[(1, 'sum')].equals(tables[(3, 'sum')]))
        self.assertTrue(tables[(1, 'auc')].equals(tables[(3, 'auc')]))
        cmap.experiment.parameters.update({'multicores': 1, 'peak_area': 'sum'})
        cmap.generate_feature_table()
        for S in self.samples:
            np.testing.assert_allclose(cmap.FeatureTable[S.name].to_numpy(),
                                       CompositeMap.extract_features_per_sample(cmap, S, f64_sum), rtol=1e-12)


if __name__ == '__main__':
    unittest.main()
