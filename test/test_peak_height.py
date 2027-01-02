"""
Option --peak_height: peak height per sample as intensity at the apex scan within the feature RT range,
in extra columns <sample>_peak_height (asari 2.1.23).
"""
import os
import tempfile
import unittest

import numpy as np
import pandas as pd

from asari.constructors import CompositeMap
from asari.default_parameters import PARAMETERS
from asari.gc_functions import read_feature_table_and_kovats
from asari.join import extract_sample_data_dict, read_feature_table
from asari.tools.file_io import PEAK_HEIGHT_SUFFIX, get_peak_height_columns, read_features_from_asari_table
from test_cli_params import _parameters
from test_sparse_composite import TestCompositeMapSparse as _Base, _composite_map

META = ['id_number', 'mz', 'rtime', 'rtime_left_base', 'rtime_right_base', 'parent_masstrack_id',
        'peak_area', 'cSelectivity', 'goodness_fitting', 'snr', 'detection_counts']


class TestPeakHeight(unittest.TestCase):
    def setUp(self):
        _Base.setUp(self)
        self.cmap = _composite_map(self.samples, self.mass_grid, self.width, self.satellites)
        rng = np.random.default_rng(7)
        self.cmap.FeatureList = []
        for ii in range(200):
            left = int(rng.integers(0, 48))
            self.cmap.FeatureList.append({'id_number': 'F%d' % ii, 'parent_masstrack_id': int(rng.choice(self.mass_grid.index)),
                                          'left_base': left, 'right_base': left + int(rng.integers(-2, 15))})

    def test_equals_apex_on_dense_track(self):
        """Same as the maximum on the decoded (and satellite-merged) mass track; 0 if no track or empty range."""
        def apex(x, left, right):
            segment = x[int(left): int(right) + 1]
            return segment.max() if len(segment) else 0
        satellite_row = list(self.satellites['S1'])[0]
        self.assertTrue(any(f['parent_masstrack_id'] == satellite_row for f in self.cmap.FeatureList))
        for S in self.samples:
            expected = np.array(self.cmap.extract_features_per_sample(S, apex), dtype=float)
            got = self.cmap.extract_peak_height_sparse(S)
            np.testing.assert_allclose(got, expected, rtol=1e-6)
            self.assertTrue((got > 0).any() and (got == 0).any())

    def test_feature_table(self):
        """Serial and parallel, all area methods: same heights, and areas as without the option."""
        names, P = [S.name for S in self.samples], self.cmap.experiment.parameters
        heights = []
        for method in ('sum', 'auc'):
            for cores in (1, 3):
                P.update({'multicores': cores, 'peak_area': method, 'peak_height': False})
                self.cmap.generate_feature_table()
                without = self.cmap.FeatureTable.copy()
                P['peak_height'] = True
                self.cmap.generate_feature_table()
                T = self.cmap.FeatureTable
                self.assertEqual(list(T.columns), list(without.columns) + [n + PEAK_HEIGHT_SUFFIX for n in names])
                self.assertTrue(T[without.columns].equals(without))
                heights.append(T[[n + PEAK_HEIGHT_SUFFIX for n in names]])
        for h in heights[1:]:
            self.assertTrue(h.equals(heights[0]))

    def test_merge_split_features(self):
        cols = ['id_number', 'mz', 'rtime', 'rtime_left_base', 'rtime_right_base', 'parent_masstrack_id', 'peak_area',
                'A', 'B', 'A_peak_height', 'B_peak_height']
        cmap = CompositeMap.__new__(CompositeMap)
        cmap.list_sample_names = ['A', 'B']
        cmap.experiment = type('E', (), {'parameters': {'mz_tolerance_ppm': 5}})()
        rows = [['F0', 200.0, 50.0, 45.0, 55.0, 1, 1000, 1000., 0., 300., 0.], ['F1', 200.0004, 50.5, 45.0, 55.0, 2, 200, 0., 200., 0., 80.]]
        cmap.FeatureTable = pd.DataFrame(rows, columns=cols)
        cmap.FeatureList = [dict(zip(cols[:7], r)) for r in rows]
        self.assertEqual(cmap.merge_split_features(), 1)
        self.assertEqual(cmap.FeatureTable.loc[0, cols[7:]].tolist(), [1000, 200, 300, 80])

    def test_readers_ignore_height_columns(self):
        row = ['F1', 100.0, 10.0, 9.0, 11.0, 1, 50, 1.0, 0.9, 5, 2]
        plain = pd.DataFrame([row + [20, 30]], columns=META + ['A', 'B'])
        full = pd.DataFrame([row + [20, 30, 4, 5]], columns=META + ['A', 'B', 'A_peak_height', 'B_peak_height'])
        with tempfile.TemporaryDirectory() as d:
            results = []
            for name, t in (('plain', plain), ('full', full)):
                f = os.path.join(d, name + '.tsv')
                t.to_csv(f, sep='\t', index=False)
                with open(f) as F:
                    n, features = read_features_from_asari_table(F.read())
                results.append((n, features, extract_sample_data_dict(f), read_feature_table(f)[1],
                                list(read_feature_table_and_kovats(f)[1].columns)))
            self.assertEqual(results[0], results[1])
            self.assertEqual(results[1][0], 2)

    def test_sample_named_like_a_height_column(self):
        self.assertEqual(get_peak_height_columns(['mz', 'X_peak_height', 'B']), [])      # no sample X: it is a sample

    def test_cli(self):
        self.assertFalse(PARAMETERS['peak_height'])
        self.assertFalse(_parameters([])['peak_height'])
        self.assertTrue(_parameters(['--peak_height', 'T'])['peak_height'])
        self.assertFalse(_parameters(['--peak_height', 'F'])['peak_height'])


if __name__ == '__main__':
    unittest.main()
