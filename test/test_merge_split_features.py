import io
import contextlib
import unittest
from types import SimpleNamespace

import pandas as pd

from asari.constructors import CompositeMap


def _cmap(rows):
    cols = ['id_number', 'mz', 'rtime', 'rtime_left_base', 'rtime_right_base', 'parent_masstrack_id', 'peak_area', 'A', 'B', 'C']
    T = pd.DataFrame(rows, columns=cols)
    return SimpleNamespace(FeatureTable=T, FeatureList=T[cols[:7]].to_dict('records'), list_sample_names=['A', 'B', 'C'],
                           experiment=SimpleNamespace(parameters={'mz_tolerance_ppm': 5}))


def _merge(cmap):
    with contextlib.redirect_stdout(io.StringIO()):
        return CompositeMap.merge_split_features(cmap)


class TestMergeSplitFeatures(unittest.TestCase):
    def test_complementary_split_merged(self):
        cmap = _cmap([
            ['F0', 300.0, 100.0, 95, 105, 1, 900, 500, 400, 0],
            ['F1', 300.0009, 100.5, 96, 106, 2, 300, 0, 0, 300],     # same peak, other row, only sample C
            ['F2', 300.0009, 200.0, 195, 205, 2, 50, 20, 30, 0],     # other RT: kept
        ])
        self.assertEqual(_merge(cmap), 1)
        T = cmap.FeatureTable
        self.assertEqual(list(T['id_number']), ['F0', 'F2'])
        self.assertEqual(list(T.loc[0, ['A', 'B', 'C']]), [500, 400, 300])
        self.assertEqual(T.loc[0, 'peak_area'], 1200)
        self.assertEqual(T.loc[0, 'mz'], 300.0)
        self.assertEqual([F['id_number'] for F in cmap.FeatureList], ['F0', 'F2'])
        self.assertEqual(cmap.FeatureList[0]['peak_area'], 1200)

    def test_shared_sample_kept_apart(self):
        cmap = _cmap([['F0', 300.0, 100.0, 95, 105, 1, 900, 500, 400, 0],
                      ['F1', 300.0009, 100.5, 96, 106, 2, 300, 50, 0, 300]])
        self.assertEqual(_merge(cmap), 0)

    def test_same_row_or_far_not_merged(self):
        cmap = _cmap([['F0', 300.0, 100.0, 95, 105, 1, 900, 500, 0, 0],
                      ['F1', 300.0009, 100.5, 96, 106, 1, 300, 0, 0, 300],     # same row
                      ['F2', 300.003, 100.0, 95, 105, 3, 300, 0, 300, 0],      # 10 ppm
                      ['F3', 300.0005, 120.0, 115, 125, 4, 300, 0, 0, 300]])   # apex outside peak
        self.assertEqual(_merge(cmap), 0)

    def test_three_way(self):
        cmap = _cmap([['F0', 300.0, 100.0, 95, 105, 1, 900, 500, 0, 0],
                      ['F1', 300.0006, 100.0, 95, 105, 2, 300, 0, 300, 0],
                      ['F2', 300.0012, 100.0, 95, 105, 3, 200, 0, 0, 200]])
        self.assertEqual(_merge(cmap), 2)
        self.assertEqual(list(cmap.FeatureTable.loc[0, ['A', 'B', 'C']]), [500, 300, 200])


if __name__ == '__main__':
    unittest.main()
