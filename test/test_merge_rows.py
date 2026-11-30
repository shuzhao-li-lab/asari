import io
import contextlib
import unittest
from types import SimpleNamespace

import numpy as np
import pandas as pd

from asari.constructors import MassGrid


def _grid(rows):
    """rows: list of (mz, {sample: track_id})"""
    samples = ['A', 'B', 'C']
    G = pd.DataFrame([[mz] + [d.get(s) for s in samples] for mz, d in rows], columns=['mz'] + samples)
    return SimpleNamespace(MassGrid=G, _mz_landmarks_=[], satellite_tracks={}, _ref_intensities=None)


def _merge(mg, ppm=5):
    with contextlib.redirect_stdout(io.StringIO()):
        return MassGrid.merge_complementary_rows(mg, ppm)


class TestMergeComplementaryRows(unittest.TestCase):
    def test_complementary_rows_merged(self):
        mg = _grid([(100.0, {'A': 0, 'B': 0}), (300.0, {'A': 1}), (300.0009, {'C': 5}), (500.0, {'A': 2})])
        mg._mz_landmarks_ = [2, 3]
        mg.satellite_tracks = {'C': {2: [9]}}
        mg._ref_intensities = [1.0, 10.0, 30.0, 5.0]
        self.assertEqual(_merge(mg), 1)
        G = mg.MassGrid
        self.assertEqual(len(G), 3)
        self.assertEqual(list(G.loc[1, ['A', 'B', 'C']]), [1, None, 5])
        self.assertAlmostEqual(G.loc[1, 'mz'], 300.00045)
        self.assertEqual(mg._mz_landmarks_, [1, 2])
        self.assertEqual(mg.satellite_tracks, {'C': {1: [9]}})
        self.assertEqual(mg._ref_intensities, [1.0, 30.0, 5.0])

    def test_shared_sample_not_merged(self):
        mg = _grid([(300.0, {'A': 1}), (300.0009, {'A': 2, 'C': 5})])
        self.assertEqual(_merge(mg), 0)
        self.assertEqual(len(mg.MassGrid), 2)

    def test_out_of_tolerance_not_merged(self):
        mg = _grid([(300.0, {'A': 1}), (300.003, {'C': 5})])
        self.assertEqual(_merge(mg), 0)

    def test_chain_of_three(self):
        mg = _grid([(300.0, {'A': 1}), (300.0006, {'B': 2}), (300.0012, {'C': 3})])
        self.assertEqual(_merge(mg), 2)
        self.assertEqual(list(mg.MassGrid.loc[0, ['A', 'B', 'C']]), [1, 2, 3])


if __name__ == '__main__':
    unittest.main()
