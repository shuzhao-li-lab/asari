import os
import io
import json
import tempfile
import contextlib
import unittest
import numpy as np
import pandas as pd

from asari.join import match_features_rtmz, join_tables_rtmz, join_result_to_feature_table


def _table(path, features, samples):
    rows = []
    for ii, (mz, rt, values) in enumerate(features):
        rows.append([f'F{ii}', mz, rt, rt - 2, rt + 2, ii, sum(values), 1.0, 0.9, 10, sum(v > 1 for v in values)] + list(values))
    cols = ['id_number', 'mz', 'rtime', 'rtime_left_base', 'rtime_right_base', 'parent_masstrack_id', 'peak_area',
            'cSelectivity', 'goodness_fitting', 'snr', 'detection_counts'] + samples
    pd.DataFrame(rows, columns=cols).to_csv(path, sep='\t', index=False)


class TestJoinRtmz(unittest.TestCase):
    def test_match_one_to_one_closest(self):
        # ref 0 at 100.0/60 s; feature 0 closer than feature 1; feature 2 out of rt tolerance
        m = match_features_rtmz([100.0, 200.0], [60, 120], [100.0002, 100.0001, 200.0], [61, 65, 150], 5, 10)
        self.assertEqual(sorted(m), [(0, 0)])
        self.assertEqual(match_features_rtmz([], [], [1.0], [1.0]), [])

    def test_join_tables(self):
        d = tempfile.mkdtemp()
        os.makedirs(os.path.join(d, 'a')); os.makedirs(os.path.join(d, 'b'))
        a, b = os.path.join(d, 'a', 'Feature_table.tsv'), os.path.join(d, 'b', 'Feature_table.tsv')
        _table(a, [(100.0, 60, [10, 20, 30]), (150.0, 90, [5, 5, 5])], ['S1', 'S2', 'S3'])
        _table(b, [(100.0003, 62, [40, 50]), (300.0, 30, [7, 0]), (400.0, 30, [0, 1])],
               ['S4', 'S1'])          # S1 duplicated name; m/z 400 detected in no sample, excluded
        lst = os.path.join(d, 'list.txt')
        open(lst, 'w').write(f"{a}\n{b}\n")
        params = {'outdir': d, 'project_name': 't', 'mz_tolerance_ppm': 5, 'lc_rt_tolerance': 10, 'workflow': 'LC'}
        with contextlib.redirect_stdout(io.StringIO()):
            out = join_tables_rtmz(lst, params)
        t = pd.read_csv(out, sep='\t')
        self.assertEqual(len(t), 3)
        self.assertEqual(list(t.columns[11:]), ['S1', 'S2', 'S3', 'S4', 'S1__table2'])
        row = t[t.mz.round(3) == 100.0].iloc[0]
        self.assertEqual(list(row[['S1', 'S2', 'S3', 'S4', 'S1__table2']]), [10, 20, 30, 40, 50])
        self.assertEqual(row['peak_area'], 150)
        self.assertEqual(row['rtime'], 62)               # from the strongest member
        self.assertEqual(list(t[t.mz == 300.0].iloc[0][['S1', 'S4']]), [0, 7])
        self.assertTrue((t.detection_counts > 0).all())
        rec = pd.read_csv(os.path.join(os.path.dirname(out), 'join_rtmz_record.tsv'), sep='\t')
        self.assertEqual(list(rec.id_number), list(t.id_number))

    def test_join_gc_by_ri(self):
        d = tempfile.mkdtemp()
        paths = []
        for name, rt, ri in (('a', 100, 1500.0), ('b', 130, 1505.0)):     # RT differs, RI consistent
            os.makedirs(os.path.join(d, name))
            p = os.path.join(d, name, 'Feature_table.tsv')
            _table(p, [(200.0, rt, [10, 10])], [f'{name}1', f'{name}2'])
            t = pd.read_csv(p, sep='\t'); t.insert(11, 'RI', [ri]); t.to_csv(p, sep='\t', index=False)
            paths.append(p)
        lst = os.path.join(d, 'list.txt'); open(lst, 'w').write('\n'.join(paths))
        params = {'outdir': d, 'project_name': 'g', 'mz_tolerance_ppm': 5, 'ri_tolerance': 30, 'workflow': 'GC'}
        with contextlib.redirect_stdout(io.StringIO()):
            out = join_tables_rtmz(lst, params)
        t = pd.read_csv(out, sep='\t')
        self.assertEqual(len(t), 1)
        self.assertIn('RI', t.columns)
        self.assertEqual(json.load(open(os.path.join(os.path.dirname(out), 'project.json')))['rt_matched_by'], 'RI')


    def test_join_result_to_feature_table(self):
        d = tempfile.mkdtemp()
        src, out = os.path.join(d, 'asari_join_result.tsv'), os.path.join(d, 'Feature_table.tsv')
        cols = ['id', 'mz', 'rtime', 'rtime_left_base', 'rtime_right_base', 'parent_masstrack_id', 'height',
                'cSelectivity', 'goodness_fitting', 'snr', 'detection_counts', 'S1', 'S2', 'S3']
        pd.DataFrame([['F00000001m', 100.0, 60, 58, 62, 3, 999, 1.0, 0.9, 10, 9, 10, 0, 30.4],
                      ['F00000002m', 200.0, 60, 58, 62, 4, 999, 1.0, 0.9, 10, 1, 0, 1, 0]],     # detected in 0 samples
                     columns=cols).to_csv(src, sep='\t', index=False)
        t = join_result_to_feature_table(src, out)
        self.assertEqual(len(t), 1)
        self.assertEqual(list(t.columns[:7]), ['id_number', 'mz', 'rtime', 'rtime_left_base', 'rtime_right_base',
                                               'parent_masstrack_id', 'peak_area'])
        self.assertEqual((t.loc[0, 'peak_area'], t.loc[0, 'detection_counts'], t.loc[0, 'S3']), (40, 2, 30))


if __name__ == '__main__':
    unittest.main()
