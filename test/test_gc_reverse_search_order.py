"""GC reverse search must not depend on set order (str hashes vary between Python processes)."""
import multiprocessing as mp
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd

from mass2chem.search import build_centurion_tree

from asari import gc_functions
from asari.annotate import GCMS_Annotation
from asari.gc_functions import GC_lib_entry, batch_lib_reverse_search_score, get_matched_features_per_cpd


def _features():
    return [{'id': f'F{i}', 'mz': 100.0 + 0.001 * (i % 3), 'RI': 1500 + i, 'rtime': 300} for i in range(30)]


def _library_entry(identifier, ri, peaks):
    peaks = np.asarray(peaks, dtype=float)
    return GC_lib_entry(
        identifier, '', identifier, ri, 0.0, '', [round(x[0]) for x in peaks],
        peaks, (float(peaks[0, 0]), float(peaks[0, 1])), '',
    )


class TestReverseSearchOrder(unittest.TestCase):
    def test_two_correlated_features_keep_both(self):
        feature_dataframe = pd.DataFrame(
            [[10, 10, 12, 12], [20, 20, 24, 24]],
            index=['F0', 'F1'],
        )

        quant_feature, selected = gc_functions.distill_correlated_features(
            ['F1', 'F0'], feature_dataframe, corr_cutoff=0.6,
        )

        self.assertEqual(quant_feature, 'F1')
        self.assertEqual(selected, ['F1', 'F0'])

    def test_quant_ion_base(self):
        # F0-F2 correlated (cor picks F0); F3 highest intensity (base) but not correlated to the others
        feature_dataframe = pd.DataFrame(
            [[10, 12, 14, 16, 18], [20, 24, 28, 32, 36], [30, 37, 41, 49, 53], [500, 100, 900, 200, 800]],
            index=['F0', 'F1', 'F2', 'F3'],
        )
        ids = ['F0', 'F1', 'F2', 'F3']
        self.assertEqual(gc_functions.distill_correlated_features(ids, feature_dataframe, corr_cutoff=0.6),
                         ('F0', ['F0', 'F1', 'F2']))
        # base by sample intensity sums, or by given intensities (e.g. peak_area)
        self.assertEqual(gc_functions.distill_correlated_features(
            ids, feature_dataframe, corr_cutoff=0.6, quant_ion='base'), ('F3', ['F3']))
        self.assertEqual(gc_functions.distill_correlated_features(
            ids, feature_dataframe, corr_cutoff=0.6, quant_ion='base', intensities=[1, 9, 2, 3]),
            ('F1', ['F0', 'F1', 'F2']))
        # constant base peak is kept as the sole feature
        flat = pd.DataFrame([[50, 50, 50, 50], [1, 2, 3, 4]], index=['A', 'B'])
        self.assertEqual(gc_functions.distill_correlated_features(
            ['A', 'B'], flat, 0.6, quant_ion='base'), ('A', ['A']))
        with self.assertRaises(ValueError):
            gc_functions.distill_correlated_features(ids, feature_dataframe, 0.6, quant_ion='max')

    def test_three_correlated_features_keep_all(self):
        feature_dataframe = pd.DataFrame(
            [[10, 10, 12, 12], [20, 20, 24, 24], [30, 30, 36, 36]],
            index=['F0', 'F1', 'F2'],
        )

        quant_feature, selected = gc_functions.distill_correlated_features(
            ['F2', 'F0', 'F1'], feature_dataframe, corr_cutoff=0.6,
        )

        self.assertEqual(quant_feature, 'F2')
        self.assertEqual(selected, ['F2', 'F0', 'F1'])

    def test_four_features_keep_only_correlated_pair(self):
        feature_dataframe = pd.DataFrame(
            [
                [10, 10, 12, 12],
                [10, 12, 10, 12],
                [20, 20, 24, 24],
                [10, 12, 12, 10],
            ],
            index=['F0', 'F1', 'F2', 'F3'],
        )

        quant_feature, selected = gc_functions.distill_correlated_features(
            ['F1', 'F2', 'F3', 'F0'], feature_dataframe, corr_cutoff=0.6,
        )

        self.assertEqual(quant_feature, 'F2')
        self.assertEqual(selected, ['F2', 'F0'])

    def test_nocorr_profiles_keep_quant_feature(self):
        feature_dataframe = pd.DataFrame(
            [[10.0, 14.0, 11.0], [1, 0.8, 0.8]],
            index=['F0', 'F1'],
        )

        quant_feature, selected = gc_functions.distill_correlated_features(
            ['F1', 'F0'], feature_dataframe, corr_cutoff=0.6,
        )

        self.assertEqual(quant_feature, 'F1')
        self.assertEqual(selected, [quant_feature])

    def test_some_constant_profiles_keep_quant_feature(self):
        df = pd.DataFrame(
            [[10.0, 10.0, 10.0], [20.0, 20.0, 20.0], [10.0, 11.0, 13.0]],
            index=['F0', 'F1', "F2"],
        )

        quant_feature, selected = gc_functions.distill_correlated_features(
            ['F1', 'F0', "F2"], df, corr_cutoff=0.6,
        )

        self.assertEqual(quant_feature, 'F2')
        self.assertEqual(selected, [quant_feature])

    def test_all_constant_profiles_keep_first_feature(self):
        feature_dataframe = pd.DataFrame(
            [[10.0, 10.0, 10.0], [20.0, 20.0, 20.0]],
            index=['F0', 'F1'],
        )

        quant_feature, selected = gc_functions.distill_correlated_features(
            ['F1', 'F0'], feature_dataframe, corr_cutoff=0.6,
        )

        self.assertEqual(quant_feature, 'F1')
        self.assertEqual(selected, [quant_feature])

    def test_gcms_reverse_forwards_multicores(self):
        annotation = GCMS_Annotation.__new__(GCMS_Annotation)
        annotation.parameters = {'multicores': 7}

        with patch('asari.annotate.batch_lib_reverse_search_score', return_value=[]) as scorer:
            result = annotation.annotate_gcms_reverse([], None, [], {})

        self.assertEqual(result, ([], []))
        self.assertEqual(scorer.call_args.kwargs.get('multicores'), 7)

    def test_serial_and_multicore_reverse_scores_match_in_order(self):
        features = [
            {'id': 'F0', 'mz': 100.0, 'RI': 1500, 'rtime': 300},
            {'id': 'F1', 'mz': 101.0, 'RI': 1500, 'rtime': 300},
            {'id': 'F2', 'mz': 200.0, 'RI': 1600, 'rtime': 300},
        ]
        dict_features = {feature['id']: feature for feature in features}
        feature_dataframe = pd.DataFrame(
            {'sample_a': [100.0, 80.0, 35.0], 'sample_b': [200.0, 160.0, 70.0]},
            index=['F0', 'F1', 'F2'],
        )
        library = [
            _library_entry('matched_single', 1600, [(200.0, 35.0)]),
            _library_entry('unmatched', 1800, [(300.0, 50.0)]),
            _library_entry('matched_pair', 1500, [(100.0, 100.0), (101.0, 80.0)]),
        ]

        serial = batch_lib_reverse_search_score(
            library, features, dict_features, feature_dataframe,
            mz_tolerance_da=0.005, ri_tolerance=30, corr_cutoff=0.6,
        )
        with tempfile.TemporaryDirectory() as temp_dir:
            original = gc_functions.FeatureMatchIndex.get_matched_feature_ids

            def record_matching_process(self, *args, **kwargs):
                Path(temp_dir, str(os.getpid())).touch()
                return original(self, *args, **kwargs)

            with patch.object(gc_functions.FeatureMatchIndex, 'get_matched_feature_ids', new=record_matching_process):
                multicore = batch_lib_reverse_search_score(
                    library, features, dict_features, feature_dataframe,
                    mz_tolerance_da=0.005, ri_tolerance=30, corr_cutoff=0.6, multicores=2,
                )
            pids = {int(path.name) for path in Path(temp_dir).iterdir()}

        if sys.platform != 'win32' and mp.cpu_count() > 1:
            self.assertTrue(any(pid != os.getpid() for pid in pids), pids)
        else:
            self.assertEqual(pids, {os.getpid()}, pids)

        self.assertEqual([result['lib_entry'].id for result in serial],
                         ['matched_single', 'matched_pair'])
        self.assertEqual([result['lib_entry'].id for result in multicore],
                         ['matched_single', 'matched_pair'])
        self.assertEqual(len(serial), len(multicore))
        for expected, actual in zip(serial, multicore):
            self.assertEqual(actual['lib_entry'].id, expected['lib_entry'].id)
            self.assertEqual(actual['quant_feature'], expected['quant_feature'])
            self.assertEqual(actual['sample'], expected['sample'])
            self.assertEqual(actual['quant_feature_RI'], expected['quant_feature_RI'])
            self.assertEqual(actual['candidate_feature_ids'], expected['candidate_feature_ids'])
            self.assertEqual(actual['num_matched_peaks'], expected['num_matched_peaks'])
            self.assertAlmostEqual(actual['entropy_score'], expected['entropy_score'])
            self.assertAlmostEqual(actual['cosine_score'], expected['cosine_score'])
            np.testing.assert_allclose(actual['pseudo_spec'], expected['pseudo_spec'])

    def test_unique_ids_in_order_found(self):
        cpd = SimpleNamespace(peaks=[(100.0, 999), (100.001, 500), (100.0, 10)], RI=1510)
        ids = get_matched_features_per_cpd(cpd, build_centurion_tree(_features()), 0.005, 30)
        self.assertEqual(len(ids), len(set(ids)))
        self.assertEqual(ids, sorted(ids, key=lambda x: ids.index(x)))
        self.assertEqual(ids[0], 'F0')

    def test_same_across_hash_seeds(self):
        code = ("from types import SimpleNamespace; import sys; sys.path.insert(0, 'test');"
                "from test_gc_reverse_search_order import _features;"
                "from mass2chem.search import build_centurion_tree;"
                "from asari.gc_functions import get_matched_features_per_cpd;"
                "print(get_matched_features_per_cpd(SimpleNamespace(peaks=[(100.0, 9), (100.002, 5)], RI=1510),"
                " build_centurion_tree(_features()), 0.005, 30))")
        outs = set()
        for seed in ('0', '1', '2'):
            env = dict(os.environ, PYTHONHASHSEED=seed)
            outs.add(subprocess.run([sys.executable, '-c', code], env=env, capture_output=True, text=True).stdout)
        self.assertEqual(len(outs), 1, outs)


class TestVectorizedReverseSearch(unittest.TestCase):
    """FeatureMatchIndex and numpy feature table (asari 2.1.15) give the same results as the per-feature loops."""
    def test_match_index_same_ids_in_order(self):
        rng = np.random.default_rng(7)
        features = []
        for i in range(400):
            mz = float(rng.choice([100.0, 150.0, 200.0])) + float(rng.integers(0, 300)) * 0.001 + rng.random() * 0.0005
            ri = None if i % 37 == 0 else float(rng.uniform(1400, 1700))    # some without RI: no match
            features.append({'id': f'F{i}', 'mz': mz, 'RI': ri, 'rtime': 300})
        tree = build_centurion_tree([f for f in features if f['RI'] is not None])
        index = gc_functions.FeatureMatchIndex(features)
        for k in range(200):
            peaks = np.array([[f['mz'] + rng.normal(0, 0.003), 50.0] for f in rng.choice(features, 6)]
                             + [[100.0 + rng.random(), 10.0]])
            cpd = SimpleNamespace(peaks=peaks, RI=float(rng.uniform(1400, 1700)))
            expected = get_matched_features_per_cpd(cpd, tree, 0.005, 30)
            self.assertEqual(index.get_matched_feature_ids(cpd, 0.005, 30), expected)
        self.assertEqual(gc_functions.FeatureMatchIndex([]).get_matched_feature_ids(cpd, 0.005, 30), [])

    def test_distill_rows(self):
        rng = np.random.default_rng(3)
        df = pd.DataFrame(rng.integers(0, 1000, (12, 9)), index=[f'F{i}' for i in range(12)],
                          columns=[f's{j}' for j in range(9)])
        ids = ['F3', 'F0', 'F7', 'F11', 'F5']
        expected = gc_functions.distill_correlated_features(ids, df, 0.2)
        X = np.asfortranarray(df.to_numpy()[[3, 0, 7, 11, 5]])
        self.assertEqual(gc_functions.distill_correlated_rows(X, ids, 0.2), expected)

    def test_fragmented_table(self):
        # a feature table with one block per column (as from read_csv) gives the same results as consolidated
        rng = np.random.default_rng(5)
        features = [{'id': f'F{i}', 'mz': 100.0 + (i % 4) * 0.0001, 'RI': 1500, 'rtime': 300} for i in range(8)]
        dict_features = {f['id']: f for f in features}
        data = {f's{j}': rng.integers(1, 1000, 8) for j in range(6)}
        fragmented = pd.DataFrame(index=[f['id'] for f in features])
        for k, v in data.items():
            fragmented[k] = v
        consolidated = pd.DataFrame(data, index=fragmented.index)
        library = [_library_entry('cpd', 1500, [(100.0, 100.0), (100.0003, 50.0)])]
        a = batch_lib_reverse_search_score(library, features, dict_features, fragmented, mz_tolerance_da=0.005)
        b = batch_lib_reverse_search_score(library, features, dict_features, consolidated, mz_tolerance_da=0.005)
        self.assertEqual([(r['quant_feature'], r['sample'], r['candidate_feature_ids']) for r in a],
                         [(r['quant_feature'], r['sample'], r['candidate_feature_ids']) for r in b])
        np.testing.assert_array_equal(a[0]['pseudo_spec'], b[0]['pseudo_spec'])


if __name__ == '__main__':
    unittest.main()
