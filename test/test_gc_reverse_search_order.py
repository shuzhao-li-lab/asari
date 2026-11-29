"""GC reverse search must not depend on set order (str hashes vary between Python processes)."""
import os
import subprocess
import sys
import unittest
from types import SimpleNamespace

from mass2chem.search import build_centurion_tree

from asari.gc_functions import get_matched_features_per_cpd


def _features():
    return [{'id': f'F{i}', 'mz': 100.0 + 0.001 * (i % 3), 'RI': 1500 + i, 'rtime': 300} for i in range(30)]


class TestReverseSearchOrder(unittest.TestCase):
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


if __name__ == '__main__':
    unittest.main()
