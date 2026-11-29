import os
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np

from asari.constructors import CompositeMap


def _registry(kinds, n_scans=600, seed=0):
    rng = np.random.default_rng(seed)
    rt = np.linspace(0, 300, n_scans)
    peaks = sum(np.exp(-((rt - c) / 4) ** 2) * h for c, h in ((40, 8), (90, 5), (150, 10), (210, 6)))
    registry = {}
    for sid, kind in enumerate(kinds):
        if kind == 'study':
            tic = 1e8 * (1 + peaks) * rng.uniform(0.8, 1.2)
        elif kind == 'blank':                                       # lower, flat, own background
            tic = 3e7 * (1 + 2 * np.exp(-((rt - 15) / 5) ** 2) + 0.3 * rt / 300) * rng.uniform(0.8, 1.2)
        elif kind == 'batch2':                                      # same sample type, another batch
            tic = 0.7e8 * (1 + peaks * np.linspace(0.7, 1.2, n_scans)) * rng.uniform(0.8, 1.2)
        else:                                                       # different method
            tic = 1e8 * (1 + np.exp(-((rt - 250) / 10) ** 2) * 10)
        tic = tic * rng.lognormal(0, 0.05, n_scans)
        registry[sid] = {'name': f'{kind}_{sid}', 'list_retention_time': rt.tolist(), 'tic': tic.astype(np.float32)}
    return registry


def _cmap(registry, outdir):
    experiment = SimpleNamespace(sample_registry=registry, valid_sample_ids=list(registry),
                                 reference_sample_id=0, parameters={'outdir': outdir})
    return SimpleNamespace(experiment=experiment)


class TestTicClustering(unittest.TestCase):
    def test_groups(self):
        kinds = ['study'] * 12 + ['blank'] * 3 + ['other']
        with tempfile.TemporaryDirectory() as d:
            cmap = _cmap(_registry(kinds), d)
            groups = CompositeMap.tic_clustering(cmap)
            self.assertTrue(os.path.exists(os.path.join(d, 'tic_clustering.tsv')))
        by_kind = {}
        for name, g in groups.items():
            by_kind.setdefault(name.split('_')[0], set()).add(g)
        self.assertEqual(by_kind, {'study': {1}, 'blank': {2}, 'other': {3}})

    def test_blanks_with_extreme_outlier(self):
        # one very different sample must not hide the blank group
        kinds = ['study'] * 12 + ['blank'] * 3 + ['other']
        registry = _registry(kinds)
        registry[15]['tic'] = (registry[15]['tic'][::-1] * np.linspace(0.01, 1, 600) ** 4).astype(np.float32)
        with tempfile.TemporaryDirectory() as d:
            groups = CompositeMap.tic_clustering(_cmap(registry, d))
        self.assertEqual(len({groups[f'blank_{i}'] for i in (12, 13, 14)}), 1)
        self.assertNotEqual(groups['blank_12'], groups['study_0'])

    def test_batches_kept_together(self):
        kinds = ['study'] * 8 + ['batch2'] * 4
        with tempfile.TemporaryDirectory() as d:
            groups = CompositeMap.tic_clustering(_cmap(_registry(kinds), d))
        self.assertEqual(set(groups.values()), {1})

    def test_low_level_flat_blank_separated(self):
        # blanks share the study TIC shape here, but are 10-fold lower: separated by level
        registry = _registry(['study'] * 8)
        for sid in (8, 9):
            registry[sid] = dict(registry[sid - 8], name=f'blank_{sid}', tic=registry[sid - 8]['tic'] / 10)
        with tempfile.TemporaryDirectory() as d:
            groups = CompositeMap.tic_clustering(_cmap(registry, d))
        self.assertNotEqual(groups['blank_8'], groups['study_0'])
        self.assertEqual(groups['blank_8'], groups['blank_9'])

    def test_one_group(self):
        with tempfile.TemporaryDirectory() as d:
            groups = CompositeMap.tic_clustering(_cmap(_registry(['study'] * 10), d))
        self.assertEqual(set(groups.values()), {1})

    def test_no_tic_skipped(self):
        registry = _registry(['study'] * 5)
        for v in registry.values():
            del v['tic']                                            # e.g. join, from feature tables
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(CompositeMap.tic_clustering(_cmap(registry, d)), {})
            self.assertFalse(os.path.exists(os.path.join(d, 'tic_clustering.tsv')))


if __name__ == '__main__':
    unittest.main()
