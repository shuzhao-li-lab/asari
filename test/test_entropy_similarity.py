import unittest
import numpy as np

from asari.tools.ms2 import entropy_similarity

try:
    import ms_entropy
except ImportError:
    ms_entropy = None


def _spectra(n=200, seed=3):
    rng = np.random.default_rng(seed)
    pairs = []
    for _ in range(n):
        k = rng.integers(1, 30)
        a = np.column_stack([np.sort(rng.uniform(40, 500, k)), rng.uniform(1, 1e5, k)])
        b = a.copy()
        b[:, 0] += rng.normal(0, 0.002, k)                # shifted within tolerance
        b[:, 1] *= rng.uniform(0.2, 5, k)
        b = b[rng.random(k) > 0.3] if k > 2 else b        # drop some peaks
        extra = np.column_stack([rng.uniform(40, 500, 5), rng.uniform(1, 1e5, 5)])
        b = np.vstack([b, extra])
        pairs.append((a, b[np.argsort(b[:, 0])]))
    return pairs


class TestEntropySimilarity(unittest.TestCase):
    def test_identical_and_disjoint(self):
        a = np.array([[50.0, 10], [80.0, 100], [120.0, 30]])
        self.assertAlmostEqual(entropy_similarity(a, a, 0.005), 1.0, places=6)
        self.assertEqual(entropy_similarity(a, a + [[300.0, 0]], 0.005), 0.0)
        self.assertEqual(entropy_similarity(a, np.zeros((0, 2)), 0.005), 0.0)

    @unittest.skipIf(ms_entropy is None, "ms_entropy not installed")
    def test_same_as_ms_entropy(self):
        for tol in (0.005, 0.02):
            for a, b in _spectra():
                ref = ms_entropy.calculate_entropy_similarity(a, b, ms2_tolerance_in_da=tol)
                self.assertAlmostEqual(entropy_similarity(a, b, tol), ref, places=5)


if __name__ == '__main__':
    unittest.main()
