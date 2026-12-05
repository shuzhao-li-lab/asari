import unittest
import numpy as np

from asari.tools.ms2 import entropy_similarity, batch_entropy_similarity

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



class TestBatchEntropySimilarity(unittest.TestCase):
    def test_same_as_pairwise(self):
        rng = np.random.default_rng(11)
        a_list, b_list = [], []
        for k in range(300):
            n1, n2 = int(rng.integers(0, 25)), int(rng.integers(0, 25))
            base = rng.uniform(50, 500, max(n1, n2, 1))
            a = np.column_stack([base[:n1] + rng.normal(0, 0.003, n1), rng.uniform(0, 1e5, n1)])
            b = np.column_stack([base[:n2] + rng.normal(0, 0.003, n2), rng.uniform(0, 1e5, n2)])
            if k % 7 == 0 and n1 > 1:                    # unsorted, close peaks, zero intensity
                a = a[::-1].copy(); a[0, 0] = a[1, 0] + 0.01; a[-1, 1] = 0.0
            a_list.append(a); b_list.append(b)
        a_list.append(np.zeros((0, 2))); b_list.append(np.array([[100.0, 5.0]]))
        expected = [entropy_similarity(a, b, ms2_tolerance_in_da=0.005) for a, b in zip(a_list, b_list)]
        self.assertEqual(batch_entropy_similarity(a_list, b_list, ms2_tolerance_in_da=0.005), expected)
        self.assertEqual(batch_entropy_similarity([], []), [])


if __name__ == '__main__':
    unittest.main()
