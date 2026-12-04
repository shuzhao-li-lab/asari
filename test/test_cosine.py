"""
cosine_similarity returns (score, num_matched_peaks) in all cases, incl. spectra without intensity
(issue #146: a bare 0.0 broke callers that unpack two values, e.g. GC reverse search).
"""
import unittest
import numpy as np
import pandas as pd

from asari.tools.cosine import cosine_similarity
from asari.gc_functions import GC_lib_entry, batch_lib_reverse_search_score


def _entry(name, ri, peaks):
    peaks = np.asarray(peaks, dtype=float)
    return GC_lib_entry(name, '', name, ri, 0.0, '', [round(x[0]) for x in peaks], peaks,
                        (float(peaks[0, 0]), float(peaks[0, 1])), '')


class TestCosineSimilarity(unittest.TestCase):
    def test_returns_score_and_matched_peaks(self):
        a = [[100.0, 5.0], [101.0, 1.0]]
        score, n = cosine_similarity(a, a)
        self.assertAlmostEqual(score, 1.0)
        self.assertEqual(n, 2)
        self.assertEqual(cosine_similarity(a, [[300.0, 5.0]]), (0.0, 0))

    def test_zero_intensity_and_empty(self):
        for query, library in (([[100.0, 0.0]], [[100.0, 5.0]]),            # query without intensity
                               ([[100.0, 5.0]], [[100.0, 0.0], [101.0, 0.0]]),   # library entry without intensity
                               ([], [[100.0, 5.0]]),                        # empty list
                               (np.zeros((0, 2)), [[100.0, 5.0]])):         # empty array
            self.assertEqual(cosine_similarity(query, library), (0.0, 0))


class TestReverseSearchZeroIntensity(unittest.TestCase):
    def test_no_error(self):
        features = [{'id': 'F0', 'mz': 100.0, 'RI': 1500, 'rtime': 300},
                    {'id': 'F1', 'mz': 101.0, 'RI': 1500, 'rtime': 300},
                    {'id': 'F2', 'mz': 200.0, 'RI': 1600, 'rtime': 300}]
        dict_features = {f['id']: f for f in features}
        df = pd.DataFrame({'s1': [100.0, 80.0, 0.0], 's2': [200.0, 160.0, 0.0]}, index=['F0', 'F1', 'F2'])
        library = [_entry('zero_lib', 1500, [(100.0, 0.0), (101.0, 0.0)]),     # library spectrum without intensity
                   _entry('zero_feature', 1600, [(200.0, 35.0)]),               # single matched feature, 0 in all samples
                   _entry('good', 1500, [(100.0, 100.0), (101.0, 80.0)])]
        results = batch_lib_reverse_search_score(library, features, dict_features, df,
                                                 mz_tolerance_da=0.005, ri_tolerance=30)
        scores = {r['lib_entry'].id: (r['cosine_score'], r['num_matched_peaks']) for r in results}
        self.assertEqual(scores['zero_lib'], (0.0, 0))
        self.assertEqual(scores['zero_feature'], (0.0, 0))
        self.assertAlmostEqual(scores['good'][0], 1.0)


if __name__ == '__main__':
    unittest.main()
