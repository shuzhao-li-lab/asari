"""
CLI options are set to the parameters used by asari (asari 2.1.19):
--ppm sets mz_tolerance_ppm (was stored as an unused 'ppm'), --max_retention_shift is a number.
"""
import unittest
from copy import deepcopy
from unittest.mock import patch

from asari.default_parameters import PARAMETERS
from asari.main import build_parser, update_params_from_CLI


def _parameters(argv):
    parameters = deepcopy(PARAMETERS)
    with patch('sys.argv', ['asari', 'process'] + argv):
        args = build_parser()
    update_params_from_CLI(parameters, args)
    return parameters


class TestCLIParams(unittest.TestCase):
    def test_ppm(self):
        self.assertEqual(_parameters([])['mz_tolerance_ppm'], PARAMETERS['mz_tolerance_ppm'])
        p = _parameters(['--ppm', '2.5'])
        self.assertEqual(p['mz_tolerance_ppm'], 2.5)
        self.assertNotIn('ppm', p)

    def test_max_retention_shift(self):
        self.assertIsNone(_parameters([])['max_retention_shift'])
        self.assertEqual(_parameters(['--max_retention_shift', '50'])['max_retention_shift'], 50.0)

    def test_invalid_values(self):
        for argv in (['--ppm', 'abc'], ['--max_retention_shift', 'abc']):
            with self.assertRaises(SystemExit):
                _parameters(argv)

    def test_vizualization_max_samples(self):
        self.assertEqual(_parameters(['--vizualization_max_samples', '5'])['vizualization_max_samples'], 5)

    def test_intensity_thresholds_float(self):
        # decimals and scientific notation, e.g. 1e5 (asari 2.1.20)
        p = _parameters(['--min_peak_height', '1e5', '--min_prominence_threshold', '2.5e4',
                         '--cal_min_peak_height', '5e5', '--min_intensity_threshold', '1500.5'])
        self.assertEqual(p['min_peak_height'], 1e5)
        self.assertEqual(p['min_prominence_threshold'], 2.5e4)
        self.assertEqual(p['cal_min_peak_height'], 5e5)
        self.assertEqual(p['min_intensity_threshold'], 1500.5)

    def test_quant_ion(self):
        self.assertEqual(_parameters([])['quant_ion'], 'cor')
        self.assertEqual(_parameters(['--quant_ion', 'base'])['quant_ion'], 'base')
        with self.assertRaises(SystemExit):
            _parameters(['--quant_ion', 'max'])


if __name__ == '__main__':
    unittest.main()
