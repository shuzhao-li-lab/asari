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


if __name__ == '__main__':
    unittest.main()
