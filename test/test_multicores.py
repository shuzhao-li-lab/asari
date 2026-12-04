"""
Number of CPU cores: all cores by default (multicores 0), at most the number of CPU cores,
from -c or a parameter file.
"""
import os
import tempfile
import unittest
import multiprocessing as mp
from copy import deepcopy
from unittest.mock import patch

from asari.default_parameters import PARAMETERS
from asari.main import build_parser, update_params_from_CLI
from asari.utils import get_number_of_workers


def _resolved(argv, parameter_file=None):
    parameters = deepcopy(PARAMETERS)
    argv = ['asari', 'process'] + argv + (['-p', parameter_file] if parameter_file else [])
    with patch('sys.argv', argv):
        args = build_parser()
    update_params_from_CLI(parameters, args)
    return parameters['multicores']


class TestMulticores(unittest.TestCase):
    def test_get_number_of_workers(self):
        n = mp.cpu_count()
        for value in (0, None, 'auto', False):
            self.assertEqual(get_number_of_workers(value), n)
        self.assertEqual(get_number_of_workers(1), 1)
        self.assertEqual(get_number_of_workers(n + 100), n)
        self.assertEqual(get_number_of_workers(-3), 1)

    def test_default_all_cores(self):
        self.assertEqual(PARAMETERS['multicores'], 0)
        self.assertEqual(_resolved([]), mp.cpu_count())

    def test_command_line(self):
        self.assertEqual(_resolved(['-c', '0']), mp.cpu_count())
        self.assertEqual(_resolved(['-c', '1']), 1)
        self.assertEqual(_resolved(['-c', str(mp.cpu_count() + 100)]), mp.cpu_count())

    def test_parameter_file(self):
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, 'p.yaml')
            with open(f, 'w') as fh:
                fh.write('multicores: 1\n')
            self.assertEqual(_resolved([], f), 1)
            self.assertEqual(_resolved(['-c', '2'], f), min(2, mp.cpu_count()))    # -c overrides the file
            with open(f, 'w') as fh:
                fh.write('multicores: auto\n')
            self.assertEqual(_resolved([], f), mp.cpu_count())


if __name__ == '__main__':
    unittest.main()
