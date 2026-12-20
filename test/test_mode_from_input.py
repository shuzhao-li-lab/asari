"""
Ionization mode (asari 2.1.22): None if not given by the user (--mode or parameter file), recorded as null in
project.json and processed as pos. annotate and deconvolute take a given mode from the project.json of their input.
"""
import contextlib
import io
import json
import os
import tempfile
import unittest
from copy import deepcopy
from unittest.mock import patch

from asari.default_parameters import PARAMETERS, ionization_mode
from asari.main import build_parser, update_params_from_CLI, resolve_mode_from_input


def _resolve(subcommand, argv):
    parameters = deepcopy(PARAMETERS)
    with patch('sys.argv', ['asari', subcommand] + argv):
        args = build_parser()
    update_params_from_CLI(parameters, args)
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        resolve_mode_from_input(parameters, args)
    return parameters['mode'], out.getvalue()


def _write(path, text=''):
    with open(path, 'w') as f:
        f.write(text)


def _run_dir(root, name, mode, run='process'):
    d = os.path.join(root, name)
    os.makedirs(d)
    with open(os.path.join(d, 'project.json'), 'w') as f:
        json.dump({'run': run, 'mode': mode}, f)
    _write(os.path.join(d, 'Feature_table.tsv'))
    return d


class TestModeFromInput(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp()
        self.neg = _run_dir(self.root, 'neg_123', 'neg')

    def test_from_feature_table_and_dir(self):
        for sub in ('annotate', 'deconvolute'):
            for infile in (os.path.join(self.neg, 'Feature_table.tsv'), self.neg, self.neg + '/'):
                mode, msg = _resolve(sub, ['-i', infile])
                self.assertEqual(mode, 'neg')
                self.assertIn('project.json', msg)

    def test_asari1_export_layout(self):
        os.makedirs(os.path.join(self.neg, 'export'))
        _write(os.path.join(self.neg, 'export', 'full_Feature_table.tsv'))
        self.assertEqual(_resolve('annotate', ['-i', os.path.join(self.neg, 'export', 'full_Feature_table.tsv')])[0], 'neg')

    def test_explicit_mode_wins_with_warning(self):
        mode, msg = _resolve('annotate', ['-i', self.neg, '--mode', 'pos'])
        self.assertEqual(mode, 'pos')
        self.assertIn('Warning', msg)
        p = os.path.join(self.root, 'p.yaml')
        _write(p, 'mode: pos\n')
        self.assertEqual(_resolve('annotate', ['-i', self.neg, '-p', p])[0], 'pos')
        _write(p, 'mz_tolerance_ppm: 5\n')                     # parameter file without mode
        self.assertEqual(_resolve('annotate', ['-i', self.neg, '-p', p])[0], 'neg')

    def test_preannotation(self):
        other = os.path.join(self.root, 'table.tsv')                    # table not from asari
        _write(other)
        khipu = _run_dir(self.root, 'neg_deconvolution_1', 'neg', run='deconvolute')
        self.assertEqual(_resolve('annotate', ['-i', other, '--preannotation', khipu])[0], 'neg')

    def test_no_project_json(self):
        other = os.path.join(self.root, 'table.tsv')
        _write(other)
        mode, msg = _resolve('annotate', ['-i', other])
        self.assertIsNone(mode)                     # recorded as null, processed as pos
        self.assertEqual(ionization_mode(mode), 'pos')
        self.assertIn('not specified', msg)

    def test_mode_not_specified_in_input(self):
        unspecified = _run_dir(self.root, 'unspecified_1', None)
        mode, msg = _resolve('deconvolute', ['-i', unspecified])
        self.assertIsNone(mode)
        self.assertIn('not specified in', msg)
        mode, msg = _resolve('annotate', ['-i', unspecified, '--mode', 'neg'])   # given, input processed as pos
        self.assertEqual(mode, 'neg')
        self.assertIn('Warning', msg)

    def test_process(self):
        mode, msg = _resolve('process', ['-i', self.neg])
        self.assertIsNone(mode)
        self.assertIn('processed as pos', msg)
        self.assertEqual(_resolve('process', ['-i', self.neg, '--mode', 'neg'])[0], 'neg')

    def test_invalid_mode(self):
        p = os.path.join(self.root, 'p.yaml')
        _write(p, 'mode: positive\n')
        with self.assertRaises(SystemExit):
            _resolve('process', ['-i', self.neg, '-p', p])

    def test_ionization_mode(self):
        self.assertEqual([ionization_mode(x) for x in (None, 'pos', 'neg', '')], ['pos', 'pos', 'neg', 'pos'])


if __name__ == '__main__':
    unittest.main()
