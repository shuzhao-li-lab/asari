"""
Test README.txt written in result directories, one text per subcommand.
"""
import os
import tempfile
import unittest

from asari.default_parameters import README_DOCS
from asari.utils import write_readme


class TestReadme(unittest.TestCase):
    def test_each_subcommand(self):
        self.assertEqual(sorted(README_DOCS), ['annotate', 'deconvolute', 'join', 'process'])
        with tempfile.TemporaryDirectory() as d:
            for sub in README_DOCS:
                write_readme(d, sub)
                with open(os.path.join(d, 'README.txt'), encoding='utf-8') as f:
                    text = f.read()
                self.assertIn(f'(asari {sub})', text)
                self.assertIn('Result layout', text)
                self.assertIn('https://doi.org/10.1038/s41467-023-39889-1', text)

    def test_unknown_subcommand(self):
        with tempfile.TemporaryDirectory() as d, self.assertRaises(KeyError):
            write_readme(d, 'viz')


if __name__ == '__main__':
    unittest.main()
