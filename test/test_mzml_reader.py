"""
Fast mzML reader (asari.mzml_reader) must give the same spectra as pymzml, and fall back to pymzml
for files it does not support. Small mzML files are generated with variations of encoding and layout.
"""
import base64
import gzip
import os
import tempfile
import unittest
import zlib

import numpy as np
import pymzml

from asari.mzml_reader import MzMLReader, UnsupportedMzML, read_mzml_spectra
from asari.chromatograms import parse_ms2_spectrum, extract_massTracks_, extract_ms2_spectra_

HEADER = '''<?xml version="1.0" encoding="utf-8"?>
<{p}mzML xmlns{x}="http://psi.hupo.org/ms/mzml" version="1.1.0" id="test">
  <{p}cvList count="2">
    <{p}cv id="MS" fullName="Mass spectrometry ontology" version="4.1.79" URI="https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo"/>
    <{p}cv id="UO" fullName="Unit Ontology" version="09:04:2014" URI="http://ontologies.berkeleybop.org/uo.obo"/>
  </{p}cvList>
  <{p}fileDescription><{p}fileContent><{p}cvParam cvRef="MS" accession="MS:1000579" name="MS1 spectrum" value=""/></{p}fileContent></{p}fileDescription>
  {refgroups}
  <{p}softwareList count="1"><{p}software id="sw" version="1"><{p}cvParam cvRef="MS" accession="MS:1000615" name="ProteoWizard software" value=""/></{p}software></{p}softwareList>
  <{p}instrumentConfigurationList count="1"><{p}instrumentConfiguration id="IC1"><{p}cvParam cvRef="MS" accession="MS:1003112" name="Orbitrap ID-X" value=""/></{p}instrumentConfiguration></{p}instrumentConfigurationList>
  <{p}dataProcessingList count="1"><{p}dataProcessing id="dp"><{p}processingMethod order="0" softwareRef="sw"><{p}cvParam cvRef="MS" accession="MS:1000035" name="peak picking" value=""/></{p}processingMethod></{p}dataProcessing></{p}dataProcessingList>
  <{p}run id="run1" defaultInstrumentConfigurationRef="IC1"{start}>
    <{p}spectrumList count="{count}" defaultDataProcessingRef="dp">
'''
FOOTER = '''    </{p}spectrumList>
  </{p}run>
</{p}mzML>
'''
DTYPES = {'64': ('MS:1000523', '64-bit float', np.float64), '32': ('MS:1000521', '32-bit float', np.float32)}


def _binary(values, bits, compression, p, wrap=False, quote='"'):
    acc, name, dtype = DTYPES[bits]
    raw = np.asarray(values, dtype=dtype).tobytes()
    if compression == 'zlib':
        raw = zlib.compress(raw)
        comp = '<{p}cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>'
    elif compression == 'numpress':
        comp = '<{p}cvParam cvRef="MS" accession="MS:1002312" name="MS-Numpress linear prediction compression" value=""/>'
    else:
        comp = '<{p}cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>'
    text = base64.b64encode(raw).decode()
    if wrap:
        text = '\n'.join(text[i:i + 60] for i in range(0, len(text), 60))
    return (comp.format(p=p) + '<{p}cvParam cvRef={q}MS{q} value="" name={q}{name}{q} accession={q}{acc}{q}/>'.format(
        p=p, q=quote, name=name, acc=acc)), text


def make_spectrum(index, ms_level, rt, mz, intensity, p='', unit='minute', mz_bits='64', i_bits='32',
                  compression='zlib', precursor=None, wrap=False, quote='"', empty=False, extra=''):
    parts = ['<{p}spectrum index="{i}" id="scan={n}" defaultArrayLength="{L}">'.format(p=p, i=index, n=index + 1, L=0 if empty else len(mz))]
    if extra:
        parts.append(extra.format(p=p))
    if ms_level is not None:
        parts.append('<{p}cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{v}"/>'.format(p=p, v=ms_level))
    parts.append('<{p}cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>'.format(p=p))
    parts.append('<{p}scanList count="1"><{p}scan><{p}cvParam cvRef="MS" accession="MS:1000016" name="scan start time" '
                 'value="{rt}" unitCvRef="UO" unitAccession="UO:0000031" unitName="{u}"/></{p}scan></{p}scanList>'.format(p=p, rt=rt, u=unit))
    if precursor is not None:
        parts.append('<{p}precursorList count="1"><{p}precursor><{p}selectedIonList count="1"><{p}selectedIon>'
                     '<{p}cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{m}"/>'
                     '</{p}selectedIon></{p}selectedIonList></{p}precursor></{p}precursorList>'.format(p=p, m=precursor))
    parts.append('<{p}binaryDataArrayList count="2">'.format(p=p))
    for values, bits, name, acc in ((mz, mz_bits, 'm/z array', 'MS:1000514'), (intensity, i_bits, 'intensity array', 'MS:1000515')):
        params, text = _binary(values, bits, compression, p, wrap, quote)
        binary = '<{p}binary/>'.format(p=p) if empty else '<{p}binary>{t}</{p}binary>'.format(p=p, t=text)
        parts.append('<{p}binaryDataArray encodedLength="{n}">{params}<{p}cvParam cvRef="MS" accession="{acc}" name="{name}" '
                     'value="" unitCvRef="MS" unitAccession="MS:1000040" unitName="m/z"/>{b}</{p}binaryDataArray>'.format(
                         p=p, n=0 if empty else len(text), params=params, acc=acc, name=name, b=binary))
    parts.append('</{p}binaryDataArrayList></{p}spectrum>'.format(p=p))
    return '\n'.join(parts) + '\n'


def make_mzml(path, spectra_kwargs, p='', count=None, start=' startTimeStamp="2024-03-01T10:20:30Z"', refgroups='', gz=False):
    rng = np.random.default_rng(len(spectra_kwargs))
    body = []
    for ii, kw in enumerate(spectra_kwargs):
        n = kw.pop('n', 40)
        mz = np.sort(rng.uniform(70, 900, n))
        intensity = rng.lognormal(9, 2, n)
        body.append(make_spectrum(ii, kw.pop('ms_level', 1), kw.pop('rt', 0.01 * (ii + 1) + 0.001234567), mz, intensity, p=p, **kw))
    pre = p + ':' if p else ''
    text = HEADER.format(p=pre, x=':' + p if p else '', start=start, count=len(body) if count is None else count,
                         refgroups=refgroups.format(p=pre)) + ''.join(body) + FOOTER.format(p=pre)
    if gz:
        with gzip.open(path, 'wt') as f:
            f.write(text)
    else:
        with open(path, 'w') as f:
            f.write(text)
    return path


def collect(reader):
    out = []
    for s in reader:
        if s.ms_level == 1:
            out.append((1, s.scan_time_in_minutes(), s.mz.dtype.str, s.mz.tolist(), s.i.dtype.str, s.i.tolist()))
        elif s.ms_level == 2:
            out.append((2, s.scan_time_in_minutes(), parse_ms2_spectrum(s, 100)))
        else:
            out.append((s.ms_level,))
    return out, reader.info.get('start_time')


class TestMzMLReader(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.tmp.cleanup()

    def _file(self, name, spectra, **kw):
        return make_mzml(os.path.join(self.tmp.name, name), spectra, **kw)

    def assert_same_as_pymzml(self, f, fast=True):
        reader = pymzml.run.Reader(f)
        expected = collect(reader)
        reader.close()
        if fast:
            self.assertEqual(collect(MzMLReader(f)), expected)
        self.assertEqual(read_mzml_spectra(f, collect), expected)
        return expected

    def test_supported_variants(self):
        variants = {
            'zlib_64_32.mzML': [{} for _ in range(5)],
            'no_compression.mzML': [{'compression': 'none'} for _ in range(3)],
            'float32_mz.mzML': [{'mz_bits': '32', 'i_bits': '64'} for _ in range(3)],
            'seconds.mzML': [{'unit': 'second', 'rt': 12.345678 + ii} for ii in range(3)],
            'hours.mzML': [{'unit': 'hour', 'rt': 0.0123 * (ii + 1)} for ii in range(3)],
            'wrapped_single_quotes.mzML': [{'wrap': True, 'quote': "'"} for _ in range(3)],
            'empty_and_no_level.mzML': [{}, {'empty': True}, {'ms_level': None}, {'ms_level': 3}, {}],
            'msms.mzML': [{}, {'ms_level': 2, 'precursor': 450.1234}, {'ms_level': 2, 'precursor': 300.5},
                          {}, {'ms_level': 2, 'precursor': 899.0}],
        }
        for name, spectra in variants.items():
            with self.subTest(name):
                out, start = self.assert_same_as_pymzml(self._file(name, spectra))
                self.assertEqual(len(out), len(spectra))
                self.assertEqual(start, '2024-03-01T10:20:30Z')
        out, start = self.assert_same_as_pymzml(self._file('no_start.mzML', [{}], start=''))
        self.assertIsNone(start)

    def test_fallback_to_pymzml(self):
        group = '<{p}referenceableParamGroupList count="1"><{p}referenceableParamGroup id="g1">' \
                '<{p}cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>' \
                '</{p}referenceableParamGroup></{p}referenceableParamGroupList>'
        cases = {
            'count_mismatch.mzML': dict(spectra=[{}, {}], count=3),
            'prefixed_namespace.mzML': dict(spectra=[{}, {}], p='mzml'),
            'group_ref_in_spectrum.mzML': dict(spectra=[{'ms_level': None, 'extra': '<{p}referenceableParamGroupRef ref="g1"/>'}, {}],
                                               refgroups=group),
            'gzipped.mzML.gz': dict(spectra=[{}, {}], gz=True),
        }
        for name, kw in cases.items():
            with self.subTest(name):
                f = self._file(name, kw.pop('spectra'), **kw)
                with self.assertRaises(UnsupportedMzML):
                    collect(MzMLReader(f))
                self.assert_same_as_pymzml(f, fast=False)

    def test_unsupported_detected(self):
        f = self._file('numpress.mzML', [{'compression': 'numpress'}])
        with self.assertRaises(UnsupportedMzML):
            collect(MzMLReader(f))
        f = self._file('millisecond.mzML', [{'unit': 'millisecond', 'rt': 90000.0}])
        with self.assertRaises(UnsupportedMzML):
            collect(MzMLReader(f))
        # falls back to pymzml: pymzml < 2.7 raises on this unit, 2.7 converts it
        try:
            spectra, _ = read_mzml_spectra(f, collect)
        except Exception:
            return
        self.assertAlmostEqual(spectra[0][1], 1.5)

    def test_extraction_functions(self):
        spectra = [{'n': 200} for _ in range(30)] + [{'ms_level': 2, 'precursor': 500.0}]
        f = self._file('tracks.mzML', spectra)
        a = extract_massTracks_(f, 5, 100, 3, 1000)
        self.assertEqual(len(a['rt_times']), 30)
        self.assertIsNotNone(a['acquisition_time'])
        self.assertEqual(len(extract_ms2_spectra_(f)['ms2_spectra']), len(a['ms2_spectra']))


if __name__ == '__main__':
    unittest.main()
