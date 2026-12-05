"""
Fast reader of mzML spectra for mass track extraction, with pymzml as fallback.

MS1 spectra are parsed directly from the file (memory-mapped): each <spectrum> element is located
by byte search, its cvParams read by regular expressions, and binary arrays decoded with base64, zlib
and numpy, as pymzml does. MS2 spectra are passed to pymzml (pymzml.spec.Spectrum on the spectrum
element), so that MS/MS processing (e.g. peaks('centroided')) is pymzml's.
Results are identical to pymzml.run.Reader for the spectrum attributes used in asari:
ms_level, scan_time_in_minutes(), mz, i; and info['start_time'] (from pymzml.run.Reader).

Anything outside the common mzML layout (gzip, numpress, referenceable parameter groups in spectra,
namespace prefixes, unusual units or data types, XML entities in values, unexpected spectrum count)
raises UnsupportedMzML; read_mzml_spectra then reads the file with pymzml instead.
"""

import base64
import mmap
import re
import zlib
import xml.etree.ElementTree as ElementTree

import numpy as np
import pymzml


class UnsupportedMzML(Exception):
    """mzML content outside the fast reader; to be read by pymzml."""


_SPECTRUM_START = re.compile(rb'<spectrum[\s>]')
_SPECTRUM_END = b'</spectrum>'
_TAG = re.compile(rb'<([A-Za-z_][\w.:-]*)(\s[^>]*?)?/?>')
_ATTR = re.compile(rb'([\w.:-]+)\s*=\s*(?:"([^"]*)"|\'([^\']*)\')')
_BINARY_ARRAY_START = re.compile(rb'<binaryDataArray[\s>]')
_BINARY_ARRAY_END = b'</binaryDataArray>'
_ROOT_NS = re.compile(rb'<(?:indexedmzML|mzML)[^>]*?\sxmlns\s*=\s*"([^"]+)"')
_SPECTRUM_COUNT = re.compile(rb'<spectrumList\s[^>]*?count\s*=\s*"(\d+)"')

# data types as pymzml (_get_encoding_parameters, _decode_to_numpy): accession, name, numpy dtype
_DATA_TYPES = (('MS:1000521', '32-bit float', np.float32),
               ('MS:1000523', '64-bit float', np.float64),
               ('MS:1000519', '32-bit integer', np.int32),
               ('MS:1000522', '64-bit integer', np.int64))
_TIME_UNITS = {'second': lambda t: t / 60.0, 'minute': lambda t: t, 'hour': lambda t: t * 60.0}


def _attributes(attr_bytes):
    """Attributes of an XML tag as dict of str; UnsupportedMzML on entities (not unescaped here)."""
    attrs = {}
    for m in _ATTR.finditer(attr_bytes or b''):
        value = m.group(2) if m.group(2) is not None else m.group(3)
        if b'&' in value:
            raise UnsupportedMzML("XML entity in attribute value")
        attrs[m.group(1).decode()] = value.decode()
    return attrs


def _tags(data):
    """(tag, attributes) of start or empty tags in data, in document order."""
    for m in _TAG.finditer(data):
        yield m.group(1), m.group(2)


def _first_param(data, accession, tag=None):
    """Attributes of the first element (cvParam if tag) with this accession in data, or None."""
    key = accession                                  # verified by parsing the tag (either quote style)
    pos = data.find(key)
    while pos != -1:
        start = data.rfind(b'<', 0, pos)
        m = _TAG.match(data, start)
        if m is not None and (tag is None or m.group(1) == tag):
            attrs = _attributes(m.group(2))
            if attrs.get('accession') == accession.decode():
                return attrs
        pos = data.find(key, pos + 1)
    return None


def _array_params(section, _cache={}):
    """
    (cvParam names, compression names, numpy dtype) of a binaryDataArray from its parameter section,
    as pymzml _get_encoding_parameters; cached by section bytes.
    """
    hit = _cache.get(section)
    if hit is None:
        params = [_attributes(attr) for tag, attr in _tags(section) if tag == b'cvParam']
        if any('name' not in p for p in params):
            raise UnsupportedMzML("cvParam without name")
        names = [p['name'] for p in params]
        compression = [n for n in names if 'compression' in n]
        if any('numpress' in n.lower() for n in compression):
            raise UnsupportedMzML("numpress compression")
        data_type = None
        for accession, type_name, dtype in _DATA_TYPES:
            hits = [p for p in params if p.get('accession') == accession]
            if hits:
                if hits[0]['name'] != type_name:
                    raise UnsupportedMzML("data type name " + hits[0]['name'])
                data_type = dtype
                break
        if data_type is None:
            raise UnsupportedMzML("data type")
        if len(_cache) > 1000:
            _cache.clear()
        hit = _cache[section] = (names, compression, data_type)
    return hit


class FastSpectrum:
    """
    MS1 (or other non-MS2) spectrum parsed by the fast reader, with the attributes used by asari as
    in pymzml.spec.Spectrum: ms_level, scan_time_in_minutes(), mz, i (decoded on first access).
    """
    __slots__ = ('ms_level', '_block', '_header_end', '_scan_time_in_minutes', '_mz', '_i', '_arrays')

    def __init__(self, block, header_end, ms_level):
        self._block, self._header_end, self.ms_level = block, header_end, ms_level
        self._scan_time_in_minutes = self._mz = self._i = self._arrays = None

    def scan_time_in_minutes(self):
        if self._scan_time_in_minutes is None:
            # first element with accession MS:1000016 in the spectrum (pymzml: .//*[@accession=...])
            attrs = _first_param(self._block[:self._header_end], b'MS:1000016') or \
                _first_param(self._block, b'MS:1000016')
            if attrs is None or 'value' not in attrs:
                raise UnsupportedMzML("no scan start time")
            unit = attrs.get('unitName', 'unicorns').lower()
            if unit not in _TIME_UNITS:
                raise UnsupportedMzML("scan time unit " + unit)
            self._scan_time_in_minutes = _TIME_UNITS[unit](float(attrs['value']))
        return self._scan_time_in_minutes

    @property
    def mz(self):
        if self._mz is None:
            self._mz = self._decode('m/z array')
        return self._mz

    @property
    def i(self):
        if self._i is None:
            self._i = self._decode('intensity array')
        return self._i

    def _binary_arrays(self):
        """{array name: (data, compression names, data type name)} of binaryDataArray elements, first of each."""
        if self._arrays is None:
            self._arrays = {}
            block, pos = self._block, self._header_end
            while True:
                m = _BINARY_ARRAY_START.search(block, pos)
                if m is None:
                    break
                end = block.find(_BINARY_ARRAY_END, m.end())
                if end == -1:
                    raise UnsupportedMzML("unclosed binaryDataArray")
                content, pos = block[m.end():end], end + len(_BINARY_ARRAY_END)
                b_start = content.find(b'<binary')
                if b_start == -1:
                    raise UnsupportedMzML("binaryDataArray without binary")
                b_tag_end = content.find(b'>', b_start)
                if content[b_tag_end - 1:b_tag_end] == b'/':
                    binary = b''                                    # <binary/>
                else:
                    b_end = content.find(b'</binary>', b_tag_end)
                    if b_end == -1:
                        raise UnsupportedMzML("unclosed binary")
                    binary = content[b_tag_end + 1:b_end]
                # parameters of the array (after the start tag, before <binary>), usually the same in all spectra
                names, compression, data_type = _array_params(content[content.find(b'>') + 1:b_start])
                for name in names:
                    if name in ('m/z array', 'intensity array') and name not in self._arrays:
                        self._arrays[name] = (binary, compression, data_type)
        return self._arrays

    def _decode(self, array_name):
        arrays = self._binary_arrays()
        if array_name not in arrays:
            raise UnsupportedMzML("no " + array_name)
        data, compression, dtype = arrays[array_name]
        out = base64.b64decode(data)
        if not len(out):
            return np.array([])
        if 'zlib' in compression or 'zlib compression' in compression:
            out = zlib.decompress(out)
        return np.frombuffer(out, dtype)


class MzMLReader:
    """
    Iterates spectra of an mzML file in document order, as pymzml.run.Reader (chromatograms skipped).
    info is pymzml.run.Reader(infile).info (header). MS2 spectra are pymzml.spec.Spectrum objects.
    Raises UnsupportedMzML, at opening or during iteration, if the file is not for the fast reader.
    """
    def __init__(self, infile):
        if not infile.lower().endswith('.mzml'):
            raise UnsupportedMzML("not an uncompressed .mzML file")
        self.pymzml_reader = pymzml.run.Reader(infile)          # header, obo version, MS precisions
        self.pymzml_reader.close()                              # spectra are read here, not by pymzml
        self.info = self.pymzml_reader.info
        self.infile = infile

    def __iter__(self):
        with open(self.infile, 'rb') as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as data:
            head = data[:100000]
            ns = _ROOT_NS.search(head)
            if ns is None:
                raise UnsupportedMzML("no default mzML namespace")
            namespace = ns.group(1)
            count = _SPECTRUM_COUNT.search(data)
            list_start = count.start() if count else -1
            if list_start == -1:
                raise UnsupportedMzML("no spectrumList")
            expected = int(count.group(1))
            ref_group = self.info.get("referenceable_param_group_list", False)
            n_found, pos = 0, list_start
            while True:
                m = _SPECTRUM_START.search(data, pos)
                if m is None:
                    break
                end = data.find(_SPECTRUM_END, m.start())
                if end == -1:
                    raise UnsupportedMzML("unclosed spectrum")
                end += len(_SPECTRUM_END)
                block = data[m.start():end]
                pos = end
                n_found += 1
                yield self._spectrum(block, namespace, ref_group)
            if n_found != expected:
                raise UnsupportedMzML("spectrum count %d, expected %d" % (n_found, expected))

    def _spectrum(self, block, namespace, ref_group):
        if b'referenceableParamGroupRef' in block or b'<![CDATA[' in block or b'<!--' in block:
            raise UnsupportedMzML("parameter group reference, CDATA or comment in spectrum")
        header_end = block.find(b'<binaryDataArrayList')
        if header_end == -1:
            header_end = len(block)
        attrs = _first_param(block[:header_end], b'MS:1000511', tag=b'cvParam') or \
            _first_param(block, b'MS:1000511', tag=b'cvParam')
        ms_level = int(attrs['value']) if attrs is not None else None
        if ms_level == 2:
            # MS/MS spectra by pymzml, as pymzml.run.Reader.__next__
            element = ElementTree.fromstring(block.replace(b'<spectrum', b'<spectrum xmlns="' + namespace + b'"', 1))
            spectrum = pymzml.spec.Spectrum(element, obo_version=self.pymzml_reader.OT.version)
            if ref_group:
                spectrum._set_params_from_reference_group(self.info["referenceable_param_group_list_element"])
            spectrum.measured_precision = self.pymzml_reader.ms_precisions[spectrum.ms_level]
            return spectrum
        return FastSpectrum(block, header_end, ms_level)


def read_mzml_spectra(infile, collect):
    """
    Run collect(reader) on the fast reader (MzMLReader) of infile, or on pymzml.run.Reader(infile)
    if the file is not supported by the fast reader (UnsupportedMzML, at any point: collect starts over).
    collect iterates the reader and returns its result; it must not keep state between calls.
    """
    try:
        return collect(MzMLReader(infile))
    except UnsupportedMzML:
        reader = pymzml.run.Reader(infile)
        try:
            return collect(reader)
        finally:
            reader.close()
