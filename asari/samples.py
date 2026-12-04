"""Sample classes, for mass tracks and metadata per input file."""

import pickle
import zipfile
from concurrent.futures import ThreadPoolExecutor

from .mass_functions import flatten_tuplelist

import numpy as np

SPARSE_FORMAT = 'sparse_v1'


def encode_mass_tracks(list_mass_tracks):
    """
    Sparse storage of mass tracks for the on-disk cache: only nonzero intensities are kept.
    All tracks are packed into three arrays (offsets per track, scan index, intensity values),
    which pickle fast and are about 5x smaller than dense tracks. Other track fields are kept as is.
    Decoded by decode_mass_tracks.
    """
    rt_length = len(list_mass_tracks[0]['intensity']) if list_mass_tracks else 0
    idx_dtype = np.uint16 if rt_length <= 65536 else np.int32
    index = [np.flatnonzero(t['intensity']) for t in list_mass_tracks]
    return {
        'format': SPARSE_FORMAT,
        'rt_length': rt_length,
        'dtype': str(list_mass_tracks[0]['intensity'].dtype) if list_mass_tracks else 'float32',
        'meta': [{k: v for k, v in t.items() if k != 'intensity'} for t in list_mass_tracks],
        'offsets': np.cumsum([0] + [len(i) for i in index]).astype(np.int64),
        'index': np.concatenate(index).astype(idx_dtype) if index else np.zeros(0, idx_dtype),
        'values': (np.concatenate([t['intensity'][i] for t, i in zip(list_mass_tracks, index)])
                   if index else np.zeros(0, np.float32)),
    }


def encode_sparse_mass_tracks(meta, tracks, rt_length):
    """
    As encode_mass_tracks, from mass tracks already sparse: meta (list of dicts without 'intensity') and
    tracks ((scan indices, values) per track, as chromatograms.sparse_track_from_points), co-indexed.
    Same result as encode_mass_tracks on the dense tracks of rt_length.
    """
    if not meta:
        rt_length = 0
    idx_dtype = np.uint16 if rt_length <= 65536 else np.int32
    return {
        'format': SPARSE_FORMAT,
        'rt_length': rt_length,
        'dtype': str(np.dtype(tracks[0][1].dtype)) if meta else 'float32',
        'meta': meta,
        'offsets': np.cumsum([0] + [len(i) for i, _ in tracks]).astype(np.int64),
        'index': np.concatenate([i for i, _ in tracks]).astype(idx_dtype) if meta else np.zeros(0, idx_dtype),
        'values': np.concatenate([v for _, v in tracks]) if meta else np.zeros(0, np.float32),
    }


def decode_mass_tracks(encoded):
    """
    Decode sparse mass tracks from encode_mass_tracks to list_mass_tracks with dense intensity arrays.
    Intensities are rows of one 2D array (read-only use downstream; remapping makes copies).
    A list (dense tracks, from earlier versions) is returned unchanged.
    """
    if not isinstance(encoded, dict) or encoded.get('format') != SPARSE_FORMAT:
        return encoded
    n, offsets, index, values = len(encoded['meta']), encoded['offsets'], encoded['index'], encoded['values']
    dense = np.zeros((n, encoded['rt_length']), dtype=encoded['dtype'])
    # filled in chunks of tracks: temporary index arrays stay small (~2 MB) at the speed of one vectorized
    # assignment; one assignment for all tracks needed ~30% of the dense array as temporaries
    for start in range(0, n, 1000):
        end = min(n, start + 1000)
        a, b = offsets[start], offsets[end]
        rows = np.repeat(np.arange(start, end, dtype=np.int32), np.diff(offsets[start:end + 1]))
        dense[rows, index[a:b]] = values[a:b]
    list_mass_tracks = []
    for ii, meta in enumerate(encoded['meta']):
        track = dict(meta)
        track['intensity'] = dense[ii]
        list_mass_tracks.append(track)
    return list_mass_tracks

class SparseMassTracks:
    """
    Sequence of sparse mass tracks (from encode_mass_tracks), without decoding all tracks to dense arrays.
    Indexing a track (tracks[ii]) returns the track dict with a dense intensity array, decoded on access,
    so that code using a few tracks (e.g. RT calibration on landmark tracks) needs no full decode.
    The sparse arrays (offsets, index, values) are used directly by vectorized code
    (CompositeMap.build_composite_tracks, CompositeMap.extract_features_per_sample).
    """
    def __init__(self, encoded):
        if not isinstance(encoded, dict) or encoded.get('format') != SPARSE_FORMAT:
            encoded = encode_mass_tracks(encoded)       # dense tracks, e.g. from earlier versions
        self.rt_length = encoded['rt_length']
        self.dtype = np.dtype(encoded['dtype'])
        self.meta = encoded['meta']
        self.offsets, self.index, self.values = encoded['offsets'], encoded['index'], encoded['values']

    def __len__(self):
        return len(self.meta)

    def __getitem__(self, ii):
        ii = range(len(self.meta))[ii]                 # IndexError and negative indices as list
        a, b = self.offsets[ii], self.offsets[ii + 1]
        track = dict(self.meta[ii])
        track['intensity'] = np.zeros(self.rt_length, dtype=self.dtype)
        track['intensity'][self.index[a:b]] = self.values[a:b]
        return track

    def __iter__(self):
        for ii in range(len(self.meta)):
            yield self[ii]


def prefetch_sparse_masstracks(samples):
    """
    Iterate (sample, SparseMassTracks) over samples in order, loading the next sample's mass tracks
    in a background thread while the current one is processed (file reading overlaps computing).
    At most two samples' sparse data are in memory.
    """
    samples = list(samples)
    if not samples:
        return
    with ThreadPoolExecutor(max_workers=1) as executor:
        future = executor.submit(samples[0].get_sparse_masstracks)
        for ii, sample in enumerate(samples):
            tracks = future.result()
            if ii + 1 < len(samples):
                future = executor.submit(samples[ii + 1].get_sparse_masstracks)
            yield sample, tracks


class SimpleSample:
    """
    Lightweight class of an experimental sample to facilitate workflow.
    The primary use of this class is managing data stroage and retreival at sample level.

    Depending on database_mode, sample list_mass_tracks are stored in memory, or on disk, or in DB.
    Function to get mass tracks from a mzML file is in process.process_project and ``batch_EIC_from_samples_``.
    Peaks and empCpds are determined in constructors.CompositeMap.
    """
    def __init__(self, registry={},
                 experiment=None, database_mode='ondisk', mode='pos',
                 is_reference=False):
        """
        Build a lightweight sample class.

        Parameters
        ----------
        registry : dict
            sample_registry, a dictionary like {'sample_id': ii, 'input_file': file},
            generated by process.register_samples.
        experiment : ext_Experiment instance
            mostly required pointer to ext_Experiment instance, in order to get parameters.
        database_mode : str, optional, default: 'ondisk
            'ondisk' or 'memory' (run in memory, only small studies).
        mode: str, optional, default: 'pos'
            ionization mode, 'pos' or 'neg'. This should be consistent with experiment and registry if given.

        Note
        ----
        m/z calibration is performed in m/z alignment for "small studies",
        where mass tracks are assembled to MassGrid via landmark peaks with m/z calibration per sample.
        For larger studies, m/z alignment is done via NN clustering, where m/z accuracy
        is not checked during MassGrid construction. But it is checked during DB annotation.
        """
        self.experiment = experiment
        self.mode = mode
        self.database_mode = database_mode
        self.is_reference = is_reference
        self.__registry = registry

        self.input_file = registry['input_file']
        self.name = registry['name']
        self.sample_id = registry['sample_id']
        self.data_location = registry['data_location']
        self.track_mzs = registry['track_mzs']
        self.track_max_intensity = registry.get('track_max_intensity')  # co-indexed with track_mzs
        self.max_scan_number = registry['max_scan_number']
        self.anchor_mz_pairs = registry['anchor_mz_pairs']
        self.rt_numbers = registry['list_scan_numbers']
        self.list_retention_time = registry['list_retention_time']

        # dense mass tracks kept on the instance, e.g. for the reference sample; else decoded on access
        self.list_mass_tracks = []
        # memory mode: mass tracks are kept sparse (encode_mass_tracks) in the sample registry
        self._stored_mass_tracks = registry['sample_data']['list_mass_tracks'] \
            if self.database_mode == 'memory' else None

        self._mz_landmarks_ = flatten_tuplelist(self.anchor_mz_pairs)
        self.rt_landmarks = []  # to populate at CMAP.calibrate_sample_RT

        # These are critical RT calibration functions, index mapping with the reference sample
        self.rt_cal_dict = None
        self.reverse_rt_cal_dict = None
        self.is_rt_aligned = is_reference      # init value False unless is_reference

        # placeholder
        self.mz_calibration_function = None

    @property
    def list_scan_numbers(self):
        """Return list of scan numbers."""
        return self.__registry['list_scan_numbers']


    @staticmethod
    def get_mass_tracks_for_sample(sample):
        """Return mass tracks and anchors of sample."""
        return sample.get_masstracks_and_anchors()

    def get_masstracks_and_anchors(self):
        """
        Retrieve list_mass_tracks for this sample if not alrady in memory.

        Returns
        -------
        A list of all mass tracks in this sample.

        Note
        ----
        Mass tracks are the bulk of data per sample, kept sparse in memory or on disk depending on
        database_mode, and decoded to dense arrays here on each access.
        list_mass_tracks is accessed twice in this version of asari:
        1) RT calibration and building composite map
        2) extraction of peak areas for features
        """
        if self.list_mass_tracks:     # dense tracks already on this instance, e.g. reference sample
            return self.list_mass_tracks
        elif self._stored_mass_tracks is not None:
            return decode_mass_tracks(self._stored_mass_tracks)
        else:
            return self._get_sample_data()['list_mass_tracks']


    def get_sparse_masstracks(self):
        """
        Mass tracks of this sample as SparseMassTracks, without decoding to dense arrays
        (dense tracks on the instance, e.g. reference sample, are encoded).
        Used for composite mass tracks and peak area extraction; same data as get_masstracks_and_anchors.
        """
        if self.list_mass_tracks:
            return SparseMassTracks(self.list_mass_tracks)
        elif self._stored_mass_tracks is not None:
            return SparseMassTracks(self._stored_mass_tracks)
        else:
            return SparseMassTracks(
                SimpleSample.load_intermediate(self.data_location, decode=False)['list_mass_tracks'])

    def get_rt_calibration_records(self):
        """
        Returns a dictionary of sample_id, name,
        rt_landmarks (list of apex scan numbers for the peaks used in RT calibration),
        reverse_rt_cal_dict (key=reference scan number, value=sample specific scan number).
        """
        return {
            'sample_id': self.sample_id,
            'name': self.name,
            'rt_landmarks': self.rt_landmarks,
            'reverse_rt_cal_dict': self.reverse_rt_cal_dict,
        }

    def _get_sample_data(self):
        """
        Wrapper of _retrieve_from_disk function.
        Old function kept to leave room for additional logics.

        Note:
            Potential use of database_mode, e.g.
            if self.database_mode == 'ondisk':
                return self._retrieve_from_disk()
            elif: self.database_mode == 'firebase':
                return self.retrieve_from_db()
        """
        return SimpleSample.load_intermediate(self.data_location)

    def _retrieve_from_disk(self):
        return SimpleSample.load_intermediate(self.data_location)

    @staticmethod
    def load_intermediate(data_location, decode=True):
        """
        Retrieve sample data from local pickle file; sparse mass tracks are decoded to dense arrays
        unless decode is False. zip and json formats are experimental, not used now.
        """
        # print("Loading intermediate: ", data_location)
        sample_data = None
        if zipfile.is_zipfile(data_location):
            with zipfile.ZipFile(data_location, 'r') as z:
                with z.open(z.namelist()[0]) as f:
                    if z.namelist()[0].endswith('.pickle'):
                        sample_data = pickle.load(f)
                    elif z.namelist()[0].endswith('.json'):
                        import json_tricks as json
                        sample_data = json.loads(f.read().decode('utf-8'))
        else:
            if data_location.endswith('.pickle'):
                with open(data_location, 'rb') as f:
                    sample_data = pickle.load(f)
            elif data_location.endswith('.json'):
                import json_tricks as json
                with open(data_location, 'r') as f:
                    sample_data = json.load(f)
            else:
                raise ValueError("Unknown file format: ", data_location)
        if sample_data is None:
            raise ValueError("Failed to load sample data from: ", data_location)
        if decode:
            sample_data['list_mass_tracks'] = decode_mass_tracks(sample_data['list_mass_tracks'])
        return sample_data
