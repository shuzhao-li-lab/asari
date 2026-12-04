"""Utility code that doesn't fit into a specific class."""

import multiprocessing as mp
import os
import time
import hashlib
from sys import platform
import zipfile
from io import BytesIO
from importlib import resources as pkg_resources

import json
import requests

import numpy as np
import pymzml
import tqdm

try:
    from khipu.ion_patterns import is_extended_modification
except ImportError:     # khipu < 3.0.1
    def is_extended_modification(modification):
        """True for a khipu modification from the extended search, e.g. 'M+H+,H2O' (khipu >= 3);
        such a feature can be in several empCpds. False for main adducts, e.g. 'Na/H, 2x charged'."""
        return any('charged' not in part for part in str(modification).split(',')[1:])


class NpEncoder(json.JSONEncoder):
    """
    To handle numpy data types in JSON, using
    Jie Young's solution at StackOverflow:
    https://stackoverflow.com/questions/50916422/python-typeerror-object-of-type-int64-is-not-json-serializable

    Will change to use json_tricks
    """
    def default(self, obj):
        """
        This function converts obj into something that can be serialized by JSON, largely for
        handling numpy datatypes that, despite being largely equivalent to their pure python
        equivalents, cannot be serialized.

        Parameters
        ----------
        obj: np.integer or np.floating or np.ndarray or other serializable object instance
            for the numpy objects above, they are cast to their python 'equivalents', i.e.,
            np.integer -> int, np.floating -> float, np.ndarray -> list, else, the object
            is converted to its default serialization representation.
        """

        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        return super(NpEncoder, self).default(obj)

def bulk_process(command, arguments, jobs_per_worker=False):
    """
    Multiprocessing for pooling tasks.

    Not considering distributed computing (e.g. dask) because it's easier to parallelize projects than computing.
    """
    n_workers = get_number_of_workers(jobs_per_worker)
    ctx = mp.get_context('fork') if platform != 'win32' else mp.get_context()
    with ctx.Pool(n_workers) as client:
        return client.starmap(command, [(arg,) for arg in arguments])


def bulk_process_files(command, arguments, files, jobs_per_worker=False):
    """
    Multiprocessing of one job per input file, as bulk_process, with dynamic scheduling for load balance:
    jobs are sent one at a time (chunksize 1), largest files first, so that no worker is left with a long tail
    (e.g. a chunk of files on a slower core). Results are returned in the order of arguments.

    Parameters
    ----------
    command : function
        worker function taking one argument.
    arguments : list
        one argument per job.
    files : list[str]
        input file of each job, co-indexed with arguments; file size sets the job order.
    jobs_per_worker : int
        number of worker processes, as parameters['multicores'].
    """
    def size(f):
        try:
            return os.path.getsize(f)
        except (OSError, TypeError):
            return 0
    order = sorted(range(len(arguments)), key=lambda ii: -size(files[ii]))
    n_workers = get_number_of_workers(jobs_per_worker)
    ctx = mp.get_context('fork') if platform != 'win32' else mp.get_context()
    with ctx.Pool(n_workers) as client:
        results = client.map(command, [arguments[ii] for ii in order], chunksize=1)
    ordered = [None] * len(arguments)
    for ii, r in zip(order, results):
        ordered[ii] = r
    return ordered


def get_number_of_workers(multicores):
    """
    Number of worker processes from parameters['multicores']:
    all CPU cores if 0, None or 'auto' (default 0), else the given number, at most the number of CPU cores.
    """
    if not multicores or multicores == 'auto':
        return mp.cpu_count()
    return max(1, min(int(multicores), mp.cpu_count()))


def fork_process_shared(command, shared_data, number_of_jobs, multicores, batches_per_worker=16):
    """
    Multiprocessing where workers share data with the main process instead of receiving pickled copies.
    shared_data is placed in FORK_SHARED before the pool is created, so that forked workers inherit it
    (copy on write; numpy arrays are not copied unless written).
    Jobs 0..number_of_jobs-1 are sent as batches of contiguous job indices, several batches per worker
    for load balance; command(batch) reads FORK_SHARED and returns a list of results, one per job index.
    Returns the list of results in job order. Without the fork start method (Windows), runs in this process.
    """
    n_workers = min(get_number_of_workers(multicores), max(number_of_jobs, 1))
    batch_size = max(1, -(-number_of_jobs // (n_workers * batches_per_worker)))
    batches = [range(i, min(i + batch_size, number_of_jobs)) for i in range(0, number_of_jobs, batch_size)]
    FORK_SHARED.clear()
    FORK_SHARED.update(shared_data)
    try:
        if platform == 'win32' or n_workers <= 1:
            results = [command(b) for b in batches]
        else:
            with mp.get_context('fork').Pool(n_workers) as client:
                results = client.map(command, batches, chunksize=1)
    finally:
        FORK_SHARED.clear()
    return [x for batch in results for x in batch]


# data shared with forked workers in fork_process_shared
FORK_SHARED = {}


def write_readme(outdir, subcommand):
    """Write README.txt in a result directory, text by subcommand (process, deconvolute, annotate, join)."""
    from .default_parameters import README_DOCS
    with open(os.path.join(outdir, 'README.txt'), 'w', encoding='utf-8') as f:
        f.write(README_DOCS[subcommand])


def download_and_unzip_to_pkg_resources(url, package, subdir="data"):
    """Downloads a ZIP archive from a URL and extracts it into a package's resource directory."""
    print("HERE")
    # Get the package directory
    package_dir = os.path.dirname(pkg_resources.files(package))

    # Target extraction directory within the package
    extract_to = os.path.join(package_dir, subdir)
    os.makedirs(extract_to, exist_ok=True)  # Ensure the directory exists

    # Download the ZIP file
    response = requests.get(url, stream=True)
    response.raise_for_status()

    # Extract the ZIP archive to the target directory
    with zipfile.ZipFile(BytesIO(response.content)) as zip_ref:
        zip_ref.extractall(extract_to)

    print(f"Extracted to: {extract_to}")

def download_and_unzip(url, extract_to):
    """Downloads a ZIP archive from a URL and extracts it to the specified directory."""
    response = requests.get(url, stream=True)
    response.raise_for_status()  # Raise an error for bad responses

    with zipfile.ZipFile(BytesIO(response.content)) as zip_ref:
        zip_ref.extractall(extract_to)

    print(f"Extracted to: {extract_to}")

def validate_mzml_file(file):
    """Return True if file can be read as mzML."""
    try:
        with pymzml.run.Reader(file) as reader:
            for spec in reader:
                pass
    except:
        return False
    return True

def build_boolean_dict():
    """Return dict mapping common strings and numbers to booleans."""
    return {
        'T': True,
        'F': False,
        1: True,
        0: False,
        'True': True,
        'False': False,
        'TRUE': True,
        'FALSE': False,
        'true': True,
        'false': False
    }

def sizeof_fmt(num, suffix="B"):
    """Format number of bytes as human readable size."""
    for unit in ("", "Ki", "Mi", "Gi", "Ti", "Pi", "Ei", "Zi"):
        if abs(num) < 1024.0:
            return f"{num:3.1f}{unit}{suffix}"
        num /= 1024.0
    return f"{num:.1f}Yi{suffix}"

def checksum_file(file, chunksize=16384):
    """Return MD5 checksum of file."""
    assert os.path.isfile(file)
    hash_md5 = hashlib.md5()
    with open(file, 'rb') as f:
        for chunk in iter(lambda: f.read(chunksize), b''):
            hash_md5.update(chunk)
    return hash_md5.hexdigest()

def wait_with_pbar(wait=5):
    """Wait for a number of seconds with a progress bar."""
    for _ in tqdm.tqdm(range(wait), total=wait, desc="waiting..."):
        time.sleep(1)

def get_ionization_mode_mzml(mzml_file, limit=50):
    """Get ionization modes from the first scans of an mzML file."""
    ion_modes = set()
    i = 0
    with pymzml.run.Reader(mzml_file.path) as reader:
        for spec in reader:
            i += 1
            assert 'positive scan' in spec or 'negative scan' in spec
            if spec['positive scan']:
                ion_modes.add("pos")
            else:
                ion_modes.add("neg")
            if len(ion_modes) > 1:
                return "mixed"
            if i > limit:
                break
    return list(ion_modes)[0]
