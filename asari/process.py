"""
Main workflow for subcommand `process`: sample registry, mass track extraction per file,
then project processing via ext_Experiment (renamed from workflow.py in asari 2.0).

ext_Experiment is the container for whole project data.
sample_registry is the dict to track sample information and status,
outside class to facilitate multiprocessing.
Heavy lifting is in constructors.CompositeMap,
    which contains MassGrid for correspondence, and FeatureList from feature/peak detection.

"""
import time
import os
import pickle
import numpy as np

import json_tricks as json
from mass2chem.search import find_mzdiff_pairs_from_masstracks

from .mass_functions import all_mass_paired_mapping
from .experiment import ext_Experiment
from .chromatograms import extract_massTracks_, extract_ms2_spectra_
from .utils import bulk_process
from .samples import encode_mass_tracks


# -----------------------------------------------------------------------------
# main workflow for `process`
# -----------------------------------------------------------------------------

def workflow_setup(list_input_files, parameters):
    """
    This defines the main work flow in processing a list of LC-MS or GC-MS files, 
    and uses sample_registry for parallel processing (batch_EIC_from_samples_),
    where mass tracks are extracted per sample. 
    Returns ext_Experiment instance. 
    """
    sample_registry = register_samples(list_input_files)
    if parameters['database_mode'] == 'auto':
        if len(list_input_files) <= parameters['project_sample_number_small']:
            parameters['database_mode'] = 'memory'
        else:
            parameters['database_mode'] = 'ondisk'
    time_stamp = [str(x) for x in time.localtime()[1:6]]
    parameters['time_stamp'] = ':'.join(time_stamp)
    create_export_folders(parameters, ''.join(time_stamp))

    results = batch_EIC_from_samples_(sample_registry, parameters)
    for sid, sam in sample_registry.items():
        sam.update(results[sid])        # sam['sample_data'] is used only in memory mode
        sam['name'] = os.path.basename(sam['input_file']).replace('.mzML', '')
    if not [v for v in sample_registry.values() if v['status:eic'] == 'passed']:
        raise Exception("No data was processed, check the input files.")
    
    return ext_Experiment(sample_registry, parameters)

def process_project(list_input_files, parameters):
    """
    This defines the main work flow in processing a list of LC-MS files,
    creates the output folder with a time stamp, and uses sample registry to coordinate parallel processing.
    The project data are tracked in experiment.ext_Experiment class.

    Parameters
    ----------
    list_input_files : list[str]
        list of centroided mzML filepaths from LC-MS metabolomics. Usually found in a folder.
    parameters : dict
        parameter dictionary passed from main.py,
        which imports from default_parameters and updates the dict by user arguments.

    Outputs
    -------
    A local folder with asari processing result, e.g::

        rsvstudy_427105156
        ├── README.txt
        ├── Feature_table.tsv
        ├── pickle
        │   ├── Blank_20210803_003.pickle
        │   ├── ...
        └── project.json

    With --diagnosis True, _mass_grid_mapping.csv and cmap.pickle (for viz) are added.
    LCMSMS and MSMS workflows add ms2_spectra.json and ms2_spectra.msp
    (or ms2_spectra_<sample>.msp per input file if --cluster_ms2 F); MSMS has no feature table.
    There is no export/ subdirectory since asari 2.0.


    The pickle folder is removed after the processing by default.
    """
    if parameters['workflow'] == "MSMS":
        # MS2 spectra only, no mass tracks
        EE = workflow_setup_MSMS(list_input_files, parameters)
    else:
        # mass track extraction per file is done in workflow_setup
        EE = workflow_setup(list_input_files, parameters)
    print(f'Processing Experiment Using {parameters["workflow"]} Workflow...')

    if parameters['workflow'] == "LC":
        EE.process_all_LC() 

    elif parameters['workflow'] == "GC":
        # processing is mostly same for LC and GC; parameters['kovats'] is checked at export to add RI
        EE.process_all_LC()     

    elif parameters['workflow'] == "DIMS":
        EE.process_all_DIMS()

    elif parameters['workflow'] == "LCMSMS":
        EE.process_all_LCMSMS()

    elif parameters['workflow'] == "MSMS":
        EE.process_all_MSMS()

    else:
        print("Workflow not supported. Error 100.")

    EE.export_all(diagnosis=parameters['diagnosis'])

    if parameters['database_mode'] != 'memory':
        remove_intermediate_pickles(parameters)


def read_project_dir(directory, file_pattern='.mzML'):
    """
    This reads centroided LC-MS files from directory.
    Returns a list of files that match file_pattern.

    Parameters
    ----------
    directory: str
        path to a directory containing mzML files
    file_pattern: str, optional, default: '.mzML'
        files with this substring will be ingested

    Return
    ------
    list of paths to files containing the file_pattern

    """
    print("Working on ~~ %s ~~ \n\n" %directory)
    return [os.path.join(directory, f) for f in os.listdir(directory) if file_pattern in f]

def read_project_file(project_file, file_pattern='.mzML'):
    """
    This reads centroided LC-MS files from a file list.
    Returns a list of files that match file_pattern.

    This is useful for running Asari across filesystems,
    or when another tool needs to request Asari processing but
    we need to read the files in place.

    Parameters
    ----------
    directory: str
        path to a directory containing mzML files
    file_pattern: str, optional, default: '.mzML'
        files with this substring will be ingested

    Return
    ------
    list of paths to files containing the file_pattern

    """
    print("Working on ~~ %s ~~ \n\n" %project_file)
    with open(project_file) as project_filehandle:
        return [os.path.abspath(l.strip()) for l in project_filehandle.readlines() if file_pattern in l]

def register_samples(list_input_files):
    """
    Establish sample_id here, return sample_registry as a dictionary.

    Parameters
    ---------
    list_input_files: list[str]
        list of input filepaths, each representing a sample

    Return
    ------
    sample_registry, a dictionary of integer sample id's to filepaths
    """
    return {ii : {'sample_id': ii, 'input_file': file} for ii, file in enumerate(list_input_files)}


def create_export_folders(parameters, time_stamp=None):
    """
    Creates local directory for storing temporary files and output result.
    The project directory is created under parameters['outdir'], as <project_name>_<time_stamp>;
    the time stamp avoids overwriting existing projects. parameters['outdir'] is updated to it.

    Parameters
    ----------
    paramaters: dict
        passed from main.py to get outdir and project_name
    time_stamp: str
        a time_stamp string to prevent overwriting existing projects
    """
    if time_stamp is None:
        time_stamp = parameters['time_stamp_for_dir']
    parameters['outdir'] = os.path.join(parameters['outdir'], '_'.join([parameters['project_name'], time_stamp]))

    os.makedirs(parameters['outdir'])
    # all outputs are under outdir (no export/ subdirectory since asari 2.0); pickle/ is temporary
    parameters['tmp_pickle_dir'] = os.path.join(parameters['outdir'], 'pickle')
    try:
        os.mkdir(parameters['tmp_pickle_dir'])
    except FileExistsError:
        print("Warning, pickle directory exists, this is normal in some circumstances")


def remove_intermediate_pickles(parameters):
    """
    Remove all temporary files under pickle/ to free up disk space.

    Parameters
    ----------
    paramaters: dict
        passed from main.py to get tmp_pickle_dir
    """
    assert parameters['reuse_intermediates'] is None, "Cannot remove when reuse_intermediates is set."
    print("Removing temporary pickle files...")
    for f in os.listdir(parameters['tmp_pickle_dir']):
        os.remove( os.path.join(parameters['tmp_pickle_dir'], f) )
    try:
        os.rmdir(parameters['tmp_pickle_dir'])
    except Exception as _:
        print("Failed to remove directory %s." %parameters['tmp_pickle_dir'])


def workflow_setup_MSMS(list_input_files, parameters):
    """
    Setup for the MSMS workflow: extract MS2 spectra per file (MS1 data ignored),
    in parallel, and keep them in memory in sample_registry[sid]['ms2_spectra'].
    No mass tracks, m/z or RT alignment.
    """
    sample_registry = register_samples(list_input_files)
    parameters['database_mode'] = 'memory'
    time_stamp = [str(x) for x in time.localtime()[1:6]]
    parameters['time_stamp'] = ':'.join(time_stamp)
    create_export_folders(parameters, ''.join(time_stamp))
    try:
        os.rmdir(parameters['tmp_pickle_dir'])      # not used in MSMS workflow
    except OSError:
        pass

    iters = [(sid, sam['input_file'], parameters) for sid, sam in sample_registry.items()]
    results = bulk_process(single_sample_MS2_, iters, jobs_per_worker=parameters['multicores'])
    for sid, status, acquisition_time, ms2_spectra in results:
        sam = sample_registry[sid]
        sam['name'] = os.path.basename(sam['input_file']).replace('.mzML', '')
        for spec in ms2_spectra:
            spec['sample'] = sam['name']
        sam.update({
            'status:mzml_parsing': status,
            'status:eic': status,
            'acquisition_time': acquisition_time,
            'ms2_spectra': ms2_spectra,
            'number_anchor_mz_pairs': None,
        })
    if not [v for v in sample_registry.values() if v['status:eic'] == 'passed']:
        raise Exception("No data was processed, check the input files.")
    
    return ext_Experiment(sample_registry, parameters)

def single_sample_MS2_(job):
    """
    Extract MS2 spectra from a single sample, used by multiprocessing in workflow_setup_MSMS.
    Returns (sample_id, status, acquisition_time, ms2_spectra).
    """
    sample_id, infile, parameters = job
    try:
        xdict = extract_ms2_spectra_(infile, min_intensity=parameters['min_intensity_threshold'])
        print("Extracted %d MS2 spectra from %s." %(len(xdict['ms2_spectra']), os.path.basename(infile)))
        return sample_id, 'passed', xdict['acquisition_time'], xdict['ms2_spectra']
    except Exception as e:
        print("Input error in sample %s, dropped from processing. %s" %(infile, e))
        return sample_id, 'failed', None, []


# -----------------------------------------------------------------------------
# Mass track (EIC) extraction, multi-core parralization via multiprocessing

def make_iter_parameters(sample_registry, parameters):
    """
    Jobs for bulk_process in batch_EIC_from_samples_, one per sample:
    [(sample_id, input_file, output pickle file, parameters), ...]
    """
    iters = []
    for sample in sample_registry.values():
        outfile = os.path.join(parameters['outdir'], 'pickle', os.path.basename(sample['input_file']).replace('.mzML', '')+'.pickle')
        iters.append((
            sample['sample_id'],
            sample['input_file'],
            outfile,
            parameters
            )
        )
    return iters

def batch_EIC_from_samples_(sample_registry, parameters):
    """
    Batch extraction of mass tracks from samples via multiprocessing.

    Returns
    -------
    dict, {sample_id: dict of sample_registry fields}, from single_sample_EICs_.
    """
    return dict(bulk_process(single_sample_EICs_,
                             make_iter_parameters(sample_registry, parameters),
                             jobs_per_worker=parameters['multicores']))

def single_sample_EICs_(job):
    """
    Extraction of mass tracks from a single sample, for multiprocessing in ``batch_EIC_from_samples_``.

    Parameters
    ----------
    job : tuple
        (sample_id, input mzML file, output pickle file, parameters), from make_iter_parameters.
        Uses parameters mode, mz_tolerance_ppm, min_intensity_threshold, min_timepoints,
        min_peak_height and database_mode.

    Returns
    -------
    (sample_id, dict of sample_registry fields):
    status:mzml_parsing, status:eic ('passed' or 'failed'), data_location (pickle file in ondisk mode),
    max_scan_number, list_scan_numbers, list_retention_time (scans start from 0),
    track_mzs, track_max_intensity (max height per track, co-indexed with track_mzs), number_anchor_mz_pairs, anchor_mz_pairs (13C/12C m/z pairs, used for m/z alignment
    and reference selection), acquisition_time, tic (total ion current per MS1 scan), sample_data (in memory mode, with sparse mass tracks; else {}).
    A failed sample has only the two status fields.
    """
    sample_id, infile, outfile, parameters = job
    try:
        new = {
            'sample_id': sample_id,
            'input_file': infile,
            'ion_mode': parameters['mode'],
            'list_mass_tracks': []
            }
        xdict = extract_massTracks_(infile,
                    mz_tolerance_ppm=parameters['mz_tolerance_ppm'],
                    min_intensity=parameters['min_intensity_threshold'],
                    min_timepoints=parameters['min_timepoints'],
                    min_peak_height=parameters['min_peak_height'])
        # only audit composite mass tracks that are used for elution peak detection, not here

        track_mzs = [(t[0], ii) for ii, t in enumerate(xdict['tracks'])]    # (mz, id_number)
        # append MS/MS data to tracks by precursor_mz
        mz_mapped, list1_unmapped, list2_unmapped = all_mass_paired_mapping(
            [x[0] for x in track_mzs],
            [spec['precursor_mz'] for spec in xdict['ms2_spectra']],
            std_ppm=parameters['mz_tolerance_ppm']
            )
        mz_mapped_dict = {}
        for (ii, jj) in mz_mapped:
            if ii in mz_mapped_dict:
                mz_mapped_dict[ii].append(xdict['ms2_spectra'][jj])
            else:
                mz_mapped_dict[ii] = [xdict['ms2_spectra'][jj]]

        new['list_mass_tracks'] = [{'id_number': ii, 'mz': t[0], 'intensity': t[1],
                                    'ms2_spectra': mz_mapped_dict.get(ii, [])
                } for ii, t in enumerate(xdict['tracks'])]

        print("Extracted %s to %d mass tracks (%d MS2 spectra)." %(
            os.path.basename(infile), len(xdict['tracks']), len(xdict['ms2_spectra'])))

        anchor_mz_pairs = find_mzdiff_pairs_from_masstracks(new['list_mass_tracks'],
                                                            mz_tolerance_ppm=parameters['mz_tolerance_ppm'])
        # find_mzdiff_pairs_from_masstracks is not too sensitive to massTrack format
        new.update({
            'anchor_mz_pairs': anchor_mz_pairs,
            'number_anchor_mz_pairs': len(anchor_mz_pairs),
            # 'xdict': xdict,     # storage duplication
            'track_mzs': track_mzs,
            'max_scan_number': max(xdict['rt_numbers']),
            'acquisition_time': xdict['acquisition_time']
        })

        # mass tracks are kept sparse, on disk (ondisk mode) or in sample_registry (memory mode),
        # and decoded to dense arrays by SimpleSample.get_masstracks_and_anchors
        new['list_mass_tracks'] = encode_mass_tracks(new['list_mass_tracks'])
        data_filepath = outfile
        if parameters['database_mode'] == 'ondisk':
            with open(outfile, 'wb') as f:
                pickle.dump(new, f, pickle.HIGHEST_PROTOCOL)

        return sample_id, {
            'status:mzml_parsing': 'passed',
            'status:eic': 'passed',
            'data_location': data_filepath,
            'max_scan_number': new['max_scan_number'],
            'list_scan_numbers': xdict['rt_numbers'],
            'list_retention_time': xdict['rt_times'],
            'track_mzs': new['track_mzs'],
            'track_max_intensity': np.array([t[1].max() for t in xdict['tracks']], dtype=np.float32),
            'number_anchor_mz_pairs': new['number_anchor_mz_pairs'],
            'anchor_mz_pairs': anchor_mz_pairs,
            'acquisition_time': new['acquisition_time'],
            'tic': np.asarray(xdict['tic'], dtype=np.float32),     # total ion current per MS1 scan
            'sample_data': new if parameters['database_mode'] == 'memory' else {},
        }
    except Exception as e:
        print("Failed to extract %s: %s" % (os.path.basename(infile), e))
        return sample_id, {'status:mzml_parsing': 'failed', 'status:eic': 'failed'}


# phasing out:

# -----------------------------------------------------------------------------
# main workflow for `xic`
# -----------------------------------------------------------------------------

def process_xics(list_input_files, parameters):
    """
    Get XICs (aka EICs or mass tracks) from a folder of centroid mzML files
    and store in local pickle files.

    Parameters
    ----------
    list_input_files : list[str]
        list of centroided mzML filepaths from LC-MS metabolomics.
        Usually found in a folder.
    parameters : dict
        parameter dictionary passed from main.py,
        which imports from default_parameters and updates the dict by user arguments.

    Outputs
    -------
    A local folder with asari extracted XICs (aka EICs or mass tracks),
    without full processing, in pickle files.
    """
    parameters['database_mode'] = 'ondisk'
    time_stamp = ''.join([str(x) for x in time.localtime()[1:6]])
    create_export_folders(parameters, time_stamp)
    # samples are processed to mass tracks (EICs) here
    _ = batch_EIC_from_samples_(register_samples(register_samples(list_input_files)), parameters)
    print("XICs were stored as pickle objects under %s" %os.path.join(parameters['outdir'], 'pickle'))

# -----------------------------------------------------------------------------
# main workflow for `extract`, short cut by passing mzlist to parameters['target']
# -----------------------------------------------------------------------------

def get_mz_list(infile):
    """
    Get a list of m/z valuies from infile, to be used as targets to extract from LC-MS features.
    Currently, `extract` is a short cut function - asari still processes full feature tables,
    then searchs for the given targets.

    Parameters
    ----------
    infile : str
        filepath to input table, which is tab or comma delimited and has m/z in the first column,
        header as first row.

    Returns
    -------
    A list of m/z values.
    """
    lines = open(infile).read().splitlines()[1:]
    return [float(x.split('\t')[0].split(",")[0]) for x in lines]
