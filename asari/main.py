"""Command line interface and subcommands of asari."""

import argparse
import os
import sys
import json
import time
from functools import partial
import yaml

from . import __version__
from .process import (process_project, read_project_dir, read_project_file) # get_mz_list, process_xics, create_export_folders
from .default_parameters import PARAMETERS, ionization_mode

from .utils import build_boolean_dict, get_number_of_workers
from khipu.parameters import normalize_workflow as normalize_khipu_workflow


booleandict = build_boolean_dict()
SUBCOMMANDS = ["peek", "process", "deconvolute", "annotate", "viz", "join", "list_workflows"]
WORKFLOWS = {
    'LC': 'LC-MS (default). process: feature extraction; deconvolute: pre-annotation by khipu '
          '(isotopes/adducts into empirical compounds; --khipu_workflow regular (default) or tracing for isotope labeled data; '
          '--check_isotope_ratio T to check isotope abundance ratios, regular only); annotate: match feature table to a compound database '
          'by m/z (--search_algorithm mz, default) or a library by m/z and RT (rtmz), '
          'optionally combined within empirical compounds (--preannotation); '
          'join --join_algorithm annotation_combine: combine annotations (MS1, MS/MS, preannotation) of one process run.',
    'GC': 'GC-MS. process (optional --kovats to add RI column); deconvolute (--deconvolution_algorithm '
          'hcl, adap or nmf) into pseudospectra; annotate (--search_algorithm reverse or forward) '
          'against an MSP/JSON spectral library (--db, --hires); '
          'join --join_algorithm annotation_combine: combine annotation runs on the same feature table.',
    'LCMSMS': 'LC-MS/MS (DDA). process: MS1 feature table plus MS/MS spectra on mass tracks, '
              'clustered by default (--cluster_ms2 F to export per input file); '
              '--precursor_features T for a feature table from MS/MS precursors (MS1 peak height, no peak detection); '
              'annotate: search MS/MS against a library (--db; .npz index preferred, or .msp, .mgf, .json); '
              'with --search_algorithm mz or rtmz, MS1 search of the feature table, same as LC; '
              'join --join_algorithm annotation_combine as in LC, mapping MS/MS annotations to MS1 features.',
    'MSMS': 'MS/MS only. process: MS2 spectra per input file, MS1 data ignored, no m/z or RT alignment; '
            'clustered by precursor m/z, RT and similarity by default (--cluster_ms2 F to export per input file); '
            'annotate as LCMSMS (--workflow LCMSMS on ms2_spectra.json).',
    'DIMS': 'Direct infusion MS. process: MassGrid only, no RT alignment or peak detection; '
            'reports max intensity per mass track per sample.',
}
              # "xic", "extract",
# shorthand synonyms of workflows, after normalize_workflow removes case, '-' and '/'
WORKFLOW_SYNONYMS = {'LCMS': 'LC', 'GCMS': 'GC'}

def normalize_workflow(name):
    """
    Return the workflow name in WORKFLOWS for user input, case insensitive, ignoring '-' and '/',
    with synonyms (WORKFLOW_SYNONYMS), e.g. 'LCMS' or 'lc-ms' -> 'LC', 'GCMS' -> 'GC', 'LC-MS/MS' -> 'LCMSMS'.
    Returns None if not a known workflow.
    """
    key = str(name).strip().upper().replace('-', '').replace('/', '')
    key = WORKFLOW_SYNONYMS.get(key, key)
    return key if key in WORKFLOWS else None

def get_input_file_list(parameters):
    """
    Resolve the list of mzML input files, either from a text file of paths
    (parameters['files']) or by listing parameters['input'] directory.
    """
    if parameters.get('files'):
        return read_project_file(parameters['files'])
    if not parameters.get('input'):
        sys.exit("Error: no input given. Use -i for a directory of mzML files, or --files for a list of file paths.")
    return read_project_dir(parameters['input'])

def process(parameters):
    """Run subcommand `process` on input mzML files."""
    list_input_files = get_input_file_list(parameters)
    if not list_input_files:
        print("No valid mzML files are found :(")
    else:
        print(f"Using {parameters['multicores']} CPU cores (-c to change).")
        process_project(list_input_files, parameters)

def deconvolute(parameters, args):
    """Run subcommand `deconvolute`."""
    from .deconvolute import deconvolute_project
    deconvolute_project(args.input, parameters=parameters)

def peek(parameters, args):
    """Run subcommand `peek` on a single mzML file."""
    from .peek import peek_single_sample
    peek_single_sample(args.input, parameters=parameters)

def annotate(parameters, args):
    """Run subcommand `annotate`."""
    from .annotate import annotate_project
    annotate_project(args.input, parameters=parameters)

def join(parameters, args):
    """
    Run subcommand `join` by --join_algorithm: composite_table_merge (default) or rtmz on multiple feature tables;
    annotation_combine on multiple annotation results (GC, LC or LCMSMS workflow).
    """
    from .join import join_project
    join_project(args.input, parameters=parameters)

def list_workflows(parameters=None, args=None):
    """Run subcommand `list_workflows`: print available workflows (use with --workflow)."""
    print("Available workflows (use with --workflow):\n")
    for name, description in WORKFLOWS.items():
        print(f"  {name:<8}{description}\n")
    print("Synonyms: " + ', '.join(f"{k} for {v}" for k, v in WORKFLOW_SYNONYMS.items())
          + "; names are case insensitive, '-' and '/' ignored (e.g. LC-MS/MS for LCMSMS).\n")
    if parameters:
        print(f"Default workflow: {parameters.get('workflow', 'LC')}")

def viz(parameters, args):
    """
    Run subcommand `viz`, launching dashboard of a processed project (run == 'process' in project.json),
    or of annotation results (run == 'annotate'), browsing annotated MS/MS spectra or GC pseudospectra.
    """
    try:
        from .dashboard import read_project_desc, read_project, dashboard, \
            read_annotation_project, annotation_dashboard
        datadir = args.input
        # the dashboard workflow is determined by 'run' in project.json:
        # 'annotate' (GC, LCMSMS, MSMS) to browse annotated spectra; else processed LC/GC project
        _desc = read_project_desc(datadir)
        if _desc.get('run') == 'annotate' or (_desc.get('run') == 'join' and _desc.get('join_algorithm') == 'annotation_combine'):
            project_desc, meta, records = read_annotation_project(datadir)
            annotation_dashboard(project_desc, meta, records)
            return
        project_desc, cmap, Ftable = read_project(datadir, load_sample_limit=parameters['vizualization_max_samples'])
        dashboard(project_desc, cmap, Ftable)
    except ImportError:
        print("Error loading Dashboard, likely missing libraries.")
    except FileNotFoundError as e:
        sys.exit(f"Error: {e}")


def update_peak_detection_params(parameters, args=None):
    """Update peak detection thresholds, by autoheight estimation or by CLI arguments."""
    if parameters['autoheight']:
        try:
            from .peek import estimate_min_peak_height
            parameters['min_peak_height'] = estimate_min_peak_height(get_input_file_list(parameters), parameters)
            parameters['min_intensity_threshold'] = parameters['min_peak_height'] / 10
        except ValueError as err:
            print("Problems with input files: {0}. Back to default min_peak_height.".format(err))

    elif args and args.min_peak_height:
        try:
            parameters['min_peak_height'] = float(args.min_peak_height)
        except:
            print("Problems with specified min_height. Back to default min_peak_height.")

    parameters['min_prominence_threshold'] = int( 0.33 * parameters['min_peak_height'] )
    parameters['cal_min_peak_height'] = 10 * parameters['min_peak_height']

    if args and args.min_prominence_threshold:
        try:
            parameters['min_prominence_threshold'] = float(args.min_prominence_threshold)
        except ValueError as err:
            print("Problems with specified min_prominence_threshold. Back to default min_prominence_threshold.")

    if args and args.cal_min_peak_height:
        try:
            parameters['cal_min_peak_height'] = float(args.cal_min_peak_height)
        except ValueError as err:
            print("Problems with specified cal_min_peak_height. Back to default cal_min_peak_height.")

    if args and args.min_intensity_threshold:
        try:
            parameters['min_intensity_threshold'] = float(args.min_intensity_threshold)
        except ValueError as err:
            print("Problems with specified min_intensity_threshold. Back to default min_intensity_threshold.")
    return parameters

def update_params_from_CLI(parameters, args, debug_print=False):
    """Update parameters from command line arguments, which take priority."""
    def __debug_print(debug_print, to_print):
        if debug_print:
            print(to_print)

    debug_print = partial(__debug_print, debug_print)
    # check if args and parameters are provided
    if args is None:
        raise Exception("No arguments provided.")
    if parameters is None:
        raise Exception("No parameters provided.")

    # update parameters from user specified yaml or json file
    if args.parameters:
        with open(args.parameters) as f:
            content = f.read()
        # can be yaml; safe_load allows only plain data types (no Python objects or code)
        try:
            new_parameters = yaml.safe_load(content) or {}      # empty file -> no changes
        except yaml.YAMLError:
            # can be json
            try:
                new_parameters = json.loads(content)
            except json.JSONDecodeError:
                raise Exception("Failure parsing provided parameters file as YAML or JSON.")
        parameters.update(new_parameters)
        debug_print(to_print=f"Updating default parameters from {args.parameters}")
    else:
        debug_print(to_print=f"Using default parameters")

    # update parameters from command line arguments

    # set the ionization mode
    if args.mode:
        assert args.mode in {'pos', 'neg'}, "Mode must be either pos or neg."
        parameters['mode'] = args.mode
        debug_print(to_print=f"Setting mode to {parameters['mode']}")
    else:
        debug_print(to_print=f"Mode from parameter file or default: {parameters['mode']} (None is processed as pos)")

    # set the ppm
    if args.ppm:
        assert args.ppm > 0, "PPM must be greater than 0."
        parameters['mz_tolerance_ppm'] = args.ppm
        debug_print(to_print=f"Setting mz_tolerance_ppm to {parameters['mz_tolerance_ppm']}")
    else:
        debug_print(to_print=f"Using default ppm {parameters['mz_tolerance_ppm']}")

    # set the input directory
    if args.input:
        if os.path.isdir(args.input):
            parameters['input'] = args.input
            debug_print(to_print=f"Input determined to be directory")
            debug_print(to_print=f"Setting input to {parameters['input']}")
        elif os.path.isfile(args.input):
            parameters['input'] = os.path.dirname(args.input)
            debug_print(to_print=f"Input determined to be file")
            debug_print(to_print=f"Setting input to {parameters['input']}")
        else:
            sys.exit(f"Error: input (-i) not found: {args.input}")

    # set the input file list, an alternative to --input directory listing
    if args.files:
        assert os.path.isfile(args.files), f"Files list {args.files} not found."
        parameters['files'] = args.files
        debug_print(to_print=f"Setting files to {parameters['files']}")
    else:
        debug_print(to_print=f"Using default files: None")

    # set the output directory
    if args.output:
        parameters['outdir'] = os.path.abspath(args.output)
        debug_print(to_print=f"Setting outdir to {parameters['outdir']}")
    else:
        parameters['outdir'] = os.path.abspath(os.path.join("./", parameters["outdir"]))
        debug_print(to_print=f"Using default outdir: {parameters['outdir']}")

    # set the project name
    if args.project:
        parameters['project_name'] = args.project
        debug_print(to_print=f"Setting project_name to {parameters['project_name']}")
    else:
        debug_print(to_print=f"Using default project_name: {parameters['project_name']}")

    # set the number of cores to use: all CPU cores if 0 (default), at most the number of CPU cores
    if args.multicores is not None:
        parameters['multicores'] = args.multicores
    parameters['multicores'] = get_number_of_workers(parameters['multicores'])
    debug_print(to_print=f"Setting multicores to {parameters['multicores']}")

    # set the reference file
    if args.reference:
        parameters['reference'] = args.reference
        debug_print(to_print=f"Setting reference to {parameters['reference']}")
    else:
        debug_print(to_print=f"Using default reference: {parameters['reference']}")

    # set the database mode
    if args.database_mode:
        assert args.database_mode in {'auto', 'ondisk', 'memory'}, "Database mode must be either auto, ondisk, or memory."
        parameters['database_mode'] = args.database_mode
        debug_print(to_print=f"Setting database_mode to {parameters['database_mode']}")
    else:
        debug_print(to_print=f"Using default database_mode: {parameters['database_mode']}")

    # set wlen
    if args.wlen:
        assert args.wlen > 0, "Wlen must be greater than 0."
        parameters['wlen'] = args.wlen
        debug_print(to_print=f"Setting wlen to {parameters['wlen']}")
    else:
        debug_print(to_print=f"Using default wlen: {parameters['wlen']}")

    # set max retention shift
    if args.max_retention_shift:
        assert args.max_retention_shift > 0, "Max retention shift must be greater than 0."
        parameters['max_retention_shift'] = args.max_retention_shift
        debug_print(to_print=f"Setting max_retention_shift to {parameters['max_retention_shift']}")
    else:
        debug_print(to_print=f"Using default max_retention_shift: {parameters['max_retention_shift']}")

    # set num lowess iterations
    if args.num_lowess_iterations:
        assert args.num_lowess_iterations > 0, "Num lowess iterations must be greater than 0."
        parameters['num_lowess_iterations'] = args.num_lowess_iterations
        debug_print(to_print=f"Setting num_lowess_iterations to {parameters['num_lowess_iterations']}")
    else:
        debug_print(to_print=f"Using default num_lowess_iterations: {parameters['num_lowess_iterations']}")

    # set autoheight
    if args.autoheight:
        parameters['autoheight'] = booleandict[args.autoheight]
        assert parameters['autoheight'] in {True, False}, "Autoheight must be either True or False."
        debug_print(to_print=f"Setting autoheight to {parameters['autoheight']}")
    else:
        debug_print(to_print=f"Using default autoheight: {parameters['autoheight']}")

    # set min peak height
    if args.min_peak_height:
        parameters['min_peak_height'] = args.min_peak_height
        assert parameters['min_peak_height'] > 0, "Min peak height must be greater than 0."
        debug_print(to_print=f"Setting min_peak_height to {parameters['min_peak_height']}")
    else:
        debug_print(to_print=f"Using default min_peak_height: {parameters['min_peak_height']}")

    # set min prominence threshold
    if args.min_prominence_threshold:
        parameters['min_prominence_threshold'] = args.min_prominence_threshold
        assert parameters['min_prominence_threshold'] > 0, "Min prominence threshold must be greater than 0."
        debug_print(to_print=f"Setting min_prominence_threshold to {parameters['min_prominence_threshold']}")
    else:
        debug_print(to_print=f"Using default min_prominence_threshold of .33 * min_peak_height")

    # set cal min peak height
    if args.cal_min_peak_height:
        parameters['cal_min_peak_height'] = args.cal_min_peak_height
        assert parameters['cal_min_peak_height'] > 0, "Cal min peak height must be greater than 0."
        debug_print(to_print=f"Setting cal_min_peak_height to {parameters['cal_min_peak_height']}")
    else:
        debug_print(to_print=f"Using default cal_min_peak_height: {parameters['cal_min_peak_height']}")

    # set min intensity threshold
    if args.min_intensity_threshold:
        parameters['min_intensity_threshold'] = args.min_intensity_threshold
        assert parameters['min_intensity_threshold'] > 0, "Min intensity threshold must be greater than 0."
        debug_print(to_print=f"Setting min_intensity_threshold to {parameters['min_intensity_threshold']}")
    else:
        debug_print(to_print=f"Using default min_intensity_threshold: {parameters['min_intensity_threshold']}")

    # set peak area
    if args.peak_area:
        assert args.peak_area in {'sum', 'auc', 'gauss'}, "Peak area must be either sum, auc, or gauss."
        parameters['peak_area'] = args.peak_area
        debug_print(to_print=f"Setting peak_area to {parameters['peak_area']}")
    else:
        debug_print(to_print=f"Using default peak_area: {parameters['peak_area']}")
    if args.peak_height:
        parameters['peak_height'] = booleandict[args.peak_height]

    if args.diagnosis:
        parameters['diagnosis'] = booleandict[args.diagnosis]
        assert parameters['diagnosis'] in {True, False}, "diagnosis must be either True or False."
        debug_print(to_print=f"Setting diagnosis to {parameters['diagnosis']}")
    else:
        debug_print(to_print=f"Using default diagnosis: {parameters['diagnosis']}")

    if args.preannotation:
        parameters['preannotation'] = args.preannotation

    if args.score_cutoff_cosine is not None:
        parameters['score_cutoff_cosine'] = args.score_cutoff_cosine
        debug_print(to_print=f"Setting score_cutoff_cosine to {parameters['score_cutoff_cosine']}")

    if args.lc_rt_tolerance is not None:
        parameters['lc_rt_tolerance'] = args.lc_rt_tolerance
        debug_print(to_print=f"Setting lc_rt_tolerance to {parameters['lc_rt_tolerance']}")

    for key in ('search_algorithm', 'score_algorithm', 'deconvolution_algorithm', 'quant_ion'):
        value = getattr(args, key)
        if value:
            parameters[key] = value
            debug_print(to_print=f"Setting {key} to {parameters[key]}")
        else:
            debug_print(to_print=f"Using default {key}: {parameters[key]}")


    # set debug rtime align
    if args.debug_rtime_align:
        parameters['debug_rtime_align'] = booleandict[args.debug_rtime_align]
        assert parameters['debug_rtime_align'] in {True, False}, "Debug rtime align must be either True or False."
        debug_print(to_print=f"Setting debug_rtime_align to {parameters['debug_rtime_align']}")
    else:
        debug_print(to_print=f"Using default debug_rtime_align: {parameters['debug_rtime_align']}")

    # set drop unaligned samples
    if args.drop_unaligned_samples:
        parameters['drop_unaligned_samples'] = booleandict[args.drop_unaligned_samples]
        assert parameters['drop_unaligned_samples'] in {True, False}, "Drop unaligned samples must be either True or False."
        debug_print(to_print=f"Setting drop_unaligned_samples to {parameters['drop_unaligned_samples']}")
    else:
        debug_print(to_print=f"Using default drop_unaligned_samples: {parameters['drop_unaligned_samples']}")

    if args.rt_standards:
        parameters['rt_standards'] = args.rt_standards
        debug_print(to_print=f"Setting rt_standards to: {parameters['rt_standards']}")
    # GC parameters
    if args.kovats:
        parameters['kovats'] = args.kovats
        debug_print(to_print=f"Setting kovats to: {parameters['kovats']}")
    if args.db:
        parameters['db'] = args.db
        debug_print(to_print=f"Setting db to: {parameters['db']}")
    if args.hires:
        parameters['hires'] = booleandict[args.hires]
        debug_print(to_print=f"Setting hires to: {parameters['hires']}")
    if args.cluster_ms2:
        parameters['cluster_ms2'] = booleandict[args.cluster_ms2]
        debug_print(to_print=f"Setting cluster_ms2 to: {parameters['cluster_ms2']}")

    if args.check_isotope_ratio:
        parameters['check_isotope_ratio'] = booleandict[args.check_isotope_ratio]
        debug_print(to_print=f"Setting check_isotope_ratio to: {parameters['check_isotope_ratio']}")
    if args.khipu_workflow:
        parameters['khipu_workflow'] = args.khipu_workflow
    khipu_workflow = normalize_khipu_workflow(parameters.get('khipu_workflow', 'regular'))  # also from parameter file
    assert khipu_workflow, "khipu_workflow must be regular or tracing (got %s)." % parameters.get('khipu_workflow')
    parameters['khipu_workflow'] = khipu_workflow
    debug_print(to_print=f"Using khipu_workflow {khipu_workflow}")
    if args.process_by_groups:
        parameters['process_by_groups'] = booleandict[args.process_by_groups]
        debug_print(to_print=f"Setting process_by_groups to: {parameters['process_by_groups']}")
    if args.precursor_features:
        parameters['precursor_features'] = booleandict[args.precursor_features]
        debug_print(to_print=f"Setting precursor_features to: {parameters['precursor_features']}")
    if args.join_on_rt_failure:
        assert args.join_on_rt_failure in ('stop', 'skip'), "join_on_rt_failure must be stop or skip."
        parameters['join_on_rt_failure'] = args.join_on_rt_failure
    if args.join_algorithm:
        from .join import JOIN_ALGORITHMS
        assert args.join_algorithm in JOIN_ALGORITHMS, \
            "join_algorithm must be one of %s." %', '.join(JOIN_ALGORITHMS)
        parameters['join_algorithm'] = args.join_algorithm
        debug_print(to_print=f"Setting join_algorithm to: {parameters['join_algorithm']}")
    if args.mirror_plot:
        parameters['do_mirror_plot'] = booleandict[args.mirror_plot]
        debug_print(to_print=f"Setting do_mirror_plot to: {parameters['do_mirror_plot']}")
    if args.denovo_limit:
        parameters['max_core_features'] = args.denovo_limit
        debug_print(to_print=f"Setting max_core_features to: {parameters['max_core_features']}")

    # set table for viz

    # set visualization max samples
    if args.vizualization_max_samples:
        parameters['vizualization_max_samples'] = args.vizualization_max_samples
        assert parameters['vizualization_max_samples'] > 0, "Visualization max samples must be greater than 0."
        debug_print(to_print=f"Setting vizualization_max_samples to {parameters['vizualization_max_samples']}")
    else:
        debug_print(to_print=f"Using default vizualization_max_samples: {parameters['vizualization_max_samples']}")

    #
    if args.workflow:
        parameters['workflow'] = args.workflow
    workflow = normalize_workflow(parameters['workflow'])         # also for workflow in parameter file
    assert workflow, "Workflow must be one of %s (or synonyms %s)." %(
        ', '.join(WORKFLOWS), ', '.join(f"{k} for {v}" for k, v in WORKFLOW_SYNONYMS.items()))
    if workflow != parameters['workflow']:
        print(f"Workflow {parameters['workflow']} is run as {workflow}.")
        parameters['workflow'] = workflow
    debug_print(to_print=f"Using workflow {parameters['workflow']}")
    if parameters.get('rt_standards'):
        validate_rt_standards_file(parameters['rt_standards'])
    if parameters.get('kovats'):
        validate_kovats_file(parameters['kovats'])
        if parameters.get('workflow') != 'GC':
            print(f"Warning: --kovats is only used in GC workflow; ignored for workflow {parameters.get('workflow')}.")

    #
    if args.run:
        parameters['run'] = args.run.rstrip()
        debug_print(to_print=f"Setting run to {parameters['run']}")


def input_project_json(infile):
    """
    project.json of the asari run that produced infile: infile is a result directory, or a file in one
    (e.g. Feature_table.tsv, ms2_spectra.json, pseudospectra JSON; export/full_Feature_table.tsv of asari 1.x).
    Returns (path, dict), or (None, None) if not found or not readable.
    """
    if not infile:
        return None, None
    infile = os.path.abspath(infile.rstrip('/'))
    d = infile if os.path.isdir(infile) else os.path.dirname(infile)
    for candidate in (d, os.path.dirname(d) if os.path.basename(d) == 'export' else None):
        f = os.path.join(candidate, 'project.json') if candidate else None
        if f and os.path.isfile(f):
            try:
                with open(f, encoding='utf-8') as F:
                    desc = json.load(F)
            except (OSError, ValueError):
                continue
            if isinstance(desc, dict):
                return f, desc
    return None, None


def resolve_mode_from_input(parameters, args):
    """
    Ionization mode. If not given by the user (--mode or mode in the parameter file -p), parameters['mode'] stays None,
    is recorded as null in project.json, and is processed as 'pos' (default_parameters.ionization_mode).
    `annotate` and `deconvolute` take a user given mode from the project.json of their input, or of the --preannotation
    run; a mode not given there (null) is treated the same. These steps can run on tables not from asari.
    """
    if parameters['mode'] not in (None, 'pos', 'neg'):
        sys.exit(f"Error: ionization mode must be pos or neg, not {parameters['mode']!r}.")
    if parameters.get('run') not in ('process', 'annotate', 'deconvolute'):
        return
    if parameters['mode'] is None and parameters['run'] in ('annotate', 'deconvolute'):
        found = None
        candidates = [args.input] + ([parameters.get('preannotation')] if parameters['run'] == 'annotate' else [])
        for infile in candidates:
            f, desc = input_project_json(infile)
            if desc and desc.get('mode') in ('pos', 'neg'):
                parameters['mode'] = desc['mode']
                print(f"Ionization mode {desc['mode']}, from {f} (--mode to change).\n")
                return
            found = found or f
        print(f"Ionization mode not specified{' in ' + found if found else ''}; processed as {ionization_mode(None)} "
              "(--mode to change).\n")
    elif parameters['mode'] is None:
        print(f"Ionization mode not specified; processed as {ionization_mode(None)} (--mode neg for negative mode data).\n")
    elif parameters['run'] in ('annotate', 'deconvolute'):
        for infile in [args.input] + ([parameters.get('preannotation')] if parameters['run'] == 'annotate' else []):
            f, desc = input_project_json(infile)
            recorded = ionization_mode(desc.get('mode')) if desc and 'mode' in desc else None
            if recorded and recorded != parameters['mode']:
                print(f"Warning: using ionization mode {parameters['mode']} as given, "
                      f"but the input was processed in mode {recorded} ({f}).\n")
                break


def initialize_parameters(parameters, args):
    """Add version and time stamp to parameters."""
    parameters['asari_version'] = __version__
    parameters['timestamp'] = time.strftime("%Y%m%d-%H%M%S")

def build_parser():
    """Build the argument parser for asari command line."""
    # Since the default_parameters is used by default, we should not set default
    # values in the CLI. This is good practice to avoid confusion or misconfiguration.
    # The CLI takes priority over an optional parameter file which takes priority over
    # any of the default_parameters.

    parser = argparse.ArgumentParser(description='asari, MS metabolomics data processing')

    parser.add_argument('-v', '--version', action='version', version=__version__,
            help='print version and exit')
    parser.add_argument('run', metavar='subcommand', type=str,
            help="one of the subcommands: " + ", ".join(SUBCOMMANDS))
    parser.add_argument('-m', '--mode', type=str,
            help='mode of ionization, pos or neg; if not given, recorded as null in project.json and processed '
                 'as pos; annotate and deconvolute take it from the project.json of their input')
    parser.add_argument('--ppm', type=float,
            help='mass precision in ppm (part per million), sets mz_tolerance_ppm (default 5)')
    parser.add_argument('-i', '--input', type=str,
            help='input directory of mzML files to process, or a single file to peek')
    parser.add_argument('-o', '--output', type=str,
            help='output directory (default: current directory); results go to a time-stamped subdirectory')
    parser.add_argument('-j', '--project', type=str,
            help='project name')
    parser.add_argument('-p', '--parameters', type=str,
            help='Custom paramter file in YAML. Use parameters.yaml as template.')
    parser.add_argument('-c', '--multicores', type=int,
            help='number of CPU cores to use (default 0: all CPU cores)')
    parser.add_argument('--search_algorithm', type=str,
                choices=['reverse', 'forward', 'mz', 'rtmz', 'csm'],
                help=f"search algorithm for annotate (default: {PARAMETERS['search_algorithm']} for GC, mz for LC; "
                     "LC uses mz or rtmz; LCMSMS with mz or rtmz runs as LC)")
    parser.add_argument('--preannotation', type=str,
                help="annotate LC: empCpds from `deconvolute` (<project>_list_khipus.json or its directory); "
                     "library matches are combined within empCpds")
    parser.add_argument('--score_cutoff_cosine', type=float,
                help=f"cosine similarity cutoff for spectral matching in annotate, GC, LCMSMS and MSMS "
                     f"(default: {PARAMETERS['score_cutoff_cosine']})")
    parser.add_argument('--lc_rt_tolerance', type=float,
                help=f"rtime tolerance in seconds, matching LC-MS features to a library in annotate "
                     f"--search_algorithm rtmz (default: {PARAMETERS['lc_rt_tolerance']})")
    parser.add_argument('--score_algorithm', type=str,
                choices=['cosine', 'entropy'],
                help=f"spectral similarity score (default: {PARAMETERS['score_algorithm']})")
    parser.add_argument('--deconvolution_algorithm', type=str,
                choices=['hcl', 'adap', 'nmf'],
                help=f"deconvolution algorithm for deconvolute and forward annotate (default: {PARAMETERS['deconvolution_algorithm']})")
    parser.add_argument('--quant_ion', type=str,
                choices=['cor', 'base'],
                help=f"quant ion of a GC pseudospectrum in reverse search annotate: cor, the feature most correlated "
                     f"to the others; base, the feature of highest intensity (peak_area) (default: {PARAMETERS['quant_ion']})")

    parser.add_argument('--files', type=str,
            help='text file listing input mzML file paths, one per line; alternative to --input directory')
    parser.add_argument('--reference', type=str,
                help='designated reference file for alignments')
    parser.add_argument('--database_mode', type=str,
            help='determines how intermediates are stored, can be "ondisk" or "memory"')
    parser.add_argument('--wlen', type=int,
            help='determines the number of rt points used when calculating peak prominence')
    parser.add_argument('--max_retention_shift', type=float, default=None,
            help='RT alignment uses only landmark peak pairs differing by fewer scans than this (default: no limit)')
    parser.add_argument('--num_lowess_iterations', type=int,
            help='number of lowess iterations attempted during alignment')
    parser.add_argument('--autoheight',
            help='automatic determining min peak height')
    parser.add_argument('--min_peak_height', type=float,
            help='minimum height for peaks')
    parser.add_argument('--min_prominence_threshold', type=float,
            help='minimum prominence threshold for peak detection')
    parser.add_argument('--cal_min_peak_height', type=float,
            help='peaks with an intensity below this value are not used for rt calibration')
    parser.add_argument('--min_intensity_threshold', type=float,
            help='signal below this value is removed before peak picking')
    parser.add_argument('--peak_area', type=str,
            help='peak area calculation, sum, auc or gauss for area under the curve')
    parser.add_argument('--peak_height',
            help='T to also report peak height per sample (intensity at apex scan within the feature RT range), '
                 'in extra columns <sample>_peak_height after the sample columns (default False)')
    # diagnosis
    parser.add_argument('--diagnosis',
                help='keep diagnosis and viz data after processing data')
    parser.add_argument('--debug_rtime_align',
            help='Toggle on debug mode for retention alignment: output align figures and reference features.')
    parser.add_argument('--drop_unaligned_samples',
            help='Drop samples that fail RT alignment from composite map., recommend true for data mining')

    parser.add_argument('--rt_standards', type=str,
            help='Table (.tsv/.csv) of RT alignment standards, e.g. spike-in compounds or chosen landmark features, '
                 'columns: compound, mz, rtime (seconds) or rtime_min. Expected values; standards are searched in the data '
                 '(within mz_tolerance_ppm and rt_standards_window, default 30 s) and used with asari landmark peaks '
                 'in RT alignment; see rt_standards_report.tsv.')
    parser.add_argument('--kovats', type=str,
            help='Kovats standards tsv file (columns: Kovats index, measured time in minutes) '
                 'to convert retention time to retention index (RI). '
                 'In `process --workflow GC`, adds an RI column to feature tables.')
    parser.add_argument('--db', type=str,
            help='input database file in MSP or JSON.')
    parser.add_argument('--hires',
            help='High resolution or not for GC data')
    parser.add_argument('--cluster_ms2',
            help='For LCMSMS and MSMS workflows, cluster MS/MS spectra (default True), '
                 'per mass track in LCMSMS or per precursor m/z group in MSMS; '
                 'if False, export unclustered MS/MS spectra per input file')
    parser.add_argument('--check_isotope_ratio',
            help='For LC deconvolute, require isotope abundance ratios (e.g. 13C/12C) within limits in '
                 'isotope_search_patterns, using feature peak_area (default False); '
                 'khipu regular workflow only')
    parser.add_argument('--khipu_workflow',
            help='For LC deconvolute, khipu workflow: regular (natural isotopes only, default) '
                 'or tracing (isotope labeled samples, e.g. 13C)')
    parser.add_argument('--process_by_groups',
            help='For process (LC, GC, LCMSMS): process sample groups separately, by TIC clustering (e.g. blanks, '
                 'QC, a different method), then join other groups to the largest group; a group failing RT alignment '
                 'is written to Feature_table_group_<k>.tsv. groups/ kept with --diagnosis True (default False)')
    parser.add_argument('--precursor_features',
            help='For LCMSMS process, build the feature table from MS/MS precursors without elution peak detection: '
                 'one feature per precursor m/z and RT group, intensity by the MS1 peak nearest to the precursor '
                 '(height, not area) (default False)')
    parser.add_argument('--join_on_rt_failure', type=str,
            help='For `join` composite_table_merge: stop (default) or skip, when RT alignment of a table to the '
                 'reference fails (too few landmark features); skip leaves the table out and joins the others')
    parser.add_argument('--join_algorithm', type=str,
            help='For `join`: composite_table_merge (default), joining LC/GC-MS feature tables with m/z and RT alignment; '
                 'rtmz, joining feature tables by matching features on m/z and rtime (lc_rt_tolerance), or on RI for '
                 '--workflow GC with RI columns or --kovats (ri_tolerance), e.g. GC-MS batches or when composite_table_merge fails; '
                 'or annotation_combine, combining annotation results of different runs or methods '
                 '(--workflow GC: a text file listing annotation JSON files or directories; '
                 '--workflow LC or LCMSMS: a text file listing process, deconvolute and annotate result directories)')
    parser.add_argument('--mirror_plot',
            help='For `annotate --workflow GC`, export PDF mirror plots under mirrorplots/ (default False). '
                 'Interactive mirror plots are available in `asari viz` on the annotation directory')
    parser.add_argument('--denovo_limit', type=int,
            help='Feature numbers to consider in de novo construction of empCpds (deconvolution) on GC data')

    parser.add_argument('--vizualization_max_samples', type=int,
            help='Maximum number of samples to display in visualization')
    parser.add_argument('--workflow', type=str,
            help='Workflow to use, LC by default: LC, GC, LCMSMS, MSMS or DIMS; '
                 'synonyms LCMS for LC, GCMS for GC (case insensitive)')

    args = parser.parse_args()
    return args

def run_asari(parameters, args=None):
    """
    To run Subcommands.
    """
    if parameters['run'] == 'process':
        process(parameters)
    elif parameters['run'] == 'deconvolute':
        deconvolute(parameters, args)
    elif parameters['run'] == 'peek':
        # peek into a single sample file to get descriptions
        peek(parameters, args)
    elif parameters['run'] == 'annotate':
        # Annotate a user supplied feature table
        annotate(parameters, args)
    elif parameters['run'] == 'join':
        # input a list of directories, each a result of asari process
        join(parameters, args)
    elif parameters['run'] == 'viz':
        # launch data dashboard
        viz(parameters, args)
    elif parameters['run'] == 'list_workflows':
        list_workflows(parameters, args)
    else:
        print(f"Expecting one of the subcommands: {SUBCOMMANDS}.")

def validate_rt_standards_file(rt_standards_file):
    """Check the RT standards table exists and has compound, mz, rtime (or rtime_min) with at least 1 valid row."""
    from .constructors import read_rt_standards
    assert os.path.isfile(rt_standards_file), f"RT standards file not found: {rt_standards_file}"
    standards = read_rt_standards(rt_standards_file)
    assert standards, f"No valid rows (compound, mz, rtime) in RT standards file: {rt_standards_file}"
    print(f"Using {len(standards)} RT standards from {rt_standards_file}.")


def validate_kovats_file(kovats_file):
    """Check that the Kovats standards file can be read and fitted, before long processing."""
    import pandas as pd
    assert os.path.isfile(kovats_file), f"Kovats standards file not found: {kovats_file}"
    kovats = pd.read_csv(kovats_file, sep='\t')
    assert kovats.shape[1] >= 2 and kovats.shape[0] >= 3, \
        f"Kovats standards file needs >= 2 columns (Kovats index, time in minutes) and >= 3 rows: {kovats_file}"
    values = kovats.iloc[:, :2].apply(pd.to_numeric, errors='coerce')
    assert not values.isna().any().any(), f"Non-numeric values in first 2 columns of {kovats_file}"


def main():
    """
    asari, Trackable and scalable Python program for high-resolution MS metabolomics data preprocessing.

        * peek: peek into a single mzML file to print summary of statistics and recommended parameters.
        * process: MS data preprocessing
        * annotate: annotate features using various workflows
        * join: merge multiple processed projects (possibly split a large dataset)
        * viz: start interactive data visualization and exploration.

    all mzML files should be centroided.

    Parameters
    ----------
    parameters : dict
        This dictionary contains a number of key value pairs that determine the behavior of various aspects
        of the asari processing. The parameters can be seen in default_parameters.py. Command line arguments
        will override any defaults and any values provided in the parameters.json file.
    """

    print("\n\n~~~~~~~ Hello from Asari (%s) ~~~~~~~~~\n" %__version__)

    # make a copy of the default parameters
    parameters = PARAMETERS

    # build CLI parser
    args = build_parser()

    # set time stamp, version, etc. in parameters
    initialize_parameters(parameters, args)

    # overwrite parameters with user provided arguments from CLI
    update_params_from_CLI(parameters, args)

    # update peak detection parameters
    # min_peak_height, min_prominence_threshold, cal_min_peak_height, min_intensity_threshold
    update_peak_detection_params(parameters, args)
    # ionization mode: None if not given; annotate, deconvolute take it from the input's asari run
    resolve_mode_from_input(parameters, args)
    run_asari(parameters, args)


#
# -----------------------------------------------------------------------------
#
if __name__ == '__main__':
    main()
