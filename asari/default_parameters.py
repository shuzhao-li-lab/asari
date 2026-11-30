"""Default parameters of asari."""

# Here are default values of parameters. Please do NOT modify unless necesssary.
#
# One can specify parameters via
# 1) custom parameters.yaml
# 2) commandline arguments
# Priority is: commandline overwriting parameters.yaml overwriting this file.
#
# Default values of others should be acceptable for most studies. Really,
# only ionization mode (default pos) and ppm of mz_tolerance (defulat 5) may need attention,
# but they should be given via commandline arguments.
#
PARAMETERS = {
    'project_name': 'asari_project',
    'workflow': 'LC',                   # 'LC', 'GC', 'DIMS', ...
    'search_algorithm': 'reverse',      # annotate: 'reverse', 'forward', 'mz', 'rtmz', 'csm'
    'score_algorithm': 'cosine',        # spectral similarity: 'cosine', 'entropy'
    'deconvolution_algorithm': 'hcl',   # deconvolute / forward annotate: 'hcl', 'adap', 'nmf'
    'diagnosis': False,                 # to keep cache files for viz

    'outdir': '',                       # output location; subdir will be created at run
    'keep_intermediates': False,        # if true, keep on-disk intermediates
    'reuse_intermediates': None,        # if provided as a path, reuse intermediates  with same basename as input mzML files to skip extraction.
    'database_mode': 'ondisk',          # `auto` determined on sample number
                                        # 'ondisk', 'memory' (run in memory, only small studies),
    'multicores': 4,                    # number of cores allowed in parallel processing

    # mass parameters
    'mode': 'pos',                      # ionization mode
    'mass_range': (50, 2000),
    'mz_tolerance_ppm': 5,              # ppm, high selectivity meaning no overlap neighbors to confuse;
                                        # Low selectivity regions will be still inspected to determine the true number of features
    'correction_tolerance_ppm': 1,      # ppm cutoff for deciding to run mass calibration, for correcting mass accuracy in MS1

    # chromatogram and peak parameters
    'min_timepoints': 6,                # minimal number of data points in elution profile. scipy find_peaks treat `width` as FWHM, thus half of this value.
    'signal_noise_ratio': 2,            # peak height at least x fold over local noise
    'min_intensity_threshold': 1000,    # minimal intensity for mass track extraction, filtering baseline
    'min_peak_height': 100000,          # minimal peak height.
    'min_peak_ratio': 0.001,            # minimal ratio of a peak of the max height of its ROI, relevant to small peaks next to big ones.
    'wlen': 25,                         # window size for evaluating prominence in peaks. Important to resolve clustered narrow peaks.
    'autoheight': False,                # min_peak_height can be estimated automatically by setting autoheight on in CLI
    'gaussian_shape': 0.5,              # min cutoff of goodness of fitting to Gauss model
    'peak_area': 'sum',                 # `sum` for simple sum, `auc` for area under the curve, `gauss` for gaussian

    # autoheight parameters
    'min_min_peak_height': 10,           # in autoheight mode, this sets a lower bound on the minimum peak height it can return
    'dynamic_range': 1000,              # factor divided by min_peak_height, controlling min_peak_height to be set
    'num_files_to_check': 20,           # number of files to check for autoheight estimation, if None, all files are checked

    # retention time alignment
    'reference': None,
    'rt_align_method': 'lowess',        # 'lowess', 'tolerance', or to implement
    'rt_align_on': True,                # False to bypass retention time alignment
    'debug_rtime_align': False,         # to plot RT alignment diagnostics
    'drop_unaligned_samples': False,    # Drop samples that fail RT alignment from composite map
    'rtime_tolerance': 50,              # feature rtime shift threshold under 10 seconds; or 10% of rtime
    'rt_standards': None,               # table of RT alignment standards (compound, mz, rtime or rtime_min), see --rt_standards
    'rt_standards_window': 30,          # seconds, search window around expected rtime of RT standards
    'cal_min_peak_height': 100000,      # minimal peak height required for peaks used for RT calibration
    'peak_number_rt_calibration': 20,   # minimal number of selected high-quality peaks required for RT calibration.
                                        # Samples with fewer selected peaks are dropped out.
    'max_retention_shift': None,        # landmark peak pairs with a scan number delta greater than this are not used for RT calibration
    'num_lowess_iterations': 3,         # number of lowess iterations to perform for RT calibration, higher values take longer but less sensitive to outliers
    'process_by_groups': False,         # process sample groups by TIC (e.g. blanks) separately, then join
    'merge_split_features': True,       # merge features split over close MassGrid rows, complementary samples
    'merge_complementary_rows': True,   # merge close MassGrid rows (within mz_tolerance_ppm) with no shared sample
    'project_sample_number_small': 10,  # Number of samples dictates workflow, default 10

    # for GC annotation
    'ms2_tolerance_in_ppm': 10,           # ppm tolerance, for matching MS2 spectra to database
    'ms2_tolerance_in_da': 0.005,        # da tolerance, for matching MS2 spectra to database
    'ri_tolerance': 30,                  # retention index tolerance in matching features
    'score_cutoff_cosine': 0.4,          # cutoff for cosine similarity score for MS2 matching
    'score_cutoff_entropy': 0.4,         # cutoff for entropy similarity score for MS2 matching
    'corr_cutoff': 0.6,                  # cutoff for correlation between feature intensity to base peak intensity across samples
    'max_ri_delta': 100,                 # maximal retention index delta between candidate annotations
    'do_mirror_plot': False,             # whether to export PDF mirror plots for GC annotation results (CLI --mirror_plot); viz shows interactive ones
    'max_core_features': 20000,          # to limit the number of features to annotate, as low-intensity features are of less interest
    # 'denovo': False,                     # toggle to run de novo construction of empirical compounds (deconvolution)
    'hires': True,                       # high resolution data; else use unit mz for search (GC)
    'kovats': None,

    # for LCMSMS
    'cluster_ms2': True,                 # cluster MS/MS spectra per mass track; else export unclustered spectra per input file
    'ms2_cluster_method': 'greedy',      # 'greedy' (consensus spectra) or 'hcl' (hierarchical; KDE for large lists)
    'ms2_similarity_threshold': 0.7,     # minimal similarity to join a cluster, for greedy method
    'ms2_cluster_score': 'entropy',      # 'entropy' or 'cosine', for greedy method
    'precursor_features': False,         # LCMSMS: feature table from MS/MS precursors (nearest MS1 peak height), no elution peak detection
    'precursor_rt_window': 5,            # in seconds, search window for the MS1 peak nearest to an MS/MS precursor (precursor_features)
    'lcmsms_ms1_tolerance_in_da': 0.01,  # da tolerance for precursor m/z in LCMSMS/MSMS annotation
    'lcmsms_ms2_tolerance_in_da': 0.01,  # da tolerance for MS/MS peak matching in LCMSMS/MSMS annotation

    # for LC annotation, to update
    'check_isotope_ratio': False,        # LC deconvolute, khipu regular workflow only
    'khipu_workflow': 'regular',         # LC deconvolute: khipu workflow, regular (natural isotopes) or tracing (isotope labeled)
    'khipu_rtime_tolerance': 2,          # in seconds, for khipu annotation grouping of features into empirical compounds, to update
    'preannotation': None,               # annotate LC: empCpds JSON from `deconvolute` (khipu), to combine annotation within empCpds
    'lc_rt_tolerance': 10,               # in seconds, for matching LC-MS features to a library by m/z and rtime (annotate --search_algorithm rtmz)

    # default output names
    'output_feature_table': 'Feature_table.tsv',
    'mass_grid_mapping': "_mass_grid_mapping.csv",
    'annotation_filename': "Annotation_table.tsv",
    'json_empricalCompounds': "_empCpd_json.json",

    # dashboard parameters
    'join_on_rt_failure': 'stop',       # `join` composite_table_merge: 'stop' or 'skip' tables failing RT alignment
    'join_algorithm': 'composite_table_merge',  # `join`: composite_table_merge or rtmz (feature tables), annotation_combine (GC or LC annotations)
    'combine_inchikey_block': 1,         # annotation_combine: InChIKey blocks to match compounds (1 = skeleton, 3 = full key)
    'vizualization_max_samples': 20,
    #
    'compress': False,       # not use compress option. "join" solves the problem by splitting job
    'sample_metadata': None,            # path to sample metadata file, can be used in future to guide alignment and annotation

    # Not using now
    # 'target': None,                     # target mz values for extraction
    # 'single_file_qc_reports': False,    # if True, generate QC reports for each file, needs spikeins provided or defaults are used.
    # 'spikeins': None,
    # 'convert_raw': False,               # if True, convert raw files to mzML, requires mono installed
    # 'dask_ip': None,                    # IP address for dask distributed computing, to implement
    # 'retention_index_standards': None,  # path to retention index standards, needed for 'GC' workflow. Replaced by kovats.

    }


#
# From khipu.utils. Placed here for convenience and examples.
#
PROTON = 1.00727646677
electron = 0.000549

# avoid confusing adducts in initial search, e.g. H, H2O
adduct_search_patterns = adduct_search_patterns_pos = [
                            # initial patterns are relative to M+H+
                            (21.98194, 'Na/H'),
                            (41.026549, 'ACN'),     # Acetonitrile
                            (67.987424, 'NaCOOH'),
                            (37.955882, 'K/H'),
                            ]
adduct_search_patterns_neg = [
                            (21.98194, 'Na/H'), 
                            (67.987424, 'NaCOOH'),
                            # (82.0030, 'C2HF3'),
                            # (1.99566, 'F <-> OH'),
                            (41.026549, 'ACN'),
                            (37.955882, 'K/H'),
                            (35.976678, 'M+Cl-'),       # 35Cl- (34.969402) + proton, relative to M-H-
                            (46.005479, 'M+HCOO-'),     # formate HCOO- (44.998203) + proton
                            ]
isotope_search_patterns = [ (1.003355, '13C/12C', (0, 0.8)),
                            (2.00671, '13C/12C*2', (0, 0.8)),
                            (3.010065, '13C/12C*3', (0, 0.8)),
                            (1.9970, '37Cl/35Cl', (0.1, 0.8)), # 24.24%
                            ]
# this can be augmented by more neutral loss etc.
extended_adducts = [(1.0078, 'H'),
                            (-1.0078, '-H'),
                            (10.991, 'Na/H, double charged'),
                            (0.5017, '13C/12C, double charged'),
                            (117.02655, '-NH3'),
                            (17.02655, 'NH3'),
                            (-18.0106, '-H2O'),
                            (18.0106, 'H2O'),      # easy to confuse with bio reactions
                            (18.033823, 'NH4'),
                            (27.01089904, 'HCN'),
                            (37.94694, 'Ca/H2'),
                            (32.026215, 'MeOH'),
                            (43.96389, 'Na2/H2'),
                            (67.987424, 'NaCOOH'),
                            (83.961361, 'KCOOH'),
                            (97.96737927, 'H2SO4'),
                            (97.97689507, 'H3PO4'),
]


# to include in export for end users
# process output; will add annotate output
readme_doc_str = """
The feature table is `Feature_table.tsv`. 

All peaks are kept if they meet signal (snr) and shape standards 
(part of input parameters but default values are fine for most people). 
The filtering decisions are left to end users, 
e.g. by snr, goodness_fitting (peak shape), cSelectivity, detection_counts or annotation.

The processing parameters and history are in `project.json`.

Please refer to https://github.com/shuzhao-li-lab/asari for details, 
report bugs or request features.
"""
