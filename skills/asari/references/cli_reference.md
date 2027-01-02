# asari command line reference

`asari <subcommand> [options]`, subcommands: `peek, process, deconvolute, annotate, join, viz, list_workflows`.
Boolean options take `T`/`F` (or `True`/`False`). `asari -h` prints the full list for the installed version;
check it if an option below is rejected, because older versions lack some of them.

Priority: command line > `-p params.yaml` > built-in defaults (`asari/default_parameters.py`).

## General

| Option | Default | Use |
|---|---|---|
| `-i, --input` | | mzML directory (process), mzML file (peek), feature table or result directory (deconvolute, annotate), text list (join), result directory (viz) |
| `--files` | | text file of mzML paths, one per line, instead of `-i` directory |
| `-o, --output` | current dir | parent of the time-stamped result directory |
| `-j, --project` | asari_project | project name, prefix of result directory and files |
| `-m, --mode` | pos | ionization mode, `pos` or `neg`; deconvolute and annotate take it from their input's `project.json` (2.1.22+) unless given |
| `--ppm` | 5 | m/z tolerance in ppm (decimals allowed) |
| `--workflow` | LC | `LC`, `GC`, `LCMSMS`, `MSMS`, `DIMS` (synonyms LCMS, GCMS; case insensitive) |
| `-c, --multicores` | 0 (all) | CPU cores |
| `-p, --parameters` | | YAML file of parameters; include only keys to change |

## process

| Option | Default | Use |
|---|---|---|
| `--min_peak_height` | 1e5 | minimal peak height; lower for low-intensity data |
| `--min_prominence_threshold` | 0.33 × min_peak_height | peak prominence |
| `--min_intensity_threshold` | 1000 | data points below are dropped at extraction |
| `--cal_min_peak_height` | 10 × min_peak_height | landmark peaks for RT calibration |
| `--autoheight` | F | estimate min_peak_height from the data |
| `--peak_area` | sum | `sum`, `auc`, `gauss` |
| `--peak_height` | F | T adds peak height per sample, columns `<sample>_peak_height` after the sample columns |
| `--wlen` | 25 | scans, window for prominence |
| `--reference` | auto | mzML file to use as alignment reference |
| `--rt_standards` | | table of RT standards (compound, mz, rtime or rtime_min) |
| `--max_retention_shift` | none | scans; landmark pairs shifted more are not used for RT alignment |
| `--num_lowess_iterations` | 3 | LOWESS robustness iterations |
| `--drop_unaligned_samples` | F | drop samples failing RT alignment |
| `--process_by_groups` | F | process TIC groups (blanks, QC, other methods) separately, then join |
| `--diagnosis` | F | keep `cmap.pickle` etc. for `asari viz` |
| `--database_mode` | ondisk | `ondisk` or `memory` for intermediates |
| `--kovats` | | GC: alkane standards table, adds `RI` column |
| `--cluster_ms2` | T | LCMSMS/MSMS: cluster MS/MS spectra; F writes per-file MSP |
| `--precursor_features` | F | LCMSMS: features from MS/MS precursors (MS1 height) |
| `--debug_rtime_align` | F | RT alignment diagnostic plots |

Other parameters (YAML only): `signal_noise_ratio` (2), `gaussian_shape` (0.5), `min_timepoints` (6),
`peak_number_rt_calibration` (20), `rt_standards_window` (30 s), `mz_tolerance_ppm`, `project_sample_number_small` (10).

## deconvolute

| Option | Default | Use |
|---|---|---|
| `--khipu_workflow` | regular | LC: `regular` or `tracing` (isotope labeled samples) |
| `--check_isotope_ratio` | F | LC regular: require plausible isotope abundance ratios |
| `--deconvolution_algorithm` | hcl | GC: `hcl`, `adap`, `nmf` (nmf needs `[gc]` extra) |
| `--kovats` | | GC: if the table has no RI column |

## annotate

| Option | Default | Use |
|---|---|---|
| `--db` | built-in | LC: JSON database; LCMSMS/MSMS: `.npz`/`.msp`/`.mgf`/`.json` library; GC: MSP/JSON library |
| `--search_algorithm` | mz (LC), reverse (GC) | LC: `mz`, `rtmz`; GC: `reverse`, `forward` |
| `--preannotation` | | LC: deconvolute result (directory or `_list_khipus.json`) |
| `--lc_rt_tolerance` | 10 | seconds, rtmz search |
| `--score_algorithm` | cosine | MS/MS and GC: `cosine` or `entropy` |
| `--score_cutoff_cosine` | 0.4 | spectral match cutoff |
| `--hires` | T | GC: F for unit-resolution data/libraries |
| `--quant_ion` | cor | GC reverse: `cor` (most correlated ion) or `base` (most intense ion) |
| `--mirror_plot` | F | GC: PDF mirror plots |
| `--kovats` | | GC: if the table has no RI column |

YAML-only: `ms2_tolerance_in_da` (0.005), `ri_tolerance` (30), `score_cutoff_entropy` (0.4), `corr_cutoff` (0.6),
`lcmsms_ms1_tolerance_in_da`, `lcmsms_ms2_tolerance_in_da`.

## join

| Option | Default | Use |
|---|---|---|
| `--join_algorithm` | composite_table_merge | `composite_table_merge`, `rtmz`, `annotation_combine` |
| `--join_on_rt_failure` | stop | composite_table_merge: `skip` leaves out tables failing RT alignment |
| `--workflow GC` | | rtmz by RI; annotation_combine of GC annotations |
| `--kovats` | | GC rtmz when tables lack RI |

Input `-i` is a text file listing paths, one per line.

## viz

`asari viz -i <result directory>`: process results (made with `--diagnosis T`), or GC/LCMSMS/MSMS annotation and
annotation_combine results. `--vizualization_max_samples` (20) limits samples loaded. Needs `asari-metabolomics[viz]`.

## Tools

- `python -m asari.ms2batch index <library.msp|.mgf|.json|.pkl> <out.npz>`: index an MS/MS library (options:
  `--precursor-removal-da`, `--noise-threshold`, `--unweighted`, `--no-metadata`; see `-h`).
- `python -m asari.tools.kovats Alkanes.xlsx -o kovats.tsv`: convert a per-batch alkane table to asari's Kovats format.
