---
name: asari
description: Process mass spectrometry data for metabolomics and exposomics with asari (pip package asari-metabolomics, command `asari`). Use for LC-MS, GC-MS, LC-MS/MS (DDA), MS/MS-only and direct infusion (DI-MS) data in mzML. It covers feature extraction (`asari process`), empirical compounds and GC pseudospectra (`asari deconvolute`), annotation against compound databases and MS/MS or GC-MS libraries (`asari annotate`), joining batches and combining annotations (`asari join`), and the dashboard (`asari viz`). Use this skill whenever the user wants to turn mzML or raw MS files into a feature table, run untargeted metabolomics or exposome data processing, annotate features or spectra, merge batches, or understand or filter an asari Feature_table.tsv, even if they don't name asari.
---

# Processing metabolomics and exposomics data with asari

Asari turns centroided mzML files into a feature table (features × samples), then annotates it in separate steps.
Each subcommand does one step, writes a new time-stamped result directory with a `project.json` (all parameters)
and a `README.txt` (what each file is), and the next step takes that directory or its files as input.

```
mzML files ──process──> Feature_table.tsv ──deconvolute──> empCpds (LC) / pseudospectra (GC)
                              │                                     │
                              └──────────────annotate───────────────┘──> annotation tables
                 several tables or annotation runs ──join──> one table / combined annotation
```

Read `references/cli_reference.md` for every option and `references/outputs.md` for file layouts, column meanings
and how to filter a feature table in pandas.

## 1. Check the setup

```
pip install asari-metabolomics          # extras: "asari-metabolomics[viz]" for the dashboard, [gc] for NMF, [all]
asari -v                                 # version
asari list_workflows
```

From a source checkout, `python3 -m asari.main <subcommand> ...` is the same as `asari <subcommand> ...`.
Python 3.9+ is required.

**Input must be centroided mzML.** Asari does not centroid. Convert vendor files first:
Thermo .raw with ThermoRawFileParser (`ThermoRawFileParser -d raw_dir -o mzml_dir`), others with ProteoWizard msconvert,
centroiding profile data with `--filter "peakPicking vendor msLevel=1-"`. If the user only has raw files, tell them
this, and offer the conversion command rather than running asari on them.

Inspect one file before processing a new dataset. It is fast and catches most input problems:

```
asari peek -i data/sample01.mzML
```

It reports MS1 and MS/MS spectra counts, ionization mode, RT and m/z ranges, mass accuracy against reference m/z values,
and the intensity range of isotope landmarks, which helps set `--min_peak_height` for unusual instruments.
No MS/MS spectra means LCMSMS/MSMS workflows have nothing to work with. An unexpected polarity means `--mode` is needed.

## 2. Choose the workflow

| Data | `--workflow` | Notes |
|---|---|---|
| LC-MS, MS1 (most metabolomics/exposomics) | `LC` (default) | |
| LC-MS with DDA MS/MS | `LCMSMS` | MS1 feature table plus clustered MS/MS spectra |
| MS/MS only, no MS1 needed | `MSMS` | spectra only, no feature table |
| GC-MS (EI, high or unit resolution) | `GC` | retention index via alkane standards (`--kovats`) |
| Direct infusion | `DIMS` | no RT alignment or peak detection; max intensity per mass track |

Set `--mode neg` for negative ionization data. Without `--mode`, data are processed as `pos`, and `project.json`
records `"mode": null` (asari 2.1.22+), meaning the mode was never stated. `deconvolute` and `annotate` take the mode
from the `project.json` next to their input (2.1.22+; they print which mode they use). Pass `--mode` to them when the
feature table didn't come from asari, or on older versions, where they otherwise search positive-mode ions.
Default mass tolerance is 5 ppm (`--ppm`), fine for Orbitrap and most modern instruments. Asari was developed mostly on Orbitrap data and is less tested on TOF, so mention
that for TOF data, and consider a larger `--ppm`.

## 3. Process (feature extraction)

```
asari process -i data/mzml_dir -o results -j study1 --mode pos
```

- `-i` is a directory of mzML files, or use `--files list.txt` (one mzML path per line) to select files.
- `-o` output directory, `-j` project name. Results go to `results/study1_<time stamp>/`. Find the new directory
  from the printed path or the newest `study1_*` directory, and don't guess the time stamp.
- `-c N` limits CPU cores (default all). Large studies (100s–1000s of samples) run fine on a laptop.
- Main output: `Feature_table.tsv`. Also `tic_clustering.tsv` (samples grouped by TIC, which flags blanks) and `project.json`.

Useful options:
- `--diagnosis T` keeps `cmap.pickle` for the dashboard (`asari viz`). It's needed to inspect features and alignment visually.
- `--process_by_groups T` when the run mixes very different sample types (blanks, QC, another method). Each TIC group is
  processed separately, then joined to the largest group. This avoids blanks spoiling RT alignment.
- `--rt_standards standards.tsv` (columns `compound, mz, rtime` in seconds or `rtime_min`) adds spike-ins or known
  compounds as RT alignment anchors. Use it when samples fail RT alignment.
- `--min_peak_height 1e5` (default 100000) sets peak height thresholds. Lower it (e.g. 1e4) for low-intensity data such as
  DI-MS or some TOF instruments, raise it for a smaller, high-confidence table. `--autoheight T` estimates it from the data.
- `--peak_area sum|auc|gauss` sets the sample intensity measure (default `sum`).
- `-p params.yaml` takes a parameter file. Put in only the keys you change. Command line overrides the YAML, which
  overrides defaults. Don't copy `test/parameters.yaml` wholesale, because some of its values differ from current defaults.

Watch the log. Samples that fail RT alignment (common for blanks) are reported as warnings and kept unaligned unless
`--drop_unaligned_samples T`. Many failures among study samples point to a problem (wrong files mixed in, very
different chromatography). Look at `tic_clustering.tsv`, and consider `--process_by_groups T` or `--rt_standards`.

### GC-MS

Retention index needs alkane standards: a tsv with a header and two columns, Kovats index and RT in minutes.
A per-batch alkane spreadsheet can be converted with `python -m asari.tools.kovats Alkanes.xlsx -o kovats.tsv`.

```
asari process -i data/gc_dir -o results -j gc1 --workflow GC --kovats kovats.tsv
```

This adds an `RI` column. Use the alkanes measured with each batch, because RI is only as good as its standards.

### LC-MS/MS and MS/MS

```
asari process -i data/dda_dir -o results -j dda1 --workflow LCMSMS     # Feature_table.tsv + ms2_spectra.json/.msp
asari process -i data/dda_dir -o results -j ms2 --workflow MSMS        # ms2_spectra.json/.msp only
```

MS/MS spectra are clustered into consensus spectra by default (`--cluster_ms2 F` writes per-file spectra instead).
In DDA runs with sparse MS1, `--precursor_features T` builds features from MS/MS precursors (MS1 peak height, no
elution peak detection).

## 4. Deconvolute (optional, recommended before LC annotation)

For negative-mode data, check the printed "Ionization mode" line. Add `--mode neg` if the input has no asari `project.json`.

```
asari deconvolute -i results/study1_<ts>/Feature_table.tsv -o results -j study1 --workflow LC
asari deconvolute -i results/gc1_<ts>/Feature_table.tsv -o results -j gc1 --workflow GC   # hcl|adap|nmf
```

- LC: khipu groups isotopes and adducts into empirical compounds (empCpds), with no database. Use `--khipu_workflow tracing`
  for isotope labeled samples (e.g. 13C tracing).
- GC: groups co-eluting features into pseudospectra (`--deconvolution_algorithm hcl` default, `adap`, `nmf`).
  Needed only for GC forward search.

## 5. Annotate

Annotation keeps all matches passing thresholds; it doesn't pick one answer per feature. Different databases and
methods can be run separately on the same feature table and combined with `join --join_algorithm annotation_combine`.

**LC, MS1 by m/z** (built-in database of blood metabolites if `--db` is not given):
```
asari annotate -i results/study1_<ts>/Feature_table.tsv -o results -j study1 --workflow LC \
    --preannotation results/study1_deconvolution_<ts>
```
`--preannotation` (the deconvolute directory) combines matches within empCpds, so isotopes and adducts of one compound
get consistent annotations. For a library of authentic standards with retention times, use `--search_algorithm rtmz --db lib.json`
(`--lc_rt_tolerance`, seconds, default 10). LC databases are JSON. See `references/outputs.md` for database and library formats.

**LC-MS/MS spectra** against an MS/MS library. Index the library once to `.npz` for fast batch search:
```
python -m asari.ms2batch index MassBank.msp MassBank.npz
asari annotate -i results/dda1_<ts> -o results -j dda1 --workflow LCMSMS --db MassBank.npz
```
`--score_algorithm cosine|entropy`, `--score_cutoff_cosine` (default 0.4). `.msp`, `.mgf` and `.json` libraries also work.
`--workflow LCMSMS --search_algorithm mz` on a process directory runs MS1 annotation as LC.

**GC-MS** against an MSP/JSON library with RI (built-in core library if no `--db`):
```
asari annotate -i results/gc1_<ts>/Feature_table.tsv -o results -j gc1 --workflow GC --db my_gc_library.msp
```
Reverse search (default) is the primary method for high-resolution GC data. Forward search
(`--search_algorithm forward`, on pseudospectra or a feature table, `--hires F` for unit mass) is mainly for unit-resolution
data and has lower recall on high-resolution data, which is expected. `--quant_ion base` uses the most intense ion of each
compound as quant ion (more comparable across datasets) instead of the default most-correlated ion (`cor`).
Library entries without RI are not used.

## 6. Join

```
# list.txt: one process directory or Feature_table.tsv per line
asari join -i list.txt -o results -j allbatches                                  # composite_table_merge, m/z + RT alignment
asari join -i list.txt -o results -j allbatches --join_algorithm rtmz             # one-to-one by m/z and rtime
asari join -i list.txt -o results -j gcall --workflow GC --join_algorithm rtmz    # GC: by RI (preferred for GC)
```

Use join for batches run with the same method, or a large study split for processing. If `composite_table_merge` stops
because a table can't be RT-aligned, use `--join_on_rt_failure skip` or `--join_algorithm rtmz`.

To combine annotations of one process run (MS1 databases, MS/MS libraries, khipu preannotation), list the result
directories (process, deconvolute, each annotate) in a text file:
```
asari join -i lc_results.txt -o results -j study1 --workflow LC --join_algorithm annotation_combine
asari join -i gc_annotations.txt -o results -j gc1 --workflow GC --join_algorithm annotation_combine
```
Sources must come from the same process run. Inconsistent ones are excluded with a warning, and the command exits
with an error if nothing can be combined.

## 7. Inspect

```
asari viz -i results/study1_<ts>                 # needs process --diagnosis T, and the [viz] extra
asari viz -i results/gc1_annotation_<ts>         # GC or MS/MS annotations: interactive mirror plots
```
For `--process_by_groups` projects, run viz on `groups/group_<k>/` (kept with `--diagnosis T`).

## 8. Working with the feature table

Asari reports every feature that passes signal and peak shape thresholds, including features found in a single
sample. This is deliberate. In exposomics and personalized medicine, a compound present in one person is often the finding.
Filtering is left to the analysis, so explain the trade-off rather than silently dropping features:

- **Metabolomics, group comparisons**: filter by detection frequency (e.g. `detection_counts` ≥ 50% of samples, or
  within a study group), peak quality (`snr`, `goodness_fitting`), and against blanks.
- **Exposomics and rare compounds**: keep low-frequency features, filter on quality (`snr`, `goodness_fitting`,
  `cSelectivity`) and blank signal instead, and rely on annotation to prioritize.
- Sample intensities are integer peak areas. 0 means not detected, not a measured zero. Treat it as missing
  when log-transforming or imputing.

Column meanings, blank filtering and pandas code are in `references/outputs.md`.

## Troubleshooting

| Symptom | Likely cause and fix |
|---|---|
| LC annotations look like wrong ions on negative-mode data | `--mode neg` missing: process run without it, a table not from asari, or asari < 2.1.22 |
| Few or no features | Profile-mode data (centroid first); intensities far below default `min_peak_height` (check `peek`, lower it) |
| Many samples fail RT alignment | Mixed sample types or methods: `--process_by_groups T`, `--rt_standards`, or process them separately |
| `asari viz` says data missing | Rerun process with `--diagnosis T`; install `asari-metabolomics[viz]` |
| GC annotate finds nothing | Missing RI: give `--kovats`, or use a library with RI fields |
| Memory pressure, very large studies | Default `--database_mode ondisk` keeps memory low; reduce `-c` |
| `join` stops on RT alignment | `--join_on_rt_failure skip`, or `--join_algorithm rtmz` |

When reporting results to the user, give the result directory path, the number of features and samples (printed at
the end of `process`), any samples that failed alignment, and the next step that fits their goal.

Citation: Li et al., Nature Communications 14, 4113 (2023), https://doi.org/10.1038/s41467-023-39889-1.
Docs: README.md and GUIDE.md in https://github.com/shuzhao-li/asari, and https://asari.readthedocs.io.
