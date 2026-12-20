# asari outputs and feature table analysis

## Contents
- Result directories
- Feature_table.tsv columns
- Filtering a feature table (pandas)
- Annotation outputs
- Input formats for databases and libraries

## Result directories

Every subcommand writes a new time-stamped directory under `-o`, so it never overwrites earlier results. Each has a
`project.json` (parameters, inputs, run type) and a `README.txt` describing its files.

| Subcommand | Directory | Main files |
|---|---|---|
| process | `<project>_<ts>/` | `Feature_table.tsv`, `tic_clustering.tsv`, `project.json`; LCMSMS/MSMS `ms2_spectra.json`/`.msp`; `--rt_standards`: `rt_standards_report.tsv`; `--process_by_groups`: `sample_groups.tsv`, `Feature_table_group_<k>.tsv` for groups not joined; `--diagnosis T`: `cmap.pickle`, `_mass_grid_mapping.csv` |
| deconvolute LC | `<project>_deconvolution_<ts>/` | `<project>_list_khipus.json` (empCpds), `<project>_list_khipus.tsv` (one feature per row: empCpd, isotope, ion) |
| deconvolute GC | `<project>_deconvolution_<ts>/` | `<project>_denovo_pseudospectra.json` and `.msp` |
| annotate LC | `<project>_annotation_<ts>/` | `Features_<project>.tsv`, `Annotated_features_<project>.json` |
| annotate LCMSMS/MSMS | `<project>_annotation_<ts>/` | `<project>_MS2_annotation.tsv` and `.json` |
| annotate GC | `<project>_annotation_<ts>/` | `empCpds_<project>.tsv`, `Features_<project>.tsv`, `Annotated_pseudospectra_<project>.json`/`.msp`, `mirrorplots/` with `--mirror_plot T` |
| join composite_table_merge | `join_<project>_<ts>/` | `asari_join_result.tsv`, `Feature_table.tsv` |
| join rtmz | `join_<project>_<ts>/` | `Feature_table.tsv`, `join_rtmz_record.tsv` (source feature IDs per joined feature) |
| join annotation_combine | `<project>_annotation_combine_<ts>/` | LC: `Features_<project>.tsv`, `Annotated_features_<project>.json`, `<project>_MS2_annotation.tsv`/`.json`; GC: same files as GC annotate, with sources |

Since asari 2.0 there is one feature table, `Feature_table.tsv`. Older versions wrote `preferred_Feature_table.tsv` and
`export/full_Feature_table.tsv`. If the user has those, they are 1.x results.

## Feature_table.tsv columns

Tab-separated, one row per feature, then one column per sample (sample name = mzML file name without extension).

| Column | Meaning |
|---|---|
| `id_number` | feature ID, e.g. `F123`; links to annotation outputs (`feature`) |
| `mz` | consensus m/z |
| `rtime`, `rtime_left_base`, `rtime_right_base` | apex and peak boundaries, seconds, on the reference sample's time axis |
| `parent_masstrack_id` | composite mass track (EIC) the feature was detected on; features sharing it are on the same m/z |
| `peak_area` | peak area on the composite (summed) mass track, an overall abundance measure |
| `cSelectivity` | chromatographic selectivity, 0–1; low values mean the peak sits among other peaks on the same track |
| `goodness_fitting` | peak shape, R² of a Gaussian fit, 0–1 (reported as `peak_shape` in GC annotation tables) |
| `snr` | signal to noise ratio |
| `detection_counts` | number of samples with a value > 1; features with 0 are not reported |
| `RI` | GC only, with `--kovats`: Kovats retention index |
| sample columns | integer peak area (default `--peak_area sum`); 0 = not detected |

Defaults already require snr > 2 and goodness_fitting > 0.5. Features in a single sample are kept on purpose.

## Filtering a feature table (pandas)

```python
import pandas as pd

ft = pd.read_csv('results/study1_<ts>/Feature_table.tsv', sep='\t', index_col='id_number')
meta_cols = ['mz', 'rtime', 'rtime_left_base', 'rtime_right_base', 'parent_masstrack_id', 'peak_area',
             'cSelectivity', 'goodness_fitting', 'snr', 'detection_counts']
first_sample = list(ft.columns).index('RI' if 'RI' in ft.columns else 'detection_counts') + 1
samples = list(ft.columns[first_sample:])
X = ft[samples]

# quality
good = (ft.snr >= 5) & (ft.goodness_fitting >= 0.7) & (ft.cSelectivity >= 0.5)

# detection frequency, for group comparison studies (skip or relax for exposome discovery)
frequent = ft.detection_counts >= 0.5 * len(samples)

# blank filter: study mean at least 3x blank mean (blank names from the user's sample sheet or tic_clustering.tsv)
blanks = [s for s in samples if 'blank' in s.lower()]
study = [s for s in samples if s not in blanks]
if blanks:
    above_blank = X[study].mean(axis=1) > 3 * X[blanks].mean(axis=1)
else:
    above_blank = pd.Series(True, index=ft.index)

filtered = ft[good & frequent & above_blank]

# log transform, 0 as missing
import numpy as np
logX = np.log2(filtered[study].replace(0, np.nan))
```

The thresholds are examples. State the ones you choose, and adapt them to the study design. For exposomics,
drop the `frequent` filter and rely on quality, blanks and annotation. Sample names come from the mzML file names.
Match them to a sample sheet rather than guessing groups from names whenever the user has one.

Feature IDs link a filtered table to annotations: merge on `id_number` = `feature` in `Features_<project>.tsv`.

## Annotation outputs

**LC `Features_<project>.tsv`**: one row per feature–library match, so a feature can have several rows (isomers,
adducts). Columns: `feature, mz, rtime, empCpd, empCpd_neutral_mass, feature_isotope, feature_ion, number_of_matches,
match` (`direct` = the feature itself matched; `empCpd` = assigned through its empirical compound), then library fields
`lib_id, name, identifier, ion, isotope, formula, lib_mz, ppm, lib_rtime, delta_rtime, neutral_mass, inchikey`.
After `annotation_combine`, also `evidence` (MS1 or MS2), `source`, `number_of_sources` and MS/MS scores.

An m/z match alone is a putative annotation by mass; isomers can't be told apart. rtmz matches to authentic standards
run on the same chromatography, and MS/MS matches, are stronger evidence. Tell the user which kind of evidence they are looking at.

**`<project>_MS2_annotation.tsv`**: one row per matched spectrum: `spid, mz, rtime, entropy_score, cosine_score,
number_matched_peaks`, then library entry fields (name, InChIKey, etc.).

**GC `empCpds_<project>.tsv`**: one row per annotated compound: `empCpd, name, inchikey, formula, lib_exact_mass,
score_cosine, score_entropy, num_matched_peaks, quant_ion, mz_quant_ion, rtime_quant_ion(min), RI_quant_ion, lib_RI,
delta_RI, has_basepeak, has_molecular_ion, presence_ratio`. The `quant_ion` feature's sample values in
Feature_table.tsv are the compound's quantity. GC `Features_<project>.tsv` lists every feature in each annotated pseudospectrum.

## Input formats for databases and libraries

- **LC m/z database (`--search_algorithm mz`)**: JSON list of compounds with a neutral mass in
  `monoisotopic_molecular_weight`, `neutral_formula_mass`, `neutral_mass` or `monoisotopic_mass`, plus `name`, `id`,
  `inchikey`, formula as available. Ions (M+H+ or M-H- plus common adducts) are generated by `--mode`.
- **LC rtmz library**: JSON list with `mz`, `rtime` (seconds), `name`, `ion`, `isotope`, `formula`, `neutral_mass`
  (see built-in `asari/db/v3_authlib2024_hilicpos.json`). RT is only comparable on the same chromatography.
- **MS/MS library**: `.npz` index (from `python -m asari.ms2batch index lib.msp lib.npz`; also `.mgf`/`.json`
  input), or `.msp`, `.mgf`, `.json` directly. Legacy `.pkl` needs the `[legacy]` extra; only convert trusted pickles.
- **GC library**: MSP or JSON with an RI field (`RI`, `Retention_index`, `Kovats`, or `RETENTIONTIME` in some libraries).
  Entries without RI are skipped.
- **Kovats table**: tsv with header, columns Kovats index and RT in minutes, e.g. `test/KovatsIndex_alkanestandards_cuimc.tsv`.
- **RT standards**: tsv/csv with `compound, mz, rtime` (seconds) or `rtime_min`.
