# Archived analyses cited in the manuscript

The current analysis is in `output/` and is reproduced by `Rscript scripts/run_all.R` (see the main `README.md`). This folder holds three earlier analyses that the provenance table (`scripts/13_evidence_and_design.R`, `R/evidence.R`) and the manuscript quote. The code reads them from `run_archive/` and uses their CSV files only.

| Folder | Analysis | Configuration |
|---|---|---|
| `clean_run_2026-10-08_preR4_verified/` | The pre-specified ("as planned") configuration, and the high-dose-only PK reference | PK fitted to the Verebey 1976 100 mg data only (linear first pass, fp 0.95); bottom-up binding (stage A) in `results/sensitivity_stage_A/`, and binding calibrated jointly on all PET rows (stage J) in `results/`; full brain access of 6-beta-naltrexol |
| `linear_bested_pk_sensitivity_2026-10-08/` | Linear PK with the Bested 2023 low-dose data | PK refitted with the low-dose data under the linear structure, stage J binding, full brain access of 6-beta-naltrexol; scripts 01 to 06 and 08 |
| `r4_primary_run_2026-10-08/` | The earlier primary analysis | Dose-dependent first-pass PK fitted with the low-dose data, full brain access of 6-beta-naltrexol, stage J binding, with sensitivity passes for binding stages A and A2 |

Each folder has an `ARCHIVE_NOTE.txt` with the details. The commit identifiers in those notes refer to the authors' development repository; the public equivalents are given below.

## Regenerating the archived runs

In both recipes below, first move the committed `output/results`, `output/figures` and `output/logs` of that commit out of the model root (for example to `../_archive/`): the pipeline refuses to overwrite an existing freeze manifest or output.

- **`r4_primary_run_2026-10-08/`**: commit `85be2b5` of this repository holds that version of the pipeline together with its outputs. To rerun it:
  ```sh
  git checkout 85be2b5
  Rscript scripts/run_all.R
  ```
- **`linear_bested_pk_sensitivity_2026-10-08/`**: the code of `85be2b5` (the archived run used a development commit that differs from it only in the wording of result notes and in script 12, which this run did not use), with one line of `scripts/01_fit_pk.R` changed so that the linear structure is adopted (`adopted <- "linear"`, after the adoption rule). A copy of the changed script is in the folder as `01_fit_pk_linear_forced.R`. To rerun it:
  ```sh
  git checkout 85be2b5
  cp run_archive/linear_bested_pk_sensitivity_2026-10-08/01_fit_pk_linear_forced.R scripts/01_fit_pk.R
  for s in 01_fit_pk 02_binding_bottomup 03_test_pet 04_fit_hypotheses 05_calibrate_variability 06_test_trials 08_test_cytokines; do Rscript scripts/$s.R; done
  ```
- **`clean_run_2026-10-08_preR4_verified/`**: produced by a development version of the pipeline that predates this repository's public history, so it cannot be rerun from a public commit. Its outputs are archived as produced, and the current code reads only its CSV files.

## Changes made for publication

The archived freeze manifests (`freeze_manifest.csv` and `freeze_manifest_sensitivity_pass.csv`) originally stored absolute local paths. In this public copy the paths are relative to the model root, as the current pipeline writes them; the hashes and timestamps are unchanged. No other archived file was edited.

## Files omitted

To keep the repository small, the archives omit:
- the R binary caches (`*.rds`), which the code regenerates;
- the per-subject `virtual_trials.csv` (about 630 MB), which the manuscript does not cite. The fixed-seed 1% sample `virtual_trials_sample.csv` is kept where the run wrote one.
