# QSP analysis of low-dose naltrexone in fibromyalgia

Code, curated data and results of a hypothesis-testing quantitative systems pharmacology (QSP) model of low-dose naltrexone (LDN) in fibromyalgia, written in R. Version 2.0.0.

## Purpose

LDN (about 4.5 mg once daily) is used for fibromyalgia on the strength of small trials, and several mechanisms have been proposed for it. This analysis asks which proposed mechanism, if any, the clinical data support, and how much of the brain's mu-opioid receptors (MOR) LDN occupies.

- **Pharmacokinetics (PK).** Naltrexone and its metabolite 6-beta-naltrexol are fitted to published plasma summary statistics. Two PK structures are carried through the analysis: a dose-dependent first pass (the adopted fit) and a linear model.
- **Target engagement.** Brain MOR occupancy, from in vitro binding constants, is tested against human PET occupancy and then calibrated on it. The brain access of 6-beta-naltrexol (`kpuu_BN`) is not known, so occupancy is computed over a grid of `kpuu_BN` values for both PK structures (10 structural scenarios). Each scenario is checked against a human study in which intravenous 6-beta-naltrexol had no central effect.
- **Efficacy hypotheses.** Four hypotheses are fitted to the early trials by Bayesian MCMC: H0, no drug effect beyond placebo; H1, MOR blockade with adaptation; H2, TLR4 inhibition at its measured potency; H3, OGF-OGFr axis modulation. Each is then scored on held-out randomized trials by expected log predictive density (elpd), likelihood ratios and model-recovery analyses.
- **Design and prospective predictions.** The analysis also proposes a dose-ordering trial design and PET/PK study designs, and makes predictions for two registered, ongoing trials. The predictions, with a fixed scoring rule, are deposited before either trial reports.

Every value in `data/` names its source and its location in that source (see `data/README.md`). Every number in the paper comes from a file in `output/results/`, `output/prospective/` or `run_archive/`.

## What is held out, and how

Training data (`data/training/`, `data/params/`, `data/priors/`) and test data (`data/test/`) are kept apart by a hash-based freeze manifest, `output/results/freeze_manifest.csv` (code in `R/freeze.R`). A stage records the SHA-256 of every file it depends on. A frozen stage cannot be frozen again, and a changed frozen file stops the pipeline.

| Stage | Frozen by | What it fixes | Before which test |
|---|---|---|---|
| A | script 02 | PK fit and the bottom-up (in vitro) binding inputs | the PET occupancy test (script 03) |
| A2, J | script 03 | the PET calibrations (A2: Kd scale on one study; J: Kd and koff scales on all PET rows; post hoc, labeled as such) | |
| S | script 03b | the calibrated binding and exposure of every structural scenario | the scenario passes |
| B | script 04 | the efficacy training data, the priors and the fitted posteriors | every efficacy test: the primary trials (FINAL, INNOVA), the extended trials, cytokines and QST |
| T | `read_test_data()` | each test file, pinned on its first read | every later read |

Test files are read only through `read_test_data()`, which refuses to read before the guarding stage is frozen and stops if a test file changed since its first read. The training scripts (01 to 05, and 03b, which reads only the PET rows, as 03 does) never read the trial test files. Paths in the manifest are relative to the model root, so a fresh clone validates the hashes on any machine.

The primary held-out test is the difference between LDN and placebo in FINAL at day 84 and INNOVA at day 90. The extended test (supplementary) adds de Paula 2023 and the Bested 2023 crossover, with Abou-Raya 2013 (abstract only) as a sensitivity. Analysis choices made after test results were seen are dated and labeled "added at review" in `CHANGELOG.md`.

## Install

The analysis was run with **R 4.5.1** on Windows 11 (x64). Install the packages from CRAN:

```r
install.packages(c("deSolve", "digest", "posterior", "loo", "sensitivity", "ggplot2", "patchwork", "testthat", "withr", "ggh4x"))
# priorsense: the archived release 1.2.0, so that no other package needs an upgrade
install.packages("https://cran.r-project.org/src/contrib/Archive/priorsense/priorsense_1.2.0.tar.gz", repos = NULL, type = "source")
```

`parallel` ships with R. The exact versions of a run are written by its last step (`scripts/99_session_info.R`) to `output/results/package_versions.csv`, with the full `sessionInfo()` in `output/results/sessionInfo.txt`. Those two files are the record. The versions installed when this README was written are listed below.

| Package | Version | Package | Version |
|---|---|---|---|
| deSolve | 1.42 | priorsense | 1.2.0 |
| digest | 0.6.39 | ggplot2 | 4.0.3 |
| posterior | 1.6.1 | patchwork | 1.3.2 |
| loo | 2.9.0 | parallel | 4.5.1 (base R) |
| sensitivity | 1.30.2 | testthat | 3.2.3 |

`withr` 3.0.2 is used by the tests only, and `ggh4x` 0.3.1 is a dependency of priorsense.

Run every command from the model root, the folder that holds `R/`, `scripts/` and `data/`. The unit tests took about 12-13 min on the authors' workstation:

```sh
Rscript -e "testthat::test_dir('tests/testthat', stop_on_failure = TRUE)"
```

## Full run

```sh
Rscript scripts/run_all.R
```

`run_all.R` runs every step in its own R process. Parallel steps use `parallel::detectCores() - 2` workers, at most 10. The passes are, in order:

1. **Primary pass**, in the root: scripts 01 to 09 with the adopted binding stage (J). Script 03b runs after 03 and recalibrates the 10 structural scenarios, 05b runs after 05, and 06b (the extended held-out test) runs after 06.
2. **Sensitivity passes** for binding stages A2 and A: scripts 04, 05, 06, 07 (summary mode) and 08, each in a work copy with its own freeze manifest. Results go to `output/results/sensitivity_stage_<S>/`.
3. **Scenario passes**, one per non-reference scenario: scripts 04, 05, 06 and 06b, with the scenario's PK fit and calibrated binding. The co-reference (linear PK, `kpuu_BN` = 0.1) also runs 07 (summary mode) and 08. Results go to `output/results/scenario_<id>/`.
4. **Training-crossover pass:** the reference scenario refitted with a crossover likelihood for the Younger 2013 trial. Results go to `output/results/sensitivity_training_crossover/`.
5. **Summaries:** `output/results/sensitivity_summary.csv` and `output/results/scenario_summary.csv`.
6. **Report steps**, in the root: scripts 13 (likelihood ratios, provenance, model recovery, dose-ordering design), 14 (PET/PK design, washout, onset), 15 (prior sensitivity), 16 (prospective predictions), then 10 (figures), 11 (tables) and 12 (derived quantities).
7. **Package record:** script 99 writes `package_versions.csv` and `sessionInfo.txt`.

Per-step logs are in `output/logs/`, and per-step wall-clock times are in `output/logs/run_timing.txt`.

Timings of the clean run (10 to 11 December 2026; Windows 11 workstation, R 4.5.1, 10 workers): 14 h 47 min of running time. The run stopped once, after 9 h 40 min, when the H1 chains of scenario `fpdose_k0.3` failed the convergence gate; it was resumed 12 min later with the chain-extension rule (CHANGELOG, 2026-12-10), which reran those chains at twice the length. The step times in `run_timing.txt` sum, by pass, to:

| Pass | Time | Longest steps |
|---|---|---|
| Primary | 6.9 h | 01 PK fit 2.2 h, 03 1.9 h, 03b 1.6 h, 07 51 min |
| Sensitivity, stages A2 and A | 37 min each | 07 (summary mode) 22 min |
| Scenarios: 7 of the 9 passes (all but the two below) | 18 to 28 min each | 04 15 to 23 min |
| Co-reference scenario `linear_k0.1` | 42 min | also runs 07 (summary mode) and 08 |
| Scenario `fpdose_k0.3` | 40 min, plus 28 min for the attempt that failed the gate | 04 36 min (chains extended once) |
| Training crossover | 35 min | 04 31 min |
| Report steps | 1.7 h | 14 81 min, 13 14 min |

Rows with the pass `fix1` record the regeneration of the summary and report outputs after the verification fixes, and the row with the pass `artwork` the figure rerun for the journal artwork format (CHANGELOG, 2026-12-11).

The driver refuses to start over an existing freeze manifest, pass output or timing file. Before a clean re-run, move the previous `output/results`, `output/figures` and `output/logs` to `../_archive/<name>_<YYYYMMDD_HHMMSS>/`. It also refuses to start if a listed step script is missing. Leave the environment variables `V5_03B_SMOKE` and `V5_TRAINING_MODEL` unset; the driver clears them, because they are for scratch smoke runs and the training-crossover pass only.

## Fast path: figures, tables and derived quantities

With the results of a full run in `output/results/`, the presentation steps alone take about 1 min:

```sh
Rscript scripts/10_figures.R
Rscript scripts/11_tables.R
Rscript scripts/12_derived_quantities.R
```

They read result files only, never a test-data file. Each stops and names any input it lacks. They read the committed CSV files and also the R binary files of the run: `pk_fit.rds`, `posterior_H0.rds` to `posterior_H3.rds`, `binding_params_*.rds`, `exposure_cache_*.rds` and the per-scenario `.rds` files. Script 10 also reads the full per-subject `virtual_trials.csv` (about 630 MB) for `fig6_virtual_trials`. git tracks the `.rds` files in the pass and scenario folders, but not the top-level `output/results/*.rds` files (about 5 MB) or `virtual_trials.csv`; the fixed-seed 1% sample `virtual_trials_sample.csv` is tracked. The top-level `.rds` files and `virtual_trials.csv` are deposited with this release on Zenodo (DOI T18-FILL). Copy them into `output/results/` to use the fast path without a full run.

## Map from outputs to the manuscript

Figures are in `output/figures/` as vector PDF (fonts embedded) and as PNG and LZW-compressed TIFF at 300 dpi. Tables are CSV files in `output/results/`. The numbers quoted in figure captions are computed into `output/results/figure_notes.csv`. The other quoted numbers that no earlier script writes are in `output/results/derived_quantities.csv`, each with its definition and source files. Figure and table numbers are those of the Neurotherapeutics submission (the graphical abstract is a separate upload).

### Figures

| File (`output/figures/`) | Role | What it shows |
|---|---|---|
| `graphical_abstract` | Graphical abstract | The analysis in one panel |
| `fig_ladder` | Main, Fig. 2 | Target-engagement ladder on a log10 nM axis: unbound plasma naltrexone and 6-beta-naltrexol at 4.5 mg (both PK structures), brain 6-beta-naltrexol across `kpuu_BN`, in vitro and calibrated in vivo affinities, the TLR4 IC50, and 10, 50 and 90% occupancy isolines |
| `fig_occupancy_scenarios` | Main, Fig. 3 | Calibrated dose-occupancy curves for both PK structures at the reference `kpuu_BN`, the range over the scenarios consistent with the human central-exclusion check, the PET single-dose points, and the steady-state peak-to-trough swing at 4.5 mg |
| `fig_heldout_lr` | Main, Fig. 4 | Held-out predictions against FINAL and INNOVA, with per-trial and total likelihood ratios |
| `fig_discriminability` | Main, Fig. 5 | Model recovery (how often each true class scores best, and likelihood-ratio distributions with the observed value) and the dose-ordering design |
| `fig_pet_design` | Supplementary, Fig. S9 | Predicted PET occupancy for the proposed single-dose and steady-state protocols, and how well a cohort mean tells the PK structures apart |
| `fig_washout` | Supplementary, Fig. S3 | Occupancy washout after stopping and onset after starting 1.5 and 4.5 mg |
| `fig_prior_posterior` | Supplementary, Fig. S7 | Prior and posterior marginals of every hypothesis, on the sampler's scale |
| `fig_prior_sensitivity` | Supplementary, Fig. S8 | Power-scaling prior sensitivity of the posteriors and of the held-out elpd |
| `fig_extended_heldout` | Supplementary, Fig. S6 | Extended held-out test: de Paula 2023, Bested 2023 and the Abou-Raya 2013 sensitivity |
| `fig2_pk_pet` | Supplementary, Fig. S1 | PK fit to every training row; PET dose-occupancy and time course under the bottom-up and calibrated binding stages |
| `fig5_cytokines` | Supplementary, Fig. S14 | Cytokine predictions against Parkitny 2017 |
| `fig6_virtual_trials` | Supplementary, Fig. S10 | Simulated LDN-minus-placebo differences at each held-out trial's design, against the observed differences |
| `fig8_power` | Supplementary, Fig. S11 | Assurance under H1 and H3 and the type I error check under H0 |
| `figS1_sobol` | Supplementary, Fig. S13 | Sobol sensitivity indices at days 14 and 84 |
| `fig1_schematic` | Main, Fig. 1 | Model structure and the training, calibration and held-out inputs |
| `fig3_training_fits` | Supplementary, Fig. S4 | Posterior-predicted training arms |
| `fig4_heldout` | Supplementary, Fig. S5 | Held-out differences: observed (95% CI), predictive and true-difference intervals on every scored day |
| `fig7_occupancy` | Supplementary, Fig. S2 | Steady-state occupancy against dose under the adopted binding stage, with its binding-only band |
| `figS2_power_sd_sensitivity` | Supplementary, Fig. S12 | Assurance under the primary and the SD-sensitivity calibrations |

### Tables

| File (`output/results/`) | Role | What it shows |
|---|---|---|
| `table_key_quantities.csv` | Main, Table 1 | At most 10 headline numbers, each traced to a source file and column |
| `table_scenarios.csv` | Main, Table 2 (in full: Table S5) | One row per structural scenario: occupancy, swing, binding band, KOR and DOR occupancy, the central-exclusion check, calibrated binding, PET fit, held-out elpd and likelihood ratios |
| `table_lr_provenance.csv` | Main, Table 3 | Every analysis variant with its likelihood ratios and its label: pre-specified, post hoc (with the reason) or added at review |
| `table_extended.csv` | Supplementary, Table S10 | The extended held-out tests |
| `table1_module_screen.csv` | Supplementary, Table S1 | The candidate mechanisms screened for the model, with the reason for each decision |
| `table2_parameters.csv`, `table2_footnotes.csv` | Supplementary, Table S2 | PK, binding and posterior parameters, labeled by how each was obtained |
| `table3_heldout.csv`, `test_elpd_contrasts.csv` | Supplementary, Table S8 | PET test, held-out trials, elpd with Monte Carlo SE, contrasts, per-trial lpd, responders, cytokines and QST |
| `table4_virtual.csv` | Supplementary, Table S15 | Virtual-trial summary, responder medians against observed values, posterior predictive p-values and assurance |
| `tableS_*.csv` | Supplementary, Tables S3 (PK structure), S4 (occupancy sensitivity), S7 (identifiability), S16 (doubled variability), S17 (SD sensitivity), S18 (responder calibrations), S19 (Bruun check) and S20 (Sobol) | Virtual trials with doubled between-subject variability, occupancy sensitivity, identifiability, SD sensitivity, responder calibrations, PK structure comparison, the Bruun check and Sobol indices |

### Result files behind the text

| Files (`output/results/`) | Written by | Content |
|---|---|---|
| `scenario_grid.csv`, `scenario_pet_fit.csv`, `scenario_occupancy.csv`, `scenario_occupancy_band.csv`, `scenario_central_exclusion.csv`, `scenario_dor_kor.csv`, `scenario_headline.csv` | 03b | The 10 structural scenarios: PET fit, steady-state occupancy and swing, the binding-only band at 4.5 mg, the central-exclusion check, DOR and KOR occupancy, and the headline occupancy range |
| `test_predictions.csv`, `test_elpd.csv`, `test_elpd_contrasts.csv` | 06 | The primary held-out test |
| `test_extended_predictions.csv`, `test_extended_elpd.csv` | 06b | The extended held-out test |
| `heldout_likelihood_ratios.csv`, `heldout_weights.csv`, `model_recovery_confusion.csv`, `model_recovery_lr.csv`, `model_recovery_tail.csv`, `provenance_table.csv`, `dose_ordering_design.csv`, `h1_peak_dose.csv` | 13 | Likelihood ratios and pseudo-BMA weights, model recovery (a post hoc design analysis), the provenance of every analysis variant, the dose-ordering design and H1's peak dose |
| `pet_design.csv`, `pet_design_classification.csv`, `occupancy_washout.csv`, `occupancy_onset.csv` | 14 | PET/PK study design, washout and onset |
| `prior_sensitivity.csv`, `prior_sensitivity_elpd.csv`, `prior_posterior_marginals.csv` | 15 | Prior sensitivity |
| `sensitivity_summary.csv`, `scenario_summary.csv`; folders `sensitivity_stage_A2/`, `sensitivity_stage_A/`, `scenario_<id>/`, `sensitivity_training_crossover/` | run_all.R | The sensitivity, scenario and training-crossover passes, one folder each, with a README |
| `derived_quantities.csv`, `figure_notes.csv` | 12, 10 | Numbers quoted in the text and in figure captions |
| `freeze_manifest.csv` | 02, 03, 03b, 04, `read_test_data()` | The freeze manifest |
| `package_versions.csv`, `sessionInfo.txt` | 99 | The package record |

### Prospective predictions (`output/prospective/`)

Script 16 writes the deposit bundle for two registered, ongoing trials. The bundle has its own `README.md` with the designs, estimands, signs, the scoring rule and provenance (code commit and input hashes).

- ACTRN12623000172606 (University of Queensland), a fibromyalgia crossover. `uq_predictions.csv` holds the predictive distribution of each estimand per scenario, class and number per sequence, and `uq_predictive_draws.csv` holds the draws behind it.
- NCT07285473 (University of Alabama at Birmingham), a trial in myalgic encephalomyelitis/chronic fatigue syndrome with a fatigue endpoint. `uab_ordering.csv` holds the predicted dose ordering. It is descriptive and is not scored.
- The bundle also holds `inputs_sha256.csv` and `sessionInfo.txt`.

## Archives

The provenance table (script 13) and the paper also quote earlier analyses. They are kept read-only in `run_archive/`, which the code finds at `<root>/run_archive` (public repository) or `<root>/../run_archive` (local layout):

- `clean_run_2026-10-08_preR4_verified/`: the pre-specified configuration (high-dose-only PK, bottom-up binding stage A, full brain access of 6-beta-naltrexol) in `results/sensitivity_stage_A/`, and the high-dose-only PK under stage J in `results/`.
- `linear_bested_pk_sensitivity_2026-10-08/`: linear PK refitted with the low-dose data, stage J, full brain access of 6-beta-naltrexol.
- `r4_primary_run_2026-10-08/` (added with the clean run): the earlier primary analysis (dose-dependent first pass, full brain access of 6-beta-naltrexol), binding stages A and A2. It holds a copy of that run's CSV and text result files only.

Each archive folder has an `ARCHIVE_NOTE.txt`. R binary caches (`*.rds`) and the per-subject `virtual_trials.csv` are omitted from the archives; the code regenerates them.

The release is archived on Zenodo, and so is the prospective-prediction bundle:

- Code, data and outputs (this release): DOI T18-FILL
- Prospective-prediction bundle (`output/prospective/`): DOI T18-FILL

## Licenses

- **Code** (`R/`, `scripts/`, `tests/`): MIT License, see `LICENSE`.
- **Curated data, outputs and documentation** (`data/`, `output/`, `run_archive/`, the Markdown files): Creative Commons Attribution 4.0 International (CC BY 4.0), see `LICENSE-data`. The curated values are summary statistics from published studies. Cite those studies as well; the license grants no right in the publications themselves.

## How to cite

Cite the release with the metadata in `CITATION.cff`, which GitHub shows as "Cite this repository":

> Subham Sarkar, Abhishek Anil, Archana A S, Debasish Hota, Anand Srinivasan. Quantitative systems pharmacology analysis of low-dose naltrexone in fibromyalgia: code, curated data and results. Version 2.0.0. Zenodo. DOI T18-FILL.

Please also cite the article that describes the analysis: T18-FILL.

## Repository layout

- `R/`: model and analysis code (PK, binding, disease dynamics, MCMC, prediction, evidence, reporting), one file per module
- `scripts/`: the numbered pipeline steps (01 to 16, with 03b, 05b and 06b), 99 (package record) and `run_all.R`
- `data/`: curated training, parameter, prior, test and prospective-design datasets, with `data/README.md`
- `tests/testthat/`: unit tests for every module
- `output/`: results, figures, logs and the prospective-prediction bundle
- `CHANGELOG.md`: dated record of every analysis change, including those labeled "added at review"
