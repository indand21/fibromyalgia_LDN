# Scenario pass: linear_k0.1

Written by scripts/run_all.R on 2026-12-10 18:45.
Scenario: linear_k0.1 (PK structure linear, kpuu_BN 0.1).
Scripts run, in a work copy of R/, scripts/ and data/: 04_fit_hypotheses.R, 05_calibrate_variability.R, 06_test_trials.R, 06b_test_extended.R, 07_virtual_trials.R, 08_test_cytokines.R.
Inputs (file in the work copy's output/results <- source):
- exposure_cache_J.rds <- output/results/scenarios/linear_k0.1/exposure_cache_J.rds
- binding_params_J.rds <- output/results/scenarios/linear_k0.1/binding_params_J.rds
- pet_metrics.csv <- output/results/scenarios/linear_k0.1/pet_metrics.csv
- pk_fit.rds <- output/results/pk_fit_linear.rds
- binding_stage.txt <- output/results/scenarios/linear_k0.1/binding_stage.txt (content: J).
Environment for 07_virtual_trials.R only: V5_SCRIPT07_MODE=summary.
Beyond the standard scenario steps this pass also ran 07_virtual_trials.R, 08_test_cytokines.R (the co-reference scenario).
The work copy's own freeze manifest is kept here as freeze_manifest_sensitivity_pass.csv; the primary manifest was never touched.
Not kept: virtual_trials.csv (full), and the inputs identical to their sources (exposure_cache_J.rds, pet_metrics.csv, pk_fit.rds).
