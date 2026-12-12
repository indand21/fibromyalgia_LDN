# Training-crossover pass (reference scenario, crossover training likelihood)

Written by scripts/run_all.R on 2026-12-10 23:19.
Scenario: fpdose_k0.1 (PK structure fp_dose, kpuu_BN 0.1).
Scripts run, in a work copy of R/, scripts/ and data/: 04_fit_hypotheses.R, 05_calibrate_variability.R, 06_test_trials.R, 06b_test_extended.R.
Inputs (file in the work copy's output/results <- source):
- exposure_cache_J.rds <- output/results/exposure_cache_J.rds
- binding_params_J.rds <- output/results/binding_params_J.rds
- pet_metrics.csv <- output/results/pet_metrics.csv
- pk_fit.rds <- output/results/pk_fit.rds
- binding_stage.txt set to J.
Environment applied to every step: V5_TRAINING_MODEL=crossover.
V5_TRAINING_MODEL=crossover selects the crossover training likelihood.
The work copy's own freeze manifest is kept here as freeze_manifest_sensitivity_pass.csv; the primary manifest was never touched.
Not kept: virtual_trials.csv (full), and the inputs identical to their sources (exposure_cache_J.rds, pet_metrics.csv, pk_fit.rds).
