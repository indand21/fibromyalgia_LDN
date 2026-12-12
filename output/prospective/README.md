# Prospective predictions for ACTRN12623000172606 (UQ) and NCT07285473 (UAB)

Written by scripts/16_prospective_predictions.R on 2026-12-11 01:32 (R5 design D12).

**The authors have no access to unblinded data from either trial.**

## Designs and assumptions

### UQ: ACTRN12623000172606 (fibromyalgia; registry record retrieved 2026-11-05)
- **Design** (`data/prospective/uq_actrn12623000172606.csv`, curated from the ANZCTR record): a double-blind, two-sequence crossover over 12 weeks without washout. LDN period: 1.5 mg daily for 7 days, then 3 mg daily for 7 days, then 4.5 mg daily for 42 days. Placebo period: 28 days, placed first or last. Pain: average pain over the last 7 days (0-10) at weeks 0, 6, 12; week 12 is the primary time point; target n 90.
- **Sequences as simulated** (day 0 = the first capsule; schedule = start day:mg): `ldn_first` `0:1.5;7:3;14:4.5;56:0` and `ldn_last` `0:0;28:1.5;35:3;42:4.5`. The sequence labels are ours: the registry does not say which group takes placebo first.
- **Visits.** The week-k assessment is the mean of the 7 daily pain values ending on day 7k (week 6: days 36-42; week 12: days 78-84), where the simulator's day d is the pain state after d days of capsules; the week-0 assessment is the pre-dose baseline. Each assessment adds N(0, sd_res^2 / 7) measurement noise.
- **Baseline:** mean 6.896 (0-10), the baseline mean of the dose-ordering design of script 13 (design_baseline(): the n-weighted mean of the FINAL and INNOVA arms' baselines); SD 1.534, the pooled within-arm SD of the same arms' baseline SDs (design_baseline_sd(), added for this prediction; script 13 uses no SD). Both from the primary held-out rows of data/test/trials_test.csv (FINAL day 84, INNOVA day 90). Bounds [0, 10]: the physical 0-10 range (DEFAULT_BASE_BOUNDS): data/params/baseline_bounds.csv has no row for uq_fibromyalgia_crossover. The parent normal is moment-matched so that the truncated distribution has this mean and SD.
- **Per posterior draw** (1000 draws per class, evenly spaced over the training posterior's rows, as predict_trial() thins them): a new-trial placebo ceiling pmax = inv_logit(mu_p + N(0, tau^2)), as in predict_trial(); one trial-level model-structure residual (z sigma_rel), shared by both sequences and added to the relative pain of every post-baseline assessment, as predict_trial() adds it to every arm; 45 or 30 participants per sequence, each with one baseline, placebo ceiling and Emax that persist across both periods, with the class's omega_p, omega_e and sd_res (omegas.csv of the scenario's pass); exposure from one continuous PK and binding simulation of each sequence's schedule (time_resolved_profiles(), computed once per sequence and scenario). Random numbers: one L'Ecuyer stream per draw (task_seeds(1717)), the same for every class, scenario and n.
- **Posteriors:** the training posteriors of each scenario's pass, the posteriors scored on the held-out trials, not reweighted by the held-out results; this trial is scored on the same footing as FINAL and INNOVA.

### UAB: NCT07285473 (ME/CFS; registry record retrieved 2026-11-05)
- **UAB is a trial in myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS) with a fatigue endpoint** (PROMIS Fatigue Short Form 7a, weekly surveys; time frame 10 months). This deposit makes a mechanism-level dose-ordering prediction from a fibromyalgia pain model: it predicts only the ORDER of the drug effect across the registered doses (1.5, 3, 4.5, 6 mg), not its size on a fatigue scale.
- The dose order and the time at each dose are not registered (`data/prospective/uab_nct07285473.csv`), so each dose is predicted at steady state: once-daily dosing on the dose's steady-state exposure profile (the scenario's exposure cache) from day 0, with the effect read at day 84, the primary held-out endpoint day.
- **Effect** = the drug-only effect 1 - S(day), without the placebo term. In the model pain = baseline x S x (1 - placebo response), so the ordering of the doses depends neither on the baseline nor on the placebo response: the prediction is endpoint-agnostic within the proportional model, which is what carries it from pain to fatigue (an assumption).
- **The probabilities refer to the TRUE, noise-free ordering** of the drug-only effect at steady state, over the posterior draws; they are not probabilities of the ordering the trial will observe.
- **Descriptive, formally UNSCORED.** The UAB ordering is deposited as a description of what each class implies and is not scored: the trial has a single group, so every dose comparison is within patients over time; the dose order is not registered, so dose is confounded with time; and its endpoint is fatigue, which this pain model does not predict.
- **Categories** (`uab_ordering.csv`), per posterior draw, with differences within 1e-10 counted as equal:
  - `p_nonincreasing`: the effect never rises from one dose to the next higher dose. It INCLUDES flat profiles.
  - `p_increasing`: the effect rises at every step.
  - `p_peak_at_1.5`: 1.5 mg has a strictly larger effect than every other dose (such a profile counts in `p_nonincreasing` or in `p_other`).
  - `p_flat`: all doses have the same effect (part of `p_nonincreasing`).
  - `p_other` = 1 - `p_nonincreasing` - `p_increasing`: any other profile, e.g. a peak at 3 mg.
  - Design D12's predictions: H1 non-increasing from 1.5 mg upward; H3 increasing; null flat.

### Estimands and signs (UQ)

| estimand | role in the scoring rule | definition |
|---|---|---|
| `wk12_between_seq` | primary | unadjusted difference in week-12 mean pain, LDN-last sequence minus LDN-first sequence; at week 12 LDN-last has had 6 weeks of 4.5 mg after its titration and LDN-first 4 weeks of placebo after 8 weeks of LDN; negative = less pain in the LDN-last sequence |
| `wk12_change_between_seq` | primary_if_level_difference_unreported | unadjusted difference in the mean change in pain from week 0 to week 12, LDN-last minus LDN-first (= wk12_change_ldn_last - wk12_change_ldn_first of the same simulated trial) |
| `wk6_between_seq` | secondary | unadjusted difference in week-6 mean pain, LDN-last minus LDN-first; at week 6 LDN-first has had 4 weeks of 4.5 mg after its titration and LDN-last 4 weeks of placebo and the 2-week titration; positive = less pain in the LDN-first sequence |
| `wk6_change_between_seq` | secondary | unadjusted difference in the mean change in pain from week 0 to week 6, LDN-last minus LDN-first (= wk6_change_ldn_last - wk6_change_ldn_first of the same simulated trial) |
| `wk6_change_ldn_first` | secondary | LDN-first sequence: mean change in pain from week 0 to week 6 (negative = improvement) |
| `wk6_change_ldn_last` | secondary | LDN-last sequence: mean change in pain from week 0 to week 6 (negative = improvement) |
| `wk12_change_ldn_first` | secondary | LDN-first sequence: mean change in pain from week 0 to week 12 (negative = improvement) |
| `wk12_change_ldn_last` | secondary | LDN-last sequence: mean change in pain from week 0 to week 12 (negative = improvement) |

- Between-sequence differences are LDN-last minus LDN-first, fixed by the sequence labels. Changes from baseline are week-k minus week-0 pain. All estimands of one simulated trial come from the same participants.
- **Columns of `uq_predictions.csv`** (one row per scenario, class, estimand and `n_per_seq`):
  - `pred_mean`, `pred_sd`: mean and SD of the posterior predictive distribution of the OBSERVED estimand in a trial with `n_per_seq` participants per sequence (model draws plus that trial's sampling noise). The scoring rule uses them.
  - `pred_q05`, `pred_q25`, `pred_q50`, `pred_q75`, `pred_q95`: quantiles of the same predictive distribution.
  - `pred_skewness`, `pred_excess_kurtosis`: its moment skewness (m3 / m2^(3/2)) and excess kurtosis (m4 / m2^2 - 3), both 0 for a normal: how far the normal density of the scoring rule holds.
  - `estimand_role`: primary, primary_if_level_difference_unreported or secondary (see the scoring rule).
  - No interval for the TRUE value of an estimand is deposited: every pred_ column describes the OBSERVED estimand, so the paired true_/pred_ intervals of this project's held-out test files have no counterpart here.
- `uq_predictive_draws.csv` holds the draws behind these summaries, as supporting data; the scoring rule does not use them.
- Under H1 the drug term is Emax x adaptation x (free receptor fraction)^gamma. After LDN stops, occupancy falls through the partial range while the adaptation decays at its own rate, so H1 can predict LESS pain in the weeks after stopping than on 4.5 mg (high occupancy, few free receptors): a positive week-12 difference. How large depends on the adaptation rate; the class rows of `uq_predictions.csv` give the predicted distribution.

### Classes and scenarios

- **Classes:** null (H0), H1 (MOR blockade with adaptation) and H3 (opioid growth factor receptor). H2 (TLR4 at its measured potency) predicts what H0 predicts and is merged into the null class, so it is not predicted separately.
- **Scenarios** (`output/results/scenario_grid.csv`; paths relative to the model root):

| scenario | role | PK structure | kpuu_BN | posteriors and omegas | exposure cache | binding parameters | PK fit |
|---|---|---|---|---|---|---|---|
| fpdose_k0.1 | reference | fp_dose | 0.1 | `output/results` | `output/results/exposure_cache_J.rds` | `output/results/binding_params_J.rds` | `output/results/pk_fit.rds` |
| linear_k0.1 | co-reference | linear | 0.1 | `output/results/scenario_linear_k0.1` | `output/results/scenarios/linear_k0.1/exposure_cache_J.rds` | `output/results/scenarios/linear_k0.1/binding_params_J.rds` | `output/results/pk_fit_linear.rds` |

## Predictions at a glance (UQ: 45 participants per sequence; pred_q50 [pred_q05, pred_q95], pred_sd and pred_skewness of the predictive distribution of the observed estimand)

| scenario (role) | class | `wk12_between_seq` | `wk12_change_between_seq` | `wk6_between_seq` |
| --- | --- | --- | --- | --- |
| fpdose_k0.1 (reference) | null | 0.01 [-0.70, 0.76]; SD 0.45; skew 0.04 | 0.01 [-0.57, 0.65]; SD 0.38; skew 0.13 | 0.02 [-0.69, 0.77]; SD 0.44; skew 0.05 |
| fpdose_k0.1 (reference) | H1 | 0.34 [-0.58, 1.37]; SD 0.59; skew 0.13 | 0.32 [-0.51, 1.33]; SD 0.57; skew 0.22 | 0.24 [-0.58, 1.04]; SD 0.49; skew -0.12 |
| fpdose_k0.1 (reference) | H3 | -0.46 [-1.39, 0.50]; SD 0.59; skew -0.01 | -0.45 [-1.36, 0.40]; SD 0.54; skew -0.06 | 0.32 [-0.48, 1.14]; SD 0.51; skew -0.02 |
| linear_k0.1 (co-reference) | null | 0.01 [-0.70, 0.76]; SD 0.45; skew 0.04 | 0.01 [-0.57, 0.65]; SD 0.38; skew 0.13 | 0.02 [-0.69, 0.77]; SD 0.44; skew 0.05 |
| linear_k0.1 (co-reference) | H1 | 0.18 [-0.81, 1.18]; SD 0.63; skew 0.06 | 0.18 [-0.75, 1.17]; SD 0.59; skew 0.10 | 0.28 [-0.58, 1.05]; SD 0.49; skew -0.18 |
| linear_k0.1 (co-reference) | H3 | -0.45 [-1.44, 0.46]; SD 0.59; skew -0.03 | -0.46 [-1.38, 0.39]; SD 0.55; skew -0.10 | 0.29 [-0.54, 1.08]; SD 0.49; skew -0.24 |

UAB ordering (posterior probabilities of the true ordering; descriptive, unscored):

| scenario (role) | class | P(non-increasing) | P(increasing) | P(peak at 1.5 mg) | P(flat) | P(other) |
| --- | --- | --- | --- | --- | --- | --- |
| fpdose_k0.1 (reference) | null | 1.000 | 0.000 | 0.000 | 1.000 | 0.000 |
| fpdose_k0.1 (reference) | H1 | 0.948 | 0.000 | 0.948 | 0.000 | 0.052 |
| fpdose_k0.1 (reference) | H3 | 0.000 | 1.000 | 0.000 | 0.000 | 0.000 |
| linear_k0.1 (co-reference) | null | 1.000 | 0.000 | 0.000 | 1.000 | 0.000 |
| linear_k0.1 (co-reference) | H1 | 0.964 | 0.000 | 0.964 | 0.000 | 0.036 |
| linear_k0.1 (co-reference) | H3 | 0.000 | 1.000 | 0.000 | 0.000 | 0.000 |

All numbers, every estimand and both n per sequence: `uq_predictions.csv` and `uab_ordering.csv`.

## Scoring rule (fixed in this deposit, before either trial reports)

The rule scores the UQ trial (ACTRN12623000172606) only. The UAB ordering is deposited as descriptive and is formally unscored (see the UAB section). `uq_score()` in `R/prospective.R` at the commit below implements this rule.

1. **Mapping.** Map the trial's two allocation groups onto `ldn_first` (LDN, then placebo) and `ldn_last` (placebo, then LDN) by the order in which each group received LDN. Express each reported between-group difference as LDN-last minus LDN-first and each change from baseline as week-k minus week-0 pain, on the 0-10 scale of the registered item.
2. **Primary estimand.** `wk12_between_seq`: the unadjusted difference in week-12 mean pain, LDN-last minus LDN-first, which matches the registered analysis (between-group differences in measurements, Student t-test). If the trial reports only the unadjusted difference in CHANGE from baseline at week 12, score `wk12_change_between_seq` (LDN-last change minus LDN-first change, deposited per draw from the same simulated trials) instead. Covariate-adjusted estimates (e.g. adjusted for baseline) are not scored. Precedence: the unadjusted level difference; else the unadjusted change difference; else the primary is unscored. `wk12_change_between_seq` is scored only in this fallback role.
3. **Secondary estimands:** `wk6_between_seq`, `wk6_change_between_seq`, `wk6_change_ldn_first`, `wk6_change_ldn_last`, `wk12_change_ldn_first`, `wk12_change_ldn_last`. Each reported one is scored and reported on its own; secondary scores are never combined with each other or with the primary, because all estimands come from the same participants and are correlated.
4. **n.** For each estimand, n = the mean number of participants analyzed per sequence FOR THAT ESTIMAND, matched to the nearest deposited `n_per_seq` (30 or 45; a tie goes to 45).
5. **Density.** With y the reported value and `pred_mean`, `pred_sd` from `uq_predictions.csv` for that class, scenario, estimand and n: lpd = log N(y; pred_mean, pred_sd) = -log(pred_sd) - log(2 pi) / 2 - (y - pred_mean)^2 / (2 pred_sd^2). In R: `lpd <- dnorm(y, pred_mean, pred_sd, log = TRUE)`. `pred_skewness` and `pred_excess_kurtosis` show how far this normal approximation holds; the draws in `uq_predictive_draws.csv` are supporting data only.
6. **Primary likelihood ratios.** For classes a and b (null, H1, H3), LR(a:b) = exp(lpd_a - lpd_b), computed per scenario (reference and co-reference separately) from the PRIMARY estimand alone; above 1 favors class a.
7. **Unreported estimands.** An unreported estimand is unscored. If neither unadjusted primary difference is reported, no primary likelihood ratio is computed and the trial is recorded as unscored on its primary; secondary scores are then still reported one by one, and they never stand in for the primary.
8. **Classes.** null = H0; H2 (TLR4 at its measured potency) predicts what H0 predicts and is merged into the null class.

## Provenance

- Code commit: `1d69170180bf455dc4d9d523502f2670d71d2650` (git rev-parse HEAD of the model repository when this bundle was written).
- Input files and their SHA-256: `inputs_sha256.csv` (paths relative to the model root). Test data are not re-read: their hash is the pin the freeze manifest recorded when the pipeline first read them (column `hash_source`).
- R session: `sessionInfo.txt`.

## Files

- `README.md`: this protocol: designs, assumptions, estimands and signs, the scoring rule and provenance.
- `uq_predictions.csv`: UQ: per scenario, class, estimand and n per sequence, the posterior predictive distribution of the OBSERVED estimand (pred_mean, pred_sd, pred_q05-pred_q95, pred_skewness, pred_excess_kurtosis).
- `uq_predictive_draws.csv`: UQ: the predictive draws behind those summaries (one row per scenario, class, n per sequence and draw); supporting data, not used by the scoring rule.
- `uab_ordering.csv`: UAB: per scenario and class, the posterior probabilities of each category of the true ordering (descriptive, unscored).
- `inputs_sha256.csv`: every input file read, relative to the model root, with its SHA-256 and where the hash comes from.
- `sessionInfo.txt`: the R session that wrote the bundle.
