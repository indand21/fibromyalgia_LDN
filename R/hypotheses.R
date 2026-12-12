HYP_PARS <- list(H0 = character(0), H1 = c("logit_Emax", "log_kA", "log_gamma"),
                 H2 = "logit_Emax", H3 = c("logit_Emax", "log10_Kd_OGFr"))

init_par <- function(hyp, trials) {
  p <- c(mu_p = logit(0.12), log_tau = log(0.3), log_kpbo = log(0.1), log_kout = log(0.1),
         log_sigma_rel = log(0.03),
         stats::setNames(rep(0, length(trials)), paste0("eta_", trials)))
  extra <- c(logit_Emax = logit(0.2), log_kA = log(0.1), log_gamma = 0, log10_Kd_OGFr = 0)
  c(p, extra[HYP_PARS[[hyp]]])
}

theta_from <- function(par, hyp, fixed) {
  th <- list(kpbo = exp(par[["log_kpbo"]]), kout = exp(par[["log_kout"]]),
             IC50_TLR4 = fixed$IC50_TLR4, Kd_OGFr = fixed$Kd_OGFr)
  if (hyp != "H0") th$Emax <- inv_logit(par[["logit_Emax"]])
  if (hyp == "H1") { th$kA <- exp(par[["log_kA"]]); th$gamma <- exp(par[["log_gamma"]]) }
  if (hyp == "H3" && (is.null(fixed$Kd_OGFr) || is.na(fixed$Kd_OGFr))) th$Kd_OGFr <- 10^par[["log10_Kd_OGFr"]]
  th
}

pmax_trial <- function(par, trial) inv_logit(par[["mu_p"]] + par[[paste0("eta_", trial)]])

# Scale conversion for a prior that a curated file records on the NATURAL scale but the sampler needs on the LOG
# scale (review C2). Byon 2010 Table III reports the placebo onset rate as kpbo = 0.106 /day with a standard
# ERROR of 0.00833 /day; log_prior() needs the SD of log(kpbo), which by the delta method is sd/value =
# 0.00833/0.106 = 0.0786, about 9.4x wider than the per-day number. The CSV stays the source of record (a per-day
# value with its per-day SE); the conversion happens here, at use. The `scale` column decides and is mandatory:
# a `per_day` row is always converted, a row already on the log scale is used as it stands.
PRIOR_LOG_SCALES <- c("log", "log_per_day")
PRIOR_NATURAL_SCALES <- "per_day"
log_scale_prior <- function(priors, nm) {
  i <- which(priors$parameter == nm)
  if (length(i) != 1L) stop("priors need exactly one '", nm, "' row (found ", length(i), ")")
  v <- priors$value[i]; s <- priors$sd[i]
  if (!is.finite(v) || !is.finite(s)) stop(nm, ": prior needs a finite value and a finite sd")
  if (!"scale" %in% names(priors))
    stop(nm, ": priors have no `scale` column, so a natural-scale standard error cannot be told apart from a log-scale SD")
  sc <- priors$scale[i]
  sc <- if (is.na(sc)) "" else trimws(as.character(sc))
  if (!nzchar(sc))
    stop(nm, ": prior row has a blank `scale`; cannot tell a natural-scale standard error from a log-scale SD")
  if (sc %in% PRIOR_LOG_SCALES) return(list(mean = v, sd = s, converted = FALSE, scale = sc))
  if (!sc %in% PRIOR_NATURAL_SCALES)
    stop(nm, ": unsupported prior scale '", sc, "' (expected one of ",
         paste(c(PRIOR_NATURAL_SCALES, PRIOR_LOG_SCALES), collapse = ", "), ")")
  if (v <= 0) stop(nm, ": a ", sc, " prior value must be positive to convert to the log scale (found ", v, ")")
  list(mean = log(v), sd = s / v, converted = TRUE, scale = sc)
}

# ---- The priors: ONE specification (R5 D7, ruling R24) ----
# Every prior term on the sampler's scale, in the order log_prior() adds them up. log_prior() evaluates this specification
# (the MCMC target of script 04), log_prior_terms() splits it by term (script 15's power-scaling groups) and sample_prior()
# draws from it, so the density the sampler targets and the prior draws shown next to the posteriors cannot drift apart.
# mu_p carries the meta-analytic pooled placebo mean with its SE (a prior LOCATION, legitimately tight); between-trial
# heterogeneity is carried by tau, and a trial's ceiling is inv_logit(mu_p + eta_trial) with eta ~ N(0, tau) and
# tau ~ half-normal(0.5) (review I9; controller ruling 2026-10-01). log_kpbo's per-day SE is converted to a log-scale SD
# by log_scale_prior() (review C2). Families:
#   normal         x ~ N(mean, sd)
#   half_normal    exp(x) ~ half-normal(sd): the half-normal log density of exp(x) plus the Jacobian x   [log_tau, log_sigma_rel]
#   hierarchical   eta_t ~ N(0, exp(<scale>)) for every training trial t, <scale> = log_tau; ONE term summed over t   [eta]
#   uniform_logit  inv_logit(x) ~ U(0, 1): log plogis(x) + log plogis(-x), the logistic density (stable)   [logit_Emax]
prior_spec <- function(priors) {
  need <- c("pbo_rel_mean", "pbo_logit_sd", "kpbo_per_day")
  miss <- setdiff(need, priors$parameter)
  if (length(miss)) stop("priors missing required parameter(s): ", paste(miss, collapse = ", "))
  pv <- function(nm) { v <- priors$value[priors$parameter == nm]
    if (length(v) != 1 || !is.finite(v)) stop("priors need exactly one finite '", nm, "' value (found ", length(v), ")")
    v }
  kp <- log_scale_prior(priors, "kpbo_per_day")
  list(mu_p          = list(family = "normal", mean = logit(pv("pbo_rel_mean")), sd = pv("pbo_logit_sd")),
       log_tau       = list(family = "half_normal", sd = 0.5),
       eta           = list(family = "hierarchical", scale = "log_tau"),
       log_kpbo      = list(family = "normal", mean = kp$mean, sd = kp$sd),
       log_kout      = list(family = "normal", mean = log(0.1), sd = 1),
       log_sigma_rel = list(family = "half_normal", sd = 0.05),
       logit_Emax    = list(family = "uniform_logit"),
       log_kA        = list(family = "normal", mean = log(0.1), sd = 1),
       log_gamma     = list(family = "normal", mean = 0, sd = 0.5),
       log10_Kd_OGFr = list(family = "normal", mean = 0, sd = 2))
}

# The prior terms of a hypothesis, in prior_spec() order: the placebo and disease terms always, Emax for every drug hypothesis,
# kA and gamma for H1, and Kd_OGFr whenever it is a free parameter (H3 without a curated Kd).
prior_terms_of <- function(hyp, par_names) {
  t <- c("mu_p", "log_tau", "eta", "log_kpbo", "log_kout", "log_sigma_rel")
  if (hyp != "H0") t <- c(t, "logit_Emax")
  if (hyp == "H1") t <- c(t, "log_kA", "log_gamma")
  if ("log10_Kd_OGFr" %in% par_names) t <- c(t, "log10_Kd_OGFr")
  t
}

# The addends of the log prior, each named by its term, in the order and with the operands of the R4 log_prior(): a
# half-normal term is its density and its Jacobian, Emax's term is its two log-logistic parts, eta is one sum over trials.
log_prior_addends <- function(par, hyp, priors, trials) {
  s <- prior_spec(priors)
  one <- function(k) { p <- s[[k]]
    switch(p$family,
      normal = stats::dnorm(par[[k]], p$mean, p$sd, log = TRUE),
      half_normal = c(stats::dnorm(exp(par[[k]]), 0, p$sd, log = TRUE), par[[k]]),
      hierarchical = sum(stats::dnorm(par[paste0("eta_", trials)], 0, exp(par[[p$scale]]), log = TRUE)),
      uniform_logit = c(stats::plogis(par[[k]], log.p = TRUE), stats::plogis(-par[[k]], log.p = TRUE)),
      stop("prior_spec: unknown prior family '", p$family, "' for ", k)) }
  terms <- prior_terms_of(hyp, names(par))
  a <- lapply(terms, one)
  stats::setNames(unlist(a), rep(terms, lengths(a)))
}

# The left-to-right sum of the addends: the R4 arithmetic, so its values are bit-identical to the R4 function.
log_prior <- function(par, hyp, priors, trials) Reduce(`+`, log_prior_addends(par, hyp, priors, trials))

# One value per prior term (named by term, prior_spec() order); they add up to log_prior().
log_prior_terms <- function(par, hyp, priors, trials) {
  a <- log_prior_addends(par, hyp, priors, trials)
  vapply(split(unname(a), factor(names(a), levels = unique(names(a)))), function(x) Reduce(`+`, x), 0)
}

# n independent draws from the prior (prior_spec()) of the parameters par_names, columns in that order, with their own
# Mersenne-Twister stream from `seed` (with_mt_seed). par_names must hold exactly the free parameters the prior covers.
sample_prior <- function(n, hyp, priors, trials, par_names = names(init_par(hyp, trials)), seed) {
  s <- prior_spec(priors); terms <- prior_terms_of(hyp, par_names)
  covered <- c(setdiff(terms, "eta"), paste0("eta_", trials))
  if (length(bad <- setdiff(par_names, covered)))
    stop("sample_prior: no prior is specified for parameter(s) ", paste(bad, collapse = ", "), " under ", hyp, call. = FALSE)
  if (length(bad <- setdiff(covered, par_names)))
    stop("sample_prior: parameter(s) ", paste(bad, collapse = ", "), " of the ", hyp, " prior are missing from par_names", call. = FALSE)
  d <- with_mt_seed(seed, {
    out <- list()
    for (k in terms) { p <- s[[k]]
      switch(p$family,
        normal = { out[[k]] <- stats::rnorm(n, p$mean, p$sd) },
        half_normal = { out[[k]] <- log(abs(stats::rnorm(n, 0, p$sd))) },
        hierarchical = { if (is.null(out[[p$scale]])) stop("sample_prior: the scale ", p$scale, " of ", k, " must be drawn before it")
                         for (e in paste0("eta_", trials)) out[[e]] <- stats::rnorm(n, 0, exp(out[[p$scale]])) },
        uniform_logit = { out[[k]] <- logit(stats::runif(n)) },
        stop("prior_spec: unknown prior family '", p$family, "' for ", k)) }
    out })
  m <- do.call(cbind, d[par_names]); colnames(m) <- par_names
  m
}

# Scale of an outcome on its own units: pct_reduction is in percent, change_nrs in NRS points.
outcome_scale <- function(outcome, baseline_nrs) ifelse(outcome == "pct_reduction", 100, baseline_nrs)

# SIGNED scale of the model-structure residual on an outcome's own units. The residual is a perturbation of the
# relative pain `rel`, and d(pct_reduction)/d(rel) = -100 while d(change_nrs)/d(rel) = baseline_nrs. The magnitude
# is outcome_scale(); the sign matters only now that one shared term enters several arms at once (review I7).
outcome_shift <- function(outcome, baseline_nrs) ifelse(outcome == "pct_reduction", -100, baseline_nrs)

# ---- Shared trial-level model-structure residual (review I7), integrated analytically ----
# For the arms i = 1..k of ONE trial:
#   y_i = m_i + z * u_i + e_i,   z ~ N(0, 1) shared by the trial,   e_i ~ N(0, se_i^2),
#   u_i = sigma_rel * outcome_shift_i.
# Hence r = y - m ~ N(0, Sigma) with Sigma = D + u u', D = diag(se^2): a rank-one (compound-symmetric when the
# u_i are equal) covariance across the arms of a trial, independent between trials. With q = sum_i u_i^2/se_i^2,
# the matrix determinant lemma gives   log|Sigma| = sum_i log se_i^2 + log(1 + q),
# and the Sherman-Morrison identity gives
#   r' Sigma^{-1} r = sum_i r_i^2/se_i^2 - (sum_i r_i u_i / se_i^2)^2 / (1 + q).
# So z is integrated out in closed form; no quadrature or data augmentation is needed. A one-arm trial reduces to
# dnorm(r, 0, sqrt(se^2 + u^2)), which is exactly the old per-arm formula, as does sigma_rel = 0.
shared_resid_loglik <- function(r, se, u) {
  k <- length(r); iv <- 1 / se^2; q <- sum(u^2 * iv)
  -0.5 * (k * log(2 * pi) + sum(log(se^2)) + log1p(q) + sum(r^2 * iv) - sum(r * u * iv)^2 / (1 + q))
}

# Pointwise terms for PSIS-LOO (R2 fix round 1, IMPORTANT 2). With a shared term the likelihood does not
# factorise over the arms of a trial, and leave-one-out then needs the CONDITIONAL p(y_i | y_-i, theta)
# (Burkner, Gabry & Vehtari 2021, Comput Stat 36:1243, "Efficient leave-one-out cross-validation for Bayesian
# non-factorized normal and Student-t models"). With P = Sigma^-1, g = P r and cbar_i = P_ii:
#   log p(y_i | y_-i, theta) = -1/2 log(2 pi) + 1/2 log(cbar_i) - 1/2 g_i^2 / cbar_i .
# P comes in closed form from Sherman-Morrison: P = D^-1 - (D^-1 u)(D^-1 u)' / (1 + q), so
#   g_i = r_i/se_i^2 - (u_i/se_i^2) * sum_j(r_j u_j/se_j^2) / (1 + q),   cbar_i = 1/se_i^2 - (u_i/se_i^2)^2 / (1 + q).
# These terms do NOT sum to the joint (only the joint, shared_resid_loglik(), enters the posterior), and unlike
# the chain-rule terms used in R2 they do not depend on the order of the rows. A one-arm trial reduces to
# dnorm(r, 0, sqrt(se^2 + u^2)). (Arm-level LOO still violates independence through eta_trial; review I5.)
shared_resid_loglik_pointwise <- function(r, se, u) {
  iv <- 1 / se^2; q <- sum(u^2 * iv); ui <- u * iv
  g <- r * iv - ui * sum(r * ui) / (1 + q)
  cbar <- iv - ui^2 / (1 + q)
  -0.5 * log(2 * pi) + 0.5 * log(cbar) - 0.5 * g^2 / cbar
}

# The same two quantities for r ~ N(0, Sigma) with a FULL covariance (the crossover pair, R5 D10): the joint log density, and
# the leave-one-out conditionals log p(r_i | r_-i) = -1/2 log(2 pi) + 1/2 log(cbar_i) - 1/2 g_i^2 / cbar_i with P = Sigma^-1,
# g = P r and cbar_i = P_ii (Burkner, Gabry & Vehtari 2021). shared_resid_loglik() and shared_resid_loglik_pointwise() are the
# closed forms of the case Sigma = D + u u'.
mvn_loglik <- function(r, Sigma) {
  L <- chol(Sigma)                                     # Sigma = L'L, L upper triangular
  z <- backsolve(L, r, transpose = TRUE)
  -0.5 * (length(r) * log(2 * pi) + sum(z^2)) - sum(log(diag(L)))
}
mvn_loglik_pointwise <- function(r, Sigma) {
  P <- chol2inv(chol(Sigma)); g <- drop(P %*% r); cbar <- diag(P)
  -0.5 * log(2 * pi) + 0.5 * log(cbar) - 0.5 * g^2 / cbar
}

# ---- The training likelihood: "arms" (the primary) or "crossover" (the training-crossover sensitivity, R5 D10) ----
TRAINING_MODELS <- c("arms", "crossover")

# The training likelihood script 04 fits, from V5_TRAINING_MODEL: unset means "arms" (run_all.R unsets it before the primary,
# sensitivity and scenario passes); run_training_crossover_pass() sets "crossover". Any other value, the empty string
# included, is an error.
training_model_from_env <- function(value = Sys.getenv("V5_TRAINING_MODEL", unset = "arms")) {
  if (length(value) != 1 || is.na(value) || !value %in% TRAINING_MODELS)
    stop("V5_TRAINING_MODEL must be one of ", paste0("'", TRAINING_MODELS, "'", collapse = ", "), " (got '",
         paste(value, collapse = "', '"), "')", call. = FALSE)
  value
}

# Younger 2013 (DOI 10.1002/art.37734) is a counterbalanced crossover WITHOUT washout: a 2-week baseline without capsules, then
# placebo (4 weeks) and LDN 4.5 mg (12 weeks) in randomized order. efficacy_training.csv holds one row per condition: `day` is
# the condition's length (placebo 28, LDN 84 days), `schedule` its dosing from the condition's start, `mean` and `se` the
# observed mean percent reduction in daily pain from the baseline and its SE. The arms model reads each row as an independent
# arm simulated from day 0 and scored on its last day; the crossover model simulates both sequences of the trial instead.
YOUNGER2013_TRIAL <- "younger2013"
YOUNGER2013_BASELINE_DAYS <- 14L          # the 2-week baseline without capsules
YOUNGER2013_ENDPOINT_WINDOW_DAYS <- 3L    # a condition's endpoint is the mean of its final 3 days (spec D10)

# The two Younger 2013 sequences, built from its rows of `arms` (crossover_design(); each condition is named by its row's `arm`):
# placebo_first = placebo then LDN, ldn_first = LDN then placebo, each ONE continuous schedule from the first capsule on day 0, so
# H1 adaptation, occupancy and the placebo time course carry over from the first condition into the second. The baseline
# precedes day 0: the design's day-0 "baseline" assessment, a mean over the 14 baseline days.
younger2013_crossover_design <- function(arms) {
  y <- arms[arms$trial == YOUNGER2013_TRIAL, , drop = FALSE]
  pbo <- y[y$arm == "placebo", , drop = FALSE]; ldn <- y[y$arm != "placebo", , drop = FALSE]
  if (nrow(pbo) != 1 || nrow(ldn) != 1)
    stop("the crossover training model needs exactly one Younger 2013 (trial '", YOUNGER2013_TRIAL, "') placebo row and one LDN ",
         "row (found ", nrow(pbo), " and ", nrow(ldn), ")", call. = FALSE)
  if (!all(y$outcome == "pct_reduction"))
    stop("the crossover training model scores Younger 2013 as pct_reduction from baseline (found ",
         paste(unique(y$outcome), collapse = ", "), ")", call. = FALSE)
  if (any(parse_schedule(pbo$schedule)$dose_mg != 0)) stop("the Younger 2013 placebo schedule gives drug: ", pbo$schedule, call. = FALSE)
  if (!any(parse_schedule(ldn$schedule)$dose_mg > 0)) stop("the Younger 2013 LDN schedule gives no drug: ", ldn$schedule, call. = FALSE)
  cond <- function(a) data.frame(condition = a$arm, days = a$day, schedule = a$schedule, stringsAsFactors = FALSE)
  crossover_design(list(placebo_first = rbind(cond(pbo), cond(ldn)), ldn_first = rbind(cond(ldn), cond(pbo))),
                   endpoint_window_days = YOUNGER2013_ENDPOINT_WINDOW_DAYS,
                   assessments = data.frame(label = "baseline", day = 0, window_days = YOUNGER2013_BASELINE_DAYS))
}

# The design is a function of the Younger 2013 rows alone, and building it costs about 4 ms, a fifth of a crossover likelihood
# evaluation; it is built once per distinct content of those rows and remembered (as baseline_parent() remembers its solves).
.younger2013_design_memo <- new.env(parent = emptyenv())
younger2013_design_cached <- function(arms) {
  i <- arms$trial == YOUNGER2013_TRIAL            # the prefix keeps the key non-empty when there are no rows (the builder then stops)
  key <- paste0("rows:", paste(arms$arm[i], arms$schedule[i], arms$day[i], arms$outcome[i], sep = "|", collapse = ";"))
  if (is.null(.younger2013_design_memo[[key]])) .younger2013_design_memo[[key]] <- younger2013_crossover_design(arms)
  .younger2013_design_memo[[key]]
}

# The predicted Younger 2013 condition endpoints of the crossover model: the noise-free mean trajectory of the TYPICAL subject
# (placebo ceiling pmax_trial(par, "younger2013"), Emax; no between-subject or residual variability), i.e. the population mean
# of simulate_crossover() with n = 1 and omega_p = omega_e = sd_res = 0. It runs the same simulate_arm_vec() path on the same
# sequence profiles but draws no random number, so the likelihood is a deterministic function of par and leaves the sampler's
# random stream alone (the tests check that it matches simulate_crossover() to 1e-10; the two differ only by the rounding of
# inv_logit(logit(p)) and of pain0 * x / pain0).
# The final 3 days of each condition, in the simulator's own day convention (simulate_arm_vec(): rel row d + 1 = day d; day 0 is
# the pre-dose state and day d the state after the d-th daily dose): a condition starting on day s and lasting L days covers days
# s + 1, ..., s + L = end_day, and its final 3 days are end_day - 2, end_day - 1 and end_day, the window of simulate_crossover()'s
# condition_end rows. Younger 2013: placebo-first, placebo days 26-28 and LDN days 110-112; LDN-first, LDN days 82-84 and
# placebo days 110-112. (Script 06b reads a Bested rating on paper day k as simulator day k - 1; against that reading these
# windows sit one day later than a condition's last three paper days.)
# The 14-day baseline is not simulated: it precedes day 0 and neither drug nor capsules act in it (the model's placebo response
# starts with the first capsule on day 0), so the typical subject's relative pain is 1 there and the baseline mean is its baseline
# pain. A condition's endpoint in one sequence is therefore 100 (1 - mean relative pain over its final 3 days), and the predicted
# endpoint averages the two sequences with equal weight.
# Returns list(endpoint = one value per condition, by_sequence = sequences x conditions).
younger2013_crossover_endpoints <- function(par, hyp, fixed, design, profiles) {
  th <- theta_from(par, hyp, fixed); emax <- if (is.null(th$Emax)) 0 else th$Emax
  pm <- pmax_trial(par, YOUNGER2013_TRIAL)
  seqs <- setdiff(names(design), c("window", "assessments")); w <- design$window
  conds <- design[[seqs[1]]]$periods$condition
  by_seq <- t(vapply(seqs, function(sq) {
    ds <- design[[sq]]; key <- crossover_profile_key(ds$schedule, ds$n_days)
    if (is.null(profiles[[key]])) stop("younger2013_crossover_endpoints: `profiles` has no entry for schedule ", key, call. = FALSE)
    rel <- simulate_arm_vec(hyp, th, parse_schedule(ds$schedule), ds$n_days, list(), pm, emax, profiles[[key]])[, 1]
    pct <- vapply(ds$periods$end_day, function(e) 100 * (1 - mean(rel[seq.int(max(e - w + 1, 1), e) + 1])), 0)
    pct[match(conds, ds$periods$condition)]
  }, numeric(length(conds))))
  dimnames(by_seq) <- list(seqs, conds)
  list(endpoint = colMeans(by_seq), by_sequence = by_seq)
}

# The covariance of a correlated pair of condition means: the reported SEs with sampling correlation rho (the same subjects
# contribute to both), plus the trial's shared model-structure residual exactly as the arms model has it (u = sigma_rel *
# outcome_shift). At rho = 0 it is the arms model's D + u u'.
crossover_pair_cov <- function(se, rho, u) {
  R <- matrix(rho, length(se), length(se)); diag(R) <- 1
  R * tcrossprod(se) + tcrossprod(u)
}

# Training log-likelihood (script 04's target, with log_prior()). training_model (R5 D10):
#   "arms"       (default; the primary) each row is an independent arm, simulated from day 0 and scored on its day; the arms of one
#                trial share the model-structure residual (shared_resid_loglik()). rho, pkp, bp and profiles are ignored.
#   "crossover"  (the training-crossover sensitivity) the Younger 2013 placebo and LDN rows become ONE correlated pair, predicted
#                by younger2013_crossover_endpoints() and scored by a bivariate normal with the reported SEs, sampling correlation
#                rho (training_crossover_rho of model_options.csv, passed by script 04) and the arms model's shared residual
#                (crossover_pair_cov()). Every other trial keeps its arms-model term (Younger 2009 never reaches the likelihood:
#                it reports no SE). pkp and bp are required (ruling R12). `profiles` is crossover_profiles() of
#                younger2013_crossover_design(arms), pkp and bp: script 04 computes it ONCE before sampling (ruling R15); NULL
#                computes it inside the call (about 20 s for the 112-day sequences), for tests and ad hoc use only.
# pointwise = TRUE returns one term per row of `arms` under both models: the leave-one-out conditionals p(y_i | y_-i, theta) of
# the trial's joint normal (Burkner, Gabry & Vehtari 2021). Under "crossover" the two Younger 2013 terms are the conditionals of
# the correlated pair (mvn_loglik_pointwise() of its full covariance; at rho = 0 they equal shared_resid_loglik_pointwise()),
# not one joint term for the pair, so training_loo() and p_loo_table() read the same two observations under either model.
log_lik_arms <- function(par, hyp, arms, cache, fixed, pointwise = FALSE, training_model = "arms", rho = 0.5,
                         pkp = NULL, bp = NULL, profiles = NULL) {
  if (length(training_model) != 1 || !training_model %in% TRAINING_MODELS)
    stop("log_lik_arms: training_model must be one of ", paste0("'", TRAINING_MODELS, "'", collapse = ", "), call. = FALSE)
  if (any(!is.finite(arms$se)))
    stop("log_lik_arms: non-finite se in arm(s): ", paste(paste(arms$trial, arms$arm)[!is.finite(arms$se)], collapse = "; "),
         "; arms without reported dispersion must be excluded before the likelihood")
  if (training_model == "crossover") return(log_lik_crossover(par, hyp, arms, cache, fixed, pointwise, rho, pkp, bp, profiles))
  th <- theta_from(par, hyp, fixed); sig <- exp(par[["log_sigma_rel"]])
  fit <- vapply(seq_len(nrow(arms)), function(i) {
    a <- arms[i, ]
    sim <- simulate_arm(hyp, th, parse_schedule(a$schedule), a$day, cache, pmax_trial(par, a$trial))
    arm_outcome(sim, a$day, a$outcome, a$baseline_nrs)
  }, 0)
  r <- arms$mean - fit
  u <- sig * outcome_shift(arms$outcome, arms$baseline_nrs)
  grp <- split(seq_len(nrow(arms)), arms$trial)                  # one shared residual per TRIAL
  if (!pointwise) return(sum(vapply(grp, function(ix) shared_resid_loglik(r[ix], arms$se[ix], u[ix]), 0)))
  ll <- numeric(nrow(arms))
  for (ix in grp) ll[ix] <- shared_resid_loglik_pointwise(r[ix], arms$se[ix], u[ix])
  ll
}

# The "crossover" branch of log_lik_arms() (see there).
log_lik_crossover <- function(par, hyp, arms, cache, fixed, pointwise, rho, pkp, bp, profiles) {
  if (is.null(pkp) || is.null(bp))
    stop("log_lik_arms: training_model = 'crossover' needs the PK (pkp) and binding (bp) parameters", call. = FALSE)
  if (length(rho) != 1 || !is.finite(rho) || abs(rho) >= 1)
    stop("log_lik_arms: the crossover sampling correlation rho must be one number in (-1, 1)", call. = FALSE)
  design <- younger2013_design_cached(arms)
  if (is.null(profiles)) profiles <- crossover_profiles(design, pkp, bp)
  else if (!identical(attr(profiles, "pkp"), pkp) || !identical(attr(profiles, "bp"), bp))
    stop("log_lik_arms: `profiles` were computed with other PK or binding parameters", call. = FALSE)
  e <- younger2013_crossover_endpoints(par, hyp, fixed, design, profiles)$endpoint
  y <- which(arms$trial == YOUNGER2013_TRIAL)
  r <- arms$mean[y] - e[arms$arm[y]]
  u <- exp(par[["log_sigma_rel"]]) * outcome_shift(arms$outcome[y], arms$baseline_nrs[y])
  S <- crossover_pair_cov(arms$se[y], rho, u)
  rest <- arms[-y, , drop = FALSE]                     # every other trial: its arms-model term
  if (!pointwise) {
    ll <- mvn_loglik(r, S)
    return(if (nrow(rest)) ll + log_lik_arms(par, hyp, rest, cache, fixed) else ll)
  }
  ll <- numeric(nrow(arms))
  ll[y] <- mvn_loglik_pointwise(r, S)
  if (nrow(rest)) ll[-y] <- log_lik_arms(par, hyp, rest, cache, fixed, pointwise = TRUE)
  ll
}

# PSIS-LOO on the training arms for one fitted hypothesis (script 04; R2 items 7 and fix round 1). The pointwise
# terms are the leave-one-out conditionals of log_lik_arms(pointwise = TRUE); `...` carries the training likelihood the fit
# used (training_model, rho, pkp, bp, profiles; R5 D10). p_loo is reported against the number
# of free parameters; p_loo is flagged unreliable when any Pareto k exceeds PARETO_K_RELIABLE (Vehtari et al. 2024).
PARETO_K_RELIABLE <- 0.7
training_loo <- function(f, hyp, arms, cache, fixed, n_keep = 2000, ...) {
  keep <- round(seq(1, nrow(f$draws), length.out = n_keep))
  ll <- do.call(rbind, lapply(keep, function(i) log_lik_arms(f$draws[i, ], hyp, arms, cache, fixed, pointwise = TRUE, ...)))
  reff <- loo::relative_eff(exp(ll), chain_id = f$chain[keep])
  lo <- loo::loo(ll, r_eff = reff)
  k <- lo$diagnostics$pareto_k
  p_loo <- lo$estimates["p_loo", 1]; n_par <- ncol(f$draws)
  data.frame(hypothesis = hyp, elpd_loo = lo$estimates["elpd_loo", 1], se = lo$estimates["elpd_loo", 2],
             p_loo = p_loo, n_params = n_par, prior_determined_fraction = 1 - p_loo / n_par,
             max_pareto_k = max(k), n_k_gt_0.7 = sum(k > PARETO_K_RELIABLE),
             ranking_valid = sum(k > PARETO_K_RELIABLE) == 0, p_loo_reliable = max(k) <= PARETO_K_RELIABLE)
}

# The citable p_loo table (output/results/p_loo_identifiability.csv) from training_loo() rows. Each row's `note`
# states whether its prior-determined fraction can be read as a number or is indicative only; the reliability
# flag rests on the Pareto k diagnostic of PSIS-LOO (R2 fix round 2, ruling 3).
p_loo_table <- function(loo_tab, n_obs) {
  note <- ifelse(loo_tab$p_loo_reliable,
    sprintf(paste("p_loo reliable: max Pareto k = %.2f <= %.1f. prior_determined_fraction = 1 - p_loo / n_free_parameters.",
                  "The reliability flag rests on the Pareto k diagnostic of PSIS-LOO."), loo_tab$max_pareto_k, PARETO_K_RELIABLE),
    sprintf(paste("p_loo UNRELIABLE: max Pareto k = %.2f > %.1f, so p_loo and the prior_determined_fraction are",
                  "indicative only. The reliability flag rests on the Pareto k diagnostic of PSIS-LOO."), loo_tab$max_pareto_k, PARETO_K_RELIABLE))
  data.frame(hypothesis = loo_tab$hypothesis, n_free_parameters = loo_tab$n_params,
    p_loo = loo_tab$p_loo, prior_determined_fraction = loo_tab$prior_determined_fraction,
    elpd_loo = loo_tab$elpd_loo, elpd_loo_se = loo_tab$se,
    max_pareto_k = loo_tab$max_pareto_k, p_loo_reliable = loo_tab$p_loo_reliable, ranking_valid = loo_tab$ranking_valid,
    n_training_observations = n_obs, note = note,
    method_note = paste("p_loo from the leave-one-out conditionals p(y_i | y_-i, theta) of the non-factorizing likelihood",
                        "(Burkner, Gabry & Vehtari 2021). Both training arms come from ONE trial and share its eta and",
                        "model-structure residual, so the training elpd must not be used for ranking."))
}

# Per-hypothesis, per-chain sampler diagnostics (output/results/mcmc_diagnostics.csv, script 04) with the training likelihood each
# posterior targeted (f$training_model, R5 D10); run_training_crossover_pass() checks that column before it collects its pass.
mcmc_diagnostics_table <- function(fits) do.call(rbind, lapply(fits, function(f) {
  if (is.null(f$training_model)) stop("mcmc_diagnostics_table: the ", f$hyp, " posterior does not record its training_model", call. = FALSE)
  data.frame(hypothesis = f$hyp, chain = seq_along(f$accept), acceptance_rate = f$accept,
             min_ess_bulk = min(f$summary$ess_bulk, na.rm = TRUE), max_rhat = max(f$summary$rhat, na.rm = TRUE),
             training_model = f$training_model)
}))

# Training arms used in the fit, with every exclusion reason (R3a, review M2). An arm without a reported dispersion
# cannot enter a likelihood that needs an SE (never imputed). Where the arm's own `location` records that its
# endpoint is not a pain-specific score (Younger 2009: overall fibromyalgia symptom severity on a 0-100 VAS),
# that second and stronger reason is stated as well, quoting the data.
training_arms_table <- function(arms_all) {
  use <- is.finite(arms_all$se)
  loc <- if ("location" %in% names(arms_all)) arms_all$location else rep("", nrow(arms_all))
  not_pain <- grepl("not a pain-specific score", loc, ignore.case = TRUE)
  m <- regexpr("overall [^;]*not a pain-specific score", loc, ignore.case = TRUE)
  endpoint_txt <- rep("", length(loc)); endpoint_txt[m > 0] <- regmatches(loc, m)
  endpoint_txt[not_pain & endpoint_txt == ""] <- "not a pain-specific score"
  reason <- ifelse(use, "", "no dispersion reported in source")
  reason <- ifelse(!use & not_pain,
                   paste0(reason, "; endpoint mismatch: ", endpoint_txt, " (efficacy_training.csv location column)"), reason)
  data.frame(trial = arms_all$trial, arm = arms_all$arm, day = arms_all$day, mean = arms_all$mean, se = arms_all$se,
             status = ifelse(use, "included", "excluded"), reason = reason)
}

# Dose at which an effect first reaches `frac` of its maximum over the grid, by linear interpolation on the
# rising limb (doses ascending, up to the peak). NA when the effect never rises above zero.
dose_for_fraction <- function(doses, eff, frac) {
  stopifnot(length(doses) == length(eff), !is.unsorted(doses, strictly = TRUE))
  mx <- max(eff); if (!(mx > 0)) return(NA_real_)
  thr <- frac * mx; pk <- which.max(eff)
  if (eff[1] >= thr) return(doses[1])
  for (i in seq_len(pk)[-1]) if (eff[i] >= thr && eff[i - 1] < thr)
    return(doses[i - 1] + (thr - eff[i - 1]) / (eff[i] - eff[i - 1]) * (doses[i] - doses[i - 1]))
  NA_real_
}

# Peak and model EDx of an effect-versus-dose grid (R3a fix round 1). EDx is defined relative to the GRID maximum,
# so it is only meaningful when the peak is interior: if the effect is still rising at the top dose (H3, and H2's
# linear curve) the "maximum" is the grid top and EDx moves with it (H3's ED95 was 5.53 mg at a 6 mg top and 44.2 mg
# at a 50 mg top, a spurious match with the observed 5.40 mg). EDx is then NA with the reason in ed_note; likewise
# when the peak sits at the lowest non-zero dose (the true peak may lie below the grid) or there is no effect.
bruun_ed <- function(doses, eff) {
  nz <- doses[doses > 0]; pk <- doses[which.max(eff)]
  pos <- if (!(max(eff) > 0)) "no effect" else if (pk == min(nz)) "lowest non-zero dose on grid (true peak may lie below)" else
    if (pk == max(doses)) "highest dose on grid" else "interior"
  note <- switch(pos, "interior" = "",
                 "highest dose on grid" = "not estimable: effect still rising at grid top (EDx would move with the grid top)",
                 "no effect" = "not estimable: no effect on the grid",
                 "not estimable: peak at the lowest non-zero dose (true peak may lie below the grid)")
  ok <- pos == "interior"
  list(peak_dose = pk, peak_position = pos, ED50 = if (ok) dose_for_fraction(doses, eff, 0.5) else NA_real_,
       ED95 = if (ok) dose_for_fraction(doses, eff, 0.95) else NA_real_, ed_note = note)
}
BRUUN_COMPARISON_NOTE <- paste(
  "descriptive comparison only: the observed Bruun-Plesner ED50/ED95 are quantal estimands (the dose at which 50%/95%",
  "of patients respond, from an up-and-down design), while the model EDx is a graded fraction (50%/95%) of the maximum",
  "mean effect on the dose grid")

# Bruun-Plesner consistency check (R3a, review M7): effect against dose at `day` (posterior medians, no placebo),
# the dose of peak effect, where on the grid the peak sits, and the model ED50 and ED95 (dose reaching 50% / 95%
# of the peak effect on the rising limb) next to the observed up-and-down ED50 and ED95. Every grid dose must have
# an exposure-cache profile; scripts/02 builds the cache with doses down to 0.1 mg for this.
bruun_check <- function(fits, cache, doses, obs_ED50, obs_ED95, day = 365) {
  miss <- setdiff(as.character(doses), names(cache))
  if (length(miss)) stop("bruun_check: exposure cache has no profile for dose(s) ", paste(miss, collapse = ", "),
                         " mg; add them to the dose grid in scripts/02_binding_bottomup.R")
  doses <- sort(doses); nz <- doses[doses > 0]
  grid <- list(); summ <- list()
  for (h in names(fits)) {
    f <- fits[[h]]; med <- apply(f$draws, 2, stats::median); th <- theta_from(med, h, f$fixed)
    eff <- vapply(doses, function(d) 1 - utils::tail(simulate_arm(h, th, parse_schedule(paste0("0:", d)), day, cache, 0)$rel, 1), 0)
    grid[[h]] <- data.frame(hypothesis = h, dose_mg = doses, effect = eff)
    ed <- bruun_ed(doses, eff)
    summ[[h]] <- data.frame(hypothesis = h, peak_dose_mg = ed$peak_dose, peak_effect = max(eff), peak_position = ed$peak_position,
                            model_ED50_mg = ed$ED50, model_ED95_mg = ed$ED95, ed_note = ed$ed_note,
                            observed_ED50_mg = obs_ED50, observed_ED95_mg = obs_ED95, lowest_nonzero_dose_mg = min(nz),
                            day = day, comparison_note = BRUUN_COMPARISON_NOTE,
                            definition = paste("effect = 1 - relative pain at day", day, "without placebo (posterior medians);",
                                               "model EDx = dose at which the effect first reaches x% of its grid maximum (linear",
                                               "interpolation on the rising limb), reported only when the peak is interior;",
                                               "observed values are Bruun-Plesner 2020 up-and-down estimates"))
  }
  list(grid = do.call(rbind, grid), summary = do.call(rbind, summ))
}
