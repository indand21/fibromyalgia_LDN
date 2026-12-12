# R5 design D7 (script 15, a REPORT step): how far the posteriors and the held-out elpd rest on the priors. The drug-term priors
# (Emax, kA, gamma, Kd_OGFr) and the placebo/disease priors are power-scaled SEPARATELY, prior_group^alpha at alpha in
# {0.8, 0.9, 1.1, 1.25} (Kallioinen, Paananen, Burkner & Vehtari 2024, Stat Comput 34:57; R package priorsense). No prior is
# changed: every power-scaled quantity reweights the existing posterior draws by prior_group^(alpha - 1), PSIS-smoothed. The
# priors themselves come from ONE specification (prior_spec() in R/hypotheses.R, ruling R24).
# Convention (ruling R25): power-scaling acts on log_prior()'s terms on the SAMPLER's scale, the Jacobians of the log and logit
# transforms included, so that the groups add up to log_prior(). Power-scaling Emax's U(0, 1) prior therefore means
# Beta(alpha, alpha) on Emax, and the half-normal scale priors of tau and sigma_rel become HN(x)^alpha * x^(alpha - 1). This departs
# from priorsense's documented natural-scale convention, under which a uniform prior cannot be power-scaled at all.

PS_ALPHAS <- c(0.8, 0.9, 1.1, 1.25)
# The R25 statement every note on a power-scaled quantity carries (script 15's CSV notes).
PS_CONVENTION_NOTE <- paste(
  "Power-scaling acts on log_prior()'s terms on the sampler's scale, including the Jacobians of the log and logit transforms, so that",
  "the groups add up to log_prior() (ruling R25): power-scaling Emax's U(0, 1) prior therefore means Beta(alpha, alpha) on Emax, the",
  "half-normal scale priors of tau and sigma_rel become HN(x)^alpha * x^(alpha - 1), and a normal prior set on the sampler's scale",
  "becomes N(mean, sd / sqrt(alpha)). This departs from priorsense's documented natural-scale convention, under which a uniform",
  "prior cannot be power-scaled at all.")
# priorsense's sensitivity diagnostic (powerscale_sensitivity()): the gradient of the CJS distance in log2(alpha) between these two
# alphas, flagged at the threshold. These are the package defaults, passed explicitly so that the notes state what was computed.
PS_SENS_ALPHAS <- c(lower = 0.99, upper = 1.01)
PS_SENS_THRESHOLD <- 0.05

# The power-scaling groups of a hypothesis's prior terms (the term names of log_prior_terms()): drug = its mechanism parameters
# (HYP_PARS; none under H0), placebo = every other term, i.e. the placebo and disease terms every hypothesis shares. A group is
# power-scaled as its log_prior() terms stand, on the sampler's scale with the log and logit Jacobians (ruling R25): Emax's U(0, 1)
# prior becomes Beta(alpha, alpha) on Emax, and the half-normal priors of tau and sigma_rel become HN(x)^alpha * x^(alpha - 1).
# priorsense's documented natural-scale convention, under which a uniform prior cannot be power-scaled at all, is not followed.
prior_groups <- function(hyp) {
  if (!hyp %in% names(HYP_PARS)) stop("prior_groups: unknown hypothesis '", hyp, "'", call. = FALSE)
  list(drug = HYP_PARS[[hyp]], placebo = prior_terms_of("H0", character(0)))
}

# The group of each parameter: an eta_<trial> belongs to the eta term.
parameter_group <- function(par_names, hyp) {
  g <- prior_groups(hyp); term <- sub("^eta_.*$", "eta", par_names)
  out <- ifelse(term %in% g$drug, "drug", ifelse(term %in% g$placebo, "placebo", NA_character_))
  if (anyNA(out)) stop("parameter_group: no prior group for ", paste(par_names[is.na(out)], collapse = ", "), call. = FALSE)
  out
}

# The log prior of every draw split by group: a draws x groups matrix whose row sums are log_prior(). Every prior term must belong
# to exactly one group (none is dropped or counted twice). Attribute `terms`: the prior terms of each group, present in the fit.
draw_log_prior_groups <- function(fit, hyp, priors, trials, groups) {
  if (!identical(fit$hyp, hyp)) stop("draw_log_prior_groups: the posterior is ", fit$hyp, ", not ", hyp, call. = FALSE)
  terms <- names(log_prior_terms(fit$draws[1, ], hyp, priors, trials))
  owner <- vapply(terms, function(k) {
    g <- names(groups)[vapply(groups, function(x) k %in% x, TRUE)]
    if (length(g) != 1)
      stop("draw_log_prior_groups: the ", hyp, " prior term '", k, "' is in ",
           if (length(g)) paste("groups", paste(g, collapse = " and ")) else "no group", call. = FALSE)
    g }, "")
  v <- vapply(seq_len(nrow(fit$draws)), function(i) {
    lt <- log_prior_terms(fit$draws[i, ], hyp, priors, trials)
    vapply(names(groups), function(g) sum(lt[owner == g]), 0) }, numeric(length(groups)))
  m <- matrix(v, ncol = length(groups), byrow = TRUE, dimnames = list(NULL, names(groups)))
  attr(m, "terms") <- lapply(groups, function(x) terms[terms %in% x])
  m
}

# Held-out elpd under power-scaling of one prior group (D7). fit: a thinned posterior with its chains ($chain) and
# $log_prior_groups (draw_log_prior_groups() of its draws); heldout: list(obs = data.frame(trial, obs, se), pred = a draws x
# trials matrix of each draw's predicted held-out value, a column per trial). For each alpha, the ratios prior_group^(alpha - 1)
# are PSIS-smoothed (loo::psis, r_eff from the chains via psis_r_eff(); ruling R23) and
#   elpd_alpha = sum_i log sum_s w_s N(obs_i | pred_is, se_i)   (w = the normalized smoothed weights).
# alpha = 1 gives every draw the ratio 1 and leaves the draws unweighted. An empty group (no drug term under H0) gives NA rows
# with a note. loo's high-k warning is muffled: script 15 reports k and warns itself. The ratios use the group's log_prior() terms
# on the sampler's scale, the log and logit Jacobians included (ruling R25): power-scaling Emax's U(0, 1) prior means
# Beta(alpha, alpha) on Emax, and the half-normal priors of tau and sigma_rel become HN(x)^alpha * x^(alpha - 1), unlike
# priorsense's documented natural-scale convention, under which a uniform prior cannot be power-scaled at all.
powerscale_elpd <- function(fit, hyp, group, alphas = PS_ALPHAS, heldout) {
  if (!identical(fit$hyp, hyp)) stop("powerscale_elpd: the posterior is ", fit$hyp, ", not ", hyp, call. = FALSE)
  n <- nrow(fit$draws); lpg <- fit$log_prior_groups
  if (is.null(fit$chain) || length(fit$chain) != n)
    stop("powerscale_elpd: the ", hyp, " posterior needs one chain id per draw (fit$chain) for PSIS's r_eff (ruling R23)", call. = FALSE)
  if (is.null(lpg) || nrow(lpg) != n || !group %in% colnames(lpg) || is.null(attr(lpg, "terms")))
    stop("powerscale_elpd: fit$log_prior_groups must be draw_log_prior_groups() of these draws, with a '", group, "' column",
         call. = FALSE)
  o <- heldout$obs; pred <- heldout$pred
  if (!is.matrix(pred) || nrow(pred) != n || !all(o$trial %in% colnames(pred)) || any(!is.finite(o$obs) | !is.finite(o$se) | o$se <= 0))
    stop("powerscale_elpd: heldout needs obs (trial, obs, se > 0) and a draws x trials matrix pred with a column per trial", call. = FALSE)
  if (!length(attr(lpg, "terms")[[group]]))
    return(data.frame(group = group, alpha = alphas, elpd = NA_real_, pareto_k = NA_real_, n_eff = NA_real_,
                      note = sprintf("%s has no %s prior term: nothing to power-scale", hyp, group), stringsAsFactors = FALSE))
  do.call(rbind, lapply(alphas, function(a) {
    lr <- (a - 1) * lpg[, group]
    w <- NULL; k <- NA_real_; ne <- NA_real_
    if (diff(range(lr)) > 0) {
      ps <- withCallingHandlers(loo::psis(lr, r_eff = psis_r_eff(lr, fit$chain)), warning = function(cond)
        if (grepl("Pareto k", conditionMessage(cond), fixed = TRUE)) invokeRestart("muffleWarning"))
      w <- as.vector(stats::weights(ps, log = FALSE, normalize = TRUE)); k <- ps$diagnostics$pareto_k; ne <- ps$diagnostics$n_eff
    }
    e <- sum(vapply(seq_len(nrow(o)), function(i) lpd_normal_vec(o$obs[i], pred[, o$trial[i]], o$se[i], w = w), 0))
    data.frame(group = group, alpha = a, elpd = e, pareto_k = k, n_eff = ne, note = "", stringsAsFactors = FALSE)
  }))
}

# ---- the simulations: training likelihood and held-out predictions per draw ----
# One task: kind "loglik" returns the training log-likelihood of each of the task's draws, one column per training trial:
# log_lik_arms() on that trial's arms, the JOINT density of its arms under the trial-shared residual (shared_resid_loglik()). The
# columns add up to the likelihood the posterior was fitted with, which is what priorsense power-scales; the pointwise
# leave-one-out conditionals (shared_resid_loglik_pointwise()) do NOT add up to it (ruling R24). Kind "pred" returns each draw's
# predicted LDN-minus-placebo difference for one held-out trial (predict_trial(), its LDN row first and placebo second), every
# draw once, under the task's seed on a pinned Mersenne-Twister stream.
powerscale_sim_task <- function(task) {
  if (identical(task$kind, "pred")) {
    p <- with_mt_seed(task$seed, predict_trial(task$fit, task$rows, task$cache, n_draws = nrow(task$fit$draws), seed = task$seed))
    return(p$pred[p$row == 1] - p$pred[p$row == 2])
  }
  tr <- unique(task$arms$trial)
  v <- vapply(seq_len(nrow(task$fit$draws)), function(i) vapply(tr, function(t)
    log_lik_arms(task$fit$draws[i, ], task$fit$hyp, task$arms[task$arms$trial == t, , drop = FALSE], task$cache, task$fit$fixed), 0),
    numeric(length(tr)))
  matrix(v, ncol = length(tr), byrow = TRUE, dimnames = list(NULL, tr))
}

# For every (thinned) fit: the training log-likelihood per draw and training trial (in blocks of `block` draws), and each draw's
# predicted held-out difference in every trial of `rows` (a named list of arm rows, LDN first; one task per hypothesis and trial,
# at heldout_seed()). All tasks go through ONE `map` call, largest first; the numbers depend only on the seeds and the blocks.
# Returns list(loglik, pred), each a list by hypothesis of draws x trials matrices.
powerscale_simulations <- function(fits, arms, rows, tt, cache, map = lapply, block = 500L) {
  tasks <- list(); key <- character(0)
  for (h in names(fits)) for (t in names(rows)) {
    f <- fits[[h]]
    tasks[[length(tasks) + 1L]] <- list(kind = "pred", fit = list(hyp = f$hyp, fixed = f$fixed, draws = f$draws), rows = rows[[t]],
                                        cache = cache, seed = heldout_seed(t, tt))
    key <- c(key, paste("pred", h, t))
  }
  for (h in names(fits)) {
    f <- fits[[h]]; b <- split(seq_len(nrow(f$draws)), ceiling(seq_len(nrow(f$draws)) / block))
    for (j in seq_along(b)) {
      tasks[[length(tasks) + 1L]] <- list(kind = "loglik", fit = list(hyp = f$hyp, fixed = f$fixed, draws = f$draws[b[[j]], , drop = FALSE]),
                                          arms = arms, cache = cache)
      key <- c(key, paste("loglik", h, j))
    }
  }
  res <- stats::setNames(map(tasks, powerscale_sim_task), key)
  list(loglik = lapply(stats::setNames(nm = names(fits)), function(h) do.call(rbind, res[startsWith(key, paste("loglik", h, ""))])),
       pred = lapply(stats::setNames(nm = names(fits)), function(h)
         matrix(unlist(res[paste("pred", h, names(rows))]), ncol = length(rows), dimnames = list(NULL, names(rows)))))
}

# ---- priorsense diagnostics (D7 "posterior diagnostics") ----
# priorsense's input for one thinned fit: the parameter draws, the group log priors (lprior_<group>) and the per-trial JOINT
# training log-likelihood (log_lik[t]; powerscale_sim_task()), as posterior draws objects with .chain and .iteration (sampling
# order within each chain; priorsense holds the log ratios as an [iteration, chain] array, so the chains must be equally long). The chain ids do NOT
# reach the Pareto smoothing: priorsense 1.2.0 calls posterior::pareto_smooth(r_eff = NULL), and posterior 1.6.1 then takes
# r_eff = ess_tail / ndraws of the log ratios as ONE sequence (the [iteration, chain] array flattened by as.matrix(), the chains one
# after another). That r_eff accounts for autocorrelation only through the sampling order of these contiguous chains.
priorsense_input <- function(fit, log_lik) {
  ids <- sort(unique(fit$chain)); cid <- match(fit$chain, ids); len <- tabulate(cid, length(ids))
  if (length(unique(len)) != 1)
    stop("priorsense_input: the ", fit$hyp, " chains hold ", paste(len, collapse = "/"), " draws; priorsense needs equally long chains",
         call. = FALSE)
  if (nrow(log_lik) != nrow(fit$draws)) stop("priorsense_input: one log-likelihood row per draw is needed", call. = FALSE)
  it <- stats::ave(seq_along(cid), cid, FUN = seq_along)
  meta <- data.frame(.chain = cid, .iteration = it, .draw = (cid - 1L) * len[1] + it)
  mk <- function(m) posterior::as_draws_df(cbind(as.data.frame(m), meta))
  lp <- matrix(fit$log_prior_groups, nrow(fit$draws), dimnames = list(NULL, paste0("lprior_", colnames(fit$log_prior_groups))))
  ll <- matrix(log_lik, nrow(log_lik), dimnames = list(NULL, paste0("log_lik[", seq_len(ncol(log_lik)), "]")))
  priorsense::create_priorsense_data(mk(fit$draws), log_prior = mk(lp), log_lik = mk(ll))
}

# One row per prior group, parameter and alpha (1 and `alphas`) of a thinned fit with $chain and $log_prior_groups:
#   alpha != 1  the posterior with the group prior power-scaled by alpha (priorsense::powerscale, importance-weighted): its weighted
#               mean, median, sd, 5% and 95% quantiles, its CJS distance from the unscaled posterior and the Pareto k of its weights;
#   alpha = 1   the unscaled posterior (cjs_dist 0, no weights);
# and on every row priorsense's sensitivities (powerscale_sensitivity() between PS_SENS_ALPHAS, flagged at PS_SENS_THRESHOLD) to the
# group prior and to the likelihood, with its diagnosis. An empty group gives NA rows with a note.
powerscale_diagnostics <- function(fit, log_lik, alphas = PS_ALPHAS) {
  lpg <- fit$log_prior_groups; terms <- attr(lpg, "terms"); vars <- colnames(fit$draws)
  psd <- priorsense_input(fit, log_lik)
  base_draws <- posterior::subset_draws(psd$draws, variable = vars)
  base <- as.data.frame(posterior::summarise_draws(base_draws, "mean", "median", "sd", "quantile2"))
  a_all <- sort(unique(c(alphas, 1)))
  do.call(rbind, lapply(colnames(lpg), function(g) {
    row <- function(a, q, k, sens, note) data.frame(hypothesis = fit$hyp, group = g, group_terms = paste(terms[[g]], collapse = "; "),
      variable = vars, alpha = a, mean = q$mean, median = q$median, sd = q$sd, q5 = q$q5, q95 = q$q95, cjs_dist = q$cjs_dist,
      pareto_k = k, prior_sensitivity = sens$prior, likelihood_sensitivity = sens$likelihood, diagnosis = sens$diagnosis,
      note = note, stringsAsFactors = FALSE)
    if (!length(terms[[g]])) {
      na <- data.frame(mean = rep(NA_real_, length(vars)), median = NA_real_, sd = NA_real_, q5 = NA_real_, q95 = NA_real_, cjs_dist = NA_real_)
      return(do.call(rbind, lapply(a_all, function(a) row(a, na, NA_real_, list(prior = NA_real_, likelihood = NA_real_, diagnosis = NA_character_),
                                                       sprintf("%s has no %s prior term: nothing to power-scale", fit$hyp, g)))))
    }
    s <- as.data.frame(priorsense::powerscale_sensitivity(psd, variable = vars, lower_alpha = PS_SENS_ALPHAS[["lower"]],
      upper_alpha = PS_SENS_ALPHAS[["upper"]], sensitivity_threshold = PS_SENS_THRESHOLD, prior_selection = g))
    s <- s[match(vars, s$variable), ]
    do.call(rbind, lapply(a_all, function(a) {
      if (a == 1) { q <- base; q$cjs_dist <- 0; k <- NA_real_ } else {
        ps <- priorsense::powerscale(psd, component = "prior", alpha = a, selection = g, variable = vars)
        q <- as.data.frame(posterior::summarise_draws(ps, "mean", "median", "sd", "quantile2", base_draws = base_draws))
        k <- attr(ps, "powerscaling")$diagnostics$khat
      }
      row(a, q[match(vars, q$variable), ], k, s, "")
    }))
  }))
}

# ---- marginals for plotting ----
# n prior draws (sample_prior(): the specification log_prior() evaluates) and n thinned posterior draws (thin_fit()) of every
# parameter of a fit, long format (hypothesis, parameter, group, distribution, draw, value), on the sampler's scale.
prior_posterior_marginals <- function(fit, priors, n = 2000L, seed) {
  vars <- colnames(fit$draws); grp <- parameter_group(vars, fit$hyp)
  pr <- sample_prior(n, fit$hyp, priors, fit$trials, par_names = vars, seed = seed)
  po <- thin_fit(fit, n)$draws
  one <- function(m, what) data.frame(hypothesis = fit$hyp, parameter = rep(vars, each = n), group = rep(grp, each = n),
                                      distribution = what, draw = rep(seq_len(n), times = length(vars)), value = as.vector(m[, vars]),
                                      stringsAsFactors = FALSE)
  rbind(one(pr, "prior"), one(po, "posterior"))
}

# prior_posterior_marginals.csv is WIDE: one row per draw and one column per hypothesis, parameter and distribution, named
# <hypothesis>__<parameter>__<distribution> (e.g. H1__logit_Emax__posterior), values rounded to `digits` significant digits. Row i
# of the columns of one hypothesis and distribution is one joint draw; rows are not paired across hypotheses, nor between prior
# and posterior. marginals_long(utils::read.csv(file)) gives back the long form of prior_posterior_marginals().
MARGINALS_SEP <- "__"
marginals_wide <- function(long, digits = 6) {
  if (any(grepl(MARGINALS_SEP, c(long$hypothesis, long$parameter, long$distribution), fixed = TRUE)))
    stop("marginals_wide: a hypothesis, parameter or distribution name contains '", MARGINALS_SEP, "'", call. = FALSE)
  key <- paste(long$hypothesis, long$parameter, long$distribution, sep = MARGINALS_SEP)
  n <- tabulate(match(key, unique(key)))
  if (length(unique(n)) != 1) stop("marginals_wide: every hypothesis, parameter and distribution needs the same number of draws", call. = FALSE)
  w <- vapply(unique(key), function(k) { i <- which(key == k); signif(long$value[i][order(long$draw[i])], digits) }, numeric(n[1]))
  as.data.frame(matrix(w, nrow = n[1], dimnames = list(NULL, unique(key))), stringsAsFactors = FALSE)
}

marginals_long <- function(wide) {
  parts <- strsplit(names(wide), MARGINALS_SEP, fixed = TRUE)
  if (!length(parts) || any(lengths(parts) != 3))
    stop("marginals_long: columns must be named <hypothesis>", MARGINALS_SEP, "<parameter>", MARGINALS_SEP, "<distribution>", call. = FALSE)
  do.call(rbind, lapply(seq_along(parts), function(j) { p <- parts[[j]]
    data.frame(hypothesis = p[1], parameter = p[2], group = parameter_group(p[2], p[1]), distribution = p[3],
               draw = seq_len(nrow(wide)), value = wide[[j]], stringsAsFactors = FALSE) }))
}
