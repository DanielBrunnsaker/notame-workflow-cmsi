# ─────────────────────────────────────────────────────────────────────────────
# Within-batch drift correction.
#
# split_by_batch()               — per-batch SEs, each sorted by injection order
# process_batch()                — notame::correct_drift() wrapper (notame_spline)
# drift_correct_batch()          — generic per-feature fit/divide for one batch,
#                                   trained on QC or on biological samples
# hybrid_correct_batch()         — basis="hybrid": QC fit if QC support, else an
#                                   ltQC-validated samples fit, else uncorrected
# DRIFT_FAMILIES                 — loess / huber / spline settings for the above
# qc_supports_batch()            — the QC-count + QC-coverage rule deciding
#                                   whether a batch gets a QC-based fit
# qc_allows_nonlinear()          — whether a batch has enough QC for a
#                                   nonlinear (LOESS / spline) QC fit
# gate_by_qc_count()             — basis="qc": applies that rule
# resolve_drift_fn()             — (drift_method, basis) -> function(se_b, params)
# qc_cv_correct_batch()          — QC fit with span/k/spar chosen per feature by
#                                   leave-one-out CV (*_QC_CV_* settings)
# auto_select_drift_correction() — drift_method="auto" (see its section below)
# ─────────────────────────────────────────────────────────────────────────────

split_by_batch <- function(se) {
  batches <- unique(colData(se)$Batch)
  out <- list()
  for (b in batches) {
    idx  <- which(colData(se)$Batch == b)
    se_b <- se[, idx]
    se_b <- se_b[, order(colData(se_b)$Injection_order), drop = FALSE]
    out[[paste0("Batch_", b)]] <- se_b
  }
  out
}


# notame cubic spline drift correction (wraps notame::correct_drift()).
# notame extrapolates its spline past the first/last QC; to apply the same
# rule as every other fit here, each sample outside the QC range gets the
# correction factor (corrected / original) of the nearest QC instead.
process_batch <- function(se_b) {
  message("==> Processing Batch ", unique(colData(se_b)$Batch))
  out    <- correct_drift(se_b)
  inj    <- as.numeric(colData(se_b)$Injection_order)
  qc_idx <- which(colData(se_b)$QC == "QC")
  if (length(qc_idx) < 2) return(out)
  raw  <- assay(se_b, 1)
  corr <- assay(out, 1)
  first_qc <- qc_idx[which.min(inj[qc_idx])]
  last_qc  <- qc_idx[which.max(inj[qc_idx])]
  hold <- function(cols, ref) {
    if (length(cols) == 0) return()
    f <- corr[, ref] / raw[, ref]
    f[!is.finite(f) | f <= 0] <- 1
    corr[, cols] <<- raw[, cols, drop = FALSE] * f
  }
  hold(which(inj < inj[first_qc]), first_qc)
  hold(which(inj > inj[last_qc]),  last_qc)
  n_held <- n_outside_range(inj, qc_idx)
  if (n_held > 0)
    message("  ", n_held, " sample(s) outside the QC range: correction held at the nearest QC")
  assay(out, 1, withDimnames = FALSE) <- corr
  out
}


# ─────────────────────────────────────────────────────────────────────────────
# Fixed-parameter drift correction (drift_method = loess / huber / spline)
#
# Every family works the same way, per feature, per batch: fit a curve
# (injection order -> log2 abundance) through the training group, then divide
# every sample by predicted / median(training values). Only the curve differs,
# so each family is just a predict_fn (see fit_predict_loess() /
# fit_predict_huber() / fit_predict_spline() below):
#   loess  -- local, flexible. Samples-based fits use family = "symmetric"
#             (robust to single outlying samples).
#   huber  -- one robust straight line (MASS::rlm, psi.huber). Rigid, but
#             stable at small QC counts.
#   spline -- cubic smoothing spline at a fixed spar. Smoother than LOESS,
#             more flexible than Huber; no robust mode, hence the higher
#             default spar for samples-based fits.
#
# Training group:
#   QC     -- technical replicates; needs >= 4 finite QC values per feature.
#   Sample -- biological samples, for batches without usable QC. Relies on
#             randomised run order and is far noisier, so it needs more points
#             (DRIFT_SAMPLE_MIN_OBS) and smoother defaults.
# ─────────────────────────────────────────────────────────────────────────────

# Stops with a clear message if any sample in the batch has a non-finite
# injection order (the fits below cannot place it on the drift curve).
check_finite_injection_order <- function(se_b) {
  cd  <- colData(se_b)
  inj <- as.numeric(cd$Injection_order)
  if (any(!is.finite(inj))) {
    bad <- which(!is.finite(inj))
    stop("Non-finite Injection_order in batch ", unique(cd$Batch),
         ": samples ", paste(cd$Sample_ID[bad], collapse = ", "),
         " (values: ", paste(inj[bad], collapse = ", "), ")")
  }
  inj
}

# Corrects one batch with predict_fn fit on `train_group` ("QC" or "Sample").
# Features with fewer than min_obs finite, positive training values, or whose
# fit errors, are left uncorrected and counted in the log line.
drift_correct_batch <- function(se_b, predict_fn, label, train_group = "QC", min_obs = 4) {
  inj       <- check_finite_injection_order(se_b)
  cd        <- colData(se_b)
  batch     <- unique(cd$Batch)
  train_idx <- which(cd$QC == train_group)
  mat       <- assay(se_b, 1)
  n_feat    <- nrow(mat)
  group_lbl <- if (train_group == "QC") "QC sample(s)" else "sample(s)"

  message("  Batch ", batch, ": ", length(train_idx), " ", group_lbl, ", ", n_feat, " features")

  res   <- apply_drift_candidate_to_batch(mat, train_idx, inj, predict_fn, min_obs = min_obs,
                                          quiet = TRUE, return_counts = TRUE)
  n_obs <- res$n_skipped_obs
  n_err <- res$n_skipped_err

  obs_lbl <- if (train_group == "QC") "insufficient QC observations" else "insufficient sample observations"
  n_held  <- n_outside_range(inj, train_idx)
  message("  Batch ", batch, ": drift-corrected ", n_feat - n_obs - n_err, "/", n_feat, " features",
          if (n_obs > 0) paste0(" | ", n_obs, " skipped (", obs_lbl, ")") else "",
          if (n_err > 0) paste0(" | ", n_err, " skipped (", label, " fit error)") else "",
          if (n_held > 0) paste0(" | ", n_held, " sample(s) outside the ", tolower(group_lbl),
                                 " range: correction held at the end value") else "")

  assay(se_b, 1, withDimnames = FALSE) <- res$mat
  se_b
}

# basis = "hybrid", per batch:
#   1. qc_supports_batch() (enough QC, and they cover the batch)
#      -> qc_fn (QC-anchored; can't remove biology).
#   2. else, if validate = FALSE -> sample_fn unconditionally.
#   3. else, >= min_ltqc_validate ltQC -> trial sample_fn, keep it only if the
#      ltQC/Sample D-ratio (MAD(ltQC)/MAD(Sample)) improves. D-ratio rather than
#      ltQC RSD alone, because removing real drift shrinks Sample spread too;
#      only a disproportionate ltQC improvement counts. Note this uses ltQC to
#      choose, so ltQC metrics for this recipe are not fully held-out (see
#      ltqc_used_in_selection in method_comparison.csv).
#   4. otherwise -> leave the batch uncorrected.
hybrid_correct_batch <- function(se_b, label, qc_fn, qc_desc, sample_fn,
                                 min_qc_per_batch = 4, min_ltqc_validate = 3, validate = TRUE,
                                 min_qc_coverage = 0) {
  cd    <- colData(se_b)
  batch <- unique(cd$Batch)
  qc_ok <- qc_supports_batch(se_b, min_qc_per_batch, min_qc_coverage)
  why   <- attr(qc_ok, "reason")

  if (qc_ok) {
    message("  Batch ", batch, ": ", why, " — using ", qc_desc)
    return(qc_fn(se_b))
  }

  if (!validate) {
    message("  Batch ", batch, ": ", why,
            " — applying QC-free ", label, " on samples unconditionally (validation disabled)")
    return(sample_fn(se_b))
  }

  n_ltqc <- sum(cd$QC == "ltQC")
  if (n_ltqc < min_ltqc_validate) {
    message("  Batch ", batch, ": ", why, "; only ", n_ltqc, " ltQC sample(s) (< ", min_ltqc_validate,
            ") to validate a QC-free fit — leaving batch uncorrected")
    return(se_b)
  }

  message("  Batch ", batch, ": ", why,
          " — trialing QC-free ", label, " on samples, to be validated against ",
          n_ltqc, " ltQC sample(s)")
  se_trial <- sample_fn(se_b)

  dratio_before <- eval_ltqc_dratio(se_b)
  dratio_after  <- eval_ltqc_dratio(se_trial)

  if (is.na(dratio_before) || is.na(dratio_after)) {
    message("  Batch ", batch, ": could not compute ltQC/Sample D-ratio before/after (NA) — ",
            "leaving batch uncorrected")
    return(se_b)
  }

  if (dratio_after < dratio_before) {
    message("  Batch ", batch, ": ltQC/Sample D-ratio improved with QC-free correction (",
            round(dratio_before, 4), " -> ", round(dratio_after, 4), ") — keeping correction")
    se_trial
  } else {
    message("  Batch ", batch, ": ltQC/Sample D-ratio did not improve with QC-free correction (",
            round(dratio_before, 4), " -> ", round(dratio_after, 4), ") — reverting to uncorrected")
    se_b
  }
}

# Per-family settings for resolve_drift_fn(): how to build the QC and samples
# predict_fn from `params`, and which per-feature CV grid (LOESS_QC_CV_SPANS /
# HUBER_QC_CV_KS / SPLINE_QC_CV_SPARS) replaces the fixed QC parameter when set.
DRIFT_FAMILIES <- list(
  loess = list(
    label       = "LOESS",
    nonlinear   = TRUE,
    qc_pred     = function(p) function(x, y, xn) fit_predict_loess(x, y, xn, span = p$loess_qc_span),
    sample_pred = function(p) function(x, y, xn)
      fit_predict_loess(x, y, xn, span = p$loess_sample_span, family = "symmetric"),
    cv_grid     = function(p) list(loess_spans = p$loess_qc_cv_spans),
    cv_desc     = "span"
  ),
  huber = list(
    label       = "Huber",
    nonlinear   = FALSE,
    qc_pred     = function(p) function(x, y, xn) fit_predict_huber(x, y, xn, k = p$huber_qc_k),
    sample_pred = function(p) function(x, y, xn) fit_predict_huber(x, y, xn, k = p$huber_sample_k),
    cv_grid     = function(p) list(huber_ks = p$huber_qc_cv_ks),
    cv_desc     = "k"
  ),
  spline = list(
    label       = "spline",
    nonlinear   = TRUE,
    qc_pred     = function(p) function(x, y, xn) fit_predict_spline(x, y, xn, spar = p$spline_qc_spar),
    sample_pred = function(p) function(x, y, xn) fit_predict_spline(x, y, xn, spar = p$spline_sample_spar),
    cv_grid     = function(p) list(spline_spars = p$spline_qc_cv_spars),
    cv_desc     = "spar"
  )
)

# QC coverage of a batch: share of its Sample and ltQC injections that lie
# between its first and last QC. Samples outside that range can only get a
# held (not fitted) correction, so a batch whose QCs stop early is poorly
# served by a QC-based fit. 0 if the batch has < 2 QC.
qc_coverage <- function(type, inj) {
  qc    <- inj[type == "QC"]
  other <- inj[type %in% c("Sample", "ltQC")]
  if (length(qc) < 2) return(0)
  if (length(other) == 0) return(1)
  mean(other >= min(qc) & other <= max(qc))
}

# The one rule deciding whether a batch gets a QC-based drift fit (used by
# basis = qc, hybrid and auto alike): >= min_qc QC and coverage >= min_coverage.
# Returns TRUE/FALSE with a human-readable reason attribute for the log.
qc_supports_batch <- function(se_b, min_qc, min_coverage) {
  cd   <- colData(se_b)
  n_qc <- sum(cd$QC == "QC")
  cov  <- qc_coverage(cd$QC, as.numeric(cd$Injection_order))
  ok   <- n_qc >= min_qc && cov >= min_coverage
  structure(ok, reason = sprintf("%d QC sample(s) (min %d), QC coverage %.0f%% (min %.0f%%)",
                                 n_qc, min_qc, 100 * cov, 100 * min_coverage))
}

# Broadhurst et al. 2018 (Metabolomics 14:72): "If a nonlinear signal
# correction algorithm is to be used, then it is recommended that at least
# eight pooled QCs samples are used". A batch with fewer QC (but enough for
# qc_supports_batch()) gets a linear Huber fit on its QC instead of LOESS /
# spline / notame_spline; drift=auto offers it only Huber and flat. NULL or 0
# turns the rule off.
qc_allows_nonlinear <- function(se_b, min_qc_nonlinear) {
  is.null(min_qc_nonlinear) || sum(colData(se_b)$QC == "QC") >= min_qc_nonlinear
}
linear_fallback_note <- function(se_b, min_qc_nonlinear)
  sprintf("  Batch %s: %d QC sample(s), fewer than the %d needed for a nonlinear fit -- using QC-based Huber (linear) instead",
          unique(colData(se_b)$Batch), sum(colData(se_b)$QC == "QC"), min_qc_nonlinear)

# basis = "qc": applies correct_fn(se_b) only if qc_supports_batch(); otherwise
# leaves the batch uncorrected (no samples-based fallback).
gate_by_qc_count <- function(se_b, min_qc_per_batch, min_qc_coverage, correct_fn) {
  ok <- qc_supports_batch(se_b, min_qc_per_batch, min_qc_coverage)
  if (!ok) {
    message("  Batch ", unique(colData(se_b)$Batch), ": ", attr(ok, "reason"),
            " — leaving uncorrected (basis=qc)")
    return(se_b)
  }
  correct_fn(se_b)
}

# Dispatch for the drift x basis axes (see R/method_spec.R): returns a
# function(se_b, params) for every combination except drift = "auto", which
# runs across all batches at once (auto_select_drift_correction()) and is
# dispatched directly by run_correction(). `params` is the shared list of
# resolved settings built in notame-workflow.r.
resolve_drift_fn <- function(drift_method, basis) {
  if (drift_method == "notame_spline" && basis == "qc")
    return(function(se_b, p) gate_by_qc_count(se_b, p$min_qc_per_batch, p$min_qc_coverage, function(x) {
      if (qc_allows_nonlinear(x, p$min_qc_nonlinear)) return(process_batch(x))
      message(linear_fallback_note(x, p$min_qc_nonlinear))
      drift_correct_batch(x, DRIFT_FAMILIES$huber$qc_pred(p), "Huber", train_group = "QC", min_obs = 4)
    }))

  fam <- DRIFT_FAMILIES[[drift_method]]
  if (is.null(fam) || !basis %in% c("qc", "samples", "hybrid"))
    stop("No drift-correction dispatch for drift_method='", drift_method, "', basis='", basis, "'")

  # QC-anchored step: per-feature CV over the grid if one is set, else the
  # fixed parameter for every feature. A nonlinear family in a batch with too
  # few QC for it (qc_allows_nonlinear()) uses the Huber settings instead.
  qc_step <- function(se_b, p) {
    f <- fam
    if (f$nonlinear && !qc_allows_nonlinear(se_b, p$min_qc_nonlinear)) {
      message(linear_fallback_note(se_b, p$min_qc_nonlinear))
      f <- DRIFT_FAMILIES$huber
    }
    grid <- f$cv_grid(p)
    if (length(grid[[1]]) > 0)
      do.call(qc_cv_correct_batch, c(list(se_b), grid, list(min_obs = p$min_qc_per_batch)))
    else
      drift_correct_batch(se_b, f$qc_pred(p), f$label, train_group = "QC", min_obs = 4)
  }
  qc_desc <- function(p) {
    if (length(fam$cv_grid(p)[[1]]) > 0)
      paste0("QC-based ", fam$label, ", ", fam$cv_desc, " selected per feature via CV")
    else paste0("QC-based ", fam$label)
  }
  sample_step <- function(se_b, p)
    drift_correct_batch(se_b, fam$sample_pred(p), fam$label, train_group = "Sample",
                        min_obs = p$drift_sample_min_obs)

  switch(basis,
    qc      = function(se_b, p) gate_by_qc_count(se_b, p$min_qc_per_batch, p$min_qc_coverage,
                                             function(x) qc_step(x, p)),
    samples = function(se_b, p) sample_step(se_b, p),
    hybrid  = function(se_b, p)
      hybrid_correct_batch(se_b, label = fam$label,
                           qc_fn = function(x) qc_step(x, p), qc_desc = qc_desc(p),
                           sample_fn = function(x) sample_step(x, p),
                           min_qc_per_batch = p$min_qc_per_batch,
                           min_ltqc_validate = p$min_ltqc_validate,
                           min_qc_coverage = p$min_qc_coverage,
                           validate = p$drift_hybrid_validate)
  )
}


# ─────────────────────────────────────────────────────────────────────────────
# Auto-selected drift correction (drift_method = "auto")
#
# Candidates: LOESS at several spans, Huber at several k, smoothing spline at
# several spar values, plus a "flat" baseline (no correction; its ratio is
# always 1), so "don't correct this batch" competes on equal terms.
#
# QC tier (>= min_qc_per_batch QC): candidates are scored by leave-one-out CV
# on that batch's QC (mean absolute log2 error).
# Samples tier (too few QC, >= min_ltqc_validate ltQC): candidates are fit on
# that batch's biological samples (robust LOESS, >= sample_min_obs points,
# same as the fixed samples fit) and scored by the spread (SD, log2) of the
# batch's ltQC after correction. Spread, not prediction error: ltQC is a
# different material from the samples, so its level never matches a curve fit
# on samples -- only whether the curve flattens ltQC is meaningful. This uses
# ltQC to choose, so ltQC metrics for auto recipes are not fully held-out
# (see ltqc_used_in_selection).
# Neither: the batch is left uncorrected.
#
# Both tiers: a candidate that can't fit a feature is scored as "flat" there
# (that is what applying it does), so every candidate is judged on the same
# features. A batch's score per candidate is the median across features. A
# candidate must beat flat by min_improvement (relative) to be applied.
#
# The family is chosen once per tier by rank across batches; the parameter
# (and whether to correct at all) is chosen per batch. See
# auto_select_drift_correction() below.
# ─────────────────────────────────────────────────────────────────────────────

# All fits happen in log2 space (drift is usually multiplicative, which is
# linear-ish in log space) and return predictions on the raw scale. Callers
# drop non-positive y before calling, so log2() is safe.

# One rule for every fit: the curve is only evaluated within the injection
# range of the points it was fit to. Outside that range (e.g. samples after
# the last QC) the correction is held at the curve's end value -- no
# extrapolation, which can amplify a trend far beyond the data.
clamp_to_range <- function(x_new, x_train) pmin(pmax(x_new, min(x_train)), max(x_train))

# Number of samples a fit on train_idx holds at an end value (for the log).
n_outside_range <- function(inj, train_idx) {
  r <- range(inj[train_idx])
  sum(inj < r[1] | inj > r[2])
}

fit_predict_loess <- function(x_train, y_train, x_new, span, family = "gaussian") {
  fit <- suppressWarnings(
    loess(y ~ x, data = data.frame(x = x_train, y = log2(y_train)), span = span, family = family)
  )
  pred_log <- as.numeric(suppressWarnings(predict(fit, newdata = data.frame(x = clamp_to_range(x_new, x_train)))))
  2^pred_log
}

fit_predict_huber <- function(x_train, y_train, x_new, k) {
  fit <- suppressWarnings(
    MASS::rlm(y ~ x, data = data.frame(x = x_train, y = log2(y_train)),
              psi = MASS::psi.huber, k = k, maxit = 100)
  )
  pred_log <- as.numeric(suppressWarnings(predict(fit, newdata = data.frame(x = clamp_to_range(x_new, x_train)))))
  2^pred_log
}

fit_predict_flat <- function(x_train, y_train, x_new) {
  rep(median(y_train), length(x_new))
}

# Fixed spar, not smooth.spline's own CV: the outer CV / held-out scoring
# already picks between spar values, so an inner CV would be redundant.
fit_predict_spline <- function(x_train, y_train, x_new, spar) {
  fit <- suppressWarnings(smooth.spline(x_train, log2(y_train), spar = spar))
  pred_log <- as.numeric(suppressWarnings(predict(fit, clamp_to_range(x_new, x_train))$y))
  2^pred_log
}

# Builds the candidate list: LOESS at each span, Huber at each k, smoothing
# spline at each spar, plus an optional flat baseline. Uses local() (not a
# plain for loop) so each candidate's closure captures its own
# span/k/spar value rather than the loop variable's final value.
# loess_family = "symmetric" (robust LOESS) for fits on biological samples.
build_drift_candidates <- function(loess_spans, huber_ks, spline_spars = numeric(0), include_flat = TRUE,
                                   loess_family = "gaussian") {
  candidates <- list()
  for (s in loess_spans) {
    candidates[[length(candidates) + 1]] <- local({
      span_val <- s
      list(name = sprintf("loess(span=%.2g)", span_val),
           predict_fn = function(x_train, y_train, x_new)
             fit_predict_loess(x_train, y_train, x_new, span = span_val, family = loess_family))
    })
  }
  for (k in huber_ks) {
    candidates[[length(candidates) + 1]] <- local({
      k_val <- k
      list(name = sprintf("huber(k=%.3g)", k_val),
           predict_fn = function(x_train, y_train, x_new)
             fit_predict_huber(x_train, y_train, x_new, k = k_val))
    })
  }
  for (sp in spline_spars) {
    candidates[[length(candidates) + 1]] <- local({
      spar_val <- sp
      list(name = sprintf("spline(spar=%.2g)", spar_val),
           predict_fn = function(x_train, y_train, x_new)
             fit_predict_spline(x_train, y_train, x_new, spar = spar_val))
    })
  }
  if (include_flat)
    candidates[[length(candidates) + 1]] <- list(name = "flat", predict_fn = fit_predict_flat)
  candidates
}

# Extracts each candidate's family ("loess", "huber", "spline", or "flat")
# from its name, as produced by build_drift_candidates() -- used to group
# per-parameter candidates by family for rank_select_family() below.
candidate_family <- function(candidates) {
  vapply(candidates, function(cand) {
    if (grepl("^loess", cand$name)) "loess"
    else if (grepl("^huber", cand$name)) "huber"
    else if (grepl("^spline", cand$name)) "spline"
    else "flat"
  }, character(1))
}

# Leave-one-out CV score for one feature, one candidate: mean absolute log2
# error |log2(y_i) - log2(pred_i)| across held-out points. Log scale (like
# the fits themselves), so scores are comparable across features with very
# different abundances. Returns NA if the candidate couldn't be evaluated for
# this feature at all (every held-out fit failed).
cv_score_feature <- function(x, y, predict_fn) {
  n <- length(y)
  errs <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    pred <- tryCatch(predict_fn(x[-i], y[-i], x[i]), error = function(e) NA_real_)
    if (length(pred) != 1 || !is.finite(pred) || pred <= 0) next
    errs[i] <- abs(log2(y[i]) - log2(pred))
  }
  if (all(is.na(errs))) return(NA_real_)
  mean(errs, na.rm = TRUE)
}

# Raw per-feature LOO-CV scores for every candidate on train_idx columns --
# NOT aggregated here, so callers can pool rows across multiple batches
# before aggregating (see auto_select_drift_correction()). Returns a
# features x candidates matrix. This is by far the most expensive part of
# drift_method="auto" (features x candidates x held-out points, easily
# 100k+ small fits on real data), so progress is reported periodically --
# a handful of messages at fixed intervals, not a redrawing terminal
# progress bar, since
# this runs inside Docker where output is a flat log rather than a live TTY
# (a \r-redrawing bar would show up as one log line per update instead of
# overwriting in place). progress_label, if given, prefixes each update
# (e.g. the batch name) so multi-batch runs stay distinguishable in the log.
raw_feature_cv_scores <- function(mat, train_idx, inj, candidates, min_obs = 4,
                                   progress_label = NULL) {
  x_tr     <- inj[train_idx]
  n_feat   <- nrow(mat)
  scores   <- matrix(NA_real_, n_feat, length(candidates))
  progress_every <- max(1L, round(n_feat / 10))
  prefix <- if (is.null(progress_label)) "  " else paste0("  ", progress_label, ": ")
  for (i in seq_len(n_feat)) {
    y_tr <- as.numeric(mat[i, train_idx])
    # y_tr > 0: excludes exact-zero abundances (msdial_to_notame()/
    # xcms_to_notame() clamp negative values to 0, not NA) so log2() in
    # fit_predict_loess()/fit_predict_huber() never sees a non-positive input.
    ok <- is.finite(y_tr) & is.finite(x_tr) & y_tr > 0
    if (sum(ok) >= min_obs) {
      xf <- x_tr[ok]; yf <- y_tr[ok]
      for (ci in seq_along(candidates))
        scores[i, ci] <- cv_score_feature(xf, yf, candidates[[ci]]$predict_fn)
    }
    if (i %% progress_every == 0 || i == n_feat)
      message(prefix, "LOO-CV progress: ", round(100 * i / n_feat), "% (", i, "/", n_feat, " features)")
  }
  colnames(scores) <- vapply(candidates, `[[`, character(1), "name")
  scores
}

# Held-out score for one feature, one candidate: fit once on (x_train,
# y_train) (the batch's samples), then measure the spread of the held-out
# points (the batch's ltQC) after correction: SD of log2(y_test) -
# log2(pred). The corrected log value is that difference plus a constant, so
# this is exactly the ltQC SD the correction would leave, and it ignores the
# level difference between ltQC and samples. "flat" scores the uncorrected
# ltQC spread. Needs >= 2 test points (works with 2 ltQC per batch). Returns
# NA if the candidate couldn't be evaluated.
holdout_score_feature <- function(x_train, y_train, x_test, y_test, predict_fn) {
  if (length(y_test) < 2) return(NA_real_)
  pred <- tryCatch(predict_fn(x_train, y_train, x_test), error = function(e) NULL)
  if (is.null(pred) || length(pred) != length(x_test) || any(!is.finite(pred) | pred <= 0)) return(NA_real_)
  sd(log2(y_test) - log2(pred))
}

# Raw per-feature held-out scores for every candidate, fit on train_idx and
# evaluated on test_idx -- same features x candidates matrix shape as
# raw_feature_cv_scores(), same progress-reporting convention. min_obs
# applies to the training side; the test side needs >= 2 finite, positive
# observations.
raw_feature_holdout_scores <- function(mat, train_idx, test_idx, inj, candidates, min_obs = 4,
                                        progress_label = NULL) {
  x_tr   <- inj[train_idx]
  x_te   <- inj[test_idx]
  n_feat <- nrow(mat)
  scores <- matrix(NA_real_, n_feat, length(candidates))
  progress_every <- max(1L, round(n_feat / 10))
  prefix <- if (is.null(progress_label)) "  " else paste0("  ", progress_label, ": ")
  for (i in seq_len(n_feat)) {
    y_tr <- as.numeric(mat[i, train_idx])
    y_te <- as.numeric(mat[i, test_idx])
    ok_tr <- is.finite(y_tr) & is.finite(x_tr) & y_tr > 0
    ok_te <- is.finite(y_te) & is.finite(x_te) & y_te > 0
    if (sum(ok_tr) >= min_obs && sum(ok_te) >= 2) {
      for (ci in seq_along(candidates))
        scores[i, ci] <- holdout_score_feature(x_tr[ok_tr], y_tr[ok_tr], x_te[ok_te], y_te[ok_te],
                                                candidates[[ci]]$predict_fn)
    }
    if (i %% progress_every == 0 || i == n_feat)
      message(prefix, "held-out ltQC progress: ", round(100 * i / n_feat), "% (", i, "/", n_feat, " features)")
  }
  colnames(scores) <- vapply(candidates, `[[`, character(1), "name")
  scores
}

# Per-candidate batch score from a features x candidates score matrix (one
# column must be "flat"). A candidate that couldn't fit a feature leaves it
# uncorrected when applied, so it gets flat's score there; then every
# candidate is the median over the same features (those flat could score).
# Without this, a candidate that fails on the hard features would be judged
# only on the easy ones and look better than it is.
aggregate_candidate_scores <- function(scores) {
  flat <- scores[, "flat"]
  use  <- !is.na(flat)
  agg  <- apply(scores, 2, function(s) {
    s[is.na(s)] <- flat[is.na(s)]
    if (any(use)) median(s[use]) else NA_real_
  })
  list(agg = agg, n_features = sum(use))
}

# Picks the best candidate among allowed_ci; it must beat flat by
# min_improvement (relative), else flat wins. Returns NA if nothing scored.
pick_candidate <- function(agg, allowed_ci, flat_ci, min_improvement) {
  allowed_ci <- allowed_ci[!is.na(agg[allowed_ci])]
  if (length(allowed_ci) == 0) return(NA_integer_)
  best <- allowed_ci[which.min(agg[allowed_ci])]
  if (best != flat_ci && !is.na(agg[flat_ci]) && agg[best] > agg[flat_ci] * (1 - min_improvement))
    return(flat_ci)
  best
}

# Fits predict_fn on train_idx columns (per feature) and applies the
# resulting correction ratio to every column -- same normalisation
# convention as drift_correct_batch()
# (ratio = predicted / training median; a flat/no-op candidate always gives
# ratio == 1 everywhere). Features with fewer than min_obs finite training
# observations, or where the fit errors, are left uncorrected. quiet = TRUE
# suppresses the skip-count message, for trial applications during candidate
# scoring (where printing one line per batch x candidate would be noisy) --
# left FALSE for the final, actually-applied correction.
apply_drift_candidate_to_batch <- function(mat, train_idx, inj, predict_fn, min_obs = 4,
                                            quiet = FALSE, return_counts = FALSE) {
  n_feat    <- nrow(mat)
  n_obs     <- 0L  # skipped: too few finite, positive training values
  n_err     <- 0L  # skipped: fit/predict errored
  x_tr      <- inj[train_idx]
  for (i in seq_len(n_feat)) {
    y_tr <- as.numeric(mat[i, train_idx])
    # y_tr > 0: the converters store negative abundances as 0, and log2() needs > 0.
    ok   <- is.finite(y_tr) & is.finite(x_tr) & y_tr > 0
    if (sum(ok) < min_obs) { n_obs <- n_obs + 1L; next }
    tryCatch({
      ok_inj       <- !is.na(inj)
      pred         <- rep(NA_real_, length(inj))
      pred[ok_inj] <- predict_fn(x_tr[ok], y_tr[ok], inj[ok_inj])
      ratio        <- pred / median(y_tr[ok])
      ratio[is.na(ratio) | ratio <= 0] <- 1
      mat[i, ]     <- mat[i, ] / ratio
    }, error = function(e) { n_err <<- n_err + 1L })
  }
  if (!quiet && n_obs + n_err > 0)
    message("    (", n_obs + n_err, "/", n_feat, " feature(s) skipped: insufficient observations or fit error)")
  if (return_counts) return(list(mat = mat, n_skipped_obs = n_obs, n_skipped_err = n_err))
  mat
}

# Per-feature QC-based drift correction: instead of one span/k shared across
# every feature, evaluates a candidate grid (LOESS spans, Huber k's, or both
# -- whichever of loess_spans/huber_ks is non-empty) via leave-one-out CV on
# QC independently for EACH feature, and uses that feature's own best-scoring
# candidate to fit and apply the correction. Mirrors how notame::correct_drift()
# 's smooth.spline() step auto-selects its own smoothing parameter per feature
# via CV rather than sharing one value dataset-wide.
#
# Deliberately different from auto_select_drift_correction(), which pools
# evidence across features WITHIN a batch to pick one shared winner for that
# batch (batches themselves are never pooled together, each selects
# independently) -- this is intentionally per-feature instead. That's safe
# specifically because it only ever runs on QC: QC points are pure technical
# replicates, so a flexible per-feature fit has nothing biological to
# overfit, unlike a samples-based fit would (see the "Fixed-parameter drift
# correction" notes above) -- which is why this isn't offered for the QC-free tier.
#
# Reuses raw_feature_cv_scores() (the same features x candidates LOO-CV
# machinery auto_select_drift_correction() uses) but picks a winner per row
# (per feature) instead of pooling scores across rows into one dataset-wide
# choice.
qc_cv_correct_batch <- function(se_b, loess_spans = numeric(0), huber_ks = numeric(0),
                                 spline_spars = numeric(0), min_obs = 4) {
  inj    <- check_finite_injection_order(se_b)
  mat    <- assay(se_b, 1)
  cd     <- colData(se_b)
  qc_idx <- which(cd$QC == "QC")
  batch  <- unique(cd$Batch)
  n_feat <- nrow(mat)

  candidates <- build_drift_candidates(loess_spans, huber_ks, spline_spars, include_flat = FALSE)
  cand_names <- vapply(candidates, `[[`, character(1), "name")

  message("  Batch ", batch, ": ", length(qc_idx), " QC sample(s), ", n_feat,
          " features -- per-feature CV selection over: ", paste(cand_names, collapse = ", "))

  scores <- raw_feature_cv_scores(mat, qc_idx, inj, candidates, min_obs = min_obs,
                                   progress_label = paste0("Batch ", batch))

  n_skipped_qc  <- 0L
  n_skipped_err <- 0L
  winner_counts <- integer(length(candidates))

  for (i in seq_len(nrow(mat))) {
    if (all(is.na(scores[i, ]))) { n_skipped_qc <- n_skipped_qc + 1L; next }

    winner <- which.min(scores[i, ])

    y_qc <- as.numeric(mat[i, qc_idx])
    x_qc <- inj[qc_idx]
    ok   <- is.finite(y_qc) & y_qc > 0

    tryCatch({
      ok_inj       <- !is.na(inj)
      pred         <- rep(NA_real_, length(inj))
      pred[ok_inj] <- candidates[[winner]]$predict_fn(x_qc[ok], y_qc[ok], inj[ok_inj])
      med_qc       <- median(y_qc[ok])
      ratio        <- pred / med_qc
      ratio[is.na(ratio) | ratio <= 0] <- 1
      mat[i, ]     <- mat[i, ] / ratio
      winner_counts[winner] <- winner_counts[winner] + 1L
    }, error = function(e) { n_skipped_err <<- n_skipped_err + 1L })
  }

  n_corrected <- n_feat - n_skipped_qc - n_skipped_err
  message("  Batch ", batch, ": drift-corrected ", n_corrected, "/", n_feat, " features",
          if (n_skipped_qc  > 0) paste0(" | ", n_skipped_qc,  " skipped (insufficient QC observations)") else "",
          if (n_skipped_err > 0) paste0(" | ", n_skipped_err, " skipped (fit error)") else "",
          if (n_outside_range(inj, qc_idx) > 0)
            paste0(" | ", n_outside_range(inj, qc_idx), " sample(s) outside the QC range: correction held at the end value")
          else "")
  message("  Batch ", batch, ": per-feature candidate selection: ",
          paste(cand_names, winner_counts, sep = "=", collapse = ", "))

  assay(se_b, 1, withDimnames = FALSE) <- mat
  se_b
}

# Classifies each batch into a tier, same rule as hybrid_correct_batch():
# "qc" (qc_supports_batch()), "sample" (no QC support but >= min_ltqc_validate
# ltQC), or "none".
classify_drift_tier <- function(se_b, min_qc_per_batch, min_ltqc_validate, min_qc_coverage = 0) {
  cd <- colData(se_b)
  if (qc_supports_batch(se_b, min_qc_per_batch, min_qc_coverage)) return("qc")
  if (sum(cd$QC == "ltQC") >= min_ltqc_validate) return("sample")
  "none"
}

# Picks ONE family (loess/huber/spline) to restrict the per-batch candidate
# search to, pooling evidence across every eligible batch via RANK, not raw
# score magnitude -- specifically to avoid two dominance failure modes a
# magnitude-based pool would have: a high-noise batch's inflated absolute
# scores swamping a clean batch's more reliable but smaller-magnitude signal,
# and a batch with more evaluable features implicitly getting more "votes"
# than a smaller/noisier one just by contributing more raw values. Per batch,
# each family is reduced to its own best-achievable score there (min across
# that family's own parameter grid, using the same per-batch
# median-across-features aggregate the unrestricted per-batch selection
# already uses); those per-batch family-bests are then ranked 1st/2nd/3rd
# within that batch, and ranks (not the underlying scores) are averaged
# across batches -- so every batch contributes exactly one vote, regardless
# of its own noise level or feature count, same principle as a Friedman-style
# rank-sum comparison across blocks. "flat" is excluded -- it isn't a family
# to lock the search to, it's a baseline that stays available regardless of
# which family wins (see select_qc_candidate_per_batch()/
# select_sample_candidate_per_batch()'s use of this function's result).
#
# agg_by_batch: list of per-candidate aggregate-score vectors, one per
# eligible batch, all using the same candidates/order. families:
# candidate_family(candidates) for that same candidate list. Returns the
# winning family name, or NA if no batch had usable evidence for more than
# one family (nothing to lock to -- caller should fall back to unrestricted).
rank_select_family <- function(agg_by_batch, families) {
  fam_levels <- setdiff(unique(families), "flat")
  if (length(fam_levels) <= 1) return(if (length(fam_levels) == 1) fam_levels else NA_character_)

  rank_sums <- setNames(numeric(length(fam_levels)), fam_levels)
  n_votes   <- setNames(integer(length(fam_levels)), fam_levels)

  for (agg in agg_by_batch) {
    fam_best <- vapply(fam_levels, function(f) {
      v <- agg[families == f]
      if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE)
    }, numeric(1))
    if (all(is.na(fam_best))) next
    fam_rank <- rank(fam_best, ties.method = "average", na.last = "keep")
    for (f in fam_levels) {
      if (!is.na(fam_rank[f])) {
        rank_sums[f] <- rank_sums[f] + fam_rank[f]
        n_votes[f]   <- n_votes[f] + 1L
      }
    }
  }
  if (all(n_votes == 0)) return(NA_character_)
  avg_rank <- ifelse(n_votes > 0, rank_sums / n_votes, Inf)
  names(avg_rank)[which.min(avg_rank)]
}

# For EACH batch in `eligible_idx` (indices into `batches`) independently:
# evaluates every candidate via per-feature LOO-CV on that batch's own QC
# data, aggregates by median, and picks that batch's own best-scoring
# candidate. No evidence is borrowed from other batches -- deliberately, per
# the same reasoning as hybrid_correct_batch()'s per-batch tier
# decision: each batch's own correction should draw only on its own
# evidence, not a shared pooled estimate that could mask a batch behaving
# differently from the rest.
# Returns list(winners=, log=): winners is a list of winners, one per entry
# in eligible_idx (NULL for a batch where no candidate could be evaluated --
# too few QC observations per feature); log is a data.frame with one row per
# (batch, candidate) -- batch, tier, candidate, score_method, prediction_score,
# ltqc_dratio, selected -- for the caller to save alongside the corrected
# output (see notame-workflow.r's per-method output writing), so the
# reasoning behind each batch's choice survives past the console log.
# Also prints, per batch and candidate, that batch's ltQC/Sample D-ratio --
# informational only, does not affect selection: LOO-CV on QC is already a
# legitimate, non-circular criterion, so D-ratio here is only a sanity-check
# cross-reference (same reasoning as ltqc_permanova_* alongside
# qc_permanova_* in qc_metrics.R -- if LOO-CV improves but D-ratio disagrees,
# that disagreement is itself worth noticing, not something to average away).
select_qc_candidate_per_batch <- function(batches, batch_names, eligible_idx, candidates, min_cv_obs,
                                          min_improvement = 0, min_qc_nonlinear = 0) {
  if (length(eligible_idx) == 0) return(list(winners = list(), log = NULL))

  message("==> QC-based batches (", length(eligible_idx), "): evaluating ",
          length(candidates), " drift-correction candidate(s) via LOO-CV on QC, per batch")

  families <- candidate_family(candidates)
  flat_ci  <- which(families == "flat")
  linear_ci <- which(families %in% c("huber", "flat"))

  # --- Pass 1: compute each batch's scores once (no winner decided yet) ---
  # A batch with fewer than min_qc_nonlinear QC is scored on Huber and flat
  # only (qc_allows_nonlinear()); its nonlinear candidates stay NA.
  batch_data <- vector("list", length(eligible_idx))
  for (row in seq_along(eligible_idx)) {
    bi     <- eligible_idx[row]
    se_b   <- batches[[bi]]
    qc_idx <- which(colData(se_b)$QC == "QC")
    inj    <- as.numeric(colData(se_b)$Injection_order)
    linear_only <- !qc_allows_nonlinear(se_b, min_qc_nonlinear)
    eval_ci <- if (linear_only) linear_ci else seq_along(candidates)
    if (linear_only)
      message("  Batch ", batch_names[bi], ": ", length(qc_idx), " QC sample(s), fewer than the ",
              min_qc_nonlinear, " needed for a nonlinear fit -- Huber and flat only")

    cv_scores <- raw_feature_cv_scores(assay(se_b, 1), qc_idx, inj, candidates[eval_ci],
                                        min_obs = min_cv_obs,
                                        progress_label = paste0("Batch ", batch_names[bi]))
    sc  <- aggregate_candidate_scores(cv_scores)
    agg <- setNames(rep(NA_real_, length(candidates)), vapply(candidates, `[[`, character(1), "name"))
    agg[eval_ci] <- sc$agg
    message("  Batch ", batch_names[bi], ": candidates compared on ", sc$n_features, " feature(s)")

    qc_dratios <- rep(NA_real_, length(candidates))
    qc_dratios[eval_ci] <- vapply(candidates[eval_ci], function(cand) {
      mat_trial <- apply_drift_candidate_to_batch(assay(se_b, 1), qc_idx, inj,
                                                    cand$predict_fn, min_obs = min_cv_obs,
                                                    quiet = TRUE)
      se_trial <- se_b
      assay(se_trial, 1, withDimnames = FALSE) <- mat_trial
      eval_ltqc_dratio(se_trial)
    }, numeric(1))

    batch_data[[row]] <- list(bi = bi, agg = agg, dratios = qc_dratios, linear_only = linear_only)
  }

  # --- Family lock: rank-pooled across the eligible batches that may use
  # every family (Huber-only batches don't vote) ---
  voters <- !vapply(batch_data, `[[`, logical(1), "linear_only")
  if (!all(voters))
    message("==> QC-tier: ", sum(!voters), " batch(es) with fewer than ", min_qc_nonlinear,
            " QC use Huber or flat",
            if (any(voters)) paste0("; the family lock is decided by the other ", sum(voters)) else "")
  locked_family <- rank_select_family(lapply(batch_data[voters], `[[`, "agg"), families)
  if (!any(voters)) {
    # nothing to lock: every batch is already restricted to Huber + flat
  } else if (is.na(locked_family)) {
    message("==> QC-tier: no family could be ranked ",
            "(only one family in the grid, or no usable evidence) -- leaving search unrestricted")
  } else {
    message("==> QC-tier family lock: '", locked_family, "' (rank-sum across ",
            sum(voters), " batch(es)) -- restricting their per-batch search to this family + flat")
  }

  # --- Pass 2: pick each batch's own winner, restricted to the locked family if any ---
  winners  <- vector("list", length(eligible_idx))
  names(winners) <- batch_names[eligible_idx]
  log_rows <- list()

  for (row in seq_along(eligible_idx)) {
    bi      <- batch_data[[row]]$bi
    agg     <- batch_data[[row]]$agg
    qc_dratios <- batch_data[[row]]$dratios

    allowed_ci <- if (batch_data[[row]]$linear_only) linear_ci
                  else if (!is.na(locked_family)) which(families %in% c(locked_family, "flat"))
                  else seq_along(candidates)
    winner_ci  <- pick_candidate(agg, allowed_ci, flat_ci, min_improvement)

    for (ci in seq_along(candidates)) {
      message("    Batch ", batch_names[bi], ": ", candidates[[ci]]$name, ": LOO-CV score = ",
              if (is.na(agg[ci])) "NA" else signif(agg[ci], 4),
              ", ltQC/Sample D-ratio = ",
              if (is.na(qc_dratios[ci])) "NA (no ltQC available)" else round(qc_dratios[ci], 4))
      log_rows[[length(log_rows) + 1]] <- data.frame(
        batch = batch_names[bi], tier = "qc", candidate = candidates[[ci]]$name, family = families[ci],
        score_method = "loocv_qc_abs_log2", prediction_score = agg[ci], ltqc_dratio = qc_dratios[ci],
        selected = !is.na(winner_ci) && ci == winner_ci,
        stringsAsFactors = FALSE
      )
    }

    if (is.na(winner_ci)) {
      message("  Batch ", batch_names[bi], ": no candidate could be evaluated",
              " (too few QC observations per feature, or none in the locked family)")
      next
    }
    winner <- candidates[[winner_ci]]
    message("  Batch ", batch_names[bi], ": selected ", winner$name,
            " (LOO-CV score = ", signif(agg[winner_ci], 4), "; flat = ", signif(agg[flat_ci], 4), ")")
    winners[[row]] <- winner
  }
  list(winners = winners, log = do.call(rbind, log_rows))
}

# Same idea as select_qc_candidate_per_batch(), for the samples-based tier:
# for EACH batch in `eligible_idx` independently, fits every candidate on
# that batch's own Sample rows (min_obs per feature, robust LOESS) and scores
# it by the spread of that batch's ltQC after correction
# (holdout_score_feature()). ltQC is never used for fitting, only to score.
#
# Not D-ratio: a candidate can improve D-ratio just by over-smoothing the
# Sample data it was fit on (shrinking MAD(Sample)); ltQC spread can't be
# gamed that way. D-ratio is still computed and logged, informational only.
#
# `eligible_idx` should already be restricted to batches with >= 2 ltQC
# (AUTO_MIN_LTQC_VALIDATE). Returns list(winners=, log=), same shape as
# select_qc_candidate_per_batch().
select_sample_candidate_per_batch <- function(batches, batch_names, eligible_idx, candidates, min_obs,
                                              min_improvement = 0) {
  if (length(eligible_idx) == 0) return(list(winners = list(), log = NULL))

  message("==> QC-free batches (", length(eligible_idx), "): evaluating ",
          length(candidates), " candidate(s) (fit on samples) by ltQC spread after correction,",
          " per batch")

  families <- candidate_family(candidates)
  flat_ci  <- which(families == "flat")

  # --- Pass 1: compute each batch's scores once (no winner decided yet) ---
  batch_data <- vector("list", length(eligible_idx))
  for (row in seq_along(eligible_idx)) {
    bi         <- eligible_idx[row]
    se_b       <- batches[[bi]]
    sample_idx <- which(colData(se_b)$QC == "Sample")
    ltqc_idx   <- which(colData(se_b)$QC == "ltQC")
    inj        <- as.numeric(colData(se_b)$Injection_order)

    holdout_scores <- raw_feature_holdout_scores(assay(se_b, 1), sample_idx, ltqc_idx, inj, candidates,
                                                  min_obs = min_obs,
                                                  progress_label = paste0("Batch ", batch_names[bi]))
    sc  <- aggregate_candidate_scores(holdout_scores)
    agg <- sc$agg
    message("  Batch ", batch_names[bi], ": candidates compared on ", sc$n_features, " feature(s)")

    dratios <- vapply(candidates, function(cand) {
      mat_trial <- apply_drift_candidate_to_batch(assay(se_b, 1), sample_idx, inj,
                                                    cand$predict_fn, min_obs = min_obs, quiet = TRUE)
      se_trial <- se_b
      assay(se_trial, 1, withDimnames = FALSE) <- mat_trial
      eval_ltqc_dratio(se_trial)
    }, numeric(1))

    batch_data[[row]] <- list(bi = bi, agg = agg, dratios = dratios)
  }

  # --- Family lock: rank-pooled across all eligible batches ---
  locked_family <- rank_select_family(lapply(batch_data, `[[`, "agg"), families)
  if (is.na(locked_family)) {
    message("==> Samples-tier: no family could be ranked ",
            "(only one family in the grid, or no usable evidence) -- leaving search unrestricted")
  } else {
    message("==> Samples-tier family lock: '", locked_family, "' (rank-sum across ",
            length(eligible_idx), " batch(es)) -- restricting per-batch search to this family + flat")
  }

  # --- Pass 2: pick each batch's own winner, restricted to the locked family if any ---
  winners  <- vector("list", length(eligible_idx))
  names(winners) <- batch_names[eligible_idx]
  log_rows <- list()

  for (row in seq_along(eligible_idx)) {
    bi      <- batch_data[[row]]$bi
    agg     <- batch_data[[row]]$agg
    dratios <- batch_data[[row]]$dratios

    allowed_ci <- if (!is.na(locked_family)) which(families %in% c(locked_family, "flat")) else seq_along(candidates)
    winner_ci  <- pick_candidate(agg, allowed_ci, flat_ci, min_improvement)

    for (ci in seq_along(candidates)) {
      message("    Batch ", batch_names[bi], ": ", candidates[[ci]]$name, ": ltQC log2 SD after correction = ",
              if (is.na(agg[ci])) "NA" else signif(agg[ci], 4),
              ", ltQC/Sample D-ratio = ",
              if (is.na(dratios[ci])) "NA" else round(dratios[ci], 4))
      log_rows[[length(log_rows) + 1]] <- data.frame(
        batch = batch_names[bi], tier = "sample", candidate = candidates[[ci]]$name, family = families[ci],
        score_method = "ltqc_log2_sd", prediction_score = agg[ci], ltqc_dratio = dratios[ci],
        selected = !is.na(winner_ci) && ci == winner_ci,
        stringsAsFactors = FALSE
      )
    }

    if (is.na(winner_ci)) {
      message("  Batch ", batch_names[bi], ": no candidate's ltQC spread could be computed",
              " (or none in the locked family)")
      next
    }
    winner <- candidates[[winner_ci]]
    message("  Batch ", batch_names[bi], ": selected ", winner$name,
            " (ltQC log2 SD = ", signif(agg[winner_ci], 4), "; flat = ", signif(agg[flat_ci], 4), ")")
    winners[[row]] <- winner
  }
  list(winners = winners, log = do.call(rbind, log_rows))
}

# Two decisions are made at two different grains, deliberately -- not one
# pooled decision and not one fully per-batch decision:
#
#   1. WHICH FAMILY (loess/huber/spline) -- pooled across all eligible
#      batches in a tier, via rank_select_family()'s rank-sum (not raw score
#      magnitude, which would let a high-noise or feature-rich batch dominate
#      the pool). This is a coarse, dataset-level question -- "which curve
#      shape generally suits this study's drift" -- where pooling gives real
#      statistical power the alternative (deciding it from one batch's own
#      often-modest QC/ltQC count) wouldn't have. It also keeps every
#      batch's residual noise the same qualitative shape going into the
#      batch-correction step, not just matched magnitude (which ComBat's own
#      variance-equalisation step already handles regardless).
#   2. WHICH PARAMETER within that family, and WHETHER to apply anything at
#      all -- still decided independently per batch, from that batch's own
#      evidence only (LOO-CV on its own QC, or ltQC spread after correction
#      on its own samples), never borrowed from other batches. This is the
#      fine-grained, batch-level question -- "how much should THIS batch be
#      smoothed" -- where per-batch data genuinely differs (QC count, noise
#      level, how much drift is actually present), so forcing one shared
#      answer here would be the wrong kind of pooling. "flat" (no-op) stays
#      available to every batch regardless of which family won, so a batch
#      that doesn't need correction can still say so.
#
# `basis` controls which batches are eligible to select (and receive) their
# own candidate:
#   "hybrid"  -- batches are tiered by QC/ltQC coverage (classify_drift_tier());
#                QC-tier batches each independently select from the
#                QC-anchored candidates, sample-tier batches each
#                independently select from the samples-based candidates. A
#                "none"-tier batch (insufficient QC AND ltQC) is left
#                uncorrected.
#   "qc"      -- every batch with >= min_qc_per_batch QC independently
#                selects (and receives) its own QC-anchored candidate; no
#                samples-based selection is attempted at all. Batches below
#                the threshold are left uncorrected, with no samples-based
#                fallback -- this is what makes basis="qc" strictly QC-only,
#                unlike "hybrid".
#   "samples" -- every batch with >= min_ltqc_validate ltQC independently
#                selects (and receives) its own samples-based candidate,
#                scored by ltQC spread after correction. A batch below
#                that threshold has no held-out evidence to select from at
#                all and is left uncorrected (there is no shared winner
#                from other batches to fall back on).
auto_select_drift_correction <- function(data,
                                          basis               = c("hybrid", "qc", "samples"),
                                          loess_spans        = c(0.5, 0.75, 0.9),
                                          huber_ks            = c(1.0, 1.345, 2.0),
                                          spline_spars        = c(0.4, 0.6, 0.8),
                                          sample_loess_spans  = c(0.3, 0.6, 0.9),
                                          sample_huber_ks     = c(1.0, 1.345, 2.0),
                                          sample_spline_spars = c(0.5, 0.7, 0.9),
                                          min_qc_per_batch    = 4,
                                          min_ltqc_validate   = 3,
                                          min_cv_obs          = 4,
                                          sample_min_obs      = 10,
                                          min_improvement     = 0.05,
                                          min_qc_coverage     = 0,
                                          min_qc_nonlinear    = 0) {
  basis   <- match.arg(basis)
  batches <- split_by_batch(data)
  batch_names <- vapply(batches, function(se_b) as.character(unique(colData(se_b)$Batch)), character(1))
  n_qc   <- vapply(batches, function(se_b) sum(colData(se_b)$QC == "QC"), integer(1))
  n_ltqc <- vapply(batches, function(se_b) sum(colData(se_b)$QC == "ltQC"), integer(1))

  tiers <- NULL
  if (basis == "hybrid") {
    tiers <- vapply(batches, classify_drift_tier, character(1),
                     min_qc_per_batch = min_qc_per_batch, min_ltqc_validate = min_ltqc_validate,
                     min_qc_coverage = min_qc_coverage)
    for (bi in seq_along(batches))
      message("  Batch ", batch_names[bi], ": tier = ", tiers[bi], " (",
              attr(qc_supports_batch(batches[[bi]], min_qc_per_batch, min_qc_coverage), "reason"), ")")
    qc_eligible_idx     <- which(tiers == "qc")
    qc_apply_idx        <- qc_eligible_idx
    sample_eligible_idx <- which(tiers == "sample")
    sample_apply_idx    <- sample_eligible_idx
  } else if (basis == "qc") {
    qc_ok <- lapply(batches, qc_supports_batch, min_qc = min_qc_per_batch, min_coverage = min_qc_coverage)
    qc_eligible_idx     <- which(vapply(qc_ok, isTRUE, logical(1)))
    qc_apply_idx        <- qc_eligible_idx
    sample_eligible_idx <- integer(0)
    sample_apply_idx    <- integer(0)
    for (bi in seq_along(batches))
      message("  Batch ", batch_names[bi], ": ", attr(qc_ok[[bi]], "reason"),
              if (bi %in% qc_eligible_idx) "" else " — leaving uncorrected")
  } else {  # basis == "samples"
    qc_eligible_idx     <- integer(0)
    qc_apply_idx        <- integer(0)
    sample_eligible_idx <- which(n_ltqc >= min_ltqc_validate)
    sample_apply_idx    <- sample_eligible_idx  # per-batch: only batches that selected for themselves
    for (bi in seq_along(batches))
      message("  Batch ", batch_names[bi], ": ", n_ltqc[bi], " ltQC sample(s) (",
              if (bi %in% sample_eligible_idx) paste0(">= ", min_ltqc_validate, ", selects its own candidate")
              else paste0("< ", min_ltqc_validate, ", left uncorrected"), ")")
  }

  qc_candidates <- build_drift_candidates(loess_spans, huber_ks, spline_spars, include_flat = TRUE)
  qc_result  <- select_qc_candidate_per_batch(batches, batch_names, qc_eligible_idx, qc_candidates, min_cv_obs,
                                               min_improvement, min_qc_nonlinear)
  qc_winners <- qc_result$winners

  sample_candidates <- build_drift_candidates(sample_loess_spans, sample_huber_ks, sample_spline_spars,
                                               include_flat = TRUE, loess_family = "symmetric")
  sample_result  <- select_sample_candidate_per_batch(batches, batch_names, sample_eligible_idx,
                                                        sample_candidates, sample_min_obs, min_improvement)
  sample_winners <- sample_result$winners

  # --- Apply each batch's own selected candidate ---
  message("==> Applying selected method(s) per batch")
  for (bi in seq_along(batches)) {
    se_b <- batches[[bi]]
    qc_winner     <- qc_winners[[match(bi, qc_eligible_idx)]]
    sample_winner <- sample_winners[[match(bi, sample_eligible_idx)]]
    if (bi %in% qc_apply_idx && !is.null(qc_winner)) {
      qc_idx <- which(colData(se_b)$QC == "QC")
      n_held <- n_outside_range(as.numeric(colData(se_b)$Injection_order), qc_idx)
      message("  Batch ", batch_names[bi], ": applying ", qc_winner$name, " (QC-based)",
              if (n_held > 0) paste0("; ", n_held, " sample(s) outside the QC range held at the end value") else "")
      mat <- apply_drift_candidate_to_batch(assay(se_b, 1), qc_idx,
                                             as.numeric(colData(se_b)$Injection_order),
                                             qc_winner$predict_fn, min_obs = min_cv_obs)
      assay(se_b, 1, withDimnames = FALSE) <- mat
    } else if (bi %in% sample_apply_idx && !is.null(sample_winner)) {
      message("  Batch ", batch_names[bi], ": applying ", sample_winner$name,
              " (QC-free, fit on samples)")
      sample_idx <- which(colData(se_b)$QC == "Sample")
      mat <- apply_drift_candidate_to_batch(assay(se_b, 1), sample_idx,
                                             as.numeric(colData(se_b)$Injection_order),
                                             sample_winner$predict_fn, min_obs = sample_min_obs)
      assay(se_b, 1, withDimnames = FALSE) <- mat
    } else {
      reason <- if (basis == "hybrid") {
        if (tiers[bi] == "none") "insufficient QC and ltQC" else "no candidate selected"
      } else if (basis == "qc") {
        if (!(bi %in% qc_eligible_idx)) "insufficient QC" else "no candidate selected"
      } else {
        "no candidate selected"
      }
      message("  Batch ", batch_names[bi], ": leaving uncorrected (", reason, ")")
    }
    batches[[bi]] <- se_b
  }

  list(batches = batches, log = do.call(rbind, list(qc_result$log, sample_result$log)))
}
