# ─────────────────────────────────────────────────────────────────────────────
# Within-batch drift correction, per feature and per batch.
# Entry points: resolve_drift_fn() (fixed drift_method x basis, applied to each
# batch from split_by_batch()) and auto_select_drift_correction() (drift = auto).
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


# notame cubic spline drift correction (notame::correct_drift()).
# notame extrapolates past the first/last QC. To match clamp_to_range(), each
# sample outside the QC range gets the nearest QC's correction factor
# (corrected / original) instead.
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
# Per feature: fit injection order -> log2 abundance through the training
# group, then divide every sample by predicted / median(training values).
# Families differ only in the curve (fit_predict_*() below):
#   loess  -- local, flexible. Samples-based fits use robust family = "symmetric".
#   huber  -- one robust straight line (MASS::rlm). Rigid, but stable with few QC.
#   spline -- smoothing spline at a fixed spar. No robust mode, hence the
#             higher default spar for samples-based fits.
# Training group: QC (technical replicates, >= 4 values per feature), or
# biological samples for batches without usable QC. Samples rely on randomised
# run order and are far noisier, so they need more points
# (DRIFT_SAMPLE_MIN_OBS) and smoother defaults.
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
#   1. qc_supports_batch() -> qc_fn (QC-anchored, can't remove biology).
#   2. else if validate = FALSE -> sample_fn.
#   3. else if >= min_ltqc_validate ltQC -> trial sample_fn, kept only if the
#      ltQC/Sample D-ratio (MAD(ltQC)/MAD(Sample)) drops. D-ratio, not ltQC RSD,
#      because removing real drift also shrinks Sample spread. ltQC drives the
#      choice, so its metrics are not fully held-out (ltqc_used_in_selection).
#   4. else leave the batch uncorrected.
hybrid_correct_batch <- function(se_b, label, qc_fn, qc_desc, sample_fn,
                                 min_qc_per_batch, min_ltqc_validate, validate = TRUE,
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

# Per-family builders for resolve_drift_fn(): the QC and samples predict_fn from
# `params`, and the per-feature CV grid that replaces the fixed QC parameter
# when non-empty.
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

# Share of a batch's Sample and ltQC injections between its first and last QC.
# Samples outside that range only get a held (not fitted) correction, so a
# batch whose QCs stop early is poorly served by a QC fit. 0 if < 2 QC.
qc_coverage <- function(type, inj) {
  qc    <- inj[type == "QC"]
  other <- inj[type %in% c("Sample", "ltQC")]
  if (length(qc) < 2) return(0)
  if (length(other) == 0) return(1)
  mean(other >= min(qc) & other <= max(qc))
}

# The one rule for whether a batch gets a QC-based fit (basis qc, hybrid and
# auto): >= min_qc QC and coverage >= min_coverage. Returns TRUE/FALSE with a
# "reason" attribute for the log.
qc_supports_batch <- function(se_b, min_qc, min_coverage) {
  cd   <- colData(se_b)
  n_qc <- sum(cd$QC == "QC")
  cov  <- qc_coverage(cd$QC, as.numeric(cd$Injection_order))
  ok   <- n_qc >= min_qc && cov >= min_coverage
  structure(ok, reason = sprintf("%d QC sample(s) (min %d), QC coverage %.0f%% (min %.0f%%)",
                                 n_qc, min_qc, 100 * cov, 100 * min_coverage))
}

# Broadhurst et al. 2018 (Metabolomics 14:72) recommend >= 8 pooled QC for a
# nonlinear correction. A batch with fewer QC that still passes
# qc_supports_batch() gets a linear Huber QC fit instead of LOESS / spline /
# notame_spline; drift = auto offers it only Huber and flat. NULL or 0 = off.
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

# Returns function(se_b, params) for a drift_method x basis pair (see
# R/method_spec.R). Not for drift = "auto", which needs all batches at once:
# run_correction() calls auto_select_drift_correction() directly.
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

  # Per-feature CV over the grid if one is set, else the fixed parameter.
  # Nonlinear families fall back to Huber per qc_allows_nonlinear().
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
# Candidates: LOESS spans, Huber k values and spline spar values, plus "flat"
# (no correction, ratio 1), so "don't correct" competes on equal terms.
# QC tier (qc_supports_batch()): scored by leave-one-out CV on the batch's QC
# (mean absolute log2 error).
# Samples tier (no QC support, >= min_ltqc_validate ltQC): fit on the batch's
# samples, scored by the SD (log2) of its ltQC after correction. Spread, not
# prediction error: ltQC is a different material, so its level never matches
# a curve fit on samples. ltQC drives the choice, so ltQC metrics for auto
# recipes are not fully held-out (ltqc_used_in_selection).
# Neither tier: left uncorrected.
# Scoring: aggregate_candidate_scores(); a candidate must beat flat by
# min_improvement (relative). Family vs parameter choice: see
# auto_select_drift_correction().
# ─────────────────────────────────────────────────────────────────────────────

# All fits work in log2 (drift is usually multiplicative) and return
# predictions on the raw scale. Callers must drop y <= 0 first: the converters
# store negative abundances as 0, and log2() needs y > 0.

# Every fit is evaluated only within the injection range of its training
# points; outside it (e.g. samples after the last QC) the correction is held
# at the curve's end value. No extrapolation: it can amplify a trend far
# beyond the data.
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

# Fixed spar, not smooth.spline's own CV: spar is a setting or is picked by
# the outer CV / held-out scoring, so an inner CV would be redundant.
fit_predict_spline <- function(x_train, y_train, x_new, spar) {
  fit <- suppressWarnings(smooth.spline(x_train, log2(y_train), spar = spar))
  pred_log <- as.numeric(suppressWarnings(predict(fit, clamp_to_range(x_new, x_train))$y))
  2^pred_log
}

# Candidates: LOESS per span, Huber per k, spline per spar, plus optional
# flat. local() makes each closure capture its own value, not the loop
# variable's last one. loess_family = "symmetric" for fits on samples.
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

# Family of each candidate ("loess", "huber", "spline" or "flat"), parsed
# from the names build_drift_candidates() gives.
candidate_family <- function(candidates) {
  vapply(candidates, function(cand) {
    if (grepl("^loess", cand$name)) "loess"
    else if (grepl("^huber", cand$name)) "huber"
    else if (grepl("^spline", cand$name)) "spline"
    else "flat"
  }, character(1))
}

# LOO-CV score of one candidate on one feature: mean |log2(y_i) - log2(pred_i)|
# over held-out points. Log scale keeps scores comparable across abundances.
# NA if every held-out fit failed.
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

# Per-feature LOO-CV scores on the train_idx columns: a features x candidates
# matrix. Not aggregated: callers aggregate per batch
# (aggregate_candidate_scores()) or pick per feature (qc_cv_correct_batch()).
# The costliest step of drift = auto (100k+ small fits), so it logs progress
# every 10% as plain lines: Docker logs are not a TTY, so a \r progress bar
# would print one line per update.
raw_feature_cv_scores <- function(mat, train_idx, inj, candidates, min_obs = 4,
                                   progress_label = NULL) {
  x_tr     <- inj[train_idx]
  n_feat   <- nrow(mat)
  scores   <- matrix(NA_real_, n_feat, length(candidates))
  progress_every <- max(1L, round(n_feat / 10))
  prefix <- if (is.null(progress_label)) "  " else paste0("  ", progress_label, ": ")
  for (i in seq_len(n_feat)) {
    y_tr <- as.numeric(mat[i, train_idx])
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

# Held-out score of one candidate on one feature: fit on the training points
# (samples), then SD of log2(y_test) - log2(pred) over the test points (ltQC).
# The corrected log value is that difference plus a constant, so this is the
# ltQC SD left after correction, whatever the ltQC/sample level difference.
# "flat" gives the uncorrected spread. Needs >= 2 test points; else NA.
holdout_score_feature <- function(x_train, y_train, x_test, y_test, predict_fn) {
  if (length(y_test) < 2) return(NA_real_)
  pred <- tryCatch(predict_fn(x_train, y_train, x_test), error = function(e) NULL)
  if (is.null(pred) || length(pred) != length(x_test) || any(!is.finite(pred) | pred <= 0)) return(NA_real_)
  sd(log2(y_test) - log2(pred))
}

# Like raw_feature_cv_scores(), but fit on train_idx and scored on test_idx
# (holdout_score_feature()). min_obs is for the training side; the test side
# needs >= 2 finite, positive values.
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

# Per-candidate batch score from a features x candidates matrix (needs a
# "flat" column): the median over the features flat could score. Where a
# candidate couldn't fit a feature it gets flat's score, since applying it
# leaves that feature uncorrected. Otherwise a candidate that fails on hard
# features would be judged only on easy ones and look better than it is.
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

# Fits predict_fn per feature on the train_idx columns and divides every
# column by predicted / median(training values); flat gives ratio 1. Features
# with < min_obs finite, positive training values, or whose fit errors, stay
# uncorrected. quiet = TRUE silences the skip count (for trial fits).
apply_drift_candidate_to_batch <- function(mat, train_idx, inj, predict_fn, min_obs = 4,
                                            quiet = FALSE, return_counts = FALSE) {
  n_feat    <- nrow(mat)
  n_obs     <- 0L  # skipped: too few finite, positive training values
  n_err     <- 0L  # skipped: fit/predict errored
  x_tr      <- inj[train_idx]
  for (i in seq_len(n_feat)) {
    y_tr <- as.numeric(mat[i, train_idx])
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

# QC fit with the span/k/spar picked per feature by LOO-CV on QC
# (raw_feature_cv_scores()), as notame::correct_drift() picks its spline
# smoothing per feature. auto_select_drift_correction() instead picks one
# candidate per batch. Per-feature choice is safe only on QC: technical
# replicates have no biology to overfit, so there is no samples-based version.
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

# Tier of a batch, same rule as hybrid_correct_batch(): "qc" if
# qc_supports_batch(), else "sample" if >= min_ltqc_validate ltQC, else "none".
classify_drift_tier <- function(se_b, min_qc_per_batch, min_ltqc_validate, min_qc_coverage = 0) {
  cd <- colData(se_b)
  if (qc_supports_batch(se_b, min_qc_per_batch, min_qc_coverage)) return("qc")
  if (sum(cd$QC == "ltQC") >= min_ltqc_validate) return("sample")
  "none"
}

# Picks one family (loess/huber/spline) for a tier. Per batch, each family's
# best score (min over its grid) is ranked; the lowest mean rank across
# batches wins. Ranks, not raw scores, so a noisy batch or one with many
# features can't outweigh the others: one vote per batch, as in a Friedman
# rank-sum. "flat" is not a family; it stays available to every batch.
# agg_by_batch: one per-candidate score vector per batch (same candidate
# order); families: candidate_family() of those candidates. Returns NA if no
# batch scored any family (caller then searches unrestricted).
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

# QC tier of auto: for each batch in `eligible_idx` (indices into `batches`),
# scores every candidate by LOO-CV on that batch's QC, locks one family
# across batches (rank_select_family()), then picks each batch's winner from
# its own scores only (pick_candidate()). The ltQC/Sample D-ratio is logged
# per candidate as a cross-check only; it does not affect selection.
# Returns list(winners, log): winners has one entry per eligible batch (NULL
# if nothing could be scored); log has one row per (batch, candidate) for the
# output files.
select_qc_candidate_per_batch <- function(batches, batch_names, eligible_idx, candidates, min_cv_obs,
                                          min_improvement = 0, min_qc_nonlinear = 0) {
  if (length(eligible_idx) == 0) return(list(winners = list(), log = NULL))

  message("==> QC-based batches (", length(eligible_idx), "): evaluating ",
          length(candidates), " drift-correction candidate(s) via LOO-CV on QC, per batch")

  families <- candidate_family(candidates)
  flat_ci  <- which(families == "flat")
  linear_ci <- which(families %in% c("huber", "flat"))

  # --- Pass 1: score each batch ---
  # A batch failing qc_allows_nonlinear() is scored on Huber and flat only;
  # its nonlinear candidates stay NA.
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

  # --- Family lock (Huber-only batches don't vote) ---
  voters <- !vapply(batch_data, `[[`, logical(1), "linear_only")
  if (!all(voters))
    message("==> QC-tier: ", sum(!voters), " batch(es) with fewer than ", min_qc_nonlinear,
            " QC use Huber or flat",
            if (any(voters)) paste0("; the family lock is decided by the other ", sum(voters)) else "")
  locked_family <- rank_select_family(lapply(batch_data[voters], `[[`, "agg"), families)
  if (!any(voters)) {
    # nothing to lock: every batch is already Huber + flat only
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

# Samples tier of auto, as select_qc_candidate_per_batch(): candidates are
# fit on the batch's Sample columns and scored by its ltQC spread after
# correction (holdout_score_feature()); ltQC is never used to fit.
# Not D-ratio: a candidate can lower D-ratio just by over-smoothing the
# samples it was fit on (shrinking MAD(Sample)); ltQC spread can't be gamed
# that way. D-ratio is still logged. Scoring needs >= 2 ltQC per batch.
select_sample_candidate_per_batch <- function(batches, batch_names, eligible_idx, candidates, min_obs,
                                              min_improvement = 0) {
  if (length(eligible_idx) == 0) return(list(winners = list(), log = NULL))

  message("==> QC-free batches (", length(eligible_idx), "): evaluating ",
          length(candidates), " candidate(s) (fit on samples) by ltQC spread after correction,",
          " per batch")

  families <- candidate_family(candidates)
  flat_ci  <- which(families == "flat")

  # --- Pass 1: score each batch ---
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

  # --- Family lock ---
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

# drift = "auto". Two decisions at two grains:
#   1. Family (loess/huber/spline): pooled across a tier's batches by
#      rank_select_family(). Which curve shape suits the study's drift is a
#      dataset-level question, and one batch's few QC/ltQC give little power.
#      It also gives every batch residual noise of the same shape before
#      batch correction.
#   2. Parameter, and whether to correct at all: per batch, from its own
#      evidence only, since QC count, noise and drift differ by batch. "flat"
#      stays available, so a batch can decline correction.
# Eligible batches by basis: hybrid -> classify_drift_tier() (QC tier, samples
# tier, or uncorrected); qc -> qc_supports_batch() only, no samples fallback;
# samples -> >= min_ltqc_validate ltQC. All others stay uncorrected.
# Returns list(batches, log): per-batch SEs and the selection log.
auto_select_drift_correction <- function(data,
                                          basis               = c("hybrid", "qc", "samples"),
                                          loess_spans        = c(0.5, 0.75, 0.9),
                                          huber_ks            = c(1.0, 1.345, 2.0),
                                          spline_spars        = c(0.4, 0.6, 0.8),
                                          sample_loess_spans  = c(0.3, 0.6, 0.9),
                                          sample_huber_ks     = c(1.0, 1.345, 2.0),
                                          sample_spline_spars = c(0.5, 0.7, 0.9),
                                          min_qc_per_batch,
                                          min_ltqc_validate,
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
    sample_apply_idx    <- sample_eligible_idx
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
