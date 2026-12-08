# ─────────────────────────────────────────────────────────────────────────────
# High-level batch correction method wrappers
#
# All methods follow a two-step imputation strategy:
#   1. LoD/2 (half-minimum) imputation before correction — gives each method a
#      complete matrix to work with without introducing RF-model artifacts
#   2. RF imputation after full correction — imputed values are predicted from
#      batch- and drift-corrected data, giving more biologically meaningful
#      estimates than imputing on raw or partially corrected data
#
# obs_mask (features × samples logical) tracks originally observed values and
# is used to restore NAs before RF imputation. It is returned for downstream
# use in QC metrics.
# ─────────────────────────────────────────────────────────────────────────────

# Half-minimum (LoD/2) imputation, applied per batch.
# Fills each NA with half the minimum observed value for that feature within
# the same batch. Per-batch rather than global because signal levels differ
# between batches — a global minimum from a low-sensitivity batch would give
# inappropriately small placeholders for high-sensitivity batches.
lod2_impute <- function(se) {
  mat     <- assay(se, 1)
  batches <- as.character(colData(se)$Batch)

  for (b in unique(batches)) {
    b_idx <- which(batches == b)
    for (i in seq_len(nrow(mat))) {
      na_idx <- which(is.na(mat[i, b_idx]))
      if (length(na_idx) == 0) next
      finite_min <- min(mat[i, b_idx], na.rm = TRUE)
      if (!is.finite(finite_min)) finite_min <- 1
      mat[i, b_idx[na_idx]] <- 0.5 * finite_min
    }
  }

  assay(se, 1, withDimnames = FALSE) <- mat
  se
}

# Restore originally-missing positions to NA then RF impute.
# se and obs_mask must have matching dimensions.
# Forest size and iteration cap come from IMPUTE_NTREE / IMPUTE_MAXITER (set as
# options in notame-workflow.r); the fallbacks are missForest's own defaults.
rf_impute_corrected <- function(se, obs_mask) {
  assay(se, 1, withDimnames = FALSE)[!obs_mask] <- NA
  ntree   <- getOption("notame_workflow.impute_ntree", 100L)
  maxiter <- getOption("notame_workflow.impute_maxiter", 10L)
  t0 <- Sys.time()
  out <- impute_rf(se, parallelize = "variables", ntree = ntree, maxiter = maxiter)
  message(sprintf("    RF imputation: %.1f min (ntree = %d, maxiter = %d)",
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), ntree, maxiter))
  out
}

# Number of non-positive or non-finite values in an assay, excluding real NA
# (undetected, not corrupted). Pairs with clamp_nonpositive(), which replaces
# exactly these values.
#
# `!is.na(m) | is.nan(m)`, not just `!is.na(m)`: in R, is.na(NaN) is TRUE, so
# a plain !is.na() filter treats NaN the same as genuine missingness and
# skips it -- silently letting a NaN a correction method produced (e.g.
# ComBat's empirical-Bayes step degenerating on a thin batch) ride through
# untouched instead of being floored like Inf/negative/zero values are.
# is.nan() specifically distinguishes "NaN" from "really missing" (NA_real_
# is not NaN), so OR-ing it back in catches NaN without pulling in real NA.
count_nonpositive <- function(se) {
  m <- assay(se, 1)
  sum((!is.na(m) | is.nan(m)) & (!is.finite(m) | m <= 0))
}

# Replace non-positive and non-finite values (NA excluded) with a per-feature
# floor: half that feature's own smallest positive value, so a floored value
# stays at the bottom of its own feature's range rather than being pulled to
# one dataset-wide value set by whichever feature happens to have the smallest
# intensity. A feature with no positive values at all falls back to half the
# global smallest positive value. pmp's QC-RSC spline and WaveICA can both
# produce zeros or negatives; log2 and RF imputation need strictly positive
# input. See count_nonpositive() above for why NaN needs is.nan(), not just
# !is.na(), to be caught here.
clamp_nonpositive <- function(se, context = "") {
  mat    <- assay(se, 1)
  nonpos <- (!is.na(mat) | is.nan(mat)) & (!is.finite(mat) | mat <= 0)
  n      <- sum(nonpos)
  if (n > 0) {
    global_floor <- min(mat[is.finite(mat) & mat > 0], na.rm = TRUE) / 2
    feat_floor   <- apply(mat, 1, function(x) {
      p <- x[is.finite(x) & x > 0]
      if (length(p) > 0) min(p) / 2 else NA_real_
    })
    feat_floor[is.na(feat_floor)] <- global_floor
    floor_mat <- matrix(feat_floor, nrow = nrow(mat), ncol = ncol(mat))
    mat[nonpos] <- floor_mat[nonpos]
    assay(se, 1, withDimnames = FALSE) <- mat
    message("  Note: ", n, " non-positive value(s)",
            if (nchar(context) > 0) paste0(" ", context) else "",
            " floored per feature (half each feature's smallest positive value)")
  }
  se
}

# ComBat can return NaN/Inf for a feature without erroring (degenerate
# empirical-Bayes shrinkage on a thin batch, or near-zero variance in one
# batch). Flooring those like clamp_nonpositive() does would be wrong -- the
# value has no relation to the feature's abundance, and flooring it to one
# constant in every batch would make its batch effect look perfectly removed.
# Instead those rows revert to `log_mat` (ComBat's input: drift-corrected,
# clamped, log2), i.e. the feature keeps its drift correction but gets no
# batch correction -- the same thing ComBat does for zero-variance features.
# Returns list(mat=, n_reverted=, reverted_features=) so the caller can log it
# (combat_selection.csv, n_values_reverted in the summary). Missing values (NA)
# are expected -- ComBat runs on the data with its gaps -- so only NaN/Inf count.
revert_nonfinite_combat <- function(corrected, log_mat, mean_only, par_prior) {
  bad <- apply(corrected, 1, function(x) any(is.nan(x) | is.infinite(x)))
  n_bad <- sum(bad)
  if (n_bad == 0) return(list(mat = corrected, n_reverted = 0L, reverted_features = ""))
  bad_feats <- rownames(corrected)[bad]
  message("    mean.only=", mean_only, ", par.prior=", par_prior,
          ": ComBat produced non-finite value(s) for ", n_bad, " feature(s) -- ",
          "reverting to pre-ComBat (drift-corrected only) values: ",
          paste(utils::head(bad_feats, 5), collapse = ", "),
          if (n_bad > 5) ", ..." else "")
  corrected[bad, ] <- log_mat[bad, ]
  list(mat = corrected, n_reverted = n_bad, reverted_features = paste(bad_feats, collapse = ";"))
}

# Between-batch correction with HarmonizR (Voss et al. 2022, Nat Commun 13:3523):
# ComBat (Johnson et al. 2007) or limma's removeBatchEffect run on the measured
# values, without imputing first, so no placeholder value shapes a batch's
# estimated shift. For each feature, a batch with fewer than 2 values (1 for
# ComBat's mean-only modes) is left out of that feature's correction and its
# values come back missing (imputed afterwards with the other gaps); a feature
# with enough values in only one batch comes back unchanged. HarmonizR's own
# defaults are used, apart from not writing an output file. It needs samples
# grouped by batch, so columns are sorted by batch for the call and put back
# afterwards. Input and output are log2, features x samples.
# combat_mode: 1 = parametric, 2 = parametric mean-only, 3 = non-parametric,
# 4 = non-parametric mean-only (HarmonizR's ComBat_mode).
harmonize_batches <- function(log_mat, batch, algorithm = "ComBat", combat_mode = 1L, cores = 1L) {
  suppressPackageStartupMessages(library(HarmonizR))  # attached so the Settings sheet lists its version
  batch  <- as.character(batch)
  levs   <- unique(batch)
  o      <- order(match(batch, levs))
  des    <- data.frame(ID = colnames(log_mat)[o], sample = seq_along(o), batch = match(batch[o], levs))
  res <- suppressMessages(HarmonizR::harmonizR(as.data.frame(log_mat[, o, drop = FALSE]), des,
                                               algorithm = algorithm, ComBat_mode = combat_mode,
                                               output_file = FALSE, verbosity = 0, cores = as.numeric(cores)))
  res <- as.matrix(res)
  out <- log_mat
  out[] <- NA_real_
  out[rownames(res), colnames(res)] <- res
  dropped <- setdiff(rownames(log_mat), rownames(res))
  out[dropped, ] <- log_mat[dropped, ]
  # With MIN_BATCH_DETECTION >= 2 every feature has enough values in every
  # batch and both counts are 0. Below that, HarmonizR leaves values out, and a
  # feature whose pattern of usable batches no other feature shares comes back
  # uncorrected (ComBat needs more than one feature per sub-matrix).
  n_blank <- sum(!is.na(log_mat) & is.na(out))
  n_uncorrected <- sum(rowSums(abs(out - log_mat) > 1e-12, na.rm = TRUE) == 0)
  if (n_blank > 0 || n_uncorrected > 0)
    message(sprintf("    HarmonizR: %d value(s) left out (too few values in their batch; imputed afterwards), %d feature(s) left uncorrected -- MIN_BATCH_DETECTION >= 2 avoids both",
                    n_blank, n_uncorrected))
  out
}

combat_mode_number <- function(mean_only, par_prior)
  if (par_prior) (if (mean_only) 2L else 1L) else (if (mean_only) 4L else 3L)

# ComBat wrapper where mean.only/par.prior are each either a fixed logical or
# the string "auto". When "auto", tries both TRUE and FALSE for that
# parameter (holding any fixed parameter constant) and keeps whichever
# combination gives the best ltQC/Sample D-ratio (eval_ltqc_dratio(), see
# R/qc_metrics.R) on the back-transformed, corrected data. ltQC is never used
# to fit anything upstream of this step, so it's the unbiased check on
# whether a given ComBat configuration under- or over-corrects -- same
# rationale as auto_select_drift_correction()'s pooled D-ratio comparisons.
# ComBat itself is cheap relative to the drift-correction search already run
# for drift_method="auto", so up to 4 extra ComBat fits here costs little.
#
# `combined` must already be log2-transformed (assay(combined,1) on log2
# scale, as at every call site below) and keeps its missing values: ComBat runs
# through HarmonizR (harmonize_batches() above). Returns the corrected
# log2-scale matrix -- callers keep doing their own 2^... back-transform afterward.
#
# The returned matrix carries a "batch_log" attribute: one row per
# (mean_only, par_prior) candidate tried, with status ("ok" / "fit_failed" /
# "no_ltqc_fallback"), ltqc_dratio, selected, n_reverted, reverted_features.
# run_correction() passes it on and notame-workflow.r writes it to
# combat_selection.csv.
#
# Note: "auto" uses ltQC to choose, so this recipe's ltQC metrics are flagged
# ltqc_used_in_selection in method_comparison.csv.
combat_correct <- function(combined, mean_only = "auto", par_prior = "auto", obs_mask = NULL, cores = 1L) {
  suppressPackageStartupMessages(library(sva))
  run_combat <- function(mo, pp)
    harmonize_batches(log_mat, batch, "ComBat", combat_mode_number(mo, pp), cores)
  # as.character() first: colData's Batch column can be a factor carrying
  # stale levels for batches that have since lost every one of their
  # samples (MIN_SAMPLE_DETECTION/MIN_QC_SAMPLE_DETECTION/outlier removal/
  # the batch rules can each empty a batch entirely). as.factor() on
  # an already-factor column is a no-op and keeps those empty levels,
  # giving model.matrix(~-1+batch) an all-zero column -- that's what made
  # ComBat's design matrix exactly singular. Going through character
  # forces levels to be recomputed from what's actually present.
  batch   <- factor(as.character(colData(combined)$Batch))
  log_mat <- assay(combined, 1)

  mo_grid <- if (identical(mean_only, "auto")) c(TRUE, FALSE) else as.logical(mean_only)
  pp_grid <- if (identical(par_prior, "auto")) c(TRUE, FALSE) else as.logical(par_prior)

  log_row <- function(mo, pp, status, dratio = NA_real_, selected = FALSE,
                       n_reverted = 0L, reverted_features = "") {
    data.frame(mean_only = mo, par_prior = pp, status = status, ltqc_dratio = dratio,
               selected = selected, n_reverted = n_reverted,
               reverted_features = reverted_features, stringsAsFactors = FALSE)
  }
  attach_log <- function(mat, log_df) { attr(mat, "batch_log") <- log_df; mat }

  if (length(mo_grid) == 1 && length(pp_grid) == 1) {
    message("  ComBat parameters: mean.only=", mo_grid, ", par.prior=", pp_grid)
    fixed_result <- run_combat(mo_grid, pp_grid)
    rev <- revert_nonfinite_combat(fixed_result, log_mat, mo_grid, pp_grid)
    return(attach_log(rev$mat, log_row(mo_grid, pp_grid, "ok", selected = TRUE,
                                        n_reverted = rev$n_reverted,
                                        reverted_features = rev$reverted_features)))
  }

  grid <- expand.grid(mean_only = mo_grid, par_prior = pp_grid)
  message("  Auto-selecting ComBat parameters (", nrow(grid),
          " combination(s), via ltQC/Sample D-ratio)")

  best_dratio <- Inf
  best_mat    <- NULL
  best_row    <- NULL
  log_rows    <- list()

  for (i in seq_len(nrow(grid))) {
    mo <- grid$mean_only[i]
    pp <- grid$par_prior[i]
    corrected <- tryCatch(
      run_combat(mo, pp),
      error = function(e) {
        message("    mean.only=", mo, ", par.prior=", pp, ": ComBat failed (",
                conditionMessage(e), ")")
        NULL
      }
    )
    if (is.null(corrected)) {
      log_rows[[length(log_rows) + 1]] <- log_row(mo, pp, "fit_failed")
      next
    }
    rev       <- revert_nonfinite_combat(corrected, log_mat, mo, pp)
    corrected <- rev$mat

    se_trial <- combined
    assay(se_trial, 1, withDimnames = FALSE) <- 2^corrected
    dratio <- eval_ltqc_dratio(se_trial, mask = obs_mask)
    message("    mean.only=", mo, ", par.prior=", pp, ": ltQC/Sample D-ratio = ",
            if (is.na(dratio)) "NA" else round(dratio, 4))

    log_rows[[length(log_rows) + 1]] <- log_row(mo, pp, "ok", dratio = dratio,
                                                 n_reverted = rev$n_reverted,
                                                 reverted_features = rev$reverted_features)

    if (!is.na(dratio) && dratio < best_dratio) {
      best_dratio <- dratio
      best_mat    <- corrected
      best_row    <- grid[i, ]
    }
  }

  if (is.null(best_mat)) {
    message("  No candidate's ltQC/Sample D-ratio could be computed (insufficient ltQC) — ",
            "defaulting to mean.only=TRUE, par.prior=TRUE")
    fallback <- run_combat(TRUE, TRUE)
    rev <- revert_nonfinite_combat(fallback, log_mat, TRUE, TRUE)
    log_rows[[length(log_rows) + 1]] <- log_row(TRUE, TRUE, "no_ltqc_fallback", selected = TRUE,
                                                 n_reverted = rev$n_reverted,
                                                 reverted_features = rev$reverted_features)
    return(attach_log(rev$mat, do.call(rbind, log_rows)))
  }

  message("  Selected ComBat parameters: mean.only=", best_row$mean_only,
          ", par.prior=", best_row$par_prior,
          "  (ltQC/Sample D-ratio = ", round(best_dratio, 4), ")")
  log_df <- do.call(rbind, log_rows)
  log_df$selected <- log_df$status == "ok" & log_df$mean_only == best_row$mean_only &
    log_df$par_prior == best_row$par_prior
  attach_log(best_mat, log_df)
}

# SVA (Surrogate Variable Analysis, `sva` package -- already a dependency via
# ComBat) as an alternative between-batch correction. Unlike ComBat, it isn't
# limited to a per-batch mean/variance shift model: it estimates n_sv latent
# "surrogate variables" representing systematic (non-random) structure in the
# data not already explained by known Batch, then regresses out Batch AND
# those surrogate variables together via limma::removeBatchEffect() -- so it
# can pick up additional technical structure Batch alone doesn't fully
# capture, at the cost of being less interpretable than ComBat's simple
# per-batch shift.
#
# Estimation uses mod = mod0 = ~1 (intercept only), sva()'s documented recipe
# for "no variable of interest, no covariates to protect". (mod = mod0 = ~Batch
# is degenerate: every internal F-test compares a model with itself and gives
# NaN p-values, which crashes sva().) The surrogate variables may rediscover
# batch-like structure; that's fine, since known Batch is regressed out
# explicitly at the removeBatchEffect() step anyway.
#
# n_sv = NULL auto-estimates the surrogate variable count via
# sva::num.sv(..., method = "be") (Buja-Eyuboglu permutation test, the
# package's own recommended default); pass an integer to fix it instead --
# same NULL-means-auto convention as WAVEICA_K.
#
# `combined` must already be log2-transformed, as at every ComBat call site
# above. Returns the corrected log2-scale matrix.
sva_correct <- function(combined, n_sv = NULL) {
  suppressPackageStartupMessages(library(sva))
  suppressPackageStartupMessages(library(limma))

  log_mat <- assay(combined, 1)
  # See combat_correct() above for why as.character() comes first.
  batch   <- factor(as.character(colData(combined)$Batch))
  mod     <- model.matrix(~1, data = as.data.frame(colData(combined)))
  mod0    <- mod

  n_sv_eff <- n_sv
  if (is.null(n_sv_eff)) {
    n_sv_eff <- tryCatch(
      suppressWarnings(num.sv(log_mat, mod, method = "be")),
      error = function(e) {
        message("  num.sv() failed to estimate surrogate variable count (", conditionMessage(e),
                ") — defaulting to 0 (Batch-only correction)")
        0L
      }
    )
    message("  Auto-estimated surrogate variable count: ", n_sv_eff)
  } else {
    message("  Using fixed surrogate variable count: ", n_sv_eff)
  }

  if (n_sv_eff <= 0) {
    message("  No surrogate variables to estimate — correcting for known Batch only")
    return(removeBatchEffect(log_mat, batch = batch))
  }

  svobj <- tryCatch(
    suppressWarnings(sva(log_mat, mod, mod0, n.sv = n_sv_eff)),
    error = function(e) {
      message("  sva() failed (", conditionMessage(e), ") — correcting for known Batch only")
      NULL
    }
  )

  if (is.null(svobj) || is.null(svobj$sv) || NCOL(svobj$sv) == 0) {
    return(removeBatchEffect(log_mat, batch = batch))
  }

  message("  Estimated ", NCOL(svobj$sv), " surrogate variable(s) — regressing out Batch + surrogate variables")
  removeBatchEffect(log_mat, batch = batch, covariates = svobj$sv)
}

# `combined` must already be log2-transformed; returns the corrected log2-scale
# matrix. Extracted from the inline removeBatchEffect() call the old
# correct_loess_limma()/correct_loess_samples_limma() used, for symmetry with
# combat_correct()/sva_correct() so limma fits the same "log2"-kind batch-method
# contract in BATCH_METHOD_REGISTRY below.
# Runs through HarmonizR on the data with its gaps, like combat_correct().
limma_correct <- function(combined, cores = 1L) {
  # as.character(): see combat_correct() for the stale-empty-level bug.
  harmonize_batches(assay(combined, 1), as.character(colData(combined)$Batch), "limma", cores = cores)
}

# Registry of batch-correction methods (see R/method_spec.R for the full
# vocabulary). Each entry's `kind` tells run_correction() how to treat it:
#   "none"     -- no between-batch step at all.
#   "log2"     -- clamp -> log2 -> fn(combined, params) -> 2^ back-transform.
#                 fn must return a corrected log2-scale matrix. Requires a
#                 complete (LoD/2-imputed) input matrix, which run_correction()
#                 provides. Used by sva.
#   "log2_gaps" -- as "log2", but the matrix keeps its missing values (no
#                 LoD/2 placeholders): combat and limma run through HarmonizR,
#                 which fits each feature on the values measured.
#   "complete" -- fn(combined, params) receives an already LoD/2-imputed SE and
#                 returns a corrected SE; fn manages its own scale handling
#                 internally (run_cordbat() already does its own clamp/log2/2^
#                 back-transform; ruvs_qc() and run_waveica_v1() work directly
#                 on raw scale).
#   "sparse"   -- fn(combined, params) receives the merged, NOT LoD/2-imputed,
#                 SE directly and returns a corrected SE; fn does its own
#                 NA-tolerant filtering. feature_median/global_median were
#                 built and validated this way -- imputing before them would
#                 let filled-in placeholder values influence the per-batch/
#                 per-feature median, which is not how they were designed.
#   "atomic"   -- fn(data, params) receives the ORIGINAL, unmodified input and
#                 returns the full list(pre=, post=, obs_mask=) itself; drift
#                 correction and LoD/2 imputation are skipped entirely by
#                 run_correction() for these -- the method does its own
#                 complete pipeline (own imputation, own obs_mask, own final
#                 RF-impute). Preflight (R/method_spec.R's
#                 ATOMIC_BATCH_METHODS) forces drift_method="none" whenever
#                 one of these is selected, since running a separate drift
#                 step first would either be wasted work or actively wrong.
# RUV-S replicate sets: each set must be repeat injections of one material.
# QC_REFERENCE = "QC": every sQC comes from one pool, so they form one set.
# QC_REFERENCE = "ltQC": sQC pools are made per batch, so sQCs are replicates
# only within a batch (one set per batch); the ltQC, the one material shared
# by all batches, is the set that carries the between-batch effect.
ruv_replicate_groups <- function(cd, qc_reference = "QC") {
  qc <- which(cd$QC == "QC")
  groups <- if (identical(qc_reference, "ltQC"))
    c(list(which(cd$QC == "ltQC")), split(qc, as.character(cd$Batch[qc])))
  else list(qc)
  groups <- unname(groups[lengths(groups) >= 2])
  if (length(groups) == 0) stop("ruv_s needs at least 2 replicate injections (QC, or ltQC with QC_REFERENCE=ltQC)")
  groups
}

BATCH_METHOD_REGISTRY <- list(
  none = list(kind = "none"),
  combat = list(kind = "log2_gaps", fn = function(se, p)
    combat_correct(se, mean_only = p$combat_mean_only, par_prior = p$combat_par_prior, obs_mask = p$obs_mask,
                   cores = p$n_cores)),
  sva = list(kind = "log2", fn = function(se, p)
    sva_correct(se, n_sv = p$sva_n_sv)),
  limma = list(kind = "log2_gaps", fn = function(se, p) limma_correct(se, cores = p$n_cores)),
  feature_median = list(kind = "sparse", fn = function(se, p) batch_feature_median_correct(se)),
  global_median  = list(kind = "sparse", fn = function(se, p) batch_global_median_correct(se)),
  ruv_s = list(kind = "complete", fn = function(se, p)
    ruvs_qc(se, replicates = ruv_replicate_groups(colData(se), p$qc_reference), k = p$ruv_k)),
  cordbat = list(kind = "complete", fn = function(se, p) run_cordbat(se, p$cordbat_ref_batch)),
  batchcorr  = list(kind = "atomic", fn = function(data, p) correct_batchcorr(data)),
  waveica    = list(kind = "atomic", fn = function(data, p)
    correct_waveica(data, alpha = p$waveica_alpha, cutoff = p$waveica_cutoff,
                     K = p$waveica_k, wf = p$waveica_wf, eval_group = p$qc_reference)),
  waveica_v1 = list(kind = "complete", fn = function(se, p)
    run_waveica_v1(se, wf = p$waveica_v1_wf, alpha_grid = p$waveica_v1_alpha,
                    t_grid = p$waveica_v1_t, k_grid = p$waveica_v1_k, t2 = p$waveica_v1_t2,
                    eval_group = p$qc_reference, obs_mask = p$obs_mask)),
  pmp_qcrsc = list(kind = "atomic", fn = function(data, p)
    correct_pmp_qcrsc(data, min_qc = max(4L, p$min_qc_per_batch, p$min_qc_nonlinear))),
  serrf     = list(kind = "atomic", fn = function(data, p) correct_serrf(data, num = p$serrf_num_eff, n_cores = p$n_cores))
)

# Generic correction-method runner: dispatches the drift step via
# resolve_drift_fn()/auto_select_drift_correction() (R/drift_correction.R) and
# the between-batch step via BATCH_METHOD_REGISTRY above, replacing what used
# to be one bespoke correct_*() wrapper function per named drift+batch
# combination. `params` is the single shared list of resolved config values
# built once in notame-workflow.r.
run_correction <- function(data, drift_method = "none", basis = "none",
                            batch_method = "none", params = list()) {
  entry <- BATCH_METHOD_REGISTRY[[batch_method]]
  if (is.null(entry)) stop("Unknown batch_method: ", batch_method)

  if (entry$kind == "atomic") return(entry$fn(data, params))

  # --- 1. Drift step ---
  drift_log <- NULL  # only set for drift_method="auto" -- see below
  if (drift_method == "none") {
    combined <- data
  } else if (drift_method == "auto") {
    auto_result <- auto_select_drift_correction(data, basis = basis,
        loess_spans = params$auto_loess_spans, huber_ks = params$auto_huber_ks,
        spline_spars = params$auto_spline_spars,
        sample_loess_spans = params$auto_sample_loess_spans,
        sample_huber_ks = params$auto_sample_huber_ks,
        sample_spline_spars = params$auto_sample_spline_spars,
        min_qc_per_batch = params$auto_min_qc_per_batch,
        min_ltqc_validate = params$auto_min_ltqc_validate,
        min_cv_obs = params$auto_min_cv_obs,
        sample_min_obs = params$drift_sample_min_obs,
        min_improvement = params$auto_min_improvement,
        min_qc_coverage = params$min_qc_coverage,
        min_qc_nonlinear = params$min_qc_nonlinear)
    drift_log <- auto_result$log
    combined <- merge_notame_sets(auto_result$batches, merge = "samples")
  } else {
    drift_fn <- resolve_drift_fn(drift_method, basis)
    combined <- merge_notame_sets(
      lapply(split_by_batch(data), function(se_b) drift_fn(se_b, params)),
      merge = "samples"
    )
  }

  # Capture obs_mask after merge so column order matches combined
  obs_mask  <- !is.na(assay(combined, 1))
  n_batches <- length(unique(colData(combined)$Batch))

  # Available to entry$fn via params$obs_mask -- currently only read by
  # select_waveica_v1_params()'s search loop, to mask out originally-missing
  # (LoD/2-placeholder-then-corrected) cells before computing each
  # candidate's D-ratio, so it's evaluated on the same genuinely-observed
  # values save_correction_summary()'s final reported D-ratio uses (via its
  # own mask=obs_mask), not the full imputed-and-corrected matrix. Other
  # registry fn's ignore this extra field.
  params$obs_mask <- obs_mask

  if (entry$kind == "none") {
    message("==> Imputation (RF on corrected data)")
    combined <- rf_impute_corrected(combined, obs_mask)
    return(list(pre = combined, post = combined, obs_mask = obs_mask, drift_log = drift_log,
                batch_log = NULL))
  }

  # LoD/2 fill before a batch method that requires a complete matrix
  # ("log2"/"complete" kinds); "sparse" kinds handle their own NA filtering
  # and must NOT be pre-imputed (see BATCH_METHOD_REGISTRY's documentation).
  if (entry$kind %in% c("log2", "complete")) combined <- lod2_impute(combined)
  pre <- combined

  # Only combat_correct() currently attaches this (see its own docs) -- NULL
  # for every other batch method.
  batch_log <- NULL

  if (n_batches < 2) {
    message("==> Batch correction skipped (only one batch detected)")
  } else if (entry$kind %in% c("log2", "log2_gaps")) {
    combined <- clamp_nonpositive(combined, "before log2")
    message("==> Log2 transformation")
    assay(combined, 1, withDimnames = FALSE) <- log2(assay(combined, 1))
    message("==> Between-batch correction (", batch_method, ")")
    # Captured BEFORE assay<- -- that assignment only keeps the bare numeric
    # matrix, dropping any attribute (e.g. combat_correct()'s "batch_log").
    corrected_mat <- entry$fn(combined, params)
    batch_log <- attr(corrected_mat, "batch_log")
    assay(combined, 1, withDimnames = FALSE) <- corrected_mat
    message("==> Back-transforming to raw scale")
    assay(combined, 1, withDimnames = FALSE) <- 2^assay(combined, 1)
    # Values HarmonizR left out (too few in their batch) are imputed below with
    # the other gaps, and from here on count as missing in the QC metrics.
    if (entry$kind == "log2_gaps") obs_mask <- obs_mask & !is.na(assay(combined, 1))
  } else {
    message("==> Between-batch correction (", batch_method, ")")
    combined <- entry$fn(combined, params)
  }

  message("==> Imputation (RF on corrected data)")
  combined <- rf_impute_corrected(combined, obs_mask)

  list(pre = pre, post = combined, obs_mask = obs_mask, drift_log = drift_log, batch_log = batch_log)
}

# Per-feature batch median ratio correction.
# Scales each batch so its biological sample median per feature matches the
# grand median. More flexible than global scaling but noisier for sparse features.
batch_feature_median_correct <- function(se) {
  mat      <- assay(se, 1)
  cd       <- as.data.frame(colData(se))
  samp_idx <- which(cd$QC == "Sample")
  batches  <- unique(as.character(cd$Batch))

  grand_med <- apply(mat[, samp_idx, drop = FALSE], 1, function(x) {
    ok <- is.finite(x) & x > 0
    if (sum(ok) < 2) NA_real_ else median(x[ok])
  })

  for (b in batches) {
    b_idx      <- which(as.character(cd$Batch) == b)
    b_samp_idx <- intersect(b_idx, samp_idx)

    if (length(b_samp_idx) < 2) {
      message("  Batch ", b, ": skipped (insufficient samples)")
      next
    }

    batch_med    <- apply(mat[, b_samp_idx, drop = FALSE], 1, function(x) {
      ok <- is.finite(x) & x > 0
      if (sum(ok) < 2) NA_real_ else median(x[ok])
    })
    scale_factor <- grand_med / batch_med
    scale_factor[!is.finite(scale_factor) | scale_factor <= 0] <- 1

    mat[, b_idx] <- mat[, b_idx] * scale_factor
    message("  Batch ", b, ": scaled ", sum(is.finite(scale_factor) & scale_factor != 1),
            "/", nrow(mat), " features")
  }

  assay(se, 1, withDimnames = FALSE) <- mat
  se
}

# Global batch median ratio correction.
# Computes one scaling factor per batch from the median of all biological sample
# intensities, then applies it uniformly to all features. Assumes a constant
# multiplicative offset across all features within a batch.
batch_global_median_correct <- function(se) {
  mat      <- assay(se, 1)
  cd       <- as.data.frame(colData(se))
  samp_idx <- which(cd$QC == "Sample")
  batches  <- unique(as.character(cd$Batch))

  all_samp_vals <- mat[, samp_idx, drop = FALSE]
  grand_med     <- median(all_samp_vals[is.finite(all_samp_vals) & all_samp_vals > 0],
                          na.rm = TRUE)

  if (!is.finite(grand_med) || grand_med <= 0) {
    message("  WARNING: could not compute grand median — skipping global batch correction")
    return(se)
  }

  for (b in batches) {
    b_idx      <- which(as.character(cd$Batch) == b)
    b_samp_idx <- intersect(b_idx, samp_idx)

    if (length(b_samp_idx) < 2) {
      message("  Batch ", b, ": skipped (insufficient samples)")
      next
    }

    b_vals    <- mat[, b_samp_idx, drop = FALSE]
    batch_med <- median(b_vals[is.finite(b_vals) & b_vals > 0], na.rm = TRUE)

    if (!is.finite(batch_med) || batch_med <= 0) {
      message("  Batch ", b, ": skipped (could not compute batch median)")
      next
    }

    scale_factor <- grand_med / batch_med
    mat[, b_idx] <- mat[, b_idx] * scale_factor
    message("  Batch ", b, ": scale factor = ", round(scale_factor, 4))
  }

  assay(se, 1, withDimnames = FALSE) <- mat
  se
}

# Print per-batch counts of non-positive (and NA) values for diagnostic purposes.
# Call before and after QCRSC to identify which batches pmp is distorting.
diag_nonpositive <- function(se, label = "") {
  mat     <- assay(se, 1)
  batches <- as.character(colData(se)$Batch)
  counts  <- sapply(unique(batches), function(b) {
    m <- mat[, batches == b, drop = FALSE]
    sum(!is.finite(m) | m <= 0, na.rm = TRUE)
  })
  total <- sum(counts)
  if (nchar(label) > 0) message("  [", label, "] non-positive values per batch:")
  for (b in names(counts))
    message("    Batch ", b, ": ", counts[b])
  message("    Total: ", total)
  invisible(counts)
}

# min_qc: QC-RSC is a nonlinear (spline) fit, so the registry passes the
# larger of DRIFT_MIN_QC_PER_BATCH and DRIFT_MIN_QC_NONLINEAR (Broadhurst et
# al. 2018: at least eight pooled QCs for a nonlinear correction), and at
# least 4.
correct_pmp_qcrsc <- function(data, min_qc = 4L) {
  suppressPackageStartupMessages(library(pmp))

  obs_mask <- !is.na(assay(data, 1))

  # Identify batches with fewer than min_qc QC samples. minQC excludes their
  # QCs from spline fitting but pmp still extrapolates the global spline into
  # those batches, producing wildly incorrect values. Save their original
  # values and restore after QCRSC.
  cd         <- as.data.frame(colData(data))
  qc_counts  <- tapply(cd$QC == "QC", as.character(cd$Batch), sum)
  skip_batches <- names(qc_counts[qc_counts < min_qc])
  orig_mat   <- assay(data, 1)

  message("==> Drift correction + batch correction (pmp QC-RSC)")
  # QCRSC handles NAs natively — no LoD/2 before this step
  # ltQC remapped to "Sample" so pmp does not try to use it as a QC reference
  classes_for_pmp <- ifelse(colData(data)$QC == "QC", "QC", "Sample")

  diag_nonpositive(data, "before QC-RSC")
  combined <- QCRSC(
    df      = data,
    order   = colData(data)$Injection_order,
    batch   = colData(data)$Batch,
    classes = classes_for_pmp,
    spar    = 0,
    minQC   = min_qc
  )
  diag_nonpositive(combined, "after QC-RSC")

  if (length(skip_batches) > 0) {
    skip_idx <- which(as.character(colData(combined)$Batch) %in% skip_batches)
    assay(combined, 1, withDimnames = FALSE)[, skip_idx] <- orig_mat[, skip_idx]
    message("  Restored pre-correction values for batch(es) with < ", min_qc, " QCs: ",
            paste(skip_batches, collapse = ", "))
    diag_nonpositive(combined, "after restore")
  }

  # Clamp any non-positive values introduced by spline overshoot in corrected
  # batches (small in number but would break RF imputation's internal log step)
  combined <- clamp_nonpositive(combined, "after QC-RSC")

  message("==> Imputation (RF on corrected data)")
  combined <- rf_impute_corrected(combined, obs_mask)

  list(pre = combined, post = combined, obs_mask = obs_mask)
}

correct_batchcorr <- function(data,
                              G          = seq(5, 35, by = 10),
                              modelNames = c("VVV", "VVE", "VEV", "VEE", "VEI", "VVI", "VII"),
                              qualRatio  = 0.4) {
  suppressPackageStartupMessages(library(batchCorr))

  obs_mask <- !is.na(assay(data, 1))

  message("==> Pre-imputation (LoD/2, required by batchCorr)")
  data <- lod2_impute(data)

  # batchCorr expects samples × features matrix
  mat  <- t(assay(data, "abundances"))
  meta <- as.data.frame(colData(data))

  message("==> Within-batch drift correction (batchCorr cluster-based spline)")
  batches        <- unique(as.character(meta$Batch))
  batch_corrObjs <- list()

  for (b in batches) {
    message("  Batch ", b)
    idx   <- which(as.character(meta$Batch) == b)
    bmat  <- mat[idx, , drop = FALSE]
    bmeta <- meta[idx, ]
    ord   <- order(bmeta$Injection_order)
    bmat  <- bmat[ord, , drop = FALSE]
    bmeta <- bmeta[ord, ]
    sgrp  <- ifelse(bmeta$QC == "QC", "QC", "Sample")

    bc <- tryCatch({
      correctDrift(
        peakTable    = bmat,
        injections   = bmeta$Injection_order,
        sampleGroups = sgrp,
        QCID         = "QC",
        G            = G,
        modelNames   = modelNames,
        CVlimit      = Inf,
        report       = FALSE
      )
    }, error = function(e) {
      message("    WARNING: correctDrift failed for batch ", b, ": ", conditionMessage(e))
      NULL
    })

    # A failed batch would otherwise be silently dropped from the output.
    if (is.null(bc))
      stop("batchCorr drift correction failed for batch ", b, " (", sum(bmeta$QC == "QC"),
           " QC sample(s)); batchcorr needs usable QC in every batch. ",
           "Use a recipe that tolerates QC-poor batches (e.g. loess:hybrid:combat).")
    batch_corrObjs[[b]] <- bc
  }

  if (length(batch_corrObjs) == 0) stop("correctDrift failed for all batches")

  if (length(batch_corrObjs) == 1) {
    message("==> Single batch detected — skipping mergeBatches, using corrected batch directly")
    b      <- names(batch_corrObjs)[1]
    bc     <- batch_corrObjs[[b]]

    # correctDrift() has no $peakTable field — its actual outputs (per its own
    # console messages) are $TestFeatsCorr (all corrected features) and
    # $TestFeatsFinal (after its internal QC-CV filter; identical to
    # TestFeatsCorr here since CVlimit = Inf disables that filter). Using the
    # nonexistent $peakTable silently gave NULL -> 0 kept features -> a
    # downstream SummarizedExperiment row-count mismatch crash.
    peak_corr <- bc$TestFeatsFinal
    if (is.null(peak_corr)) peak_corr <- bc$TestFeatsCorr
    if (is.null(peak_corr))
      stop("correctDrift() result for batch ", b, " has neither TestFeatsFinal nor ",
           "TestFeatsCorr. Available fields: ", paste(names(bc), collapse = ", "))

    b_idx        <- which(as.character(meta$Batch) == b)
    b_idx        <- b_idx[order(meta[b_idx, "Injection_order"])]
    peakTableOrg <- mat[b_idx, , drop = FALSE]

    # TestFeatsCorr/TestFeatsFinal's row coverage isn't documented -- warn
    # loudly rather than silently dropping samples if any are missing.
    missing_samples <- setdiff(rownames(peakTableOrg), rownames(peak_corr))
    if (length(missing_samples) > 0)
      message("  WARNING: ", length(missing_samples), " sample(s) from batch ", b,
              " missing from correctDrift()'s corrected table and will be dropped: ",
              paste(missing_samples, collapse = ", "))

    merged <- list(
      peakTableCorr = peak_corr,
      peakTableOrg  = peakTableOrg
    )
  } else {
    message("==> Merging batches")
    merged <- mergeBatches(batch_corrObjs, qualRatio = qualRatio)
  }

  kept_features <- colnames(merged$peakTableCorr)
  kept_samples  <- rownames(merged$peakTableCorr)

  pre <- data[kept_features, kept_samples]
  assay(pre, "abundances", withDimnames = FALSE) <- t(merged$peakTableOrg[kept_samples, ])

  combined <- pre
  n_batches <- length(unique(as.character(colData(pre)$Batch)))
  if (n_batches < 2) {
    message("==> Between-batch normalization skipped (single batch)")
    assay(combined, "abundances", withDimnames = FALSE) <- t(merged$peakTableCorr[kept_samples, ])
  } else {
    message("==> Between-batch normalization (batchCorr normalizeBatches)")
    sgrp_merged <- ifelse(colData(pre)$QC == "QC", "QC", "Sample")
    norm_result <- normalizeBatches(
      peakTableCorr = merged$peakTableCorr[kept_samples, ],
      batches       = as.character(colData(pre)$Batch),
      sampleGroup   = sgrp_merged,
      refGroup      = "QC",
      population    = "all",
      CVlimit       = Inf
    )
    assay(combined, "abundances", withDimnames = FALSE) <- t(norm_result$peakTable)
  }

  obs_mask <- obs_mask[kept_features, kept_samples, drop = FALSE]

  message("==> Imputation (RF on corrected data)")
  combined <- rf_impute_corrected(combined, obs_mask)

  list(pre = pre, post = combined, obs_mask = obs_mask)
}

# Selects the reference batch for CordBat.
# Prefers batches with QC samples and ranks by median robust QC RSD (MAD/median).
# Batches without QC samples are excluded from candidacy — their quality cannot
# be verified and they received no LOESS drift correction.
# Falls back to biological sample RSD only if no batch has QC samples.
select_ref_batch_cordbat <- function(se) {
  mat     <- assay(se, 1)
  cd      <- as.data.frame(colData(se))
  batches <- unique(as.character(cd$Batch))

  qc_batches <- intersect(batches, unique(as.character(cd$Batch[cd$QC == "QC"])))

  if (length(qc_batches) > 0) {
    rsd_med <- sapply(qc_batches, function(b) {
      idx <- which(as.character(cd$Batch) == b & cd$QC == "QC")
      if (length(idx) < 2) return(Inf)
      median(apply(mat[, idx, drop = FALSE], 1, function(x) {
        x <- x[is.finite(x) & x > 0]
        if (length(x) < 2) NA_real_ else mad(x) / median(x)
      }), na.rm = TRUE)
    })
    names(rsd_med) <- qc_batches
    message("  Batch QC RSD medians: ",
            paste(qc_batches, "=", round(rsd_med, 3), collapse = ", "))
    if (length(batches) > length(qc_batches))
      message("  Excluded from candidacy (no QC samples): ",
              paste(setdiff(batches, qc_batches), collapse = ", "))
  } else {
    message("  WARNING: no batches have QC samples — falling back to biological sample RSD")
    samp_idx <- which(cd$QC == "Sample")
    rsd_med <- sapply(batches, function(b) {
      idx <- intersect(which(as.character(cd$Batch) == b), samp_idx)
      if (length(idx) < 2) return(Inf)
      median(apply(mat[, idx, drop = FALSE], 1, function(x) {
        x <- x[is.finite(x) & x > 0]
        if (length(x) < 2) NA_real_ else sd(x) / mean(x)
      }), na.rm = TRUE)
    })
    names(rsd_med) <- batches
    qc_batches <- batches
  }

  ref <- names(rsd_med)[which.min(rsd_med)]
  message("  Auto-selected reference batch: ", ref)
  ref
}

# Internal: runs CordBat on a LoD/2-imputed SE.
# Transforms to log2 before calling CordBat, back-transforms after.
# ref_batch: batch ID string, or NULL for auto-selection.
run_cordbat <- function(combined, ref_batch) {
  if (!exists("CordBat", mode = "function")) {
    suppressPackageStartupMessages(library(igraph))
    source("R/Funcs_CordBat_algorithm.R")
  }

  n_batches <- length(unique(colData(combined)$Batch))
  if (n_batches < 2) {
    message("==> Batch correction skipped (only one batch detected)")
    return(combined)
  }

  if (is.null(ref_batch)) ref_batch <- select_ref_batch_cordbat(combined)

  combined <- clamp_nonpositive(combined, "before log2")
  message("==> Log2 transformation")
  mat_log <- log2(assay(combined, 1))

  X     <- t(mat_log)
  batch <- as.character(colData(combined)$Batch)
  # QC samples flagged so CordBat corrects them via the same coefficients
  # without including them in GGM estimation. ltQC treated as samples.
  group <- ifelse(colData(combined)$QC == "QC", "QC", "Sample")

  # StARS subsamples 70% of the reference batch repeatedly to select the GGM
  # regularisation parameter. Features that are near-constant within the
  # reference batch will be constant in many of those subsamples, crashing
  # scale(). Exclude them here and restore after correction — they will be
  # handled by RF imputation downstream anyway.
  ref_idx  <- which(batch == ref_batch)
  ref_var  <- apply(X[ref_idx, , drop = FALSE], 2, var, na.rm = TRUE)
  keep_idx <- which(is.finite(ref_var) & ref_var > .Machine$double.eps)
  n_excl   <- ncol(X) - length(keep_idx)
  if (n_excl > 0)
    message("  Excluding ", n_excl, " near-constant features in reference batch",
            " from CordBat (insufficient variance for GGM subsampling)")

  X_input <- X[, keep_idx, drop = FALSE]

  message("==> Between-batch correction (CordBat, ref = ", ref_batch, ")")
  result <- tryCatch(
    CordBat(X = X_input, batch = batch, group = group, grouping = FALSE,
            ref.batch = ref_batch, eps = 1e-5, print.detail = FALSE),
    error = function(e) stop("CordBat failed: ", conditionMessage(e))
  )

  X_cor_sub <- result$X.cor.withQC
  if (is.null(X_cor_sub)) X_cor_sub <- result$X.cor

  # Reinsert corrected values; excluded features keep their LoD/2 log2 values
  X_cor <- X
  X_cor[, keep_idx] <- X_cor_sub

  message("==> Back-transforming to raw scale")
  assay(combined, 1, withDimnames = FALSE) <- t(2^X_cor)
  combined
}


# Runs one WaveICA_2.0() call and returns the corrected raw-scale matrix
# (samples transposed back to features x samples, to match this pipeline's
# assay convention). NA in k means "auto" (2 x n_batches, WaveICA2.0's own
# implicit default in this pipeline) -- resolved here, not by the caller.
run_waveica_once <- function(data, alpha, cutoff, k, wf) {
  k_eff <- if (is.na(k)) length(unique(colData(data)$Batch)) * 2 else k
  # WaveICA_2.0()'s modwt() decomposition operates on data[,j] in whatever
  # row order it's given -- Injection_Order is only used afterward, for the
  # GAM component test against already-decomposed coefficients (verified
  # against source). Its own example code always pre-sorts by injection
  # order before calling. This pipeline's assay column order is whatever
  # MSDIAL exported, not guaranteed to be injection order -- so sort before
  # calling and unsort the result back to the caller's original column order.
  ord     <- order(colData(data)$Injection_order)
  unorder <- order(ord)
  result <- WaveICA_2.0(
    data            = t(assay(data, 1))[ord, , drop = FALSE],
    wf              = wf,
    Injection_Order = as.numeric(colData(data)$Injection_order)[ord],
    alpha           = alpha,
    Cutoff          = cutoff,
    K               = k_eff
  )
  list(mat = t(result$data_wave[unorder, , drop = FALSE]), k_eff = k_eff)
}

# Auto-selects WaveICA2.0's (alpha, Cutoff, K) from the cross-product of
# alpha_grid/cutoff_grid/k_grid -- each a vector from a comma-separated env
# var (WAVEICA_ALPHA/WAVEICA_CUTOFF/WAVEICA_K); a single value in every grid
# keeps today's fixed behaviour (one WaveICA_2.0() call, no search); more
# than one candidate overall triggers this search. NA within k_grid means
# "auto" (2 x n_batches).
#
# WaveICA2.0 never uses QC or ltQC to fit itself -- it corrects using only
# injection order -- so evaluating it against either afterward is a genuine
# held-out check regardless of which one is chosen (unlike a QC-anchored
# drift method, where evaluating against QC would be circular). eval_group
# is QC_REFERENCE: the study-wide reference, since the score compares
# injections across batches (sQC only when one pool serves the whole study).
#
# Three metrics are computed per candidate:
#   - eval_group/Sample D-ratio -- primary, selects the winner among
#     candidates that pass the guard below. Consistent with every other
#     auto-selection in this pipeline (combat_correct(), sva_correct(),
#     auto_select_drift_correction()).
#   - eval_dist_ratio() (PCA-space distance ratio of eval_group vs Sample) --
#     doubles as a guard, not just informational. D-ratio alone can be
#     minimized by a candidate that shrinks Sample variance faster than
#     eval_group variance (destroying biological signal, not removing
#     technical noise) or, separately, by one that inflates within-group
#     scatter among eval_group replicates themselves (which should stay tight
#     regardless of correction) -- both were observed in real runs (WaveICA2.0
#     and WaveICA v1 respectively) where the D-ratio "winner" had visibly
#     worse QC/ltQC replicate clustering in PCA than doing nothing. dist_ratio
#     is a ratio (like D-ratio), so it's insensitive to uniform rescaling,
#     making it a well-suited guard: any candidate whose dist_ratio is worse
#     than the UNCORRECTED baseline's is excluded before picking the D-ratio
#     winner, rather than trusting D-ratio alone to catch this.
#   - eval_qc_homogeneity()'s PERMANOVA R²(Batch) -- informational only.
#     Directly asks whether batch-driven clustering went down, a genuinely
#     different axis from the noise-vs-signal question D-ratio/dist_ratio
#     answer. Not used as a guard since it's vulnerable to the same
#     within-group-scatter inflation dist_ratio's guard already catches.
# All three are printed for every candidate so a disagreement -- or a guard
# exclusion -- is visible (same reasoning as auto_select_drift_correction()
# printing ltQC/Sample D-ratio alongside pooled LOO-CV score for its QC-tier
# candidates).
#
# Candidates run in parallel via foreach, reusing this pipeline's existing
# registerDoParallel() setup (notame-workflow.r). WaveICA_2.0() itself calls
# parallel::mclapply() internally (see its own R/WaveICA_2.0.R upstream,
# github.com/dengkuistat/WaveICA_2.0), defaulting to 2 cores independently of
# anything this pipeline configures -- so each outer worker pins
# options(mc.cores = 1) for the duration of its own WaveICA_2.0() call, to
# keep this pipeline's N_CORES/foreach grid the only source of parallelism.
# Without that, n_outer_workers x 2 processes would compete for the same
# cores instead of actually parallelizing.
select_waveica_params <- function(data, alpha_grid, cutoff_grid, k_grid, wf, eval_group = "ltQC",
                                   obs_mask = NULL) {
  suppressPackageStartupMessages(library(foreach))

  grid <- expand.grid(alpha = alpha_grid, cutoff = cutoff_grid, k = k_grid)

  if (nrow(grid) == 1) {
    once <- run_waveica_once(data, grid$alpha[1], grid$cutoff[1], grid$k[1], wf)
    message("  WaveICA2.0 parameters: alpha=", grid$alpha[1], ", Cutoff=", grid$cutoff[1],
            ", K=", once$k_eff, ", wf=", wf)
    return(once$mat)
  }

  message("  Auto-selecting WaveICA2.0 parameters (", nrow(grid),
          " combination(s), evaluated against ", eval_group, "/Sample)")

  baseline_dist_ratio <- eval_dist_ratio(data, group1 = eval_group, group2 = "Sample")

  results <- foreach(i = seq_len(nrow(grid))) %dopar% {
    options(mc.cores = 1)
    once <- tryCatch(run_waveica_once(data, grid$alpha[i], grid$cutoff[i], grid$k[i], wf),
                      error = function(e) NULL)
    if (is.null(once)) {
      list(mat = NULL, k_eff = NA_real_, dratio = NA_real_, dist_ratio = NA_real_, permanova_r2 = NA_real_)
    } else {
      se_trial <- data
      assay(se_trial, 1, withDimnames = FALSE) <- once$mat
      list(
        mat          = once$mat,
        k_eff        = once$k_eff,
        dratio       = eval_ltqc_dratio(se_trial, reference_group = eval_group, mask = obs_mask),
        dist_ratio   = eval_dist_ratio(se_trial, group1 = eval_group, group2 = "Sample"),
        permanova_r2 = eval_qc_homogeneity(se_trial, group = eval_group)$permanova_r2
      )
    }
  }

  dratios     <- vapply(results, `[[`, numeric(1), "dratio")
  dist_ratios <- vapply(results, `[[`, numeric(1), "dist_ratio")
  # Guard: skipped (every candidate passes) if the uncorrected baseline itself
  # couldn't be computed -- otherwise excludes any candidate that leaves
  # eval_group replicates more spread out (relative to Sample) than doing
  # nothing at all.
  passes_guard <- if (is.na(baseline_dist_ratio)) {
    rep(TRUE, nrow(grid))
  } else {
    !is.na(dist_ratios) & dist_ratios <= baseline_dist_ratio
  }

  for (i in seq_len(nrow(grid))) {
    r <- results[[i]]
    guard_note <- if (!passes_guard[i]) "  [excluded: dist_ratio worse than uncorrected]" else ""
    message("    alpha=", grid$alpha[i], ", Cutoff=", grid$cutoff[i], ", K=", r$k_eff,
            ": ", eval_group, "/Sample D-ratio = ", if (is.na(r$dratio)) "NA" else round(r$dratio, 4),
            ", dist_ratio = ", if (is.na(r$dist_ratio)) "NA" else round(r$dist_ratio, 4),
            ", ", eval_group, " PERMANOVA R2(Batch) = ",
            if (is.na(r$permanova_r2)) "NA" else round(r$permanova_r2, 4),
            guard_note)
  }

  eligible <- which(passes_guard & !is.na(dratios))
  if (length(eligible) == 0) {
    message("  No candidate passed the dist_ratio guard (or had a computable ", eval_group,
            "/Sample D-ratio) -- defaulting to alpha=", alpha_grid[1], ", Cutoff=", cutoff_grid[1])
    once <- run_waveica_once(data, alpha_grid[1], cutoff_grid[1], k_grid[1], wf)
    return(once$mat)
  }

  winner <- eligible[which.min(dratios[eligible])]
  message("  Selected: alpha=", grid$alpha[winner], ", Cutoff=", grid$cutoff[winner],
          ", K=", results[[winner]]$k_eff,
          "  (", eval_group, "/Sample D-ratio = ", round(dratios[winner], 4), ")")
  results[[winner]]$mat
}

correct_waveica <- function(data, alpha = 0.05, cutoff = 0.10, K = NA_real_, wf = "haar",
                             eval_group = "ltQC") {
  suppressPackageStartupMessages(library(WaveICA2.0))

  obs_mask <- !is.na(assay(data, 1))
  data     <- lod2_impute(data)

  message("==> WaveICA2.0 correction")
  assay(data, 1, withDimnames = FALSE) <- select_waveica_params(
    data, alpha_grid = alpha, cutoff_grid = cutoff, k_grid = K, wf = wf, eval_group = eval_group,
    obs_mask = obs_mask
  )

  message("==> Imputation (RF on corrected data)")
  combined <- rf_impute_corrected(data, obs_mask)

  list(pre = combined, post = combined, obs_mask = obs_mask)
}


# Original WaveICA (Deng et al.), as an alternative to WaveICA2.0 (waveica).
# Unlike WaveICA2.0, this version takes batch labels directly rather than
# using injection order as a proxy for batch structure -- preferable when
# batch labels are known and reliable, since it tests ICA components against
# the real grouping variable instead of a continuous stand-in for it.
#
# Defaults (wf, K, t, t2, alpha) are the package's own, not tuned for this
# pipeline. `group` (a biological group protected from removal via `t2`) is
# not exposed: the notame format here has no biological-group column.
# WaveICA v1's `alpha` is the same kind of parameter as WaveICA2.0's (an ICA
# spatial/temporal independence trade-off); it's a separate setting
# (WAVEICA_V1_ALPHA) only because the packages are tuned separately.
#
# run_waveica_v1_once(): one WaveICA() call, returning the corrected raw-scale
# matrix (features x samples). NA in k means "auto" (2 x n_batches, kept for
# parity with WAVEICA_K; not a package default).
run_waveica_v1_once <- function(data, alpha, t, k, t2, wf) {
  k_eff <- if (is.na(k)) length(unique(colData(data)$Batch)) * 2 else k
  # Same data-ordering contract as WaveICA_2.0() (see run_waveica_once()'s
  # comment) -- WaveICA()'s modwt() decomposition also assumes the input is
  # already in injection-order sequence, with no internal reordering (its own
  # example code pre-sorts before calling). Sort before calling, unsort the
  # result back; `batch` must be permuted alongside `data` since normFact()'s
  # test needs row-for-row correspondence between them.
  ord     <- order(colData(data)$Injection_order)
  unorder <- order(ord)
  result <- WaveICA(
    data  = t(assay(data, 1))[ord, , drop = FALSE],
    wf    = wf,
    batch = as.character(colData(data)$Batch)[ord],
    group = NULL,
    K     = k_eff,
    t     = t,
    t2    = t2,
    alpha = alpha
  )
  list(mat = t(result$data_wave[unorder, , drop = FALSE]), k_eff = k_eff)
}

# Auto-selects WaveICA (v1)'s (alpha, t, K) from the cross-product of
# alpha_grid/t_grid/k_grid -- each a vector from a comma-separated env var
# (WAVEICA_V1_ALPHA/WAVEICA_V1_T/WAVEICA_V1_K); a single value in every grid
# keeps today's fixed behaviour (one WaveICA() call, no search); more than
# one value overall triggers a search over the full cross-product, evaluated
# against eval_group/Sample D-ratio (primary selection, among candidates that
# pass the dist_ratio guard) with PERMANOVA R2(Batch) printed alongside every
# candidate as an informational cross-check -- same design, and same
# dist_ratio-guard rationale, as select_waveica_params() for WaveICA2.0 (see
# its docstring for why D-ratio alone isn't trusted). t2 is not searched: it
# protects components correlated with an optional biological `group` variable
# this pipeline doesn't supply (always NULL here), so it has no effect on the
# result and isn't worth a grid dimension.
#
# Unlike WaveICA2.0, WaveICA (v1) has no internal mclapply(), so candidates
# here don't need mc.cores pinned inside each foreach worker.
select_waveica_v1_params <- function(data, alpha_grid, t_grid, k_grid, t2, wf, eval_group = "ltQC",
                                      obs_mask = NULL) {
  suppressPackageStartupMessages(library(foreach))

  grid <- expand.grid(alpha = alpha_grid, t = t_grid, k = k_grid)

  if (nrow(grid) == 1) {
    once <- run_waveica_v1_once(data, grid$alpha[1], grid$t[1], grid$k[1], t2, wf)
    message("  WaveICA (v1) parameters: alpha=", grid$alpha[1], ", t=", grid$t[1],
            ", K=", once$k_eff, ", t2=", t2, ", wf=", wf)
    return(once$mat)
  }

  message("  Auto-selecting WaveICA (v1) parameters (", nrow(grid),
          " combination(s), evaluated against ", eval_group, "/Sample)")

  baseline_dist_ratio <- eval_dist_ratio(data, group1 = eval_group, group2 = "Sample")

  results <- foreach(i = seq_len(nrow(grid))) %dopar% {
    once <- tryCatch(run_waveica_v1_once(data, grid$alpha[i], grid$t[i], grid$k[i], t2, wf),
                      error = function(e) NULL)
    if (is.null(once)) {
      list(mat = NULL, k_eff = NA_real_, dratio = NA_real_, dist_ratio = NA_real_, permanova_r2 = NA_real_)
    } else {
      se_trial <- data
      assay(se_trial, 1, withDimnames = FALSE) <- once$mat
      list(
        mat          = once$mat,
        k_eff        = once$k_eff,
        dratio       = eval_ltqc_dratio(se_trial, reference_group = eval_group, mask = obs_mask),
        dist_ratio   = eval_dist_ratio(se_trial, group1 = eval_group, group2 = "Sample"),
        permanova_r2 = eval_qc_homogeneity(se_trial, group = eval_group)$permanova_r2
      )
    }
  }

  dratios     <- vapply(results, `[[`, numeric(1), "dratio")
  dist_ratios <- vapply(results, `[[`, numeric(1), "dist_ratio")
  passes_guard <- if (is.na(baseline_dist_ratio)) {
    rep(TRUE, nrow(grid))
  } else {
    !is.na(dist_ratios) & dist_ratios <= baseline_dist_ratio
  }

  for (i in seq_len(nrow(grid))) {
    r <- results[[i]]
    guard_note <- if (!passes_guard[i]) "  [excluded: dist_ratio worse than uncorrected]" else ""
    message("    alpha=", grid$alpha[i], ", t=", grid$t[i], ", K=", r$k_eff,
            ": ", eval_group, "/Sample D-ratio = ", if (is.na(r$dratio)) "NA" else round(r$dratio, 4),
            ", dist_ratio = ", if (is.na(r$dist_ratio)) "NA" else round(r$dist_ratio, 4),
            ", ", eval_group, " PERMANOVA R2(Batch) = ",
            if (is.na(r$permanova_r2)) "NA" else round(r$permanova_r2, 4),
            guard_note)
  }

  eligible <- which(passes_guard & !is.na(dratios))
  if (length(eligible) == 0) {
    message("  No candidate passed the dist_ratio guard (or had a computable ", eval_group,
            "/Sample D-ratio) -- defaulting to alpha=", alpha_grid[1], ", t=", t_grid[1])
    once <- run_waveica_v1_once(data, alpha_grid[1], t_grid[1], k_grid[1], t2, wf)
    return(once$mat)
  }

  winner <- eligible[which.min(dratios[eligible])]
  message("  Selected: alpha=", grid$alpha[winner], ", t=", grid$t[winner],
          ", K=", results[[winner]]$k_eff,
          "  (", eval_group, "/Sample D-ratio = ", round(dratios[winner], 4), ")")
  results[[winner]]$mat
}

# "complete"-kind entry point for batch_method=waveica_v1 (see
# BATCH_METHOD_REGISTRY) -- takes the already drift-corrected, LoD/2-imputed
# `combined` SE from run_correction() and returns a corrected SE; LoD/2
# imputation and RF imputation are handled by run_correction() itself for
# this kind, same contract as run_cordbat(). Unlike run_cordbat(), no
# clamp/log2/2^ wrapping -- WaveICA (v1), like WaveICA2.0, operates directly
# on raw intensity scale by design (see WaveICA.R upstream).
#
# Not "atomic" (unlike WaveICA2.0): WaveICA v1 never sees injection order and
# its component test is a one-way ANOVA on per-batch means, so it cannot
# remove within-batch drift itself. Pair it with a drift step (e.g.
# loess:hybrid:waveica_v1) when drift is present; none:none:waveica_v1 is
# batch-only correction.
run_waveica_v1 <- function(combined, wf, alpha_grid, t_grid, k_grid, t2, eval_group,
                            obs_mask = NULL) {
  suppressPackageStartupMessages(library(WaveICA))

  n_batches <- length(unique(colData(combined)$Batch))
  if (n_batches < 2) {
    message("==> Batch correction skipped (only one batch detected)")
    return(combined)
  }

  message("==> WaveICA (v1) correction")
  assay(combined, 1, withDimnames = FALSE) <- select_waveica_v1_params(
    combined, alpha_grid = alpha_grid, t_grid = t_grid, k_grid = k_grid, t2 = t2, wf = wf,
    eval_group = eval_group, obs_mask = obs_mask
  )
  combined
}
