# ─────────────────────────────────────────────────────────────────────────────
# Batch correction: run_correction(), the method registry and method wrappers.
# Methods that need a complete matrix get LoD/2 placeholders; HarmonizR
# (combat, limma) and pmp QC-RSC work around the gaps. All end with RF
# imputation on the corrected data, so batch and drift don't shape the imputed
# values. obs_mask (features x samples, logical) marks originally observed
# values: it restores NAs before RF imputation and goes on to the QC metrics.
# ─────────────────────────────────────────────────────────────────────────────

# LoD/2 placeholders: each NA becomes half the feature's smallest value in the
# same batch (0.5 if the batch has none). Per batch because signal levels
# differ between batches.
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

# Puts NA back where obs_mask is FALSE (dims must match se), then RF-imputes.
# notame-workflow.r sets the ntree/maxiter options; the fallbacks are
# missForest's defaults. The held-out sQC refits (heldout_qc_values()) set
# notame_workflow.skip_impute: they are scored on observed values only.
rf_impute_corrected <- function(se, obs_mask) {
  assay(se, 1, withDimnames = FALSE)[!obs_mask] <- NA
  if (isTRUE(getOption("notame_workflow.skip_impute"))) return(se)
  ntree   <- getOption("notame_workflow.impute_ntree", 100L)
  maxiter <- getOption("notame_workflow.impute_maxiter", 10L)
  t0 <- Sys.time()
  out <- impute_rf(se, parallelize = "variables", ntree = ntree, maxiter = maxiter)
  message(sprintf("    RF imputation: %.1f min (ntree = %d, maxiter = %d)",
                  as.numeric(difftime(Sys.time(), t0, units = "mins")), ntree, maxiter))
  out
}

# Number of non-positive or non-finite values, excluding real NA (undetected).
# Same selection as clamp_nonpositive(). NaN needs is.nan(): is.na(NaN) is
# TRUE, so !is.na() alone would skip a NaN a method produced (e.g. ComBat on a
# thin batch). is.nan(NA) is FALSE, so real NA stays out.
count_nonpositive <- function(se) {
  m <- assay(se, 1)
  sum((!is.na(m) | is.nan(m)) & (!is.finite(m) | m <= 0))
}

# Replaces non-positive and non-finite values (real NA excluded, NaN included;
# see count_nonpositive()) with half the feature's own smallest positive
# value, so they stay at the bottom of that feature's range. A feature with no
# positive value uses half the global smallest. Methods that divide by a
# fitted trend (SERRF, batchCorr, QC-RSC) give such values where the fit
# reaches zero or below; log2 and RF imputation need positive input.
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

# ComBat can return NaN/Inf for a feature without erroring (thin batch,
# near-zero variance in one batch). Flooring those would be wrong: the value
# says nothing about abundance, and one constant in every batch would look like
# a perfectly removed batch effect. Such rows revert to log_mat (ComBat's
# input), so the feature keeps drift correction but gets no batch correction,
# as ComBat does for zero-variance features. Only NaN/Inf count; NA is
# expected. Returns list(mat, n_reverted, reverted_features) for logging.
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

# Between-batch correction with HarmonizR (Voss et al. 2022): ComBat (Johnson
# et al. 2007) or limma's removeBatchEffect on the measured values, without
# imputing first, so no placeholder shapes a batch's shift. Per feature, a
# batch with fewer than 2 values (1 for mean-only ComBat) is left out and its
# values come back NA; a feature with enough values in only one batch comes
# back unchanged. HarmonizR needs samples grouped by batch, so columns are
# sorted for the call and put back. Input and output: log2, features x samples.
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
  # With MIN_BATCH_DETECTION >= 2 both counts are 0. Below that, HarmonizR
  # leaves values out, and a feature whose pattern of usable batches no other
  # feature shares comes back uncorrected (ComBat needs more than one feature
  # per sub-matrix).
  n_blank <- sum(!is.na(log_mat) & is.na(out))
  n_uncorrected <- sum(rowSums(abs(out - log_mat) > 1e-12, na.rm = TRUE) == 0)
  if (n_blank > 0 || n_uncorrected > 0)
    message(sprintf("    HarmonizR: %d value(s) left out (too few values in their batch; imputed afterwards), %d feature(s) left uncorrected -- MIN_BATCH_DETECTION >= 2 avoids both",
                    n_blank, n_uncorrected))
  out
}

combat_mode_number <- function(mean_only, par_prior)
  if (par_prior) (if (mean_only) 2L else 1L) else (if (mean_only) 4L else 3L)

# ComBat via harmonize_batches(). `combined` is log2 and keeps its gaps;
# returns the corrected log2 matrix (the caller back-transforms).
# mean_only / par_prior: TRUE, FALSE or "auto". "auto" tries both values and
# keeps the lowest ltQC/Sample D-ratio (eval_ltqc_dratio()). Nothing before
# this step fits on ltQC, so it is a fair check for under- or over-correction;
# the recipe's ltQC metrics are then flagged ltqc_used_in_selection. If no
# D-ratio can be computed, falls back to mean.only = TRUE, par.prior = TRUE.
# Attribute "batch_log": one row per candidate (status ok / fit_failed /
# no_ltqc_fallback, ltqc_dratio, selected, n_reverted, reverted_features),
# written to combat_selection.csv.
combat_correct <- function(combined, mean_only = "auto", par_prior = "auto", obs_mask = NULL, cores = 1L) {
  suppressPackageStartupMessages(library(sva))
  run_combat <- function(mo, pp)
    harmonize_batches(log_mat, batch, "ComBat", combat_mode_number(mo, pp), cores)
  # as.character() first: Batch can be a factor that keeps levels of batches
  # whose samples were all removed. An empty level makes ComBat's design
  # matrix singular.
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

# limma's removeBatchEffect via harmonize_batches(). `combined` is log2 and
# keeps its gaps; returns the corrected log2 matrix.
limma_correct <- function(combined, cores = 1L) {
  # as.character(): see combat_correct().
  harmonize_batches(assay(combined, 1), as.character(colData(combined)$Batch), "limma", cores = cores)
}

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

# Batch methods (R/method_spec.R has the full vocabulary). `kind` tells
# run_correction() what to do around fn:
#   "none"      -- no between-batch step.
#   "log2_gaps" -- clamp, log2, fn(combined, params), 2^. fn returns a
#                  corrected log2 matrix. Gaps stay NA (HarmonizR).
#   "complete"  -- fn(combined, params) gets an LoD/2-imputed SE and returns a
#                  corrected SE; fn handles its own scale.
#   "atomic"    -- fn(data, params) gets the original input and returns
#                  list(pre, post, obs_mask); it does its own drift, imputation
#                  and RF step. Preflight forces drift_method = "none" for these
#                  (ATOMIC_BATCH_METHODS in R/method_spec.R).
BATCH_METHOD_REGISTRY <- list(
  none = list(kind = "none"),
  combat = list(kind = "log2_gaps", fn = function(se, p)
    combat_correct(se, mean_only = p$combat_mean_only, par_prior = p$combat_par_prior, obs_mask = p$obs_mask,
                   cores = p$n_cores)),
  limma = list(kind = "log2_gaps", fn = function(se, p) limma_correct(se, cores = p$n_cores)),
  ruv_s = list(kind = "complete", fn = function(se, p)
    ruvs_qc(se, replicates = ruv_replicate_groups(colData(se), p$qc_reference), k = p$ruv_k)),
  batchcorr  = list(kind = "atomic", fn = function(data, p) correct_batchcorr(data)),
  waveica = list(kind = "complete", fn = function(se, p)
    run_waveica(se, wf = p$waveica_wf, alpha_grid = p$waveica_alpha,
                t_grid = p$waveica_t, k_grid = p$waveica_k,
                eval_group = p$qc_reference, obs_mask = p$obs_mask)),
  pmp_qcrsc = list(kind = "atomic", fn = function(data, p)
    correct_pmp_qcrsc(data, min_qc = max(4L, p$min_qc_per_batch, p$min_qc_nonlinear))),
  serrf     = list(kind = "atomic", fn = function(data, p) correct_serrf(data, num = p$serrf_num_eff, n_cores = p$n_cores)),
  tiger     = list(kind = "atomic", fn = function(data, p) correct_tiger(data, p))
)

# Runs one recipe: the drift step (R/drift_correction.R),
# then the batch step from BATCH_METHOD_REGISTRY, then RF imputation. `params`
# is the shared list of resolved settings from notame-workflow.r. Returns
# list(pre, post, obs_mask, drift_log, batch_log); "atomic" methods return
# only the first three.
run_correction <- function(data, drift_method = "none", basis = "none",
                            batch_method = "none", params = list()) {
  entry <- BATCH_METHOD_REGISTRY[[batch_method]]
  if (is.null(entry)) stop("Unknown batch_method: ", batch_method)

  if (entry$kind == "atomic") return(entry$fn(data, params))

  # --- 1. Drift step ---
  drift_log <- NULL  # set only for drift_method="auto"
  if (drift_method == "none") {
    combined <- data
  } else if (drift_method == "auto") {
    auto_result <- auto_select_drift_correction(data, basis = basis,
        loess_spans = params$auto_loess_spans, huber_ks = params$auto_huber_ks,
        spline_spars = params$auto_spline_spars,
        sample_loess_spans = params$auto_sample_loess_spans,
        sample_huber_ks = params$auto_sample_huber_ks,
        sample_spline_spars = params$auto_sample_spline_spars,
        min_qc_per_batch = params$min_qc_per_batch,
        min_ltqc_validate = params$min_ltqc_validate,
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

  # combat and waveica score their candidates' D-ratio on observed values
  # only, like the final summary does. Other methods ignore it.
  params$obs_mask <- obs_mask

  if (entry$kind == "none") {
    message("==> Imputation (RF on corrected data)")
    combined <- rf_impute_corrected(combined, obs_mask)
    return(list(pre = combined, post = combined, obs_mask = obs_mask, drift_log = drift_log,
                batch_log = NULL))
  }

  # LoD/2 fill before a batch method that requires a complete matrix
  # ("complete" kind); "log2_gaps" keeps its gaps for HarmonizR.
  if (entry$kind == "complete") combined <- lod2_impute(combined)
  pre <- combined

  batch_log <- NULL  # set only by combat_correct()

  if (n_batches < 2) {
    message("==> Batch correction skipped (only one batch detected)")
  } else if (entry$kind == "log2_gaps") {
    combined <- clamp_nonpositive(combined, "before log2")
    message("==> Log2 transformation")
    assay(combined, 1, withDimnames = FALSE) <- log2(assay(combined, 1))
    message("==> Between-batch correction (", batch_method, ")")
    # Read batch_log before assay<-, which drops attributes.
    corrected_mat <- entry$fn(combined, params)
    batch_log <- attr(corrected_mat, "batch_log")
    assay(combined, 1, withDimnames = FALSE) <- corrected_mat
    message("==> Back-transforming to raw scale")
    assay(combined, 1, withDimnames = FALSE) <- 2^assay(combined, 1)
    # Values HarmonizR left out (too few in their batch) are imputed below with
    # the other gaps, and from here on count as missing in the QC metrics.
    obs_mask <- obs_mask & !is.na(assay(combined, 1))
  } else {
    message("==> Between-batch correction (", batch_method, ")")
    combined <- entry$fn(combined, params)
  }

  message("==> Imputation (RF on corrected data)")
  combined <- rf_impute_corrected(combined, obs_mask)

  list(pre = pre, post = combined, obs_mask = obs_mask, drift_log = drift_log, batch_log = batch_log)
}

# Prints per-batch counts of non-positive (and NA) values, to see which
# batches QC-RSC distorts.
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

  # Batches with fewer than min_qc QCs: pmp leaves their QCs out of the fit
  # but still extrapolates the spline into them, giving wild values. Their
  # original values are restored after QCRSC.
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

  fix <- pmp_restore_gaps(assay(combined, 1), orig_mat, obs_mask, cd$QC == "QC",
                          as.character(cd$Batch), min_qc)
  if (fix$n_raw > 0)
    message("  ", fix$n_raw, " measured value(s) left uncorrected: their feature has < ", min_qc,
            " measured sQC in that batch, where pmp gives NA")
  assay(combined, 1, withDimnames = FALSE) <- fix$mat
  combined <- clamp_nonpositive(combined, "after QC-RSC")

  message("==> Imputation (RF on corrected data)")
  combined <- rf_impute_corrected(combined, obs_mask)

  list(pre = combined, post = combined, obs_mask = obs_mask, n_nonpositive = fix$n_nonpositive)
}

# pmp's QCRSC() output `out` vs its input `orig` (features x injections).
# pmp (sbcWrapper()) returns NA for a feature's whole batch when that batch has
# < min_qc measured sQC values for it: those measured values go back to raw,
# as the drift fits leave a feature with too few sQC (imputing them would
# replace real measurements). pmp also turns results <= 0 into NA: those
# become 0 and, with any Inf from a fit of exactly zero, are floored by the
# caller like every method's non-positive output. Returns list(mat, n_raw,
# n_nonpositive).
pmp_restore_gaps <- function(out, orig, obs_mask, is_qc, batch, min_qc) {
  few_qc <- matrix(FALSE, nrow(out), ncol(out))
  for (b in unique(batch))
    few_qc[, batch == b] <- rowSums(!is.na(orig[, is_qc & batch == b, drop = FALSE])) < min_qc
  lost     <- obs_mask & is.na(out)
  keep_raw <- lost & few_qc
  out[keep_raw] <- orig[keep_raw]
  out[lost & !few_qc] <- 0
  list(mat = out, n_raw = sum(keep_raw),
       n_nonpositive = sum(obs_mask & (!is.finite(out) | out <= 0)))
}

# batchCorr fits a batch only between its first and last sQC. Injections
# outside that span get the nearest end sQC's correction factor (corrected /
# raw), as the other drift fits hold their curve's end value
# (clamp_to_range()). They are added, in injection order, to the fields
# mergeBatches() and the single-batch path read. bmat: the whole batch,
# injections x features, sorted by injection order (inj).
batchcorr_hold_ends <- function(bc, bmat, inj, is_qc) {
  qc_inj <- inj[is_qc]
  inside <- inj >= min(qc_inj) & inj <= max(qc_inj)
  first  <- which(is_qc & inj == min(qc_inj))[1]
  last   <- which(is_qc & inj == max(qc_inj))[1]
  extend <- function(corr) {
    if (is.null(corr)) return(NULL)
    raw <- bmat[, colnames(corr), drop = FALSE]
    out <- raw
    out[inside, ] <- corr
    for (side in list(list(rows = which(inj < min(qc_inj)), ref = first),
                      list(rows = which(inj > max(qc_inj)), ref = last))) {
      if (length(side$rows) == 0) next
      f <- out[side$ref, ] / raw[side$ref, ]
      f[!is.finite(f) | f <= 0] <- 1
      out[side$rows, ] <- sweep(raw[side$rows, , drop = FALSE], 2, f, "*")
    }
    out
  }
  bc$TestInjs       <- inj
  bc$TestFeats      <- bmat[, colnames(bc$TestFeats), drop = FALSE]
  bc$TestFeatsCorr  <- extend(bc$TestFeatsCorr)
  bc$TestFeatsFinal <- extend(bc$TestFeatsFinal)
  bc
}

# modelNames: batchCorr's defaults, with VII first. batchCorr merges the
# models' BICs in order and fails outright ("invalid 'length' argument") when
# the first one can't be fitted, as VVV can't with few features per sQC. VII
# always fits; mclust still picks the best BIC, so the order changes nothing else.
correct_batchcorr <- function(data,
                              G          = seq(5, 35, by = 10),
                              modelNames = c("VII", "VVV", "VVE", "VEV", "VEE", "VEI", "VVI"),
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
    inj   <- bmeta$Injection_order
    # batchCorr refuses injections before the first or after the last sQC;
    # they are fitted without and held afterwards (batchcorr_hold_ends()).
    qc_inj <- inj[sgrp == "QC"]
    inside <- if (length(qc_inj) >= 2) inj >= min(qc_inj) & inj <= max(qc_inj) else rep(TRUE, length(inj))

    reason <- NULL
    bc <- tryCatch({
      correctDrift(
        peakTable    = bmat[inside, , drop = FALSE],
        injections   = inj[inside],
        sampleGroups = sgrp[inside],
        QCID         = "QC",
        G            = G,
        modelNames   = modelNames,
        CVlimit      = Inf,
        report       = FALSE
      )
    }, error = function(e) { reason <<- conditionMessage(e); NULL })

    # A failed batch would otherwise be silently dropped from the output.
    if (is.null(bc))
      stop("batchCorr drift correction failed for batch ", b, " (", length(qc_inj), " sQC): ", reason,
           ". batchcorr needs usable sQC in every batch; use a recipe with its own drift step, e.g. ",
           if (length(batches) == 1) "auto:hybrid:none" else "auto:hybrid:combat", ".")
    if (!all(inside)) {
      message("    ", sum(!inside), " injection(s) outside the sQC range: correction held at the nearest sQC")
      bc <- batchcorr_hold_ends(bc, bmat, inj, sgrp == "QC")
    }
    batch_corrObjs[[b]] <- bc
  }

  if (length(batch_corrObjs) == 0) stop("correctDrift failed for all batches")

  if (length(batch_corrObjs) == 1) {
    message("==> Single batch detected — skipping mergeBatches, using corrected batch directly")
    b      <- names(batch_corrObjs)[1]
    bc     <- batch_corrObjs[[b]]

    # correctDrift() has no $peakTable (reading it gives NULL). Its output is
    # $TestFeatsFinal, after a QC-CV filter that CVlimit = Inf turns off, so
    # it equals $TestFeatsCorr.
    peak_corr <- bc$TestFeatsFinal
    if (is.null(peak_corr)) peak_corr <- bc$TestFeatsCorr
    if (is.null(peak_corr))
      stop("correctDrift() result for batch ", b, " has neither TestFeatsFinal nor ",
           "TestFeatsCorr. Available fields: ", paste(names(bc), collapse = ", "))

    b_idx        <- which(as.character(meta$Batch) == b)
    b_idx        <- b_idx[order(meta[b_idx, "Injection_order"])]
    peakTableOrg <- mat[b_idx, , drop = FALSE]

    # Their row coverage is undocumented, so warn about any dropped sample.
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

# WaveICA (Deng et al. 2019): tests ICA components against the batch labels.
# `group` (biology to protect) is NULL: the notame format has no
# biological-group column.
# One WaveICA() call, on log2 data: batch effects come off as fold changes and
# the back-transformed result stays positive. (On the raw scale, subtracting a
# batch offset pushed low values below zero.) WaveICA() adds each feature's
# mean back after removing components (imodwt(y) + mean(data_temp)). That is
# right only if the removed components carried the whole mean: with none
# removed it doubles the level, and on the package's demo data feature levels
# ended up anywhere from 0x to 14x. So each feature's mean is reset to its
# pre-correction value, as ComBat keeps it. Returns list(mat = corrected
# raw-scale matrix, features x samples; k_eff). NA k means 2 x n_batches.
run_waveica_once <- function(data, alpha, t, k, wf) {
  k_eff <- if (is.na(k)) length(unique(colData(data)$Batch)) * 2 else k
  # modwt() decomposes each feature in the row order given, and our columns
  # need not be in injection order, so sort first and unsort the result.
  # `batch` is permuted too, as normFact() needs its rows to match the data's.
  ord     <- order(colData(data)$Injection_order)
  unorder <- order(ord)
  x <- log2(t(assay(data, 1)))[ord, , drop = FALSE]
  result <- WaveICA(
    data  = x,
    wf    = wf,
    batch = as.character(colData(data)$Batch)[ord],
    group = NULL,
    K     = k_eff,
    t     = t,
    alpha = alpha
  )
  w <- result$data_wave
  corrected <- sweep(w, 2, colMeans(x) - colMeans(w), "+")
  list(mat = t(2^corrected[unorder, , drop = FALSE]), k_eff = k_eff)
}

# Picks (alpha, t, K) from all grid combinations (with one combination it just
# runs it). WaveICA never uses QC or ltQC, so scoring against eval_group
# (QC_REFERENCE) is a held-out check. The lowest eval_group/Sample D-ratio
# wins, among candidates whose eval_dist_ratio() (PCA space) is no worse than
# uncorrected: D-ratio alone can pick a candidate that shrinks Sample variance
# (losing biology) or scatters eval_group replicates. PERMANOVA R2(Batch) is
# only printed. If no candidate qualifies, uses the first value of each grid.
select_waveica_params <- function(data, alpha_grid, t_grid, k_grid, wf, eval_group = "ltQC",
                                  obs_mask = NULL) {
  suppressPackageStartupMessages(library(foreach))

  # Resolve "auto" K first, so a grid like auto,20 doesn't run K = 20 twice.
  k_grid <- unique(ifelse(is.na(k_grid), 2 * length(unique(colData(data)$Batch)), k_grid))
  grid <- expand.grid(alpha = alpha_grid, t = t_grid, k = k_grid)

  if (nrow(grid) == 1) {
    once <- run_waveica_once(data, grid$alpha[1], grid$t[1], grid$k[1], wf)
    message("  WaveICA parameters: alpha=", grid$alpha[1], ", t=", grid$t[1],
            ", K=", once$k_eff, ", wf=", wf)
    return(once$mat)
  }

  message("  Auto-selecting WaveICA parameters (", nrow(grid),
          " combination(s), evaluated against ", eval_group, "/Sample)")

  baseline_dist_ratio <- eval_dist_ratio(data, group1 = eval_group, group2 = "Sample")

  results <- foreach(i = seq_len(nrow(grid))) %dopar% {
    once <- tryCatch(run_waveica_once(data, grid$alpha[i], grid$t[i], grid$k[i], wf),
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
    once <- run_waveica_once(data, alpha_grid[1], t_grid[1], k_grid[1], wf)
    return(once$mat)
  }

  winner <- eligible[which.min(dratios[eligible])]
  message("  Selected: alpha=", grid$alpha[winner], ", t=", grid$t[winner],
          ", K=", results[[winner]]$k_eff,
          "  (", eval_group, "/Sample D-ratio = ", round(dratios[winner], 4), ")")
  results[[winner]]$mat
}

# "complete"-kind entry for waveica: takes run_correction()'s
# drift-corrected, LoD/2-imputed SE and returns it corrected, on raw scale
# (WaveICA itself runs on log2, see run_waveica_once()). The wavelet step runs
# along injection order and the components tied to the batch labels are
# removed, so within-batch drift that goes with the batch effect goes too
# (README: none:none:waveica vs auto:hybrid:waveica).
run_waveica <- function(combined, wf, alpha_grid, t_grid, k_grid, eval_group,
                        obs_mask = NULL) {
  suppressPackageStartupMessages(library(WaveICA))

  n_batches <- length(unique(colData(combined)$Batch))
  if (n_batches < 2) {
    message("==> Batch correction skipped (only one batch detected)")
    return(combined)
  }

  combined <- clamp_nonpositive(combined, "before log2")
  message("==> WaveICA correction (on log2)")
  assay(combined, 1, withDimnames = FALSE) <- select_waveica_params(
    combined, alpha_grid = alpha_grid, t_grid = t_grid, k_grid = k_grid, wf = wf,
    eval_group = eval_group, obs_mask = obs_mask
  )
  combined
}
