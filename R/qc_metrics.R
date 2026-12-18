# ─────────────────────────────────────────────────────────────────────────────
# Output helpers
#
# One multi-sheet workbook per method/feature set (write_results_workbook()):
# Peak_table, Feature_metadata (same columns for every input), Cluster_info
# (only when se is clustered) and Settings (run parameters, package versions).
# ─────────────────────────────────────────────────────────────────────────────


# Feature abundance table: rows = features, columns = sample names.
build_peak_table <- function(se) {
  mat <- as.data.frame(assay(se, 1))
  colnames(mat) <- colData(se)$Original_name
  mat
}


# annot_df rows (standard_annotations(), R/notame_format.R) matched to
# rownames(se). A representative feature with no metabolite name takes the row
# (name and evidence) of its best-supported annotated cluster member: MS/MS
# matched first, then RT matched, then the highest Total_score, then the
# first. Annotation_source records which.
resolve_annotations <- function(se, annot_df) {
  ids <- rownames(se)
  rd  <- as.data.frame(rowData(se), check.names = FALSE)

  name_col     <- "Metabolite_name"
  is_annotated <- function(x) !is.na(x) & nchar(trimws(x)) > 0 & !grepl("^Unknown$", x, ignore.case = TRUE)

  out <- annot_df[match(ids, annot_df$Feature_ID), , drop = FALSE]
  out$Feature_ID        <- ids
  rownames(out)         <- NULL
  out$Annotation_source <- "Representative feature"

  if (name_col %in% colnames(out) && "Cluster_features" %in% colnames(rd)) {
    needs <- which(!is_annotated(out[[name_col]]))
    for (i in needs) {
      id          <- ids[i]
      members_raw <- rd[id, "Cluster_features"]
      if (is.na(members_raw) || nchar(trimws(as.character(members_raw))) == 0) next
      member_ids  <- trimws(strsplit(as.character(members_raw), ";")[[1]])
      member_rows <- annot_df[annot_df$Feature_ID %in% member_ids, , drop = FALSE]
      annotated   <- member_rows[is_annotated(member_rows[[name_col]]), , drop = FALSE]
      if (nrow(annotated) == 0) next
      annotated   <- annotated[order(!(annotated$MSMS_matched %in% TRUE), !(annotated$RT_matched %in% TRUE),
                                     -annotated$Total_score), , drop = FALSE]
      out[i, seq_len(ncol(annot_df))] <- annotated[1, ]
      out$Feature_ID[i]        <- id
      out$Annotation_source[i] <- paste0("Cluster member (", annotated$Feature_ID[1], ")")
    }
  }

  out
}


# Feature metadata, same columns for every input: Feature_ID, m/z, RT,
# ANNOTATION_COLS (empty where the input has none), Annotation_source, QC metrics.
build_feature_metadata <- function(se, annot_df) {
  rd    <- as.data.frame(rowData(se), check.names = FALSE)
  annot <- resolve_annotations(se, annot_df)
  cbind(Feature_ID = rownames(rd),
        rd[, c("Average_Mz", "Average_Rt_min"), drop = FALSE],
        annot[, c(ANNOTATION_COLS, "Annotation_source"), drop = FALSE],
        rd[, grep("RSD|D_ratio", colnames(rd)), drop = FALSE],
        row.names = NULL)
}


# Cluster membership table, or NULL when `se` has no cluster columns (not run
# through cluster_features()/compress_clusters()).
build_cluster_info <- function(se) {
  rd   <- as.data.frame(rowData(se), check.names = FALSE)
  keep <- grep("cluster|mpa", colnames(rd), ignore.case = TRUE)
  if (length(keep) == 0) return(NULL)
  cbind(Feature_ID = rownames(rd), rd[, keep, drop = FALSE])
}


# Versions of all attached (library()'d) packages, for the Settings sheet.
build_software_df <- function() {
  pkgs <- sessionInfo()$otherPkgs
  df <- if (is.null(pkgs)) {
    data.frame(Package = character(0), Version = character(0))
  } else {
    data.frame(
      Package = vapply(pkgs, `[[`, character(1), "Package"),
      Version = vapply(pkgs, `[[`, character(1), "Version"),
      stringsAsFactors = FALSE
    )
  }
  rbind(data.frame(Package = "R", Version = as.character(getRversion())), df[order(df$Package), ])
}


# settings_df is a Parameter/Value data.frame; package versions go below it on
# the Settings sheet.
write_results_workbook <- function(se, annot_df, settings_df, file) {
  tryCatch({
    wb <- createWorkbook()

    addWorksheet(wb, "Peak_table")
    writeData(wb, "Peak_table", build_peak_table(se), rowNames = TRUE)

    addWorksheet(wb, "Feature_metadata")
    writeData(wb, "Feature_metadata", build_feature_metadata(se, annot_df), rowNames = FALSE)

    cluster_info <- build_cluster_info(se)
    if (!is.null(cluster_info)) {
      addWorksheet(wb, "Cluster_info")
      writeData(wb, "Cluster_info", cluster_info, rowNames = FALSE)
    }

    addWorksheet(wb, "Settings")
    writeData(wb, "Settings", settings_df, startRow = 1)
    writeData(wb, "Settings", build_software_df(), startRow = nrow(settings_df) + 3)

    saveWorkbook(wb, file, overwrite = TRUE)
  }, error = function(e) message("WARNING: could not write ", file, ": ", conditionMessage(e)))
}


# t-SNE perplexity for save_QC_plots(). Rtsne needs perplexity < (n-1)/3, so
# the default 30 fails below ~91 samples, and the tryCatch around
# save_QC_plots() hides the error (the plot is just missing).
safe_perplexity <- function(n, max_perplexity = 30) max(2, min(max_perplexity, floor((n - 1) / 3)))


# ─────────────────────────────────────────────────────────────────────────────
# Batch quality summary
# ─────────────────────────────────────────────────────────────────────────────

# TRUE where a value counts as detected: present and, for XCMS input with
# IN_DETECTED_TABLE, a real peak rather than gap-filled. Used by every
# detection-based filter and report. `detected_mask` (Feature_ID x Sample_ID)
# is indexed by name, so it stays aligned however `se` was subset.
detected_matrix <- function(se, detected_mask = NULL) {
  det <- !is.na(assay(se, 1))
  if (!is.null(detected_mask)) det <- det & detected_mask[rownames(se), colnames(se), drop = FALSE]
  det
}

# Which batches remove features in a per-batch detection filter. `fail` is a
# feature x batch logical matrix (TRUE = misses the bar there; columns named by
# batch); a feature is kept when it passes in >= pass_frac of batches. Per
# batch, over removed features: `failed` = fails here, `failed_alone` = fails
# only here. removed = sum(failed_alone) + attr(, "n_multi").
batch_veto_counts <- function(fail, pass_frac = 1) {
  removed <- rowMeans(!fail) < pass_frac
  n_fail  <- rowSums(fail)
  out <- data.frame(Batch = colnames(fail),
                    failed       = as.integer(colSums(fail & removed)),
                    failed_alone = as.integer(colSums(fail & removed & n_fail == 1)),
                    stringsAsFactors = FALSE, row.names = NULL)
  attr(out, "n_removed") <- sum(removed)
  attr(out, "n_multi")   <- sum(removed & n_fail > 1)
  out
}

# Greedy what-if for the same filter: repeatedly drop the batch whose removal
# keeps the most extra features. Ties (often zero gain, when weak batches fail
# the same features together) go to the batch failing the most still-removed
# features. Only this filter is re-evaluated, so read it as "which batches
# drive the removal", not an exact count.
# Returns data.frame(step, Batch, features_regained, features_kept).
batch_drop_gain <- function(fail, pass_frac = 1, max_steps = 10) {
  kept_rows <- function(cols) if (length(cols) == 0) rep(FALSE, nrow(fail)) else
    rowMeans(!fail[, cols, drop = FALSE]) >= pass_frac
  left <- colnames(fail)
  keep <- kept_rows(left)
  out  <- data.frame(step = integer(0), Batch = character(0),
                     features_regained = integer(0), features_kept = integer(0))
  for (s in seq_len(min(max_steps, ncol(fail) - 1))) {
    gains <- vapply(left, function(b) sum(kept_rows(setdiff(left, b))), integer(1)) - sum(keep)
    hits  <- colSums(fail[!keep, left, drop = FALSE])
    if (max(gains) < 0 || (max(gains) == 0 && max(hits) == 0)) break
    b    <- left[order(-gains, -hits)[1]]
    keep <- kept_rows(setdiff(left, b))
    out  <- rbind(out, data.frame(step = s, Batch = b, features_regained = unname(gains[b]),
                                  features_kept = sum(keep)))
    left <- setdiff(left, b)
  }
  out
}

# Batch rules, run after sample removals and before the detection-based
# feature filters, so a bad batch can't remove features. A batch is flagged when:
#   1. its median missingness per biological sample (NA share; gap-filled
#      counts as present) is more than mad_k MADs above the across-batch median
#      (one-sided; mad() is SD-scaled, so k reads like a z-score). Default 5 is
#      lenient on purpose; Leys et al. 2013 suggest 2.5. Biological samples
#      only, as batches differ in QC count and QCs have fewer NAs. Skipped with
#      < min_batches batches or zero MAD;
#   2. fewer than min_samples biological samples remain.
# mad_k = 0 and min_samples = 0 switch a rule off.
# `n_removed`: named vector, injections removed per batch (reported as
# n_removed and removed_frac, not a rule). Returns one row per batch with
# `flag_reason` (NA = passes); median and MAD as attributes.
batch_qc_table <- function(se, n_removed, mad_k = 5, min_samples = 10, min_batches = 5) {
  cd    <- as.data.frame(colData(se))
  batch <- as.character(cd$Batch)
  inj   <- cd$QC %in% c("Sample", "QC", "ltQC")
  n_removed <- n_removed[n_removed > 0]
  batches   <- union(unique(batch[inj]), names(n_removed))
  missing   <- colMeans(is.na(assay(se, 1)))
  is_sample <- cd$QC == "Sample"
  count_in  <- function(keep) vapply(batches, function(b) sum(keep & batch == b), integer(1), USE.NAMES = FALSE)

  out <- data.frame(Batch = batches, n_injections = count_in(inj), n_samples = count_in(cd$QC == "Sample"),
                    stringsAsFactors = FALSE)
  out$n_removed <- as.integer(ifelse(batches %in% names(n_removed), n_removed[batches], 0L))
  out$removed_frac <- round(out$n_removed / (out$n_injections + out$n_removed), 3)
  out$median_missing_pct <- vapply(batches, function(b) {
    i <- is_sample & batch == b
    if (any(i)) round(100 * median(missing[i]), 1) else NA_real_
  }, numeric(1), USE.NAMES = FALSE)

  x   <- out$median_missing_pct
  med <- median(x, na.rm = TRUE)
  s   <- mad(x, na.rm = TRUE)
  usable <- sum(!is.na(x)) >= min_batches && is.finite(s) && s > 0
  out$missing_mads_above <- if (usable) round((x - med) / s, 2) else NA_real_

  flag <- function(on, cond, txt) if (on) ifelse(!is.na(cond) & cond, txt, NA_character_) else rep(NA_character_, nrow(out))
  r1 <- flag(mad_k > 0 && usable, out$missing_mads_above > mad_k,
             sprintf("median missingness %.1f%% is %.1f MADs above the across-batch median (%.1f%%)",
                     x, out$missing_mads_above, med))
  r2 <- flag(min_samples > 0, out$n_samples < min_samples,
             sprintf("%d biological samples left (< %d)", out$n_samples, as.integer(min_samples)))
  out$flag_reason <- apply(cbind(r1, r2), 1, function(r)
    if (all(is.na(r))) NA_character_ else paste(r[!is.na(r)], collapse = "; "))

  attr(out, "missing_median") <- med
  attr(out, "missing_mad")    <- s
  attr(out, "missing_usable") <- usable
  out
}

# Per-injection detection % (share of the final feature set) and TIC, before
# imputation, for every sample type. Report-only, for downstream outlier
# screening: the feature-level filters barely notice one bad injection.
# TIC = sum of non-missing intensities in the aligned table (gap-filled values
# included), a proxy for the chromatographic TIC.
report_sample_detection <- function(se, file = NULL, detected = NULL) {
  mat <- assay(se, 1)
  cd  <- as.data.frame(colData(se))
  n_feat <- nrow(mat)

  if (is.null(detected)) detected <- !is.na(mat)
  detected <- colSums(detected & !is.na(mat) & mat > 0)
  tic      <- colSums(mat, na.rm = TRUE)

  out <- data.frame(
    Sample_ID         = cd$Sample_ID,
    QC                = cd$QC,
    Batch             = cd$Batch,
    Injection_order    = cd$Injection_order,
    n_features_total   = n_feat,
    n_features_detected = detected,
    pct_detected        = round(100 * detected / n_feat, 1),
    TIC                 = tic,
    stringsAsFactors    = FALSE
  )
  out <- out[order(out$Injection_order), ]

  if (!is.null(file)) write.csv(out, file, row.names = FALSE)
  invisible(out)
}

# LOW_INT_FILTER: keep a feature if the median of its measured sQC values
# reaches `cutoff`. The pooled QC is the average study sample; how often a
# feature is detected is left to the detection filters. A feature without any
# measured sQC value is removed. Returns a logical keep-vector.
low_intensity_keep <- function(se, cutoff) {
  qc <- assay(se)[, colData(se)$QC == "QC", drop = FALSE]
  if (ncol(qc) == 0) stop("LOW_INT_FILTER needs sQC injections, and there are none.")
  qc_median <- apply(qc, 1, median, na.rm = TRUE)
  !is.na(qc_median) & qc_median >= cutoff
}

# QC_ABOVE_SAMPLES_FILTER (pre-correction, raw values): a pooled sQC holds the
# mean of its samples, so it can't be above all of them. A feature whose sQC
# median is above the highest Sample value in every batch comes from handling
# or processing the sQC (pooling, the vial in the autosampler, samples
# gap-filled at background), not from the samples. Each batch is compared to
# its own sQC median (same drift and batch shift), or to the study-wide sQC
# median if it has fewer than 2 sQC values; a batch needs >= 2 Sample values to
# count. Every batch, not a majority: with one study pool, a compound found
# only in some batches' samples is above the samples of the other batches.
# ltQC is a different material and is not used. Returns a logical keep-vector.
qc_above_samples_keep <- function(se) {
  cd    <- as.data.frame(colData(se))
  mat   <- assay(se, 1)
  batch <- as.character(cd$Batch)
  is_qc <- cd$QC == "QC"
  stat  <- function(cols, f) apply(mat[, cols, drop = FALSE], 1, function(x)
    if (sum(!is.na(x)) >= 2) f(x, na.rm = TRUE) else NA_real_)
  study_ref <- stat(is_qc, median)
  above <- matrix(vapply(unique(batch[cd$QC == "Sample"]), function(b) {
    ref <- stat(is_qc & batch == b, median)
    ref[is.na(ref)] <- study_ref[is.na(ref)]
    ref > stat(cd$QC == "Sample" & batch == b, max)
  }, logical(nrow(mat))), nrow = nrow(mat))
  n_eval <- rowSums(!is.na(above))
  !(n_eval > 0 & rowSums(above, na.rm = TRUE) == n_eval)
}

# Per-batch overview, printed and saved as CSV. median_QC_RSD_pct: median
# robust QC RSD (MAD/median) over features with >= 2 positive QC values; NA
# with < 2 QC. missingness_pct: share of Sample cells not detected (NA, or
# gap-filled when `detected` comes from detected_matrix()).
report_batch_summary <- function(se, file = NULL, detected = NULL) {
  mat     <- assay(se, 1)
  if (is.null(detected)) detected <- !is.na(mat)
  cd      <- as.data.frame(colData(se))
  batches <- unique(as.character(cd$Batch))

  rows <- lapply(batches, function(b) {
    b_idx  <- which(as.character(cd$Batch) == b)
    b_mat  <- mat[, b_idx, drop = FALSE]
    b_cd   <- cd[b_idx, ]

    n_samples <- sum(b_cd$QC == "Sample")
    n_qc      <- sum(b_cd$QC == "QC")
    n_ltqc    <- sum(b_cd$QC == "ltQC")

    samp_cols <- which(b_cd$QC == "Sample")
    miss_pct  <- if (length(samp_cols) > 0)
      round(mean(!detected[, b_idx, drop = FALSE][, samp_cols, drop = FALSE]) * 100, 1)
    else NA_real_

    qc_cols  <- which(b_cd$QC == "QC")
    med_rsd  <- if (length(qc_cols) >= 2) {
      rsds <- apply(b_mat[, qc_cols, drop = FALSE], 1, function(x) {
        x <- x[is.finite(x) & x > 0]
        if (length(x) < 2) NA_real_ else mad(x) / median(x)
      })
      round(median(rsds, na.rm = TRUE) * 100, 1)
    } else NA_real_

    data.frame(
      Batch             = b,
      n_samples         = n_samples,
      n_QC              = n_qc,
      n_ltQC            = n_ltqc,
      missingness_pct   = miss_pct,
      median_QC_RSD_pct = med_rsd,
      stringsAsFactors  = FALSE
    )
  })

  out <- do.call(rbind, rows)

  cat("\n--- Batch quality summary ---\n")
  print(out, row.names = FALSE)

  if (!is.null(file)) {
    write.csv(out, file, row.names = FALSE)
    message("  Saved: ", basename(file))
  }

  invisible(out)
}

# ─────────────────────────────────────────────────────────────────────────────
# QC evaluation utilities
# ─────────────────────────────────────────────────────────────────────────────

# Robust RSD (MAD / median) of the ltQC samples (or another `group`), one
# value per feature. NA unless >= min_det_frac of the group's values were
# observed before imputation (`mask`, else non-NA), so imputed values don't
# drive the RSD.
ltqc_rsd_per_feature <- function(se, min_det_frac = 0.5, mask = NULL, group = "ltQC") {
  s <- group_spread(se, group, mask, min_det_frac)
  unname(ifelse(s[, "median"] > 0, s[, "mad"] / s[, "median"], NA_real_))
}

# Per-feature MAD and median of one group's injections, on values present
# before correction (`mask`) and finite. NA unless >= 2 and >= min_det_frac
# of the group's values are present.
group_spread <- function(se, group, mask = NULL, min_det_frac = 0.5) {
  idx <- which(colData(se)$QC == group)
  out <- matrix(NA_real_, nrow(se), 2, dimnames = list(NULL, c("mad", "median")))
  if (length(idx) < 2) return(out)
  x  <- assay(se, 1)[, idx, drop = FALSE]
  ok <- is.finite(x)
  if (!is.null(mask)) ok <- ok & mask[, idx, drop = FALSE]
  x[!ok] <- NA
  keep <- rowSums(ok) >= max(2, min_det_frac * length(idx))
  if (any(keep)) {
    out[keep, "mad"]    <- apply(x[keep, , drop = FALSE], 1, mad, na.rm = TRUE)
    out[keep, "median"] <- apply(x[keep, , drop = FALSE], 1, median, na.rm = TRUE)
  }
  out
}


# MAD(reference_group) / MAD(Sample) per feature, NA where it can't be
# computed; eval_ltqc_dratio() gives the median. "ltQC" is unbiased (it never
# fits a correction). "QC" is fair only for methods that never fit on QC (e.g.
# WaveICA, batch labels only), and often has more samples. Both groups
# need >= min_det_frac of values observed before imputation (`mask`).
ref_dratio_per_feature <- function(se, min_det_frac = 0.5, mask = NULL, reference_group = "ltQC") {
  ref <- group_spread(se, reference_group, mask, min_det_frac)[, "mad"]
  smp <- group_spread(se, "Sample", mask, min_det_frac)[, "mad"]
  ifelse(smp > 0, ref / smp, NA_real_)
}

eval_ltqc_dratio <- function(se, min_det_frac = 0.5, mask = NULL, reference_group = "ltQC") {
  median(ref_dratio_per_feature(se, min_det_frac, mask, reference_group), na.rm = TRUE)
}

# Held-out sQC check (QC_HOLDOUT_FOLDS). Every recipe fits on the sQC, so the
# sQC RSD after correction flatters the method that follows them most closely.
# Here the sQC are split into `folds` groups, interleaved along injection order
# within each batch. Each group in turn is relabelled Sample, so no step fits
# on it, and the recipe is rerun; the group's corrected values are kept.
# Returns list(qc = the sQC's out-of-fold values, features x sQC, columns
# named by Sample_ID; sample = the samples' MAD and RSD per feature, median
# over the refits, so the held-out D-ratio compares the sQC with samples
# corrected by the same fits). Rows follow `data`. RF imputation is skipped:
# the scores use values observed before correction only.
# The random stream is restored, so the rest of the recipe is unaffected.
heldout_qc_values <- function(data, spec, params, folds, seed) {
  cd   <- as.data.frame(colData(data))
  qc   <- which(cd$QC == "QC")
  pos  <- ave(cd$Injection_order[qc], as.character(cd$Batch[qc]), FUN = function(x) rank(x, ties.method = "first"))
  fold <- (pos - 1) %% folds + 1
  oof  <- matrix(NA_real_, nrow(data), length(qc), dimnames = list(rownames(data), cd$Sample_ID[qc]))
  mask <- !is.na(assay(data, 1))
  smad <- srsd <- matrix(NA_real_, nrow(data), folds)
  rng  <- get0(".Random.seed", envir = globalenv())
  old  <- options(notame_workflow.skip_impute = TRUE)
  on.exit({ options(old); if (!is.null(rng)) assign(".Random.seed", rng, envir = globalenv()) })
  for (f in sort(unique(fold))) {
    held <- qc[fold == f]
    d <- data
    labels <- d$QC; labels[held] <- "Sample"; d$QC <- labels
    set.seed(seed + f)
    out <- suppressMessages(clamp_nonpositive(
      run_correction(d, spec$drift, spec$basis, spec$batch, params)$post))
    rows <- match(rownames(data), rownames(out)); cols <- match(out$Sample_ID, cd$Sample_ID)
    oof[, fold == f] <- assay(out, 1)[rows, match(cd$Sample_ID[held], out$Sample_ID), drop = FALSE]
    out$QC <- cd$QC[cols]                     # the held-out sQC back out of "Sample"
    s <- group_spread(out, "Sample", mask[match(rownames(out), rownames(data)), cols, drop = FALSE])[rows, , drop = FALSE]
    smad[, f] <- s[, "mad"]; srsd[, f] <- ifelse(s[, "median"] > 0, s[, "mad"] / s[, "median"], NA_real_)
  }
  row_med <- function(m) apply(m, 1, function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE))
  list(qc = oof, sample = cbind(mad = row_med(smad), rsd = row_med(srsd)))
}

# Median robust RSD, D-ratio, % of features with RSD < 30% and PERMANOVA R²
# of batch of the held-out sQC (heldout_qc_values() result `ho`), and the
# samples' median RSD. The D-ratio and the sample RSD take the samples from
# the same refits as the sQC, so both sides come from the same fits. ltQC
# metrics' rules (values observed before correction, in >= 50% of the
# group). ho = NULL scores se's own sQC and samples: right when nothing was
# fitted (the uncorrected baseline).
heldout_qc_scores <- function(se, ho = NULL, mask) {
  rows <- if (!is.null(ho)) match(rownames(se), rownames(ho$qc))
  cols <- if (is.null(ho)) which(se$QC == "QC") else match(colnames(ho$qc), colData(se)$Sample_ID)
  if (!is.null(ho)) assay(se, 1, withDimnames = FALSE)[, cols] <- ho$qc[rows, , drop = FALSE]
  labels <- as.character(se$QC); labels[cols] <- "heldout"; se$QC <- labels
  qc  <- group_spread(se, "heldout", mask)
  smp <- if (is.null(ho)) { s <- group_spread(se, "Sample", mask)
                            cbind(mad = s[, "mad"], rsd = ifelse(s[, "median"] > 0, s[, "mad"] / s[, "median"], NA_real_)) }
         else ho$sample[rows, , drop = FALSE]
  rsd <- ifelse(qc[, "median"] > 0, qc[, "mad"] / qc[, "median"], NA_real_)
  c(heldout_qc_RSD_r        = round(median(rsd, na.rm = TRUE), 4),
    heldout_qc_D_ratio_r    = round(median(ifelse(smp[, "mad"] > 0, qc[, "mad"] / smp[, "mad"], NA_real_), na.rm = TRUE), 3),
    heldout_pct_RSD_lt_30   = pct_below(rsd, 0.30),
    heldout_sample_RSD_r    = round(median(smp[, "rsd"], na.rm = TRUE), 4),
    heldout_qc_permanova_r2 = eval_qc_homogeneity(se, group = "heldout")$permanova_r2)
}

# % of the non-NA values below `cut` (one decimal), NA if there are none.
pct_below <- function(x, cut) {
  x <- x[!is.na(x)]
  if (length(x)) round(100 * mean(x < cut), 1) else NA_real_
}

# QC_REFERENCE = ltQC: per-feature ltQC RSD and D-ratio, the study-wide
# precision measures when sQC pools are made per batch. Same rules as the ltQC
# metrics in method_comparison.csv.
add_ltqc_quality <- function(se, mask = NULL) {
  rowData(se)$ltQC_RSD_r     <- ltqc_rsd_per_feature(se, mask = mask)
  rowData(se)$ltQC_D_ratio_r <- ref_dratio_per_feature(se, mask = mask)
  se
}

# PCA scores for every PCA-based check (eval_dist_ratio(), detect_qc_outliers()):
# log2, zero-variance features dropped, unit-variance scaled, top n_pcs. log2
# stops a few extreme values driving the PCs; scaling stops high-variance
# features dominating. `mat` is samples x features with no NA (impute first);
# returns NULL otherwise or if PCA fails. Non-positive/infinite values (e.g. a
# fitted trend crossing zero) become half the feature's smallest positive
# value, as in clamp_nonpositive(); features with no positive value are dropped.
log2_pca_scores <- function(mat, n_pcs) {
  if (anyNA(mat)) return(NULL)
  dims <- dim(mat)
  mat <- apply(mat, 2, function(x) {
    pos <- x[is.finite(x) & x > 0]
    if (length(pos) == 0) return(rep(NA_real_, length(x)))
    x[!is.finite(x) | x <= 0] <- min(pos) / 2
    log2(x)
  })
  mat      <- matrix(mat, nrow = dims[1], ncol = dims[2])  # apply() drops dims for 1 row
  feat_var <- apply(mat, 2, var)
  mat      <- mat[, !is.na(feat_var) & feat_var > 0, drop = FALSE]
  if (ncol(mat) < 2 || nrow(mat) < 2) return(NULL)
  n_pcs_use <- min(n_pcs, nrow(mat) - 1, ncol(mat))
  pca <- tryCatch(prcomp(mat, center = TRUE, scale. = TRUE, rank. = n_pcs_use),
                  error = function(e) NULL)
  if (is.null(pca)) NULL else pca$x
}

# Median pairwise distance within group1 / within group2, in PCA space
# (log2_pca_scores()). Lower = group1 tighter. group1 = "ltQC" is the held-out
# version; "QC" is biased for methods fitted on QC.
eval_dist_ratio <- function(se, group1 = "ltQC", group2 = "Sample", n_pcs = 20) {
  idx1 <- which(colData(se)$QC == group1)
  idx2 <- which(colData(se)$QC == group2)
  if (length(idx1) < 2 || length(idx2) < 2) return(NA_real_)

  scores <- log2_pca_scores(t(assay(se, 1)), n_pcs)
  if (is.null(scores)) return(NA_real_)

  d1 <- as.vector(dist(scores[idx1, , drop = FALSE]))
  d2 <- as.vector(dist(scores[idx2, , drop = FALSE]))
  if (length(d1) == 0 || length(d2) == 0 || median(d2) == 0) return(NA_real_)
  median(d1) / median(d2)
}

# Column indices of `group` (QC/ltQC) samples that are multivariate outliers
# within their own batch's samples of that group. Catches an odd intensity
# profile (contamination, carryover, column problems) that the detection-rate
# check (MIN_QC_SAMPLE_DETECTION) can't see; run that first, as badly detected
# samples would distort the centroid. Per batch, because batches differ before
# correction: pooling would hide real outliers or flag normal QCs.
# Distance = Euclidean from the batch's median PCA score (log2_pca_scores());
# flagged above median + mad_k * MAD. Batches with < min_n samples are skipped.
# min_n = 3 is the floor (2 points can't define a typical spread) and the
# default, so designs with 3 ltQC per batch are still checked.
detect_qc_outliers <- function(data, group, min_n = 3, mad_k = 5, n_pcs = 5) {
  cd      <- as.data.frame(colData(data))
  mat_imp <- assay(lod2_impute(data), 1)  # local imputation, just for this diagnostic
  batches <- unique(cd$Batch)
  flagged <- integer(0)
  skipped <- character(0)  # skipped batches, with reason

  for (b in batches) {
    idx <- which(cd$Batch == b & cd$QC == group)
    if (length(idx) == 0) next  # group absent here: not reported as a skip
    if (length(idx) < min_n) {
      skipped <- c(skipped, paste0(b, " (", length(idx), " < ", min_n, ")"))
      next
    }

    scores <- log2_pca_scores(t(mat_imp[, idx, drop = FALSE]), n_pcs)
    if (is.null(scores)) { skipped <- c(skipped, paste0(b, " (PCA not possible)")); next }

    centroid <- apply(scores, 2, median)
    dists    <- sqrt(rowSums(sweep(scores, 2, centroid)^2))

    mad_dist <- mad(dists)
    if (mad_dist == 0) next  # no spread to judge against: nothing to flag, not a skip
    med_dist <- median(dists)
    thresh   <- med_dist + mad_k * mad_dist
    bad_pos  <- which(dists > thresh)
    bad      <- idx[bad_pos]

    if (length(bad) > 0) {
      for (j in bad_pos) {
        mads_above <- (dists[j] - med_dist) / mad_dist
        message("  Batch ", b, ": ", group, " outlier sample: ", cd$Sample_ID[idx[j]],
                " (distance=", round(dists[j], 2), ", median=", round(med_dist, 2),
                ", ", round(mads_above, 1), " MADs above median)")
      }
      flagged <- c(flagged, bad)
    }
  }

  message("  ", group, " outlier check: ", length(flagged), " flagged",
          if (length(skipped) > 0) paste0("; skipped ", length(skipped), " batch(es) -- ",
                                           paste(skipped, collapse = ", ")) else "")

  flagged
}


# Per batch, Spearman correlation between corrected and raw (`ref_mat`,
# features x samples, matched by name) pairwise distances of biological
# samples; returns the median over batches. Within a batch the batch offset is
# constant, so raw distances already reflect biology. log2 values, so the most
# abundant features don't dominate. Only cells observed in the raw data are
# used, in both matrices, so imputed values don't count (dist() skips missing
# coordinates and rescales).
eval_within_batch_dist_preservation <- function(se, ref_mat) {
  if (is.null(ref_mat)) return(NA_real_)

  cd       <- as.data.frame(colData(se))
  samp_idx <- which(cd$QC == "Sample")
  if (length(samp_idx) < 4) return(NA_real_)

  batches <- unique(cd$Batch[samp_idx])

  batch_cors <- vapply(batches, function(b) {
    b_idx <- samp_idx[cd$Batch[samp_idx] == b]
    if (length(b_idx) < 3) return(NA_real_)

    ids        <- cd$Sample_ID[b_idx]
    shared_ids <- intersect(ids, colnames(ref_mat))
    if (length(shared_ids) < 3) return(NA_real_)

    cur_cols <- b_idx[ids %in% shared_ids]
    ref_cols <- match(shared_ids, colnames(ref_mat))

    shared_feat <- intersect(rownames(assay(se, 1)), rownames(ref_mat))
    if (length(shared_feat) < 2) return(NA_real_)

    mat_cur <- assay(se, 1)[shared_feat, cur_cols, drop = FALSE]
    mat_ref <- ref_mat[shared_feat, ref_cols, drop = FALSE]

    to_log2 <- function(m) { m[!is.finite(m) | m <= 0] <- NA; log2(m) }
    mat_ref <- to_log2(mat_ref)
    mat_cur <- to_log2(mat_cur)
    mat_cur[is.na(mat_ref)] <- NA

    d_cur <- as.vector(dist(t(mat_cur)))
    d_ref <- as.vector(dist(t(mat_ref)))

    ok <- is.finite(d_cur) & is.finite(d_ref)
    if (sum(ok) < 3) return(NA_real_)
    cor(d_cur[ok], d_ref[ok], method = "spearman")
  }, numeric(1))

  round(median(batch_cors, na.rm = TRUE), 3)
}


# Median per-feature R² of batch (as a factor) across biological samples.
# Lower = less batch structure left after correction.
eval_remaining_batch_r2 <- function(se) {
  samp_idx <- which(colData(se)$QC == "Sample")
  if (length(samp_idx) < 4) return(NA_real_)

  batch <- as.character(colData(se)$Batch[samp_idx])
  if (length(unique(batch)) < 2) return(NA_real_)

  mat <- assay(se, 1)[, samp_idx, drop = FALSE]

  r2_per_feature <- apply(mat, 1, function(x) {
    ok <- is.finite(x)
    if (sum(ok) < 4) return(NA_real_)
    x_ok <- x[ok]
    b_ok <- batch[ok]
    if (length(unique(b_ok)) < 2) return(NA_real_)
    grand_mean <- mean(x_ok)
    ss_total   <- sum((x_ok - grand_mean)^2)
    if (ss_total == 0) return(NA_real_)
    batch_means <- tapply(x_ok, b_ok, mean)
    batch_n     <- tapply(x_ok, b_ok, length)
    ss_between  <- sum(batch_n * (batch_means - grand_mean)^2)
    ss_between / ss_total
  })

  round(median(r2_per_feature, na.rm = TRUE), 3)
}


# Median |Spearman cor| of `group` abundances with injection order, per
# feature per batch, then the median over all feature x batch pairs. Lower =
# less drift left. "QC" is partly circular for methods fitted on QC; "ltQC" is
# held out but has few samples per batch; "Sample" is not circular, has the
# most power, and shows whether the fitted curve removed the samples' own
# drift. Assumes injection order is randomised with respect to biology.
eval_remaining_drift <- function(se, group = c("QC", "ltQC", "Sample")) {
  group <- match.arg(group)
  grp_idx <- which(colData(se)$QC == group)
  if (length(grp_idx) < 4) return(NA_real_)

  cd      <- as.data.frame(colData(se))
  batches <- unique(cd$Batch[grp_idx])
  mat     <- assay(se, 1)

  batch_cors <- vapply(batches, function(b) {
    b_idx <- grp_idx[cd$Batch[grp_idx] == b]
    if (length(b_idx) < 3) return(NA_real_)

    inj_order <- cd$Injection_order[b_idx]
    sub_mat   <- mat[, b_idx, drop = FALSE]

    feature_cors <- apply(sub_mat, 1, function(x) {
      ok <- is.finite(x)
      if (sum(ok) < 3) return(NA_real_)
      abs(cor(x[ok], inj_order[ok], method = "spearman"))
    })

    median(feature_cors, na.rm = TRUE)
  }, numeric(1))

  round(median(batch_cors, na.rm = TRUE), 3)
}


# Do QC or ltQC samples still differ by batch after correction? PERMANOVA
# (centroids) and PERMDISP (spread) from vegan, on log2 values. Returns
# list(permanova_r2, permanova_p, permdisp_p), all NA without vegan or with too
# few samples/batches. "QC" is partly circular for methods fitted on QC. "ltQC"
# is unbiased, but with ~3 per batch underpowered: a non-significant result is
# weak evidence of no batch effect, a significant one is trustworthy.
eval_qc_homogeneity <- function(se, group = "QC") {
  na_out <- list(permanova_r2 = NA_real_,
                 permanova_p  = NA_real_,
                 permdisp_p   = NA_real_)

  qc_idx   <- which(colData(se)$QC == group)
  # Drop single-sample batches (no within-batch spread) rather than fail the test.
  batch_all <- as.character(colData(se)$Batch[qc_idx])
  qc_idx    <- qc_idx[batch_all %in% names(which(table(batch_all) >= 2))]
  if (length(qc_idx) < 4) return(na_out)
  batch_qc <- as.character(colData(se)$Batch[qc_idx])
  if (length(unique(batch_qc)) < 2) return(na_out)
  if (!requireNamespace("vegan", quietly = TRUE)) return(na_out)

  mat     <- assay(se, 1)[, qc_idx, drop = FALSE]
  mat_log <- suppressWarnings(log2(mat))
  mat_log[!is.finite(mat_log)] <- NA
  for (j in seq_len(ncol(mat_log))) {
    na_j <- !is.finite(mat_log[, j])
    if (any(na_j)) mat_log[na_j, j] <- mean(mat_log[, j], na.rm = TRUE)
  }
  feat_var <- apply(mat_log, 1, var, na.rm = TRUE)
  mat_log  <- mat_log[is.finite(feat_var) & feat_var > 0, , drop = FALSE]
  if (nrow(mat_log) < 2) return(na_out)

  d <- dist(t(mat_log))

  pm <- tryCatch(
    vegan::adonis2(d ~ Batch,
                   data         = data.frame(Batch = batch_qc),
                   permutations = 999, by = "margin"),
    error = function(e) NULL
  )
  pm_df   <- if (!is.null(pm)) as.data.frame(pm) else NULL
  p_col   <- if (!is.null(pm_df)) grep("Pr\\(>F\\)", colnames(pm_df), value = TRUE)[1] else NA
  perm_r2 <- if (!is.null(pm_df)) round(pm_df["Batch", "R2"],     4) else NA_real_
  perm_p  <- if (!is.null(pm_df) && !is.na(p_col))
               round(pm_df["Batch", p_col], 4) else NA_real_

  bd     <- tryCatch(vegan::betadisper(d, group = batch_qc), error = function(e) NULL)
  disp_p <- if (!is.null(bd)) tryCatch({
    pt  <- vegan::permutest(bd, permutations = 999)
    pc  <- grep("Pr\\(>F\\)", colnames(pt$tab), value = TRUE)[1]
    round(pt$tab[1, pc], 4)
  }, error = function(e) NA_real_) else NA_real_

  list(permanova_r2 = perm_r2,
       permanova_p  = perm_p,
       permdisp_p   = disp_p)
}

# Median pairwise Pearson correlation of log2 intensities among `group`
# samples. Report-only. The classic QC-reproducibility metric (e.g. the WaveICA
# paper, Deng et al. 2019). Pooled over all batches on purpose: leftover batch
# effect lowers it, which a study-wide summary should show.
eval_qc_correlation <- function(se, group = "QC") {
  idx <- which(colData(se)$QC == group)
  if (length(idx) < 2) return(NA_real_)

  mat     <- assay(se, 1)[, idx, drop = FALSE]
  mat_log <- suppressWarnings(log2(mat))
  mat_log[!is.finite(mat_log)] <- NA

  cor_mat  <- suppressWarnings(cor(mat_log, use = "pairwise.complete.obs", method = "pearson"))
  cor_vals <- cor_mat[lower.tri(cor_mat)]
  median(cor_vals, na.rm = TRUE)
}


# Geometric mean of [0,1] "goodness" terms: 1 - rsd (precision) and
# 1 - batch_r2 (PERMANOVA R² of batch), both on a QC group no step fitted on
# (ltQC or held-out sQC); 1 - drift (on Sample) and structure (preserved
# within-batch structure). With one batch the batch term is left out. RSD, not
# the D-ratio: removing drift also shrinks the samples' spread, so a good
# drift correction can raise the D-ratio.
# Geometric, not a weighted sum, so one weak axis can't be bought back by the
# others (e.g. removing biology to remove batch). The inputs are already
# bounded, so no min-max scaling across whichever methods are compared. Terms
# are floored at 0 (an RSD above 100% or inverted structure gets no credit).
# NA if any term is NA.
composite_correction_score <- function(rsd, batch_r2, drift, structure, one_batch = FALSE) {
  terms <- c(1 - rsd, if (!one_batch) 1 - batch_r2, 1 - drift, structure)
  if (anyNA(terms)) return(NA_real_)
  round(prod(pmax(terms, 0))^(1 / length(terms)), 3)
}

# Write per-feature QC metrics and a one-row summary for one recipe to
# interdir, for compare_corrections(). Columns: see README, Method comparison.
# *_median_correlation (eval_qc_correlation()) means little alone: QC/ltQC
# correlation close to Sample's is a red flag even if it looks high.
save_correction_summary <- function(se, method, interdir, obs_mask = NULL, raw_ref = NULL,
                                     n_nonpositive = NA_integer_, n_reverted = 0L,
                                     ltqc_used_in_selection = FALSE, heldout = NULL) {
  rd <- as.data.frame(rowData(se))

  # Filenames can't hold the spec's colons; the method column keeps them.
  method_id <- sanitize_method_id(method)
  write.csv(rd, file.path(interdir, paste0("qc_metrics_", method_id, ".csv")), row.names = TRUE)

  rsd  <- rd$RSD_r[!is.na(rd$RSD_r)]
  ltqc_rsd <- ltqc_rsd_per_feature(se, mask = obs_mask)
  drat <- rd$D_ratio_r[!is.na(rd$D_ratio_r)]


  summary_row <- data.frame(
    method                = method,
    n_features            = nrow(se),
    n_batches             = length(unique(colData(se)$Batch)),
    # Values the correction made zero, negative or non-finite: floored, or
    # replaced by the method itself (SERRF, TIGER, QC-RSC).
    n_values_nonpositive  = n_nonpositive,
    pct_values_nonpositive = round(100 * n_nonpositive / length(assay(se, 1)), 3),
    # Features ComBat left non-finite, reverted to pre-ComBat values
    # (revert_nonfinite_combat()): uncorrected, unlike floored values.
    # Always 0 for other batch methods.
    n_values_reverted     = n_reverted,
    ltqc_used_in_selection = ltqc_used_in_selection,
    ltqc_median_RSD_r     = round(median(ltqc_rsd,           na.rm = TRUE), 4),
    ltqc_pct_RSD_lt_30    = pct_below(ltqc_rsd, 0.30),
    ltqc_median_D_ratio   = round(eval_ltqc_dratio(se,      mask = obs_mask), 3),
    ltqc_dist_ratio       = round(eval_dist_ratio(se,        group1 = "ltQC"), 3),
    heldout_qc_RSD_r      = if (is.null(heldout)) NA_real_ else heldout[["heldout_qc_RSD_r"]],
    heldout_qc_D_ratio_r  = if (is.null(heldout)) NA_real_ else heldout[["heldout_qc_D_ratio_r"]],
    heldout_pct_RSD_lt_30 = if (is.null(heldout)) NA_real_ else heldout[["heldout_pct_RSD_lt_30"]],
    heldout_sample_RSD_r  = if (is.null(heldout)) NA_real_ else heldout[["heldout_sample_RSD_r"]],
    heldout_qc_permanova_r2 = if (is.null(heldout)) NA_real_ else heldout[["heldout_qc_permanova_r2"]],
    median_RSD_r          = round(median(rsd),               3),
    median_D_ratio_r      = round(median(drat),              3),
    pct_RSD_lt_30         = round(100 * mean(rsd < 0.30),   1),
    sample_RSD_r          = round(median(ltqc_rsd_per_feature(se, mask = obs_mask, group = "Sample"), na.rm = TRUE), 4),
    within_batch_dist_r   = round(eval_within_batch_dist_preservation(se, raw_ref), 3),
    remaining_batch_r2    = round(eval_remaining_batch_r2(se), 3),
    remaining_drift_r     = round(eval_remaining_drift(se, group = "QC"), 3),
    sample_remaining_drift_r = round(eval_remaining_drift(se, group = "Sample"), 3),
    stringsAsFactors      = FALSE
  )

  qc_homo <- eval_qc_homogeneity(se, group = "QC")
  summary_row$qc_permanova_r2 <- qc_homo$permanova_r2
  summary_row$qc_permanova_p  <- qc_homo$permanova_p
  summary_row$qc_permdisp_p   <- qc_homo$permdisp_p

  ltqc_homo <- eval_qc_homogeneity(se, group = "ltQC")
  summary_row$ltqc_permanova_r2 <- ltqc_homo$permanova_r2
  summary_row$ltqc_permanova_p  <- ltqc_homo$permanova_p
  summary_row$ltqc_permdisp_p   <- ltqc_homo$permdisp_p

  summary_row$qc_median_correlation     <- round(eval_qc_correlation(se, group = "QC"),     4)
  summary_row$ltqc_median_correlation   <- round(eval_qc_correlation(se, group = "ltQC"),   4)
  summary_row$sample_median_correlation <- round(eval_qc_correlation(se, group = "Sample"), 4)

  write.csv(summary_row, file.path(interdir, paste0("qc_summary_", method_id, ".csv")), row.names = FALSE)

  cat("\n--- QC summary:", method, "---\n")
  print(summary_row, row.names = FALSE)
  invisible(summary_row)
}


# notame's assess_quality() (RSD, RSD_r, D_ratio, D_ratio_r) on values present
# before imputation: cells missing then are set to NA for the calculation, and
# the imputed matrix is put back afterwards. notame's own workflow computes
# these before imputation, as the uncorrected baseline here does.
assess_quality_observed <- function(se, mask = NULL) {
  if (is.null(mask)) return(assess_quality(se))
  full <- assay(se, 1)
  assay(se, 1, withDimnames = FALSE)[!mask] <- NA
  se <- assess_quality(se)
  assay(se, 1, withDimnames = FALSE) <- full
  se
}

# Per-batch robust QC RSD (MAD / median) as rowData columns RSD_r_<batch>
# (non-alphanumerics in the batch name become _). With dratio = TRUE
# (QC_REFERENCE = ltQC) also D_ratio_r_<batch> = MAD(QC) / MAD(Sample) within
# the batch, so an sQC pool is only compared with the samples it was made from.
# Only values present before imputation count (`mask`); NA unless >= 2 and
# >= min_det_frac of the batch's QC (and Sample) values are present.
add_batch_qc_metrics <- function(se, dratio = FALSE, mask = NULL, min_det_frac = 0.5) {
  batches <- sort(unique(colData(se)$Batch))
  mat     <- assay(se, 1)
  if (!is.null(mask)) mat[!mask] <- NA
  row_stat <- function(m, f) apply(m, 1, function(x) {
    ok <- !is.na(x)
    if (sum(ok) < 2 || mean(ok) < min_det_frac) NA_real_ else f(x[ok])
  })

  for (b in batches) {
    in_b <- colData(se)$Batch == b
    idx  <- which(in_b & colData(se)$QC == "QC")
    tag  <- gsub("[^A-Za-z0-9]", "_", as.character(b))

    rowData(se)[[paste0("RSD_r_", tag)]] <- if (length(idx) < 2) NA_real_ else
      row_stat(mat[, idx, drop = FALSE], function(x) mad(x) / median(x))

    if (dratio) {
      s_idx <- which(in_b & colData(se)$QC == "Sample")
      rowData(se)[[paste0("D_ratio_r_", tag)]] <- if (length(idx) < 2 || length(s_idx) < 2) NA_real_ else {
        s_mad <- row_stat(mat[, s_idx, drop = FALSE], mad)
        ifelse(!is.na(s_mad) & s_mad > 0, row_stat(mat[, idx, drop = FALSE], mad) / s_mad, NA_real_)
      }
    }
  }

  se
}


# The comparison table's columns: one per kind of metric. The QC columns come
# from the most independent QC group the run has (comparison_qc_source()).
COMPARISON_LEGEND <- paste(
  "pct_nonpositive: % of values the correction made zero, negative or non-finite, then floored or",
  "replaced by the method (should be ~0).",
  "RSD: median robust RSD (MAD/median) of the QC per feature (lower is better). RSD_fitted: the same for",
  "the sQC the recipe was fitted on, as the _rsdXX files use it; well below RSD means",
  "the recipe follows its sQC more closely than it corrects the rest. sample_RSD: the same",
  "for the samples, from the same fits; D_ratio: QC spread / sample spread, roughly RSD / sample_RSD",
  "(lower is better, but it also rises when a method shrinks the samples' spread);",
  "pct_RSD_lt_30: % of features with RSD < 30% (higher is better).",
  "qc_from says which QC these come from: held-out sQC if QC_HOLDOUT_FOLDS is on, else the ltQC,",
  "else the sQC the recipes were fitted on, which flatters the methods that follow the sQC closely.",
  "batch_R2: median R2 of batch across the samples; drift: median |correlation| of the samples",
  "with injection order (both lower is better). structure_kept: how well the samples' within-batch",
  "structure is kept (higher is better). score: geometric mean of 1 - RSD, 1 - the QC's batch",
  "separation (two or more batches), 1 - drift and structure_kept, from the same QC as RSD (higher is",
  "better; needs ltQC or held-out sQC). Ranked by score, else by RSD.",
  "Every metric for every QC group: method_comparison_all.csv.")

# Which QC group the comparison's RSD, D-ratio and % columns come from: the
# first that some corrected recipe has. Held-out sQC come first because they
# are asked for (QC_HOLDOUT_FOLDS), and cover every batch with sQC, where ltQC
# may be in some batches only.
comparison_qc_source <- function(rest) {
  has <- function(col) col %in% colnames(rest) && any(!is.na(rest[[col]]))
  if (has("heldout_qc_RSD_r"))
    list(from = "held-out sQC", cols = c("heldout_qc_RSD_r", "heldout_qc_D_ratio_r", "heldout_pct_RSD_lt_30"),
         sample = "heldout_sample_RSD_r", batch = "heldout_qc_permanova_r2")
  else if (has("ltqc_median_RSD_r"))
    list(from = "ltQC", cols = c("ltqc_median_RSD_r", "ltqc_median_D_ratio", "ltqc_pct_RSD_lt_30"),
         sample = "sample_RSD_r", batch = "ltqc_permanova_r2")
  else list(from = "sQC (fitted on)", cols = c("median_RSD_r", "median_D_ratio_r", "pct_RSD_lt_30"),
            sample = "sample_RSD_r", batch = NULL)
}

# Loads the qc_summary_*.csv files from interdir, ranks them, and writes
# method_comparison.csv (one column per kind of metric, printed and in the
# report) and method_comparison_all.csv (every metric).
compare_corrections <- function(interdir, output_dir) {
  files <- list.files(interdir, pattern = "^qc_summary_.+\\.csv$", full.names = TRUE)
  if (length(files) == 0) {
    message("No qc_summary_*.csv files found in: ", interdir)
    return(invisible(NULL))
  }
  tbl <- do.call(rbind, lapply(files, read.csv))
  tbl <- rbind(tbl[tbl$method == "uncorrected", , drop = FALSE], tbl[tbl$method != "uncorrected", , drop = FALSE])
  src <- comparison_qc_source(tbl[tbl$method != "uncorrected", , drop = FALSE])
  # The score needs a QC no step fitted on: none from the fitted sQC.
  tbl$composite_score <- if (is.null(src$batch)) NA_real_ else
    mapply(composite_correction_score, tbl[[src$cols[1]]], tbl[[src$batch]], tbl$sample_remaining_drift_r,
           tbl$within_batch_dist_r, tbl$n_batches < 2)

  short <- data.frame(method = tbl$method, n_features = tbl$n_features,
                      pct_nonpositive = tbl$pct_values_nonpositive,
                      RSD = tbl[[src$cols[1]]], RSD_fitted = tbl$median_RSD_r,
                      sample_RSD = tbl[[src$sample]], D_ratio = tbl[[src$cols[2]]],
                      pct_RSD_lt_30 = tbl[[src$cols[3]]],
                      batch_R2 = tbl$remaining_batch_r2, drift = tbl$sample_remaining_drift_r,
                      structure_kept = tbl$within_batch_dist_r, score = tbl$composite_score,
                      qc_from = src$from)

  # Uncorrected first, then by score (higher = better), else by RSD (no score:
  # no ltQC or held-out sQC, or PERMANOVA not possible). order() puts NA last.
  rest <- which(tbl$method != "uncorrected")
  by_score <- any(!is.na(short$score[rest]))
  rest <- rest[if (by_score) order(-short$score[rest]) else order(short$RSD[rest], short$D_ratio[rest])]
  ord  <- c(which(tbl$method == "uncorrected"), rest)
  tbl <- tbl[ord, , drop = FALSE]; short <- short[ord, , drop = FALSE]

  cat("\n=== Correction method comparison (best first, ranked by ", if (by_score) "score" else "RSD",
      "; QC columns from the ", src$from, ") ===\n", sep = "")
  print(short, row.names = FALSE)
  cat(strwrap(COMPARISON_LEGEND, width = 110), sep = "\n")
  if (src$from == "ltQC" && any(tbl$ltqc_used_in_selection %in% TRUE))
    cat("NOTE: these recipes used ltQC to choose parameters or to keep/discard a correction, so",
        "their ltQC-based metrics (incl. score) are optimistic relative to the others:\n  ",
        paste(tbl$method[tbl$ltqc_used_in_selection %in% TRUE], collapse = ", "), "\n")
  if (src$from == "sQC (fitted on)" && length(rest) > 1)
    cat("NOTE: no ltQC, so the QC columns come from the sQC the recipes were fitted on. For a fair",
        "comparison, rerun with QC_HOLDOUT_FOLDS=5 (held-out sQC).\n")
  cat("NOTE: the 'uncorrected' row is not RF-imputed; for a like-for-like baseline compare",
      "against a none:none:none recipe.\n")
  write.csv(short, file.path(output_dir, "method_comparison.csv"), row.names = FALSE)
  write.csv(tbl, file.path(output_dir, "method_comparison_all.csv"), row.names = FALSE)
  invisible(short)
}
