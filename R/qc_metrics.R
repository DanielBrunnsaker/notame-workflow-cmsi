# ─────────────────────────────────────────────────────────────────────────────
# Output helpers
#
# Each method/feature-set combination is written as a single multi-sheet
# workbook (via write_results_workbook) rather than separate files:
#   Peak_table       — feature abundance matrix
#   Feature_metadata — mz, rt, adduct, QC metrics, MSDIAL annotations
#   Cluster_info     — cluster membership (only present when se is clustered)
#   Settings         — run parameters and loaded package versions
# ─────────────────────────────────────────────────────────────────────────────


# Feature abundance table: rows = features, columns = sample names.
build_peak_table <- function(se) {
  mat <- as.data.frame(assay(se, 1))
  colnames(mat) <- colData(se)$Original_name
  mat
}


# Resolve MSDIAL annotations for each feature in `se`, filling in a name from
# a cluster member when the representative feature itself has no metabolite
# name. Returns annot_df rows reordered/matched to rownames(se), with an
# Annotation_source column noting where each row's data came from.
resolve_annotations <- function(se, annot_df) {
  ids <- rownames(se)
  rd  <- as.data.frame(rowData(se), check.names = FALSE)

  name_col     <- "Metabolite name"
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
      out[i, seq_len(ncol(annot_df))] <- annotated[1, ]
      out$Feature_ID[i]        <- id
      out$Annotation_source[i] <- paste0("Cluster member (", annotated$Feature_ID[1], ")")
    }
  }

  out
}


# "Client"-facing feature metadata: mz, rt, adduct, QC metrics, and a curated
# subset of resolved MSDIAL annotations (identity + fill/S-N quality scores),
# merged by Feature_ID. The raw MSDIAL annotation table carries dozens of
# columns (alignment ID, spectral match scores, spectrum reference file,
# comments, etc.) that aren't useful in client-facing output, so only the
# metabolite identity and fill/S-N columns are kept.
build_feature_metadata <- function(se, annot_df) {
  rd   <- as.data.frame(rowData(se), check.names = FALSE)
  keep <- grep("mz|rt|RSD|D_ratio|adduct", colnames(rd), ignore.case = TRUE)
  meta <- cbind(Feature_ID = rownames(rd), rd[, keep, drop = FALSE])

  annot      <- resolve_annotations(se, annot_df)
  annot_keep <- grep("^Feature_ID$|Metabolite name|Annotation_source|fill|S/N",
                     colnames(annot), ignore.case = TRUE)
  annot      <- annot[, annot_keep, drop = FALSE]

  merged <- merge(meta, annot, by = "Feature_ID", all.x = TRUE, sort = FALSE)
  merged[match(meta$Feature_ID, merged$Feature_ID), ]
}


# Cluster membership table (cluster ID, member features, size, MPA). Returns
# NULL when `se` carries no cluster columns, i.e. it hasn't been through
# cluster_features()/compress_clusters().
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


# Write one multi-sheet results workbook for a feature set. settings_df is a
# Parameter/Value data.frame (run parameters + per-call context such as
# method and feature-set label); a package-versions table is appended below
# it on the same sheet.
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


# t-SNE perplexity scaled to sample count, for save_QC_plots(). Rtsne requires
# perplexity < (n-1)/3; the package default of 30 needs ~91+ samples to satisfy
# that, so smaller runs would otherwise error (silently, since save_QC_plots is
# called inside tryCatch) instead of producing a plot.
safe_perplexity <- function(n, max_perplexity = 30) max(2, min(max_perplexity, floor((n - 1) / 3)))


# ─────────────────────────────────────────────────────────────────────────────
# Batch quality summary
# ─────────────────────────────────────────────────────────────────────────────

# Per-sample (per-injection) detection percentage and total ion current --
# what fraction of the final, already feature-filtered feature set was
# actually detected in each individual injection, and how much total signal
# it carried, before any imputation. Report-only: no sample is removed or
# flagged here, unlike MIN_QC_SAMPLE_DETECTION's QC/ltQC-only check earlier
# in the pipeline. Covers every sample (QC, ltQC, and Sample alike),
# specifically to close the gap that check leaves -- a failed or partial
# biological-sample injection currently has no dedicated check at all, since
# the feature-level detection filters look the other way (what fraction of
# *samples* detect a feature, not what fraction of *features* a given sample
# detects) and would barely move from a single bad injection averaged across
# many samples. Intended for downstream outlier screening (e.g. flagging
# low-detection or low-TIC injections before statistical analysis), not for
# anything inside this pipeline to act on.
#
# TIC here is the sum of this sample's detected (non-missing) feature
# intensities in the aligned table -- a proxy for the true chromatographic
# TIC, not a re-derivation from raw scan data, which this pipeline never
# sees. Computed with na.rm = TRUE on the pre-imputation matrix, so a
# missing feature contributes nothing rather than an invented placeholder
# value inflating the sum.
# TRUE where a value counts as detected: present and, when a detection mask
# is given (XCMS input with IN_DETECTED_TABLE), detected as a peak rather
# than gap-filled. Used by every detection-based filter and report.
# `detected_mask` is a Feature_ID x Sample_ID
# logical matrix; rows/columns are looked up by name, so it stays aligned
# however `se` has been subset.
detected_matrix <- function(se, detected_mask = NULL) {
  det <- !is.na(assay(se, 1))
  if (!is.null(detected_mask)) det <- det & detected_mask[rownames(se), colnames(se), drop = FALSE]
  det
}

# Which batch is removing features in the per-batch detection filters.
# `fail` is a feature x batch logical matrix (TRUE = the feature misses the
# bar in that batch, columns named by batch); a feature is kept when it
# passes in >= pass_frac of batches. Per batch, over the removed features:
# `failed` = fails in this batch (a feature failing in several batches counts
# in each), `failed_alone` = fails in this batch and in no other. So
# removed = sum(failed_alone) + attr(, "n_multi") (features failing in 2+).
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
# keeps the most extra features. Ties (including "no single batch gains
# anything", common when weak batches fail the same features together) go to
# the batch failing the most still-removed features, so the search keeps going
# until max_steps or until no batch fails any removed feature. Only this
# filter is re-evaluated (other filters and sample counts would change too),
# so read it as "which batches are driving the removal", not an exact count.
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

# Batch rules, run after the sample-level removals and before the
# detection-based feature filters, so a bad batch is gone before it can
# remove features. A batch is flagged when:
#   1. its median missingness per biological sample (share of features with
#      no value at all; gap-filled values count as present) is more than
#      mad_k MADs above the median across batches (one-sided; R's mad() is
#      SD-scaled, so k reads like a z-score; 5 by default, lenient on purpose so
#      only clearly broken batches go -- Leys et al. 2013 suggest 2.5 for outliers).
#      Missing values in the final table are the usual data-quality measure
#      (as in the 80% rule); biological samples only, because batches differ
#      in how many pooled QCs they have and QCs have fewer missing values.
#      Skipped with fewer than min_batches batches or a zero MAD;
#   2. more than max_removed_frac of its injections were excluded or removed
#      (sheet exclusions, IN_SAMPLE_QC, detection rate, QC outliers);
#   3. fewer than min_samples biological samples remain.
# mad_k = 0, max_removed_frac = 1 and min_samples = 0 switch a rule off.
# `n_removed` = named vector, injections removed per batch. Returns one row
# per batch with the metrics and `flag_reason` (NA = passes); the
# across-batch median and MAD are attributes.
batch_qc_table <- function(se, n_removed, mad_k = 5, max_removed_frac = 1,
                           min_samples = 10, min_batches = 5) {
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
  r2 <- flag(max_removed_frac < 1, out$removed_frac > max_removed_frac,
             sprintf("%d of %d injections excluded or removed", out$n_removed, out$n_injections + out$n_removed))
  r3 <- flag(min_samples > 0, out$n_samples < min_samples,
             sprintf("%d biological samples left (< %d)", out$n_samples, as.integer(min_samples)))
  out$flag_reason <- apply(cbind(r1, r2, r3), 1, function(r)
    if (all(is.na(r))) NA_character_ else paste(r[!is.na(r)], collapse = "; "))

  attr(out, "missing_median") <- med
  attr(out, "missing_mad")    <- s
  attr(out, "missing_usable") <- usable
  out
}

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

# QC_RSD_FILTER (pre-correction): per feature, robust QC RSD (MAD/median) is
# computed in each batch with >= 2 QC and >= 2 observed QC values for that
# feature ("evaluable"). A feature is removed if its RSD exceeds `threshold`
# in >= 50% of its evaluable batches; a feature with no evaluable batch is
# kept (nothing to judge it on). Returns a logical keep-vector.
qc_rsd_filter_keep <- function(se, threshold) {
  cd      <- as.data.frame(colData(se))
  mat     <- assay(se, 1)
  batches <- unique(as.character(cd$Batch))
  rsd_mat <- matrix(NA_real_, nrow(mat), length(batches))
  for (j in seq_along(batches)) {
    idx <- which(cd$QC == "QC" & as.character(cd$Batch) == batches[j])
    if (length(idx) < 2) next
    rsd_mat[, j] <- apply(mat[, idx, drop = FALSE], 1, function(x) {
      x <- x[!is.na(x)]
      if (length(x) < 2) return(NA_real_)
      med <- median(x)
      if (med <= 0) NA_real_ else mad(x) / med
    })
  }
  n_eval <- rowSums(!is.na(rsd_mat))
  n_fail <- rowSums(rsd_mat > threshold, na.rm = TRUE)
  n_eval == 0 | n_fail / pmax(n_eval, 1) < 0.5
}

# Reports per-batch missingness and a single quality score for a quick
# at-a-glance overview. Printed to the console and saved as a CSV.
#
# Quality score: median robust QC RSD (MAD/median) across all features with
# >= 2 finite QC observations in the batch. Lower = more reproducible QC signal.
# NA when a batch has fewer than 2 QC samples.
#
# Missingness: fraction of biological (Sample) cells in that batch that are
# not detected (NA, or gap-filled when `detected` comes from detected_matrix()).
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

# Robust RSD (MAD / median) of the ltQC samples, one value per feature.
# min_det_frac: minimum fraction of ltQC samples that must be non-NA (pre-imputation
# proxy — features below this get NA, to avoid imputed-value artefacts).
ltqc_rsd_per_feature <- function(se, min_det_frac = 0.5, mask = NULL) {
  ltqc_idx <- which(colData(se)$QC == "ltQC")
  if (length(ltqc_idx) < 2) return(rep(NA_real_, nrow(se)))
  mat      <- assay(se, 1)[, ltqc_idx, drop = FALSE]
  has_mask <- !is.null(mask)
  if (has_mask) obs <- mask[, ltqc_idx, drop = FALSE]
  vapply(seq_len(nrow(mat)), function(i) {
    x  <- mat[i, ]
    ok <- if (has_mask) obs[i, ] else !is.na(x)
    if (mean(ok) < min_det_frac || sum(ok) < 2) return(NA_real_)
    med <- median(x[ok])
    if (med <= 0) return(NA_real_)
    mad(x[ok]) / med
  }, numeric(1))
}

# Median ltQC RSD across all features passing the detection filter, or NA.
eval_ltqc <- function(se, min_det_frac = 0.5, mask = NULL) {
  median(ltqc_rsd_per_feature(se, min_det_frac, mask), na.rm = TRUE)
}


# Compute MAD(reference_group) / MAD(Sample) per feature. reference_group
# defaults to "ltQC" (the unbiased choice used everywhere else in this
# pipeline, since ltQC is never used to fit any correction method) but can be
# set to "QC" instead -- legitimate specifically for evaluating a method that
# also never fits on QC (e.g. WaveICA2.0, which fits only on injection order),
# where QC is just as much a genuine held-out reference as ltQC, and often
# has more samples to draw on.
# min_det_frac: minimum fraction of originally-detected values required in BOTH
# the reference group and sample group to include a feature (uses
# pre-imputation mask when available to avoid artefacts from imputed values).
# ref_dratio_per_feature() gives one value per feature (NA where it can't be
# computed); eval_ltqc_dratio() the median across features.
ref_dratio_per_feature <- function(se, min_det_frac = 0.5, mask = NULL, reference_group = "ltQC") {
  ref_idx    <- which(colData(se)$QC == reference_group)
  sample_idx <- which(colData(se)$QC == "Sample")
  if (length(ref_idx) < 2 || length(sample_idx) < 2) return(rep(NA_real_, nrow(se)))
  mat      <- assay(se, 1)
  has_mask <- !is.null(mask)
  vapply(seq_len(nrow(mat)), function(i) {
    lt <- mat[i, ref_idx]
    sm <- mat[i, sample_idx]
    # `mask`, when supplied, reflects detection status BEFORE this
    # correction ran -- it says nothing about whether the correction itself
    # left a finite value there. AND in is.finite() unconditionally so a
    # non-finite value a correction method introduces (e.g. a degenerate
    # ComBat/WaveICA fit) is always excluded here rather than reaching
    # mad(), which would otherwise return NA and turn `denom == 0` into
    # `NA == 0` -- an uncaught "missing value where TRUE/FALSE needed".
    ok_lt <- (if (has_mask) mask[i, ref_idx]    else TRUE) & is.finite(lt)
    ok_sm <- (if (has_mask) mask[i, sample_idx] else TRUE) & is.finite(sm)
    if (mean(ok_lt) < min_det_frac || mean(ok_sm) < min_det_frac) return(NA_real_)
    if (sum(ok_lt) < 2 || sum(ok_sm) < 2) return(NA_real_)
    denom <- mad(sm[ok_sm])
    if (is.na(denom) || denom == 0) return(NA_real_)
    mad(lt[ok_lt]) / denom
  }, numeric(1))
}

eval_ltqc_dratio <- function(se, min_det_frac = 0.5, mask = NULL, reference_group = "ltQC") {
  median(ref_dratio_per_feature(se, min_det_frac, mask, reference_group), na.rm = TRUE)
}

# QC_REFERENCE = ltQC: per-feature ltQC RSD and ltQC D-ratio (MAD(ltQC) /
# MAD(Sample)), the study-wide precision measures when sQC pools are made per
# batch. Same rules as the ltQC metrics in method_comparison.csv (observed
# values only, >= 50% observed); NA where they can't be computed.
add_ltqc_quality <- function(se, mask = NULL) {
  rowData(se)$ltQC_RSD_r     <- ltqc_rsd_per_feature(se, mask = mask)
  rowData(se)$ltQC_D_ratio_r <- ref_dratio_per_feature(se, mask = mask)
  se
}

# PCA scores used by every PCA-based check here (eval_dist_ratio(),
# detect_qc_outliers()): log2 intensities, zero-variance features dropped,
# each feature centred and scaled to unit variance, top n_pcs components.
# log2 matches the rest of the pipeline (drift fits, ComBat, PERMANOVA,
# within_batch_dist_r) and stops a few extreme raw values driving the PCs;
# the scaling stops high-variance features dominating. `mat` is samples x
# features and must have no NA (impute first); returns NULL if it does or if
# the PCA can't be computed. Non-positive/infinite values (e.g. WaveICA
# overshoot, before the pipeline's own floor) are floored to half the
# feature's smallest positive value, the same rule as clamp_nonpositive();
# features with no positive value are dropped.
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

# Compute median pairwise euclidean distance ratio between two sample groups
# in PCA space (see log2_pca_scores()).
# Returns median(dist_group1) / median(dist_group2).
# Lower = group1 is tighter relative to group2.
# Use group1="QC"   for the biased (fitted) version of multivariate D_ratio.
# Use group1="ltQC" for the unbiased held-out version.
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

# Returns column indices (into `data`) of QC/ltQC samples that are
# multivariate outliers relative to their own batch's OTHER samples of the
# same group, in PCA space. Complements MIN_QC_SAMPLE_DETECTION
# (missingness-rate-based): that check catches a sample that failed to
# detect most features (empty injection, instrument failure); this one
# catches a sample that detects plenty of features but whose intensity
# PROFILE is anomalous (contamination, carryover, a degrading/recovering
# column) -- a failure mode detection-rate is structurally blind to.
#
# Run per batch, not pooled across the whole run: QC/ltQC intensities differ
# systematically between batches before any correction has happened, so
# pooling would either mask a real within-batch outlier under the larger
# between-batch spread, or flag a perfectly normal QC just because its batch
# differs from others.
#
# `data` should already have MIN_QC_SAMPLE_DETECTION's badly-detected samples
# removed before this runs -- including them here would distort the very
# centroid this check compares everyone else against.
#
# Distance is Euclidean, in PCA score space (log2, unit-variance scaled,
# top n_pcs -- see log2_pca_scores()), from each sample to the
# per-batch group's median score (robust centroid). A sample is flagged if
# its distance exceeds median(distances) + mad_k * mad(distances) -- a
# robust (MAD-based, not SD-based) outlier rule, consistent with this
# pipeline's general preference for MAD/median over mean/SD given how
# outlier-prone metabolomics intensity data is. Batches with fewer than
# min_n samples of this group are skipped.
#
# min_n's practical floor is 3, not lower: with 3 points, PCA correctly caps
# at 2 dimensions (n-1) and MAD of 3 distances is well-defined, if a crude
# spread estimate -- weak power, but not meaningless. At 2 points there's no
# third reference to establish what "typical spread" looks like at all, so
# neither could ever be meaningfully called the outlier. ltQC groups in
# particular are often exactly 3 per batch by design (one long-term QC
# injected a few times per batch, not throughout it like regular QC) --
# min_n=3 is the default specifically so that case still gets checked rather
# than silently skipped every time.
detect_qc_outliers <- function(data, group, min_n = 3, mad_k = 5, n_pcs = 5) {
  cd      <- as.data.frame(colData(data))
  mat_imp <- assay(lod2_impute(data), 1)  # local imputation, just for this diagnostic
  batches <- unique(cd$Batch)
  flagged <- integer(0)
  skipped <- character(0)  # batches skipped for insufficient/degenerate data, with reason

  for (b in batches) {
    idx <- which(cd$Batch == b & cd$QC == group)
    if (length(idx) == 0) next  # group not present in this batch at all -- not worth reporting
    if (length(idx) < min_n) {
      skipped <- c(skipped, paste0(b, " (", length(idx), " < ", min_n, ")"))
      next
    }

    scores <- log2_pca_scores(t(mat_imp[, idx, drop = FALSE]), n_pcs)
    if (is.null(scores)) { skipped <- c(skipped, paste0(b, " (PCA not possible)")); next }

    centroid <- apply(scores, 2, median)
    dists    <- sqrt(rowSums(sweep(scores, 2, centroid)^2))

    mad_dist <- mad(dists)
    if (mad_dist == 0) next  # every point equidistant from centroid -- nothing to flag, not a skip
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


# Compute within-batch pairwise Euclidean distance preservation.
# For each batch, computes all pairwise distances between biological samples in
# both corrected and raw data, then correlates the two distance vectors (Spearman).
# Returns the median correlation across batches.
#
# This avoids the cross-batch confound a feature-wise correlation would have:
# within a batch the batch offset is constant and does not inflate pairwise
# distances, so raw within-batch distances already reflect biology.
#
# Distances are on log2 values, so every feature contributes on a comparable
# scale (on raw intensities a handful of the most abundant features would
# dominate). Only cells observed in the raw data are used, in both matrices,
# so imputed values in the corrected data don't enter the comparison (dist()
# skips missing coordinates and rescales).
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


# Median R² of batch as a factor across biological samples, per feature.
# Computed entirely on corrected data — no raw reference needed.
# Lower = less remaining batch structure after correction.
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


# Median absolute Spearman correlation of `group` sample abundances with
# injection order, computed per feature per batch, then summarised as median
# across all feature × batch combinations.
# Computed entirely on corrected data — no raw reference needed.
# Lower = less remaining within-batch drift after correction.
#
# group = "QC" checks whether the samples several methods (loess/huber's
# QC-based fit, notame's RUV, pmp_qcrsc, cordbat) drift-corrected AGAINST are
# themselves still drifting -- a pass there is partly circular for QC-fit
# methods, same reasoning as eval_qc_homogeneity()'s group parameter.
# group = "ltQC" is the unbiased, held-out equivalent, but inherits QC-tier's
# small-n-per-batch caveat, and can be unusable if ltQC coverage is uneven
# across batches (see eval_qc_homogeneity()'s documentation).
# group = "Sample" tests the thing that actually matters -- did the
# correction curve, once extrapolated from QC/ltQC onto Sample, actually
# remove Sample's own drift, not just QC's. Not circular even for QC-fit
# methods (Sample is never the fitting target), and typically has far more
# observations per batch than QC/ltQC, giving this the most statistical
# power of the three. Relies on injection order being independent of
# biological grouping (proper randomisation) -- an assumption already shared
# by every other batch/drift metric in this file, not a new one.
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


# Test whether a pooled reference group (QC or ltQC) forms a single homogeneous
# population after correction, using PERMANOVA (centroid) and PERMDISP
# (dispersion) from vegan. Requires vegan; returns NAs silently if not
# installed or fewer than 2 batches.
#
# group = "QC" tests the same samples several methods (RUV-S, basis="qc"
# drift correction, pmp_qcrsc, cordbat) use to *fit* their correction — a
# pass there is partly circular, since the correction was built to make QC
# match across batches. group = "ltQC" tests samples never used to fit any
# correction, so a batch signature found there is unbiased evidence of a
# real, unaddressed technical effect (assuming ltQC is genuinely the same
# reference material injected throughout — no biological variation to
# confound the result, unlike testing this on Sample). Prefer ltQC when
# available; with as few as ~3 ltQC per batch the test is underpowered (weak
# ability to detect a real but modest batch effect), so treat a non-significant
# result as "no strong evidence found," not proof of no batch effect — a
# significant result at that sample size is the more trustworthy direction.
#
#   {group}_permanova_r2  — R²(Batch) from PERMANOVA on the group; lower = better
#   {group}_permanova_p   — p-value; want > 0.05 (centroids don't differ by batch)
#   {group}_permdisp_p    — p-value from PERMDISP; want > 0.05 (homogeneous spread)
eval_qc_homogeneity <- function(se, group = "QC") {
  na_out <- list(permanova_r2 = NA_real_,
                 permanova_p  = NA_real_,
                 permdisp_p   = NA_real_)

  qc_idx   <- which(colData(se)$QC == group)
  # Batches with a single sample of this group can't contribute within-batch
  # spread; leave them out rather than making the whole test NA.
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

# Median pairwise Pearson correlation among all samples of `group` (QC or
# ltQC), on log2-transformed intensities, pooled across the whole dataset
# rather than per batch. Report-only -- not used to select or optimize
# anything, unlike D-ratio/dist_ratio elsewhere in this pipeline. This is the
# classic QC-reproducibility metric from the untargeted metabolomics
# literature (e.g. the original WaveICA paper's own headline number: "the
# average Pearson correlation coefficients for all peaks of the QCS increased
# from 0.872 to 0.972").
#
# Pooling across the whole dataset, rather than per batch, is deliberate: the
# intended interpretation of this metric is "how consistent are my technical
# replicates across the entire study" -- a pooled number will incidentally
# still reflect any remaining batch effect (QCs from different batches
# correlating worse than QCs within the same batch pulls the pooled median
# down), which is a feature for an informational summary number, not a flaw.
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


# Save per-feature QC metrics and a one-row summary for one correction method.
# Files are written to interdir so results from multiple methods can be compared.
#
# Key metrics:
#   ltqc_median_RSD_r      — median robust RSD of held-out ltQC samples (unbiased)
#   ltqc_median_D_ratio    — MAD(ltQC) / MAD(Sample); per-feature, unbiased
#   ltqc_dist_ratio        — median pairwise dist(ltQC) / dist(Sample) in PCA space
#                            (log2, unit-variance scaled; see log2_pca_scores())
#   RSD_r                  — robust RSD of pooled QC samples
#   D_ratio_r              — MAD(QC) / MAD(Sample); lower = better separation
#   median_sample_MAD      — median of per-feature MAD across biological samples
#   within_batch_dist_r    — median Spearman cor of within-batch pairwise distances
#                            (corrected vs raw, log2, raw-observed cells only);
#                            unaffected by between-batch structure
#   ltqc_used_in_selection — TRUE if this recipe used ltQC to choose a parameter or
#                            to keep/discard a correction (ComBat auto, hybrid
#                            validation, drift=auto's samples tier, a WaveICA search
#                            on ltQC). Its ltqc_* metrics and composite_score are
#                            then optimistic relative to recipes that never saw ltQC.
#   remaining_batch_r2     — median R² of batch as factor on biological samples;
#                            lower = less remaining batch effect
#   remaining_drift_r      — median absolute Spearman cor of QC abundance with
#                            injection order within batches; lower = less drift remaining
#   qc_permanova_r2        — R²(Batch) from PERMANOVA on QC samples (lower = better).
#                            QC is used to *fit* several correction methods, so this
#                            is a partly circular check for those methods — see
#                            ltqc_permanova_r2 for the unbiased version.
#   qc_permanova_p         — p-value; want > 0.05 (QC don't cluster by batch)
#   qc_permdisp_p          — PERMDISP p-value; want > 0.05 (homogeneous QC spread)
#   ltqc_permanova_r2      — as qc_permanova_r2 but on ltQC, which is never used to fit
#                            any correction — an unbiased (if underpowered at typical
#                            ltQC counts) check for a remaining batch signature
#   ltqc_permanova_p       — p-value; want > 0.05 (ltQC don't cluster by batch)
#   ltqc_permdisp_p        — PERMDISP p-value; want > 0.05 (homogeneous ltQC spread)
#   qc_median_correlation  — median pairwise Pearson correlation among QC samples
#                            (log2 scale, pooled across the whole dataset); report-only,
#                            the classic QC-reproducibility metric from the literature
#   ltqc_median_correlation — as qc_median_correlation but on ltQC (unbiased, same
#                            caveat as ltqc_permanova_r2 re: typical ltQC counts)
#   sample_median_correlation — as qc_median_correlation but on Sample; a reference
#                            point for the two above, since a raw correlation value
#                            isn't interpretable alone -- e.g. QC/ltQC correlation
#                            close to Sample's own is a red flag, not a good sign,
#                            even if the absolute number looks high
#   sample_remaining_drift_r — remaining_drift_r computed on Sample instead of QC
#                            (see eval_remaining_drift()'s group parameter) -- tests
#                            whether the correction curve actually removed drift from
#                            the data that matters, not just from QC itself
#   composite_score        — geometric mean of (1-ltqc_permanova_r2), (1-sample_remaining_drift_r),
#                            within_batch_dist_r (floored at 0) -- see
#                            composite_correction_score()'s documentation
#

# Single-number summary combining the three things worth optimising for
# jointly -- reduced batch effect, reduced drift, and preserved sample
# variability -- as a geometric mean, not a weighted sum. A weighted sum
# would let a method compensate a bad score on one axis with good scores on
# the others (e.g. destroying real biological variance to buy a better
# batch-removal number); geometric mean penalises any single weak dimension
# much more heavily, which matches wanting all three simultaneously rather
# than trading them off against each other.
#
# Each input is chosen for being full-feature-space (not PCA-truncated) and,
# where possible, unbiased (never used to fit the correction being scored):
#   ltqc_permanova_r2         -- batch: R^2(Batch) on ltQC, never used to fit
#                                 any correction (see eval_qc_homogeneity())
#   sample_remaining_drift_r  -- drift: residual |cor(intensity, injection
#                                 order)| on Sample itself, not just QC (see
#                                 eval_remaining_drift()'s group parameter)
#   within_batch_dist_r       -- preserved variability: correlation between
#                                 corrected and raw within-batch pairwise
#                                 sample distances (see
#                                 eval_within_batch_dist_preservation())
#
# All three are already R^2/correlation-based quantities naturally bounded
# in [0,1] (batch/drift are flipped to a "goodness" scale via 1-x first), so
# no further rescaling is needed -- avoids an arbitrary min-max
# normalisation across whichever methods happen to be in a given comparison.
# within_batch_dist_r is floored at 0 before the cube root: a negative value
# means the correction actively inverted relative sample structure, which
# should read as "no credit", not a well-defined negative geometric-mean
# term (R's `^` doesn't return a real cube root for a negative base with a
# fractional exponent). Returns NA if any input is NA.
composite_correction_score <- function(ltqc_permanova_r2, sample_remaining_drift_r, within_batch_dist_r) {
  if (any(is.na(c(ltqc_permanova_r2, sample_remaining_drift_r, within_batch_dist_r)))) return(NA_real_)
  batch_term  <- 1 - ltqc_permanova_r2
  drift_term  <- 1 - sample_remaining_drift_r
  struct_term <- max(within_batch_dist_r, 0)
  round((batch_term * drift_term * struct_term)^(1 / 3), 3)
}

save_correction_summary <- function(se, method, interdir, obs_mask = NULL, raw_ref = NULL,
                                     n_floored = NA_integer_, n_reverted = 0L,
                                     ltqc_used_in_selection = FALSE) {
  rd <- as.data.frame(rowData(se))

  # method may contain colons (a "drift:basis:batch" spec) -- fine as a data
  # value (method column below, printed labels), but not as part of a
  # filename, so filenames use the sanitized form while the column/label
  # keeps the original, more readable spec string.
  method_id <- sanitize_method_id(method)
  write.csv(rd, file.path(interdir, paste0("qc_metrics_", method_id, ".csv")), row.names = TRUE)

  rsd  <- rd$RSD_r[!is.na(rd$RSD_r)]
  drat <- rd$D_ratio_r[!is.na(rd$D_ratio_r)]

  # Median sample MAD: absolute biological variance (higher = more signal retained)
  sample_idx <- which(colData(se)$QC == "Sample")
  sample_mads <- if (length(sample_idx) >= 2) {
    apply(assay(se, 1)[, sample_idx, drop = FALSE], 1, function(x) {
      ok <- is.finite(x)
      if (sum(ok) < 2) return(NA_real_)
      mad(x[ok])
    })
  } else {
    NA_real_
  }

  summary_row <- data.frame(
    method                = method,
    n_features            = nrow(se),
    n_values_floored      = n_floored,
    # Features ComBat produced non-finite output for and reverted to their
    # pre-ComBat value instead of flooring (see revert_nonfinite_combat() in
    # R/correction_methods.R) -- kept separate from n_values_floored because
    # it's a different outcome: a reverted feature has NO batch correction
    # applied at all, not a floored-but-still-corrected value. Always 0 for
    # every batch_method other than combat.
    n_values_reverted     = n_reverted,
    ltqc_used_in_selection = ltqc_used_in_selection,
    ltqc_median_RSD_r     = round(eval_ltqc(se,             mask = obs_mask), 4),
    ltqc_median_D_ratio   = round(eval_ltqc_dratio(se,      mask = obs_mask), 3),
    ltqc_dist_ratio       = round(eval_dist_ratio(se,        group1 = "ltQC"), 3),
    median_RSD_r          = round(median(rsd),               3),
    median_D_ratio_r      = round(median(drat),              3),
    pct_RSD_lt_30         = round(100 * mean(rsd < 0.30),   1),
    median_sample_MAD     = round(median(sample_mads, na.rm = TRUE), 2),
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

  # ltQC is never used to fit any correction method, so this is an unbiased
  # (if underpowered, at typical ltQC counts) check — see eval_qc_homogeneity's
  # documentation for why this differs from the qc_permanova_* check above.
  ltqc_homo <- eval_qc_homogeneity(se, group = "ltQC")
  summary_row$ltqc_permanova_r2 <- ltqc_homo$permanova_r2
  summary_row$ltqc_permanova_p  <- ltqc_homo$permanova_p
  summary_row$ltqc_permdisp_p   <- ltqc_homo$permdisp_p

  summary_row$qc_median_correlation     <- round(eval_qc_correlation(se, group = "QC"),     4)
  summary_row$ltqc_median_correlation   <- round(eval_qc_correlation(se, group = "ltQC"),   4)
  summary_row$sample_median_correlation <- round(eval_qc_correlation(se, group = "Sample"), 4)

  summary_row$composite_score <- composite_correction_score(
    ltqc_homo$permanova_r2, summary_row$sample_remaining_drift_r, summary_row$within_batch_dist_r
  )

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

# Add per-batch QC RSD columns to rowData.
# Computes robust RSD (MAD / median) of QC samples within each batch and
# appends columns named RSD_r_B{batch} to rowData(se). With dratio = TRUE
# (QC_REFERENCE = ltQC) also D_ratio_r_B{batch}: MAD(QC) / MAD(Sample) within
# the batch, so the sQC pool is only compared with the samples it was made from.
# Only values present before imputation count (`mask`); a feature gets NA in a
# batch unless >= 2 and >= min_det_frac of the batch's QC (and, for the
# D-ratio, Sample) values are present -- the same rule as the ltQC metrics.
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


# Load all qc_summary_*.csv files from interdir and print a ranked comparison.
# Saves method_comparison.csv to output_dir.
compare_corrections <- function(interdir, output_dir) {
  files <- list.files(interdir, pattern = "^qc_summary_.+\\.csv$", full.names = TRUE)
  if (length(files) == 0) {
    message("No qc_summary_*.csv files found in: ", interdir)
    return(invisible(NULL))
  }
  tbl <- do.call(rbind, lapply(files, read.csv))

  # Sort: uncorrected always first, then remaining ranked by metric. Prefer
  # composite_score (higher = better; see composite_correction_score()'s
  # documentation for why it's the better single-number ranking criterion
  # over any one proxy metric) -- fall back to the old RSD-based ranking
  # only if composite_score is entirely unavailable for every corrected
  # method (e.g. vegan not installed, or too few ltQC/batches for PERMANOVA
  # everywhere). order()'s default na.last = TRUE already puts methods with
  # an unavailable composite_score at the end, not first.
  uncorr <- tbl[tbl$method == "uncorrected", , drop = FALSE]
  rest   <- tbl[tbl$method != "uncorrected", , drop = FALSE]

  if ("composite_score" %in% colnames(tbl) && any(!is.na(rest$composite_score))) {
    rest <- rest[order(-rest$composite_score), ]
    cat("\n=== Correction method comparison (best first, ranked by composite_score -- higher is better) ===\n")
  } else {
    rank_col <- if ("ltqc_median_RSD_r" %in% colnames(tbl)) "ltqc_median_RSD_r" else "median_RSD_r"
    rest     <- rest[order(rest[[rank_col]], rest$median_RSD_r), ]
    cat("\n=== Correction method comparison (best first, ranked by", rank_col, ") ===\n")
  }
  tbl <- rbind(uncorr, rest)
  print(tbl, row.names = FALSE)
  if ("ltqc_used_in_selection" %in% colnames(tbl) && any(tbl$ltqc_used_in_selection %in% TRUE))
    cat("\nNOTE: these recipes used ltQC to choose parameters or to keep/discard a correction, so",
        "their ltQC-based metrics (incl. composite_score) are optimistic relative to the others:\n  ",
        paste(tbl$method[tbl$ltqc_used_in_selection %in% TRUE], collapse = ", "), "\n")
  cat("NOTE: the 'uncorrected' row is not RF-imputed; for a like-for-like baseline compare",
      "against a none:none:none recipe.\n")
  write.csv(tbl, file.path(output_dir, "method_comparison.csv"), row.names = FALSE)
  invisible(tbl)
}
