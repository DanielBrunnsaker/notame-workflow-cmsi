# check_batch_detection.R
#
# Per batch: how much data is missing, and is a batch's low peak detection
# real signal loss or peak picking missing peaks that XCMS gap-filling then
# recovers? Shows the pipeline's batch missingness rule (BATCH_MISSING_MAD_K,
# 5 MADs) on these files, and compares the intensities of gap-filled and
# detected values with each feature's typical detected intensity across the
# study. Needs openxlsx (and uses data.table to read the csv files faster if
# it is installed). The pipeline applies more filters first (blanks, injection
# exclusions), so its numbers differ a little.
#
# Set the paths below and source() this file. It prints one row per batch and
# writes batch_detection_check.csv next to the input files.

DATA_DIR       <- "/Users/danbru/Projects/Pr162_OPTIMA/data_from_linux/HILIC_POS"   # folder with the three files below
FEATURE_TABLE  <- file.path(DATA_DIR, "feature_table.csv")
DETECTED_TABLE <- file.path(DATA_DIR, "feature_table_detected.csv")
SAMPLE_SHEET   <- file.path(DATA_DIR, "sample_sheet_downstream.xlsx")
COLUMN         <- "HILIC"
POLARITY       <- "POS"
MIN_INTENSITY  <- 10000  # like LOW_INT_FILTER: features with a median sQC intensity below this are left out (0 = off)
MAD_K          <- 5      # like BATCH_MISSING_MAD_K (default 5)
OUT_CSV        <- file.path(DATA_DIR, "batch_detection_check.csv")

check_batch_detection <- function(feature_table, detected_table, sample_sheet, column, polarity,
                                  min_intensity = 10000, mad_k = 5) {
  read_table <- function(path) {
    message("Reading ", path)
    if (requireNamespace("data.table", quietly = TRUE))
      as.data.frame(data.table::fread(path, check.names = FALSE, showProgress = FALSE))
    else read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  }

  # Sample sheet: same row selection as the pipeline (include, COLUMN/POLARITY,
  # exclude_for_downstream). Blanks, washes etc. are left out; unknown types
  # count as samples, as in the pipeline.
  message("Reading ", sample_sheet)
  sheet <- openxlsx::read.xlsx(sample_sheet, sheet = 1)
  keep <- as.logical(sheet$include) &
    toupper(trimws(sheet$column))   == toupper(column) &
    toupper(trimws(sheet$polarity)) == toupper(polarity) &
    !(sheet$sample_type %in% c("Blank", "MatrixBlank", "Wash", "Cond", "SST"))
  if ("exclude_for_downstream" %in% names(sheet))
    keep <- keep & !(as.logical(trimws(sheet$exclude_for_downstream)) %in% TRUE)
  sheet <- sheet[keep %in% TRUE, , drop = FALSE]

  ft  <- read_table(feature_table)
  det <- read_table(detected_table)
  labels <- intersect(sheet$sample_label, intersect(names(ft), names(det)))
  if (length(labels) == 0) stop("No sample_label from the sheet matches columns in both tables")
  batch <- as.character(sheet$batch_plate[match(labels, sheet$sample_label)])
  is_sample <- !(sheet$sample_type[match(labels, sheet$sample_label)] %in% c("QC", "sQC", "ltQC"))
  feats <- intersect(ft$feature, det$feature)

  X <- as.matrix(ft[match(feats, ft$feature), labels, drop = FALSE])
  storage.mode(X) <- "double"
  X[!is.finite(X)] <- NA
  D <- as.matrix(det[match(feats, det$feature), labels, drop = FALSE])
  D <- matrix(as.logical(trimws(D)) %in% TRUE, nrow(D), dimnames = list(feats, labels))

  if (min_intensity > 0) {
    is_sqc <- sheet$sample_type[match(labels, sheet$sample_label)] %in% c("QC", "sQC")
    qc_med <- apply(X[, is_sqc, drop = FALSE], 1, median, na.rm = TRUE)
    ok     <- !is.na(qc_med) & qc_med >= min_intensity
    message(sum(ok), " of ", length(ok), " features have a median sQC intensity >= ", min_intensity)
    X <- X[ok, , drop = FALSE]; D <- D[ok, , drop = FALSE]
  }

  L      <- log2(replace(X, X <= 0, NA))
  filled <- !D & !is.na(L)                 # a value, but no detected peak = gap-filled
  Ld     <- L; Ld[!D]      <- NA
  Lf     <- L; Lf[!filled] <- NA
  ref    <- apply(Ld, 1, median, na.rm = TRUE)   # each feature's typical detected level
  ref[!is.finite(ref)] <- NA
  message(sum(!is.na(ref)), " features detected somewhere are used as the reference")

  row_median <- function(m) suppressWarnings(apply(m, 1, median, na.rm = TRUE))
  shift <- function(per_feature) {
    d <- per_feature - ref
    d <- d[is.finite(d)]
    if (length(d) < 20) NA_real_ else round(median(d), 2)
  }

  out <- do.call(rbind, lapply(unique(batch), function(b) {
    i  <- which(batch == b)
    s  <- which(batch == b & is_sample)
    fm <- row_median(Lf[, i, drop = FALSE])
    ok <- is.finite(fm) & !is.na(ref)
    data.frame(
      Batch                         = b,
      n_injections                  = length(i),
      n_samples                     = length(s),
      median_missing_pct            = if (length(s)) round(100 * median(colMeans(is.na(X[, s, drop = FALSE]))), 1) else NA_real_,
      detected_pct                  = round(100 * median(colMeans(D[, i, drop = FALSE])), 1),
      gapfilled_pct                 = round(100 * mean(filled[, i]), 1),
      all_vs_ref_log2               = shift(row_median(L[, i, drop = FALSE])),
      detected_vs_ref_log2          = shift(row_median(Ld[, i, drop = FALSE])),
      gapfilled_vs_ref_log2         = shift(fm),
      gapfilled_cor                 = if (sum(ok) >= 20) round(cor(fm[ok], ref[ok], method = "spearman"), 2) else NA_real_,
      stringsAsFactors = FALSE
    )
  }))
  out$gapfilled_below_detected_log2 <- out$gapfilled_vs_ref_log2 - out$detected_vs_ref_log2

  # The pipeline's batch missingness rule: median missingness per sample more
  # than mad_k MADs above the median across batches.
  med <- median(out$median_missing_pct, na.rm = TRUE)
  sd_ <- mad(out$median_missing_pct, na.rm = TRUE)
  out$missing_mads_above <- if (is.finite(sd_) && sd_ > 0) round((out$median_missing_pct - med) / sd_, 2) else NA_real_
  out$flagged <- !is.na(out$missing_mads_above) & out$missing_mads_above > mad_k
  out <- out[order(-out$median_missing_pct), ]
  attr(out, "missing_median") <- med
  attr(out, "missing_mad")    <- sd_
  out
}

batch_detection_check <- check_batch_detection(FEATURE_TABLE, DETECTED_TABLE, SAMPLE_SHEET,
                                               COLUMN, POLARITY, MIN_INTENSITY, MAD_K)
write.csv(batch_detection_check, OUT_CSV, row.names = FALSE)

old_width <- options(width = 250)
print(batch_detection_check, row.names = FALSE)
options(old_width)
cat(sprintf("
Written to %s

Batch missingness rule: median missingness per sample across batches %.1f%%, MAD %.1f;
flagged = more than %.1f MADs above (%d batch(es)).

How to read the rest (log2 differences: 1 = 2-fold, 2 = 4-fold, 3 = 8-fold). Each value
compares the batch with each feature's typical detected intensity in the whole study.
- median_missing_pct: share of features with no value at all (not even gap-filled) in
  the batch's median biological sample.
- all_vs_ref_log2: overall intensity of the batch. Clearly negative with a low detected_pct
  but normal missingness means lower sensitivity: the signal is there, peak picking misses it.
- gapfilled_cor: do the batch's gap-filled values follow each feature's usual abundance?
  Compare with the good batches rather than with a fixed number.
- gapfilled_below_detected_log2: how far gap-filled values sit below the batch's own
  detected values. Compare with the good batches; much lower = noise.
", OUT_CSV, attr(batch_detection_check, "missing_median"), attr(batch_detection_check, "missing_mad"),
   MAD_K, sum(batch_detection_check$flagged)))
