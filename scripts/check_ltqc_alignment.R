# check_ltqc_alignment.R
#
# Does batch correction put the ltQC at the same level in every batch, also for
# features that were mostly missing in a batch? The ltQC is the same material
# in every batch, so after a good correction its level should not depend on the
# batch. For a feature with many missing values in a batch, ComBat (and the
# other methods that need a complete matrix) estimate that batch's shift partly
# from placeholders (half the batch's minimum). If those sit too low, the batch
# is shifted up too far (over-inflated); if too high, not far enough.
#
# Per feature and batch it compares the corrected ltQC level with the same
# feature's ltQC level in the batches where the feature was well measured
# (< WELL_MEASURED of the batch's samples missing). Only ltQC values measured
# before imputation count, and only batches where every ltQC injection was
# measured, so values near the detection limit do not bias the ltQC side.
# Results are grouped by how much of the batch's sample data was missing for
# that feature.
#
# Reads a finished pipeline run, no rerun needed: results_full.xlsx of each
# method you want to check, and notame_rev.xlsx (in intermediates/<MODE>/) for
# which values were missing before imputation. notame_rev.xlsx only depends on
# the input files, so any run on the same feature table and sample sheet will
# do. Needs openxlsx. Set the paths below and source() this file. It prints
# two tables and writes ltqc_alignment_check.csv.

NOTAME_XLSX <- "/Users/danbru/Projects/Pr162_OPTIMA/data_from_linux/RP_POS/for-downstream/intermediates/RP_POS/notame_rev.xlsx"
RESULTS <- c(                                  # name = label in the output, value = path
  "none-none-none"     = "/Users/danbru/Projects/Pr162_OPTIMA/data_from_linux/RP_POS/for-downstream/output/RP_POS/none-none-none/results_full.xlsx",
  "auto-hybrid-combat" = "/Users/danbru/Projects/Pr162_OPTIMA/data_from_linux/RP_POS/for-downstream/output/RP_POS/auto-hybrid-combat/results_full.xlsx"
)
WELL_MEASURED <- 0.10   # batches with less than this share of samples missing set the reference level
OUT_CSV <- file.path(dirname(NOTAME_XLSX), "ltqc_alignment_check.csv")

# Raw values (missing = NA) and sample info from the pipeline's notame-format
# intermediate: sample info rows on top (label in the last feature-info
# column), a Feature_ID header row, then one row per feature.
read_raw_notame <- function(path) {
  message("Reading ", path, " (can take a minute)")
  x <- openxlsx::read.xlsx(path, sheet = 1, colNames = FALSE, skipEmptyRows = FALSE, skipEmptyCols = FALSE)
  hdr <- which(x[[1]] == "Feature_ID")[1]
  if (is.na(hdr)) stop("No Feature_ID header row in ", path)
  k <- match("Flag", unlist(x[hdr, ]))           # last feature-info column
  info <- lapply(seq_len(hdr - 1), function(r) as.character(unlist(x[r, -seq_len(k)])))
  names(info) <- as.character(x[seq_len(hdr - 1), k])
  v <- as.matrix(x[-seq_len(hdr), -seq_len(k), drop = FALSE])
  v <- matrix(suppressWarnings(as.numeric(v)), nrow(v),
              dimnames = list(as.character(x[-seq_len(hdr), 1]), info$Original_name))
  list(values = v, type = info$QC, batch = info$Batch)
}

check_ltqc_alignment <- function(corrected, raw, well_measured = 0.10) {
  feats <- intersect(rownames(corrected), rownames(raw$values))
  samps <- intersect(colnames(corrected), colnames(raw$values))
  if (length(feats) < 0.9 * nrow(corrected) || length(samps) < 0.9 * ncol(corrected))
    warning(sprintf("only %d of %d features and %d of %d injections matched notame_rev.xlsx",
                    length(feats), nrow(corrected), length(samps), ncol(corrected)), call. = FALSE)
  C <- suppressWarnings(log2(corrected[feats, samps, drop = FALSE]))
  C[!is.finite(C)] <- NA
  R <- raw$values[feats, samps, drop = FALSE]
  present <- !is.na(R) & R > 0
  j     <- match(samps, colnames(raw$values))
  type  <- raw$type[j]
  batch <- raw$batch[j]
  batches <- unique(batch)

  f_miss <- lt_level <- matrix(NA_real_, length(feats), length(batches), dimnames = list(feats, batches))
  batch_missing <- setNames(rep(NA_real_, length(batches)), batches)
  for (b in batches) {
    s <- which(batch == b & type == "Sample")
    l <- which(batch == b & type == "ltQC")
    if (length(s) >= 5) {
      f_miss[, b] <- 1 - rowMeans(present[, s, drop = FALSE])
      batch_missing[b] <- 100 * mean(!present[, s])
    }
    if (length(l) >= 1) {
      all_measured <- rowSums(!present[, l, drop = FALSE]) == 0
      lvl <- apply(C[, l, drop = FALSE], 1, median, na.rm = TRUE)
      lt_level[, b] <- ifelse(all_measured, lvl, NA_real_)
    }
  }
  ref <- apply(ifelse(!is.na(f_miss) & f_miss < well_measured, lt_level, NA_real_), 1,
               function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE))
  list(f_miss = f_miss, offset = lt_level - ref, batch_missing = batch_missing)
}

summarise_bins <- function(res, method) {
  ok  <- !is.na(res$offset) & !is.na(res$f_miss)
  bin <- cut(res$f_miss[ok], c(0, 0.1, 0.3, 0.5, 0.8, 1), right = FALSE, include.lowest = TRUE,
             labels = c("0-10%", "10-30%", "30-50%", "50-80%", "80-100%"))
  off <- res$offset[ok]
  do.call(rbind, lapply(levels(bin), function(b) {
    x <- off[bin == b]
    data.frame(method = method, samples_missing = b, n = length(x),
               median_log2 = if (length(x)) round(median(x), 2) else NA,
               q25 = if (length(x)) round(unname(quantile(x, 0.25)), 2) else NA,
               q75 = if (length(x)) round(unname(quantile(x, 0.75)), 2) else NA)
  }))
}

summarise_batches <- function(res, method) {
  per_batch <- function(sel) vapply(colnames(res$offset), function(b) {
    x <- res$offset[sel[, b] %in% TRUE, b]
    x <- x[!is.na(x)]
    c(length(x), if (length(x)) median(x) else NA_real_)
  }, numeric(2))
  well   <- per_batch(res$f_miss < 0.1)
  sparse <- per_batch(res$f_miss >= 0.5)
  data.frame(method = method, batch = colnames(res$offset),
             batch_missing_pct = round(res$batch_missing[colnames(res$offset)], 1),
             n_well = well[1, ], offset_well_log2 = round(well[2, ], 2),
             n_sparse = sparse[1, ], offset_sparse_log2 = round(sparse[2, ], 2), row.names = NULL)
}

missing_files <- c(NOTAME_XLSX, RESULTS)[!file.exists(c(NOTAME_XLSX, RESULTS))]
if (length(missing_files)) stop("File(s) not found:\n  ", paste(missing_files, collapse = "\n  "))
raw <- read_raw_notame(NOTAME_XLSX)

bins <- list(); batches <- list()
for (m in names(RESULTS)) {
  f <- RESULTS[[m]]
  message("Reading ", f)
  pt <- openxlsx::read.xlsx(f, sheet = "Peak_table", rowNames = TRUE, check.names = FALSE, sep.names = " ")
  corrected <- as.matrix(pt)
  storage.mode(corrected) <- "double"
  res <- check_ltqc_alignment(corrected, raw, WELL_MEASURED)
  bins[[m]]    <- summarise_bins(res, m)
  batches[[m]] <- summarise_batches(res, m)
}
ltqc_alignment_bins    <- do.call(rbind, bins)
ltqc_alignment_batches <- do.call(rbind, batches)
write.csv(ltqc_alignment_batches, OUT_CSV, row.names = FALSE)

old_width <- options(width = 250)
cat("\nltQC level vs. well-measured batches (log2), by share of the batch's samples missing for the feature\n")
print(ltqc_alignment_bins, row.names = FALSE)
cat("\nPer batch: median ltQC offset (log2) of features with >= 50% of the batch's samples missing\n")
wide <- reshape(ltqc_alignment_batches[, c("method", "batch", "batch_missing_pct", "offset_sparse_log2")],
                idvar = c("batch", "batch_missing_pct"), timevar = "method", direction = "wide")
names(wide) <- sub("^offset_sparse_log2\\.", "", names(wide))
print(wide[order(-wide$batch_missing_pct), ], row.names = FALSE)
options(old_width)
cat(sprintf("
Per-batch table (with feature counts and the well-measured offsets) written to %s

How to read it (log2: +1 = ltQC twice as high as in the well-measured batches, -1 = half):
- First table: the 0-10%% row is the baseline. If a method's 50-80%% and 80-100%% rows are
  clearly above it, that method pushes sparse features up in those batches (over-inflated:
  the placeholders sat too low). Clearly below: those batches were left too low. n is the
  number of feature x batch pairs behind each row; with a small n, read it as a hint only.
- none-none-none (if present) shows the uncorrected pattern for comparison: the gap a
  correction has to close.
- Second table: the same per batch for features with >= 50%% of samples missing, sorted by
  the batch's overall missingness; look for the low-sensitivity plates at the top.
- The ltQC injections are part of ComBat's fit (a few per batch), which pulls them slightly
  toward alignment. Compare methods with each other rather than with zero.
", OUT_CSV))
