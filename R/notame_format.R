# ─────────────────────────────────────────────────────────────────────────────
# Shared notame-format writer
#
# Both msdial_to_notame() and xcms_to_notame() must produce byte-for-byte the
# same layout that notame::import_from_excel() expects: an 11-column feature
# metadata header, a 6-row sample metadata block, then one row per feature.
# Kept in one place so the two converters can't silently drift apart.
# ─────────────────────────────────────────────────────────────────────────────

NOTAME_FEAT_HEADER <- c("Feature_ID", "Split", "Alignment", "Average_Mz",
                         "Average_Rt_min", "Column", "Ion_mode", "Adduct_type",
                         "Metabolite_name", "Fill_pct", "Flag")
NOTAME_N_FEAT <- length(NOTAME_FEAT_HEADER)  # number of feature metadata columns

# One row of the sample metadata block: N_FEAT-1 NA padding columns, then the
# row label in the last metadata column, then one value per sample.
notame_meta_row <- function(label, values)
  c(rep(NA_character_, NOTAME_N_FEAT - 1), label, as.character(values))

# Assembles and writes the final notame-format workbook.
#   meta_block    — rbind of notame_meta_row() calls (sample metadata)
#   feat_data_mat — matrix/data.frame: NOTAME_N_FEAT feature-metadata columns
#                   (in NOTAME_FEAT_HEADER order) followed by the abundance
#                   columns, one row per feature
#   col_ids       — sample column ids, in the same order as feat_data_mat's
#                   abundance columns and meta_block's sample values
write_notame_format <- function(meta_block, feat_data_mat, col_ids, out_xlsx) {
  feat_header <- c(NOTAME_FEAT_HEADER, col_ids)
  out_mat     <- rbind(meta_block, feat_header, feat_data_mat)
  out_df      <- as.data.frame(out_mat, stringsAsFactors = FALSE)

  write.xlsx(out_df, out_xlsx, colNames = FALSE, rowNames = FALSE)
  message("notame-ready file written: ", out_xlsx)
  invisible(out_xlsx)
}

# Cache key for the conversion step (see notame-workflow.r): changes whenever
# an input file's contents, the sample-type rules, COLUMN/POLARITY, or the
# converter code change. Content hashes, not timestamps, so switching to a
# different (possibly older) input file is always detected.
conversion_cache_key <- function(input_mode, input_files, column, polarity, sample_type_rules,
                                 settings = NULL) {
  code_files <- c("R/notame_format.R", "R/msdial_to_notame.R", "R/xcms_to_notame.R")
  list(
    input_mode = input_mode,
    inputs     = unname(tools::md5sum(input_files)),
    column     = column,
    polarity   = polarity,
    rules      = sample_type_rules,
    settings   = settings,
    code       = unname(tools::md5sum(code_files[file.exists(code_files)]))
  )
}

# Natural-order rank key for batch labels: "B2" sorts before "B10" (plain
# character sorting would put "B10" first). Compares the text before the
# first number, then that number, then the full label as a tie-break.
natural_batch_rank <- function(batch) {
  batch  <- as.character(batch)
  prefix <- sub("\\d.*$", "", batch)
  num    <- suppressWarnings(as.numeric(sub("^\\D*(\\d+).*$", "\\1", batch)))  # NA if no digits
  u <- unique(batch)
  u_ord <- u[order(prefix[match(u, batch)], num[match(u, batch)], u, na.last = TRUE)]
  match(batch, u_ord)
}

# Global run order across all batches, 1..n: batches in chronological order
# (earliest acquisition date in each batch, when dates are known), ties and
# undated input broken by natural batch order, then by injection order within
# the batch. Drift correction is per batch, but some methods (WaveICA2.0,
# plots) use this order across the whole run, so batches must not be
# shuffled.
global_run_order <- function(batch, injection_order, batch_date = NULL) {
  batch <- as.character(batch)
  first_date <- if (is.null(batch_date)) rep(NA, length(batch)) else {
    d <- as.Date(batch_date)
    starts <- tapply(d, batch, function(x) if (all(is.na(x))) NA else min(x, na.rm = TRUE))
    as.numeric(starts[batch])
  }
  ord <- order(first_date, natural_batch_rank(batch), injection_order, na.last = TRUE)
  out <- integer(length(ord))
  out[ord] <- seq_along(ord)
  out
}
