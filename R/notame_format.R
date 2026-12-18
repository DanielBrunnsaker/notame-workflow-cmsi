# ─────────────────────────────────────────────────────────────────────────────
# The input contract: everything input-specific ends here.
#   MSDIAL alignment export    -> msdial_to_notame() (R/msdial_to_notame.R)
#   XCMS feature table + sheet -> xcms_to_notame()   (R/xcms_to_notame.R)
# Both write the same workbook (write_notame_format()) and return the same
# list, so the rest of the pipeline never knows which input it got:
#   mode        -- e.g. "RP_pos"
#   annotations -- standard_annotations(): Feature_ID + ANNOTATION_COLS
#   detected    -- logical Feature_ID x Sample_ID matrix (TRUE = detected
#                  peak, FALSE = gap-filled or missing), or NULL when the
#                  input doesn't say (then every value counts as detected)
#   excluded    -- samples left out before import, with reasons (columns of
#                  no_exclusions()); zero rows when none
# ─────────────────────────────────────────────────────────────────────────────

# Annotation columns for the results' Feature_metadata sheet; NA where the
# input has none. After the name: its identity and the evidence behind it
# (MSDIAL only, see MSDIAL_ANNOTATION_COLUMNS), then peak quality.
ANNOTATION_COLS <- c("Metabolite_name", "Adduct_type", "Formula", "Ontology", "InChIKey", "SMILES",
                     "MSMS_assigned", "MSMS_matched", "RT_matched", "Total_score", "Dot_product",
                     "Reverse_dot_product", "Matched_peaks_pct", "Reference_Mz", "Reference_RT",
                     "Manually_annotated", "Fill_pct", "SN_average")

# Feature_ID + ANNOTATION_COLS; `...` gives values by column name, the rest are NA.
standard_annotations <- function(feature_ids, ...) {
  vals <- list(...)
  unknown <- setdiff(names(vals), ANNOTATION_COLS)
  if (length(unknown) > 0) stop("Not annotation columns: ", paste(unknown, collapse = ", "))
  out <- data.frame(Feature_ID = feature_ids, stringsAsFactors = FALSE)
  for (col in ANNOTATION_COLS) out[[col]] <- if (is.null(vals[[col]])) rep_len(NA, length(feature_ids)) else vals[[col]]
  out
}

# Empty exclusion table (intermediates/excluded_samples.csv). `type` is the
# pipeline's sample type, so the batch rules can count exclusions per batch.
no_exclusions <- function()
  data.frame(sample_label = character(0), sample_type = character(0), type = character(0),
             batch_plate = character(0), reason = character(0), stringsAsFactors = FALSE)

# ─────────────────────────────────────────────────────────────────────────────
# Shared notame-format writer: the layout notame::import_from_excel() expects
# (11 feature metadata columns, a 6-row sample metadata block, then one row
# per feature). In one place so the two converters can't drift apart.
# ─────────────────────────────────────────────────────────────────────────────

NOTAME_FEAT_HEADER <- c("Feature_ID", "Split", "Alignment", "Average_Mz",
                         "Average_Rt_min", "Column", "Ion_mode", "Adduct_type",
                         "Metabolite_name", "Fill_pct", "Flag")
NOTAME_N_FEAT <- length(NOTAME_FEAT_HEADER)  # number of feature metadata columns

# One row of the sample metadata block: N_FEAT-1 NA padding columns, then the
# row label in the last metadata column, then one value per sample.
notame_meta_row <- function(label, values)
  c(rep(NA_character_, NOTAME_N_FEAT - 1), label, as.character(values))

# meta_block: rbind of notame_meta_row() rows. feat_data_mat: one row per
# feature, NOTAME_N_FEAT metadata columns (NOTAME_FEAT_HEADER order), then the
# abundances. col_ids: sample ids, in the order of the abundance columns.
write_notame_format <- function(meta_block, feat_data_mat, col_ids, out_xlsx) {
  feat_header <- c(NOTAME_FEAT_HEADER, col_ids)
  out_mat     <- rbind(meta_block, feat_header, feat_data_mat)
  out_df      <- as.data.frame(out_mat, stringsAsFactors = FALSE)

  write.xlsx(out_df, out_xlsx, colNames = FALSE, rowNames = FALSE)
  message("notame-ready file written: ", out_xlsx)
  invisible(out_xlsx)
}

# Cache key for the conversion step. Uses content hashes, not timestamps, so
# switching to an older input file is still detected.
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

# Natural-order rank for batch labels ("B2" before "B10"): the text before
# the first number, then that number, then the full label as a tie-break.
natural_batch_rank <- function(batch) {
  batch  <- as.character(batch)
  prefix <- sub("\\d.*$", "", batch)
  num    <- suppressWarnings(as.numeric(sub("^\\D*(\\d+).*$", "\\1", batch)))  # NA if no digits
  u <- unique(batch)
  u_ord <- u[order(prefix[match(u, batch)], num[match(u, batch)], u, na.last = TRUE)]
  match(batch, u_ord)
}

# Global run order 1..n: batches by earliest acquisition date (when known),
# then natural batch order, then injection order within the batch. Drift is
# corrected per batch, but the plots use this order across the whole run, so
# batches must not be shuffled.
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

# Sample types as written in an XCMS sample sheet or an MSDIAL sample list
# (IN_SAMPLE_LIST), and the pipeline's internal type for each.
SAMPLE_TYPE_MAP <- c(
  "Sample"      = "Sample",
  "sQC"         = "QC",
  "QC"          = "QC",
  "ltQC"        = "ltQC",
  "Blank"       = "Blank",
  "MatrixBlank" = "MatrixBlank",
  "Wash"        = "Wash",
  "Cond"        = "Cond",
  "SST"         = "SST"
)

# Run order from a sample sheet or list. An injection_order that is unique across
# all samples (e.g. from acquisition time) is used as-is, so gaps (washes,
# excluded injections) keep their real spacing in the drift fits. One that
# restarts per batch can't order the batches, so they go in natural
# batch-name order (global_run_order()).
sheet_run_order <- function(batch, injection_order) {
  if (!anyDuplicated(injection_order)) {
    message("==> Run order: injection_order is unique across batches -- used as-is (acquisition order)")
    return(injection_order)
  }
  message("==> Run order: injection_order repeats across batches -- batches ordered by name, ",
          "then injection_order within each")
  global_run_order(batch, injection_order)
}
