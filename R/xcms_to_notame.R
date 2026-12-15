# ─────────────────────────────────────────────────────────────────────────────
# xcms_to_notame(): converts an XCMS feature table + sample sheet to the
# notame Excel format. Returns the shared converter result (R/notame_format.R).
#
# feature_table_csv: feature, mzmed, mzmin, mzmax, rtmed, rtmin, rtmax, npeaks,
#   per-type detection counts, ms_level, then one abundance column per sample,
#   headed by its sample_label. RTs are in seconds (the XCMS convention).
# sample_sheet_xlsx: needs batch_plate, column, polarity, sample_label,
#   sample_type, injection_order, filename, include. sample_label is the join
#   key into the feature table, so it must be unique among the samples used
#   (add the batch to it if a label like "sQC01" recurs per batch).
# Batch is batch_plate, not batch: a batch can span several plates, and
# correction should use the finer grouping.
# ─────────────────────────────────────────────────────────────────────────────

DEFAULT_XCMS_SAMPLE_TYPE_MAP <- c(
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

xcms_to_notame <- function(feature_table_csv, sample_sheet_xlsx, out_xlsx,
                            column, polarity, sample_type_map = NULL, detected_table_csv = NULL,
                            sample_qc_csv = NULL, sample_qc_thresholds = NULL) {
  type_map <- if (is.null(sample_type_map)) DEFAULT_XCMS_SAMPLE_TYPE_MAP else sample_type_map

  sheet <- read.xlsx(sample_sheet_xlsx, sheet = 1)
  # `feature` read as text, so names like "0001" keep their leading zeros
  ft    <- read.csv(feature_table_csv, check.names = FALSE, stringsAsFactors = FALSE,
                    colClasses = c(feature = "character"))

  # Seconds to minutes: import_from_excel() rejects out-of-range
  # Average_Rt_min. Done once here so Feature_ID and Average_Rt_min agree.
  ft$rtmed <- ft$rtmed / 60
  if ("rtmin" %in% colnames(ft)) ft$rtmin <- ft$rtmin / 60
  if ("rtmax" %in% colnames(ft)) ft$rtmax <- ft$rtmax / 60

  required_sheet_cols <- c("batch_plate", "column", "polarity", "sample_label", "sample_type",
                            "injection_order", "filename", "include")
  missing_cols <- setdiff(required_sheet_cols, colnames(sheet))
  if (length(missing_cols) > 0)
    stop("sample_sheet is missing required column(s): ", paste(missing_cols, collapse = ", "))

  keep <-as.logical(sheet$include) &
    toupper(trimws(sheet$column))   == toupper(column) &
    toupper(trimws(sheet$polarity)) == toupper(polarity)
  keep[is.na(keep)] <- FALSE

  if (!any(keep)) {
    available <- unique(paste0(sheet$column, "_", sheet$polarity))
    stop("No included sample_sheet rows match COLUMN=", column, ", POLARITY=", polarity,
         ". Combinations present in the sheet: ", paste(available, collapse = ", "))
  }
  sheet <- sheet[keep, , drop = FALSE]

  # Exclusions after peak picking: the sheet's exclude_for_downstream column,
  # or the IN_SAMPLE_QC rule (sample_qc_rule()). Returned with reasons in
  # `excluded` (written to intermediates/excluded_samples.csv).
  mapped_type <- function(x) ifelse(x %in% names(type_map), type_map[x], "Sample")
  reason <- rep(NA_character_, nrow(sheet))
  if ("exclude_for_downstream" %in% colnames(sheet)) {
    raw  <- sheet$exclude_for_downstream
    excl <- as.logical(trimws(raw))
    bad  <- is.na(excl) & !is.na(raw) & trimws(raw) != ""
    if (any(bad))
      stop("sample_sheet column exclude_for_downstream must be TRUE/FALSE, got e.g.: ",
           paste(head(unique(raw[bad]), 3), collapse = ", "))
    excl[is.na(excl)] <- FALSE
    user <- if ("exclude_reason" %in% colnames(sheet)) trimws(as.character(sheet$exclude_reason)) else rep(NA, nrow(sheet))
    reason[excl] <- ifelse(is.na(user[excl]) | user[excl] == "", "exclude_for_downstream",
                           paste0("exclude_for_downstream: ", user[excl]))
  }
  if (!is.null(sample_qc_csv)) {
    rule <- sample_qc_rule(sample_qc_csv, sheet$sample_label, mapped_type(sheet$sample_type), sample_qc_thresholds)
    reason[is.na(reason)] <- rule[is.na(reason)]
  }
  # Same columns as no_exclusions() (R/notame_format.R).
  excluded <- data.frame(sample_label = sheet$sample_label, sample_type = sheet$sample_type,
                         type = mapped_type(sheet$sample_type),
                         batch_plate = sheet$batch_plate, reason = reason,
                         stringsAsFactors = FALSE)[!is.na(reason), , drop = FALSE]
  if (nrow(excluded) > 0) {
    message("==> Excluding ", nrow(excluded), " sample(s) after peak picking:\n",
            paste0("    ", excluded$sample_label, " -- ", excluded$reason, collapse = "\n"))
    sheet <- sheet[is.na(reason), , drop = FALSE]
  }

  needs_review <- if ("needs_review" %in% colnames(sheet)) as.logical(sheet$needs_review) else logical(nrow(sheet))
  if (any(needs_review, na.rm = TRUE))
    warning("sample_sheet has ", sum(needs_review, na.rm = TRUE),
            " included row(s) flagged needs_review == TRUE: ",
            paste(sheet$sample_label[which(needs_review)], collapse = ", "), call. = FALSE)

  # A duplicate sample_label can't be matched to a column by name: match()
  # would silently keep only the first one and drop the rest.
  dup_labels <- unique(sheet$sample_label[duplicated(sheet$sample_label)])
  if (length(dup_labels) > 0)
    stop("sample_sheet has duplicate sample_label value(s) after filtering to COLUMN=", column,
         ", POLARITY=", polarity, ": ", paste(dup_labels, collapse = ", "),
         ". sample_label must be unique across the samples being processed (e.g. include the ",
         "batch in it) since it is the join key into the feature table.")

  sample_cols <- intersect(colnames(ft), sheet$sample_label)
  if (length(sample_cols) == 0)
    stop("No feature_table columns match any sample_sheet$sample_label for COLUMN=",
         column, ", POLARITY=", polarity)
  not_in_ft <- setdiff(sheet$sample_label, colnames(ft))
  if (length(not_in_ft) > 0) {
    message("==> ", length(not_in_ft), " included sample_sheet row(s) have no column in the feature table ",
            "and are skipped (e.g. failed injections): ", paste(head(not_in_ft, 10), collapse = ", "),
            if (length(not_in_ft) > 10) ", ..." else "")
    m <- match(not_in_ft, sheet$sample_label)
    excluded <- rbind(excluded, data.frame(sample_label = not_in_ft, sample_type = sheet$sample_type[m],
                                           type = mapped_type(sheet$sample_type[m]),
                                           batch_plate = sheet$batch_plate[m], reason = "not in feature table",
                                           stringsAsFactors = FALSE))
  }

  dup_ft_cols <- intersect(unique(colnames(ft)[duplicated(colnames(ft))]), sample_cols)
  if (length(dup_ft_cols) > 0)
    stop("feature_table has duplicate column name(s) among the matched samples: ",
         paste(dup_ft_cols, collapse = ", "), ". Each sample column must be uniquely named.")

  sheet <- sheet[match(sample_cols, sheet$sample_label), , drop = FALSE]  # align to sample_cols order

  injection_order <- suppressWarnings(as.numeric(sheet$injection_order))
  if (any(is.na(injection_order)))
    stop("sample_sheet has missing/non-numeric injection_order for: ",
         paste(sheet$sample_label[is.na(injection_order)], collapse = ", "))
  run_order <- sheet_run_order(sheet$batch_plate, injection_order)

  qc_type       <- ifelse(sheet$sample_type %in% names(type_map), type_map[sheet$sample_type], "Sample")
  original_name <- sheet$sample_label  # unique by construction (checked above)

  mode_name <- paste0(column, "_", tolower(polarity))
  col_ids   <- sprintf("%s_%03d", mode_name, seq_along(sample_cols))

  # Assemble notame output layout (shared contract — see R/notame_format.R)
  meta_block <- rbind(
    notame_meta_row("Sample_ID",                    col_ids),
    notame_meta_row("Injection_order",              run_order),
    notame_meta_row("QC",                           qc_type),
    notame_meta_row("Batch",                        sheet$batch_plate),
    notame_meta_row("Original_name",               original_name),
    notame_meta_row(paste0(mode_name, "_Datafile"), sheet$filename)
  )

  feature_id_col <- as.character(ft$feature)
  alignment_ids  <- suppressWarnings(as.integer(gsub("\\D", "", feature_id_col)))
  feature_ids    <- gsub("\\.", "_",
    sprintf("%s_%s_%.4f_%.4f", mode_name, feature_id_col, ft$mzmed, ft$rtmed))

  # Fill_pct from npeaks (peaks grouped into the feature), the XCMS analogue
  # of MSDIAL's "Fill %".
  n_samples_total <- length(sample_cols)
  fill_pct <- if ("npeaks" %in% colnames(ft)) round(ft$npeaks / n_samples_total * 100, 1) else NA_real_

  abund_mat <- ft[, sample_cols, drop = FALSE]
  abund_mat[] <- lapply(abund_mat, function(col) {
    vals <- suppressWarnings(as.numeric(col))
    vals[!is.na(vals) & vals < 0] <- 0
    as.character(vals)
  })

  feat_data_mat <- cbind(
    feature_ids,
    mode_name,
    as.character(alignment_ids),
    as.character(ft$mzmed),
    as.character(ft$rtmed),
    column,
    tolower(polarity),
    NA_character_,   # Adduct_type
    NA_character_,   # Metabolite_name
    as.character(fill_pct),
    NA_character_,   # Flag
    as.matrix(abund_mat)
  )

  write_notame_format(meta_block, feat_data_mat, col_ids, out_xlsx)
  message("(mode: ", mode_name, ", ", nrow(ft), " features, ", length(sample_cols), " samples)")

  # XCMS has no metabolite names, adducts or S/N, only Fill_pct.
  annot_df <- standard_annotations(feature_ids, fill_pct = fill_pct)

  detected <- if (is.null(detected_table_csv)) NULL else
    read_detected_table(detected_table_csv, ft$feature, sample_cols, feature_ids, col_ids)

  invisible(list(mode = mode_name, annotations = annot_df, detected = detected, excluded = excluded))
}

# IN_SAMPLE_QC rule. Needs sample_label and injection_ratio (peak count
# relative to the batch reference). Other columns, such as an RT-shift flag,
# are ignored: RT alignment corrects shifts. Excludes QC/ltQC below qc_min and
# Samples below sample_min; never other types or a missing ratio. The QC bar
# is higher because QC injections should be identical, while a low peak count
# in a sample may be biology. Returns the reason per label, NA = kept.
sample_qc_rule <- function(path, labels, type, th) {
  q <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  miss <- setdiff(c("sample_label", "injection_ratio"), colnames(q))
  if (length(miss) > 0) stop("IN_SAMPLE_QC is missing column(s): ", paste(miss, collapse = ", "))
  dup <- intersect(q$sample_label[duplicated(q$sample_label)], labels)
  if (length(dup) > 0) stop("IN_SAMPLE_QC has duplicate sample_label(s): ", paste(head(dup, 5), collapse = ", "))
  q <- q[match(labels, q$sample_label), , drop = FALSE]
  n_none <- sum(is.na(q$sample_label))
  if (n_none > 0) message("==> IN_SAMPLE_QC has no row for ", n_none, " sample(s); the rule is not applied to them")

  ratio <- suppressWarnings(as.numeric(q$injection_ratio))
  below <- function(t) !is.na(ratio) & ratio < t
  is_qc <- type %in% c("QC", "ltQC")
  is_s  <- type == "Sample"
  r <- rep(NA_character_, length(labels))
  set <- function(r, hit, txt) { r[hit & is.na(r)] <- txt[hit & is.na(r)]; r }
  r <- set(r, is_qc & below(th$qc_min),
           sprintf("sample QC: %s injection_ratio %.2f < %.2f", type, ratio, th$qc_min))
  r <- set(r, is_s & below(th$sample_min),
           sprintf("sample QC: Sample injection_ratio %.2f < %.2f", ratio, th$sample_min))
  r
}

# Run order from the sample sheet. An injection_order that is unique across
# all samples (e.g. from acquisition time) is used as-is, so gaps (washes,
# excluded injections) keep their real spacing in the drift fits. One that
# restarts per batch can't order the batches, so they go in natural
# batch_plate order (global_run_order()).
sheet_run_order <- function(batch, injection_order) {
  if (!anyDuplicated(injection_order)) {
    message("==> Run order: injection_order is unique across batches -- used as-is (acquisition order)")
    return(injection_order)
  }
  message("==> Run order: injection_order repeats across batches -- batches ordered by batch_plate name, ",
          "then injection_order within each")
  global_run_order(batch, injection_order)
}

# IN_DETECTED_TABLE: a `feature` column plus one TRUE/FALSE column per sample,
# headed by sample_label. TRUE = detected peak; FALSE or empty = gap-filled or
# missing. Returns a logical Feature_ID x Sample_ID matrix. Gap-filled values
# stay in the data; the mask only feeds the detection filters (detected_matrix()).
read_detected_table <- function(path, features, sample_labels, feature_ids, sample_ids) {
  fl <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = c(feature = "character"))
  if (!"feature" %in% colnames(fl)) stop("IN_DETECTED_TABLE needs a `feature` column: ", path)
  fl_feat <- as.character(fl$feature)
  if (anyDuplicated(fl_feat))
    stop("IN_DETECTED_TABLE has duplicate feature(s), e.g. ", fl_feat[anyDuplicated(fl_feat)])
  miss_f <- setdiff(as.character(features), fl_feat)
  miss_s <- setdiff(sample_labels, colnames(fl))
  if (length(miss_f) > 0 || length(miss_s) > 0)
    stop("IN_DETECTED_TABLE does not match the feature table: ", length(miss_f), " feature(s) and ",
         length(miss_s), " sample column(s) missing, e.g. ",
         paste(head(c(miss_f, miss_s), 3), collapse = ", "))

  m <- as.matrix(fl[match(as.character(features), fl_feat), sample_labels, drop = FALSE])
  v <- as.logical(trimws(m))
  bad <- is.na(v) & !is.na(m) & trimws(m) != ""
  if (any(bad))
    stop("IN_DETECTED_TABLE has values that are not TRUE/FALSE, e.g. ",
         paste(head(unique(m[bad]), 3), collapse = ", "))
  v[is.na(v)] <- FALSE
  matrix(v, nrow = nrow(m), dimnames = list(feature_ids, sample_ids))
}
