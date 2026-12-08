# ─────────────────────────────────────────────────────────────────────────────
# xcms_to_notame()
#
# Converts an XCMS-based feature table + sample sheet to the Excel format
# expected by notame::import_from_excel() — an alternative to
# msdial_to_notame() for pipelines that already produce structured sample
# metadata instead of embedding it in filenames.
#
# Inputs:
#   feature_table_csv — CSV with columns: feature, mzmed, mzmin, mzmax, rtmed,
#                        rtmin, rtmax, npeaks, <per-type detection counts>,
#                        ms_level, then one abundance column per sample,
#                        HEADED BY sample_label (the join key into the sheet).
#                        rtmed/rtmin/rtmax are assumed to be in SECONDS (XCMS's
#                        own convention) and are converted to minutes to match
#                        notame's Average_Rt_min.
#   sample_sheet_xlsx  — XLSX with (at least): batch_plate, column, polarity,
#                        sample_label, sample_type, injection_order, filename,
#                        include. sample_label must be unique across the
#                        samples being processed (it's the join key into the
#                        feature table) — e.g. include the batch in it if the
#                        same plate-relative label (like "sQC01") recurs
#                        across batches. A duplicate errors out rather than
#                        being silently (and ambiguously) resolved.
#
# Derived metadata (mirrors msdial_to_notame(), see that file for the
# filename-parsing equivalent used on the MSDIAL side):
#   Batch           <- sample sheet's `batch_plate` column, used as-is (not
#                      `batch` — a nominal batch can span multiple plates,
#                      and correction should key off that finer grouping)
#   Injection_order <- the sheet's injection_order as-is when it is unique
#                      (study-wide); otherwise rank of (batch_plate in natural
#                      order, injection_order) -- see sheet_run_order()
#   QC              <- sample_type mapped via DEFAULT_XCMS_SAMPLE_TYPE_MAP,
#                      falling back to "Sample" for anything unrecognized
#   Original_name   <- sample sheet's `sample_label` column, used as-is
#   <mode>_Datafile <- sample sheet's `filename` column
#
# Optional detected_table_csv (IN_DETECTED_TABLE): which values were detected
# as peaks (the rest are gap-filled or missing); see read_detected_table().
# Optional sample_qc_csv (IN_SAMPLE_QC): excludes unreliable injections by
# rule; see sample_qc_rule() below.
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
  ft    <- read.csv(feature_table_csv, check.names = FALSE, stringsAsFactors = FALSE)

  # XCMS reports retention time in seconds; notame's Average_Rt_min (like
  # MSDIAL's own "Average Rt(min)") expects minutes, and import_from_excel()
  # rejects out-of-range values otherwise. Converted once here so every
  # downstream use (Feature_ID, Average_Rt_min, retained annotations) agrees.
  ft$rtmed <- ft$rtmed / 60
  if ("rtmin" %in% colnames(ft)) ft$rtmin <- ft$rtmin / 60
  if ("rtmax" %in% colnames(ft)) ft$rtmax <- ft$rtmax / 60

  required_sheet_cols <- c("batch_plate", "column", "polarity", "sample_label", "sample_type",
                            "injection_order", "filename", "include")
  missing_cols <- setdiff(required_sheet_cols, colnames(sheet))
  if (length(missing_cols) > 0)
    stop("sample_sheet is missing required column(s): ", paste(missing_cols, collapse = ", "))

  # Filter to included rows matching the requested COLUMN/POLARITY
  keep <- as.logical(sheet$include) &
    toupper(trimws(sheet$column))   == toupper(column) &
    toupper(trimws(sheet$polarity)) == toupper(polarity)
  keep[is.na(keep)] <- FALSE

  if (!any(keep)) {
    available <- unique(paste0(sheet$column, "_", sheet$polarity))
    stop("No included sample_sheet rows match COLUMN=", column, ", POLARITY=", polarity,
         ". Combinations present in the sheet: ", paste(available, collapse = ", "))
  }
  sheet <- sheet[keep, , drop = FALSE]

  # Exclusions after peak picking. A row can be excluded by the sheet's own
  # exclude_for_downstream column, or by the IN_SAMPLE_QC rule (see
  # sample_qc_rule()). Every excluded row is logged with its reason and
  # returned in `excluded` (written to intermediates/excluded_samples.csv).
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
  # type: the pipeline's sample type (Sample / QC / ltQC / Blank / ...), so
  # the batch rules can count excluded injections per batch.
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

  # Identify sample columns in the feature table by matching sample_label —
  # unlike MSDIAL there's no fixed filename convention to pattern-match, so
  # the sheet's sample_label is the join key. It must be unique among the
  # samples being processed: a duplicate can't be disambiguated by name
  # alone (e.g. which batch's "PlateX-sQC01" column is it?), and matching
  # by name would otherwise silently keep only the first occurrence and
  # drop the rest — exactly the kind of silent data loss this checks for.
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

  # Per-feature metadata
  feature_id_col <- as.character(ft$feature)
  alignment_ids  <- suppressWarnings(as.integer(gsub("\\D", "", feature_id_col)))
  feature_ids    <- gsub("\\.", "_",
    sprintf("%s_%s_%.4f_%.4f", mode_name, feature_id_col, ft$mzmed, ft$rtmed))

  # Fill_pct: XCMS's npeaks (features actually detected) is directly
  # analogous to MSDIAL's "Fill %" numerator — no equivalent to
  # Adduct_type/Metabolite_name since this pipeline doesn't annotate.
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
    NA_character_,   # Adduct_type — not produced by this pipeline
    NA_character_,   # Metabolite_name — not produced by this pipeline
    as.character(fill_pct),
    NA_character_,   # Flag
    as.matrix(abund_mat)
  )

  write_notame_format(meta_block, feat_data_mat, col_ids, out_xlsx)
  message("(mode: ", mode_name, ", ", nrow(ft), " features, ", length(sample_cols), " samples)")

  # Build annotations table (the feature table's own metadata columns, keyed
  # by Feature_ID) in the same list(mode=, annotations=) shape
  # msdial_to_notame() returns.
  annot_cols <- intersect(
    c("feature", "mzmed", "mzmin", "mzmax", "rtmed", "rtmin", "rtmax", "npeaks",
      "Blank", "ltQC", "Sample", "sQC", "QC", "ms_level"),
    colnames(ft)
  )
  annot_df <- cbind(Feature_ID = feature_ids, ft[, annot_cols, drop = FALSE])

  detected <- if (is.null(detected_table_csv)) NULL else
    read_detected_table(detected_table_csv, ft$feature, sample_cols, feature_ids, col_ids)

  invisible(list(mode = mode_name, annotations = annot_df, detected = detected, excluded = excluded))
}

# IN_SAMPLE_QC rule: excludes injections the peak-picking QC report shows to
# be unreliable. Needs columns sample_label, injection_ratio (peak count
# relative to the batch reference) and shift_flagged (retention-time shift
# flagged by alignment). `type` is the internal type of each label.
#   QC/ltQC: injection_ratio < qc_min, or shift flagged
#   Sample:  injection_ratio < sample_min, or
#            injection_ratio < sample_weak together with a flagged shift
#   other types (blanks etc.): never
# QC injections should be identical, so any deviation counts; for samples a
# low peak count alone may be biology, so only a large drop excludes, or a
# moderate drop combined with poor alignment (the values may then sit on the
# wrong features whatever the cause). A missing ratio or flag never excludes.
# Returns the reason per label, NA = kept.
sample_qc_rule <- function(path, labels, type, th) {
  q <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  miss <- setdiff(c("sample_label", "injection_ratio", "shift_flagged"), colnames(q))
  if (length(miss) > 0) stop("IN_SAMPLE_QC is missing column(s): ", paste(miss, collapse = ", "))
  dup <- intersect(q$sample_label[duplicated(q$sample_label)], labels)
  if (length(dup) > 0) stop("IN_SAMPLE_QC has duplicate sample_label(s): ", paste(head(dup, 5), collapse = ", "))
  q <- q[match(labels, q$sample_label), , drop = FALSE]
  n_none <- sum(is.na(q$sample_label))
  if (n_none > 0) message("==> IN_SAMPLE_QC has no row for ", n_none, " sample(s); the rule is not applied to them")

  ratio <- suppressWarnings(as.numeric(q$injection_ratio))
  shift <- as.logical(trimws(q$shift_flagged)) %in% TRUE
  below <- function(t) !is.na(ratio) & ratio < t
  is_qc <- type %in% c("QC", "ltQC")
  is_s  <- type == "Sample"
  r <- rep(NA_character_, length(labels))
  set <- function(r, hit, txt) { r[hit & is.na(r)] <- txt[hit & is.na(r)]; r }
  r <- set(r, is_qc & below(th$qc_min),
           sprintf("sample QC: %s injection_ratio %.2f < %.2f", type, ratio, th$qc_min))
  r <- set(r, is_qc & shift, sprintf("sample QC: %s retention-time shift flagged", type))
  r <- set(r, is_s & below(th$sample_min),
           sprintf("sample QC: Sample injection_ratio %.2f < %.2f", ratio, th$sample_min))
  r <- set(r, is_s & below(th$sample_weak) & shift,
           sprintf("sample QC: Sample injection_ratio %.2f < %.2f and retention-time shift flagged",
                   ratio, th$sample_weak))
  r
}

# Run order from the sample sheet. A study-wide injection_order (unique across
# the samples being processed, e.g. from the mzML acquisition time) is the
# ground truth and is used as-is: batches follow acquisition order, and gaps
# (washes, blanks or excluded injections not in the data) keep their real
# spacing in the drift fits. One that restarts per batch can't order the
# batches, so they go in natural batch_plate order (global_run_order()).
sheet_run_order <- function(batch, injection_order) {
  if (!anyDuplicated(injection_order)) {
    message("==> Run order: injection_order is unique across batches -- used as-is (acquisition order)")
    return(injection_order)
  }
  message("==> Run order: injection_order repeats across batches -- batches ordered by batch_plate name, ",
          "then injection_order within each")
  global_run_order(batch, injection_order)
}

# Optional detection table (IN_DETECTED_TABLE): a `feature` column plus one
# TRUE/FALSE column per sample, headed by sample_label (same layout as the
# abundance part of the feature table). TRUE = detected as a peak; FALSE =
# gap-filled (integrated afterwards) or missing. Empty/NA cells count as not
# detected. Returned as a logical Feature_ID x Sample_ID matrix. Gap-filled
# values are kept as measured values; the mask only decides what counts as
# "detected" in the detection filters (see detected_matrix() in
# R/qc_metrics.R).
read_detected_table <- function(path, features, sample_labels, feature_ids, sample_ids) {
  fl <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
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
