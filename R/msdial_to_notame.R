# ─────────────────────────────────────────────────────────────────────────────
# msdial_to_notame(): converts an MSDIAL alignment export to the notame Excel
# format. Returns the shared converter result (R/notame_format.R).
#
# Which columns are samples, and their type, batch and injection order, come
# from the first of these that applies:
#   1. sample_list (IN_SAMPLE_LIST, .xlsx or .csv): name (the column header in
#      the export), type (SAMPLE_TYPE_MAP), batch, injection_order;
#   2. the file names in the column headers, if they follow
#        YYYY-MM-DD_BATCH_COLUMN_POLARITY_NAME_INJORDER[SUFFIX]
#      (batch is the whole BATCH token, e.g. "B1-2W4"; the type comes from
#      NAME via the sample-type rules, R/config.R);
#   3. MSDIAL's own rows above the header: "File type", "Injection order" and
#      "Batch ID", as set in MSDIAL's file properties.
# Each returns the same list: idx (sample columns), original_name, qc, batch,
# run_order, col_type, pol_lower, excluded. For 1 and 3, column and polarity
# come from the settings (COLUMN, POLARITY).
# ─────────────────────────────────────────────────────────────────────────────
MSDIAL_DATE_PREFIX <- "^\\d{4}-\\d{2}-\\d{2}_"

# MSDIAL's identity and evidence columns for each annotation, by our column
# name (ANNOTATION_COLS). Names as MSDIAL 5 writes them (LC-MS alignment
# export), then the MSDIAL 4 name where it differs; the first present is used. TRUE/FALSE columns become logical, scores and
# reference values numeric, as MSDIAL wrote them.
MSDIAL_ANNOTATION_COLUMNS <- list(
  Formula               = "Formula",
  Ontology              = "Ontology",
  InChIKey              = "INCHIKEY",
  SMILES                = "SMILES",
  MSMS_assigned         = "MS/MS assigned",
  MSMS_matched          = "MS/MS matched",
  RT_matched            = "RT matched",
  Total_score           = "Total score",
  Dot_product           = c("Weighted dot product", "Dot product"),
  Reverse_dot_product   = "Reverse dot product",
  Matched_peaks_pct     = c("Matched peaks percentage", "Fragment presence %"),
  Reference_Mz          = "Reference m/z",
  Reference_RT          = "Reference RT",
  Manually_annotated    = "Manually modified for annotation"
)
MSDIAL_LOGICAL_COLS <- c("MSMS_assigned", "MSMS_matched", "RT_matched", "Manually_annotated")
MSDIAL_NUMERIC_COLS <- c("Total_score", "Dot_product", "Reverse_dot_product", "Matched_peaks_pct",
                         "Reference_Mz", "Reference_RT")

# Named list of the MSDIAL_ANNOTATION_COLUMNS found in the export (`feat_rows`
# under header `hdr`); the log lists those not found.
msdial_annotation_evidence <- function(feat_rows, hdr) {
  hdr <- trimws(hdr)
  out <- list()
  for (col in names(MSDIAL_ANNOTATION_COLUMNS)) {
    j <- match(MSDIAL_ANNOTATION_COLUMNS[[col]], hdr)
    j <- j[!is.na(j)][1]
    if (is.na(j)) next
    x <- trimws(as.character(feat_rows[[j]]))
    out[[col]] <- if (col %in% MSDIAL_LOGICAL_COLS) as.logical(toupper(x))
                  else if (col %in% MSDIAL_NUMERIC_COLS) suppressWarnings(as.numeric(gsub(",", ".", x)))
                  else ifelse(x %in% c("", "null", "NA"), NA_character_, x)
  }
  missing <- setdiff(names(MSDIAL_ANNOTATION_COLUMNS), names(out))
  message("MSDIAL annotation evidence: ", length(out), " of ", length(MSDIAL_ANNOTATION_COLUMNS), " columns found",
          if (length(missing) > 0) paste0("; not in this export: ", paste(missing, collapse = ", ")) else "")
  out
}

msdial_to_notame <- function(in_xlsx, out_xlsx, sample_type_rules = NULL, sample_list = NULL,
                             column = NULL, polarity = NULL) {
  qc_rules <- if (is.null(sample_type_rules)) DEFAULT_SAMPLE_TYPE_RULES else sample_type_rules

  raw <- read.xlsx(in_xlsx, sheet = 1, colNames = FALSE, rowNames = FALSE)

  # The MSDIAL header row has "Alignment ID" in column 1
  hdr_idx <- which(sapply(raw[[1]], function(x)
    trimws(as.character(x)) == "Alignment ID"))
  if (length(hdr_idx) != 1)
    stop("Expected exactly one 'Alignment ID' row; found ", length(hdr_idx))
  hdr <- as.character(unlist(raw[hdr_idx, ]))

  smp <- if (!is.null(sample_list)) samples_from_list(sample_list, hdr, column, polarity)
         else if (any(grepl(MSDIAL_DATE_PREFIX, hdr))) samples_from_file_names(hdr, qc_rules)
         else samples_from_header_rows(raw, hdr_idx, hdr, column, polarity)
  if (is.null(smp))
    stop("Can't tell which columns are samples: the column headers don't start with YYYY-MM-DD_ ",
         "(the file-name convention), and the export has no 'File type', 'Injection order' and ",
         "'Batch ID' rows above the header. Give a sample list (IN_SAMPLE_LIST) with columns name, ",
         "type, batch, injection_order; see README 'MSDIAL export'.")
  sample_idx       <- smp$idx
  sample_fns       <- hdr[sample_idx]
  qc               <- smp$qc
  batch            <- smp$batch
  sample_id_unique <- smp$original_name
  run_order        <- smp$run_order
  col_type         <- smp$col_type
  pol_lower        <- smp$pol_lower
  mode_name <- paste0(col_type, "_", pol_lower)  # e.g. "RP_pos"

  # Sample_ID: stable column ids "<mode>_001", ...
  col_ids <- sprintf("%s_%03d", mode_name, seq_along(sample_fns))

  feat_rows <- raw[(hdr_idx + 1):nrow(raw), , drop = FALSE]

  parse_num <- function(x) as.numeric(gsub(",", ".", as.character(x)))

  align_col  <- which(hdr == "Alignment ID")
  rt_col     <- which(hdr == "Average Rt(min)")
  mz_col     <- which(hdr == "Average Mz")
  adduct_col <- which(hdr == "Adduct type")
  fill_col   <- which(hdr == "Fill %")
  name_col   <- which(hdr == "Metabolite name")

  alignment_ids <- as.integer(feat_rows[[align_col]])
  mz_vals       <- parse_num(feat_rows[[mz_col]])
  rt_vals       <- parse_num(feat_rows[[rt_col]])
  adduct_vals   <- if (length(adduct_col) == 1)
    as.character(feat_rows[[adduct_col]]) else NA_character_
  fill_vals     <- if (length(fill_col) == 1)
    parse_num(feat_rows[[fill_col]]) else NA_real_
  name_vals     <- if (length(name_col) == 1)
    as.character(feat_rows[[name_col]]) else NA_character_

  feature_ids <- gsub("\\.", "_",
    sprintf("%s_%04d_%.4f_%.4f", mode_name, alignment_ids, mz_vals, rt_vals))

  abund_mat <- feat_rows[, sample_idx, drop = FALSE]
  abund_mat[] <- lapply(abund_mat, function(col) {
    vals <- as.numeric(gsub(",", ".", as.character(col)))
    vals[!is.na(vals) & vals < 0] <- 0
    as.character(vals)
  })

  # Assemble notame output layout (shared contract — see R/notame_format.R)
  meta_block <- rbind(
    notame_meta_row("Sample_ID",                    col_ids),
    notame_meta_row("Injection_order",              run_order),
    notame_meta_row("QC",                           qc),
    notame_meta_row("Batch",                        batch),
    notame_meta_row("Original_name",               sample_id_unique),
    notame_meta_row(paste0(mode_name, "_Datafile"), sample_fns)
  )

  feat_data_mat <- cbind(
    feature_ids,
    mode_name,
    as.character(alignment_ids),
    as.character(mz_vals),
    as.character(rt_vals),
    col_type,
    pol_lower,
    adduct_vals,
    name_vals,
    as.character(fill_vals),
    NA_character_,
    as.matrix(abund_mat)
  )

  write_notame_format(meta_block, feat_data_mat, col_ids, out_xlsx)
  message("(mode: ", mode_name, ")")

  # An MSDIAL export doesn't say which values are gap-filled (detected = NULL).
  # Only sample-list rows missing from the export are left out before import.
  sn_col <- which(hdr == "S/N average")
  evidence <- msdial_annotation_evidence(feat_rows, hdr)
  annot_df <- do.call(standard_annotations, c(list(feature_ids, Metabolite_name = name_vals,
                                                   Adduct_type = adduct_vals, Fill_pct = fill_vals,
                                                   SN_average = if (length(sn_col) == 1) parse_num(feat_rows[[sn_col]]) else NA_real_),
                                              evidence))

  invisible(list(mode = mode_name, annotations = annot_df, detected = NULL, excluded = smp$excluded))
}

# 2. Sample metadata from the file names (see the top of this file).
samples_from_file_names <- function(hdr, qc_rules) {
  sample_idx <- which(grepl(MSDIAL_DATE_PREFIX, hdr))
  sample_fns <- hdr[sample_idx]

  parse_fn <- function(fn) {
    # Capture: date, batch, everything between batch and POS/NEG, polarity
    prefix_pat <- "^(\\d{4}-\\d{2}-\\d{2})_([^_]+)_(.+?)_(POS|NEG)_"
    m_pre <- regmatches(fn, regexec(prefix_pat, fn, perl = TRUE))[[1]]
    if (length(m_pre) < 5) {
      message("WARNING: Could not parse filename: ", fn)
      return(list(date = NA, batch = NA, column = NA, polarity = NA,
                  is_mse = FALSE, is_ms2 = FALSE, name = fn, injection_order = NA_integer_))
    }

    middle   <- m_pre[4]  # e.g. "RP", "RP_MSe", "RP_MSe_MSe"
    is_mse   <- grepl("MSe", middle, ignore.case = TRUE)
    is_ms2   <- grepl("MS2", middle, ignore.case = TRUE)
    col_type <- strsplit(middle, "_")[[1]][1]  # assumes the column type comes first

    remainder <- sub(prefix_pat, "", fn)  # NAME_..._INJORDER[SUFFIX]
    tokens    <- strsplit(remainder, "_")[[1]]
    last      <- tail(tokens, 1)
    inj_digits <- regmatches(last, regexpr("^\\d+", last))

    if (length(inj_digits) > 0 && nchar(inj_digits) > 0) {
      inj_order <- as.integer(inj_digits)
      name      <- paste(tokens[-length(tokens)], collapse = "_")
    } else {
      # Last token has no leading digits (a suffix): try the token before it
      prev <- tokens[length(tokens) - 1]
      inj_digits2 <- regmatches(prev, regexpr("^\\d+", prev))
      if (length(inj_digits2) > 0 && nchar(inj_digits2) > 0) {
        inj_order <- as.integer(inj_digits2)
        name      <- paste(tokens[seq_len(length(tokens) - 2)], collapse = "_")
      } else {
        warning("Could not extract injection order from: ", fn)
        inj_order <- NA_integer_
        name      <- remainder
      }
    }

    list(date            = m_pre[2],
         batch           = m_pre[3],
         column          = col_type,
         polarity        = m_pre[5],
         is_mse          = is_mse,
         is_ms2          = is_ms2,
         name            = name,
         injection_order = inj_order)
  }

  parsed <- lapply(sample_fns, parse_fn)

  # MSe/MS2 come from the middle of the file name (between batch and
  # POS/NEG), so they are not in the configurable name rules.
  classify_qc <- function(name, is_mse = FALSE, is_ms2 = FALSE, rules = DEFAULT_SAMPLE_TYPE_RULES) {
    if (is_mse) return("MSe")
    if (is_ms2) return("MS2")
    for (r in rules) {
      if (grepl(r$pattern, name, ignore.case = TRUE)) return(r$type)
    }
    "Sample"
  }

  sample_id  <- sapply(parsed, `[[`, "name")
  inj_order  <- sapply(parsed, `[[`, "injection_order")
  qc         <- sapply(parsed, function(p) classify_qc(p$name, p$is_mse, p$is_ms2, rules = qc_rules))
  batch      <- sapply(parsed, function(p) p$batch)

  # Original_name is BATCH_NAME, so names like sQC01 are unique across
  # batches. A name repeated within a batch (a re-injection) also gets its
  # injection number.
  sample_id_unique <- paste0(batch, "_", sample_id)
  dup <- sample_id_unique %in% sample_id_unique[duplicated(sample_id_unique)]
  if (any(dup)) {
    message("NOTE: ", sum(dup), " sample name(s) repeat within a batch (re-injections?) -- ",
            "appending the injection number to keep them unique: ",
            paste(unique(sample_id_unique[dup]), collapse = ", "))
    sample_id_unique[dup] <- paste0(sample_id_unique[dup], "_inj", inj_order[dup])
    sample_id_unique <- make.unique(sample_id_unique)
  }

  # One run order across all batches, by acquisition date (global_run_order())
  dates           <- sapply(parsed, `[[`, "date")
  run_order <- global_run_order(batch, inj_order, batch_date = dates)

  non_mse_parsed <- parsed[!sapply(parsed, `[[`, "is_mse")]
  col_type  <- unique(na.omit(sapply(non_mse_parsed, `[[`, "column")))[1]
  pol_lower <- unique(na.omit(sapply(non_mse_parsed, function(p) tolower(p$polarity))))[1]
  message("==> Sample info from the file names: ", length(sample_idx), " sample(s) in ",
          length(unique(batch)), " batch(es)")
  list(idx = sample_idx, original_name = sample_id_unique, qc = unname(qc), batch = unname(batch),
       run_order = run_order, col_type = col_type, pol_lower = pol_lower, excluded = no_exclusions())
}

# Sample type as written in a list or MSDIAL's File type row -> internal type
# (case-insensitive); NA if unknown. MSDIAL's "Standard" is a system
# suitability injection, not a study sample.
lookup_sample_type <- function(x) {
  map <- c(SAMPLE_TYPE_MAP, Standard = "SST")
  unname(map[match(tolower(trimws(x)), tolower(names(map)))])
}

# 1. Sample metadata from a sample list. Rows whose name isn't a column of the
# export (e.g. a list shared by POS and NEG) are left out and recorded.
samples_from_list <- function(path, hdr, column, polarity) {
  sl <- if (grepl("\\.csv$", path, ignore.case = TRUE))
          read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")
        else read.xlsx(path)
  names(sl) <- tolower(trimws(names(sl)))
  need <- c("name", "type", "batch", "injection_order")
  if (length(setdiff(need, names(sl))))
    stop("IN_SAMPLE_LIST needs the columns ", paste(need, collapse = ", "), "; missing: ",
         paste(setdiff(need, names(sl)), collapse = ", "))
  sl[need] <- lapply(sl[need], function(x) trimws(as.character(x)))
  sl <- sl[!is.na(sl$name) & nzchar(sl$name), need]
  if (anyDuplicated(sl$name))
    stop("IN_SAMPLE_LIST: each name must be listed once; repeated: ",
         paste(unique(sl$name[duplicated(sl$name)]), collapse = ", "))
  type <- lookup_sample_type(sl$type)
  if (anyNA(type))
    stop("IN_SAMPLE_LIST: unknown type(s) ", paste(unique(sl$type[is.na(type)]), collapse = ", "),
         "; use one of ", paste(c(names(SAMPLE_TYPE_MAP), "Standard"), collapse = ", "))
  inj <- suppressWarnings(as.numeric(sl$injection_order))
  bad <- is.na(inj) | is.na(sl$batch) | !nzchar(sl$batch)
  if (any(bad))
    stop("IN_SAMPLE_LIST: every row needs a batch and a numeric injection_order; check: ",
         paste(head(sl$name[bad], 10), collapse = ", "))
  found <- sl$name %in% hdr
  if (!any(found))
    stop("No name in IN_SAMPLE_LIST matches a column header of the MSDIAL export. List: ",
         paste(head(sl$name, 3), collapse = ", "), "; export: ",
         paste(head(setdiff(hdr, ""), 3), collapse = ", "), ", ...")
  excluded <- no_exclusions()
  if (!all(found)) {
    message("==> ", sum(!found), " IN_SAMPLE_LIST row(s) have no column in the MSDIAL export and are skipped: ",
            paste(head(sl$name[!found], 10), collapse = ", "), if (sum(!found) > 10) ", ..." else "")
    excluded <- data.frame(sample_label = sl$name[!found], sample_type = sl$type[!found], type = type[!found],
                           batch_plate = sl$batch[!found], reason = "not in the MSDIAL export",
                           stringsAsFactors = FALSE)
  }
  # Samples in the export's column order, whatever the list's order
  k <- which(found)[order(match(sl$name[found], hdr))]
  message("==> Sample info from IN_SAMPLE_LIST: ", length(k), " sample(s) in ",
          length(unique(sl$batch[k])), " batch(es)")
  list(idx = match(sl$name[k], hdr), original_name = sl$name[k], qc = type[k], batch = sl$batch[k],
       run_order = sheet_run_order(sl$batch[k], inj[k]),
       col_type = column, pol_lower = tolower(polarity), excluded = excluded)
}

# 3. Sample metadata from MSDIAL's rows above the header: a label cell
# ("File type", "Injection order", "Batch ID") with one value per sample
# column to its right. Sample columns are those with an injection order (the
# class average/stdev columns have none). NULL if the rows aren't there.
samples_from_header_rows <- function(raw, hdr_idx, hdr, column, polarity) {
  if (hdr_idx < 2) return(NULL)
  top <- raw[seq_len(hdr_idx - 1), , drop = FALSE]
  cells <- tolower(trimws(as.matrix(top)))
  where <- function(label) { w <- which(cells == label, arr.ind = TRUE); if (nrow(w)) w[1, ] else NULL }
  ft <- where("file type"); io <- where("injection order"); bt <- where("batch id")
  if (is.null(ft) || is.null(io) || is.null(bt) || io[2] >= ncol(raw)) return(NULL)
  value <- function(at, cols) trimws(as.character(unlist(top[at[1], cols])))
  right <- seq(io[2] + 1, ncol(raw))
  inj   <- suppressWarnings(as.numeric(value(io, right)))
  idx   <- right[!is.na(inj)]; inj <- inj[!is.na(inj)]
  if (!length(idx)) return(NULL)
  type  <- lookup_sample_type(value(ft, idx))
  if (anyNA(type))
    stop("MSDIAL File type row: unknown type(s) ", paste(unique(value(ft, idx)[is.na(type)]), collapse = ", "))
  batch <- value(bt, idx)
  if (!any(type == "QC"))
    stop("The MSDIAL export's File type row has no QC, so its sample info looks unset. Set the file ",
         "types, injection order and batches in MSDIAL before exporting, or give a sample list (IN_SAMPLE_LIST).")
  message("==> Sample info from the MSDIAL export's File type / Injection order / Batch ID rows: ",
          length(idx), " sample(s) in ", length(unique(batch)), " batch(es), ",
          paste(names(table(type)), table(type), sep = " ", collapse = ", "))
  list(idx = idx, original_name = hdr[idx], qc = type, batch = batch, run_order = sheet_run_order(batch, inj),
       col_type = column, pol_lower = tolower(polarity), excluded = no_exclusions())
}
