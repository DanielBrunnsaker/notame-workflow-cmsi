# ─────────────────────────────────────────────────────────────────────────────
# msdial_to_notame(): converts an MSDIAL alignment export to the notame Excel
# format. Returns the shared converter result (R/notame_format.R).
#
# All sample metadata comes from the file name in each sample column header:
#   YYYY-MM-DD_BATCH_COLUMN_POLARITY_NAME_INJORDER[SUFFIX]
# Batch is the whole BATCH token (e.g. "B1-2W4"); the sample type comes from
# NAME via the sample-type rules (R/config.R).
# ─────────────────────────────────────────────────────────────────────────────
msdial_to_notame <- function(in_xlsx, out_xlsx, sample_type_rules = NULL) {
  qc_rules <- if (is.null(sample_type_rules)) DEFAULT_SAMPLE_TYPE_RULES else sample_type_rules

  raw <- read.xlsx(in_xlsx, sheet = 1, colNames = FALSE, rowNames = FALSE)

  # The MSDIAL header row has "Alignment ID" in column 1
  hdr_idx <- which(sapply(raw[[1]], function(x)
    trimws(as.character(x)) == "Alignment ID"))
  if (length(hdr_idx) != 1)
    stop("Expected exactly one 'Alignment ID' row; found ", length(hdr_idx))
  hdr <- as.character(unlist(raw[hdr_idx, ]))

  # Sample columns are the ones headed by a date
  is_sample  <- grepl("^\\d{4}-\\d{2}-\\d{2}_", hdr)
  sample_idx <- which(is_sample)
  if (length(sample_idx) == 0)
    stop("No sample columns found. Expected column headers starting with YYYY-MM-DD_")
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

  # An MSDIAL export doesn't say which values are gap-filled (detected = NULL),
  # and nothing is left out before import.
  sn_col <- which(hdr == "S/N average")
  annot_df <- standard_annotations(feature_ids, metabolite_name = name_vals, adduct_type = adduct_vals,
                                   fill_pct = fill_vals,
                                   sn_average = if (length(sn_col) == 1) parse_num(feat_rows[[sn_col]]) else NA_real_)

  invisible(list(mode = mode_name, annotations = annot_df, detected = NULL, excluded = no_exclusions()))
}
