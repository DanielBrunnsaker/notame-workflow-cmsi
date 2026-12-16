# ─────────────────────────────────────────────────────────────────────────────
# Preflight validation: checks configuration and inputs before the slow
# conversion and import, and reports all problems together, so a typo fails
# in seconds rather than after minutes. Method spec checks: R/method_spec.R.
# ─────────────────────────────────────────────────────────────────────────────

# Appends a range-check error for `value` to `problems` if invalid. NA is an
# error unless allow_na (for parameters that are NA when disabled).
check_numeric <- function(problems, name, value, min = NULL, max = NULL, allow_na = FALSE) {
  if (is.na(value)) {
    if (!allow_na) problems <- c(problems, paste0(name, " is not a valid number"))
    return(problems)
  }
  if (!is.null(min) && value < min)
    problems <- c(problems, paste0(name, " (", value, ") must be >= ", min))
  if (!is.null(max) && value > max)
    problems <- c(problems, paste0(name, " (", value, ") must be <= ", max))
  problems
}

# check_numeric() for each element of a comma-separated list. An empty or
# all-NA list (e.g. a malformed env var) is its own error.
check_numeric_list <- function(problems, name, values, min = NULL, max = NULL) {
  if (length(values) == 0 || all(is.na(values))) {
    problems <- c(problems, paste0(name, " must be a non-empty comma-separated list of numbers"))
    return(problems)
  }
  for (v in values) problems <- check_numeric(problems, name, v, min = min, max = max)
  problems
}

# Like check_numeric_list(), but empty is valid (= off), for the optional
# per-feature CV grids.
check_numeric_list_optional <- function(problems, name, values, min = NULL, max = NULL) {
  if (length(values) == 0) return(problems)
  if (all(is.na(values))) {
    problems <- c(problems, paste0(name, " must be a comma-separated list of numbers, or empty to disable"))
    return(problems)
  }
  for (v in values) problems <- check_numeric(problems, name, v, min = min, max = max)
  problems
}

# Appends an error unless the raw string `value` is auto, true or false (any
# case), as COMBAT_MEAN_ONLY / COMBAT_PAR_PRIOR need (see combat_correct()).
check_tri_logical <- function(problems, name, value) {
  if (!tolower(value) %in% c("auto", "true", "false"))
    problems <- c(problems, paste0(name, " must be 'auto', 'TRUE', or 'FALSE', got: '", value, "'"))
  problems
}

# Appends an error if `value` isn't (case-insensitively) one of `choices`.
check_one_of <- function(problems, name, value, choices) {
  if (!tolower(value) %in% tolower(choices))
    problems <- c(problems, paste0(name, " must be one of: ", paste(choices, collapse = ", "),
                                    "; got '", value, "'"))
  problems
}

# Like check_numeric_list(), but NA elements are valid: NA is how
# parse_waveica_k_list() (notame-workflow.r) encodes "auto".
check_waveica_k_list <- function(problems, name, values, min = NULL) {
  if (length(values) == 0) {
    problems <- c(problems, paste0(name, " must be a non-empty comma-separated list (numbers and/or 'auto')"))
    return(problems)
  }
  for (v in values) {
    if (is.na(v)) next  # "auto" -- always valid
    problems <- check_numeric(problems, name, v, min = min)
  }
  problems
}

run_preflight_checks <- function(input_mode, in_xlsx, in_feature_table, in_sample_sheet, in_detected_table = "",
                                  in_sample_list = "",
                                  in_sample_qc = "", qc_min_injection_ratio = 0.35,
                                  sample_min_injection_ratio = 0.2,
                                  project_folder, column, polarity,
                                  correction_methods, normalization,
                                  qc_detection_limit, sample_detection_limit,
                                  min_qc_sample_detection, min_sample_detection, min_batch_detection,
                                  min_batch_detection_frac, min_batch_pass_frac,
                                  batch_missing_mad_k = 5, max_batch_removed_frac = 1,
                                  min_batch_samples = 10L, batch_qc_remove = TRUE,
                                  qc_outlier_mad_k, qc_outlier_min_n,
                                  rsd_threshold, d_ratio_threshold = 0.5, qc_reference = "QC", ruv_k, serrf_num, loess_qc_span,
                                  loess_sample_span, drift_sample_min_obs,
                                  drift_min_qc_per_batch, drift_min_qc_nonlinear = 8L,
                                  drift_min_ltqc_validate, drift_min_qc_coverage,
                                  auto_loess_spans, auto_huber_ks, auto_spline_spars,
                                  auto_sample_loess_spans, auto_sample_huber_ks, auto_sample_spline_spars,
                                  auto_min_cv_obs, auto_min_improvement,
                                  huber_qc_k, huber_sample_k,
                                  spline_qc_spar, spline_sample_spar,
                                  loess_qc_cv_spans, huber_qc_cv_ks, spline_qc_cv_spars,
                                  waveica_k, waveica_t, waveica_alpha,
                                  combat_mean_only, combat_par_prior,
                                  blank_ratio, low_int_filter, qc_rsd_filter,
                                  save_pre_correction_plots,
                                  force_reconvert = FALSE, drift_hybrid_validate = TRUE,
                                  n_cores = 1L, seed = 42L, impute_ntree = 100L, impute_maxiter = 10L,
                                  qc_holdout_folds = 0L, config_file = "", raw_sample_type_rules = NULL) {
  problems <- character(0)

  # Config file
  if (config_file != "") {
    if (!file.exists(config_file)) {
      problems <- c(problems, paste0("CONFIG_FILE does not exist: ", config_file))
    } else if (is.null(tryCatch(yaml::read_yaml(config_file), error = function(e) NULL))) {
      problems <- c(problems, paste0("CONFIG_FILE could not be parsed as YAML: ", config_file))
    }
  }

  # sample_type_rules (raw, as read from YAML — list of pattern/type pairs)
  for (i in seq_along(raw_sample_type_rules)) {
    r <- raw_sample_type_rules[[i]]
    pattern <- r$pattern
    type    <- r$type
    if (is.null(pattern) || is.null(type) ||
        nchar(trimws(as.character(pattern))) == 0 || nchar(trimws(as.character(type))) == 0) {
      problems <- c(problems, paste0("sample_type_rules[", i, "] needs a non-empty 'pattern' and 'type'"))
      next
    }
    if (inherits(tryCatch(grepl(pattern, ""), error = function(e) e), "error"))
      problems <- c(problems, paste0("sample_type_rules[", i, "] has an invalid regex pattern: '", pattern, "'"))
  }

  # Input/output paths
  if (input_mode == "msdial") {
    if (!file.exists(in_xlsx)) {
      problems <- c(problems, paste0("IN_XLSX does not exist: ", in_xlsx))
    } else if (!grepl("\\.xlsx$", in_xlsx, ignore.case = TRUE)) {
      problems <- c(problems, paste0("IN_XLSX must be an .xlsx file: ", in_xlsx))
    }
    if (in_sample_list != "") {
      if (!file.exists(in_sample_list)) {
        problems <- c(problems, paste0("IN_SAMPLE_LIST does not exist: ", in_sample_list))
      } else if (!grepl("\\.(xlsx|csv)$", in_sample_list, ignore.case = TRUE)) {
        problems <- c(problems, paste0("IN_SAMPLE_LIST must be an .xlsx or .csv file: ", in_sample_list))
      }
    }
  } else if (input_mode == "xcms") {
    if (!file.exists(in_feature_table)) {
      problems <- c(problems, paste0("IN_FEATURE_TABLE does not exist: ", in_feature_table))
    } else if (!grepl("\\.csv$", in_feature_table, ignore.case = TRUE)) {
      problems <- c(problems, paste0("IN_FEATURE_TABLE must be a .csv file: ", in_feature_table))
    }
    if (!file.exists(in_sample_sheet)) {
      problems <- c(problems, paste0("IN_SAMPLE_SHEET does not exist: ", in_sample_sheet))
    } else if (!grepl("\\.xlsx$", in_sample_sheet, ignore.case = TRUE)) {
      problems <- c(problems, paste0("IN_SAMPLE_SHEET must be an .xlsx file: ", in_sample_sheet))
    }
    if (in_detected_table != "") {
      if (!file.exists(in_detected_table)) {
        problems <- c(problems, paste0("IN_DETECTED_TABLE does not exist: ", in_detected_table))
      } else if (!grepl("\\.csv$", in_detected_table, ignore.case = TRUE)) {
        problems <- c(problems, paste0("IN_DETECTED_TABLE must be a .csv file: ", in_detected_table))
      }
    }
    if (in_sample_qc != "") {
      if (!file.exists(in_sample_qc)) {
        problems <- c(problems, paste0("IN_SAMPLE_QC does not exist: ", in_sample_qc))
      } else if (!grepl("\\.csv$", in_sample_qc, ignore.case = TRUE)) {
        problems <- c(problems, paste0("IN_SAMPLE_QC must be a .csv file: ", in_sample_qc))
      }
    }
  }

  if (!dir.exists(project_folder)) {
    ok <- tryCatch({ dir.create(project_folder, recursive = TRUE); dir.exists(project_folder) },
                   error = function(e) FALSE)
    if (!ok)
      problems <- c(problems, paste0("PROJECT_FOLDER does not exist and could not be created: ", project_folder))
  }

  # Required identifiers
  if (is.na(column) || column == "")
    problems <- c(problems, "COLUMN is empty")
  if (!polarity %in% c("POS", "NEG"))
    problems <- c(problems, paste0("POLARITY must be 'POS' or 'NEG', got: '", polarity, "'"))

  # Correction methods: check every spec here, so a bad one fails up front
  # rather than mid-run.
  for (spec in correction_methods) {
    parsed <- parse_correction_method_spec(spec)
    if (!is.list(parsed)) {
      problems <- c(problems, parsed)
    } else {
      problems <- c(problems, check_method_spec_legality(parsed, spec_label = spec))
    }
  }

  # Normalisation
  if (!normalization %in% c("none", "pqn"))
    problems <- c(problems, paste0("NORMALIZATION must be 'none' or 'pqn', got: '", normalization, "'"))

  # Numeric parameters
  problems <- check_numeric(problems, "QC_DETECTION_LIMIT",      qc_detection_limit,      min = 0, max = 1)
  problems <- check_numeric(problems, "SAMPLE_DETECTION_LIMIT",  sample_detection_limit,  min = 0, max = 1)
  problems <- check_numeric(problems, "MIN_QC_SAMPLE_DETECTION", min_qc_sample_detection, min = 0, max = 1)
  problems <- check_numeric(problems, "MIN_SAMPLE_DETECTION",    min_sample_detection,    min = 0, max = 1)
  problems <- check_numeric(problems, "QC_MIN_INJECTION_RATIO",      qc_min_injection_ratio,      min = 0, max = 1)
  problems <- check_numeric(problems, "SAMPLE_MIN_INJECTION_RATIO",  sample_min_injection_ratio,  min = 0, max = 1)
  problems <- check_numeric(problems, "QC_OUTLIER_MAD_K", qc_outlier_mad_k, min = 0)
  problems <- check_numeric(problems, "QC_OUTLIER_MIN_N", qc_outlier_min_n, min = 1)
  problems <- check_numeric(problems, "RSD_THRESHOLD",           rsd_threshold,           min = 0)
  problems <- check_numeric(problems, "D_RATIO_THRESHOLD",       d_ratio_threshold,       min = 0)
  problems <- check_numeric(problems, "LOESS_QC_SPAN",           loess_qc_span,           min = 0, max = 1)
  problems <- check_numeric(problems, "LOESS_SAMPLE_SPAN",       loess_sample_span,       min = 0, max = 1)
  problems <- check_numeric(problems, "SPLINE_QC_SPAR",          spline_qc_spar,          min = 0)
  problems <- check_numeric(problems, "SPLINE_SAMPLE_SPAR",      spline_sample_spar,      min = 0)
  problems <- check_numeric(problems, "MIN_BATCH_DETECTION",    min_batch_detection,    min = 0)
  problems <- check_numeric(problems, "MIN_BATCH_DETECTION_FRAC", min_batch_detection_frac, min = 0, max = 1)
  problems <- check_numeric(problems, "MIN_BATCH_PASS_FRAC",    min_batch_pass_frac,    min = 0, max = 1)
  problems <- check_numeric(problems, "BATCH_MISSING_MAD_K",    batch_missing_mad_k,    min = 0)
  problems <- check_numeric(problems, "MAX_BATCH_REMOVED_FRAC", max_batch_removed_frac, min = 0, max = 1)
  problems <- check_numeric(problems, "MIN_BATCH_SAMPLES",      min_batch_samples,      min = 0)
  problems <- check_numeric(problems, "RUV_K",                  ruv_k,                  min = 1)
  problems <- check_numeric(problems, "SERRF_NUM",               serrf_num,              min = 1)
  problems <- check_numeric(problems, "DRIFT_SAMPLE_MIN_OBS",    drift_sample_min_obs,   min = 4)
  problems <- check_numeric(problems, "DRIFT_MIN_QC_PER_BATCH",  drift_min_qc_per_batch, min = 1)
  problems <- check_numeric(problems, "DRIFT_MIN_QC_NONLINEAR",  drift_min_qc_nonlinear, min = 0)
  problems <- check_numeric(problems, "DRIFT_MIN_QC_COVERAGE",   drift_min_qc_coverage,  min = 0, max = 1)
  problems <- check_numeric(problems, "DRIFT_MIN_LTQC_VALIDATE", drift_min_ltqc_validate, min = 2)
  problems <- check_numeric_list(problems, "AUTO_LOESS_SPANS",        auto_loess_spans,        min = 0, max = 1)
  problems <- check_numeric_list(problems, "AUTO_HUBER_KS",           auto_huber_ks,           min = 0)
  problems <- check_numeric_list(problems, "AUTO_SPLINE_SPARS",       auto_spline_spars,       min = 0)
  problems <- check_numeric_list(problems, "AUTO_SAMPLE_LOESS_SPANS", auto_sample_loess_spans, min = 0, max = 1)
  problems <- check_numeric_list(problems, "AUTO_SAMPLE_HUBER_KS",    auto_sample_huber_ks,    min = 0)
  problems <- check_numeric_list(problems, "AUTO_SAMPLE_SPLINE_SPARS", auto_sample_spline_spars, min = 0)
  problems <- check_numeric(problems, "AUTO_MIN_CV_OBS",        auto_min_cv_obs,        min = 4)
  problems <- check_numeric(problems, "AUTO_MIN_IMPROVEMENT",   auto_min_improvement,   min = 0, max = 1)
  problems <- check_numeric(problems, "HUBER_QC_K",     huber_qc_k,     min = 0)
  problems <- check_numeric(problems, "HUBER_SAMPLE_K", huber_sample_k, min = 0)
  problems <- check_numeric_list_optional(problems, "LOESS_QC_CV_SPANS", loess_qc_cv_spans, min = 0, max = 1)
  problems <- check_numeric_list_optional(problems, "HUBER_QC_CV_KS",    huber_qc_cv_ks,    min = 0)
  problems <- check_numeric_list_optional(problems, "SPLINE_QC_CV_SPARS", spline_qc_cv_spars, min = 0)
  problems <- check_waveica_k_list(problems, "WAVEICA_K",   waveica_k,     min = 1)
  problems <- check_numeric_list(problems, "WAVEICA_T",     waveica_t,     min = 0, max = 1)
  problems <- check_numeric_list(problems, "WAVEICA_ALPHA", waveica_alpha, min = 0, max = 1)

  # combat and limma run through HarmonizR (see harmonize_batches()).
  batch_used <- vapply(strsplit(correction_methods, ":"), function(x) x[length(x)], "")
  if ("tiger" %in% batch_used && !requireNamespace("TIGERr", quietly = TRUE))
    problems <- c(problems, "batch=tiger needs the TIGERr package (CRAN), which is not installed")
  if (any(batch_used %in% c("combat", "limma")) && !requireNamespace("HarmonizR", quietly = TRUE))
    problems <- c(problems, "batch=combat/limma need the HarmonizR package (Bioconductor), which is not installed")

  # QC_REFERENCE = ltQC: sQC pools are made per batch, so sQC can't be the
  # study-wide reference anywhere.
  problems <- check_one_of(problems, "QC_REFERENCE", qc_reference, c("QC", "ltQC"))
  problems <- c(problems, design_problems(correction_methods, qc_reference))
  problems <- check_tri_logical(problems, "COMBAT_MEAN_ONLY", combat_mean_only)
  problems <- check_tri_logical(problems, "COMBAT_PAR_PRIOR", combat_par_prior)

  # Numeric parameters: optional (NA means disabled)
  problems <- check_numeric(problems, "BLANK_RATIO",    blank_ratio,    min = 0,           allow_na = TRUE)
  problems <- check_numeric(problems, "LOW_INT_FILTER", low_int_filter, min = 0,           allow_na = TRUE)
  problems <- check_numeric(problems, "QC_RSD_FILTER",  qc_rsd_filter,  min = 0, max = 1,   allow_na = TRUE)

  # Logical parameters
  if (is.na(save_pre_correction_plots)) problems <- c(problems, "SAVE_PRE_CORRECTION_PLOTS must be TRUE or FALSE")
  if (is.na(force_reconvert))           problems <- c(problems, "FORCE_RECONVERT must be TRUE or FALSE")
  if (is.na(drift_hybrid_validate))     problems <- c(problems, "DRIFT_HYBRID_VALIDATE must be TRUE or FALSE")
  if (is.na(batch_qc_remove))           problems <- c(problems, "BATCH_QC_REMOVE must be TRUE or FALSE")

  # Runtime
  problems <- check_numeric(problems, "N_CORES", n_cores, min = 1)
  problems <- check_numeric(problems, "SEED",    seed)
  problems <- check_numeric(problems, "IMPUTE_NTREE",   impute_ntree,   min = 1)
  problems <- check_numeric(problems, "IMPUTE_MAXITER", impute_maxiter, min = 1)
  if (is.na(qc_holdout_folds) || qc_holdout_folds < 0 || qc_holdout_folds == 1)
    problems <- c(problems, "QC_HOLDOUT_FOLDS must be 0 (off) or at least 2")
  if (isTRUE(qc_holdout_folds > 0) && identical(qc_reference, "ltQC"))
    problems <- c(problems, paste0("QC_HOLDOUT_FOLDS needs QC_REFERENCE=QC: with sQC pools made per batch, ",
                                   "held-out sQC can't be compared across batches. The ltQC are the held-out check there"))

  if (length(problems) > 0) {
    stop("Preflight checks failed (", length(problems), "):\n  - ",
         paste(problems, collapse = "\n  - "), call. = FALSE)
  }

  message("==> Preflight checks passed")
  invisible(TRUE)
}
