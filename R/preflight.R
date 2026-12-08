# ─────────────────────────────────────────────────────────────────────────────
# Preflight validation
#
# Validates configuration and inputs before the slow MSDIAL conversion/import
# steps. All problems are collected and reported together, so a typo'd env
# var fails in seconds with a clear message instead of after minutes of
# processing.
# ─────────────────────────────────────────────────────────────────────────────

# Correction-method vocabulary (VALID_DRIFT_METHODS/VALID_BASES/
# VALID_BATCH_METHODS/ATOMIC_BATCH_METHODS) and "drift:basis:batch" spec
# parsing/legality checks live in R/method_spec.R, sourced before this file.

# Appends a range-check error for `value` to `problems` if invalid.
# NA is reported as an error unless allow_na = TRUE (used for parameters
# that are NA when the corresponding feature is disabled).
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

# Vector version for comma-separated parameter lists (e.g. AUTO_LOESS_SPANS):
# each element is range-checked individually via check_numeric(); an empty
# or all-NA vector (e.g. from a malformed/empty env var) is its own error,
# since check_numeric() alone can't tell "no candidates" from "one bad one".
check_numeric_list <- function(problems, name, values, min = NULL, max = NULL) {
  if (length(values) == 0 || all(is.na(values))) {
    problems <- c(problems, paste0(name, " must be a non-empty comma-separated list of numbers"))
    return(problems)
  }
  for (v in values) problems <- check_numeric(problems, name, v, min = min, max = max)
  problems
}

# Like check_numeric_list(), but an empty vector is valid -- used for optional
# per-feature CV-search grids (LOESS_QC_CV_SPANS, HUBER_QC_CV_KS) where
# leaving the value unset keeps the existing fixed-span/k behaviour unchanged
# rather than being an error.
check_numeric_list_optional <- function(problems, name, values, min = NULL, max = NULL) {
  if (length(values) == 0) return(problems)
  if (all(is.na(values))) {
    problems <- c(problems, paste0(name, " must be a comma-separated list of numbers, or empty to disable"))
    return(problems)
  }
  for (v in values) problems <- check_numeric(problems, name, v, min = min, max = max)
  problems
}

# Appends an error to `problems` if `value` (a raw config/env-var string) is
# not "auto", "true", or "false" (case-insensitive) -- the three valid states
# for COMBAT_MEAN_ONLY / COMBAT_PAR_PRIOR (see combat_correct() in
# R/correction_methods.R).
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

# Like check_numeric_list(), but each element may also be NA, representing
# "auto" rather than an invalid value -- used for WAVEICA_K, where NA is
# parse_waveica_k_list()'s own sentinel for "2 x n_batches" (notame-workflow.r),
# not a parsing failure.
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
                                  in_sample_qc = "", qc_min_injection_ratio = 0.35,
                                  sample_min_injection_ratio = 0.2,
                                  project_folder, column, polarity,
                                  correction_methods, normalization,
                                  qc_detection_limit, sample_detection_limit,
                                  low_int_filter_frac, low_int_percentile,
                                  min_qc_sample_detection, min_sample_detection, min_batch_detection,
                                  min_batch_detection_frac, min_batch_pass_frac,
                                  batch_missing_mad_k = 2.5, max_batch_removed_frac = 1,
                                  min_batch_samples = 10L, batch_qc_remove = TRUE,
                                  qc_outlier_mad_k, qc_outlier_min_n,
                                  rsd_threshold, d_ratio_threshold = 0.5, qc_reference = "QC", ruv_k, serrf_num, loess_qc_span,
                                  loess_sample_span, drift_sample_min_obs,
                                  drift_min_qc_per_batch, drift_min_qc_nonlinear = 8L,
                                  drift_min_ltqc_validate, drift_min_qc_coverage,
                                  auto_loess_spans, auto_huber_ks, auto_spline_spars,
                                  auto_sample_loess_spans, auto_sample_huber_ks, auto_sample_spline_spars,
                                  auto_min_qc_per_batch, auto_min_ltqc_validate, auto_min_cv_obs,
                                  auto_min_improvement,
                                  huber_qc_k, huber_sample_k, sva_n_sv,
                                  spline_qc_spar, spline_sample_spar,
                                  loess_qc_cv_spans, huber_qc_cv_ks, spline_qc_cv_spars,
                                  waveica_alpha, waveica_cutoff, waveica_k,
                                  waveica_v1_k, waveica_v1_t, waveica_v1_t2, waveica_v1_alpha,
                                  combat_mean_only, combat_par_prior,
                                  blank_ratio, low_int_filter, qc_rsd_filter,
                                  save_pre_correction_plots,
                                  force_reconvert = FALSE, drift_hybrid_validate = TRUE,
                                  n_cores = 1L, seed = 42L, impute_ntree = 100L, impute_maxiter = 10L,
                                  config_file = "", raw_sample_type_rules = NULL) {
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

  # Correction methods: each CORRECTION_METHODS entry is a "drift:basis:batch"
  # spec (see R/method_spec.R) -- parse and legality-check every one so a
  # typo'd or illegal spec is reported here, alongside everything else,
  # rather than failing mid-run in the dispatch loop.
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

  # Numeric parameters: required fractions (0-1)
  problems <- check_numeric(problems, "QC_DETECTION_LIMIT",      qc_detection_limit,      min = 0, max = 1)
  problems <- check_numeric(problems, "SAMPLE_DETECTION_LIMIT",  sample_detection_limit,  min = 0, max = 1)
  problems <- check_numeric(problems, "LOW_INT_FILTER_FRAC",     low_int_filter_frac,     min = 0, max = 1)
  problems <- check_numeric(problems, "LOW_INT_PERCENTILE",      low_int_percentile,      min = 0, max = 1)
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

  # Numeric parameters: required integers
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
  problems <- check_numeric(problems, "AUTO_MIN_QC_PER_BATCH",  auto_min_qc_per_batch,  min = 1)
  problems <- check_numeric(problems, "AUTO_MIN_LTQC_VALIDATE", auto_min_ltqc_validate, min = 2)
  problems <- check_numeric(problems, "AUTO_MIN_CV_OBS",        auto_min_cv_obs,        min = 4)
  problems <- check_numeric(problems, "AUTO_MIN_IMPROVEMENT",   auto_min_improvement,   min = 0, max = 1)
  problems <- check_numeric(problems, "HUBER_QC_K",     huber_qc_k,     min = 0)
  problems <- check_numeric(problems, "HUBER_SAMPLE_K", huber_sample_k, min = 0)
  problems <- check_numeric(problems, "SVA_N_SV", sva_n_sv, min = 0, allow_na = TRUE)
  problems <- check_numeric_list_optional(problems, "LOESS_QC_CV_SPANS", loess_qc_cv_spans, min = 0, max = 1)
  problems <- check_numeric_list_optional(problems, "HUBER_QC_CV_KS",    huber_qc_cv_ks,    min = 0)
  problems <- check_numeric_list_optional(problems, "SPLINE_QC_CV_SPARS", spline_qc_cv_spars, min = 0)
  problems <- check_numeric_list(problems, "WAVEICA_ALPHA",  waveica_alpha,  min = 0, max = 1)
  problems <- check_numeric_list(problems, "WAVEICA_CUTOFF", waveica_cutoff, min = 0, max = 1)
  problems <- check_waveica_k_list(problems, "WAVEICA_K", waveica_k, min = 1)
  problems <- check_waveica_k_list(problems, "WAVEICA_V1_K",     waveica_v1_k,     min = 1)
  problems <- check_numeric_list(problems, "WAVEICA_V1_T",       waveica_v1_t,     min = 0, max = 1)
  problems <- check_numeric(problems, "WAVEICA_V1_T2",           waveica_v1_t2,    min = 0, max = 1)
  problems <- check_numeric_list(problems, "WAVEICA_V1_ALPHA",   waveica_v1_alpha, min = 0, max = 1)

  # combat and limma run through HarmonizR (see harmonize_batches()).
  batch_used <- vapply(strsplit(correction_methods, ":"), function(x) x[length(x)], "")
  if (any(batch_used %in% c("combat", "limma")) && !requireNamespace("HarmonizR", quietly = TRUE))
    problems <- c(problems, "batch=combat/limma need the HarmonizR package (Bioconductor), which is not installed")

  # QC_REFERENCE = ltQC: sQC pools are made per batch, so sQC can't be the
  # study-wide reference anywhere.
  problems <- check_one_of(problems, "QC_REFERENCE", qc_reference, c("QC", "ltQC"))
  if (identical(qc_reference, "ltQC")) {
    batch_methods <- vapply(strsplit(correction_methods, ":"), function(x) x[length(x)], "")
    anchored <- intersect(batch_methods, c("pmp_qcrsc", "batchcorr"))
    if (length(anchored) > 0)
      message("WARNING: ", paste(anchored, collapse = ", "), " align batches on sQC. With QC_REFERENCE=ltQC ",
              "(pools made per batch) that only equalises batch means, like combat -- it is not anchored ",
              "to a common reference.")
  }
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

  if (length(problems) > 0) {
    stop("Preflight checks failed (", length(problems), "):\n  - ",
         paste(problems, collapse = "\n  - "), call. = FALSE)
  }

  message("==> Preflight checks passed")
  invisible(TRUE)
}
