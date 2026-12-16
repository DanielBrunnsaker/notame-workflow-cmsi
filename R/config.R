# ─────────────────────────────────────────────────────────────────────────────
# Config file support: an optional YAML file (CONFIG_FILE) with default values
# for any parameter. Env vars take precedence, so one-off Docker overrides
# work; see get_env() in notame-workflow.r.
# ─────────────────────────────────────────────────────────────────────────────

KNOWN_CONFIG_KEYS <- c(
  "IN_XLSX", "IN_SAMPLE_LIST", "IN_FEATURE_TABLE", "IN_SAMPLE_SHEET", "IN_DETECTED_TABLE", "IN_SAMPLE_QC",
  "PROJECT_FOLDER", "FORCE_RECONVERT", "COLUMN", "POLARITY",
  "CORRECTION_METHODS", "QC_DETECTION_LIMIT", "SAMPLE_DETECTION_LIMIT",
  "BLANK_RATIO", "LOW_INT_FILTER",
  "MIN_QC_SAMPLE_DETECTION", "MIN_SAMPLE_DETECTION",
  "QC_MIN_INJECTION_RATIO", "SAMPLE_MIN_INJECTION_RATIO", "QC_OUTLIER_MAD_K", "QC_OUTLIER_MIN_N",
  "BATCH_MISSING_MAD_K", "MAX_BATCH_REMOVED_FRAC", "MIN_BATCH_SAMPLES", "BATCH_QC_REMOVE",
  "MIN_BATCH_DETECTION", "MIN_BATCH_DETECTION_FRAC", "MIN_BATCH_PASS_FRAC", "QC_RSD_FILTER",
  "RSD_THRESHOLD", "D_RATIO_THRESHOLD", "QC_REFERENCE", "QC_HOLDOUT_FOLDS", "RUV_K", "SERRF_NUM", "LOESS_QC_SPAN", "LOESS_SAMPLE_SPAN",
  "SPLINE_QC_SPAR", "SPLINE_SAMPLE_SPAR",
  "DRIFT_SAMPLE_MIN_OBS", "DRIFT_MIN_QC_PER_BATCH", "DRIFT_MIN_QC_NONLINEAR", "DRIFT_MIN_LTQC_VALIDATE", "DRIFT_MIN_QC_COVERAGE",
  "DRIFT_HYBRID_VALIDATE",
  "AUTO_LOESS_SPANS", "AUTO_HUBER_KS", "AUTO_SPLINE_SPARS",
  "AUTO_SAMPLE_LOESS_SPANS", "AUTO_SAMPLE_HUBER_KS", "AUTO_SAMPLE_SPLINE_SPARS",
  "AUTO_MIN_CV_OBS", "AUTO_MIN_IMPROVEMENT",
  "HUBER_QC_K", "HUBER_SAMPLE_K",
  "LOESS_QC_CV_SPANS", "HUBER_QC_CV_KS", "SPLINE_QC_CV_SPARS",
  "WAVEICA_WF", "WAVEICA_K", "WAVEICA_T", "WAVEICA_ALPHA",
  "COMBAT_MEAN_ONLY", "COMBAT_PAR_PRIOR",
  "NORMALIZATION",
  "SAVE_PRE_CORRECTION_PLOTS", "N_CORES", "SEED", "IMPUTE_NTREE", "IMPUTE_MAXITER", "sample_type_rules"
)

# Reads the YAML config as a named list. Values become strings, so get_env()
# treats them like env vars; a YAML list (e.g. CORRECTION_METHODS as bullets)
# is joined with commas. sample_type_rules stays a nested list.
load_config <- function(path) {
  if (!file.exists(path)) stop("CONFIG_FILE not found: ", path)

  cfg <- tryCatch(
    yaml::read_yaml(path),
    error = function(e) stop("Could not parse CONFIG_FILE (", path, "): ", conditionMessage(e))
  )
  if (is.null(cfg)) cfg <- list()

  unknown <- setdiff(names(cfg), KNOWN_CONFIG_KEYS)
  if (length(unknown) > 0)
    warning("CONFIG_FILE has unrecognized key(s), ignoring: ",
            paste(unknown, collapse = ", "), call. = FALSE)

  for (key in setdiff(names(cfg), "sample_type_rules")) {
    val <- cfg[[key]]
    if (length(val) > 1) val <- paste(val, collapse = ",")
    cfg[[key]] <- as.character(val)
  }

  cfg
}

# Built-in sample-type rules for MSDIAL sample names (classify_qc() in
# R/msdial_to_notame.R), tried in order, first match wins. MSe/MS2 are
# detected separately.
DEFAULT_SAMPLE_TYPE_RULES <- list(
  list(pattern = "SST\\d",     type = "SST"),
  list(pattern = "ltQC",       type = "ltQC"),
  list(pattern = "sQC",        type = "QC"),
  list(pattern = "MeOH",       type = "Wash"),
  list(pattern = "SolvBlank",  type = "Blank"),
  list(pattern = "blank",      type = "MatrixBlank"),
  list(pattern = "CondPlasma", type = "Cond")
)

# config$sample_type_rules if given, else the defaults. A config table
# replaces the defaults entirely, so a built-in rule the lab doesn't know
# about can't shadow their own keywords. Not validated here:
# run_preflight_checks() does it, so all config problems are reported together.
resolve_sample_type_rules <- function(config) {
  raw <- config$sample_type_rules
  if (is.null(raw)) return(DEFAULT_SAMPLE_TYPE_RULES)
  lapply(raw, function(r) list(pattern = as.character(r$pattern), type = as.character(r$type)))
}

# Cores to use when N_CORES is unset: one less than this process may use.
# detectCores() sees the host's CPUs even in a CPU-limited container (docker
# run --cpus=N), so a cgroup CPU quota (v2 cpu.max, v1 cfs_quota) caps it.
available_cores <- function() {
  n <- parallel::detectCores()
  if (is.na(n)) n <- 1L
  quota <- tryCatch({
    if (file.exists("/sys/fs/cgroup/cpu.max")) {
      v <- strsplit(readLines("/sys/fs/cgroup/cpu.max", n = 1), " ")[[1]]
      if (v[1] == "max") NA_real_ else as.numeric(v[1]) / as.numeric(v[2])
    } else if (file.exists("/sys/fs/cgroup/cpu/cpu.cfs_quota_us")) {
      q <- as.numeric(readLines("/sys/fs/cgroup/cpu/cpu.cfs_quota_us", n = 1))
      p <- as.numeric(readLines("/sys/fs/cgroup/cpu/cpu.cfs_period_us", n = 1))
      if (q <= 0) NA_real_ else q / p
    } else NA_real_
  }, error = function(e) NA_real_)
  if (is.finite(quota)) n <- min(n, ceiling(quota))
  max(1L, as.integer(n) - 1L)
}

# Resolves N_CORES ("" = auto) to a positive integer.
resolve_n_cores <- function(n_cores_env) {
  if (is.null(n_cores_env) || n_cores_env == "") available_cores() else as.integer(n_cores_env)
}

# Short git commit of the pipeline code, for the Settings sheet. Docker
# images have no .git, so the GIT_COMMIT build arg (see Dockerfile) is used
# there; "(unknown)" if neither is available.
pipeline_commit <- function() {
  env <- Sys.getenv("GIT_COMMIT", unset = "")
  if (nzchar(env)) return(env)
  out <- tryCatch(suppressWarnings(system2("git", c("rev-parse", "--short", "HEAD"),
                                           stdout = TRUE, stderr = FALSE)),
                  error = function(e) character(0))
  if (length(out) == 1 && nzchar(out)) {
    dirty <- tryCatch(suppressWarnings(system2("git", c("status", "--porcelain", "--untracked-files=no"),
                                               stdout = TRUE, stderr = FALSE)),
                      error = function(e) character(0))
    return(if (length(dirty) > 0) paste0(out, " (uncommitted changes)") else out)
  }
  "(unknown)"
}

# Formats a resolved parameter value for run_parameters.txt / the Settings
# sheet: NULL -> "(auto)", NA or empty -> "(disabled)", a list (rules) -> rule
# count, NA inside a vector -> "auto" (WAVEICA_K's convention), vectors comma-joined.
format_param_value <- function(x) {
  if (is.null(x)) return("(auto)")
  if (is.list(x)) return(paste0("(", length(x), " rule(s))"))
  if (length(x) == 0) return("(disabled)")
  if (length(x) == 1 && is.na(x)) return("(disabled)")
  vals <- ifelse(is.na(x), "auto", as.character(x))
  paste(vals, collapse = ",")
}
