# ─────────────────────────────────────────────────────────────────────────────
# Preprocessing pipeline for untargeted LC-MS metabolomics: converts MSDIAL or
# XCMS output to notame format, removes bad samples, batches and features, then
# runs each drift/batch correction recipe and compares their QC metrics.
# Daniel Brunnsåker, 2026-03-20
# ─────────────────────────────────────────────────────────────────────────────

# Rscript prints at 80 columns whatever the terminal (Docker without -t has no
# width at all), which wraps wide tables. Use COLUMNS if set, else 200.
options(width = max(80L, suppressWarnings(as.integer(Sys.getenv("COLUMNS", "200"))), na.rm = TRUE))

suppressPackageStartupMessages({
  library(notame)
  library(notameViz)
  library(notameStats)
  library(openxlsx)
  library(doParallel)
  library(yaml)
  library(jsonlite)
})

source("R/config.R")
source("R/method_spec.R")
source("R/preflight.R")
source("R/notame_format.R")
source("R/msdial_to_notame.R")
source("R/xcms_to_notame.R")
source("R/qc_metrics.R")
source("R/drift_correction.R")
source("R/correction_methods.R")
source("R/serrf.R")
source("R/tiger.R")
source("R/run_log.R")
source("R/report.R")

# Optional YAML config file. Env vars take precedence over it (see get_env()).
config_file <- Sys.getenv("CONFIG_FILE", unset = "")
config <- if (config_file != "") load_config(config_file) else list()

get_env <- function(var, default) {
  val <- Sys.getenv(var, unset = NA)
  if (!is.na(val) && val != "") return(val)
  if (!is.null(config[[var]]) && nchar(config[[var]]) > 0) return(config[[var]])
  default
}

# ─────────────────────────────────────────────────────────────────────────────
# SETTINGS
# ─────────────────────────────────────────────────────────────────────────────

if ("--help" %in% commandArgs(trailingOnly = TRUE)) {
  cat("
Usage: Rscript notame-workflow.r [--help]

Settings come from environment variables, or from a YAML file named by CONFIG_FILE
(env vars win when both set the same key). Full explanations: README.md.

Input: set ONE of the two (the output is the same either way)
  MSDIAL
    IN_XLSX               MSDIAL alignment export (.xlsx); sample metadata
                          from IN_SAMPLE_LIST, else the file names (type
                          from sample_type_rules), else MSDIAL's File type /
                          Injection order / Batch ID rows                  required
    IN_SAMPLE_LIST        Sample list (.xlsx or .csv): name, type, batch,
                          injection_order                                  [none]
  XCMS
    IN_FEATURE_TABLE      Feature table (.csv)                             required
    IN_SAMPLE_SHEET       Sample sheet (.xlsx)                             required
    IN_DETECTED_TABLE     Detection table (.csv, TRUE = detected peak,
                          FALSE = gap-filled/missing); used only by the
                          failed-injection floors and reports              [none]
    IN_SAMPLE_QC          Peak-picking QC report (.csv); if set,
                          unreliable injections are excluded by rule        [none]
    QC_MIN_INJECTION_RATIO      IN_SAMPLE_QC: exclude QC/ltQC below this   [0.35]
    SAMPLE_MIN_INJECTION_RATIO  IN_SAMPLE_QC: exclude a Sample below this  [0.2]

General
  CONFIG_FILE             YAML config file (optional; see config.example.yaml)
  PROJECT_FOLDER          Output root (intermediates/ and output/)        required
  COLUMN                  Column type, e.g. RP | HILIC                     required
  POLARITY                POS | NEG                                        required
  FORCE_RECONVERT         Re-run conversion even if cached                 [FALSE]

Correction recipes
  CORRECTION_METHODS      Comma-separated drift:basis:batch recipes
                          [none:none:none,notame_spline:qc:ruv_s]
    drift:  none | loess | huber | spline | auto |
            notame_spline (basis=qc only)
    basis:  none (iff drift=none) | qc | samples | hybrid
    batch:  none | combat | limma | ruv_s | waveica |
            batchcorr* | pmp_qcrsc* | serrf* | tiger*
            (* handle drift themselves: require drift=none;
             tiger, pmp_qcrsc, batchcorr: QC_REFERENCE=QC only)
    e.g. loess:hybrid:combat, auto:hybrid:limma, none:none:pmp_qcrsc
    Which recipe for which data: README, section 'Choosing methods'

Sample removal (before correction)
  MIN_QC_SAMPLE_DETECTION Min fraction of features detected in a QC/ltQC   [0.20]
  MIN_SAMPLE_DETECTION    Same floor for biological samples (0 = off)      [0.10]
  QC_OUTLIER_MAD_K        PCA (log2) outlier rule for QC/ltQC (0 = off)    [5]
  QC_OUTLIER_MIN_N        Min group size per batch for that check          [3]

Batch rules (after sample removal, before feature filters; see batch_qc.csv)
  BATCH_MISSING_MAD_K     Flag a batch whose median missingness per sample
                          (no value, even after gap-filling) is more than
                          k MADs above the across-batch median (0 = off)   [5]
  MIN_BATCH_SAMPLES       Flag a batch with fewer biological samples left
                          (0 = off)                                        [10]
  BATCH_QC_REMOVE         TRUE = remove flagged batches, FALSE = flag only [TRUE]

Feature filters (before correction)
  BLANK_RATIO             Remove if mean(Sample) <= ratio x mean(Blank)    [none]
  LOW_INT_FILTER          Remove if median measured sQC intensity < this   [off]
  QC_DETECTION_LIMIT      Min detection rate in QC                         [0.70]
  SAMPLE_DETECTION_LIMIT  Min detection rate in biological samples         [0.20]
  MIN_BATCH_DETECTION     Min non-missing values in every batch (0 = off)  [2]
  MIN_BATCH_DETECTION_FRAC Min detection fraction per batch (0 = off)      [0]
  MIN_BATCH_PASS_FRAC     Fraction of batches that must pass the above     [1.0]
  QC_ABOVE_SAMPLES_FILTER Remove if the sQC median is above every sample
                          in every batch; FALSE if the sQC is not a pool
                          of these samples                                 [TRUE]

Drift correction
  LOESS_QC_SPAN / LOESS_SAMPLE_SPAN        loess span, QC / samples fit    [0.75 / 0.9]
  HUBER_QC_K / HUBER_SAMPLE_K              huber k                         [1.345 / 1.345]
  SPLINE_QC_SPAR / SPLINE_SAMPLE_SPAR      spline spar                     [0.6 / 0.8]
  LOESS_QC_CV_SPANS / HUBER_QC_CV_KS / SPLINE_QC_CV_SPARS
                          Per-feature CV grid for the QC fit (empty = use fixed value)
  DRIFT_SAMPLE_MIN_OBS    Min sample points per feature for a samples fit  [10]
  DRIFT_MIN_QC_PER_BATCH  Min QC per batch for a QC fit (qc / hybrid / auto) [5]
  DRIFT_MIN_QC_NONLINEAR  Min QC per batch for a LOESS / spline fit; below
                          it Huber (linear) is used, and pmp_qcrsc leaves
                          the batch uncorrected (0 = off)                  [8]
  DRIFT_MIN_QC_COVERAGE   Min share of a batch's samples between its first
                          and last QC for a QC fit (qc / hybrid / auto)  [0.8]
  DRIFT_MIN_LTQC_VALIDATE Min ltQC per batch to validate (hybrid) or score
                          (auto) a samples fit                             [2]
  DRIFT_HYBRID_VALIDATE   Validate hybrid samples fits against ltQC        [TRUE]
  AUTO_LOESS_SPANS / AUTO_HUBER_KS / AUTO_SPLINE_SPARS
                          drift=auto QC-tier grids    [0.5,0.75,0.9 / 1.0,1.345,2.0 / 0.4,0.6,0.8]
  AUTO_SAMPLE_LOESS_SPANS / AUTO_SAMPLE_HUBER_KS / AUTO_SAMPLE_SPLINE_SPARS
                          drift=auto samples-tier grids [0.3,0.6,0.9 / 1.0,1.345,2.0 / 0.5,0.7,0.9]
  AUTO_MIN_CV_OBS         Min QC values per feature for a drift=auto QC fit [4]
  AUTO_MIN_IMPROVEMENT    Relative score gain over flat needed to correct  [0.05]

Batch correction
  COMBAT_MEAN_ONLY        auto | TRUE | FALSE                              [FALSE]
  COMBAT_PAR_PRIOR        auto | TRUE | FALSE                              [TRUE]
  RUV_K                   RUV-S factors                                    [3]
  SERRF_NUM               RF predictors per feature (capped at QC/2)       [5]
  WAVEICA_ALPHA / _T / _K  lists, every combination is tried (scored on QC_REFERENCE)
                          [0,0.5,1 / 0.01,0.05,0.1 / auto,20]
  WAVEICA_WF              Wavelet                                          [haar]

Output
  NORMALIZATION           none | pqn (after correction)                    [none]
  RSD_THRESHOLD           QC RSD cutoff for the _rsdXX / _batchrsdXX files [0.30]
  D_RATIO_THRESHOLD       D-ratio cutoff for the same files (0 = off)      [0.50]
  QC_REFERENCE            QC | ltQC (ltQC if sQC pools are made per batch) [QC]
  QC_HOLDOUT_FOLDS        Held-out sQC check for method_comparison.csv:
                          each recipe is refitted k times, each time
                          without 1/k of the sQC, and scored on those
                          (k extra fits per recipe; for data without
                          ltQC, QC_REFERENCE=QC only; e.g. 5; 0 = off)     [0]
  SAVE_PRE_CORRECTION_PLOTS                                                [TRUE]

Runtime
  N_CORES                 Worker processes (respects container CPU limits) [cores - 1]
  SEED                    Random seed; same seed + input = same results    [42]
  IMPUTE_NTREE            Trees per forest in RF imputation (missForest)   [100]
  IMPUTE_MAXITER          Max iterations of RF imputation (missForest)     [10]

")
  quit(status = 0)
}

project_folder <- get_env("PROJECT_FOLDER", "")
if (project_folder == "") stop("PROJECT_FOLDER is required. Set it via env var or CONFIG_FILE.")

# Input mode (MSDIAL or XCMS, mutually exclusive) follows from which inputs are set.
in_xlsx          <- get_env("IN_XLSX", "")
in_sample_list   <- get_env("IN_SAMPLE_LIST", "")
in_feature_table <- get_env("IN_FEATURE_TABLE", "")
in_sample_sheet  <- get_env("IN_SAMPLE_SHEET", "")
in_detected_table <- get_env("IN_DETECTED_TABLE", "")
in_sample_qc     <- get_env("IN_SAMPLE_QC", "")

has_msdial <- in_xlsx != ""
has_xcms   <- in_feature_table != "" || in_sample_sheet != ""

if (has_msdial && has_xcms) {
  stop("Set either IN_XLSX (MSDIAL) or IN_FEATURE_TABLE + IN_SAMPLE_SHEET (XCMS), not both.")
} else if (has_xcms) {
  if (in_feature_table == "" || in_sample_sheet == "")
    stop("XCMS input requires both IN_FEATURE_TABLE and IN_SAMPLE_SHEET to be set.")
  input_mode <- "xcms"
  if (in_sample_list != "")
    stop("IN_SAMPLE_LIST is only used with MSDIAL input (IN_XLSX); XCMS input takes its samples from IN_SAMPLE_SHEET.")
} else if (has_msdial) {
  input_mode <- "msdial"
  if (in_detected_table != "" || in_sample_qc != "")
    stop("IN_DETECTED_TABLE and IN_SAMPLE_QC are only used with XCMS input (IN_FEATURE_TABLE + IN_SAMPLE_SHEET).")
} else {
  stop("An input is required: set IN_XLSX (MSDIAL) or IN_FEATURE_TABLE + IN_SAMPLE_SHEET (XCMS), via env var or CONFIG_FILE.")
}

polarity <- get_env("POLARITY", "")
if (polarity == "") stop("POLARITY is required. Set it to 'POS' or 'NEG' (env var or CONFIG_FILE).")

column <- get_env("COLUMN", "")
if (column == "") stop("COLUMN is required. Set it to the chromatographic column type, e.g. 'RP' or 'HILIC' (env var or CONFIG_FILE).")

mode_label <- paste0(column, "_", polarity)  # e.g. RP_POS — used to namespace all output folders

out_xlsx   <- file.path(project_folder, "intermediates", mode_label, "notame_rev.xlsx")
interdir   <- file.path(project_folder, "intermediates", mode_label)
output_dir <- file.path(project_folder, "output",        mode_label)

QC_DETECTION_LIMIT     <- as.numeric(get_env("QC_DETECTION_LIMIT",     "0.70"))
SAMPLE_DETECTION_LIMIT <- as.numeric(get_env("SAMPLE_DETECTION_LIMIT", "0.20"))

blank_ratio_env <- get_env("BLANK_RATIO", "none")
BLANK_RATIO <- if (blank_ratio_env %in% c("none", "skip", "")) NA_real_ else
               as.numeric(blank_ratio_env)

LOW_INT_FILTER      <- suppressWarnings(as.numeric(get_env("LOW_INT_FILTER", "")))
QC_ABOVE_SAMPLES_FILTER <- as.logical(get_env("QC_ABOVE_SAMPLES_FILTER", "TRUE"))
MIN_QC_SAMPLE_DETECTION <- as.numeric(get_env("MIN_QC_SAMPLE_DETECTION", "0.20"))
MIN_SAMPLE_DETECTION    <- as.numeric(get_env("MIN_SAMPLE_DETECTION", "0.10"))
QC_MIN_INJECTION_RATIO      <- suppressWarnings(as.numeric(get_env("QC_MIN_INJECTION_RATIO", "0.35")))
SAMPLE_MIN_INJECTION_RATIO  <- suppressWarnings(as.numeric(get_env("SAMPLE_MIN_INJECTION_RATIO", "0.2")))
QC_OUTLIER_MAD_K        <- as.numeric(get_env("QC_OUTLIER_MAD_K", "5"))
QC_OUTLIER_MIN_N        <- as.integer(get_env("QC_OUTLIER_MIN_N", "3"))
MIN_BATCH_DETECTION     <- as.integer(get_env("MIN_BATCH_DETECTION", "2"))
MIN_BATCH_DETECTION_FRAC <- as.numeric(get_env("MIN_BATCH_DETECTION_FRAC", "0"))
MIN_BATCH_PASS_FRAC     <- as.numeric(get_env("MIN_BATCH_PASS_FRAC", "1.0"))
BATCH_MISSING_MAD_K     <- suppressWarnings(as.numeric(get_env("BATCH_MISSING_MAD_K", "5")))
MIN_BATCH_SAMPLES       <- suppressWarnings(as.integer(get_env("MIN_BATCH_SAMPLES", "10")))
BATCH_QC_REMOVE         <- as.logical(get_env("BATCH_QC_REMOVE", "TRUE"))
RSD_THRESHOLD <- as.numeric(get_env("RSD_THRESHOLD", "0.30"))
D_RATIO_THRESHOLD <- suppressWarnings(as.numeric(get_env("D_RATIO_THRESHOLD", "0.50")))
# QC (default): one sQC pool for the whole study, used within and across
# batches. ltQC: sQC pools are prepared per batch, so sQC is used only within
# a batch and the ltQC (one material in every batch) is the study-wide reference.
QC_REFERENCE <- get_env("QC_REFERENCE", "QC")
QC_REFERENCE <- switch(tolower(QC_REFERENCE), qc = "QC", ltqc = "ltQC", QC_REFERENCE)

# Each entry is a "drift:basis:batch" recipe; vocabulary and rules are in
# R/method_spec.R.
CORRECTION_METHODS <- strsplit(get_env("CORRECTION_METHODS", "none:none:none,notame_spline:qc:ruv_s"), ",")[[1]]

RUV_K      <- as.integer(get_env("RUV_K",       "3"))
SERRF_NUM  <- as.integer(get_env("SERRF_NUM",   "5"))
LOESS_QC_SPAN             <- as.numeric(get_env("LOESS_QC_SPAN", "0.75"))
LOESS_SAMPLE_SPAN         <- as.numeric(get_env("LOESS_SAMPLE_SPAN", "0.9"))
SPLINE_QC_SPAR            <- as.numeric(get_env("SPLINE_QC_SPAR", "0.6"))
SPLINE_SAMPLE_SPAR        <- as.numeric(get_env("SPLINE_SAMPLE_SPAR", "0.8"))
DRIFT_SAMPLE_MIN_OBS      <- as.integer(get_env("DRIFT_SAMPLE_MIN_OBS", "10"))
DRIFT_MIN_QC_PER_BATCH    <- as.integer(get_env("DRIFT_MIN_QC_PER_BATCH", "5"))
DRIFT_MIN_QC_NONLINEAR    <- suppressWarnings(as.integer(get_env("DRIFT_MIN_QC_NONLINEAR", "8")))
DRIFT_MIN_LTQC_VALIDATE   <- as.integer(get_env("DRIFT_MIN_LTQC_VALIDATE", "2"))
DRIFT_MIN_QC_COVERAGE     <- suppressWarnings(as.numeric(get_env("DRIFT_MIN_QC_COVERAGE", "0.8")))
DRIFT_HYBRID_VALIDATE     <- as.logical(get_env("DRIFT_HYBRID_VALIDATE", "TRUE"))
parse_num_list <- function(s) as.numeric(strsplit(s, ",")[[1]])
# WaveICA lists: more than one candidate across alpha/t/K triggers a search
# scored on the QC_REFERENCE/Sample D-ratio (select_waveica_params()).
# K "auto" (or empty) means 2 x n_batches. It is kept as NA and resolved at
# run time, since it depends on the data.
parse_waveica_k_list <- function(s) {
  vapply(strsplit(s, ",")[[1]], function(tok) {
    tok <- trimws(tok)
    if (tok == "" || tolower(tok) == "auto") NA_real_ else as.numeric(tok)
  }, numeric(1), USE.NAMES = FALSE)
}
WAVEICA_WF         <- get_env("WAVEICA_WF", "haar")
WAVEICA_K          <- parse_waveica_k_list(get_env("WAVEICA_K", "auto,20"))
WAVEICA_T          <- parse_num_list(get_env("WAVEICA_T", "0.01,0.05,0.1"))
WAVEICA_ALPHA      <- parse_num_list(get_env("WAVEICA_ALPHA", "0,0.5,1"))
AUTO_LOESS_SPANS        <- parse_num_list(get_env("AUTO_LOESS_SPANS",        "0.5,0.75,0.9"))
AUTO_HUBER_KS           <- parse_num_list(get_env("AUTO_HUBER_KS",           "1.0,1.345,2.0"))
AUTO_SPLINE_SPARS       <- parse_num_list(get_env("AUTO_SPLINE_SPARS",       "0.4,0.6,0.8"))
AUTO_SAMPLE_LOESS_SPANS <- parse_num_list(get_env("AUTO_SAMPLE_LOESS_SPANS", "0.3,0.6,0.9"))
AUTO_SAMPLE_HUBER_KS    <- parse_num_list(get_env("AUTO_SAMPLE_HUBER_KS",    "1.0,1.345,2.0"))
AUTO_SAMPLE_SPLINE_SPARS <- parse_num_list(get_env("AUTO_SAMPLE_SPLINE_SPARS", "0.5,0.7,0.9"))
AUTO_MIN_CV_OBS         <- as.integer(get_env("AUTO_MIN_CV_OBS",       "4"))
AUTO_MIN_IMPROVEMENT    <- suppressWarnings(as.numeric(get_env("AUTO_MIN_IMPROVEMENT", "0.05")))
HUBER_QC_K     <- as.numeric(get_env("HUBER_QC_K",     "1.345"))
HUBER_SAMPLE_K <- as.numeric(get_env("HUBER_SAMPLE_K", "1.345"))
LOESS_QC_CV_SPANS  <- parse_num_list(get_env("LOESS_QC_CV_SPANS",  ""))
HUBER_QC_CV_KS     <- parse_num_list(get_env("HUBER_QC_CV_KS",     ""))
SPLINE_QC_CV_SPARS <- parse_num_list(get_env("SPLINE_QC_CV_SPARS", ""))
# Lower-cased: preflight accepts any case, combat_correct() expects "auto"/"true"/"false".
COMBAT_MEAN_ONLY <- tolower(get_env("COMBAT_MEAN_ONLY", "false"))  # sva::ComBat defaults
COMBAT_PAR_PRIOR <- tolower(get_env("COMBAT_PAR_PRIOR", "true"))
NORMALIZATION              <- get_env("NORMALIZATION",              "none")
SAVE_PRE_CORRECTION_PLOTS  <- as.logical(get_env("SAVE_PRE_CORRECTION_PLOTS", "TRUE"))
FORCE_RECONVERT            <- as.logical(get_env("FORCE_RECONVERT", "FALSE"))
N_CORES_ENV                <- get_env("N_CORES", "")
N_CORES                    <- suppressWarnings(resolve_n_cores(N_CORES_ENV))
SEED                       <- suppressWarnings(as.integer(get_env("SEED", "42")))
IMPUTE_NTREE               <- suppressWarnings(as.integer(get_env("IMPUTE_NTREE", "100")))
IMPUTE_MAXITER             <- suppressWarnings(as.integer(get_env("IMPUTE_MAXITER", "10")))
QC_HOLDOUT_FOLDS           <- suppressWarnings(as.integer(get_env("QC_HOLDOUT_FOLDS", "0")))

# ─────────────────────────────────────────────────────────────────────────────
# PREFLIGHT CHECKS
# ─────────────────────────────────────────────────────────────────────────────

run_preflight_checks(
  input_mode = input_mode, in_xlsx = in_xlsx, in_sample_list = in_sample_list,
  in_feature_table = in_feature_table, in_sample_sheet = in_sample_sheet, in_detected_table = in_detected_table,
  in_sample_qc = in_sample_qc, qc_min_injection_ratio = QC_MIN_INJECTION_RATIO,
  sample_min_injection_ratio = SAMPLE_MIN_INJECTION_RATIO,
  project_folder = project_folder, column = column, polarity = polarity,
  correction_methods = CORRECTION_METHODS, normalization = NORMALIZATION,
  qc_detection_limit = QC_DETECTION_LIMIT, sample_detection_limit = SAMPLE_DETECTION_LIMIT,
  min_qc_sample_detection = MIN_QC_SAMPLE_DETECTION, min_sample_detection = MIN_SAMPLE_DETECTION,
  min_batch_detection = MIN_BATCH_DETECTION,
  min_batch_detection_frac = MIN_BATCH_DETECTION_FRAC, min_batch_pass_frac = MIN_BATCH_PASS_FRAC,
  batch_missing_mad_k = BATCH_MISSING_MAD_K,
  min_batch_samples = MIN_BATCH_SAMPLES, batch_qc_remove = BATCH_QC_REMOVE, qc_outlier_mad_k = QC_OUTLIER_MAD_K,
  qc_outlier_min_n = QC_OUTLIER_MIN_N,
  rsd_threshold = RSD_THRESHOLD, d_ratio_threshold = D_RATIO_THRESHOLD, qc_reference = QC_REFERENCE, ruv_k = RUV_K, serrf_num = SERRF_NUM, loess_qc_span = LOESS_QC_SPAN,
  loess_sample_span = LOESS_SAMPLE_SPAN, drift_sample_min_obs = DRIFT_SAMPLE_MIN_OBS,
  drift_min_qc_per_batch = DRIFT_MIN_QC_PER_BATCH, drift_min_qc_nonlinear = DRIFT_MIN_QC_NONLINEAR,
  drift_min_ltqc_validate = DRIFT_MIN_LTQC_VALIDATE, drift_min_qc_coverage = DRIFT_MIN_QC_COVERAGE,
  auto_loess_spans = AUTO_LOESS_SPANS, auto_huber_ks = AUTO_HUBER_KS, auto_spline_spars = AUTO_SPLINE_SPARS,
  auto_sample_loess_spans = AUTO_SAMPLE_LOESS_SPANS, auto_sample_huber_ks = AUTO_SAMPLE_HUBER_KS,
  auto_sample_spline_spars = AUTO_SAMPLE_SPLINE_SPARS,
  auto_min_cv_obs = AUTO_MIN_CV_OBS, auto_min_improvement = AUTO_MIN_IMPROVEMENT,
  huber_qc_k = HUBER_QC_K, huber_sample_k = HUBER_SAMPLE_K,
  spline_qc_spar = SPLINE_QC_SPAR, spline_sample_spar = SPLINE_SAMPLE_SPAR,
  loess_qc_cv_spans = LOESS_QC_CV_SPANS, huber_qc_cv_ks = HUBER_QC_CV_KS,
  spline_qc_cv_spars = SPLINE_QC_CV_SPARS,
  waveica_k = WAVEICA_K, waveica_t = WAVEICA_T, waveica_alpha = WAVEICA_ALPHA,
  combat_mean_only = COMBAT_MEAN_ONLY, combat_par_prior = COMBAT_PAR_PRIOR,
  blank_ratio = BLANK_RATIO, low_int_filter = LOW_INT_FILTER,
  qc_above_samples_filter = QC_ABOVE_SAMPLES_FILTER,
  save_pre_correction_plots = SAVE_PRE_CORRECTION_PLOTS,
  force_reconvert = FORCE_RECONVERT, drift_hybrid_validate = DRIFT_HYBRID_VALIDATE,
  n_cores = N_CORES, seed = SEED, impute_ntree = IMPUTE_NTREE, impute_maxiter = IMPUTE_MAXITER,
  qc_holdout_folds = QC_HOLDOUT_FOLDS, config_file = config_file, raw_sample_type_rules = config$sample_type_rules
)

# Several steps are random (RF imputation, SERRF, ICA, PERMANOVA permutations).
# L'Ecuyer-CMRG gives each parallel worker its own reproducible stream; doRNG
# makes foreach %dopar% loops (e.g. missForest's) reproducible too.
RNGkind("L'Ecuyer-CMRG")
set.seed(SEED)
registerDoParallel(cores = N_CORES)
options(notame_workflow.impute_ntree = IMPUTE_NTREE, notame_workflow.impute_maxiter = IMPUTE_MAXITER)
if (requireNamespace("doRNG", quietly = TRUE)) {
  doRNG::registerDoRNG(SEED)
} else {
  message("NOTE: doRNG not installed -- parallel foreach loops will not be reproducible run-to-run")
}

# Resolved after preflight has checked the rules, so all config errors are reported together.
sample_type_rules <- resolve_sample_type_rules(config)

# ─────────────────────────────────────────────────────────────────────────────
# 1) CONVERT & IMPORT
# ─────────────────────────────────────────────────────────────────────────────

dir.create(interdir, showWarnings = FALSE, recursive = TRUE)

# Cache the (slow) conversion with its full result, so a hit skips the
# converter. Keyed on input contents (md5), sample-type rules, settings and
# converter code; timestamps would miss IN_XLSX pointed at an older file.
input_files     <- if (input_mode == "xcms") c(in_feature_table, in_sample_sheet, if (in_detected_table != "") in_detected_table,
                                               if (in_sample_qc != "") in_sample_qc) else
                   c(in_xlsx, if (in_sample_list != "") in_sample_list)
sample_qc_thresholds <- if (in_sample_qc != "") list(qc_min = QC_MIN_INJECTION_RATIO,
                                                     sample_min = SAMPLE_MIN_INJECTION_RATIO)
annotations_rds <- file.path(interdir, "conversion_annotations.rds")
cache_key <- conversion_cache_key(input_mode, input_files, column, polarity, sample_type_rules,
                                  settings = sample_qc_thresholds)
cached    <- if (!FORCE_RECONVERT && file.exists(out_xlsx) && file.exists(annotations_rds))
               tryCatch(readRDS(annotations_rds), error = function(e) NULL) else NULL

if (!is.null(cached) && identical(cached$cache_key, cache_key)) {
  message("==> Using cached ", toupper(input_mode), " conversion: ", out_xlsx,
          " (set FORCE_RECONVERT=TRUE to re-run)")
  convert_result <- cached
} else {
  convert_result <- if (input_mode == "xcms") {
    xcms_to_notame(in_feature_table, in_sample_sheet, out_xlsx, column, polarity,
                   detected_table_csv = if (in_detected_table != "") in_detected_table,
                   sample_qc_csv = if (in_sample_qc != "") in_sample_qc,
                   sample_qc_thresholds = sample_qc_thresholds)
  } else {
    msdial_to_notame(in_xlsx, out_xlsx, sample_type_rules = sample_type_rules,
                     sample_list = if (in_sample_list != "") in_sample_list, column = column, polarity = polarity)
  }
  convert_result$cache_key <- cache_key
  saveRDS(convert_result, annotations_rds)
}

# From here on both inputs are handled the same: only the notame workbook and
# the converter result are used (input contract: R/notame_format.R).
mode_name           <- convert_result$mode
# Samples left out before import, with reasons (XCMS: exclude_for_downstream,
# IN_SAMPLE_QC rule, no column in the feature table; MSDIAL: IN_SAMPLE_LIST
# rows with no column in the export).
write.csv(convert_result$excluded, file.path(interdir, "excluded_samples.csv"), row.names = FALSE)
feature_annotations <- convert_result$annotations

message("==> Importing")
data <- import_from_excel(file = out_xlsx, sheet = 1, name = mode_name)
names(assays(data)) <- "abundances"
data <- fix_object(data, assay.type = "abundances")

cat("Imported:", nrow(data), "features,", ncol(data), "samples\n")
print(table(colData(data)$QC))

# ─────────────────────────────────────────────────────────────────────────────
# 2) PRE-CORRECTION FEATURE FILTERING
# ─────────────────────────────────────────────────────────────────────────────

message("==> Pre-correction feature filtering")

data    <- mark_nas(data, value = 0)
n_before <- nrow(data)

# Detection mask (XCMS with IN_DETECTED_TABLE, else NULL). Gap-filled values
# are real measurements (integrated at the feature's m/z and corrected RT), so
# the feature filters count them as detected. The mask is used only where a
# fill can't be trusted: the failed-injection floors (an empty injection still
# gets background filled in for every feature) and the reports' detection columns.
DETECTED_MASK <- convert_result$detected
if (!is.null(DETECTED_MASK)) {
  if (!all(rownames(data) %in% rownames(DETECTED_MASK)) || !all(colnames(data) %in% colnames(DETECTED_MASK)))
    stop("Detection mask does not line up with the imported data (Feature_ID/Sample_ID); set FORCE_RECONVERT=TRUE.")
  present <- !is.na(assay(data))
  n_filled <- sum(present & !DETECTED_MASK[rownames(data), colnames(data)])
  message(sprintf("==> Detection table: %d of %d present values (%.1f%%) are gap-filled -- counted as detected in the feature filters",
                  n_filled, sum(present), 100 * n_filled / max(sum(present), 1)))
}

# Blank filter
if (!is.na(BLANK_RATIO)) {
  blank_idx <- which(colData(data)$QC == "Blank")
  if (length(blank_idx) > 0) {
    sample_idx   <- which(colData(data)$QC == "Sample")
    blank_means  <- rowMeans(assay(data)[, blank_idx,  drop = FALSE], na.rm = TRUE)
    sample_means <- rowMeans(assay(data)[, sample_idx, drop = FALSE], na.rm = TRUE)
    keep_blank   <- is.na(blank_means) | blank_means == 0 | sample_means > BLANK_RATIO * blank_means
    keep_blank[is.na(keep_blank)] <- FALSE
    data <- data[keep_blank, ]
  } else {
    cat("No blank samples found — skipping blank filter\n")
  }
}
n_after_blank <- nrow(data)

# Remove non-analytical sample types; retain ltQC for downstream evaluation
data <- data[, !colData(data)$QC %in% c("Blank", "Wash", "Cond", "MSe", "MS2", "SST", "MatrixBlank")]

# Low-intensity filter on the sQC median (low_intensity_keep()), off by
# default: peak picking already applies an intensity threshold, and noise
# features fall to the blank, QC detection and RSD/D-ratio rules.
low_int_cutoff <- LOW_INT_FILTER
if (!is.na(low_int_cutoff)) {
  data <- data[low_intensity_keep(data, low_int_cutoff), ]
  if (nrow(data) == 0)
    stop("LOW_INT_FILTER = ", low_int_cutoff, " removed every feature: no feature has a median sQC ",
         "intensity that high. Check the value and its units.", call. = FALSE)
  cat(sprintf("Low-intensity filter (sQC median < %.4g): removed %d features\n",
              low_int_cutoff, n_after_blank - nrow(data)))
}
n_after_lowint <- nrow(data)

# Samples removed below (any check). Counted per batch by the batch rules and
# in batch_summary.csv.
removed_log <- list()

# Remove QC/ltQC injections with too few detected features (failed runs).
# Counts detected peaks only (DETECTED_MASK): gap-filling gives an empty
# injection a value for every feature. Runs after the blank and low-intensity
# filters, so the rate is judged on meaningful features. ltQC gets the same
# floor: hybrid drift validation, drift=auto scoring and the ltQC metrics rest
# on a few ltQC per batch, so one bad injection distorts them.
for (qc_group in c("QC", "ltQC")) {
  qc_cols <- which(colData(data)$QC == qc_group)
  if (length(qc_cols) == 0) next
  mat_qc    <- assay(data)[, qc_cols, drop = FALSE]
  detect_qc <- colMeans(detected_matrix(data, DETECTED_MASK)[, qc_cols, drop = FALSE] & !is.na(mat_qc) & mat_qc > 0)
  bad_qc    <- qc_cols[detect_qc < MIN_QC_SAMPLE_DETECTION]
  if (length(bad_qc) > 0) {
    bad_names <- colData(data)$Sample_ID[bad_qc]
    bad_batch <- colData(data)$Batch[bad_qc]
    message("==> Removing ", length(bad_qc), " ", qc_group, " sample(s) with detection rate < ",
            round(MIN_QC_SAMPLE_DETECTION * 100), "%:")
    for (k in seq_along(bad_names))
      message("    ", bad_names[k], " (batch: ", bad_batch[k], ", detection: ",
              round(detect_qc[detect_qc < MIN_QC_SAMPLE_DETECTION][k] * 100, 1), "%)")
    removed_log[[length(removed_log) + 1]] <- data.frame(
      Batch = as.character(bad_batch), QC_type = qc_group, reason = "detection_rate", stringsAsFactors = FALSE
    )
    data <- data[, -bad_qc]
  }
}

# Remove biological Samples with too few detected features. Not an outlier
# check (an unusual real profile is kept); a floor for near-empty injections
# (failed run, empty vial, clogged needle). It must run before correction: a
# failed injection's values feed its batch's drift fit (sample-based) and
# batch correction, and so distort every good sample in that batch, which
# removing it later cannot undo.
if (MIN_SAMPLE_DETECTION > 0) {
  samp_cols    <- which(colData(data)$QC == "Sample")
  mat_samp     <- assay(data)[, samp_cols, drop = FALSE]
  detect_samp  <- colMeans(detected_matrix(data, DETECTED_MASK)[, samp_cols, drop = FALSE] & !is.na(mat_samp) & mat_samp > 0)
  bad_samp     <- samp_cols[detect_samp < MIN_SAMPLE_DETECTION]
  if (length(bad_samp) > 0) {
    bad_samp_names <- colData(data)$Sample_ID[bad_samp]
    bad_samp_batch <- colData(data)$Batch[bad_samp]
    bad_samp_pct   <- round(detect_samp[detect_samp < MIN_SAMPLE_DETECTION] * 100, 1)
    message("==> Removing ", length(bad_samp), " biological Sample(s) with detection rate < ",
            round(MIN_SAMPLE_DETECTION * 100), "% (likely failed injection(s), not statistical outliers):")
    for (k in seq_along(bad_samp_names))
      message("    REMOVED: ", bad_samp_names[k], " (batch: ", bad_samp_batch[k], ", detection: ",
              bad_samp_pct[k], "%)")
    removed_log[[length(removed_log) + 1]] <- data.frame(
      Batch = as.character(bad_samp_batch), QC_type = "Sample", reason = "detection_rate", stringsAsFactors = FALSE
    )
    data <- data[, -bad_samp]
  } else {
    message("==> Sample detection-rate check: 0 Sample(s) below ", round(MIN_SAMPLE_DETECTION * 100), "% -- none removed")
  }
}

# QC/ltQC outliers by PCA distance, per batch (detect_qc_outliers()): injections
# that detect fine but have an odd profile (contamination, carryover). Runs after
# the detection-rate removal so failed injections don't skew the centroid.
if (QC_OUTLIER_MAD_K > 0) {
  for (qc_group in c("QC", "ltQC")) {
    outlier_idx <- detect_qc_outliers(data, group = qc_group, mad_k = QC_OUTLIER_MAD_K,
                                       min_n = QC_OUTLIER_MIN_N)
    if (length(outlier_idx) > 0) {
      removed_log[[length(removed_log) + 1]] <- data.frame(
        Batch = as.character(colData(data)$Batch[outlier_idx]), QC_type = qc_group,
        reason = "multivariate_outlier", stringsAsFactors = FALSE
      )
      data <- data[, -outlier_idx]
    }
  }
}

# Batch rules (batch_qc_table()): after sample removal, before the detection
# feature filters, so a bad batch is gone before it can remove features.
# Removed injections per batch = Sample/QC/ltQC the converter left out (see
# excluded_samples.csv) plus the removals above; blanks etc. don't count.
rl_now  <- if (length(removed_log) > 0) do.call(rbind, removed_log) else NULL
excl_qc <- convert_result$excluded
excl_qc <- if (!is.null(excl_qc)) excl_qc[excl_qc$type %in% c("Sample", "QC", "ltQC"), , drop = FALSE] else NULL
removed_by_batch <- c(if (!is.null(rl_now)) as.character(rl_now$Batch),
                      if (!is.null(excl_qc)) as.character(excl_qc$batch_plate))
removed_by_batch <- if (length(removed_by_batch) > 0) c(table(removed_by_batch)) else integer(0)
batch_qc <- batch_qc_table(data, removed_by_batch,
                           mad_k = BATCH_MISSING_MAD_K,
                           min_samples = MIN_BATCH_SAMPLES)
batch_qc$removed <- BATCH_QC_REMOVE & !is.na(batch_qc$flag_reason)
message(sprintf("==> Batch rules: median missingness per sample across batches %.1f%%, MAD %.1f%%%s",
                attr(batch_qc, "missing_median"), attr(batch_qc, "missing_mad"),
                if (!attr(batch_qc, "missing_usable")) " (missingness rule skipped: < 5 batches or zero MAD)" else ""))
flagged_batches <- batch_qc$Batch[!is.na(batch_qc$flag_reason)]
if (length(flagged_batches) > 0) {
  message("==> ", if (BATCH_QC_REMOVE) "Removing " else "Flagging (BATCH_QC_REMOVE=FALSE, kept) ",
          length(flagged_batches), " batch(es):")
  for (b in flagged_batches)
    message("    ", b, " -- ", batch_qc$flag_reason[batch_qc$Batch == b])
  if (BATCH_QC_REMOVE)
    data <- data[, !(as.character(colData(data)$Batch) %in% flagged_batches)]
} else {
  message("==> Batch rules: no batch flagged")
}
write.csv(batch_qc, file.path(interdir, "batch_qc.csv"), row.names = FALSE)

# QC detection filter (notame's flag_detection(); gap-filled values count as detected)
data <- drop_flagged(flag_detection(data, qc_limit = QC_DETECTION_LIMIT))
n_after_qc <- nrow(data)

# Biological sample detection filter
sample_idx  <- which(colData(data)$QC == "Sample")
detect_rate <- rowMeans(!is.na(assay(data))[, sample_idx, drop = FALSE])
data        <- data[detect_rate >= SAMPLE_DETECTION_LIMIT, ]
n_after_sample <- nrow(data)

# Zero-variance filter
zero_var <- apply(assay(data), 1, function(x) {
  v <- var(x, na.rm = TRUE)
  !is.na(v) && v < .Machine$double.eps
})
data <- data[!zero_var, ]
n_after_zerovar <- nrow(data)

# Attributes features removed by the two per-batch filters below to batches
# (console, batch_detection_filter.csv, batch_summary.csv), so a batch that
# removes most features is visible.
batch_veto <- NULL
log_batch_veto <- function(fail, pass_frac, step, det, batch) {
  v <- batch_veto_counts(fail, pass_frac)
  n_removed <- attr(v, "n_removed")
  if (n_removed == 0) return(invisible())
  v$n_injections <- as.integer(table(factor(batch, levels = v$Batch)))
  v$median_sample_detection_pct <- vapply(v$Batch, function(b)
    round(100 * median(colMeans(det[, batch == b, drop = FALSE])), 1), numeric(1))
  v$pct_of_removed <- round(100 * v$failed / n_removed, 1)
  g <- batch_drop_gain(fail, pass_frac)
  v$drop_order        <- g$step[match(v$Batch, g$Batch)]
  v$features_regained <- g$features_regained[match(v$Batch, g$Batch)]
  v$features_kept_after_drop <- g$features_kept[match(v$Batch, g$Batch)]
  v <- v[order(-v$failed, -v$failed_alone), ]

  n_in <- nrow(fail)
  message("==> ", step, ": removed ", n_removed, " of ", n_in, " features (",
          round(100 * n_removed / n_in), "%); ", sum(v$failed_alone), " failed in one batch only, ",
          attr(v, "n_multi"), " in 2+ batches. Per batch:")
  print(v[, c("Batch", "n_injections", "median_sample_detection_pct", "failed",
              "pct_of_removed", "failed_alone")], row.names = FALSE)
  if (nrow(g) > 0)
    message("    What-if, this filter only (now ", n_in - n_removed, " of ", n_in,
            " kept): drop ", paste0(g$Batch, " +", g$features_regained, " (", g$features_kept, ")",
                                    collapse = ", then "))
  if (n_removed / n_in > 0.5)
    message("    WARNING: this step removed more than half of the features -- check the ",
            "batches above (few samples, low detection) before loosening the filter")
  batch_veto <<- rbind(batch_veto, cbind(step = step, v, stringsAsFactors = FALSE))
}
# Per-batch presence: >= MIN_BATCH_DETECTION values (detected or gap-filled) in
# EVERY batch, not relaxed by MIN_BATCH_PASS_FRAC. A correctness floor, not a
# quality bar: for complete-matrix methods (WaveICA, RUV-S, SERRF, ...) a batch
# with no values becomes a block of identical LoD/2 placeholders (zero
# variance), and ComBat (via HarmonizR, see harmonize_batches()) needs >= 2
# values per batch to estimate its spread, hence the default of 2. Feature
# quality is judged by QC detection, RSD and D-ratio (Broadhurst et al. 2018).
if (MIN_BATCH_DETECTION > 0) {
  cd_batch  <- as.data.frame(colData(data))
  batches   <- unique(cd_batch$Batch)
  det       <- detected_matrix(data, DETECTED_MASK)
  present   <- !is.na(assay(data))
  batch_det <- do.call(cbind, lapply(batches, function(b) {
    idx <- which(cd_batch$Batch == b)
    rowSums(present[, idx, drop = FALSE])
  }))
  colnames(batch_det) <- batches
  pass_batches <- apply(batch_det, 1, function(x) all(x >= MIN_BATCH_DETECTION))
  log_batch_veto(batch_det < MIN_BATCH_DETECTION, 1,
                 sprintf("Per-batch presence (>= %d non-missing per batch)", MIN_BATCH_DETECTION),
                 det, cd_batch$Batch)
  data <- data[pass_batches, ]
}
n_after_batchdet <- nrow(data)

# Per-batch detection (fraction): present in >= MIN_BATCH_DETECTION_FRAC of a
# batch's injections, in >= MIN_BATCH_PASS_FRAC of batches. The tunable quality
# bar. A fraction scales with batch size, unlike a fixed count; this matters for
# methods whose LoD/2 placeholders enter the fit (e.g. WaveICA), where a batch
# with much more missingness can have its placeholders mistaken for signal.
if (MIN_BATCH_DETECTION_FRAC > 0) {
  cd_batch_frac  <- as.data.frame(colData(data))
  batches_frac   <- unique(cd_batch_frac$Batch)
  present        <- !is.na(assay(data))   # gap-filled values count as detected
  batch_det_frac <- do.call(cbind, lapply(batches_frac, function(b) {
    idx <- which(cd_batch_frac$Batch == b)
    rowMeans(present[, idx, drop = FALSE])
  }))
  colnames(batch_det_frac) <- batches_frac
  pass_batches_frac <- apply(batch_det_frac, 1,
                              function(x) mean(x >= MIN_BATCH_DETECTION_FRAC) >= MIN_BATCH_PASS_FRAC)
  log_batch_veto(batch_det_frac < MIN_BATCH_DETECTION_FRAC, MIN_BATCH_PASS_FRAC,
                 sprintf("Per-batch detection (>= %.0f%% per batch)", MIN_BATCH_DETECTION_FRAC * 100),
                 detected_matrix(data, DETECTED_MASK), cd_batch_frac$Batch)
  data <- data[pass_batches_frac, ]
}
n_after_batchdetfrac <- nrow(data)

# sQC above every sample (qc_above_samples_keep()): artefacts of the sQC, not
# signal from the samples. Removed before correction, where a QC fit would
# carry them into the samples.
if (QC_ABOVE_SAMPLES_FILTER) {
  keep_above <- qc_above_samples_keep(data)
  if (any(!keep_above))
    message("==> sQC above every sample in every batch: removed ", sum(!keep_above), " feature(s): ",
            paste(head(rownames(data)[!keep_above], 20), collapse = ", "),
            if (sum(!keep_above) > 20) ", ...")
  data <- data[keep_above, ]
}
n_after_qcabove <- nrow(data)

filter_log <- data.frame(
  step = c(
    "Blank filter",
    if (!is.na(low_int_cutoff))
      sprintf("Low-intensity filter (sQC median >= %.4g)", low_int_cutoff)
    else
      "Low-intensity filter (disabled)",
    sprintf("QC detection (>= %.0f%%)", QC_DETECTION_LIMIT * 100),
    sprintf("Sample detection (>= %.0f%%)", SAMPLE_DETECTION_LIMIT * 100),
    "Zero variance",
    if (MIN_BATCH_DETECTION > 0) sprintf("Per-batch presence (>= %d non-missing per batch)", MIN_BATCH_DETECTION) else "Per-batch presence (disabled)",
    if (MIN_BATCH_DETECTION_FRAC > 0) sprintf("Per-batch detection (>= %.0f%% per batch)", MIN_BATCH_DETECTION_FRAC * 100) else "Per-batch detection, fraction (disabled)",
    if (QC_ABOVE_SAMPLES_FILTER) "sQC above every sample (every batch)" else "sQC above every sample (disabled)"
  ),
  features_removed = c(
    n_before             - n_after_blank,
    n_after_blank        - n_after_lowint,
    n_after_lowint       - n_after_qc,
    n_after_qc           - n_after_sample,
    n_after_sample       - n_after_zerovar,
    n_after_zerovar      - n_after_batchdet,
    n_after_batchdet     - n_after_batchdetfrac,
    n_after_batchdetfrac - n_after_qcabove
  ),
  features_remaining = c(
    n_after_blank, n_after_lowint,
    n_after_qc, n_after_sample, n_after_zerovar, n_after_batchdet, n_after_batchdetfrac, n_after_qcabove
  )
)
cat("\n--- Pre-filtering summary ---\n")
print(filter_log, row.names = FALSE)
write.csv(filter_log, file.path(interdir, "prefilter_log.csv"), row.names = FALSE)

bq <- report_batch_summary(data, file = file.path(interdir, "batch_summary.csv"),
                           detected = detected_matrix(data, DETECTED_MASK))
report_sample_detection(data, file = file.path(interdir, "sample_detection_rate.csv"),
                        detected = detected_matrix(data, DETECTED_MASK))

# Add removed-sample counts per batch and type. Batches with no removals get 0;
# a batch that lost all its samples still gets a row.
rl           <- if (length(removed_log) > 0) do.call(rbind, removed_log) else
                  data.frame(Batch = character(0), QC_type = character(0), reason = character(0))
all_batches  <- union(union(bq$Batch, unique(rl$Batch)), batch_qc$Batch)
count_removed_by_type <- function(type) {
  counts <- table(factor(rl$Batch[rl$QC_type == type], levels = all_batches))
  setNames(as.integer(counts), all_batches)
}
n_sample_removed <- count_removed_by_type("Sample")
n_QC_removed     <- count_removed_by_type("QC")
n_ltQC_removed   <- count_removed_by_type("ltQC")

missing_batches <- setdiff(all_batches, bq$Batch)
if (length(missing_batches) > 0) {
  bq <- rbind(bq, data.frame(Batch = missing_batches, n_samples = 0L, n_QC = 0L, n_ltQC = 0L,
                              missingness_pct = NA_real_, median_QC_RSD_pct = NA_real_,
                              stringsAsFactors = FALSE))
}
bq$n_sample_removed <- n_sample_removed[bq$Batch]
bq$n_QC_removed     <- n_QC_removed[bq$Batch]
bq$n_ltQC_removed   <- n_ltQC_removed[bq$Batch]
bq$n_removed_total  <- bq$n_sample_removed + bq$n_QC_removed + bq$n_ltQC_removed
# Features removed by the per-batch filters, summed over both (per-step detail
# in batch_detection_filter.csv).
veto_sum <- function(col) {
  if (is.null(batch_veto)) return(setNames(rep(0L, nrow(bq)), bq$Batch))
  x <- tapply(batch_veto[[col]], factor(batch_veto$Batch, levels = bq$Batch), sum)
  x[is.na(x)] <- 0L
  setNames(as.integer(x), bq$Batch)
}
bq$n_features_failed       <- veto_sum("failed")[bq$Batch]
bq$n_features_failed_alone <- veto_sum("failed_alone")[bq$Batch]
# Batch rules (batch_qc.csv has the metrics behind each flag). A removed
# batch keeps its row here with zero counts.
bq$batch_flag    <- batch_qc$flag_reason[match(bq$Batch, batch_qc$Batch)]
bq$batch_removed <- bq$Batch %in% batch_qc$Batch[batch_qc$removed]
if (!is.null(batch_veto))
  write.csv(batch_veto, file.path(interdir, "batch_detection_filter.csv"), row.names = FALSE)

# Re-print: report_batch_summary() printed before the columns above were added.
cat("\n--- Batch quality summary (with pre-correction removals) ---\n")
print(bq, row.names = FALSE)

write.csv(bq, file.path(interdir, "batch_summary.csv"), row.names = FALSE)

# Run parameters for run_parameters.txt and the Settings sheets, built from
# KNOWN_CONFIG_KEYS (R/config.R) so a setting added there is recorded too.
resolved_param <- function(key) {
  switch(key,
    IN_XLSX           = if (input_mode == "msdial") in_xlsx else "(n/a)",
    IN_SAMPLE_LIST    = if (input_mode != "msdial") "(n/a)" else if (in_sample_list == "") "(none)" else in_sample_list,
    IN_FEATURE_TABLE  = if (input_mode == "xcms") in_feature_table else "(n/a)",
    IN_SAMPLE_SHEET   = if (input_mode == "xcms") in_sample_sheet else "(n/a)",
    IN_DETECTED_TABLE = if (input_mode != "xcms") "(n/a)" else if (in_detected_table == "") "(none)" else in_detected_table,
    IN_SAMPLE_QC      = if (input_mode != "xcms") "(n/a)" else if (in_sample_qc == "") "(none)" else in_sample_qc,
    PROJECT_FOLDER    = project_folder,
    COLUMN            = column,
    POLARITY          = polarity,
    N_CORES           = if (N_CORES_ENV == "") paste(N_CORES, "(auto)") else N_CORES,
    sample_type_rules = if (is.null(config$sample_type_rules)) "(built-in defaults)" else
                          paste(vapply(sample_type_rules, function(r) paste0(r$pattern, "->", r$type), ""),
                                collapse = "; "),
    format_param_value(get(key, envir = globalenv())))
}
run_params <- c(
  list("Run timestamp"  = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
       "Pipeline commit" = pipeline_commit(),
       "CONFIG_FILE"    = if (config_file == "") "(none)" else config_file,
       "INPUT_MODE"     = input_mode),
  setNames(lapply(KNOWN_CONFIG_KEYS, resolved_param), KNOWN_CONFIG_KEYS)
)
run_params_df <- data.frame(Parameter = names(run_params),
                            Value     = unlist(run_params, use.names = FALSE),
                            stringsAsFactors = FALSE)

writeLines(sprintf("%-28s%s", paste0(run_params_df$Parameter, ":"), run_params_df$Value),
           file.path(interdir, "run_parameters.txt"))

# Sanity check: injection order must be finite for all samples
bad_inj <- !is.finite(colData(data)$Injection_order)
if (any(bad_inj)) {
  cat("WARNING: samples with non-finite Injection_order:\n")
  print(as.data.frame(colData(data))[bad_inj,
    intersect(c("Sample_ID", "Original_name", "QC", "Batch", "Injection_order"),
              colnames(colData(data)))])
  stop("Non-finite injection orders found — fix the ", input_mode, "_to_notame() conversion before proceeding.")
} else {
  cat("Injection_order: OK\n")
}

# ─────────────────────────────────────────────────────────────────────────────
# 3) CORRECTION & OUTPUT (per method)
# ─────────────────────────────────────────────────────────────────────────────

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

if (SAVE_PRE_CORRECTION_PLOTS) {
  dir.create(file.path(output_dir, "pre_correction"), showWarnings = FALSE, recursive = TRUE)
  tryCatch(
    save_QC_plots(data, prefix = file.path(output_dir, "pre_correction/"), id = "Sample_ID",
                  perplexity = safe_perplexity(ncol(data))),
    error = function(e) message("WARNING: save_QC_plots failed (pre-correction): ", conditionMessage(e))
  )
}

old_summaries <- list.files(interdir, pattern = "^qc_summary_.+\\.csv$", full.names = TRUE)
if (length(old_summaries) > 0) file.remove(old_summaries)

# Raw reference (biological samples) for the within-batch signal-preservation
# metric. Not imputed: NAs are kept so within_batch_dist_r uses only observed values.
message("==> Building raw reference for signal-preservation metric")
raw_ref <- tryCatch({
  samp_idx <- which(colData(data)$QC == "Sample")
  mat      <- assay(data, 1)[, samp_idx, drop = FALSE]
  colnames(mat) <- colData(data)$Sample_ID[samp_idx]
  write.csv(as.data.frame(mat), file.path(output_dir, "raw_reference.csv"))
  mat
}, error = function(e) {
  message("WARNING: could not build raw reference (within_batch_dist_r will be NA): ", conditionMessage(e))
  NULL
})

if (QC_REFERENCE == "ltQC") {
  is_lt <- colData(data)$QC == "ltQC"
  if (sum(is_lt) < 2)
    stop("QC_REFERENCE=ltQC needs at least 2 ltQC injections after filtering; found ", sum(is_lt),
         ". Use QC_REFERENCE=QC.", call. = FALSE)
  message(sprintf("==> QC reference: ltQC across batches (%d injections in %d of %d batches), sQC within batches",
                  sum(is_lt), length(unique(colData(data)$Batch[is_lt])), length(unique(colData(data)$Batch))))
}

# One batch: methods that only act between batches are skipped (README
# "Choosing methods"), so those recipes repeat their drift step alone.
if (length(unique(colData(data)$Batch)) == 1) {
  idle <- Filter(function(m) parse_correction_method_spec(m)$batch %in% BETWEEN_BATCH_METHODS, CORRECTION_METHODS)
  if (length(idle))
    message("NOTE: the data has one batch, so the batch step of ", paste(idle, collapse = ", "),
            " is skipped: each gives what its drift step alone gives")
}

# Uncorrected baseline QC metrics. Nothing is fitted, so its held-out sQC
# are its own sQC.
tryCatch({
  base <- assess_quality(clamp_nonpositive(data, "(uncorrected)"))
  save_correction_summary(base, method = "uncorrected", interdir = interdir, raw_ref = raw_ref,
                          n_nonpositive = count_nonpositive(data),
                          heldout = if (QC_HOLDOUT_FOLDS > 0) heldout_qc_scores(base, mask = !is.na(assay(data, 1))))
}, error = function(e) message("WARNING: uncorrected baseline metrics failed: ", conditionMessage(e)))

write.csv(as.data.frame(colData(data)), file.path(output_dir, "sample_metadata.csv"), row.names = FALSE)

run_log <- new_run_log()

# Shared params for run_correction() (R/correction_methods.R). SERRF_NUM is
# capped at half the smallest per-batch QC count to avoid overfitting.
serrf_min_qc_per_batch <- if (any(colData(data)$QC == "QC"))
  min(table(colData(data)$Batch[colData(data)$QC == "QC"])) else 0L
serrf_num_eff <- max(1L, min(SERRF_NUM, floor(serrf_min_qc_per_batch / 2L)))
if (serrf_num_eff < SERRF_NUM)
  message("==> SERRF: reducing num from ", SERRF_NUM, " to ", serrf_num_eff,
          " (min QC per batch = ", serrf_min_qc_per_batch, ")")

params <- list(
  loess_qc_span = LOESS_QC_SPAN, loess_sample_span = LOESS_SAMPLE_SPAN,
  huber_qc_k = HUBER_QC_K, huber_sample_k = HUBER_SAMPLE_K,
  spline_qc_spar = SPLINE_QC_SPAR, spline_sample_spar = SPLINE_SAMPLE_SPAR,
  drift_sample_min_obs = DRIFT_SAMPLE_MIN_OBS,
  min_qc_per_batch = DRIFT_MIN_QC_PER_BATCH, min_qc_nonlinear = DRIFT_MIN_QC_NONLINEAR,
  min_ltqc_validate = DRIFT_MIN_LTQC_VALIDATE,
  min_qc_coverage = DRIFT_MIN_QC_COVERAGE,
  drift_hybrid_validate = DRIFT_HYBRID_VALIDATE,
  loess_qc_cv_spans = LOESS_QC_CV_SPANS, huber_qc_cv_ks = HUBER_QC_CV_KS,
  spline_qc_cv_spars = SPLINE_QC_CV_SPARS,
  auto_loess_spans = AUTO_LOESS_SPANS, auto_huber_ks = AUTO_HUBER_KS, auto_spline_spars = AUTO_SPLINE_SPARS,
  auto_sample_loess_spans = AUTO_SAMPLE_LOESS_SPANS, auto_sample_huber_ks = AUTO_SAMPLE_HUBER_KS,
  auto_sample_spline_spars = AUTO_SAMPLE_SPLINE_SPARS,
  auto_min_cv_obs = AUTO_MIN_CV_OBS, auto_min_improvement = AUTO_MIN_IMPROVEMENT,
  combat_mean_only = COMBAT_MEAN_ONLY, combat_par_prior = COMBAT_PAR_PRIOR,
  ruv_k = RUV_K, qc_reference = QC_REFERENCE,
  waveica_wf = WAVEICA_WF, waveica_k = WAVEICA_K, waveica_t = WAVEICA_T,
  waveica_alpha = WAVEICA_ALPHA,
  serrf_num_eff = serrf_num_eff, n_cores = N_CORES
)

for (method in CORRECTION_METHODS) {
  message("\n############################################################")
  message("# METHOD: ", toupper(method))
  message("############################################################")

  method_out   <- file.path(output_dir, sanitize_method_id(method))
  method_start <- Sys.time()
  set.seed(SEED)  # same random stream for every method, regardless of run order
  dir.create(file.path(method_out, "QC_plots"), showWarnings = FALSE, recursive = TRUE)

  result <- tryCatch({
    spec <- parse_correction_method_spec(method)
    if (!is.list(spec)) stop(spec)  # already preflight-checked; re-validated here defensively
    run_correction(data, drift_method = spec$drift, basis = spec$basis,
                   batch_method = spec$batch, params = params)
  }, error = function(e) {
    message("ERROR in method '", method, "': ", conditionMessage(e))
    message("Skipping.")
    run_log <<- log_method_result(run_log, method, "failed",
                                   as.numeric(difftime(Sys.time(), method_start, units = "secs")),
                                   error = conditionMessage(e))
    NULL
  })

  if (is.null(result)) next

  # Everything after the correction (metrics, normalisation, outputs) is also
  # guarded: an error here marks only this method as failed, not the run.
  n_out <- tryCatch({
    combined <- result$post
    obs_mask <- result$obs_mask

    # Same floor for every method, before any metric or output, so all methods
    # are judged on the same valid data. Any correction can give non-positive
    # values, which log-based metrics would drop or distort. Reported together
    # with the values SERRF, TIGER and QC-RSC replaced themselves.
    n_nonpositive <- count_nonpositive(combined) + sum(result$n_nonpositive)
    combined  <- clamp_nonpositive(combined, paste0("(", method, ")"))

    # Before PQN, so the held-out sQC and the samples are on the same scale.
    heldout <- if (QC_HOLDOUT_FOLDS > 0) {
      message("==> Held-out sQC check: refitting ", QC_HOLDOUT_FOLDS, " times, each without 1/",
              QC_HOLDOUT_FOLDS, " of the sQC")
      tryCatch(heldout_qc_scores(combined, heldout_qc_values(data, spec, params, QC_HOLDOUT_FOLDS, SEED), obs_mask),
               error = function(e) { message("WARNING: held-out sQC check failed: ", conditionMessage(e)); NULL })
    }

    # drift=auto: one row per batch x candidate (scores, which was selected).
    if (!is.null(result$drift_log)) {
      write.csv(result$drift_log, file.path(method_out, "auto_drift_selection.csv"), row.names = FALSE)
    }

    # batch_method=combat's parameter search (one row per candidate: D-ratio,
    # whether selected, features reverted -- see revert_nonfinite_combat()).
    n_reverted <- 0L
    if (!is.null(result$batch_log)) {
      write.csv(result$batch_log, file.path(method_out, "combat_selection.csv"), row.names = FALSE)
      sel <- result$batch_log[result$batch_log$selected, , drop = FALSE]
      if (nrow(sel) > 0) n_reverted <- sum(sel$n_reverted)
    }

    # Optional post-correction normalisation for dilution effects. Not
    # guarded on its own: if it fails, the method fails, rather than writing
    # un-normalised outputs under NORMALIZATION=pqn.
    if (NORMALIZATION == "pqn") {
      suppressPackageStartupMessages(library(pmp))
      classes    <- colData(combined)$QC
      qc_present <- any(classes == "QC")
      combined   <- pqn_normalisation(df = combined, classes = classes,
                                      qc_label = if (qc_present) "QC" else NULL)
      message("==> PQN normalisation applied (reference: ",
              if (qc_present) "pooled QC" else "median of samples", ")")
    }

    tryCatch(
      save_QC_plots(combined, prefix = file.path(method_out, "QC_plots/post_correction_"), id = "Sample_ID",
                    perplexity = safe_perplexity(ncol(combined))),
      error = function(e) message("WARNING: save_QC_plots failed (", method, "): ", conditionMessage(e))
    )

    combined <- assess_quality_observed(combined, obs_mask)
    if (QC_REFERENCE == "ltQC") {
      combined <- add_ltqc_quality(combined, mask = obs_mask)
      message(sprintf("  ltQC RSD computable for %d of %d features (>= 50%% of ltQC observed)",
                      sum(!is.na(rowData(combined)$ltQC_RSD_r)), nrow(combined)))
    }
    spec <- parse_correction_method_spec(method)
    save_correction_summary(combined, method = method, interdir = interdir, obs_mask = obs_mask, raw_ref = raw_ref,
                            n_nonpositive = n_nonpositive, n_reverted = n_reverted,
                            ltqc_used_in_selection = ltqc_used_in_selection(spec, params,
                                                                            as.data.frame(colData(data))),
                            heldout = heldout)
    # Same rule as the QC metrics: values missing before imputation don't count.
    se_obs <- combined
    assay(se_obs, 1, withDimnames = FALSE)[!obs_mask] <- NA
    report_batch_summary(se_obs, file = file.path(method_out, "batch_summary_post_correction.csv"))

    # Drop RUV W-factor columns from final output
    w_cols <- grep("^W_", colnames(colData(combined)), value = TRUE)
    if (length(w_cols) > 0)
      colData(combined) <- colData(combined)[, !colnames(colData(combined)) %in% w_cols]

    message("==> Writing output: ", method)
    combined <- add_batch_qc_metrics(combined, dratio = QC_REFERENCE == "ltQC", mask = obs_mask)

    method_settings_df <- function(feature_set_label) {
      rbind(run_params_df,
            data.frame(Parameter = c("CORRECTION_METHOD", "FEATURE_SET"),
                       Value     = c(method, feature_set_label),
                       stringsAsFactors = FALSE))
    }

    # Writes the full and the clustered results workbooks for one feature set.
    write_outputs <- function(se, suffix, feature_set_label) {
      if (nrow(se) == 0) {
        message("    No features pass (", feature_set_label, ") -- results*", suffix, ".xlsx not written")
        return(invisible())
      }
      settings_df <- method_settings_df(feature_set_label)
      write_results_workbook(se, feature_annotations, settings_df,
                              file = file.path(method_out, paste0("results_full", suffix, ".xlsx")))
      # corr_thresh 0.95 instead of notame's 0.9: better to leave two features of
      # one compound unclustered than to merge two distinct ones. rt_window and
      # d_thresh stay at notame's defaults (1 s, 0.8).
      se_c <- tryCatch(compress_clusters(cluster_features(se, all_features = TRUE, corr_thresh = 0.95)),
                       error = function(e) { message("WARNING: clustering failed: ", conditionMessage(e)); NULL })
      if (!is.null(se_c)) {
        write_results_workbook(se_c, feature_annotations, settings_df,
                                file = file.path(method_out, paste0("results_clustered", suffix, ".xlsx")))
      }
    }

    # Full feature set
    write_outputs(combined, "", "All features")

    # Quality filters after correction (Broadhurst et al. 2018): QC RSD and,
    # unless D_RATIO_THRESHOLD = 0, D-ratio (robust: MAD(QC) / MAD(Sample)).
    # QC_REFERENCE = QC: both files use sQC. ltQC: _rsdXX uses ltQC RSD and
    # D-ratio; _batchrsdXX uses per-batch sQC RSD and D-ratio, each in >= 50%
    # of batches.
    rd       <- as.data.frame(rowData(combined))
    use_lt   <- QC_REFERENCE == "ltQC"
    below    <- function(x, thr) !is.na(x) & x < thr
    frac_batches_below <- function(prefix, thr) {
      cols <- grep(paste0("^", prefix), colnames(rd), value = TRUE)
      if (length(cols) == 0) return(rep(NA_real_, nrow(rd)))
      rowMeans(as.matrix(rd[, cols, drop = FALSE]) < thr, na.rm = TRUE)
    }
    use_dratio <- D_RATIO_THRESHOLD > 0
    all_kept   <- rep(TRUE, nrow(rd))

    # Study-wide filter
    rsd_suffix <- paste0("_rsd", round(RSD_THRESHOLD * 100))
    tryCatch({
      ref        <- if (use_lt) "ltQC" else "QC"
      ref_rsd    <- if (use_lt) rd$ltQC_RSD_r     else rd$RSD_r
      ref_dratio <- if (use_lt) rd$ltQC_D_ratio_r else rd$D_ratio_r
      global_keep <- below(ref_rsd, RSD_THRESHOLD) &
        (if (use_dratio) below(ref_dratio, D_RATIO_THRESHOLD) else all_kept)
      write_outputs(combined[global_keep, ], rsd_suffix,
                    sprintf("%s RSD < %.0f%%%s", ref, RSD_THRESHOLD * 100,
                            if (use_dratio) sprintf(", %s D-ratio < %.0f%%", ref, D_RATIO_THRESHOLD * 100) else ""))
    }, error = function(e) message("WARNING: global RSD filter export failed (", method, "): ", conditionMessage(e)))

    # Batchwise filter (pass in >= 50% of batches)
    rsd_frac <- frac_batches_below("RSD_r_", RSD_THRESHOLD)
    if (any(grepl("^RSD_r_", colnames(rd)))) {
      tryCatch({
        batch_dratio_keep <- if (!use_dratio) all_kept
          else if (use_lt) { f <- frac_batches_below("D_ratio_r_", D_RATIO_THRESHOLD); !is.na(f) & f >= 0.5 }
          else below(rd$D_ratio_r, D_RATIO_THRESHOLD)
        rsd_txt <- sprintf("QC RSD < %.0f%%", RSD_THRESHOLD * 100)
        dr_txt  <- sprintf("D-ratio < %.0f%%", D_RATIO_THRESHOLD * 100)
        label <- if (!use_dratio) sprintf("Per-batch %s in >= 50%% of batches", rsd_txt)
          else if (use_lt) sprintf("Per-batch %s and %s, each in >= 50%% of batches", rsd_txt, dr_txt)
          else sprintf("Per-batch %s in >= 50%% of batches, %s", rsd_txt, dr_txt)
        write_outputs(combined[!is.na(rsd_frac) & rsd_frac >= 0.5 & batch_dratio_keep, ],
                      paste0("_batchrsd", round(RSD_THRESHOLD * 100)), label)
      }, error = function(e) message("WARNING: batchwise RSD filter export failed (", method, "): ", conditionMessage(e)))
    }
    nrow(combined)
  }, error = function(e) {
    message("ERROR after correction in method '", method, "': ", conditionMessage(e))
    message("Skipping the rest of this method (its output folder may be incomplete).")
    conditionMessage(e)
  })
  if (is.character(n_out)) {
    # keep a half-finished method out of the ranking
    unlink(file.path(interdir, paste0("qc_summary_", sanitize_method_id(method), ".csv")))
    run_log <- log_method_result(run_log, method, "failed",
                                 as.numeric(difftime(Sys.time(), method_start, units = "secs")),
                                 error = paste("after correction:", n_out))
    next
  }

  run_log <- log_method_result(run_log, method, "success",
                                as.numeric(difftime(Sys.time(), method_start, units = "secs")),
                                n_features = n_out)
}

run_log_df <- write_run_log(run_log, interdir)

tryCatch(compare_corrections(interdir, output_dir),
         error = function(e) message("WARNING: method comparison failed: ", conditionMessage(e)))

primary_input <- if (input_mode == "xcms") in_feature_table else in_xlsx
tryCatch(
  write_run_report(interdir, output_dir, mode_label, primary_input, run_params_df, run_log_df),
  error = function(e) message("WARNING: report generation failed: ", conditionMessage(e))
)

# A failed recipe fails the run (exit status 1), after everything else has
# been written, so scripts and the GUI notice it.
failed <- run_log_df$method[run_log_df$status == "failed"]
if (length(failed) > 0)
  stop(length(failed), " of ", nrow(run_log_df), " recipe(s) failed (", paste(failed, collapse = ", "),
       "); see run_log.csv. Output at: ", output_dir, call. = FALSE)
message("==> FINISHED. Output at: ", output_dir)
