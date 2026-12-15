# ─────────────────────────────────────────────────────────────────────────────
# Settings table and recipe advice for the GUI (app/app.R).
# SETTINGS names must match KNOWN_CONFIG_KEYS (tests/run_tests.R checks this).
# Defaults come from notame-workflow.r (settings_defaults()), not from here.
# applies: "all", "msdial", "xcms", or space-separated recipe tokens
# ("drift:<method>", "drift:any", "basis:<basis>", "batch:<method>"); a
# setting shows when any token matches the input type or a chosen recipe.
# recipe_advice() / recipe_cautions() encode README "Choosing methods".
# ─────────────────────────────────────────────────────────────────────────────

SETTINGS <- read.table(header = TRUE, sep = "|", strip.white = TRUE, quote = "", comment.char = "",
                       stringsAsFactors = FALSE, text = "
name | group | level | applies | help
IN_XLSX | Input | main | msdial | MSDIAL alignment export (.xlsx)
IN_FEATURE_TABLE | Input | main | xcms | XCMS feature table (.csv)
IN_SAMPLE_SHEET | Input | main | xcms | Sample sheet (.xlsx)
IN_DETECTED_TABLE | Input | main | xcms | Optional: which values were detected peaks (TRUE) or gap-filled (FALSE)
IN_SAMPLE_QC | Input | main | xcms | Optional: peak-picking QC report (.csv); excludes injections with a low injection_ratio
QC_MIN_INJECTION_RATIO | Input | advanced | xcms | With IN_SAMPLE_QC: exclude a QC/ltQC whose injection_ratio is below this
SAMPLE_MIN_INJECTION_RATIO | Input | advanced | xcms | With IN_SAMPLE_QC: exclude a Sample whose injection_ratio is below this
FORCE_RECONVERT | Input | advanced | all | Re-run the conversion even if a cached result exists
PROJECT_FOLDER | Run | main | all | Root output folder
COLUMN | Run | main | all | Chromatographic column, e.g. RP or HILIC
POLARITY | Run | main | all | POS or NEG
QC_REFERENCE | Run | main | all | QC: one sQC pool for the study. ltQC: sQC pools per batch, ltQC across batches
CORRECTION_METHODS | Run | main | all | Comma-separated drift:basis:batch recipes
MIN_QC_SAMPLE_DETECTION | Sample and batch removal | advanced | all | Remove a QC/ltQC with fewer than this fraction of features detected
MIN_SAMPLE_DETECTION | Sample and batch removal | advanced | all | The same floor for biological samples (0 = off)
QC_OUTLIER_MAD_K | Sample and batch removal | advanced | all | Remove a QC/ltQC that is a PCA outlier within its batch, at median + K x MAD (0 = off)
QC_OUTLIER_MIN_N | Sample and batch removal | advanced | all | Min samples of a group in a batch for the outlier check
BATCH_MISSING_MAD_K | Sample and batch removal | advanced | all | Flag a batch whose missingness is more than K MADs above the median batch (0 = off)
MAX_BATCH_REMOVED_FRAC | Sample and batch removal | advanced | all | Flag a batch that lost more than this fraction of its injections (1 = off)
MIN_BATCH_SAMPLES | Sample and batch removal | advanced | all | Flag a batch with fewer biological samples left (0 = off)
BATCH_QC_REMOVE | Sample and batch removal | main | all | TRUE removes flagged batches; FALSE only reports them
BLANK_RATIO | Feature filters | advanced | all | Remove features with mean(Sample) <= ratio x mean(solvent blank); empty = off
LOW_INT_FILTER | Feature filters | advanced | all | Remove features whose median measured sQC intensity is below this, e.g. the minimum peak height used in peak picking; empty = off
QC_DETECTION_LIMIT | Feature filters | advanced | all | Min detection rate in sQC (Broadhurst: > 70%)
SAMPLE_DETECTION_LIMIT | Feature filters | advanced | all | Min detection rate in biological samples
MIN_BATCH_DETECTION | Feature filters | advanced | all | Min values a feature needs in every batch (0 = off)
MIN_BATCH_DETECTION_FRAC | Feature filters | advanced | all | Min fraction of each batch's injections (QC included) a feature must be detected in (0 = off)
MIN_BATCH_PASS_FRAC | Feature filters | advanced | all | Share of batches that must pass MIN_BATCH_DETECTION_FRAC
QC_RSD_FILTER | Feature filters | advanced | all | Remove features with sQC RSD above this before correction; empty = off
RSD_THRESHOLD | Output filters | main | all | RSD cutoff for the _rsdXX and _batchrsdXX outputs
D_RATIO_THRESHOLD | Output filters | advanced | all | D-ratio cutoff, applied with RSD_THRESHOLD (0 = off)
DRIFT_MIN_QC_PER_BATCH | Drift correction | main | drift:any batch:pmp_qcrsc | Min sQC a batch needs for a QC-based drift fit
DRIFT_MIN_QC_NONLINEAR | Drift correction | main | drift:any batch:pmp_qcrsc | Min sQC for a nonlinear fit; below it Huber, or uncorrected for tiger and pmp_qcrsc (0 = off)
DRIFT_MIN_QC_COVERAGE | Drift correction | advanced | drift:any | Min share of a batch injected between its first and last sQC for a QC fit
DRIFT_MIN_LTQC_VALIDATE | Drift correction | advanced | basis:hybrid drift:auto | Min ltQC to check a samples-based fit
DRIFT_HYBRID_VALIDATE | Drift correction | advanced | basis:hybrid | FALSE always keeps the samples fit, without the ltQC check
DRIFT_SAMPLE_MIN_OBS | Drift correction | advanced | basis:samples basis:hybrid | Min sample values per feature for a samples-based fit
LOESS_QC_SPAN | Drift correction | advanced | drift:loess | LOESS span for the QC fit (higher = smoother)
LOESS_SAMPLE_SPAN | Drift correction | advanced | drift:loess | LOESS span for the samples fit
HUBER_QC_K | Drift correction | advanced | drift:huber drift:loess drift:spline drift:notame_spline | Huber constant for the QC fit (also the fallback when a batch has too few sQC for a nonlinear fit)
HUBER_SAMPLE_K | Drift correction | advanced | drift:huber | Huber constant for the samples fit
SPLINE_QC_SPAR | Drift correction | advanced | drift:spline | Smoothing-spline spar for the QC fit
SPLINE_SAMPLE_SPAR | Drift correction | advanced | drift:spline | Smoothing-spline spar for the samples fit
LOESS_QC_CV_SPANS | Drift correction | advanced | drift:loess | Candidate spans chosen per feature by CV; empty = off
HUBER_QC_CV_KS | Drift correction | advanced | drift:huber | Candidate k values chosen per feature by CV; empty = off
SPLINE_QC_CV_SPARS | Drift correction | advanced | drift:spline | Candidate spar values chosen per feature by CV; empty = off
AUTO_LOESS_SPANS | Drift correction | advanced | drift:auto | LOESS spans auto tries in its QC tier
AUTO_HUBER_KS | Drift correction | advanced | drift:auto | Huber k values auto tries in its QC tier
AUTO_SPLINE_SPARS | Drift correction | advanced | drift:auto | Spline spar values auto tries in its QC tier
AUTO_SAMPLE_LOESS_SPANS | Drift correction | advanced | drift:auto | LOESS spans auto tries in its samples tier
AUTO_SAMPLE_HUBER_KS | Drift correction | advanced | drift:auto | Huber k values auto tries in its samples tier
AUTO_SAMPLE_SPLINE_SPARS | Drift correction | advanced | drift:auto | Spline spar values auto tries in its samples tier
AUTO_MIN_CV_OBS | Drift correction | advanced | drift:auto | Min sQC values per feature for auto's QC tier
AUTO_MIN_IMPROVEMENT | Drift correction | advanced | drift:auto | How much better than no correction a candidate must score (0.05 = 5%)
COMBAT_MEAN_ONLY | Batch correction | main | batch:combat | TRUE adjusts batch means only; FALSE also equalises the spread; auto tries both
COMBAT_PAR_PRIOR | Batch correction | advanced | batch:combat | Parametric (TRUE) or non-parametric (FALSE) prior; auto tries both
RUV_K | Batch correction | main | batch:ruv_s | Factors of unwanted variation
SERRF_NUM | Batch correction | advanced | batch:serrf | Correlated features used as predictors per feature
WAVEICA_ALPHA | Batch correction | advanced | batch:waveica | ICA trade-off; a list = search
WAVEICA_T | Batch correction | main | batch:waveica | A component with a batch p-value below this is removed (higher = more aggressive); a list = search
WAVEICA_K | Batch correction | advanced | batch:waveica | Number of components, a number or auto; a list = search
WAVEICA_WF | Batch correction | advanced | batch:waveica | Wavelet family
NORMALIZATION | After correction and runtime | advanced | all | none or pqn
SAVE_PRE_CORRECTION_PLOTS | After correction and runtime | advanced | all | QC plots before correction (slow on large data)
N_CORES | After correction and runtime | main | all | Worker processes; empty = all available minus one
IMPUTE_NTREE | After correction and runtime | advanced | all | Trees per forest in RF imputation (50 about halves the time)
IMPUTE_MAXITER | After correction and runtime | advanced | all | Max RF imputation iterations
SEED | After correction and runtime | advanced | all | Random seed
")

# Defaults as written in notame-workflow.r: get_env("NAME", "default").
settings_defaults <- function(script = "notame-workflow.r") {
  src  <- paste(readLines(script, warn = FALSE), collapse = "\n")
  pat  <- 'get_env\\("([A-Z_0-9]+)",\\s*"([^"]*)"\\)'
  hits <- regmatches(src, gregexpr(pat, src, perl = TRUE))[[1]]
  vals <- sub(pat, "\\2", hits, perl = TRUE)
  names(vals) <- sub(pat, "\\1", hits, perl = TRUE)
  vals[!duplicated(names(vals))]
}

# Tokens of the chosen recipes, matched against SETTINGS$applies.
recipe_tokens <- function(recipes) {
  unique(unlist(lapply(recipes, function(r) {
    p <- parse_correction_method_spec(r)
    if (!is.list(p)) return(NULL)
    c(paste0("drift:", p$drift), paste0("basis:", p$basis), paste0("batch:", p$batch),
      if (p$drift != "none") "drift:any")
  })))
}

# The settings that apply to this input type and these recipes.
settings_for <- function(recipes, input_type) {
  tokens <- c("all", input_type, recipe_tokens(recipes))
  SETTINGS[vapply(strsplit(SETTINGS$applies, " "), function(a) any(a %in% tokens), logical(1)), ]
}

# Why a recipe is a poor fit for this study; character(0) if it fits.
recipe_cautions <- function(recipe, qc_reference = "QC", randomised = TRUE, incomplete = FALSE) {
  p <- parse_correction_method_spec(recipe)
  if (!is.list(p)) return(p)
  out <- character(0)
  if (!randomised && p$batch %in% c("combat", "limma", "waveica", "serrf"))
    out <- c(out, "lines batches up on the samples, so it also removes biology that differs between batches")
  if (!randomised && p$basis == "samples")
    out <- c(out, "fits drift on the samples, so it needs a randomised run order")
  if (identical(qc_reference, "ltQC") && p$batch %in% c("pmp_qcrsc", "batchcorr"))
    out <- c(out, "lines up per-batch sQC pools, which only equalises batch means")
  if (incomplete && (p$basis == "qc" || p$drift %in% c("notame_spline", "tiger") || p$batch == "pmp_qcrsc"))
    out <- c(out, "leaves batches without enough sQC uncorrected")
  if (incomplete && p$batch %in% c("serrf", "batchcorr"))
    out <- c(out, "stops the run if a batch lacks usable sQC")
  if (incomplete && p$batch == "ruv_s")
    out <- c(out, "a batch without QC replicates has nothing to anchor its batch effect")
  out
}

# Recipes to start with and to compare. The comparison list drops recipes
# with cautions for this study.
recipe_advice <- function(qc_reference = "QC", randomised = TRUE, incomplete = FALSE) {
  design <- if (identical(qc_reference, "ltQC")) "B" else "A"
  advice <- switch(paste(design, randomised),
    "A TRUE"  = list(start = "auto:hybrid:combat",
                     compare = c("tiger:qc:none", "none:none:serrf", "auto:hybrid:waveica")),
    "A FALSE" = list(start = "auto:hybrid:ruv_s",
                     compare = c("tiger:qc:none", "notame_spline:qc:ruv_s", "none:none:pmp_qcrsc")),
    "B TRUE"  = list(start = "auto:hybrid:combat",
                     compare = c("tiger:qc:combat", "auto:hybrid:ruv_s", "auto:hybrid:waveica")),
    "B FALSE" = list(start = "auto:hybrid:ruv_s", compare = "tiger:qc:ruv_s"))
  advice$compare <- Filter(function(r) length(recipe_cautions(r, qc_reference, randomised, incomplete)) == 0,
                           advice$compare)
  advice
}
