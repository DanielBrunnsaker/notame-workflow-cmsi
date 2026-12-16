# ─────────────────────────────────────────────────────────────────────────────
# Settings table and recipe advice for the GUI (app/app.R).
# SETTINGS names must match KNOWN_CONFIG_KEYS (tests/run_tests.R checks this).
# Defaults come from notame-workflow.r (settings_defaults()), not from here.
# type: file:<ext>, dir, bool, choice:<a/b/c>, number, list (comma-separated)
# or text; label: the name the GUI shows.
# applies: "all", "msdial", "xcms", or space-separated recipe tokens
# ("drift:<method>", "drift:any", "basis:<basis>", "batch:<method>"); a
# setting shows when any token matches the input type or a chosen recipe.
# recipe_advice() / recipe_cautions() encode README "Choosing methods".
# ─────────────────────────────────────────────────────────────────────────────

SETTINGS <- read.table(header = TRUE, sep = "|", strip.white = TRUE, quote = "", comment.char = "",
                       stringsAsFactors = FALSE, text = "
name | group | level | applies | type | label | help
IN_XLSX | Input | main | msdial | file:xlsx | MSDIAL alignment export | MSDIAL alignment export (.xlsx)
IN_SAMPLE_LIST | Input | main | msdial | file:xlsx,csv | Sample list (optional) | Optional (.xlsx or .csv): name (column header in the export), type, batch, injection_order. Needed if the file names don't follow the naming convention and the export has no File type / Injection order / Batch ID rows
IN_FEATURE_TABLE | Input | main | xcms | file:csv | Feature table | XCMS feature table (.csv)
IN_SAMPLE_SHEET | Input | main | xcms | file:xlsx | Sample sheet | Sample sheet (.xlsx)
IN_DETECTED_TABLE | Input | main | xcms | file:csv | Detected-peaks table (optional) | Optional: which values were detected peaks (TRUE) or gap-filled (FALSE)
IN_SAMPLE_QC | Input | main | xcms | file:csv | Peak-picking QC report (optional) | Optional: peak-picking QC report (.csv); excludes injections with a low injection_ratio
QC_MIN_INJECTION_RATIO | Input | advanced | xcms | number | Min injection ratio, QC | With IN_SAMPLE_QC: exclude a QC/ltQC whose injection_ratio is below this
SAMPLE_MIN_INJECTION_RATIO | Input | advanced | xcms | number | Min injection ratio, samples | With IN_SAMPLE_QC: exclude a Sample whose injection_ratio is below this
FORCE_RECONVERT | Input | advanced | all | bool | Redo the conversion | Re-run the conversion even if a cached result exists
PROJECT_FOLDER | Run | main | all | dir | Output folder | Root output folder
COLUMN | Run | main | all | text | Column | Chromatographic column, e.g. RP or HILIC
POLARITY | Run | main | all | choice:POS/NEG | Polarity | POS or NEG
QC_REFERENCE | Run | main | all | choice:QC/ltQC | QC reference | QC: one sQC pool for the study. ltQC: sQC pools per batch, ltQC across batches
CORRECTION_METHODS | Run | main | all | text | Recipes | Comma-separated drift:basis:batch recipes
MIN_QC_SAMPLE_DETECTION | Sample and batch removal | advanced | all | number | Min features detected, QC injection | Remove a QC/ltQC with fewer than this fraction of features detected
MIN_SAMPLE_DETECTION | Sample and batch removal | advanced | all | number | Min features detected, sample injection | The same floor for biological samples (0 = off)
QC_OUTLIER_MAD_K | Sample and batch removal | advanced | all | number | QC outlier cutoff (MADs) | Remove a QC/ltQC that is a PCA outlier within its batch, at median + K x MAD (0 = off)
QC_OUTLIER_MIN_N | Sample and batch removal | advanced | all | number | Min QC in a batch for the outlier check | Min samples of a group in a batch for the outlier check
BATCH_MISSING_MAD_K | Sample and batch removal | advanced | all | number | Batch missingness cutoff (MADs) | Flag a batch whose missingness is more than K MADs above the median batch (0 = off)
MAX_BATCH_REMOVED_FRAC | Sample and batch removal | advanced | all | number | Max share of a batch removed | Flag a batch that lost more than this fraction of its injections (1 = off)
MIN_BATCH_SAMPLES | Sample and batch removal | advanced | all | number | Min samples left in a batch | Flag a batch with fewer biological samples left (0 = off)
BATCH_QC_REMOVE | Sample and batch removal | main | all | bool | Remove flagged batches | TRUE removes flagged batches; FALSE only reports them
BLANK_RATIO | Feature filters | main | all | number | Blank filter ratio | Remove features with mean(Sample) <= ratio x mean(solvent blank); empty = off
LOW_INT_FILTER | Feature filters | main | all | number | Min median sQC intensity | Remove features whose median measured sQC intensity is below this, e.g. the minimum peak height used in peak picking; empty = off
QC_DETECTION_LIMIT | Feature filters | advanced | all | number | Min detection rate in sQC | Min detection rate in sQC (Broadhurst: > 70%)
SAMPLE_DETECTION_LIMIT | Feature filters | advanced | all | number | Min detection rate in samples | Min detection rate in biological samples
MIN_BATCH_DETECTION | Feature filters | advanced | all | number | Min values in every batch | Min values a feature needs in every batch (0 = off)
MIN_BATCH_DETECTION_FRAC | Feature filters | advanced | all | number | Min detection rate per batch | Min fraction of each batch's injections (QC included) a feature must be detected in (0 = off)
MIN_BATCH_PASS_FRAC | Feature filters | advanced | all | number | Share of batches that must pass | Share of batches that must pass MIN_BATCH_DETECTION_FRAC
QC_RSD_FILTER | Feature filters | advanced | all | number | Max sQC RSD before correction | Remove features with sQC RSD above this before correction; empty = off
RSD_THRESHOLD | Output filters | main | all | number | RSD cutoff for the filtered outputs | RSD cutoff for the _rsdXX and _batchrsdXX outputs
D_RATIO_THRESHOLD | Output filters | advanced | all | number | D-ratio cutoff for the filtered outputs | D-ratio cutoff, applied with RSD_THRESHOLD (0 = off)
DRIFT_MIN_QC_PER_BATCH | Drift correction | main | drift:any batch:pmp_qcrsc batch:tiger | number | Min sQC per batch | Min sQC a batch needs for a QC-based drift fit
DRIFT_MIN_QC_NONLINEAR | Drift correction | main | drift:any batch:pmp_qcrsc batch:tiger | number | Min sQC for a nonlinear fit | Min sQC for a nonlinear fit; below it Huber, or uncorrected for tiger and pmp_qcrsc (0 = off)
DRIFT_MIN_QC_COVERAGE | Drift correction | advanced | drift:any batch:tiger | number | Min share of the run covered by sQC | Min share of a batch injected between its first and last sQC for a QC fit
DRIFT_MIN_LTQC_VALIDATE | Drift correction | advanced | basis:hybrid drift:auto | number | Min ltQC to check a samples fit | Min ltQC to check a samples-based fit
DRIFT_HYBRID_VALIDATE | Drift correction | advanced | basis:hybrid | bool | Check samples fits against the ltQC | FALSE always keeps the samples fit, without the ltQC check
DRIFT_SAMPLE_MIN_OBS | Drift correction | advanced | basis:samples basis:hybrid | number | Min sample values for a samples fit | Min sample values per feature for a samples-based fit
LOESS_QC_SPAN | Drift correction | advanced | drift:loess | number | LOESS span, QC fit | LOESS span for the QC fit (higher = smoother)
LOESS_SAMPLE_SPAN | Drift correction | advanced | drift:loess | number | LOESS span, samples fit | LOESS span for the samples fit
HUBER_QC_K | Drift correction | advanced | drift:huber drift:loess drift:spline drift:notame_spline | number | Huber k, QC fit | Huber constant for the QC fit (also the fallback when a batch has too few sQC for a nonlinear fit)
HUBER_SAMPLE_K | Drift correction | advanced | drift:huber | number | Huber k, samples fit | Huber constant for the samples fit
SPLINE_QC_SPAR | Drift correction | advanced | drift:spline | number | Spline spar, QC fit | Smoothing-spline spar for the QC fit
SPLINE_SAMPLE_SPAR | Drift correction | advanced | drift:spline | number | Spline spar, samples fit | Smoothing-spline spar for the samples fit
LOESS_QC_CV_SPANS | Drift correction | advanced | drift:loess | list | LOESS spans to choose from by CV | Candidate spans chosen per feature by CV; empty = off
HUBER_QC_CV_KS | Drift correction | advanced | drift:huber | list | Huber k values to choose from by CV | Candidate k values chosen per feature by CV; empty = off
SPLINE_QC_CV_SPARS | Drift correction | advanced | drift:spline | list | Spline spar values to choose from by CV | Candidate spar values chosen per feature by CV; empty = off
AUTO_LOESS_SPANS | Drift correction | advanced | drift:auto | list | auto: LOESS spans, QC tier | LOESS spans auto tries in its QC tier
AUTO_HUBER_KS | Drift correction | advanced | drift:auto | list | auto: Huber k values, QC tier | Huber k values auto tries in its QC tier
AUTO_SPLINE_SPARS | Drift correction | advanced | drift:auto | list | auto: spline spars, QC tier | Spline spar values auto tries in its QC tier
AUTO_SAMPLE_LOESS_SPANS | Drift correction | advanced | drift:auto | list | auto: LOESS spans, samples tier | LOESS spans auto tries in its samples tier
AUTO_SAMPLE_HUBER_KS | Drift correction | advanced | drift:auto | list | auto: Huber k values, samples tier | Huber k values auto tries in its samples tier
AUTO_SAMPLE_SPLINE_SPARS | Drift correction | advanced | drift:auto | list | auto: spline spars, samples tier | Spline spar values auto tries in its samples tier
AUTO_MIN_CV_OBS | Drift correction | advanced | drift:auto | number | auto: min sQC values for the QC tier | Min sQC values per feature for auto's QC tier
AUTO_MIN_IMPROVEMENT | Drift correction | advanced | drift:auto | number | auto: min improvement over uncorrected | How much better than no correction a candidate must score (0.05 = 5%)
COMBAT_MEAN_ONLY | Batch correction | main | batch:combat | choice:auto/TRUE/FALSE | ComBat: adjust batch means only | TRUE adjusts batch means only; FALSE also equalises the spread; auto tries both
COMBAT_PAR_PRIOR | Batch correction | advanced | batch:combat | choice:auto/TRUE/FALSE | ComBat: parametric prior | Parametric (TRUE) or non-parametric (FALSE) prior; auto tries both
RUV_K | Batch correction | main | batch:ruv_s | number | RUV-S: factors of unwanted variation | Factors of unwanted variation
SERRF_NUM | Batch correction | advanced | batch:serrf | number | SERRF: predictors per feature | Correlated features used as predictors per feature
WAVEICA_ALPHA | Batch correction | advanced | batch:waveica | list | WaveICA: alpha values | ICA trade-off; a list = search
WAVEICA_T | Batch correction | main | batch:waveica | list | WaveICA: t values | A component with a batch p-value below this is removed (higher = more aggressive); a list = search
WAVEICA_K | Batch correction | advanced | batch:waveica | list | WaveICA: K values | Number of components, a number or auto; a list = search
WAVEICA_WF | Batch correction | advanced | batch:waveica | text | WaveICA: wavelet | Wavelet family
QC_HOLDOUT_FOLDS | Run | main | all | number | Held-out sQC check: folds | With k folds, each recipe is refitted k more times, each time without 1/k of the sQC, and scored on the sQC it did not see: a fair comparison when the data has no ltQC. 0 = off. Only with one sQC pool for the study (QC_REFERENCE=QC)
NORMALIZATION | After correction and runtime | advanced | all | choice:none/pqn | Normalisation after correction | none or pqn
SAVE_PRE_CORRECTION_PLOTS | After correction and runtime | advanced | all | bool | QC plots before correction | QC plots before correction (slow on large data)
N_CORES | After correction and runtime | main | all | number | CPU cores | Worker processes; empty = all available minus one
IMPUTE_NTREE | After correction and runtime | advanced | all | number | RF imputation: trees per forest | Trees per forest in RF imputation (50 about halves the time)
IMPUTE_MAXITER | After correction and runtime | advanced | all | number | RF imputation: max iterations | Max RF imputation iterations
SEED | After correction and runtime | advanced | all | number | Random seed | Random seed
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

# Batch methods that fill gaps with LoD/2 placeholders before they fit
# (README "Choosing methods"); combat, limma and pmp_qcrsc fit around gaps.
PLACEHOLDER_METHODS <- c("ruv_s", "waveica", "serrf", "tiger", "batchcorr")

# Why a recipe is a poor fit for this study; character(0) if it fits.
# ltqc: "all" (in every batch), "some" or "none"; gaps: many missing values.
recipe_cautions <- function(recipe, qc_reference = "QC", randomised = TRUE, incomplete = FALSE,
                            one_batch = FALSE, ltqc = "all", gaps = FALSE) {
  p <- parse_correction_method_spec(recipe)
  if (!is.list(p)) return(p)
  out <- character(0)
  if (one_batch && p$batch %in% BETWEEN_BATCH_METHODS)
    out <- c(out, "only acts between batches, so with one batch it is skipped and the recipe repeats its drift step")
  if (!randomised && !one_batch && p$batch %in% c("combat", "limma", "waveica", "serrf"))
    out <- c(out, "lines batches up on the samples, so it also removes biology that differs between batches")
  if (!randomised && p$basis == "samples")
    out <- c(out, "fits drift on the samples, so it needs a randomised run order")
  if (identical(qc_reference, "ltQC") && p$batch %in% c("tiger", "pmp_qcrsc", "batchcorr"))
    out <- c(out, "lines batches up on the sQC, so it needs one sQC pool for the whole study; with a new pool per batch the run stops")
  if (incomplete && (p$basis == "qc" || p$drift == "notame_spline" || p$batch %in% c("pmp_qcrsc", "tiger")))
    out <- c(out, "leaves batches without enough sQC uncorrected")
  if (incomplete && p$basis == "hybrid" && ltqc != "all")
    out <- c(out, "leaves a batch without enough sQC and without ltQC uncorrected: its samples fit can't be checked")
  if (incomplete && p$batch %in% c("serrf", "batchcorr"))
    out <- c(out, "stops the run if a batch lacks usable sQC")
  if (incomplete && p$batch == "ruv_s")
    out <- c(out, "a batch without QC replicates has nothing to anchor its batch effect")
  if (identical(qc_reference, "ltQC") && ltqc == "some" && p$batch == "ruv_s")
    out <- c(out, "a batch without ltQC has nothing to anchor it to the other batches")
  if (gaps && p$batch %in% PLACEHOLDER_METHODS)
    out <- c(out, "fills the gaps with half the feature's minimum before it fits, so with many gaps these placeholders shape the correction")
  out
}

# Recipes to start with and to compare. The comparison list drops recipes
# with cautions for this study. With one batch only drift matters. With many
# gaps, recipes that fit around them are added (and dropped again where they
# don't fit the study).
recipe_advice <- function(qc_reference = "QC", randomised = TRUE, incomplete = FALSE, one_batch = FALSE,
                          ltqc = "all", gaps = FALSE) {
  pool <- if (identical(qc_reference, "ltQC")) "per_batch" else "one"
  advice <- if (one_batch) list(start = "auto:hybrid:none",
                                compare = c("none:none:tiger", "none:none:serrf", "notame_spline:qc:none"))
  else switch(paste(pool, randomised),
    "one TRUE"        = list(start = "auto:hybrid:combat",
                             compare = c("none:none:tiger", "none:none:serrf", "none:none:waveica")),
    "one FALSE"       = list(start = "auto:hybrid:ruv_s",
                             compare = c("none:none:tiger", "notame_spline:qc:ruv_s", "none:none:pmp_qcrsc")),
    "per_batch TRUE"  = list(start = "auto:hybrid:combat",
                             compare = c("auto:hybrid:ruv_s", "none:none:waveica")),
    "per_batch FALSE" = list(start = "auto:hybrid:ruv_s", compare = "notame_spline:qc:ruv_s"))
  if (gaps) advice$compare <- unique(c(advice$compare, "auto:hybrid:limma", "none:none:pmp_qcrsc"))
  advice$compare <- Filter(function(r) length(recipe_cautions(r, qc_reference, randomised, incomplete, one_batch,
                                                              ltqc, gaps)) == 0,
                           setdiff(advice$compare, advice$start))
  advice
}
