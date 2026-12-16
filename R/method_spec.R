# ─────────────────────────────────────────────────────────────────────────────
# Correction method specs. Each CORRECTION_METHODS entry is a
# "drift:basis:batch" triple, e.g. "loess:hybrid:combat". This file decides
# which triples are legal, for both preflight and the main dispatch loop.
# ─────────────────────────────────────────────────────────────────────────────

VALID_DRIFT_METHODS <- c("none", "loess", "huber", "spline", "auto", "notame_spline")
VALID_BASES         <- c("none", "qc", "samples", "hybrid")
VALID_BATCH_METHODS <- c("none", "combat", "limma", "ruv_s", "batchcorr",
                          "waveica", "pmp_qcrsc", "serrf", "tiger")

# Batch methods that correct drift and batch together ("atomic" in
# BATCH_METHOD_REGISTRY), so a separate drift step first would be wasted or
# wrong: they need drift = "none". waveica is not one: it removes much of the
# drift too, but may follow a drift step (README: WaveICA).
ATOMIC_BATCH_METHODS <- c("batchcorr", "pmp_qcrsc", "serrf", "tiger")

# Batch methods that only act between batches: with one batch they are
# skipped, and the recipe gives what its drift step alone gives.
BETWEEN_BATCH_METHODS <- setdiff(VALID_BATCH_METHODS, c("none", ATOMIC_BATCH_METHODS))

# Parses one "drift:basis:batch" string; all 3 fields are required. Returns
# list(drift=, basis=, batch=), or a character vector of problems (callers
# check is.list()).
parse_correction_method_spec <- function(spec) {
  tokens <- strsplit(spec, ":", fixed = TRUE)[[1]]
  if (length(tokens) != 3 || any(nchar(tokens) == 0))
    return(paste0("'", spec, "' is not a valid drift:basis:batch spec (expected exactly 3 ",
                   "non-empty colon-separated fields, e.g. 'loess:hybrid:combat')"))
  list(drift = tokens[1], basis = tokens[2], batch = tokens[3])
}

# Recipes that don't fit the QC design (problems that stop the run). TIGER,
# pmp_qcrsc and batchcorr line the batches up on the sQC, which needs one sQC
# pool for the whole study (QC_REFERENCE=QC): pools made per batch
# (QC_REFERENCE=ltQC) differ between batches, so lining them up is wrong.
design_problems <- function(recipes, qc_reference) {
  on_sqc <- recipes[vapply(strsplit(recipes, ":"), function(f) f[length(f)] %in% c("tiger", "pmp_qcrsc", "batchcorr"),
                           logical(1))]
  if (!identical(qc_reference, "ltQC") || length(on_sqc) == 0) return(character(0))
  paste0(paste(on_sqc, collapse = ", "), ": tiger, pmp_qcrsc and batchcorr line batches up on the sQC, so they ",
         "need one sQC pool for the whole study (QC_REFERENCE=QC); with sQC pools made per batch ",
         "(QC_REFERENCE=ltQC), use another method")
}

# Problems with a parsed spec, character(0) if legal. spec_label, if given,
# prefixes each message with the spec string.
check_method_spec_legality <- function(parsed, spec_label = NULL) {
  problems <- character(0)
  prefix   <- if (is.null(spec_label)) "" else paste0("'", spec_label, "': ")

  if (!parsed$drift %in% VALID_DRIFT_METHODS)
    problems <- c(problems, paste0(prefix, "unknown drift method '", parsed$drift,
                                    "'. Valid: ", paste(VALID_DRIFT_METHODS, collapse = ", ")))
  if (!parsed$basis %in% VALID_BASES)
    problems <- c(problems, paste0(prefix, "unknown basis '", parsed$basis,
                                    "'. Valid: ", paste(VALID_BASES, collapse = ", ")))
  if (!parsed$batch %in% VALID_BATCH_METHODS)
    problems <- c(problems, paste0(prefix, "unknown batch method '", parsed$batch,
                                    "'. Valid: ", paste(VALID_BATCH_METHODS, collapse = ", ")))
  if (length(problems) > 0) return(problems)  # cross-axis rules need valid vocabulary first

  if ((parsed$drift == "none") != (parsed$basis == "none"))
    problems <- c(problems, paste0(prefix, "basis must be 'none' if and only if drift method is ",
                                    "'none' (got drift='", parsed$drift, "', basis='", parsed$basis, "')"))
  if (parsed$batch %in% ATOMIC_BATCH_METHODS && parsed$drift != "none")
    problems <- c(problems, paste0(prefix, "batch method '", parsed$batch, "' handles drift and batch ",
                                    "correction together internally -- drift method must be 'none', got '",
                                    parsed$drift, "'"))
  if (parsed$drift == "notame_spline" && parsed$basis != "qc")
    problems <- c(problems, paste0(prefix, "drift method '", parsed$drift, "' only supports basis='qc' ",
                                    "(no samples-based mode), got '", parsed$basis, "'"))

  problems
}

# Method id for file and folder names only: colons break on Windows and some
# cloud-sync clients. The colon form stays the id everywhere else (logs, the
# `method` column in CSVs).
sanitize_method_id <- function(method) gsub(":", "-", method, fixed = TRUE)

# Whether a recipe used ltQC to choose something (a parameter, or keeping a
# correction or not). ltQC never fits a correction, but if it chose one, that
# recipe's ltQC metrics are optimistically biased. Reported in
# method_comparison.csv. params: the shared list from notame-workflow.r;
# cd: colData as a data.frame.
ltqc_used_in_selection <- function(spec, params, cd) {
  per_batch <- function(type) tapply(cd$QC == type, as.character(cd$Batch), sum)
  n_qc   <- per_batch("QC")
  n_ltqc <- per_batch("ltQC")
  # Same rule as qc_supports_batch() (R/drift_correction.R): enough QC and coverage.
  cov    <- vapply(split(seq_len(nrow(cd)), as.character(cd$Batch)), function(i)
              qc_coverage(cd$QC[i], as.numeric(cd$Injection_order[i])), numeric(1))[names(n_qc)]
  min_cov <- if (is.null(params$min_qc_coverage)) 0 else params$min_qc_coverage
  # Batches that fall back to a samples fit validated (or, for auto, chosen) on ltQC.
  ltqc_fallback <- any((n_qc < params$min_qc_per_batch | cov < min_cov) &
                         n_ltqc >= params$min_ltqc_validate)

  drift_uses <- if (spec$drift %in% c("loess", "huber", "spline") && spec$basis == "hybrid") {
    isTRUE(params$drift_hybrid_validate) && ltqc_fallback
  } else if (spec$drift == "auto" && spec$basis == "hybrid") {
    ltqc_fallback
  } else if (spec$drift == "auto" && spec$basis == "samples") {
    any(n_ltqc >= params$min_ltqc_validate)
  } else FALSE

  grid_size <- function(...) prod(vapply(list(...), length, integer(1)))
  batch_uses <- switch(spec$batch,
    combat     = identical(params$combat_mean_only, "auto") || identical(params$combat_par_prior, "auto"),
    waveica    = identical(params$qc_reference, "ltQC") &&
                   grid_size(params$waveica_alpha, params$waveica_t, params$waveica_k) > 1,
    FALSE)

  (drift_uses || batch_uses) && sum(n_ltqc) >= 2
}
