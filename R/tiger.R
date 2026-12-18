# ─────────────────────────────────────────────────────────────────────────────
# TIGER drift correction (drift_method = "tiger", basis = "qc"): Han et al.
# 2022, R package TIGERr. Uses TIGERr's target, variable-selection and
# ensemble functions but runs the per-feature loop here: run_TIGER() starts
# its own parallel workers without a seed, so its results vary run to run.
# ─────────────────────────────────────────────────────────────────────────────

# One feature: returns its corrected values for every injection (raw where a
# batch is not corrected). Top-level so parLapply() sends only `ctx`.
tiger_correct_feature <- function(j, ctx) {
  # Per feature, so results don't depend on N_CORES; same RNG kind as the
  # main session (workers start with R's default).
  set.seed(ctx$seed + j, kind = "L'Ecuyer-CMRG")
  v   <- ctx$names[j]
  out <- ctx$X[[v]]
  replaced <- logical(length(out))
  for (b in ctx$batches) {
    tr <- which(ctx$train & ctx$batch == b)
    te <- which(ctx$batch == b)
    y  <- TIGERr:::Internal.compute_errorRatio(ctx$X[tr, v], ctx$type[tr], ctx$target[v])
    train_set <- cbind(y, Injection_order = ctx$order[tr], ctx$X[tr, ctx$vars[[v]], drop = FALSE])
    test_set  <- cbind(y_raw = ctx$X[te, v], Injection_order = ctx$order[te],
                       ctx$X[te, ctx$vars[[v]], drop = FALSE])
    pred <- TIGERr:::Internal.run_ensemble(train_set, test_set)
    bad  <- !is.finite(pred) | pred < 0         # as run_TIGER(): keep the raw value
    pred[bad] <- ctx$X[te, v][bad]
    out[te] <- pred
    replaced[te[bad]] <- TRUE
  }
  attr(out, "replaced") <- replaced
  out
}

# Per feature and batch, a random-forest ensemble learns each sQC's relative
# error, (value - target) / target, from injection order and the 5-10 features
# most correlated with it; each injection is divided by (1 + predicted error).
# All sQC share one study-wide target per feature, so batch levels are aligned
# too; this needs one sQC pool for the whole study (QC_REFERENCE=QC, enforced
# by design_problems()). ltQC are corrected but never trained on, so stay held
# out.
# min_qc: TIGER is nonlinear, so the caller passes the larger of
# DRIFT_MIN_QC_PER_BATCH and DRIFT_MIN_QC_NONLINEAR (as for pmp_qcrsc).
# Batches without QC support (qc_supports_batch()) are left uncorrected.
# "atomic" entry for batch=tiger (BATCH_METHOD_REGISTRY): TIGER on all batches
# at once, then RF imputation of the gaps. TIGER is nonlinear, so a batch
# needs the larger of DRIFT_MIN_QC_PER_BATCH and DRIFT_MIN_QC_NONLINEAR sQC
# (as for pmp_qcrsc).
correct_tiger <- function(data, p) {
  obs_mask <- !is.na(assay(data, 1))
  message("==> Drift correction + batch correction (TIGER)")
  out <- tiger_correct(data, min_qc = max(4L, p$min_qc_per_batch, p$min_qc_nonlinear),
                       min_qc_coverage = p$min_qc_coverage, n_cores = p$n_cores)
  n_nonpositive <- sum(metadata(out)$n_nonpositive)  # NULL (0) if TIGER corrected nothing
  message("==> Imputation (RF on corrected data)")
  out <- rf_impute_corrected(out, obs_mask)
  list(pre = out, post = out, obs_mask = obs_mask, n_nonpositive = n_nonpositive)
}

tiger_correct <- function(data, min_qc = 8L, min_qc_coverage = 0, n_cores = 1L) {
  suppressPackageStartupMessages(library(TIGERr))
  cd    <- as.data.frame(colData(data))
  batch <- as.character(cd$Batch)

  batches <- Filter(function(b) {
    ok <- qc_supports_batch(data[, batch == b], min_qc, min_qc_coverage)
    if (!ok) message("  Batch ", b, ": left uncorrected (", attr(ok, "reason"), ")")
    ok
  }, unique(batch))
  if (length(batches) == 0) {
    message("  No batch has QC support -- TIGER left the data uncorrected")
    return(data)
  }

  # Gaps become LoD/2 for the fit (TIGER would read them as 0, i.e. a -100%
  # error) and are put back afterwards.
  obs  <- !is.na(assay(data, 1))
  X    <- as.data.frame(t(assay(lod2_impute(data), 1)))
  names(X) <- paste0("f", seq_len(ncol(X)))   # syntactic names for randomForest's formula
  used  <- batch %in% batches
  train <- used & cd$QC == "QC"
  type  <- rep("QC", length(batch))

  ctx <- list(X = X, names = names(X), batch = batch, batches = batches, train = train, type = type,
              order = as.numeric(cd$Injection_order), seed = sample.int(1e9, 1),
              target = TIGERr::compute_targetVal(X[train, ], sampleType = type[train],
                                                 targetVal_method = "mean")$wholeDataset,
              vars = TIGERr::select_variable(X[train, ], X[used, ], selectVar_corType = "cor",
                                             selectVar_corMethod = "pearson")$wholeDataset)

  n_cores <- max(1L, as.integer(n_cores))
  message("  Fitting ", ncol(X), " features x ", length(batches), " batch(es) on ", n_cores, " core(s)")
  cols <- if (n_cores > 1) {
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::parLapply(cl, seq_len(ncol(X)), tiger_correct_feature, ctx = ctx)
  } else {
    lapply(seq_len(ncol(X)), tiger_correct_feature, ctx = ctx)
  }

  corrected <- t(do.call(cbind, cols))
  corrected[!obs] <- NA
  assay(data, 1, withDimnames = FALSE) <- corrected
  # Measured values TIGER predicted negative or non-finite (raw value kept);
  # reported with the floored values.
  replaced <- t(do.call(cbind, lapply(cols, attr, "replaced")))
  metadata(data)$n_nonpositive <- sum(replaced & obs)
  if (metadata(data)$n_nonpositive > 0)
    message("  TIGER predicted a negative or non-finite value for ", metadata(data)$n_nonpositive,
            " measured value(s): raw value kept, as run_TIGER() does")
  data
}
