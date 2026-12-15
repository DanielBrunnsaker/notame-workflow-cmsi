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
  }
  out
}

# Per feature and batch, a random-forest ensemble learns each sQC's relative
# error, (value - target) / target, from injection order and the 5-10 features
# most correlated with it; each injection is divided by (1 + predicted error).
# qc_reference "QC" (one pool for the study): one target per feature, so batch
# levels are aligned too. "ltQC" (pools made per batch): a target per batch,
# so drift only. ltQC are corrected but never trained on, so stay held out.
# min_qc: TIGER is nonlinear, so the caller passes the larger of
# DRIFT_MIN_QC_PER_BATCH and DRIFT_MIN_QC_NONLINEAR (as for pmp_qcrsc).
# Batches without QC support (qc_supports_batch()) are left uncorrected.
tiger_correct <- function(data, qc_reference = "QC", min_qc = 8L, min_qc_coverage = 0, n_cores = 1L) {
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
  type  <- if (identical(qc_reference, "ltQC")) paste0("QC_", batch) else rep("QC", length(batch))
  message("  sQC targets: ", if (identical(qc_reference, "ltQC")) "per batch (drift only)"
                             else "study-wide (drift and batch level)")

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
  data
}
