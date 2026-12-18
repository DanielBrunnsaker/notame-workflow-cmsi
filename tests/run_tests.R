# Minimal unit tests for core helpers. No test framework needed:
#   Rscript tests/run_tests.R          (from the repository root)
# Needs SummarizedExperiment, MASS and openxlsx -- not the full pipeline
# package set (see tests/smoke_test.sh for an end-to-end run).

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(openxlsx)
})
for (f in c("R/config.R", "R/method_spec.R", "R/notame_format.R", "R/msdial_to_notame.R",
            "R/qc_metrics.R", "R/drift_correction.R", "R/correction_methods.R", "R/xcms_to_notame.R",
            "R/tiger.R", "R/settings.R"))
  source(f)
source("tests/make_synthetic_input.R")

n_fail <- 0L
check <- function(desc, ok) {
  ok <- isTRUE(ok)
  cat(if (ok) "PASS " else "FAIL ", desc, "\n", sep = "")
  if (!ok) n_fail <<- n_fail + 1L
}

# Small SE: features x samples with given types/batches/injection order.
make_se <- function(mat, type, batch, inj = seq_along(type)) {
  rownames(mat) <- paste0("f", seq_len(nrow(mat)))
  colnames(mat) <- paste0("s", seq_along(type))
  SummarizedExperiment(list(abundances = mat),
                       colData = DataFrame(Sample_ID = colnames(mat), QC = type, Batch = batch,
                                           Injection_order = inj))
}

# ── Run order across batches ────────────────────────────────────────────────
check("natural batch order puts B2 before B10",
      identical(global_run_order(c("B10", "B2", "B1"), c(1, 1, 1)), c(3L, 2L, 1L)))
check("batch acquisition date beats batch name",
      identical(global_run_order(c("B1", "B2"), c(1, 1), c("2026-02-01", "2026-01-01")), c(2L, 1L)))

# ── LOW_INT_FILTER ──────────────────────────────────────────────────────────
# f1: sQC median 150 (one gap ignored); f2: sQC median 60; f3: no measured sQC;
# f4: strong in samples, weak in sQC. ltQC values don't count.
mat <- rbind(c(100, 200, NA,  5,  5, 1e6),
             c( 50,  60, 70,  5,  5, 1e6),
             c( NA,  NA, NA, 1e6, 1e6, 1e6),
             c( 20,  30, 40, 1e6, 1e6, 1e6))
keep <- low_intensity_keep(make_se(mat, c("QC", "QC", "QC", "Sample", "Sample", "ltQC"), rep("B1", 6)), cutoff = 120)
check("LOW_INT_FILTER judges the median measured sQC value only", identical(unname(keep), c(TRUE, FALSE, FALSE, FALSE)))

# ── QC_ABOVE_SAMPLES_FILTER ─────────────────────────────────────────────────
# Batch C has no sQC: compared to the study-wide sQC median (1000 for artefact).
type  <- c("QC", "QC", "Sample", "Sample", "QC", "QC", "Sample", "Sample", "Sample", "Sample")
batch <- c(rep("A", 4), rep("B", 4), rep("C", 2))
mat <- rbind(
  artefact = c(1000, 1100, 100, 120,  900, 1000,  90, 110,   80,  100),
  subset   = c( 200,  220, 500,  50,  200,  210,  10,  12,   10,   12),  # real only in A's samples
  qcless   = c(1000, 1100, 100, 120,  900, 1000,  90, 110, 3000, 2000),  # real only in C's samples
  normal   = c( 100,  110,  80, 150,  100,  105,  70, 130,   90,  120),
  no_sqc   = c(  NA,   NA, 100, 120,   NA,   NA,  90, 110,   80,  100)
)
keep <- qc_above_samples_keep(make_se(mat, type, batch))
check("QC_ABOVE_SAMPLES_FILTER removes a feature above every sample in every batch", !keep[1])
check("QC_ABOVE_SAMPLES_FILTER keeps features with a sample above the pool in any batch, QC-less ones too",
      all(keep[2:4]))
check("QC_ABOVE_SAMPLES_FILTER keeps a feature with no sQC values", keep[5])

# Per-batch filter attribution: f1 fails in B3 only, f2 in B1 and B3.
fail <- cbind(B1 = c(FALSE, TRUE, FALSE), B2 = c(FALSE, FALSE, FALSE), B3 = c(TRUE, TRUE, FALSE))
v <- batch_veto_counts(fail, 1)
g <- batch_drop_gain(fail, 1)
check("batch_veto_counts: removed = sum(failed_alone) + features failing in 2+ batches",
      identical(v$failed, c(1L, 0L, 2L)) && identical(v$failed_alone, c(0L, 0L, 1L)) &&
      attr(v, "n_removed") == sum(v$failed_alone) + attr(v, "n_multi"))
check("batch_drop_gain drops B3 first, then B1",
      identical(g$Batch, c("B3", "B1")) && identical(g$features_regained, c(1L, 1L)) &&
      identical(g$features_kept, c(2L, 3L)))
# f1, f2 both fail in B1 and B2 together: dropping either alone gains nothing,
# the pair gains 2 -- the search must not stop after the first zero-gain step.
g <- batch_drop_gain(cbind(B1 = c(TRUE, TRUE, FALSE), B2 = c(TRUE, TRUE, FALSE),
                           B3 = c(FALSE, FALSE, FALSE)), 1)
check("batch_drop_gain finds batches that only help together",
      identical(g$features_regained, c(0L, 2L)) && g$features_kept[2] == 3L)

# Batch rules: B6 misses 70% of values vs ~20% elsewhere, B5 has only 5
# samples. B2 lost 20 of 32 injections: reported, not a rule.
nb    <- c(B1 = 12, B2 = 12, B3 = 12, B4 = 12, B5 = 5, B6 = 12)
batch <- rep(names(nb), nb)
present <- sapply(c(B1 = 8, B2 = 7, B3 = 8, B4 = 9, B5 = 8, B6 = 3)[batch], function(n) seq_len(10) <= n)
se    <- make_se(ifelse(present, 1, NA), rep("Sample", length(batch)), batch)
bt <- batch_qc_table(se, c(B2 = 20L, B3 = 2L))
check("batch rules flag high missingness (B6) and too few samples (B5), and report B2's removals",
      identical(bt$Batch[!is.na(bt$flag_reason)], c("B5", "B6")) &&
        bt$removed_frac[bt$Batch == "B2"] == round(20 / 32, 3))
bt <- batch_qc_table(se, c(B2 = 20L, B3 = 2L), mad_k = 0, min_samples = 0)
check("batch rules: each rule can be switched off", all(is.na(bt$flag_reason)))

# ── Drift correction ────────────────────────────────────────────────────────
set.seed(1)
n <- 30; inj <- 1:n
type <- rep("Sample", n); type[c(seq(1, 26, by = 5), 27)] <- "QC"   # last QC at 27, samples after it
drift <- exp(seq(0, log(2), length.out = n))
mat <- outer(exp(rnorm(20, 10)), drift) * exp(matrix(rnorm(20 * n, 0, 0.02), 20))
se  <- make_se(mat, type, rep("B1", n), inj)
p <- list(loess_qc_span = 0.75, loess_sample_span = 0.9, huber_qc_k = 1.345, huber_sample_k = 1.345,
          spline_qc_spar = 0.6, spline_sample_spar = 0.8, drift_sample_min_obs = 10,
          min_qc_per_batch = 4, min_ltqc_validate = 2, drift_hybrid_validate = TRUE, min_qc_coverage = 0.8,
          loess_qc_cv_spans = numeric(0), huber_qc_cv_ks = numeric(0), spline_qc_cv_spars = numeric(0))
qc_rsd <- function(se) median(apply(assay(se, 1)[, colData(se)$QC == "QC"], 1, function(x) sd(x) / mean(x)))
for (d in c("loess", "huber", "spline")) {
  out <- suppressMessages(resolve_drift_fn(d, "qc")(se, p))
  check(sprintf("%s:qc removes most of a known drift (QC CV %.3f -> %.3f)", d, qc_rsd(se), qc_rsd(out)),
        qc_rsd(out) < qc_rsd(se) / 3)
}
out <- suppressMessages(resolve_drift_fn("loess", "qc")(se, p))
late <- which(inj > 27)
check("loess corrects samples injected after the last QC (clamped, not skipped)",
      all(abs(assay(out, 1)[, late] - assay(se, 1)[, late]) > 0))

# Same rule for every fit: no extrapolation past the training range.
xs <- c(1, 5, 9, 13); ys <- 2^c(10, 10.5, 11, 11.5)
check("huber and spline hold the correction past the last training point",
      fit_predict_huber(xs, ys, 30, k = 1.345) == fit_predict_huber(xs, ys, 13, k = 1.345) &&
      fit_predict_spline(xs, ys, 30, spar = 0.6) == fit_predict_spline(xs, ys, 13, spar = 0.6))

# QC coverage: QCs only in the first half of the batch
early <- rep("Sample", n); early[c(1, 4, 7, 10, 13)] <- "QC"
check("QC coverage counts samples between first and last QC",
      abs(qc_coverage(early, inj) - 8 / 25) < 1e-9 && qc_coverage(type, inj) > 0.8)
se_early <- make_se(mat, early, rep("B3", n), inj)
check("loess:qc leaves a batch with poor QC coverage uncorrected",
      identical(assay(suppressMessages(resolve_drift_fn("loess", "qc")(se_early, p)), 1), assay(se_early, 1)))

# Broadhurst et al. 2018: nonlinear fits need >= 8 QC. This batch has 7, so
# loess:qc must give exactly the Huber fit, and auto must not offer LOESS/spline.
p8 <- modifyList(p, list(min_qc_nonlinear = 8))
check("loess:qc uses Huber in a batch with fewer QC than DRIFT_MIN_QC_NONLINEAR",
      identical(assay(suppressMessages(resolve_drift_fn("loess", "qc")(se, p8)), 1),
                assay(suppressMessages(resolve_drift_fn("huber", "qc")(se, p8)), 1)))
cands <- build_drift_candidates(0.75, 1.345, 0.6)
sel <- function(min_nl) suppressMessages(select_qc_candidate_per_batch(list(se), "B1", 1L, cands, 4,
                                                                        min_qc_nonlinear = min_nl))$log
lg8 <- sel(8); lg0 <- sel(0)
check("auto: a batch with fewer QC than DRIFT_MIN_QC_NONLINEAR scores only Huber and flat",
      all(is.na(lg8$prediction_score[lg8$family %in% c("loess", "spline")])) &&
      lg8$family[lg8$selected] %in% c("huber", "flat") &&
      !any(is.na(lg0$prediction_score)))

no_qc <- make_se(mat, rep("Sample", n), rep("B2", n), inj)
check("hybrid leaves a batch with no QC and no ltQC uncorrected",
      identical(assay(suppressMessages(resolve_drift_fn("huber", "hybrid")(no_qc, p)), 1), assay(no_qc, 1)))

# ── Held-out sQC check (QC_HOLDOUT_FOLDS) ───────────────────────────────────
# A stand-in run_correction() records what each refit is given. The 7 sQC
# (run order 1, 6, 11, 16, 21, 26, 27) go to folds 1 2 3 1 2 3 1.
qc <- which(type == "QC"); seen <- list(); real_run_correction <- run_correction
run_correction <- function(data, ...) { seen[[length(seen) + 1]] <<- data$QC; list(post = data) }
oof <- heldout_qc_values(se, list(drift = "loess", basis = "qc", batch = "none"), p, folds = 3, seed = 1)
run_correction <- real_run_correction
hidden <- lapply(seen, function(l) which(l != type))
check("held-out sQC: each refit sees its fold's sQC as samples, every sQC is held out once, values come back in place",
      identical(hidden, list(qc[c(1, 4, 7)], qc[c(2, 5)], qc[c(3, 6)])) &&
      all(mapply(function(l, h) all(l[h] == "Sample"), seen, hidden)) &&
      identical(unname(oof$qc), unname(assay(se, 1)[, qc])) &&
      # the refits' samples, not the held-out sQC relabelled as samples
      isTRUE(all.equal(unname(oof$sample[, "rsd"]), ltqc_rsd_per_feature(se, group = "Sample"))))
check("score: geometric mean of precision, batch, drift and structure; no batch term with one batch",
      composite_correction_score(0.5, 0.5, 0.5, 0.5) == 0.5 &&
      composite_correction_score(0.5, NA, 0.5, 0.5, one_batch = TRUE) == 0.5 &&
      is.na(composite_correction_score(0.5, NA, 0.5, 0.5)) &&
      composite_correction_score(1.2, 0.1, 0.1, 0.9) == 0)
row <- function(m, lt, ho, sq) data.frame(method = m, ltqc_median_RSD_r = lt, heldout_qc_RSD_r = ho, median_RSD_r = sq)
check("comparison QC columns: held-out sQC if asked for, else ltQC, else the fitted sQC",
      comparison_qc_source(row("a", 0.2, 0.3, 0.1))$from == "held-out sQC" &&
      comparison_qc_source(row("a", 0.2, NA, 0.1))$from == "ltQC" &&
      comparison_qc_source(row("a", NA, NA, 0.1))$from == "sQC (fitted on)")
if (requireNamespace("notame", quietly = TRUE)) {
  suppressPackageStartupMessages(library(notame))   # merge_notame_sets()
  fit  <- suppressMessages(resolve_drift_fn("loess", "qc")(se, p))
  rsd  <- function(x, g) median(ltqc_rsd_per_feature(x, group = g), na.rm = TRUE)
  held <- heldout_qc_scores(fit, heldout_qc_values(se, list(drift = "loess", basis = "qc", batch = "none"),
                                                   p, folds = 3, seed = 1), mask = NULL)[["heldout_qc_RSD_r"]]
  check(sprintf("held-out sQC RSD of loess:qc sits between the fitted sQC and the raw ones (%.3f < %.3f < %.3f)",
                rsd(fit, "QC"), held, rsd(se, "QC")),
        rsd(fit, "QC") < held && held < rsd(se, "QC"))
}

# ── drift=auto scoring ──────────────────────────────────────────────────────
# ltQC sits at a different level than the samples; a curve that follows the
# drift must still score better than flat (the old error score did not).
x_s <- seq(1, 60, by = 2); x_l <- c(10, 30, 50)
d   <- function(x) 2^(x / 60)
y_s <- 1000 * d(x_s) * exp(rnorm(length(x_s), 0, 0.05)); y_l <- 50 * d(x_l)
lo  <- function(a, b, n) fit_predict_loess(a, b, n, span = 0.9, family = "symmetric")
check("auto samples tier: drift-following curve beats flat despite ltQC level offset",
      holdout_score_feature(x_s, y_s, x_l, y_l, lo) < holdout_score_feature(x_s, y_s, x_l, y_l, fit_predict_flat) / 3)
sc <- cbind(good = c(0.10, 0.10, NA), bad = c(0.05, NA, NA), flat = c(0.30, 0.50, NA))
check("auto: a candidate's unfittable features count as flat, not skipped",
      isTRUE(all.equal(aggregate_candidate_scores(sc)$agg, c(good = 0.10, bad = 0.275, flat = 0.40))))
check("auto: winner must beat flat by AUTO_MIN_IMPROVEMENT",
      pick_candidate(c(0.97, 1), 1:2, 2, 0.05) == 2 && pick_candidate(c(0.9, 1), 1:2, 2, 0.05) == 1)

# ── ltqc_used_in_selection ──────────────────────────────────────────────────
cd <- data.frame(QC = c(rep("QC", 5), "ltQC", "ltQC", rep("Sample", 3), "ltQC", "ltQC", "Sample"),
                 Batch = c(rep("A", 10), rep("B", 3)),
                 Injection_order = c(1, 3, 5, 7, 11, 2, 9, 4, 6, 8, 1, 2, 3))
pp <- c(p, list(combat_mean_only = "auto", combat_par_prior = "true", qc_reference = "ltQC",
                waveica_alpha = 0, waveica_t = c(0.05, 0.1), waveica_k = 20))
spec <- function(x) parse_correction_method_spec(x)
check("ltQC flag: combat with auto params",  ltqc_used_in_selection(spec("none:none:combat"), pp, cd))
check("ltQC flag: combat with fixed params", !ltqc_used_in_selection(spec("none:none:combat"),
                                                  modifyList(pp, list(combat_mean_only = "true")), cd))
check("ltQC flag: loess:qc never uses ltQC", !ltqc_used_in_selection(spec("loess:qc:none"), pp, cd))
check("ltQC flag: hybrid with a QC-poor batch", ltqc_used_in_selection(spec("loess:hybrid:none"), pp, cd))
check("ltQC flag: drift=auto follows DRIFT_MIN_LTQC_VALIDATE like the fixed fits",
      ltqc_used_in_selection(spec("auto:hybrid:none"), pp, cd) &&
      !ltqc_used_in_selection(spec("auto:hybrid:none"), modifyList(pp, list(min_ltqc_validate = 3)), cd))
check("ltQC flag: waveica search scores on QC_REFERENCE",
      ltqc_used_in_selection(spec("none:none:waveica"), pp, cd) &&
      !ltqc_used_in_selection(spec("none:none:waveica"), modifyList(pp, list(qc_reference = "QC")), cd))

# ── Metrics ─────────────────────────────────────────────────────────────────
ref <- assay(se, 1)[, type == "Sample"]; colnames(ref) <- colData(se)$Sample_ID[type == "Sample"]
check("within_batch_dist_r is 1 for unchanged data", eval_within_batch_dist_preservation(se, ref) == 1)

# Shared PCA helper (log2 + per-feature scaling): rescaling a feature must
# not change sample distances, and non-positive values must be floored, not fatal.
m <- matrix(exp(rnorm(8 * 40, 10)), 8)
s1 <- log2_pca_scores(m, 3); s2 <- log2_pca_scores(sweep(m, 2, 10^(1:40 %% 5), "*"), 3)
check("log2 PCA: per-feature rescaling leaves distances unchanged",
      isTRUE(all.equal(as.matrix(dist(s1)), as.matrix(dist(s2)))))
m_neg <- m; m_neg[1, 1:3] <- c(0, -5, Inf)
check("log2 PCA: non-positive values are floored, not fatal", !is.null(log2_pca_scores(m_neg, 3)))
check("log2 PCA: NA input returns NULL", is.null(log2_pca_scores(replace(m, 1, NA), 3)))

# ── Settings helpers ────────────────────────────────────────────────────────
check("format_param_value: NULL/NA/list", identical(
  c(format_param_value(NULL), format_param_value(NA_real_), format_param_value(c(NA, 10))),
  c("(auto)", "(disabled)", "auto,10")))
check("available_cores() >= 1", available_cores() >= 1)

# ── MSDIAL conversion + cache key ───────────────────────────────────────────
tmp <- tempfile(fileext = ".xlsx"); out_xlsx <- tempfile(fileext = ".xlsx")
make_synthetic_msdial(tmp)
res  <- suppressMessages(msdial_to_notame(tmp, out_xlsx))
meta <- read.xlsx(out_xlsx, colNames = FALSE, rows = 1:6, skipEmptyCols = FALSE)
labels <- meta[, NOTAME_N_FEAT]
row_of <- function(lbl) unlist(meta[labels == lbl, -(1:NOTAME_N_FEAT)])
orig  <- row_of("Original_name"); bat <- row_of("Batch"); ord <- as.integer(row_of("Injection_order"))
check("MSDIAL: metadata rows read back", length(orig) == 90 && length(bat) == 90)
check("MSDIAL: Original_name unique despite a re-injected sample", !anyDuplicated(orig))
check("MSDIAL: batches B1 < B2 < B10 in global run order",
      max(ord[bat == "B1"]) < min(ord[bat == "B2"]) && max(ord[bat == "B2"]) < min(ord[bat == "B10"]))

key1 <- conversion_cache_key("msdial", tmp, "RP", "POS", NULL)
tmp2 <- tempfile(fileext = ".xlsx"); make_synthetic_msdial(tmp2, seed = 2)
check("cache key changes when the input file changes",
      !identical(key1, conversion_cache_key("msdial", tmp2, "RP", "POS", NULL)))
check("cache key stable for the same input",
      identical(key1, conversion_cache_key("msdial", tmp, "RP", "POS", NULL)))

# ── Both inputs give the same notame file ───────────────────────────────────
# The same synthetic data as an XCMS feature table + sheet: everything but the
# annotations XCMS doesn't have (Adduct_type, Metabolite_name) must match.
xdir  <- tempfile(); xf <- make_synthetic_xcms(xdir); x_xlsx <- tempfile(fileext = ".xlsx")
res_x <- suppressMessages(xcms_to_notame(xf[1], xf[2], x_xlsx, "RP", "POS", detected_table_csv = xf[3]))
read_all <- function(f) { x <- read.xlsx(f, colNames = FALSE, skipEmptyCols = FALSE); x[, -match(c("Adduct_type", "Metabolite_name"), NOTAME_FEAT_HEADER)] }
check("MSDIAL and XCMS input give the same notame file (apart from XCMS's missing annotations)",
      identical(read_all(out_xlsx), read_all(x_xlsx)))
check("both converters return the same shape",
      identical(names(res), names(res_x)) && identical(colnames(res$annotations), colnames(res_x$annotations)) &&
      identical(colnames(res$excluded), colnames(res_x$excluded)) && nrow(res$excluded) == 0 &&
      is.null(res$detected) && is.matrix(res_x$detected))

# ── MSDIAL annotation evidence ──────────────────────────────────────────────
hdr4 <- c("Alignment ID", "MS/MS matched", "RT matched", "Total score", "Dot product", "Fragment presence %", "INCHIKEY")
ev4  <- suppressMessages(msdial_annotation_evidence(
  data.frame(c("1", "2"), c("True", "False"), c("False", "False"), c("85,2", "null"), c("0.9", ""),
             c("80", "0"), c("ABC", "null")), hdr4))
check("MSDIAL 4 evidence: TRUE/FALSE, numbers (decimal comma, null) and text are parsed",
      identical(ev4$MSMS_matched, c(TRUE, FALSE)) && identical(ev4$Total_score, c(85.2, NA)) &&
        identical(ev4$Matched_peaks_pct, c(80, 0)) && identical(ev4$InChIKey, c("ABC", NA)))
ev5 <- suppressMessages(msdial_annotation_evidence(data.frame(1, "0.7", "55"),
                                                   c("Alignment ID", "Weighted dot product", "Matched peaks percentage")))
check("MSDIAL 5 and 4 column names give the same output columns",
      identical(ev5$Dot_product, 0.7) && identical(ev5$Matched_peaks_pct, 55))
# A cluster representative without a name takes its best-supported member's
# annotation (MS/MS matched beats a higher score without it), evidence included.
ann <- standard_annotations(c("f1", "f2", "f3"), Metabolite_name = c("Unknown", "Weak", "Strong"),
                            MSMS_matched = c(NA, FALSE, TRUE), Total_score = c(NA, 90, 70))
se  <- make_se(matrix(1, 3, 2), c("Sample", "Sample"), c("B1", "B1"))
rowData(se)$Cluster_features <- "f1;f2;f3"
res_ann <- resolve_annotations(se, ann)
check("cluster representative takes the MS/MS-matched member's name and evidence",
      res_ann$Metabolite_name[1] == "Strong" && isTRUE(res_ann$MSMS_matched[1]) &&
        res_ann$Annotation_source[1] == "Cluster member (f3)" && res_ann$Metabolite_name[2] == "Weak")

# ── MSDIAL sample info: sample list, or MSDIAL's own rows above the header ──
# The same synthetic data, with column headers that don't follow the file-name
# convention, plus two class-average columns (as MSDIAL exports them).
plain_msdial <- function(path, top = NULL) {
  d <- synthetic_data()
  hdr  <- c("Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name", "Adduct type", "Fill %",
            "S/N average", "MS/MS spectrum", d$label, "QC", "Sample")
  body <- cbind(d$id, d$rt_min, d$mz, d$name, "[M+H]+", d$fill_pct, 25, "", d$abund, 1, 1)
  top  <- if (is.null(top)) matrix("", 4, length(hdr)) else top
  write.xlsx(as.data.frame(rbind(top, hdr, body)), path, colNames = FALSE)
  d
}
meta_row <- function(f, lbl) {
  m <- read.xlsx(f, colNames = FALSE, rows = 1:6, skipEmptyCols = FALSE)
  unname(unlist(m[m[, NOTAME_N_FEAT] == lbl, -(1:NOTAME_N_FEAT)]))
}
p_in <- tempfile(fileext = ".xlsx"); d <- plain_msdial(p_in)
lst  <- data.frame(name = d$label, type = d$type, batch = d$batch, injection_order = seq_along(d$label))
lst  <- rbind(lst[sample(nrow(lst)), ], data.frame(name = "B1_S01_NEG", type = "Sample", batch = "B1", injection_order = 99))
f_l  <- tempfile(fileext = ".csv"); write.csv(lst, f_l, row.names = FALSE)
p_out <- tempfile(fileext = ".xlsx")
res_l <- suppressMessages(msdial_to_notame(p_in, p_out, sample_list = f_l, column = "RP", polarity = "POS"))
check("MSDIAL + sample list (shuffled, one name not in the export): same notame file as XCMS, apart from the file names",
      identical(read_all(p_out)[-6, ], read_all(x_xlsx)[-6, ]))
check("MSDIAL + sample list: a listed name missing from the export is skipped and recorded",
      identical(res_l$excluded$sample_label, "B1_S01_NEG") && identical(res_l$excluded$reason, "not in the MSDIAL export"))
lst$type[1] <- "Pool"; write.csv(lst, f_l, row.names = FALSE)
check("MSDIAL + sample list: an unknown type stops the run",
      grepl("unknown type\\(s\\) Pool", tryCatch(suppressMessages(msdial_to_notame(p_in, p_out, sample_list = f_l,
                                         column = "RP", polarity = "POS")), error = conditionMessage)))
ft_row <- ifelse(d$type == "sQC", "QC", ifelse(d$type == "Blank", "Blank", "Sample"))
top <- matrix("", 4, 8 + length(d$label) + 2)
top[, 8] <- c("Class", "File type", "Injection order", "Batch ID")
top[, 9:(8 + length(d$label))] <- rbind(d$type, ft_row, seq_along(d$label), d$batch)
top[1, 8 + length(d$label) + 1:2] <- "Average"
p_h <- tempfile(fileext = ".xlsx"); plain_msdial(p_h, top)
suppressMessages(msdial_to_notame(p_h, p_out, column = "RP", polarity = "POS"))
check("MSDIAL header rows: samples, types, batches and run order from File type / Injection order / Batch ID",
      identical(meta_row(p_out, "Original_name"), d$label) && identical(meta_row(p_out, "QC"), ifelse(ft_row == "Sample", "Sample", ft_row)) &&
      identical(meta_row(p_out, "Batch"), d$batch) && identical(as.numeric(meta_row(p_out, "Injection_order")), as.numeric(seq_along(d$label))))
top[2, 9:(8 + length(d$label))] <- "Sample"; plain_msdial(p_h, top)
check("MSDIAL header rows without any QC (left at MSDIAL's defaults) stop the run",
      grepl("has no QC", tryCatch(suppressMessages(msdial_to_notame(p_h, p_out, column = "RP", polarity = "POS")),
                                  error = conditionMessage)))
check("MSDIAL export with no way to tell the samples asks for a sample list",
      grepl("IN_SAMPLE_LIST", tryCatch(suppressMessages(msdial_to_notame(p_in, p_out, column = "RP", polarity = "POS")),
                                       error = conditionMessage)))

# ── XCMS detection mask ─────────────────────────────────────────────────────
# Detection table columns in a different order than the feature table, and a sample
# excluded from the sheet: the mask must still line up by name.
labs  <- c("P1-QC01", "P1-S01", "P1-S02", "P1-S03")
sheet <- data.frame(batch_plate = "P1", column = "RP", polarity = "NEG", sample_label = labs,
                    sample_type = c("QC", "Sample", "Sample", "Sample"), injection_order = 1:4,
                    filename = paste0(labs, ".mzML"), include = c(TRUE, TRUE, TRUE, FALSE))
ft <- data.frame(feature = c("FT1", "FT2"), mzmed = c(100, 200), rtmed = c(60, 120), check.names = FALSE)
ft[labs] <- 1000
fill <- data.frame(feature = c("FT2", "FT1"), "P1-S02" = c(FALSE, TRUE), "P1-QC01" = c(TRUE, TRUE),
                   "P1-S01" = c(TRUE, FALSE), "P1-S03" = FALSE, check.names = FALSE)
f_ft <- tempfile(fileext = ".csv"); f_sh <- tempfile(fileext = ".xlsx"); f_fl <- tempfile(fileext = ".csv")
write.csv(ft, f_ft, row.names = FALSE); write.xlsx(sheet, f_sh); write.csv(fill, f_fl, row.names = FALSE)
xr <- suppressMessages(xcms_to_notame(f_ft, f_sh, tempfile(fileext = ".xlsx"), "RP", "NEG", detected_table_csv = f_fl))
se_x <- make_se(matrix(1000, 2, 3), c("QC", "Sample", "Sample"), rep("P1", 3))
dimnames(se_x) <- dimnames(xr$detected)
check("XCMS detection mask lines up by feature and sample name; gap-filled values count as not detected",
      identical(unname(detected_matrix(se_x[2:1, 3:1], xr$detected)),
                rbind(c(FALSE, TRUE, TRUE), c(TRUE, FALSE, TRUE))))

check("XCMS run order: a study-wide injection_order wins over batch names; a per-batch one falls back to names",
      identical(suppressMessages(sheet_run_order(c("B10", "B10", "B2"), c(1, 2, 5))), c(1, 2, 5)) &&
      identical(suppressMessages(sheet_run_order(c("B10", "B10", "B2"), c(1, 2, 1))), c(2L, 3L, 1L)))

# ── QC_REFERENCE = ltQC ─────────────────────────────────────────────────────
# Two batches whose sQC pools sit at different levels (made per batch); the
# ltQC is the same material in both.
type  <- rep(c("QC", "QC", "ltQC", "Sample", "Sample", "Sample"), 2)
batch <- rep(c("A", "B"), each = 6)
se <- make_se(rbind(c(100, 110, 200, 50, 100, 150, 300, 330, 220, 60, 120, 180),
                    c(10, 11, 20, 5, 10, 15, 10, 12, 21, 6, 12, 18)), type, batch)
bd <- rowData(add_batch_qc_metrics(se, dratio = TRUE))
check("per-batch D-ratio compares each batch's sQC with that batch's samples",
      isTRUE(all.equal(unname(bd$D_ratio_r_A[1]), 0.1)) && isTRUE(all.equal(unname(bd$D_ratio_r_B[1]), 0.25)) &&
      !"D_ratio_r_A" %in% colnames(rowData(add_batch_qc_metrics(se))))
pm <- matrix(TRUE, 2, 12); pm[1, 2] <- FALSE   # f1: one of batch A's two sQC was missing before imputation
bm <- rowData(add_batch_qc_metrics(se, dratio = TRUE, mask = pm))
check("per-batch metrics ignore values missing before imputation (NA unless >= 2 and >= 50% present)",
      is.na(bm$RSD_r_A[1]) && is.na(bm$D_ratio_r_A[1]) && !is.na(bm$RSD_r_A[2]) && !is.na(bm$RSD_r_B[1]))
lq <- rowData(add_ltqc_quality(se))
check("ltQC RSD per feature",
      isTRUE(all.equal(lq$ltQC_RSD_r[1], mad(c(200, 220)) / 210)))
cd <- colData(se)
cd1 <- cd; cd1$QC[8] <- "Sample"   # batch B left with one sQC: no replicate set
check("ruv_s replicate sets: one sQC set, or ltQC plus one sQC set per batch",
      identical(ruv_replicate_groups(cd, "QC"), list(c(1L, 2L, 7L, 8L))) &&
      identical(ruv_replicate_groups(cd, "ltQC"), list(c(3L, 9L), c(1L, 2L), c(7L, 8L))) &&
      identical(ruv_replicate_groups(cd1, "ltQC"), list(c(3L, 9L), c(1L, 2L))))

# ── HarmonizR: combat/limma on data with gaps ───────────────────────────────
if (requireNamespace("HarmonizR", quietly = TRUE) && !is.na(parallel::detectCores())) {
  set.seed(2)
  b  <- rep(c("A", "B", "C"), 8)   # batches interleaved on purpose
  lm <- matrix(rnorm(5 * 24, 15), 5, dimnames = list(paste0("f", 1:5), paste0("s", 1:24))) +
    rep(c(A = 0, B = 1, C = -1)[b], each = 5)
  lm[c("f1", "f2"), which(b == "B")[-1]] <- NA   # one value left in batch B
  lm["f3", c(1, 5)] <- NA                         # scattered gaps
  hc <- suppressMessages(harmonize_batches(lm, b, "ComBat", 1L, cores = 1))
  hl <- suppressMessages(harmonize_batches(lm, b, "limma", cores = 1))
  check("HarmonizR: sample order and gaps kept; a batch with one value is left out for that feature",
        identical(dimnames(hc), dimnames(lm)) && all(is.na(hc[is.na(lm)])) &&
        all(is.na(hc["f1", b == "B"])) && sum(!is.na(hc["f1", ])) == 16)
  check("HarmonizR: ComBat and limma remove the batch shift of a complete feature",
        diff(range(tapply(hc["f4", ], b, mean))) < 0.3 && diff(range(tapply(hl["f4", ], b, mean))) < 1e-8)
} else cat("SKIP HarmonizR tests (package not installed or core count unavailable)\n")

# ── batch=tiger ─────────────────────────────────────────────────────────────
legal <- function(r) length(check_method_spec_legality(parse_correction_method_spec(r))) == 0
check("tiger corrects drift and batch in one step: none:none:tiger only", legal("none:none:tiger") &&
      !legal("tiger:qc:none") && !legal("loess:qc:tiger"))
check("tiger, pmp_qcrsc and batchcorr need one sQC pool for the study: refused with QC_REFERENCE=ltQC only",
      grepl("^none:none:tiger, none:none:pmp_qcrsc, none:none:batchcorr:",
            design_problems(c("none:none:none", "none:none:tiger", "none:none:pmp_qcrsc", "none:none:batchcorr",
                              "none:none:serrf", "none:none:waveica"), "ltQC")) &&
      length(design_problems(c("none:none:tiger", "none:none:pmp_qcrsc", "none:none:batchcorr"), "QC")) == 0)
if (requireNamespace("TIGERr", quietly = TRUE)) {
  # Two batches, 8 sQC each; batch B reads 2x higher. Features share one
  # injection-level factor so TIGER finds correlated predictors.
  set.seed(3)
  type  <- rep(rep(c("QC", "Sample", "Sample"), length.out = 24), 2)
  batch <- rep(c("A", "B"), each = 24)
  lvl   <- exp(rnorm(24 * 2, 0, 0.1)) * ifelse(batch == "B", 2, 1)
  mat   <- outer(exp(rnorm(12, 8)), lvl) * exp(matrix(rnorm(12 * 48, 0, 0.02), 12))
  se    <- make_se(mat, type, batch, c(1:24, 1:24))
  tg <- suppressMessages(tiger_correct(se, min_qc = 5, min_qc_coverage = 0))
  m  <- assay(tg, 1)
  check("tiger: the study-wide sQC target removes the batch offset",
        abs(median(m[, batch == "B"] / rowMeans(m[, batch == "A"])) - 1) < 0.1)
  check("tiger: reports how many values it replaced (none here)", identical(metadata(tg)$n_nonpositive, 0L))
}

# ── pmp QC-RSC gaps (no pmp needed) ─────────────────────────────────────────
# min_qc = 2. f1: batch A has 2 sQC, pmp's NA at the sample is a result <= 0
# (floored, counted); batch B has 1 sQC, so pmp blanked it: back to raw.
# f2 has 1 measured sQC per batch: all its measured values back to raw, gaps stay NA.
orig <- rbind(c(10, 11, 12, 20, 21, 22),
              c(10, NA, 12, 20, 21, NA))
out  <- rbind(c(10, 10, NA, NA, NA, NA),
              c(NA, NA, NA, NA, NA, NA))
fix <- pmp_restore_gaps(out, orig, !is.na(orig), c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE),
                        rep(c("A", "B"), each = 3), min_qc = 2)
check("pmp: values blanked for too few sQC go back to raw, gaps stay NA",
      identical(fix$mat, rbind(c(10, 10, 0, 20, 21, 22), c(10, NA, 12, 20, 21, NA))) && fix$n_raw == 7)
check("pmp: a result pmp set to NA for being <= 0 is counted", fix$n_nonpositive == 1)

# ── batch=waveica ───────────────────────────────────────────────────────────
if (requireNamespace("WaveICA", quietly = TRUE)) {
  suppressWarnings(suppressPackageStartupMessages(library(WaveICA)))
  # Two batches in one run order; batch B reads 3x higher.
  set.seed(5)
  type  <- rep(c("QC", "Sample", "Sample", "Sample"), 16)
  batch <- rep(c("A", "B"), each = 32)
  mat   <- exp(matrix(rnorm(40 * 64, 8, 1.5), 40)) * rep(ifelse(batch == "B", 3, 1), each = 40)
  se    <- make_se(mat, type, batch, 1:64)
  wica  <- function(t) {
    capture.output(m <- suppressWarnings(run_waveica_once(se, alpha = 0, t = t, k = 20, wf = "haar"))$mat)
    m
  }
  check("waveica: removing nothing (t = 0) returns the input (WaveICA alone doubles the level)",
        isTRUE(all.equal(unname(wica(0)), unname(mat))))
  out <- wica(0.05)
  b_ratio <- median(apply(out, 1, function(x) median(x[batch == "B"]) / median(x[batch == "A"])))
  check("waveica: output stays positive, keeps each feature's log2 mean, and at least halves the 3x batch offset",
        all(out > 0) && isTRUE(all.equal(unname(rowMeans(log2(out))), rowMeans(log2(mat)))) &&
        abs(log(b_ratio)) < log(3) / 2)
} else cat("SKIP WaveICA tests (package not installed)\n")

# ── GUI settings table (R/settings.R) ───────────────────────────────────────
check("settings table covers exactly the known config keys",
      setequal(SETTINGS$name, setdiff(KNOWN_CONFIG_KEYS, "sample_type_rules")))
check("every setting has a default in notame-workflow.r",
      all(SETTINGS$name %in% names(settings_defaults("notame-workflow.r"))))
check("every setting has a known type and a label",
      all(grepl("^(file:[a-z,]+|dir|bool|choice:[A-Za-z/]+|number|list|text)$", SETTINGS$type)) &&
      all(nzchar(SETTINGS$label)))
advised <- unlist(lapply(c("QC", "ltQC"), function(q) lapply(c(TRUE, FALSE), function(r) unlist(recipe_advice(q, r)))))
check("every suggested recipe is valid",
      all(vapply(advised, function(x) length(check_method_spec_legality(parse_correction_method_spec(x))) == 0, logical(1))))
check("not randomised: combat gets a caution, ruv_s doesn't",
      length(recipe_cautions("auto:hybrid:combat", randomised = FALSE)) > 0 &&
      length(recipe_cautions("auto:hybrid:ruv_s", randomised = FALSE)) == 0)
# batchCorr fits between the first and last sQC only (inj 2..4 here); the
# outer injections get the end sQC's factor: 1 at the start, 2 at the end.
raw <- matrix(c(10, 10, 10, 10, 10, 20, 20, 20, 20, 20), 5, dimnames = list(paste0("s", 1:5), c("f1", "f2")))
fit <- list(TestInjs = 2:4, TestFeats = raw[2:4, ], TestFeatsCorr = raw[2:4, ] * c(1, 1.5, 2), TestFeatsFinal = NULL)
held <- batchcorr_hold_ends(fit, raw, inj = 1:5, is_qc = c(FALSE, TRUE, FALSE, TRUE, FALSE))
check("batchcorr: injections outside the sQC span get the nearest sQC's correction",
      identical(held$TestInjs, 1:5) && all(held$TestFeatsCorr[, "f1"] == c(10, 10, 15, 20, 20)) &&
      all(held$TestFeatsCorr[, "f2"] == 2 * held$TestFeatsCorr[, "f1"]) && is.null(held$TestFeatsFinal))
gappy <- recipe_advice(gaps = TRUE)
check("many gaps: placeholder methods get a caution and drop out; gap-tolerant ones are suggested",
      length(recipe_cautions("none:none:waveica", gaps = TRUE)) > 0 &&
      length(recipe_cautions("auto:hybrid:combat", gaps = TRUE)) == 0 &&
      !any(grepl("tiger|serrf|waveica", gappy$compare)) && all(c("auto:hybrid:limma", "none:none:pmp_qcrsc") %in% gappy$compare))
check("too few sQC and ltQC not in every batch: hybrid gets a caution",
      length(recipe_cautions("auto:hybrid:combat", incomplete = TRUE, ltqc = "some")) > 0 &&
      length(recipe_cautions("auto:hybrid:combat", incomplete = TRUE, ltqc = "all")) == 0)
one <- recipe_advice(one_batch = TRUE)
check("one batch: only drift recipes are suggested, and between-batch methods get a caution",
      all(vapply(c(one$start, one$compare), function(r) !parse_correction_method_spec(r)$batch %in%
                   BETWEEN_BATCH_METHODS && legal(r), TRUE)) &&
      length(recipe_cautions("none:none:waveica", one_batch = TRUE)) > 0 &&
      length(recipe_cautions("none:none:serrf", randomised = FALSE, one_batch = TRUE)) == 0)

# ── IN_SAMPLE_QC rule ───────────────────────────────────────────────────────
qcf <- tempfile(fileext = ".csv")
write.csv(data.frame(sample_label = c("q_ok", "q_low", "q_shift", "s_low", "s_weak_shift", "s_weak", "b_shift"),
                     injection_ratio = c(1, 0.3, 1, 0.15, 0.3, 0.3, NA),
                     shift_flagged = c(FALSE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE)), qcf, row.names = FALSE)
r <- suppressMessages(sample_qc_rule(qcf, c("q_ok", "q_low", "q_shift", "s_low", "s_weak_shift", "s_weak", "b_shift"),
                                     c("QC", "QC", "ltQC", "Sample", "Sample", "Sample", "Blank"),
                                     list(qc_min = 0.35, sample_min = 0.2)))
check("IN_SAMPLE_QC rule: peak-count ratio only (RT-shift flag ignored), stricter for QC, never blanks",
      identical(!is.na(r), c(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE)))

cat(if (n_fail == 0) "\nAll tests passed\n" else sprintf("\n%d test(s) FAILED\n", n_fail))
quit(status = if (n_fail == 0) 0 else 1)
