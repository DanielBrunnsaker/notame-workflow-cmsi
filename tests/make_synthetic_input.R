# Writes one small synthetic dataset as either input, for tests:
#   make_synthetic_msdial(path) -- MSDIAL alignment export (.xlsx)
#   make_synthetic_xcms(dir)    -- XCMS feature_table.csv, sample_sheet.xlsx,
#                                  feature_table_detected.csv, sample_qc.csv
# The same seed gives the same data in both, laid out so that both converters
# produce the same notame file (feature and sample names, order and values);
# only the annotations differ (XCMS has no metabolite names, adducts or S/N).
#
#   3 batches (B1, B2, B10 -- B10 checks natural batch ordering), each with
#   QC every 5th injection, 3 ltQC, a blank and biological samples; batch B2
#   has a repeated sample name (re-injection). Features carry multiplicative
#   within-batch drift and a per-batch offset.
#
#   Rscript tests/make_synthetic_input.R <dir>   (writes both into <dir>)

synthetic_data <- function(n_feat = 60, n_per_batch = 30, seed = 1) {
  set.seed(seed)
  batches <- c(B1 = "2026-01-05", B2 = "2026-01-12", B10 = "2026-01-19")
  cols <- character(0); smp_batch <- character(0); smp_name <- character(0)
  mats <- list()
  for (b in names(batches)) {
    n     <- n_per_batch
    type  <- rep("Sample", n)
    type[seq(1, n, by = 5)] <- "sQC"
    type[c(n, 8, 17, 26)]   <- c("sQC", "ltQC", "ltQC", "ltQC")
    type[3] <- "SolvBlank"
    names <- ifelse(type == "Sample", sprintf("S%02d", seq_len(n)),
             ifelse(type == "sQC", sprintf("sQC%02d", seq_len(n)),
             ifelse(type == "ltQC", sprintf("ltQC%02d", seq_len(n)), sprintf("SolvBlank%02d", seq_len(n)))))
    if (b == "B2") names[12] <- names[11]  # a re-injected sample
    cols <- c(cols, sprintf("%s_%s_RP_POS_%s_%d", batches[[b]], b, names, seq_len(n)))
    smp_batch <- c(smp_batch, rep(b, n)); smp_name <- c(smp_name, names)

    base   <- exp(rnorm(n_feat, 11, 1.2))
    drift  <- exp(seq(0, log(1.6), length.out = n))
    offset <- exp(rnorm(1, 0, 0.3))
    bio    <- ifelse(type == "Sample", 1, 0) * matrix(rnorm(n_feat * n, 0, 0.25), n_feat)
    m <- outer(base, drift) * offset * exp(bio + matrix(rnorm(n_feat * n, 0, 0.05), n_feat))
    m[, type == "SolvBlank"] <- m[, type == "SolvBlank"] * 0.01
    m[sample(length(m), round(0.05 * length(m)))] <- 0  # undetected
    mats[[b]] <- m
  }
  abund <- round(do.call(cbind, mats), 2)  # rounded so .xlsx and .csv carry the same numbers

  # Sample labels as the MSDIAL converter names them (batch_name, plus the
  # injection number for a name repeated within a batch), so both inputs
  # give the same Original_name.
  inj   <- as.integer(sub(".*_", "", cols))
  label <- paste0(smp_batch, "_", smp_name)
  dup   <- label %in% label[duplicated(label)]
  label[dup] <- paste0(label[dup], "_inj", inj[dup])
  type  <- ifelse(grepl("ltQC", smp_name), "ltQC", ifelse(grepl("sQC", smp_name), "sQC",
           ifelse(grepl("SolvBlank", smp_name), "Blank", "Sample")))

  list(abund = abund, filename = cols, batch = smp_batch, label = label, type = type,
       id = seq_len(n_feat) - 1, rt_min = round(runif(n_feat, 0.5, 12), 3), mz = round(runif(n_feat, 80, 900), 4),
       name = ifelse(seq_len(n_feat) %% 7 == 0, paste0("Compound", seq_len(n_feat)), "Unknown"),
       fill_pct = round(rowSums(abund > 0) / ncol(abund) * 100, 1))
}

make_synthetic_msdial <- function(path, ...) {
  d <- synthetic_data(...)
  meta_hdr <- c("Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name", "Adduct type", "Fill %",
                "S/N average")
  meta <- data.frame(d$id, d$rt_min, d$mz, d$name, "[M+H]+", d$fill_pct, 25)
  hdr  <- c(meta_hdr, d$filename)
  body <- cbind(as.matrix(meta), d$abund)
  # MSDIAL exports have a few rows above the header row
  pad  <- matrix("", 3, length(hdr))
  out  <- rbind(pad, hdr, body)
  openxlsx::write.xlsx(as.data.frame(out), path, colNames = FALSE, rowNames = FALSE)
  invisible(path)
}

make_synthetic_xcms <- function(dir, ...) {
  d <- synthetic_data(...)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  # Features named like MSDIAL's alignment IDs so both inputs give the same Feature_ID;
  # XCMS reports RT in seconds.
  feature <- sprintf("%04d", d$id)
  ft <- data.frame(feature = feature, mzmed = d$mz, rtmed = d$rt_min * 60,
                   npeaks = rowSums(d$abund > 0), check.names = FALSE)
  ft[d$label] <- d$abund
  det <- data.frame(feature = feature, check.names = FALSE)
  det[d$label] <- d$abund > 0
  sheet <- data.frame(batch_plate = d$batch, column = "RP", polarity = "POS", sample_label = d$label,
                      sample_type = d$type, injection_order = seq_along(d$label), filename = d$filename,
                      include = TRUE)
  paths <- file.path(dir, c("feature_table.csv", "sample_sheet.xlsx", "feature_table_detected.csv", "sample_qc.csv"))
  write.csv(ft, paths[1], row.names = FALSE)
  openxlsx::write.xlsx(sheet, paths[2])
  write.csv(det, paths[3], row.names = FALSE)
  write.csv(data.frame(sample_label = d$label, injection_ratio = 1), paths[4], row.names = FALSE)
  invisible(paths)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  dir  <- if (length(args) > 0) args[1] else "synthetic"
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  make_synthetic_msdial(file.path(dir, "synthetic_msdial.xlsx"))
  make_synthetic_xcms(dir)
}
