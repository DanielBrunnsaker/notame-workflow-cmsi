# Writes a small synthetic MSDIAL alignment export for tests:
#   3 batches (B1, B2, B10 -- B10 checks natural batch ordering), each with
#   QC every 5th injection, 3 ltQC, a blank and biological samples; batch B2
#   has a repeated sample name (re-injection). Features carry multiplicative
#   within-batch drift and a per-batch offset.
#
#   Rscript tests/make_synthetic_msdial.R out.xlsx
make_synthetic_msdial <- function(path, n_feat = 60, n_per_batch = 30, seed = 1) {
  set.seed(seed)
  batches <- c(B1 = "2026-01-05", B2 = "2026-01-12", B10 = "2026-01-19")
  cols <- character(0)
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

    base   <- exp(rnorm(n_feat, 11, 1.2))
    drift  <- exp(seq(0, log(1.6), length.out = n))
    offset <- exp(rnorm(1, 0, 0.3))
    bio    <- ifelse(type == "Sample", 1, 0) * matrix(rnorm(n_feat * n, 0, 0.25), n_feat)
    m <- outer(base, drift) * offset * exp(bio + matrix(rnorm(n_feat * n, 0, 0.05), n_feat))
    m[, type == "SolvBlank"] <- m[, type == "SolvBlank"] * 0.01
    m[sample(length(m), round(0.05 * length(m)))] <- 0  # undetected
    mats[[b]] <- m
  }
  abund <- do.call(cbind, mats)

  meta_hdr <- c("Alignment ID", "Average Rt(min)", "Average Mz", "Metabolite name", "Adduct type", "Fill %")
  meta <- data.frame(seq_len(n_feat) - 1, round(runif(n_feat, 0.5, 12), 3), round(runif(n_feat, 80, 900), 4),
                     ifelse(seq_len(n_feat) %% 7 == 0, paste0("Compound", seq_len(n_feat)), "Unknown"),
                     "[M+H]+", 100)
  hdr  <- c(meta_hdr, cols)
  body <- cbind(as.matrix(meta), abund)
  # MSDIAL exports have a few rows above the header row
  pad  <- matrix("", 3, length(hdr))
  out  <- rbind(pad, hdr, body)
  openxlsx::write.xlsx(as.data.frame(out), path, colNames = FALSE, rowNames = FALSE)
  invisible(path)
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  make_synthetic_msdial(if (length(args) > 0) args[1] else "synthetic_msdial.xlsx")
}
