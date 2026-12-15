# Checks that two pipeline runs on the same data, one per input (MSDIAL and
# XCMS), give the same output: the same files, and the same tables apart from
# what only one input has (its file paths in the settings, and the
# annotations XCMS lacks: Metabolite_name, Adduct_type, SN_average).
#
#   Rscript tests/compare_outputs.R <PROJECT_FOLDER of run 1> <PROJECT_FOLDER of run 2>
suppressPackageStartupMessages(library(openxlsx))
args <- commandArgs(trailingOnly = TRUE)
a <- args[1]; b <- args[2]
problems <- character(0)
fail <- function(...) problems <<- c(problems, paste0(...))

files <- function(d) sort(list.files(d, recursive = TRUE))
fa <- files(a); fb <- files(b)
if (!identical(fa, fb))
  fail("different files: ", paste(c(setdiff(fa, fb), setdiff(fb, fa)), collapse = ", "))

# Tables that depend on the input by design
skip_csv  <- c("run_log.csv")                 # run times
skip_cols <- c("Metabolite_name", "Adduct_type", "SN_average", "Annotation_source")

same <- function(x, y) isTRUE(all.equal(x, y, check.attributes = FALSE, tolerance = 1e-10))

for (f in intersect(fa, fb)) {
  if (grepl("\\.csv$", f) && !basename(f) %in% skip_csv) {
    x <- read.csv(file.path(a, f)); y <- read.csv(file.path(b, f))
    if (!identical(colnames(x), colnames(y))) { fail(f, ": different columns"); next }
    keep <- !colnames(x) %in% skip_cols
    if (!same(x[keep], y[keep])) fail(f, " differs")
  } else if (grepl("\\.xlsx$", f) && grepl("^output/", f)) {
    sa <- getSheetNames(file.path(a, f)); sb <- getSheetNames(file.path(b, f))
    if (!identical(sa, sb)) { fail(f, ": different sheets"); next }
    for (s in sa) {
      x <- read.xlsx(file.path(a, f), sheet = s, check.names = FALSE)
      y <- read.xlsx(file.path(b, f), sheet = s, check.names = FALSE)
      if (!identical(colnames(x), colnames(y))) { fail(f, " [", s, "]: different columns"); next }
      if (s == "Settings") {                    # input paths and INPUT_MODE differ by design
        if (!identical(x[[1]], y[[1]])) fail(f, " [Settings]: different parameters")
        next
      }
      keep <- !colnames(x) %in% skip_cols
      if (!same(x[keep], y[keep])) fail(f, " [", s, "] differs")
    }
  }
}

if (length(problems) > 0) {
  cat("OUTPUTS DIFFER:\n", paste0("  ", problems, "\n"), sep = "")
  quit(status = 1)
}
cat("Outputs match (", length(fa), " files)\n", sep = "")
