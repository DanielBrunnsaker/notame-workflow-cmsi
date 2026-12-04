#!/usr/bin/env bash
# End-to-end smoke test: runs the full pipeline inside the Docker image on a
# small synthetic MSDIAL export, then checks the key outputs exist and are
# sane. SAVE_PRE_CORRECTION_PLOTS=FALSE on purpose (that path once skipped
# creating the output folder).
#
#   tests/smoke_test.sh your-image-name
set -euo pipefail

IMAGE="${1:?usage: tests/smoke_test.sh <docker-image>}"
REPO="$(cd "$(dirname "$0")/.." && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK/data" "$WORK/out"

docker run --rm --user "$(id -u):$(id -g)" \
  -v "$REPO/tests:/tests:ro" -v "$WORK/data:/data" \
  --entrypoint Rscript "$IMAGE" /tests/make_synthetic_msdial.R /data/synthetic.xlsx

docker run --rm --user "$(id -u):$(id -g)" \
  -v "$WORK/data:/data" -v "$WORK/out:/processed" \
  -e IN_XLSX=/data/synthetic.xlsx -e PROJECT_FOLDER=/processed \
  -e COLUMN=RP -e POLARITY=POS -e N_CORES=2 -e SAVE_PRE_CORRECTION_PLOTS=FALSE \
  -e QC_RSD_FILTER=0.8 \
  -e CORRECTION_METHODS="none:none:none,loess:hybrid:combat,auto:qc:limma" \
  "$IMAGE"

CMP="$WORK/out/output/RP_POS/method_comparison.csv"
fail() { echo "SMOKE TEST FAILED: $*"; exit 1; }
[ -f "$CMP" ]                                        || fail "method_comparison.csv missing"
[ -f "$WORK/out/output/RP_POS/raw_reference.csv" ]   || fail "raw_reference.csv missing"
[ -f "$WORK/out/output/RP_POS/report.html" ]         || fail "report.html missing"
grep -q "Pipeline commit" "$WORK/out/intermediates/RP_POS/run_parameters.txt" || fail "commit not recorded"
grep -q "^SEED:" "$WORK/out/intermediates/RP_POS/run_parameters.txt"          || fail "seed not recorded"
grep -q ",success," "$WORK/out/intermediates/RP_POS/run_log.csv"              || fail "no method succeeded"
if grep -q ",failed," "$WORK/out/intermediates/RP_POS/run_log.csv"; then
  cat "$WORK/out/intermediates/RP_POS/run_log.csv"; fail "a method failed"
fi
# within_batch_dist_r must be computed (it silently went NA when the output folder was missing)
docker run --rm -v "$WORK/out:/processed:ro" --entrypoint Rscript "$IMAGE" -e \
  'x <- read.csv("/processed/output/RP_POS/method_comparison.csv"); print(x[, c("method","within_batch_dist_r","composite_score","ltqc_used_in_selection")]); stopifnot(all(!is.na(x$within_batch_dist_r[x$method != "uncorrected"])))' \
  || fail "within_batch_dist_r is NA"

echo "Smoke test passed"
