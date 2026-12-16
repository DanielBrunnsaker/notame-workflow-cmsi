#!/usr/bin/env bash
# End-to-end smoke test: runs the unit tests inside the image, loads the GUI,
# writes one small synthetic dataset as both inputs (MSDIAL export, and XCMS
# feature table + sample sheet), runs the full pipeline on each inside the
# Docker image (the XCMS run reads its inputs from a CONFIG_FILE), checks the
# key outputs exist and are sane, and checks that both inputs give the same
# output. A failed recipe makes the pipeline exit with an error, which stops
# this script. SAVE_PRE_CORRECTION_PLOTS=FALSE on purpose (that path once
# skipped creating the output folder).
#
#   tests/smoke_test.sh your-image-name
set -euo pipefail

IMAGE="${1:?usage: tests/smoke_test.sh <docker-image>}"
REPO="$(cd "$(dirname "$0")/.." && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK/data" "$WORK/out_msdial" "$WORK/out_xcms"

docker run --rm --entrypoint Rscript "$IMAGE" tests/run_tests.R
# The GUI's packages load (a missing system library once showed only at "gui")
docker run --rm --entrypoint Rscript "$IMAGE" -e 'setwd("app"); invisible(sys.source("app.R", new.env()))'

docker run --rm --user "$(id -u):$(id -g)" \
  -v "$REPO/tests:/tests:ro" -v "$WORK/data:/data" \
  --entrypoint Rscript "$IMAGE" /tests/make_synthetic_input.R /data

run() {  # run <output folder> <input env vars...>
  local out="$1"; shift
  docker run --rm --user "$(id -u):$(id -g)" \
    -v "$WORK/data:/data" -v "$WORK/$out:/processed" \
    "$@" -e PROJECT_FOLDER=/processed \
    -e COLUMN=RP -e POLARITY=POS -e N_CORES=2 -e SAVE_PRE_CORRECTION_PLOTS=FALSE \
    -e QC_RSD_FILTER=0.8 -e QC_REFERENCE=ltQC \
    -e CORRECTION_METHODS="none:none:none,loess:hybrid:combat,auto:qc:limma" \
    "$IMAGE"
}
run out_msdial -e IN_XLSX=/data/synthetic_msdial.xlsx
cat > "$WORK/data/xcms_config.yaml" <<'YAML'
IN_FEATURE_TABLE: /data/feature_table.csv
IN_SAMPLE_SHEET: /data/sample_sheet.xlsx
IN_DETECTED_TABLE: /data/feature_table_detected.csv
IN_SAMPLE_QC: /data/sample_qc.csv
YAML
run out_xcms -e CONFIG_FILE=/data/xcms_config.yaml

fail() { echo "SMOKE TEST FAILED: $*"; exit 1; }
for out in out_msdial out_xcms; do
  O="$WORK/$out"
  [ -f "$O/output/RP_POS/method_comparison.csv" ]  || fail "$out: method_comparison.csv missing"
  [ -f "$O/output/RP_POS/raw_reference.csv" ]      || fail "$out: raw_reference.csv missing"
  [ -f "$O/output/RP_POS/report.html" ]            || fail "$out: report.html missing"
  grep -q "Pipeline commit" "$O/intermediates/RP_POS/run_parameters.txt" || fail "$out: commit not recorded"
  grep -q "^SEED:" "$O/intermediates/RP_POS/run_parameters.txt"          || fail "$out: seed not recorded"
  # Feature clustering needs igraph, which notame only suggests
  ls "$O"/output/RP_POS/*/results_clustered*.xlsx >/dev/null 2>&1 || fail "$out: no clustered results (is igraph installed?)"
done

# structure_kept must be computed (it silently went NA when the output folder was missing)
docker run --rm -v "$WORK/out_msdial:/processed:ro" --entrypoint Rscript "$IMAGE" -e \
  'x <- read.csv("/processed/output/RP_POS/method_comparison.csv"); print(x); stopifnot(all(!is.na(x$structure_kept[x$method != "uncorrected"])))' \
  || fail "structure_kept is NA"

# Same data, either input: same output
docker run --rm -v "$REPO/tests:/tests:ro" -v "$WORK:/work:ro" --entrypoint Rscript "$IMAGE" \
  /tests/compare_outputs.R /work/out_msdial /work/out_xcms || fail "MSDIAL and XCMS input give different output"

echo "Smoke test passed"
