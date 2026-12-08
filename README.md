# notame-workflow-cmsi

Preprocessing pipeline for untargeted LC-MS metabolomics data. Converts a MSDIAL alignment export or an XCMS-based feature table + sample sheet to a standardised format, applies feature quality filters, and evaluates multiple drift and batch correction strategies in parallel.

Built around the [notame](https://github.com/antonvsdata/notame) R package.

## Overview

1. **Conversion** — either parses a MSDIAL alignment export, extracting sample metadata from filenames (format: `DATE_BATCH_COLUMN_POLARITY_SAMPLENAME_INJECTIONNUMBER`), or reads an XCMS-based feature table + sample sheet, which already carries structured sample metadata — see [XCMS input](#xcms-input) below. Either way, the result is converted to notame-compatible format.
2. **Feature filtering** — sequential pre-correction filters to remove low-quality features
3. **Drift and batch correction** — one or more correction methods run in parallel, each saved to its own output folder
4. **Imputation** — after correction: random forest imputation fills the originally missing positions only. Correction algorithms that require a complete matrix get temporary LoD/2 placeholders (half the feature's minimum in the batch); `combat` and `limma` don't, they run through HarmonizR on the measured values only
5. **QC metrics and comparison** — per-method quality metrics computed and compared in a summary table
6. **Feature clustering** — correlated features (e.g. isotopes, adducts) are grouped and compressed to one representative per cluster using notame's `cluster_features` / `compress_clusters`. Both the full unclustered and clustered outputs are retained.
7. **Output** — feature tables, source-pipeline annotations, and QC plots per method

## Requirements

Docker (recommended), or R 4.5+ with dependencies managed via `renv`.

## Usage

### Docker

Build the image (passing the commit so it's recorded in every run's settings):

```bash
docker build --build-arg GIT_COMMIT=$(git rev-parse --short HEAD) -t your-image-name .
```

`PROJECT_FOLDER`, `COLUMN`, and `POLARITY` are required, plus one input: either `IN_XLSX` (MSDIAL), or `IN_FEATURE_TABLE` + `IN_SAMPLE_SHEET` (XCMS — see [XCMS input](#xcms-input)). All other parameters are optional with defaults.

```bash
docker run --rm \
  -v /path/to/data:/data \
  -v /path/to/output:/processed \
  -e IN_XLSX=/data/msdial_export.xlsx \
  -e PROJECT_FOLDER=/processed \
  -e COLUMN=RP \
  -e POLARITY=POS \
  -e CORRECTION_METHODS="none:none:pmp_qcrsc,notame_spline:qc:ruv_s" \
  your-image-name
```

The container runs as root by default, so output files end up root-owned on
the host. Add `--user $(id -u):$(id -g)` to `docker run` to have them owned by
you instead.

Output folders are namespaced by `{COLUMN}_{POLARITY}` (e.g. `RP_POS`, `HILIC_NEG`), so multiple modes from the same project can share a single `PROJECT_FOLDER`.

### RStudio (via renv)

**Setup**

1. Double-click `notame-workflow-cmsi.Rproj` to open the project in RStudio.
2. RStudio may prompt you to install `renv` — accept, or run this yourself in the Console:
   ```r
   install.packages("renv")
   ```
3. Restore all required packages (this may take a few minutes the first time):
   ```r
   renv::restore()
   ```

**Running the pipeline**

4. In the RStudio Console, fill in your paths and settings and run:
   ```r
   Sys.setenv(
     IN_XLSX          = "C:/path/to/msdial_export.xlsx",  # your MSDIAL alignment export
     PROJECT_FOLDER   = "C:/path/to/output",              # where results will be saved
     COLUMN           = "RP",                             # chromatographic column (e.g. RP, HILIC)
     POLARITY         = "POS",                            # ionisation polarity: POS or NEG
     CORRECTION_METHODS = "none:none:pmp_qcrsc,notame_spline:qc:ruv_s"              # see Correction methods table below
   )
   source("notame-workflow.r")
   ```
   See Key parameters below for all available options.
   Results will appear in `PROJECT_FOLDER` under a subfolder named `{COLUMN}_{POLARITY}` (e.g. `RP_POS`).

### Help

```bash
Rscript notame-workflow.r --help
```

## Configuration file

Any parameter below can also be supplied via a YAML config file instead of
an environment variable — handy for avoiding long `docker run -e ...` chains
or checking a run's settings into version control. Point `CONFIG_FILE` at
the file:

```bash
docker run --rm \
  -v /path/to/data:/data \
  -v /path/to/output:/processed \
  -e CONFIG_FILE=/data/config.yaml \
  your-image-name
```

**Precedence:** env vars win over the config file when both set the same
parameter, so one-off Docker overrides keep working unchanged on top of a
shared config file. `IN_XLSX`, `PROJECT_FOLDER`, `COLUMN`, and `POLARITY`
can all come from the config file too — a config file alone is enough to
run the pipeline.

See [`config.example.yaml`](config.example.yaml) for a full worked example.

```yaml
IN_XLSX: /data/msdial_export.xlsx
PROJECT_FOLDER: /processed
COLUMN: RP
POLARITY: POS
CORRECTION_METHODS: none:none:pmp_qcrsc,notame_spline:qc:ruv_s
QC_DETECTION_LIMIT: 0.70
```

### Sample-type classification override

Sample type (QC / ltQC / Blank / Wash / Cond / SST / Sample) is normally
inferred from filename keywords (see [Sample types](#sample-types) below).
Labs using different naming conventions can override this via
`sample_type_rules` in the config file — an ordered list of `pattern`/`type`
pairs, tried top-to-bottom against the sample name (case-insensitive), first
match wins, anything unmatched falls back to `Sample`. This list **replaces**
the built-in defaults entirely when given, rather than extending them.
(This applies to the MSDIAL input path only — see [XCMS input](#xcms-input)
for how sample type is determined for XCMS-based input.)

```yaml
sample_type_rules:
  - pattern: "PoolQC"
    type: QC
  - pattern: "LongTermQC"
    type: ltQC
  - pattern: "^Blank_"
    type: Blank
```

## XCMS input

As an alternative to a MSDIAL alignment export, the pipeline accepts output
from an XCMS-based pipeline: a feature table CSV (`IN_FEATURE_TABLE`) plus a
sample sheet XLSX (`IN_SAMPLE_SHEET`). Set both (env var or config file) instead
of `IN_XLSX` — exactly one of the two input methods must be given.

```bash
docker run --rm \
  -v /path/to/data:/data \
  -v /path/to/output:/processed \
  -e IN_FEATURE_TABLE=/data/feature_table.csv \
  -e IN_SAMPLE_SHEET=/data/sample_sheet.xlsx \
  -e IN_DETECTED_TABLE=/data/feature_table_detected.csv \
  -e PROJECT_FOLDER=/processed \
  -e COLUMN=RP \
  -e POLARITY=NEG \
  your-image-name
```

Unlike MSDIAL exports, this pipeline already carries structured sample
metadata (no filename parsing needed) and the two files are joined by
**`sample_label`** — every abundance column in the feature table must be
headed by a value from the sample sheet's `sample_label` column.

**`sample_label` must be unique** across the samples being processed (it's
the join key, and becomes `Original_name` in the output as-is). If your
naming convention reuses a plate-relative label per batch (e.g. `sQC01` in
every batch), include the batch in the label itself (e.g. `B10W22-sQC01`)
so it's unique — a duplicate is rejected with a clear error rather than
silently dropping the extra samples.

**`IN_FEATURE_TABLE`** (csv) must have: `feature`, `mzmed`, `rtmed`, plus one
abundance column per sample (headed by `sample_label`). `npeaks` (used for
`Fill_pct`), `mzmin`/`mzmax`/`rtmin`/`rtmax`/`ms_level` and the per-type
detection-count columns (`Blank`, `ltQC`, `Sample`, `sQC`, `QC`) are carried
through into the output but not required; other columns are ignored. `rtmed`/
`rtmin`/`rtmax` are assumed to be in **seconds** (XCMS's own convention) and
are converted to minutes to match notame's `Average_Rt_min`.

**`IN_SAMPLE_SHEET`** (xlsx) must have: `batch_plate`, `column`, `polarity`,
`sample_label`, `sample_type`, `injection_order`, `filename`, `include`.
`batch_plate` (not `batch`) is used as the batch grouping for drift/batch
correction, since a nominal batch can span multiple plates. `injection_order`
must be numeric for every included row (the run stops and lists the rows
otherwise). If it is unique across the samples being processed (a study-wide
order, e.g. from the mzML acquisition time), it is used as-is: batches follow
acquisition order, and gaps keep their real spacing. If it restarts in each
batch, batches are ordered by `batch_plate` name instead (`B2` before `B10`).
The log says which was used. Rows are
filtered to `include == TRUE` and to the requested `COLUMN`/`POLARITY`
(case-insensitive); the run fails with a clear error if nothing matches. A
row with `needs_review == TRUE` that's still included triggers a warning
rather than being dropped. Optional **`exclude_for_downstream`** (TRUE/FALSE):
`TRUE` leaves a sample out of this pipeline while `include` keeps its own
meaning (input to peak picking) -- use it for samples excluded after peak
picking/alignment. Each excluded sample is listed in the log, with the
sheet's `exclude_reason` column when present. Included rows without a column
in the feature table (e.g. dropped during peak picking) are skipped and
listed in the log too.

`sample_type` is mapped to the pipeline's internal QC vocabulary via a
built-in table (not config-overridable, since this field is already an
authoritative typed value rather than a filename guess):

| sample_type | → | Internal type |
|---|---|---|
| `Sample` | → | `Sample` |
| `sQC`, `QC` | → | `QC` |
| `ltQC` | → | `ltQC` |
| `Blank` | → | `Blank` |
| `MatrixBlank` | → | `MatrixBlank` |
| `Wash` | → | `Wash` |
| `Cond` | → | `Cond` |
| `SST` | → | `SST` |
| anything else | → | `Sample` |

**`IN_DETECTED_TABLE`** (csv, optional) says which values were detected as
peaks: a `feature` column plus one `TRUE`/`FALSE` column per sample, headed by
`sample_label` (the same layout as the abundance part of the feature table;
`TRUE` = detected, `FALSE` = gap-filled or missing; empty cells count as not
detected). It must cover every feature and sample being processed. Rule:
**gap-filled values are measured values.** XCMS integrates them at the
feature's m/z and retention-time-corrected RT, so they count as detected in
every feature filter (`QC_DETECTION_LIMIT`, `SAMPLE_DETECTION_LIMIT`,
`MIN_BATCH_DETECTION`, `MIN_BATCH_DETECTION_FRAC`, QC-RSD) and are used in the
batch missingness rule, the correction, the QC metrics and the imputation
(they are never re-imputed). The table is used only where a fill can't be
taken as signal: the failed-injection floors `MIN_QC_SAMPLE_DETECTION` and
`MIN_SAMPLE_DETECTION` count detected peaks only (gap-filling gives an empty
injection a value for every feature), and the detection columns of
`sample_detection_rate.csv`, `batch_summary.csv` and
`batch_detection_filter.csv` report detected peaks. Without this table every
non-missing value counts as detected. The log reports the share of present
values that were gap-filled.

**`IN_SAMPLE_QC`** (csv, optional) is the peak-picking QC report, one row per
injection. Setting it turns on a rule that excludes unreliable injections
before anything else runs. It needs columns `sample_label` and `injection_ratio`
(peak count relative to the batch reference); other columns, such as an RT-shift
flag, are ignored, since retention-time alignment (e.g. Obiwarp) corrects shifts.
The rule, using the sheet's `sample_type`:

| Type | Excluded if |
|---|---|
| QC, ltQC | `injection_ratio` < `QC_MIN_INJECTION_RATIO` (0.35) |
| Sample | `injection_ratio` < `SAMPLE_MIN_INJECTION_RATIO` (0.2) |
| Blank and other types | never |

QC injections should be identical, so the bar is higher. For study samples a
low peak count may be biology, so only a large drop excludes. A missing ratio
never excludes, and a sample without a row in the report is kept (the log says
how many).

**Excluded samples are recorded.** Every sample left out before import is
listed with its reason in `intermediates/excluded_samples.csv` and in the log:
`exclude_for_downstream` (with `exclude_reason`), the `IN_SAMPLE_QC` rule, or
no column in the feature table. The pipeline's own later removals (detection
rate, QC outliers) are in the log and counted per batch in `batch_summary.csv`.

Since this pipeline doesn't produce metabolite annotations, the
`Adduct_type`/`Metabolite_name` output columns are left blank for XCMS runs;
`Fill_pct` is computed from `npeaks` (features actually detected) as a
directly analogous substitute.

## Key parameters

| Variable | Required | Default | Description |
|---|---|---|---|
| `CONFIG_FILE` | No | — | Path to an optional YAML config file supplying defaults for any parameter in this table (env vars still take precedence — see [Configuration file](#configuration-file)) |
| `IN_XLSX` | Yes\* | — | Path to MSDIAL alignment export (.xlsx). \*Required unless `IN_FEATURE_TABLE`+`IN_SAMPLE_SHEET` are set instead |
| `IN_FEATURE_TABLE` | Yes\* | — | Path to an XCMS-based feature table (.csv) — alternative to `IN_XLSX`, see [XCMS input](#xcms-input) |
| `IN_SAMPLE_SHEET` | Yes\* | — | Path to the XCMS pipeline's sample sheet (.xlsx) — required together with `IN_FEATURE_TABLE` |
| `IN_SAMPLE_QC` | No | — | XCMS input only: peak-picking QC report (.csv). If set, unreliable injections are excluded by rule — see [XCMS input](#xcms-input) |
| `IN_DETECTED_TABLE` | No | — | XCMS input only: detection table (.csv, `TRUE` = detected peak, `FALSE` = gap-filled or missing). Gap-filled values count as detected in the feature filters; the table is used only by the failed-injection floors and the detection columns of the reports — see [XCMS input](#xcms-input) |
| `PROJECT_FOLDER` | Yes | — | Root output directory |
| `FORCE_RECONVERT` | No | `FALSE` | Force re-running the conversion step even if a cached result from a previous run is found |
| `COLUMN` | Yes | — | Chromatographic column type (e.g. `RP`, `HILIC`) |
| `POLARITY` | Yes | — | Ionisation polarity (`POS` / `NEG`) |
| `CORRECTION_METHODS` | No | `none:none:none,notame_spline:qc:ruv_s` | Comma-separated list of `drift:basis:batch` recipes to run (see [Correction methods](#correction-methods) below) |
| `QC_DETECTION_LIMIT` | No | `0.70` | Min detection rate in QC samples (Broadhurst et al. 2018: "typically set to > 70%"). Gap-filled values count as detected |
| `SAMPLE_DETECTION_LIMIT` | No | `0.20` | Min detection rate in biological samples. Gap-filled values count as detected |
| `MIN_SAMPLE_DETECTION` | No | `0.10` | Min fraction of features detected in a biological sample for it to be kept (detected peaks only, with `IN_DETECTED_TABLE`). A floor for failed/empty injections, not an outlier test — removed before correction because a near-empty injection would otherwise feed into its batch's drift and batch-correction fits. Set to `0` to disable |
| `MIN_QC_SAMPLE_DETECTION` | No | `0.20` | Min fraction of features detected in a QC or ltQC sample for it to be used as reference (detected peaks only, with `IN_DETECTED_TABLE`). Samples below this are removed before processing (e.g. empty injections) |
| `QC_MIN_INJECTION_RATIO` | No | `0.35` | With `IN_SAMPLE_QC`: exclude a QC/ltQC whose `injection_ratio` is below this |
| `SAMPLE_MIN_INJECTION_RATIO` | No | `0.2` | With `IN_SAMPLE_QC`: exclude a Sample whose `injection_ratio` is below this |
| `QC_OUTLIER_MAD_K` | No | `5` | Multivariate outlier check for QC/ltQC samples, run separately per group and per batch, after `MIN_QC_SAMPLE_DETECTION`'s removal. A sample is flagged if its PCA-space distance (log2 intensities, unit-variance scaled, top 5 PCs) from its batch group's median score exceeds `median(distances) + K * mad(distances)`. Lower = more aggressive; higher = more conservative. Complements `MIN_QC_SAMPLE_DETECTION` — catches a sample with a normal detection rate but an anomalous intensity profile (contamination, carryover, a degrading/recovering column). Batches with fewer than `QC_OUTLIER_MIN_N` samples of a group are skipped. Set to `0` to disable |
| `QC_OUTLIER_MIN_N` | No | `3` | Minimum samples of a group (QC or ltQC) a batch must have for `QC_OUTLIER_MAD_K`'s check to run there. 3 is the practical floor — PCA correctly caps at 2 dimensions with 3 points and MAD of 3 distances is still well-defined (weak power, not meaningless), but 2 points give no third reference to judge "typical spread" against. Default is 3 rather than a higher conventional floor specifically because ltQC groups are often exactly 3 per batch by design — a higher default would silently skip ltQC's check in every batch for a setup like that |
| `BATCH_MISSING_MAD_K` | No | `5` | Batch rule: flag a batch whose median missingness per biological sample (share of features with no value at all; gap-filled values count as present) is more than K MADs above the median across batches (one-sided; R's `mad()`, so K reads like a z-score). The default is lenient on purpose, so only clearly broken batches are removed: removing a batch loses all its samples (Leys et al. 2013 suggest 2.5 for outliers in general; use that to be stricter). Missing values rather than detected peaks, because they are the usual data-quality measure and a batch with lower sensitivity still has its signal in the gap-filled values; biological samples only, because batches differ in their number of pooled QCs. Needs at least 5 batches. `0` = off |
| `MAX_BATCH_REMOVED_FRAC` | No | `1` (off) | Batch rule: flag a batch that lost more than this fraction of its Sample, QC and ltQC injections. Off by default: each remaining injection has passed its own checks, a batch that is too small is caught by `MIN_BATCH_SAMPLES`, and one whose remaining samples are worse by `BATCH_MISSING_MAD_K`. Turning it on would also remove the good injections of a batch whose failed injections were rerun elsewhere. `removed_frac` is reported in `batch_qc.csv` either way. Counts, per batch: sample sheet rows marked `exclude_for_downstream`, rows excluded by `IN_SAMPLE_QC`, sheet rows with no column in the feature table (all listed in `excluded_samples.csv`), and the detection-rate and QC outlier removals. Keep failed injections in the sample sheet (marked `exclude_for_downstream`) so they are counted. `1` = off |
| `MIN_BATCH_SAMPLES` | No | `10` | Batch rule: flag a batch with fewer biological samples left after sample removal. `0` = off |
| `BATCH_QC_REMOVE` | No | `TRUE` | `TRUE` removes flagged batches; `FALSE` only flags them (in the log, `batch_qc.csv` and `batch_summary.csv`) |
| `MIN_BATCH_DETECTION` | No | `2` | Min number of non-missing values (detected or gap-filled) a feature must have in every batch. ComBat and limma need ≥ 2 values in a batch to estimate it, so with `2` every feature is corrected in every batch in one fit. Below that, HarmonizR leaves the batch out for that feature (its values are imputed afterwards), and a feature whose set of usable batches no other feature shares is left uncorrected; the log counts both. For complete-matrix methods, a batch without values would be a constant block of LoD/2 placeholders. A technical floor, not a quality filter: it counts values rather than detections, so it does not get stricter as the number of batches grows (set to `0` to disable) |
| `MIN_BATCH_DETECTION_FRAC` | No | `0` (disabled) | Min fraction (0-1) of each batch's samples a feature must be detected in. Unlike `MIN_BATCH_DETECTION` (an absolute count), this scales with batch size, so batches of very different sizes get a consistent relative bar rather than a fixed count that's stringent for a small batch and lax for a large one. Applied in addition to `MIN_BATCH_DETECTION`, not instead of it. Most relevant for `batch=waveica`/`waveica_v1`, where LoD/2-imputed placeholders participate directly in fitting the correction — a batch with disproportionately more missingness than others risks its placeholder pattern being mistaken for real signal |
| `MIN_BATCH_PASS_FRAC` | No | `1.0` | Fraction of batches that must clear `MIN_BATCH_DETECTION_FRAC` for a feature to survive it (does not relax `MIN_BATCH_DETECTION`). Lower it so one weak batch can't veto an otherwise well-detected feature. Works in steps of 1/n_batches. With many batches, `1.0` removes evenly detected features by chance (each batch is another chance to fall below the bar), so use e.g. `0.9`. The per-batch fraction filter is not part of the published QC guidelines and is off by default |
| `QC_RSD_FILTER` | No | `none` | Pre-correction QC RSD cutoff (robust: MAD/median). A feature is removed if its RSD exceeds this in ≥ 50% of the batches where it can be evaluated (≥ 2 QC observations); features with no evaluable batch are kept. Set to e.g. `0.80` to enable |
| `RSD_THRESHOLD` | No | `0.30` | RSD threshold for post-correction output filtering. Controls both global (`_rsdXX`) and per-batch (`_batchrsdXX`) filtered outputs. Suffix reflects the threshold, e.g. `_rsd40` if set to `0.40`. Broadhurst et al. 2018: "typically set to < 20% ... or < 30% ... depending on the sample type" |
| `D_RATIO_THRESHOLD` | No | `0.50` | D-ratio threshold, applied together with `RSD_THRESHOLD` to both filtered outputs (the file names keep the `_rsdXX` suffix). Robust D-ratio after correction: MAD(QC) / MAD(non-QC injections), i.e. technical vs. biological spread. Broadhurst et al. 2018: "at most, < 50% (preferably much lower)". `0` = off |
| `QC_REFERENCE` | No | `QC` | Which QC is the study-wide reference. `QC`: one sQC pool for the whole study, used within and across batches (typical for smaller studies). `ltQC`: sQC pools are prepared per batch, so sQC is used only within a batch and the ltQC (the same material in every batch) is the reference across batches. With `ltQC`: `_rsdXX` uses ltQC RSD and ltQC D-ratio (MAD(ltQC) / MAD(Sample)); `_batchrsdXX` uses per-batch sQC RSD and per-batch sQC D-ratio (MAD(QC) / MAD(Sample) within the batch), each < threshold in ≥ 50% of batches; `ruv_s` treats the ltQC as one replicate set and the sQC of each batch as its own set; `pmp_qcrsc`/`batchcorr` print a warning (they align batches on sQC). In both modes, a `waveica`/`waveica_v1` parameter search scores candidates on this group (D-ratio vs. Sample); WaveICA never fits on QC or ltQC, so either is held out. Needs at least 2 ltQC injections. See [Choosing QC_REFERENCE](#choosing-qc_reference) |
| `LOW_INT_FILTER_FRAC` | No | `0` (off) | Low-intensity cutoff as fraction of mean p80 intensity (overridden by `LOW_INT_FILTER`). Off by default: peak picking already applies an intensity threshold, noise-level features are removed by the blank, QC detection and QC RSD/D-ratio rules, and a fraction of the mean follows the few most intense features rather than the noise level. For an intensity floor, prefer `LOW_INT_FILTER` at the instrument's noise level |
| `LOW_INT_FILTER` | No | `none` | Absolute low-intensity cutoff (overrides `LOW_INT_FILTER_FRAC`) |
| `LOW_INT_PERCENTILE` | No | `0.80` | Percentile used for the low-intensity filter |
| `BLANK_RATIO` | No | `none` | Blank filter ratio — removes features where mean(Sample) ≤ `BLANK_RATIO` × mean(SolvBlank). Set to e.g. `1` to enable |
| `LOESS_QC_SPAN` | No | `0.75` | LOESS smoothing span for `drift=loess`'s QC-based fit (`basis=qc`, or `basis=hybrid`'s QC branch). Higher = smoother, more conservative |
| `LOESS_SAMPLE_SPAN` | No | `0.9` | LOESS smoothing span for `drift=loess`'s samples-based fit (`basis=samples`, or `basis=hybrid`'s samples branch), fit on biological samples instead of QC. Wider than `LOESS_QC_SPAN` by default since sample points are far noisier |
| `SPLINE_QC_SPAR` | No | `0.6` | Cubic smoothing spline (`stats::smooth.spline`) `spar` for `drift=spline`'s QC-based fit. Higher = smoother, more conservative. Fixed, not auto-searched — see `SPLINE_QC_CV_SPARS` for per-feature CV selection, or `AUTO_SPLINE_SPARS`/`drift=auto` for a per-batch CV-chosen `spar` instead |
| `SPLINE_SAMPLE_SPAR` | No | `0.8` | Smoothing spline `spar` for `drift=spline`'s samples-based fit. Higher than `SPLINE_QC_SPAR` by default — unlike LOESS/Huber, plain `smooth.spline` has no robust/outlier-resistant mode, so extra smoothing is this candidate's main defense against a single biological outlier |
| `DRIFT_SAMPLE_MIN_OBS` | No | `10` | Min finite sample observations per feature required to attempt a samples-based drift fit (`basis=samples`, or `basis=hybrid`'s samples branch; applies to `drift=loess`, `huber`, `spline` and `auto`'s samples tier). Higher than the QC-based fit's threshold of 4 |
| `DRIFT_MIN_QC_PER_BATCH` | No | `5` | Min QC samples a batch needs to use the QC-based fit under `basis=hybrid` (applies to `drift=loess`, `drift=huber`, and `drift=spline` alike). Batches at or above this use the QC-based fit (`LOESS_QC_SPAN`/`HUBER_QC_K`/`SPLINE_QC_SPAR`); batches below it trial the samples-based fit (`LOESS_SAMPLE_SPAN`/`HUBER_SAMPLE_K`/`SPLINE_SAMPLE_SPAR`, `DRIFT_SAMPLE_MIN_OBS`), validated per `DRIFT_MIN_LTQC_VALIDATE`. Also the hard cutoff for `basis=qc` (no samples-based fallback there — batches below this are left uncorrected). Default from Broadhurst et al. 2018: "at least five pooled QCs distributed evenly across a single batch" |
| `DRIFT_MIN_QC_NONLINEAR` | No | `8` | Min QC samples a batch needs for a nonlinear QC fit: `drift=loess`, `drift=spline`, `notame_spline`, and the LOESS/spline candidates of `drift=auto`. A batch with at least `DRIFT_MIN_QC_PER_BATCH` but fewer than this gets a QC-based Huber (linear) fit instead (`HUBER_QC_K`, or `HUBER_QC_CV_KS` if set); under `auto` it chooses between Huber and `flat` only and does not vote in the family lock. `pmp_qcrsc` (also a spline) leaves such a batch uncorrected. Samples-based fits are not affected (they fit on the samples, not the QC). Broadhurst et al. 2018: "If a nonlinear signal correction algorithm is to be used, then it is recommended that at least eight pooled QCs samples are used". `0` = off |
| `DRIFT_MIN_QC_COVERAGE` | No | `0.8` | Min QC coverage for a QC-based drift fit (`basis=qc`, `hybrid` and `auto`): the share of a batch's samples and ltQC injected between its first and last QC. Batches below it are treated like batches with too few QCs. `0` = QC count only |
| `DRIFT_MIN_LTQC_VALIDATE` | No | `2` | Min ltQC samples a batch needs to validate the samples-based trial correction under `basis=hybrid` (batches below `DRIFT_MIN_QC_PER_BATCH` only). The trial is kept if it improves the ltQC/Sample D-ratio (`MAD(ltQC)/MAD(Sample)`, lower is better) versus the uncorrected batch, discarded otherwise — D-ratio rather than raw ltQC RSD, since any real drift correction shrinks sample variance somewhat, so it only credits a disproportionate improvement in ltQC relative to Sample. Batches with fewer ltQC than this are left uncorrected — there's no way to validate the trial |
| `DRIFT_HYBRID_VALIDATE` | No | `TRUE` | Set to `FALSE` to skip ltQC validation entirely under `basis=hybrid`: any batch below `DRIFT_MIN_QC_PER_BATCH` then always gets the samples-based correction, regardless of ltQC availability or outcome. Reintroduces the risk the validation step exists to catch — use deliberately |
| `AUTO_LOESS_SPANS` | No | `0.5,0.75,0.9` | Comma-separated LOESS spans `drift=auto` evaluates as candidates for the QC-based selection (leave-one-out CV on QC) |
| `AUTO_HUBER_KS` | No | `1.0,1.345,2.0` | Comma-separated Huber regression `k` values (`MASS::rlm`, `psi.huber`) `drift=auto` evaluates as candidates for the QC-based selection. Lower = more robust to outlier QC but less statistically efficient; `1.345` is `rlm`'s own default |
| `AUTO_SPLINE_SPARS` | No | `0.4,0.6,0.8` | Comma-separated smoothing spline `spar` values `drift=auto` evaluates as candidates for the QC-based selection. Fixed grid points, like the other `AUTO_*` lists — not `smooth.spline`'s own internal CV, which would be a redundant nested CV on top of the outer per-batch selection |
| `AUTO_SAMPLE_LOESS_SPANS` | No | `0.3,0.6,0.9` | Comma-separated LOESS spans `drift=auto` evaluates for the samples-based selection (robust LOESS fit on samples, scored by ltQC spread after correction) |
| `AUTO_SAMPLE_HUBER_KS` | No | `1.0,1.345,2.0` | Comma-separated Huber `k` values for `drift=auto`'s samples-based candidate pool |
| `AUTO_SAMPLE_SPLINE_SPARS` | No | `0.5,0.7,0.9` | Comma-separated smoothing spline `spar` values for `drift=auto`'s samples-based candidate pool. Higher range than `AUTO_SPLINE_SPARS`, since `smooth.spline` has no robust mode of its own |
| `AUTO_MIN_QC_PER_BATCH` | No | `5` | Min QC samples a batch needs to contribute to (and, under `basis=hybrid`, receive) `drift=auto`'s QC-based candidate selection, rather than its samples-based one |
| `AUTO_MIN_LTQC_VALIDATE` | No | `2` | Min ltQC samples a batch needs to select (and receive) its own `drift=auto` samples-based candidate at all. Under `basis=samples`, `hybrid`, and `qc` alike, a batch below this threshold has no held-out evidence to select from and is left uncorrected — each batch's selection depends only on its own ltQC/QC count, never on other batches |
| `AUTO_MIN_CV_OBS` | No | `4` | Min finite QC observations a feature needs before `drift=auto`'s QC tier fits any candidate for it. The samples tier uses `DRIFT_SAMPLE_MIN_OBS` instead |
| `AUTO_MIN_IMPROVEMENT` | No | `0.05` | Relative margin a `drift=auto` candidate must beat `flat` (no correction) by, per batch, to be applied (`0.05` = score at least 5% lower). Guards against picking a curve by chance, which matters most in the samples tier where only 2–3 ltQC per batch decide. `0` = plain best score |
| `HUBER_QC_K` | No | `1.345` | Huber regression tuning constant (`MASS::rlm`, `psi.huber`) for `drift=huber`'s QC-based fit (`basis=qc`, or `basis=hybrid`'s QC branch). Fixed, not auto-searched — see `HUBER_QC_CV_KS` for per-feature CV selection, or `AUTO_HUBER_KS`/`drift=auto` for a per-batch CV-chosen `k` instead |
| `HUBER_SAMPLE_K` | No | `1.345` | Huber tuning constant for `drift=huber`'s samples-based fit (`basis=samples`, or `basis=hybrid`'s samples branch) |
| `SPLINE_QC_CV_SPARS` | No | (disabled) | Comma-separated smoothing spline `spar` candidates for `drift=spline`'s QC-based step. Same idea as `LOESS_QC_CV_SPANS`/`HUBER_QC_CV_KS` — per-feature leave-one-out CV instead of one shared `SPLINE_QC_SPAR` |
| `SVA_N_SV` | No | auto | Number of surrogate variables SVA estimates for `batch=sva`'s correction step (`sva::num.sv`, Buja-Eyuboglu permutation test). `0` disables SVA (Batch-only correction via `limma::removeBatchEffect`) |
| `LOESS_QC_CV_SPANS` | No | (disabled) | Comma-separated LOESS span candidates for `drift=loess`'s QC-based step (`basis=qc`, or `basis=hybrid`'s QC branch). When set, span is chosen per **feature** via leave-one-out CV on QC (mirroring `notame::correct_drift()`'s own per-feature `smooth.spline()` parameter selection) instead of one shared `LOESS_QC_SPAN`. Safe per-feature only because it's evaluated against QC (technical replicates); not offered for `basis=samples` |
| `HUBER_QC_CV_KS` | No | (disabled) | Same idea as `LOESS_QC_CV_SPANS`, for `drift=huber`'s QC-based step |
| `CORDBAT_REF_BATCH` | No | auto | Reference batch ID for `batch=cordbat`. All other batches are corrected onto this batch. Defaults to auto-selecting the batch with the lowest median feature RSD |
| `WAVEICA_ALPHA` | No | `0.05` | Comma-separated trade-off value(s) (0-1) for `batch=waveica` (WaveICA2.0)'s internal ICA step: 0 = spatial ICA, 1 = temporal ICA. **Not** a significance/flagging threshold — it doesn't itself control how many components get removed (see `WAVEICA_CUTOFF`). A single value is fixed; multiple values trigger a search (see below) |
| `WAVEICA_CUTOFF` | No | `0.10` | Comma-separated threshold(s) (0-1): the minimum R² (vs. injection order) an individual ICA component must reach to be subtracted out as technical noise. This is the actual aggressiveness dial — every wavelet level is always ICA-decomposed regardless; `Cutoff` decides which resulting *components* get removed, not which levels get analyzed. Lower = more aggressive (more components removed); higher = more conservative. Single value fixed, multiple values searched |
| `WAVEICA_K` | No | `auto` (`2 x n_batches`) | Comma-separated number(s) of independent components to decompose into. Each entry is a number or `auto` (`2 x n_batches`, resolved per-run). Single value fixed, multiple values searched |
| `WAVEICA_WF` | No | `haar` | Wavelet family for `batch=waveica`. Not searched (kept fixed — see [Correction methods](#correction-methods)) |
| `WAVEICA_V1_WF` | No | `haar` | Wavelet family for `batch=waveica_v1` (the original WaveICA — separate setting from `WAVEICA_WF`, different package). Not searched |
| `WAVEICA_V1_K` | No | `20` | Comma-separated number(s) of components `batch=waveica_v1`'s ICA step decomposes into. Each entry is a number or `auto` (`2 x n_batches`, same convention as `WAVEICA_K` — not something the original package defines itself). Single value fixed, multiple values searched |
| `WAVEICA_V1_T` | No | `0.05` | Comma-separated p-value threshold(s) (0-1) for considering a component associated with batch in `batch=waveica_v1` — tested against real batch labels directly, unlike `WAVEICA_CUTOFF`'s GAM-R²-against-injection-order proxy; a component is removed if its p-value falls below this. Higher = more aggressive (looser bar, more components removed); lower = more conservative — opposite direction from `WAVEICA_CUTOFF`, which thresholds an R² a component must *exceed*, not a p-value it must fall under. Single value fixed, multiple values searched |
| `WAVEICA_V1_T2` | No | `0.05` | Threshold (0-1) for considering a component associated with a biological comparison group in `batch=waveica_v1`. Currently inert — this pipeline has no biological-group column to supply `waveica_v1`'s optional `group` argument. Not searched, since it has no effect here |
| `WAVEICA_V1_ALPHA` | No | `0` | Comma-separated trade-off value(s) (0-1) between sample-wise and variable-wise independence in `batch=waveica_v1`'s ICA step. The same *kind* of parameter as `WAVEICA_ALPHA` (both are ICA spatial/temporal trade-offs) — kept as a separate setting since they're independent packages with separately-tuned defaults, not because the concept differs. Single value fixed, multiple values searched |
| `COMBAT_MEAN_ONLY` | No | `FALSE` | Whether ComBat (`batch=combat`, with any drift method) adjusts only each feature's per-batch mean (`TRUE`) or also forces every batch's variance to match a common value (`FALSE`, ComBat's own default). Forcing variance equal across batches is the usual cause of PCA looking artificially "flattened" after correction when batches genuinely differ in spread. The default is ComBat's own (`sva::ComBat`). `auto` tries both and keeps whichever gives the better ltQC/Sample D-ratio; the ltQC is then no longer fully independent of the correction (`ltqc_used_in_selection`) |
| `COMBAT_PAR_PRIOR` | No | `TRUE` | Whether ComBat's empirical Bayes prior is estimated parametrically (`TRUE`, ComBat's default; assumes a Normal/Inverse-Gamma shape — faster) or non-parametrically (`FALSE` — slower, more robust to non-Gaussian batch effects). `auto` tries both and keeps whichever gives the better ltQC/Sample D-ratio, same mechanism as `COMBAT_MEAN_ONLY` |
| `RUV_K` | No | `3` | Unwanted variation factors for `batch=ruv_s` (notame's RUV-S) |
| `SERRF_NUM` | No | `5` | Correlated features used as random-forest predictors per feature in `batch=serrf`. Capped at runtime at half the smallest per-batch QC count |
| `NORMALIZATION` | No | `none` | Post-correction normalisation (`none` / `pqn`). See [Normalisation](#normalisation) |
| `SAVE_PRE_CORRECTION_PLOTS` | No | `TRUE` | Save QC plots of the data before correction (slow on large datasets) |
| `N_CORES` | No | available − 1 | Number of worker processes. The default respects container CPU limits (`docker run --cpus=N`) |
| `IMPUTE_NTREE` | No | `100` | Trees per forest in RF imputation (missForest's `ntree`). Imputation is usually the slowest step and runs once per correction method; time scales roughly with this number, so `50` about halves it, with a small loss of accuracy |
| `IMPUTE_MAXITER` | No | `10` | Max iterations of RF imputation (missForest's `maxiter`). missForest usually stops earlier on its own, once the imputed values stop improving; a lower cap only saves time when it would run longer. The log reports how long each imputation took |
| `SEED` | No | `42` | Random seed. RF imputation, SERRF, CordBat, ICA and PERMANOVA are random; the same seed, input and settings give the same results. Reset before every correction method, so a method's result doesn't depend on which other methods ran |

**D-ratio alone isn't trusted for `waveica`/`waveica_v1` search selection.** Real runs surfaced two distinct ways a candidate can "win" on D-ratio without actually being a good correction: shrinking Sample variance faster than QC_REFERENCE group variance (destroying biological signal, not removing noise), or inflating scatter *within* the QC_REFERENCE group replicates themselves (QC/ltQC samples should stay tight regardless of correction). Both showed up as a visibly worse QC/ltQC clustering in PCA despite a "better" D-ratio. To catch this, both search functions also compute `dist_ratio` (PCA-space distance ratio on log2, unit-variance-scaled data, QC_REFERENCE group vs. Sample) for the *uncorrected* data as a baseline, and exclude any candidate whose `dist_ratio` is worse than that baseline before picking the D-ratio winner — printed per-candidate as `[excluded: dist_ratio worse than uncorrected]`. If every candidate fails the guard (or the baseline itself can't be computed), it falls back to the first grid entry with a clear message, same as the existing "no computable D-ratio" fallback.

**Recommended first-pass search grid for `batch=waveica`.** The single-value defaults above (`0.05`/`0.10`/`auto`) are deliberately fixed — no search unless you ask for one. For a new dataset, we recommend running one broad characterization search before narrowing down:

```
-e WAVEICA_ALPHA="0,0.25,0.5,0.75,1"
-e WAVEICA_CUTOFF="0.05,0.10,0.20,0.30,0.40,0.50"
-e WAVEICA_K="auto,10,20,40"
```

120 combinations, parallelized across `N_CORES`. Rationale: `WAVEICA_ALPHA` spans its full 0–1 range at even spacing to catch either a monotonic trend toward one boundary or an interior optimum; `WAVEICA_CUTOFF` is denser at the low-to-moderate end where component selection is most sensitive, coarser above 0.30 since very high values tend to converge toward a no-op; `WAVEICA_K` spans roughly 2×–10×+ `auto`'s own value (`2 x n_batches`), the widest relative range of the three since it showed the least sign of plateauing in practice. Treat this as a one-off scan to characterize a new dataset, not something to rerun by default — once you see the shape of the response surface, a narrower follow-up grid (e.g. fixing `WAVEICA_ALPHA` near its apparent optimum and refining `WAVEICA_CUTOFF`/`WAVEICA_K` resolution around wherever the best region showed up) is usually more useful than repeating the full scan.

## Correction methods

Each `CORRECTION_METHODS` entry is a `drift:basis:batch` recipe — three independent choices, not one opaque method name — so any combination below is directly reachable without new code. Each recipe gets its own output subfolder (colons become dashes in the folder name; the recipe string itself, colons included, is preserved everywhere else — logs, the `method` column in QC summary CSVs, `method_comparison.csv`).

```
CORRECTION_METHODS="loess:hybrid:combat,huber:qc:feature_median,none:none:cordbat"
```

### 1. Drift method (1st field)

| Value | Description | Parameters |
|---|---|---|
| `none` | No within-batch drift correction. | — |
| `loess` | LOESS drift correction. | `LOESS_QC_SPAN`, `LOESS_SAMPLE_SPAN`, `LOESS_QC_CV_SPANS` |
| `huber` | Huber robust regression (`MASS::rlm`) — a single rigid linear trend instead of a locally flexible curve; more stable than LOESS at small QC counts but can't track curved drift. | `HUBER_QC_K`, `HUBER_SAMPLE_K`, `HUBER_QC_CV_KS` |
| `spline` | Cubic smoothing spline (`stats::smooth.spline`), fixed `spar` — the same fitting idea `notame_spline`/pmp's QCRSC use, but as a fixed-grid candidate rather than an atomic self-tuning method. More flexible than Huber's rigid line, smoother/more globally continuous than LOESS's local fit; unlike LOESS or Huber, plain `smooth.spline` has no robust/outlier-resistant mode. | `SPLINE_QC_SPAR`, `SPLINE_SAMPLE_SPAR`, `SPLINE_QC_CV_SPARS` |
| `auto` | Picks a drift curve per batch from several LOESS spans, Huber `k` values and smoothing-spline `spar` values, plus `flat` (no correction). **Which family** (loess/huber/spline) is decided once per tier by rank across batches, so each batch gets one vote whatever its noise level or feature count; **which parameter**, and whether to correct at all, is decided per batch from that batch's own data. QC tier: leave-one-out CV on the batch's QC, scored as mean absolute log2 error. Samples tier (too few QC): candidates are fit on the batch's samples with the same settings as the fixed samples fit (robust LOESS, at least `DRIFT_SAMPLE_MIN_OBS` points per feature) and scored by the spread (log2 SD) of the batch's ltQC after correction. Spread, not prediction error, because ltQC is a different material and never sits at the samples' level; works with 2 ltQC per batch. In both tiers a candidate that can't fit a feature is scored as `flat` there (that is what applying it does), so all candidates are compared on the same features (median across features), and a candidate must beat `flat` by `AUTO_MIN_IMPROVEMENT` to be applied. Scores per batch and candidate are saved to `auto_drift_selection.csv`. | `AUTO_LOESS_SPANS`, `AUTO_HUBER_KS`, `AUTO_SPLINE_SPARS`, `AUTO_SAMPLE_LOESS_SPANS`, `AUTO_SAMPLE_HUBER_KS`, `AUTO_SAMPLE_SPLINE_SPARS`, `AUTO_MIN_QC_PER_BATCH`, `AUTO_MIN_LTQC_VALIDATE`, `AUTO_MIN_CV_OBS`, `AUTO_MIN_IMPROVEMENT`, `DRIFT_SAMPLE_MIN_OBS`, `DRIFT_MIN_QC_NONLINEAR` |
| `notame_spline` | notame's own per-feature cubic smoothing spline (`notame::correct_drift()`), which auto-tunes its own smoothness per feature via cross-validation internally. Only supports `basis=qc`, with the same QC-support rule; a batch with fewer than `DRIFT_MIN_QC_NONLINEAR` QC gets a QC-based Huber fit instead. Samples outside the QC range get the correction factor of the nearest QC instead of notame's extrapolated spline. | — |

All of `loess`/`huber`/`spline` work the same way per feature and batch: fit a curve (injection order → log2 abundance) through the training samples, then divide every sample by predicted / median(training values). Curves are never extrapolated: samples injected before the first or after the last training point (typically samples after the last QC) get the correction at the nearest end of the fitted curve. The same rule applies to every fit, including `notame_spline` and the `auto` candidates, and the log reports how many samples per batch were held this way.

**QC support.** A batch gets a QC-based fit only if it has at least `DRIFT_MIN_QC_PER_BATCH` QC samples (`AUTO_MIN_QC_PER_BATCH` for `auto`) **and** its QC coverage is at least `DRIFT_MIN_QC_COVERAGE`. Coverage is the share of the batch's samples and ltQC injected between its first and last QC. A batch whose QCs stop early (e.g. coverage 0.5) is treated like one with too few QCs: `basis=qc` leaves it uncorrected, `basis=hybrid` and `auto` use the samples-based fit validated against ltQC. The log shows QC count and coverage per batch. A batch with QC support but fewer than `DRIFT_MIN_QC_NONLINEAR` QC (default 8) gets a linear Huber fit on its QC instead of LOESS or a spline; the log says so per batch.

### 2. Basis (2nd field)

Which data the drift method is fit against. Must be `none` if and only if drift method is `none`.

| Value | Description |
|---|---|
| `qc` | Fit only on QC samples, only for batches with QC support (enough QC and coverage, see above). Other batches are left uncorrected — no fallback. |
| `samples` | Fit only on biological samples, for every batch, regardless of QC availability. The samples-based fit uses a robust family (LOESS: `family="symmetric"`) and a wider span/looser `k` by default to guard against fitting individual-sample noise as drift. |
| `hybrid` | QC-based if the batch has QC support (enough QC and coverage, see above); otherwise a samples-based trial, kept only if it measurably improves the ltQC/Sample D-ratio (`MAD(ltQC)/MAD(Sample)`, lower is better — see `DRIFT_MIN_LTQC_VALIDATE`) versus leaving it uncorrected — a genuine held-out check, since ltQC is never used to fit the trial; otherwise left uncorrected. QC-based fitting is preferred whenever there's enough QC to support it, since it doesn't risk removing real biological signal along with drift the way fitting on samples can. `DRIFT_HYBRID_VALIDATE=FALSE` skips the ltQC check and always keeps the samples-based trial. Because ltQC decides keep-vs-discard here, such recipes are flagged `ltqc_used_in_selection` in the comparison (see [Method comparison](#method-comparison)). |

### 3. Batch method (3rd field)

| Value | Description | Parameters |
|---|---|---|
| `none` | No between-batch step. | — |
| `combat` | ComBat (`sva::ComBat`) via [HarmonizR](https://bioconductor.org/packages/HarmonizR/), on log2 data with missing values left missing: features are grouped by which batches have enough values and ComBat runs on each group, so no placeholders enter the fit. Values in a batch with fewer than 2 values for that feature (1 with `COMBAT_MEAN_ONLY=TRUE`) are left out and imputed afterwards. | `COMBAT_MEAN_ONLY`, `COMBAT_PAR_PRIOR` |
| `sva` | Surrogate Variable Analysis (`sva` package): known `Batch` plus `SVA_N_SV` latent surrogate variables (structure not already explained by `Batch`) are regressed out together via `limma::removeBatchEffect()`. Needs no QC or replicate anchor, only known batch labels — more flexible than ComBat's per-batch mean/variance shift, at the cost of being less directly interpretable. | `SVA_N_SV` |
| `limma` | `limma::removeBatchEffect()` via HarmonizR, missing values handled as for `combat` (≥ 2 values per batch). Appropriate when QC data is partially compromised. | — |
| `feature_median` | Per-feature median ratio normalisation. Scales each batch so its biological sample median per feature matches the grand median. More flexible than global scaling but noisier for sparse features. QC-independent. | — |
| `global_median` | Global median ratio normalisation. Computes one scaling factor per batch from the median of all biological sample intensities and applies it uniformly to all features. Assumes a constant multiplicative offset per batch. QC-independent. | — |
| `ruv_s` | notame's RUV-S, using pooled QC samples as replicate sets (all sQC as one set; with `QC_REFERENCE=ltQC`, the ltQC as one set and each batch's sQC as its own). QC-anchored. Described in the original notame [paper](https://www.mdpi.com/2218-1989/10/4/135). | `RUV_K` |
| `cordbat` | CordBat — Gaussian Graphical Model built from correlated feature communities to learn per-feature scale and offset parameters. Requires a reference batch (auto-selected by default, from QC quality where available). Accepts drift-corrected input (e.g. `loess:samples:cordbat`) or raw input (`none:none:cordbat`). | `CORDBAT_REF_BATCH` |
| `batchcorr` | Cluster-based spline drift correction + between-batch normalisation from the [batchCorr](https://link.springer.com/article/10.1007/s11306-016-1124-4) package (Brunius et al.) — couples drift and batch correction internally, so **requires `drift=none`**. Needs usable QC in every batch: the run fails with a clear message if a batch's drift step fails (instead of dropping that batch's samples). | — |
| `waveica` | WaveICA 2.0 — wavelet-based correction for both drift and batch effects, QC-independent ([Deng et al. 2021](https://link.springer.com/article/10.1007/s11306-021-01839-7)). Uses injection order as a proxy for batch structure rather than batch labels directly. Couples drift and batch correction internally, so **requires `drift=none`**. `WAVEICA_ALPHA`/`WAVEICA_CUTOFF`/`WAVEICA_K` each accept a comma-separated list; more than one candidate overall triggers a search over the full cross-product, evaluated against the `QC_REFERENCE` group's D-ratio vs. Sample (primary — selects the winner among candidates that pass a `dist_ratio` guard, see below), with PERMANOVA R²(Batch) printed alongside every candidate as an independent, informational cross-check. Candidates run in parallel via this pipeline's existing `foreach`/`N_CORES` setup, with `mc.cores` pinned to 1 inside each worker to avoid nested-parallelism oversubscription against WaveICA2.0's own internal `parallel::mclapply()` call. `WAVEICA_WF` is not searched. | `WAVEICA_ALPHA`, `WAVEICA_CUTOFF`, `WAVEICA_K`, `WAVEICA_WF` |
| `waveica_v1` | Original WaveICA (Deng et al.) — wavelet+ICA correction using real batch labels directly, rather than the injection-order proxy WaveICA2.0 uses. May be preferable when batch labels are known and reliable. Defaults are the package's own, not tuned for this pipeline. **Unlike every other method on this list, `waveica_v1` has no drift-correction mechanism of its own at all** — it never sees injection order, and its component-removal test (a one-way ANOVA on per-batch means) is structurally blind to a trend within a batch. So it does **not** require `drift=none`: pair it with a real drift step for data with within-batch drift (e.g. `loess:hybrid:waveica_v1`), or use `none:none:waveica_v1` for batch-only correction on data that's already drift-free. `WAVEICA_V1_ALPHA`/`WAVEICA_V1_T`/`WAVEICA_V1_K` each accept a comma-separated list, with the same fixed-if-single / searched-if-multiple convention and D-ratio-as-primary-selection design as `waveica` above (scored on the `QC_REFERENCE` group). `WAVEICA_V1_T2` and `WAVEICA_V1_WF` are not searched. Unlike WaveICA2.0, WaveICA (v1) has no internal parallelism of its own, so candidates don't need an `mc.cores` pin. | `WAVEICA_V1_WF`, `WAVEICA_V1_K`, `WAVEICA_V1_T`, `WAVEICA_V1_T2`, `WAVEICA_V1_ALPHA` |
| `pmp_qcrsc` | QC-RSC (Quality Control-Robust Spline Correction) from the [pmp](https://bioconductor.org/packages/pmp/) package. Fits a smoothing spline through QC samples within each batch to correct signal drift and align batches in one step. Batches with fewer than `DRIFT_MIN_QC_NONLINEAR` QC samples (default 8; at least `DRIFT_MIN_QC_PER_BATCH` and 4) are left uncorrected. Couples drift and batch correction internally, so **requires `drift=none`**. Those batches are restored to their raw values, so they get neither drift nor between-batch correction. | — |
| `serrf` | SERRF (Systematic Error Removal using Random Forest). Per-feature random forest models trained on QC samples to correct systematic error. Adapted from [Fan et al., Analytical Chemistry 2019](https://doi.org/10.1021/acs.analchem.8b05592). Couples drift and batch correction internally, so **requires `drift=none`**. Needs at least 2 QC in every batch; otherwise the run fails with a clear message. | `SERRF_NUM` |

### Examples

| Recipe | Equivalent to (pre-refactor naming, for reference) |
|---|---|
| `none:none:none` | Imputation only, no correction |
| `notame_spline:qc:ruv_s` | the original `notame` method |
| `loess:qc:combat` | `loess_combat` |
| `loess:hybrid:combat` | `loess_samples_combat` |
| `huber:qc:combat` | `huber_combat` |
| `huber:hybrid:combat` | `huber_samples_combat` |
| `loess:hybrid:sva` | `loess_samples_sva` |
| `huber:hybrid:sva` | `huber_samples_sva` |
| `auto:hybrid:combat` | `auto_combat` |
| `loess:qc:limma` | `loess_limma` |
| `loess:hybrid:limma` | `loess_samples_limma` |
| `loess:qc:feature_median` | `loess_feature_median` |
| `loess:qc:global_median` | `loess_global_median` |
| `none:none:cordbat` | `cordbat_only` |
| `loess:samples:cordbat` | `loess_cordbat` |
| `none:none:waveica` | `waveica` |
| `none:none:waveica_v1` | `waveica_v1` |
| `none:none:combat` | `combat_only` |
| `none:none:pmp_qcrsc` | `pmp_qcrsc` |
| `none:none:batchcorr` | `batchcorr` |
| `none:none:serrf` | `serrf` |
| `huber:qc:feature_median` | *(new — no pre-refactor equivalent)* |

Note: `loess:qc:*`/`huber:qc:*` add a batch-level minimum-QC gate (`DRIFT_MIN_QC_PER_BATCH`) that the old `loess_combat`/`huber_combat`/`loess_limma`/`loess_feature_median`/`loess_global_median` didn't have (they only checked per-feature QC counts) — batches below the threshold are now left uncorrected instead of partially corrected feature-by-feature. `pmp_qcrsc_scale`/`pmp_qcrsc_feature_scale` (the median-scaling fallback variants for low-QC batches) have been removed; use plain `pmp_qcrsc` instead.

## Method comparison

Every recipe gets a one-row QC summary, and all of them are collected (best first) in `method_comparison.csv` and in `report.html`. The main columns:

| Column | Meaning (direction) |
|---|---|
| `ltqc_median_RSD_r`, `ltqc_median_D_ratio`, `ltqc_dist_ratio` | Spread of long-term QC samples (alone, relative to biological samples per feature, and in PCA space). Lower is better. All PCA-based checks in the pipeline (`ltqc_dist_ratio`, the WaveICA `dist_ratio` guard, the QC outlier check) use log2 intensities scaled to unit variance per feature, on the imputed matrix |
| `median_RSD_r`, `median_D_ratio_r` | The same for pooled QC. Several methods fit on QC, so these are partly circular |
| `within_batch_dist_r` | Spearman correlation between corrected and raw within-batch sample-to-sample distances (log2 values, cells observed in the raw data only). How much biological structure within a batch is preserved. Higher is better |
| `remaining_batch_r2`, `remaining_drift_r`, `sample_remaining_drift_r` | Remaining batch effect (R² of batch) and remaining drift (|correlation| with injection order, in QC and in samples). Lower is better |
| `qc_permanova_*`, `ltqc_permanova_*` | Whether QC / ltQC still cluster by batch (PERMANOVA R², p; PERMDISP p). Batches with only one QC / ltQC are left out of the test |
| `composite_score` | Geometric mean of (1 − `ltqc_permanova_r2`), (1 − `sample_remaining_drift_r`) and `within_batch_dist_r`. Used for the ranking. Higher is better |
| `ltqc_used_in_selection` | `TRUE` if the recipe used ltQC to choose something: ComBat with `COMBAT_MEAN_ONLY`/`COMBAT_PAR_PRIOR=auto`, `basis=hybrid` validation of a samples fit, `drift=auto`'s samples tier, or a WaveICA search evaluated on ltQC. ltQC is never used to *fit* a correction, but when it's used to *select* one, that recipe's ltQC metrics (and `composite_score`) are optimistic compared with recipes that never looked at ltQC. Compare such rows with that in mind |
| `n_values_floored`, `n_values_reverted` | Values floored because a method produced non-positive output; features ComBat could not correct and reverted |

The `uncorrected` row is the data before correction **without** RF imputation, so it is not a like-for-like baseline. Include `none:none:none` in `CORRECTION_METHODS` (it is in the default) for an imputed-but-uncorrected reference.

## Reproducibility

Several steps are random (RF imputation, SERRF, CordBat's subsampling, ICA, PERMANOVA permutations). `SEED` (default `42`) seeds them all, including parallel workers, so the same input, settings and seed give the same results. The seed is reset before each correction recipe, so a recipe's result doesn't depend on which other recipes ran. `run_parameters.txt` and each workbook's `Settings` sheet record every setting's resolved value, the seed, and the pipeline commit (`GIT_COMMIT` build arg in Docker; read from git otherwise).

## Methods text

A paragraph to adapt for a paper, for a `<drift>:<basis>:combat` recipe (the `Settings` sheet of `results_full.xlsx` has the values and package versions):

> Features were [filtered as described]; values filled in by XCMS gap filling were treated as measured. Within-batch drift was corrected with [method] on pooled QC samples. Between-batch effects were removed on log2-transformed data with ComBat (Johnson et al. 2007; sva package; parametric empirical Bayes adjustment of location and scale), run through HarmonizR (Voß et al. 2022) so that missing values were not imputed before correction. A feature had to have at least two values in every batch. Missing values were then imputed with random forest (missForest; Stekhoven & Bühlmann 2012) on the corrected data. Precision was assessed on [pooled QC / long-term reference QC] samples as robust RSD and D-ratio (Broadhurst et al. 2018), using measured values only.

- Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression data using empirical Bayes methods. *Biostatistics* 2007;8:118–127.
- Voß H, Schlumbohm S, Barwikowski P, et al. HarmonizR enables data harmonization across independent proteomic datasets with appropriate handling of missing values. *Nat Commun* 2022;13:3523.
- Stekhoven DJ, Bühlmann P. MissForest—non-parametric missing value imputation for mixed-type data. *Bioinformatics* 2012;28:112–118.
- Broadhurst D, Goodacre R, Reinke SN, et al. Guidelines and considerations for the use of system suitability and quality control samples in mass spectrometry assays applied in untargeted clinical metabolomic studies. *Metabolomics* 2018;14:72.

For `limma`, replace the ComBat sentence with `limma::removeBatchEffect` (Ritchie et al. 2015, *Nucleic Acids Res* 43:e47) run through HarmonizR.

## Normalisation

PQN (Probabilistic Quotient Normalisation) can be applied after drift/batch correction by setting `NORMALIZATION=pqn`. It scales each sample by the median ratio of its intensities to a reference spectrum. The reference is the median spectrum of pooled QC samples when QC samples are present, or the median of all biological samples otherwise.

PQN corrects for differences in overall sample concentration or dilution, and is applied independently within each correction method branch.

## Output structure

```
output/
  {COLUMN}_{POLARITY}/              e.g. RP_POS, HILIC_NEG
    sample_metadata.csv
    method_comparison.csv           # cross-method QC comparison, best-first
    raw_reference.csv
    report.html                     # single-page run summary — start here
    pre_correction/
      QC_plots/
    {method}/
      results_full.xlsx                       # all features, unclustered
      results_clustered.xlsx                  # one representative per cluster
      results_full_rsdXX.xlsx                 # above, with study-wide QC RSD < XX% and D-ratio < D_RATIO_THRESHOLD (ltQC if QC_REFERENCE=ltQC)
      results_clustered_rsdXX.xlsx
      results_full_batchrsdXX.xlsx            # above, with per-batch QC RSD < XX% in >= 50% of batches and D-ratio < D_RATIO_THRESHOLD (per batch if QC_REFERENCE=ltQC)
      results_clustered_batchrsdXX.xlsx
      batch_summary_post_correction.csv
      QC_plots/
intermediates/
  {COLUMN}_{POLARITY}/
    notame_rev.xlsx                 # notame-formatted intermediate
    conversion_annotations.rds      # cached conversion result (mode + annotations); reused while
                                    # the input files' contents, sample-type rules and converter
                                    # code are unchanged (FORCE_RECONVERT=TRUE to bypass)
    prefilter_log.csv               # feature counts after each filter step
    batch_summary.csv               # pre-correction per-batch missingness/QC-RSD
    batch_qc.csv                    # batch rules: metrics, flag reason, removed (always written)
    batch_detection_filter.csv      # per-batch attribution of the per-batch presence/detection filters (only if they removed features)
    run_log.csv                     # per-method success/failure, timing, feature count
    run_parameters.txt              # every setting's resolved value, seed, pipeline commit
```

`report.html` is a self-contained, single-page summary of the run — run
parameters, pre-filtering counts, batch quality, the run log, the
cross-method comparison, and the QC plots (pre- and post-correction) — open
it in a browser as a starting point before digging into individual
workbooks.

The `XX` in output filenames reflects `RSD_THRESHOLD` (e.g. `_rsd30` at default, `_rsd40` if `RSD_THRESHOLD=0.40`).

Each `results*.xlsx` workbook contains:

| Sheet | Contents |
|---|---|
| `Peak_table` | Feature abundance matrix (rows = features, columns = samples) |
| `Feature_metadata` | mz, rt, adduct, QC metrics (RSD, D_ratio), and a curated subset of the source pipeline's annotations (metabolite name, fill %, S/N — MSDIAL input only, blank for XCMS input) merged by feature |
| `Cluster_info` | Cluster ID, member features, cluster size, and MPA — only present in `results_clustered*.xlsx` workbooks |
| `Settings` | All run parameters (resolved values), seed, pipeline commit, correction method, feature-set filter applied, and versions of all loaded packages |

## Feature filtering

Applied before correction, in order:

1. Blank filter — removes features where sample signal ≤ `BLANK_RATIO` × blank signal (SolvBlank samples only; disabled by default)
2. Low-intensity filter — removes features whose p80 intensity is below `LOW_INT_FILTER_FRAC` × mean p80 across all features (or below `LOW_INT_FILTER` if set; off by default)
3. QC/ltQC sample quality check — removes individual QC or ltQC samples with feature detection rate below `MIN_QC_SAMPLE_DETECTION` (e.g. empty injections, failed runs)
4. Biological sample quality check — removes biological samples with feature detection rate below `MIN_SAMPLE_DETECTION` (failed injections; not an outlier test)
5. QC/ltQC multivariate outlier check — removes individual QC or ltQC samples that are PCA-space distance outliers relative to their own batch's other samples of the same group (`QC_OUTLIER_MAD_K`; disabled by setting to `0`). Catches a sample that detects fine but has an anomalous intensity profile (contamination, carryover, a degrading/recovering column)
6. Batch rules — flags a whole batch if its median missingness per biological sample is more than `BATCH_MISSING_MAD_K` MADs above the median across batches, if it lost more than `MAX_BATCH_REMOVED_FRAC` of its injections (in steps 3–5, or before import: `exclude_for_downstream`, `IN_SAMPLE_QC`, or missing from the feature table; off by default), or if fewer than `MIN_BATCH_SAMPLES` biological samples are left. Flagged batches are removed unless `BATCH_QC_REMOVE=FALSE`. This runs before the detection-based feature filters, so a bad batch is gone before it can remove features
7. QC detection — removes features not detected in ≥ `QC_DETECTION_LIMIT` of QC samples (in steps 7–12, gap-filled values count as detected)
8. Sample detection — removes features not detected in ≥ `SAMPLE_DETECTION_LIMIT` of biological samples
9. Zero variance — removes features with no variation across samples
10. Per-batch presence — removes features with fewer than `MIN_BATCH_DETECTION` non-missing values (detected or gap-filled) in any batch
11. Per-batch detection (fraction) — removes features detected in less than `MIN_BATCH_DETECTION_FRAC` of a batch's samples, in more than (1 − `MIN_BATCH_PASS_FRAC`) of batches (disabled by default)
12. QC-RSD filter — removes features whose QC robust RSD (MAD/median) exceeds `QC_RSD_FILTER` in ≥ 50% of the batches where it can be evaluated (disabled by default)

Sample removals are listed per batch in `batch_summary.csv`; feature counts after each step are in `prefilter_log.csv`.

The defaults follow Broadhurst et al. 2018 (*Metabolomics* 14:72) where it gives a number: QC detection rate > 70% (step 7), QC RSD < 20–30% and D-ratio < 50%, the last two measured after correction (the `_rsdXX` / `_batchrsdXX` outputs). All QC metrics (sQC and ltQC) use only values present before imputation (XCMS gap-filled values count as present); imputed values never enter an RSD or D-ratio. Per batch, a feature needs ≥ 2 and ≥ 50% of that batch's QC values present, otherwise that batch doesn't count for it. The guideline has no rule for detection in study samples or per batch. Steps 8 and 10 are kept as mild floors (step 10 so ComBat and limma can estimate every batch), and step 11 is off by default.

The batch rules (step 6) always write `intermediates/batch_qc.csv`, even when nothing is flagged: per batch `n_injections`, `n_samples`, `n_removed`, `removed_frac`, `median_missing_pct`, `missing_mads_above`, `flag_reason` and `removed`. The log prints the across-batch median and MAD. Start with `BATCH_QC_REMOVE=FALSE` to see where each batch lands before removing anything. `batch_summary.csv` repeats the result as `batch_flag` and `batch_removed`; a removed batch keeps its row there with zero counts.

If detection differs a lot between batches, `scripts/check_batch_detection.R` (XCMS input) shows whether a low-detection batch has really lost signal or whether peak picking missed peaks that gap-filling recovered. Per batch it compares gap-filled and detected intensities with each feature's typical detected intensity across the study, and writes `batch_detection_check.csv`. Set the paths at the top of the script and `source()` it.

To check whether batch correction over- or under-shifts batches where a feature was mostly missing (complete-matrix methods see placeholders at half the batch's minimum; `combat` and `limma` see only measured values), `scripts/check_ltqc_alignment.R` reads a finished run (each method's `results_full.xlsx` and `intermediates/<MODE>/notame_rev.xlsx`). The ltQC is the same material in every batch, so per feature and batch it compares the corrected ltQC level with the feature's level in the batches where it was well measured, grouped by how much of the batch's sample data was missing. It counts only ltQC values measured before imputation, prints the result per method and per batch, and writes `ltqc_alignment_check.csv`. Set the path to `notame_rev.xlsx` and to each `results_full.xlsx` at the top (they can be in different folders) and `source()` it.

To find a batch that removes many features in steps 10–11, each step logs a per-batch table and writes it to `intermediates/batch_detection_filter.csv`. Over the features that step removed:

- `failed`: features that missed the bar in this batch. A feature failing in several batches counts in each.
- `failed_alone`: features that missed the bar in this batch and in no other. Features removed = sum of `failed_alone` + features failing in 2 or more batches (both totals are in the log).
- `n_injections` (Samples, QC and ltQC in that batch, which are what the filter counts), `median_sample_detection_pct`: few injections or low detection explain a high `failed`.
- `drop_order`, `features_regained`, `features_kept_after_drop`: up to 10 batches to drop, in order, to keep the most features, with the running total. Batches that fail the same features together can show +0 until their partner is dropped. This is computed for this filter only, so treat it as a pointer to the batches driving the removal, not an exact count.

The log warns when a step removes more than half of the features. `batch_summary.csv` has the totals over both steps as `n_features_failed` and `n_features_failed_alone`. If a batch is the problem, tighten the batch rules or remove it by hand (for XCMS input, mark its samples `exclude_for_downstream`) instead of loosening the filters.

### Choosing QC_REFERENCE

Broadhurst et al. 2018 allow precision to be measured across "as many batches as there are pooled QCs from one source". If the sQC pool is prepared once for the whole study, it is that source: keep `QC_REFERENCE=QC`. In large studies the sQC pool is often prepared per batch (e.g. per week) while a long-term reference (ltQC) runs in every batch. Pools made from different samples differ in composition, so the spread of sQC across batches is partly biology, not only measurement error. Set `QC_REFERENCE=ltQC`: the study-wide RSD and D-ratio then come from the ltQC, and sQC is only compared within its own batch. Drift correction is unaffected: it fits within one batch, where the pool is the same. The feature detection filter (`QC_DETECTION_LIMIT`) keeps using sQC, since the pool, not the ltQC, represents the study samples. The ltQC metrics need ≥ 2 and ≥ 50% of the ltQC values present for a feature; features without that are left out of `_rsdXX`. The log reports how many features have an ltQC RSD. The results workbooks then include `ltQC_RSD_r`, `ltQC_D_ratio_r` and `D_ratio_r_<batch>` columns.

Batch correction methods that line batches up on sQC (`pmp_qcrsc`, `batchcorr`) do not fail with per-batch pools, but a pool made per batch is the average of that batch's samples. Aligning on it only makes batch means equal, the same assumption as `combat` or the median methods, and is based on fewer injections.

## Sample types

Sample types are inferred from filenames. The following are recognised:

| Type | Filename pattern | Role |
|---|---|---|
| `Sample` | (default) | Biological samples |
| `QC` | contains `sQC` | Pooled QC samples used for drift/batch correction |
| `ltQC` | contains `ltQC` | Long-term QC samples used as held-out validation only |
| `Blank` | contains `SolvBlank` | Solvent blanks used for blank filtering |
| `MatrixBlank` | contains `blank` (not SolvBlank) | Matrix blanks — excluded from processing |
| `Wash` | contains `MeOH` | Column wash injections — excluded from processing |
| `Cond` | contains `CondPlasma` | Conditioning injections — excluded from processing |
| `SST` | contains `SST` + digit | System suitability test injections — excluded |
| `MSe` | `MSe` in column/mode field | Data-independent MS² acquisitions — excluded |
| `MS2` | `MS2` in column/mode field | Targeted MS² acquisitions — excluded |

## Run order across batches

Drift correction works within each batch, but some steps (WaveICA2.0, plots) use one run order across the whole study. Batches are put in acquisition order: by each batch's earliest file date for MSDIAL input, then by natural batch-name order (`B2` before `B10`); XCMS input uses the sheet's `injection_order` as-is when it is unique across batches, and natural `batch_plate` order otherwise. Within a batch, samples follow their injection number. In MSDIAL input, if a sample name repeats within a batch (a re-injection), its injection number is appended to `Original_name` so output columns stay unique.

## Tests

Quick unit tests for the core helpers (filters, drift correction, run order, settings), runnable without the full package set:

```bash
Rscript tests/run_tests.R
```

`tests/smoke_test.sh` builds a small synthetic MSDIAL export and runs the whole pipeline on it inside the Docker image (needs a built image):

```bash
tests/smoke_test.sh your-image-name
```
