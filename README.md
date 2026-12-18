# notame-workflow-cmsi

Preprocessing pipeline for untargeted LC-MS metabolomics data. Converts a MSDIAL alignment export or an XCMS-based feature table + sample sheet to a standardised format, applies feature quality filters, and evaluates multiple drift and batch correction strategies in parallel.

Built around the [notame](https://github.com/antonvsdata/notame) R package.

## Overview

1. **Conversion** — reads one of two inputs, an MSDIAL alignment export or an XCMS feature table + sample sheet, and converts it to one standard (notame) format. Everything after this step is the same for both inputs, and so is the output — see [Input](#input).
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

`PROJECT_FOLDER`, `COLUMN`, and `POLARITY` are required, plus one input: either `IN_XLSX` (MSDIAL), or `IN_FEATURE_TABLE` + `IN_SAMPLE_SHEET` (XCMS) — see [Input](#input). All other parameters are optional with defaults.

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

### GUI

A Shiny app sets up a run, starts it and shows how far it has got. It has four tabs:

1. **Data**: the input type, the input files and the output folder (pick them with Browse, or type a path), column and polarity.
2. **Study design and recipes**: the six questions from [Choosing methods](#choosing-methods). The app suggests recipes for your answers and warns about recipes that don't fit your study. Without an ltQC, a box under the recipes scores them on held-out sQC.
3. **Settings**: only the settings that apply to your input and recipes, grouped by step, each showing its default. Advanced settings are hidden until you turn on *Show advanced settings*. Leave a field as it is to use the default.
4. **Save and run**: a table of your choices and the `config.yaml` they make, then *Save* or *Save and run*. The app writes `config.yaml` to the output folder, and the pipeline reads it; anything not in it uses the default. While the pipeline runs, a flowchart shows its steps (for each recipe: drift, batch, imputation, output), the current step and the end of the log. When it has finished, a link opens the report.

With Docker, give `gui` as the command. Run it in a terminal you keep open, for example a tmux session:

```bash
docker run --rm --init --name notame-gui --user $(id -u):$(id -g) \
  -p 127.0.0.1:3838:3838 \
  -v /path/to/data:/data \
  -v /path/to/output:/processed \
  your-image-name gui
```

Then open http://localhost:3838 on the same machine. Browse shows the mounted folders, `/data` and `/processed`. A run started from the app runs inside this container: Ctrl-C (or `docker stop notame-gui`) stops the app and any run it started, so wait until the run has finished. Closing the browser, or detaching from tmux, does not stop a run, and reopening the page shows it again. The app runs one pipeline at a time, and shows when a run has ended, also when it was killed without an error (for example out of memory).

`127.0.0.1` keeps the app off the network: it has no login, and anyone who can open it can write to the mounted folders and start runs. To use it from another computer, open an SSH tunnel (`ssh -L 3838:localhost:3838 you@server`) and open http://localhost:3838 there.

Without Docker, from the repository root (needs the `shiny`, `bslib` and `shinyFiles` packages; Browse then opens your home folder):

```bash
Rscript --vanilla -e 'shiny::runApp("app", launch.browser = TRUE)'
```

`sample_type_rules` is not in the app; add it to the config by hand. The app reads its settings list from `R/settings.R` and the defaults from `notame-workflow.r`.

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
shared config file. The input paths, `PROJECT_FOLDER`, `COLUMN`, and
`POLARITY` can all come from the config file too — a config file alone is
enough to run the pipeline.

See [`config.example.yaml`](config.example.yaml) for a full worked example.

```yaml
IN_XLSX: /data/msdial_export.xlsx
PROJECT_FOLDER: /processed
COLUMN: RP
POLARITY: POS
CORRECTION_METHODS: none:none:pmp_qcrsc,notame_spline:qc:ruv_s
QC_DETECTION_LIMIT: 0.70
```

## Input

The pipeline takes one of two inputs. Set the variables of one of them
(env var or config file); setting both is an error.

| | MSDIAL | XCMS |
|---|---|---|
| Files | `IN_XLSX`: alignment export (.xlsx); optional `IN_SAMPLE_LIST` | `IN_FEATURE_TABLE` (.csv) + `IN_SAMPLE_SHEET` (.xlsx); optional `IN_DETECTED_TABLE`, `IN_SAMPLE_QC` |
| Batch, injection order, sample name | `IN_SAMPLE_LIST`, else the sample file names, else MSDIAL's File type / Injection order / Batch ID rows (see [MSDIAL export](#msdial-export)) | sample sheet |
| Sample type | the list's `type`, else file-name keywords (`sample_type_rules`), else MSDIAL's File type | sheet's `sample_type` |
| Run order across batches | the list's or MSDIAL's `injection_order` (as for XCMS); from file names: batch acquisition date, then batch name | sheet's `injection_order` |
| Detected vs gap-filled values | not available: every value counts as detected | `IN_DETECTED_TABLE` |
| Samples left out before import | `IN_SAMPLE_LIST` rows with no column in the export | `exclude_for_downstream`, the `IN_SAMPLE_QC` rule, no column in the feature table |
| `Metabolite_name`, `Adduct_type`, `SN_average` | from the export | empty |
| Annotation evidence (`MSMS_matched`, `Total_score`, ...) | from the export | empty |
| `Fill_pct` | the export's `Fill %` | from `npeaks` |

Drift correction works within each batch; the plots use one run order across the whole study, built as in the table.

Each input has its own converter (`R/msdial_to_notame.R`,
`R/xcms_to_notame.R`). Both write the same notame-format file and return the
same result (the input contract at the top of `R/notame_format.R`), so
everything after conversion is shared: the output has the same files, sheets
and columns for both inputs, and the same numbers for the same data.
`tests/smoke_test.sh` checks this by running one synthetic dataset through
both inputs and comparing the outputs.

One difference matters for the data: without a detection table (MSDIAL), the
failed-injection floors (`MIN_QC_SAMPLE_DETECTION`, `MIN_SAMPLE_DETECTION`)
count every non-zero value as detected. If gap filling is on in MSDIAL, an
empty injection then looks fully detected and the floors can't catch it; the
QC outlier check and the batch rules still apply.

### MSDIAL export

```bash
docker run --rm \
  -v /path/to/data:/data \
  -v /path/to/output:/processed \
  -e IN_XLSX=/data/msdial_export.xlsx \
  -e PROJECT_FOLDER=/processed \
  -e COLUMN=RP \
  -e POLARITY=POS \
  your-image-name
```

**`IN_XLSX`** is an MSDIAL alignment export (.xlsx). The header row is the one
starting with `Alignment ID`; `Average Rt(min)` and `Average Mz` are required,
and `Metabolite name`, `Adduct type`, `Fill %` and `S/N average` are carried
into the output when present. So is the evidence behind each annotation, as
the export gives it (the log lists the columns it didn't find):

| Output column | MSDIAL column |
|---|---|
| `Formula`, `Ontology`, `InChIKey`, `SMILES` | `Formula`, `Ontology`, `INCHIKEY`, `SMILES` |
| `MSMS_assigned` | `MS/MS assigned`: the feature has an MS/MS spectrum |
| `MSMS_matched`, `RT_matched` | `MS/MS matched`, `RT matched`: the annotation's spectrum and RT match the library entry |
| `Total_score` | `Total score` |
| `Dot_product`, `Reverse_dot_product` | `Weighted dot product` (MSDIAL 4: `Dot product`), `Reverse dot product` |
| `Matched_peaks_pct` | `Matched peaks percentage` (MSDIAL 4: `Fragment presence %`) |
| `Reference_Mz`, `Reference_RT` | `Reference m/z`, `Reference RT` of the library entry |
| `Manually_annotated` | `Manually modified for annotation` |

An annotation without `MSMS_matched` rests on m/z (and RT, if `RT_matched`)
alone. MSDIAL writes `null` for a score it never computed; that is empty here.

Which columns are samples, and their type, batch and injection order, come
from the first of these that applies:

1. **A sample list** (`IN_SAMPLE_LIST`, optional, .xlsx or .csv), one row per
   sample, with the columns `name` (the sample's column header in the export,
   i.e. its file name), `type`, `batch` and `injection_order`. `type` takes the
   same values as the XCMS sample sheet (`Sample`, `sQC`/`QC`, `ltQC`, `Blank`,
   `MatrixBlank`, `Wash`, `Cond`, `SST`, see
   [XCMS feature table and sample sheet](#xcms-feature-table-and-sample-sheet)),
   plus `Standard` (treated as `SST`); case doesn't matter, and any other
   value stops the run. The run order is built from `injection_order` as for
   the XCMS sheet: used as-is if it is unique across batches, otherwise
   batches go in name order. Columns of the export that aren't in the list
   are not used, and list rows with no column in the export (e.g. one list for
   POS and NEG) are skipped and recorded in `excluded_samples.csv`. The sample
   name in the output is `name` as given.
2. **The file names** in the column headers, if they follow the naming
   convention below (headers starting with a date, `YYYY-MM-DD_`).
3. **MSDIAL's own rows above the header**: `File type`, `Injection order` and
   `Batch ID`, as set in MSDIAL's file properties before export. Sample columns
   are those with an injection order; `File type` `QC` becomes `QC`, `Blank`
   becomes `Blank`, `Standard` becomes `SST`, `Sample` stays `Sample` (MSDIAL
   has no ltQC type: use a sample list for that). If no column has the type
   `QC`, the run stops, since the rows were then most likely left at MSDIAL's
   defaults.

If none applies, the run stops and asks for a sample list. The log says which
source was used. With 1 and 3, `COLUMN` and `POLARITY` come from the settings.

The file-name convention (2) is
`DATE_BATCH_COLUMN_POLARITY_SAMPLENAME_INJECTIONNUMBER` (e.g.
`2026-01-05_B1_RP_POS_sQC01_1`):

- **Batch**: the `BATCH` token as-is (no underscores).
- **Run order**: `INJECTIONNUMBER` within the batch; batches in order of their
  earliest `DATE`, then by name (`B2` before `B10`).
- **Sample type**: from keywords in `SAMPLENAME` (see
  [Sample types](#sample-types)); `MSe` or `MS2` in the `COLUMN` field marks an
  MS² acquisition, which is excluded.
- **Sample name** (`Original_name`, the column names of the peak table):
  `BATCH_SAMPLENAME`. A name repeated within a batch (a re-injection) gets its
  injection number appended (`_inj12`), so names stay unique.

**Sample-type override.** Labs using different naming conventions can set
`sample_type_rules` in the config file: an ordered list of `pattern`/`type`
pairs, tried top-to-bottom against the sample name (case-insensitive); the
first match wins, and anything unmatched is `Sample`. This list **replaces**
the built-in keywords entirely, rather than extending them. MSDIAL input only;
XCMS input takes the type from the sample sheet.

```yaml
sample_type_rules:
  - pattern: "PoolQC"
    type: QC
  - pattern: "LongTermQC"
    type: ltQC
  - pattern: "^Blank_"
    type: Blank
```

### XCMS feature table and sample sheet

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

The sample metadata comes from the sample sheet (no file-name parsing). The
two files are joined by **`sample_label`** — every abundance column in the
feature table must be headed by a value from the sample sheet's
`sample_label` column.

**`sample_label` must be unique** across the samples being processed (it's
the join key, and becomes `Original_name` in the output as-is). If your
naming convention reuses a plate-relative label per batch (e.g. `sQC01` in
every batch), include the batch in the label itself (e.g. `B10W22-sQC01`)
so it's unique — a duplicate is rejected with a clear error rather than
silently dropping the extra samples.

**`IN_FEATURE_TABLE`** (csv) must have: `feature`, `mzmed`, `rtmed`, plus one
abundance column per sample (headed by `sample_label`). `npeaks` is optional
(used for `Fill_pct`); other columns are ignored. `rtmed` is assumed to be in
**seconds** (XCMS's own convention) and is converted to minutes to match
notame's `Average_Rt_min`.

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
`MIN_BATCH_DETECTION`, `MIN_BATCH_DETECTION_FRAC`, `QC_ABOVE_SAMPLES_FILTER`) and are used in the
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

XCMS produces no metabolite annotations, so `Metabolite_name`, `Adduct_type`,
`SN_average` and the annotation evidence columns are empty in the output; `Fill_pct` is `npeaks` (the number of
samples where the feature was detected) as a percentage of the samples.

## Choosing methods

Six questions about your study decide which recipes fit. The GUI asks them on its design tab; the table at the end of this section says what to run.

### 1. How many batches?

With one batch there is nothing to line up between batches, so only drift correction matters. `combat`, `limma`, `ruv_s` and `waveica` act only between batches: with one batch they are skipped, and the recipe gives what its drift step alone gives (`auto:hybrid:combat` = `auto:hybrid:none`, `none:none:waveica` = `none:none:none`). The log says so at the start. `tiger`, `serrf`, `pmp_qcrsc` and `batchcorr` still correct drift. Use `QC_REFERENCE=QC` and go on to question 3.

### 2. Is the sQC the same in every batch?

| Your sQC (pooled QC) | Set |
|---|---|
| **One pool** for the whole study, in every batch | `QC_REFERENCE=QC` (default) |
| **A new pool for each batch** (e.g. per week), with an ltQC (the same material) in every batch | `QC_REFERENCE=ltQC` |

**Why a pool per batch needs its own setting.** Pools made from different samples differ in composition, so the spread of sQC across batches is partly biology. Broadhurst et al. 2018 measure precision across "as many batches as there are pooled QCs from one source". With `QC_REFERENCE=ltQC`:

- the study-wide RSD and D-ratio (and the `_rsdXX` files) come from the ltQC; sQC are compared only within their batch (`_batchrsdXX`);
- `ruv_s` uses the ltQC as the between-batch replicate set and each batch's sQC as its own set;
- `tiger`, `pmp_qcrsc` and `batchcorr` are not allowed (the run stops): they line the batches up on the sQC, which needs one sQC pool for the whole study;
- WaveICA searches score on the ltQC.

Drift correction works the same either way, since it fits within a batch, where the pool is the same. `QC_DETECTION_LIMIT` always uses the sQC, since the pool represents the study samples.

### 3. Is there an ltQC in every batch?

No correction is fitted on the ltQC, so they show fairly how well each recipe worked: the comparison takes its QC columns from them. The ltQC metrics need ≥ 2 and ≥ 50% of a feature's ltQC values present; the log reports how many features have one. Without ltQC, the comparison would score the recipes on the sQC they were fitted on, which flatters the methods that follow the sQC closely: set `QC_HOLDOUT_FOLDS=5` to score them on held-out sQC instead (see [Method comparison](#method-comparison)). Do the same if only some batches have ltQC: the ltQC metrics then leave the other batches out, while held-out sQC cover every batch with sQC. A new sQC pool for each batch needs an ltQC; batches without one have nothing that lines them up with the others for `ruv_s`.

### 4. Does every batch have enough sQC?

A batch gets a QC-based drift fit only if it has at least `DRIFT_MIN_QC_PER_BATCH` sQC (5), and at least `DRIFT_MIN_QC_COVERAGE` (80%) of its samples and ltQC are injected between its first and last sQC. Nonlinear QC fits need `DRIFT_MIN_QC_NONLINEAR` (8) sQC. The log shows the sQC count and coverage per batch. If some batches fall short, use `basis=hybrid`: it fits those batches on their samples instead, and keeps that fit only if the batch's ltQC improve. A batch with neither enough sQC nor ltQC stays uncorrected (`DRIFT_HYBRID_VALIDATE=FALSE` keeps the samples fit unchecked).

### 5. Are many values missing?

The drift step fits each feature on its measured values. Of the batch methods, `combat` and `limma` (through HarmonizR) and `pmp_qcrsc` also fit around the gaps. `ruv_s`, `waveica`, `serrf`, `tiger` and `batchcorr` need a complete matrix, so they first fill each gap with half the feature's smallest value in its batch (LoD/2), and those placeholders shape the fit; the gaps are put back and imputed afterwards either way. With many gaps, prefer the methods that fit around them, or raise `MIN_BATCH_DETECTION_FRAC` so that features with many gaps are filtered out first.

### 6. Were the samples randomised?

Most batch methods line batches up on the samples themselves: they make every batch's samples look alike. That is right when each batch holds a random mix of the study. When batches differ in biology (one site, time point or group per batch), it removes that biology too. Then use a method that lines batches up on the QC, which are the same material in every batch. The same goes for run order within a batch: `basis=samples` takes any trend in the samples for drift.

| Method | Lines batches up on | One sQC pool | A pool per batch | Too few sQC in some batches | Many gaps |
|---|---|---|---|---|---|
| **Drift step** (within each batch) | | | | | |
| `loess`, `huber`, `spline`, `auto` with `basis=qc`; `notame_spline` | — (fit on the sQC) | ✓ | ✓ each batch on its own pool | Those batches stay uncorrected | ✓ |
| `loess`, `huber`, `spline`, `auto` with `basis=hybrid` | — (sQC; samples where QC are missing) | ✓ | ✓ | ✓ the samples fit is kept only if the batch's ltQC improve (needs ≥ 2 ltQC) | ✓ |
| `loess`, `huber`, `spline`, `auto` with `basis=samples` | — (fit on the samples) | Works, but ignores the QC | Works, but ignores the QC | For batches with no usable QC | ✓ |
| **Batch step** | | | | | |
| `ruv_s` | QC: all sQC (one pool), the ltQC (a pool per batch) | ✓ | ✓ | ⚠ a batch without replicates has nothing to anchor it | ⚠ LoD/2 |
| `pmp_qcrsc` | sQC | ✓ | ✗ the run stops | ⚠ batches below `DRIFT_MIN_QC_NONLINEAR` sQC stay raw, and so does a feature with fewer measured sQC than that in a batch | ✓ |
| `batchcorr` | sQC | ✓ | ✗ the run stops | ✗ the run stops if a batch's QC fit fails | ⚠ LoD/2 |
| `tiger` | sQC (one study-wide target) | ✓ `none:none:tiger` | ✗ the run stops | Batches without nonlinear QC support stay uncorrected | ⚠ LoD/2 |
| `combat`, `limma` | Samples (batch means; ComBat also the spread) | ✓ | ✓ | ✓ | ✓ |
| `waveica` | Samples (components linked to batch) | ✓ | ✓ | ✓ | ⚠ LoD/2 |
| `serrf` | Samples (batch medians); drift from the sQC | ✓ | ✓ | ✗ needs ≥ 2 sQC in every batch, else the run stops | ⚠ LoD/2 |

### What to run

Put these in `CORRECTION_METHODS`, always with `none:none:none` as the uncorrected reference, and compare them in `method_comparison.csv`. "Start with" is a sound default for that case, not a guaranteed winner.

| Your study | Start with | Also compare | Don't use |
|---|---|---|---|
| One sQC pool, randomised | `auto:hybrid:combat` | `none:none:tiger`, `none:none:serrf`, `none:none:waveica` | — |
| One sQC pool, not randomised | `auto:hybrid:ruv_s` | `none:none:tiger`, `notame_spline:qc:ruv_s`, `none:none:pmp_qcrsc` | `combat`, `limma`, `waveica`, `serrf`, `basis=samples` |
| A pool per batch, randomised | `auto:hybrid:combat` | `auto:hybrid:ruv_s`, `none:none:waveica` | `tiger`, `pmp_qcrsc`, `batchcorr` (not allowed) |
| A pool per batch, not randomised | `auto:hybrid:ruv_s` | `notame_spline:qc:ruv_s` | The sample-based methods; `tiger`, `pmp_qcrsc`, `batchcorr` (not allowed) |
| Too few sQC in some batches | As above (those already use `basis=hybrid`) | — | `basis=qc`, `notame_spline` and `tiger` (those batches stay uncorrected); `serrf`, `batchcorr` (the run stops) |
| ltQC in some batches, or none | As above | — | Score the recipes on held-out sQC: `QC_HOLDOUT_FOLDS=5` |
| Many gaps | As above | `auto:hybrid:limma`, `none:none:pmp_qcrsc` (one sQC pool) | Weigh `ruv_s`, `waveica`, `serrf`, `tiger`, `batchcorr` with care (LoD/2 placeholders) |
| One batch | `auto:hybrid:none` | `none:none:tiger`, `none:none:serrf`, `notame_spline:qc:none` | `combat`, `limma`, `ruv_s`, `waveica` (skipped: nothing to do) |

If batches differ in biology **and** a batch has no usable QC, no method can tell its batch effect from its biology; consider leaving that batch out. The default, `none:none:none,notame_spline:qc:ruv_s`, is the original notame method: QC-anchored, for one sQC pool.

**Reading the comparison.** A low `structure_kept` means a method changed the samples' structure within batches, which is a sign it removed biology. `tiger` and `serrf` learn from the sQC with random forests: they suit regular datasets with plenty of sQC per batch and few gaps.

## Key parameters

| Variable | Default | Description |
|---|---|---|
| **Input and run** | | |
| `CONFIG_FILE` | — | Optional YAML file with defaults for any setting here; env vars win (see [Configuration file](#configuration-file)) |
| `IN_XLSX` | required\* | MSDIAL input: alignment export (.xlsx), see [MSDIAL export](#msdial-export). \*Set this, or `IN_FEATURE_TABLE` + `IN_SAMPLE_SHEET` |
| `IN_SAMPLE_LIST` | — | MSDIAL input: sample list (.xlsx or .csv) with `name`, `type`, `batch`, `injection_order`; overrides the file names, see [MSDIAL export](#msdial-export) |
| `IN_FEATURE_TABLE`, `IN_SAMPLE_SHEET` | required\* | XCMS input: feature table (.csv) and sample sheet (.xlsx), see [XCMS feature table and sample sheet](#xcms-feature-table-and-sample-sheet) |
| `IN_DETECTED_TABLE` | — | XCMS input: which values were detected peaks (`TRUE`) or gap-filled (`FALSE`). Used only by the failed-injection floors and the detection columns of the reports |
| `IN_SAMPLE_QC` | — | XCMS input: peak-picking QC report (.csv); turns on the injection-ratio exclusion rule |
| `QC_MIN_INJECTION_RATIO`, `SAMPLE_MIN_INJECTION_RATIO` | `0.35`, `0.2` | With `IN_SAMPLE_QC`: exclude a QC/ltQC, or a Sample, whose `injection_ratio` is below this |
| `PROJECT_FOLDER` | required | Root output folder |
| `COLUMN`, `POLARITY` | required | e.g. `RP`/`HILIC` and `POS`/`NEG`; output goes to `{COLUMN}_{POLARITY}` |
| `FORCE_RECONVERT` | `FALSE` | Re-run the conversion even if a cached result exists |
| `CORRECTION_METHODS` | `none:none:none,notame_spline:qc:ruv_s` | Comma-separated `drift:basis:batch` recipes, see [Choosing methods](#choosing-methods) and [Correction methods](#correction-methods) |
| `QC_REFERENCE` | `QC` | `QC`: one sQC pool for the whole study. `ltQC`: sQC pools made per batch, with the ltQC as the reference across batches. See [Choosing methods](#choosing-methods) |
| `QC_HOLDOUT_FOLDS` | `0` (off) | Held-out sQC check for data without ltQC: each recipe is refitted this many more times (e.g. 5), see [Method comparison](#method-comparison). `QC_REFERENCE=QC` only |
| **Sample and batch removal** | | |
| `MIN_QC_SAMPLE_DETECTION` | `0.20` | Remove a QC/ltQC with fewer than this fraction of features detected (empty or failed injection). Detected peaks only, with `IN_DETECTED_TABLE` |
| `MIN_SAMPLE_DETECTION` | `0.10` | The same floor for biological samples. Not an outlier test. `0` = off |
| `QC_OUTLIER_MAD_K` | `5` | Remove a QC/ltQC whose PCA distance (log2, scaled, top 5 PCs) from the median of its group in its batch is above median + K × MAD. Catches odd intensity profiles (contamination, carryover). `0` = off |
| `QC_OUTLIER_MIN_N` | `3` | Min samples of a group in a batch for that check. ltQC often come in 3s, so a higher value would skip them |
| `BATCH_MISSING_MAD_K` | `5` | Flag a batch whose median missingness per biological sample is more than K MADs above the median across batches (gap-filled values count as present). Lenient on purpose, since removing a batch loses all its samples; 2.5 (Leys et al. 2013) is stricter. Needs ≥ 5 batches. `0` = off |
| `MIN_BATCH_SAMPLES` | `10` | Flag a batch with fewer biological samples left. `0` = off |
| `BATCH_QC_REMOVE` | `TRUE` | `TRUE` removes flagged batches; `FALSE` only reports them |
| **Feature filters (before correction)** | | |
| `BLANK_RATIO` | off | Remove features with mean(Sample) ≤ ratio × mean(solvent blank), e.g. `1` |
| `LOW_INT_FILTER` | off | Remove features whose median sQC intensity (measured values only) is below this value. How often a feature is detected is left to the detection filters. A sensible value is the minimum peak height used in peak picking |
| `QC_DETECTION_LIMIT` | `0.70` | Min detection rate in sQC (Broadhurst et al. 2018: > 70%). Gap-filled values count as detected |
| `SAMPLE_DETECTION_LIMIT` | `0.20` | Min detection rate in biological samples |
| `MIN_BATCH_DETECTION` | `2` | Min values (detected or gap-filled) a feature needs in every batch, so ComBat and limma can estimate every batch. With fewer, HarmonizR leaves that batch out for the feature and its values are imputed afterwards. A technical floor, not a quality filter. `0` = off |
| `MIN_BATCH_DETECTION_FRAC` | `0` (off) | Min fraction of each batch's injections (QC included) a feature must be detected in. Mainly for the methods that fill gaps with LoD/2 placeholders before they fit (`ruv_s`, `waveica`, `serrf`, `tiger`, `batchcorr`) |
| `MIN_BATCH_PASS_FRAC` | `1.0` | Share of batches that must pass `MIN_BATCH_DETECTION_FRAC`. With many batches use e.g. `0.9` |
| `QC_ABOVE_SAMPLES_FILTER` | `TRUE` | Remove features whose sQC median is above every sample, in every batch: a pool can't be above all of its samples, so these are artefacts of the sQC (pooling, the vial in the autosampler, samples gap-filled at background). A batch without sQC is compared to the study-wide sQC median. Set `FALSE` if the sQC is not a pool of these samples, e.g. reference plasma |
| **Output filters (after correction)** | | |
| `RSD_THRESHOLD` | `0.30` | RSD cutoff for the `_rsdXX` (study-wide) and `_batchrsdXX` (per batch) outputs; the suffix follows the value. Broadhurst et al. 2018: < 20–30% |
| `D_RATIO_THRESHOLD` | `0.50` | Robust D-ratio cutoff (MAD(QC) / MAD(samples)), applied together with `RSD_THRESHOLD`. Broadhurst et al. 2018: < 50%. `0` = off |
| **Drift correction** | | |
| `DRIFT_MIN_QC_PER_BATCH` | `5` | Min sQC a batch needs for a QC-based fit (every drift method). Below it, `basis=qc` leaves the batch uncorrected and `basis=hybrid` tries a samples fit checked on the ltQC. Broadhurst et al. 2018: at least five pooled QCs per batch |
| `DRIFT_MIN_QC_NONLINEAR` | `8` | Min sQC for a nonlinear QC fit. Below it, `loess`, `spline`, `notame_spline` and `auto` use a linear Huber fit, and `tiger` and `pmp_qcrsc` leave the batch uncorrected. Broadhurst et al. 2018: at least eight for a nonlinear correction. `0` = off |
| `DRIFT_MIN_QC_COVERAGE` | `0.8` | Min share of a batch's samples and ltQC injected between its first and last sQC for a QC fit. `0` = count only |
| `DRIFT_MIN_LTQC_VALIDATE` | `2` | Min ltQC to check a samples-based fit (`basis=hybrid`, and `auto`'s samples tier). The fit is kept only if it improves the ltQC/Sample D-ratio; with fewer ltQC the batch stays uncorrected |
| `DRIFT_HYBRID_VALIDATE` | `TRUE` | `FALSE` skips that check, so the samples fit is always kept. Use deliberately |
| `DRIFT_SAMPLE_MIN_OBS` | `10` | Min sample values per feature for a samples-based fit |
| `LOESS_QC_SPAN`, `LOESS_SAMPLE_SPAN` | `0.75`, `0.9` | LOESS span for the QC and the samples fit. Higher = smoother |
| `HUBER_QC_K`, `HUBER_SAMPLE_K` | `1.345`, `1.345` | Huber constant (`MASS::rlm`) for the QC and the samples fit |
| `SPLINE_QC_SPAR`, `SPLINE_SAMPLE_SPAR` | `0.6`, `0.8` | Smoothing-spline `spar` for the QC and the samples fit; the samples value is higher because `smooth.spline` has no robust mode |
| `LOESS_QC_CV_SPANS`, `HUBER_QC_CV_KS`, `SPLINE_QC_CV_SPARS` | off | Candidate lists: choose the QC-fit value per feature by leave-one-out CV instead of the fixed value above |
| `AUTO_LOESS_SPANS`, `AUTO_HUBER_KS`, `AUTO_SPLINE_SPARS` | `0.5,0.75,0.9`, `1.0,1.345,2.0`, `0.4,0.6,0.8` | Candidates `drift=auto` tries in its QC tier |
| `AUTO_SAMPLE_LOESS_SPANS`, `AUTO_SAMPLE_HUBER_KS`, `AUTO_SAMPLE_SPLINE_SPARS` | `0.3,0.6,0.9`, `1.0,1.345,2.0`, `0.5,0.7,0.9` | Candidates `drift=auto` tries in its samples tier |
| `AUTO_MIN_CV_OBS` | `4` | Min sQC values per feature for `auto`'s QC tier |
| `AUTO_MIN_IMPROVEMENT` | `0.05` | How much better than no correction (`flat`) a candidate must score to be applied (`0.05` = 5%). `0` = plain best score |
| **Batch correction** | | |
| `COMBAT_MEAN_ONLY` | `FALSE` | `TRUE` adjusts only each batch's mean; `FALSE` (ComBat's default) also equalises the variance, which can flatten a PCA when batches really differ in spread. `auto` tries both and keeps the better ltQC/Sample D-ratio (then flagged `ltqc_used_in_selection`) |
| `COMBAT_PAR_PRIOR` | `TRUE` | Parametric (`TRUE`, ComBat's default) or non-parametric (`FALSE`; slower, more robust) empirical Bayes prior. `auto` as above |
| `RUV_K` | `3` | Factors of unwanted variation for `ruv_s` |
| `SERRF_NUM` | `5` | Correlated features used as predictors per feature in `serrf`; capped at half the smallest per-batch sQC count |
| `WAVEICA_ALPHA` | `0,0.5,1` | `waveica`: ICA trade-off, 0 = spatial, 1 = temporal. Not a significance level. A list = search |
| `WAVEICA_T` | `0.01,0.05,0.1` | `waveica`: a component with a batch p-value below this is removed. Higher = more aggressive. A list = search |
| `WAVEICA_K` | `auto,20` | `waveica`: number of components, a number or `auto` (2 × batches). A list = search |
| `WAVEICA_WF` | `haar` | `waveica`: wavelet family. Not searched |
| **After correction, and runtime** | | |
| `NORMALIZATION` | `none` | `pqn` after correction, see [Normalisation](#normalisation) |
| `SAVE_PRE_CORRECTION_PLOTS` | `TRUE` | QC plots of the data before correction (slow on large datasets) |
| `N_CORES` | available − 1 | Worker processes; respects container CPU limits (`docker run --cpus=N`) |
| `IMPUTE_NTREE` | `100` | Trees per forest in RF imputation, usually the slowest step; `50` about halves the time with a small loss of accuracy |
| `IMPUTE_MAXITER` | `10` | Max RF imputation iterations; missForest usually stops earlier. The log reports how long each imputation took |
| `SEED` | `42` | Seeds every random step, see [Reproducibility](#reproducibility) |

## Correction methods

Each `CORRECTION_METHODS` entry is a `drift:basis:batch` recipe, e.g. `loess:hybrid:combat`. Each recipe gets its own output folder (colons become dashes); the recipe string itself is used in the logs and in `method_comparison.csv`. Which recipes fit which study design: see [Choosing methods](#choosing-methods).

### 1. Drift method (1st field)

| Value | Description | Parameters |
|---|---|---|
| `none` | No drift correction. | — |
| `loess` | LOESS curve. | `LOESS_*` |
| `huber` | Robust straight line (`MASS::rlm`); more stable than LOESS with few QC, but can't follow curved drift. | `HUBER_*` |
| `spline` | Smoothing spline (`stats::smooth.spline`) with a fixed `spar`; smoother than LOESS, but no robust mode. | `SPLINE_*` |
| `auto` | Per batch, picks LOESS, Huber, spline or no correction (`flat`) and its parameter. The curve family is chosen once, by a vote across batches; the parameter, and whether to correct at all, per batch. QC tier: leave-one-out CV on the batch's sQC (mean absolute log2 error). Samples tier (no QC support): fit on the samples, scored by the spread of the batch's ltQC after correction. A candidate must beat `flat` by `AUTO_MIN_IMPROVEMENT`. Scores are saved to `auto_drift_selection.csv`. | `AUTO_*`, `DRIFT_*` |
| `notame_spline` | notame's spline (`notame::correct_drift()`), smoothness tuned per feature by CV. `basis=qc` only. | — |

`loess`, `huber` and `spline` fit injection order → log2 abundance per feature and batch, and divide each injection by predicted / median of the training values. Curves are never extrapolated: injections before the first or after the last training point get the correction at the nearest end (also for `notame_spline` and `auto`); the log counts them per batch.

### 2. Basis (2nd field)

What the drift method is fit on. `none` if and only if the drift method is `none`.

| Value | Description |
|---|---|
| `qc` | The sQC, in batches with QC support only; other batches stay uncorrected. |
| `samples` | The biological samples, in every batch. Uses a robust fit and a wider span by default so single samples aren't taken for drift, but can still remove real biology. |
| `hybrid` | The sQC where the batch has QC support; otherwise a samples fit, kept only if it improves the batch's ltQC/Sample D-ratio (the ltQC are never used to fit it); otherwise uncorrected. Because the ltQC decide, such recipes are flagged `ltqc_used_in_selection`. |

### 3. Batch method (3rd field)

Methods marked \* correct drift themselves and need `drift=none`.

| Value | Description | Parameters |
|---|---|---|
| `none` | No between-batch step. | — |
| `combat` | ComBat (`sva::ComBat`) via [HarmonizR](https://bioconductor.org/packages/HarmonizR/), on log2 data with missing values left missing: features are grouped by which batches have enough values, so no placeholders enter the fit. A batch with fewer than 2 values for a feature (1 with `COMBAT_MEAN_ONLY=TRUE`) is left out for it and imputed afterwards. | `COMBAT_*` |
| `limma` | `limma::removeBatchEffect()` via HarmonizR, missing values as for `combat`. | — |
| `ruv_s` | notame's RUV-S, with replicate sets from the QC (see [Choosing methods](#choosing-methods)). Described in the notame [paper](https://www.mdpi.com/2218-1989/10/4/135). | `RUV_K` |
| `waveica` | WaveICA (Deng et al. 2019): wavelet + ICA, using batch labels. Runs on log2 (back-transformed), so batch effects come off as fold changes and values stay positive. WaveICA itself adds each feature's mean back after removing components, which is right only if those components carried the whole mean (with none removed it doubles the level); the pipeline instead resets each feature's mean to its value before correction, as ComBat does. It decomposes each feature along the run order and removes the components tied to the batch labels, so within-batch drift that goes with the batch effect is removed too: on the synthetic test data, `none:none:waveica` removed most of a 1.6× within-batch drift, about as much as with a drift step first. Its authors use it without a separate drift step (`none:none:waveica`); `auto:hybrid:waveica` is worth comparing when drift is strong. By default it searches a small grid, see [WaveICA parameter search](#waveica-parameter-search). | `WAVEICA_*` |
| `serrf`\* | SERRF ([Fan et al. 2019](https://doi.org/10.1021/acs.analchem.8b05592)): per-feature random forests trained on the sQC. | `SERRF_NUM` |
| `pmp_qcrsc`\* | QC-RSC from [pmp](https://bioconductor.org/packages/pmp/): a smoothing spline through the sQC per batch, then batches aligned. Batches below `DRIFT_MIN_QC_NONLINEAR` sQC are left raw. | — |
| `batchcorr`\* | [batchCorr](https://link.springer.com/article/10.1007/s11306-016-1124-4) (Brunius et al.): cluster-based spline drift correction plus between-batch normalisation. batchCorr fits only between a batch's first and last sQC; injections outside that span get the nearest sQC's correction. | — |
| `tiger`\* | TIGER ([Han et al. 2022](https://doi.org/10.1093/bib/bbab535), TIGERr package). Per feature and batch, a CV-weighted ensemble of random forests learns each sQC's error from injection order and the 5–10 most correlated features, and every injection is divided by (1 + predicted error). All sQC share one study-wide target, so it also removes batch offsets. It therefore needs one sQC pool for the whole study (`QC_REFERENCE=QC`); with `QC_REFERENCE=ltQC` the run stops. The ltQC are never trained on. batches without nonlinear QC support stay uncorrected. Gaps are filled with LoD/2 for the fit and put back. | `DRIFT_MIN_QC_NONLINEAR` |

### WaveICA parameter search

`WAVEICA_ALPHA`, `WAVEICA_T` and `WAVEICA_K` take comma-separated lists, and every combination is tried, in parallel. By default that is 18 combinations (`0,0.5,1` × `0.01,0.05,0.1` × `auto,20`); give single values to run one setting. The winner has the best D-ratio of the `QC_REFERENCE` group vs. Sample; PERMANOVA R²(batch) is printed alongside. D-ratio alone can be gamed, by shrinking the sample spread or by scattering the QC, so a candidate whose PCA distance ratio (`dist_ratio`, QC_REFERENCE group vs. Sample) is worse than the uncorrected data's is excluded first. If none passes, the first grid entry is used. The WaveICA fit never uses the QC, so the scoring group stays held out, but the recipe is flagged `ltqc_used_in_selection` when it scores on the ltQC.

A broad first scan for `waveica` on a new dataset (80 combinations), to narrow down afterwards around the best region:

```
-e WAVEICA_ALPHA="0,0.25,0.5,0.75,1"
-e WAVEICA_T="0.01,0.05,0.10,0.20"
-e WAVEICA_K="auto,10,20,40"
```

## Method comparison

Every recipe gets a one-row QC summary, and all of them are collected (best first) in `method_comparison.csv` and in `report.html`, one column per kind of metric:

| Column | Meaning (direction) |
|---|---|
| `pct_nonpositive` | % of values the correction made zero, negative or non-finite. They are floored at half the feature's smallest positive value, or replaced by the method itself (SERRF and TIGER keep the raw value or put in a small positive one, as their original code does). Should be about 0; a recipe well above it fails on these data |
| `RSD` | Median robust RSD (MAD / median) of the QC, per feature. Lower is better |
| `RSD_fitted` | The same for the sQC the recipe was fitted on, in the output: what the `_rsdXX` files use, and what is usually reported. Optimistic, because the recipe fitted on these sQC. Equals `RSD` when `qc_from` is the fitted sQC; well below a held-out `RSD`, it shows a recipe that follows its sQC more closely than it corrects the rest |
| `sample_RSD` | The same for the samples, from the same fits as `RSD`. Correction lowers it by removing drift and batch effects from the samples; a method that removes biology lowers it too |
| `D_ratio` | Median robust D-ratio: the QC's spread / the samples' spread, per feature, roughly `RSD` / `sample_RSD`. Lower is better, but it also rises when a method shrinks the samples' spread more than the QC's: compare the two RSD columns |
| `pct_RSD_lt_30` | % of features with QC RSD < 30%. Higher is better |
| `qc_from` | Which QC the columns above come from: **held-out sQC** if `QC_HOLDOUT_FOLDS` is on (below), else the **ltQC** if the data has them, else the **sQC the recipes were fitted on**, which flatters the methods that follow the sQC closely. The same for every row of a run |
| `batch_R2` | Median R² of batch across the samples, per feature. Lower is better |
| `drift` | Median \|Spearman correlation\| of the samples with injection order, per feature and batch. Lower is better |
| `structure_kept` | Spearman correlation between corrected and raw within-batch sample-to-sample distances (log2, values observed in the raw data only): how much of the samples' structure within a batch is kept. Higher is better |
| `score` | Geometric mean of (1 − `RSD`), (1 − PERMANOVA R² of batch), (1 − `drift`) and `structure_kept`. `RSD` and the batch R² come from the same QC as the columns above, so the score needs ltQC or held-out sQC; with one batch the batch term is left out. Not `D_ratio`: removing drift also shrinks the samples' spread, so a good drift correction can raise it. Terms are floored at 0, so one bad term pulls the score to 0. Higher is better |

Recipes are ranked by `score`, else by `RSD`. Only values measured before imputation count towards the QC columns, and a feature needs ≥ 2 and ≥ 50% of its QC values present.

`method_comparison_all.csv` has every metric for every QC group, in the same order:

| Column | Meaning (direction) |
|---|---|
| `ltqc_median_RSD_r`, `ltqc_median_D_ratio`, `ltqc_pct_RSD_lt_30`, `ltqc_dist_ratio` | The ltQC: as above, plus their spread relative to the samples in PCA space. All PCA-based checks in the pipeline (`ltqc_dist_ratio`, the WaveICA `dist_ratio` guard, the QC outlier check) use log2 intensities scaled to unit variance per feature, on the imputed matrix |
| `heldout_qc_RSD_r`, `heldout_qc_D_ratio_r`, `heldout_pct_RSD_lt_30`, `heldout_qc_permanova_r2`, `heldout_sample_RSD_r` | The held-out sQC, `heldout_qc_permanova_r2` whether they still cluster by batch (PERMANOVA R²), `heldout_sample_RSD_r` the samples in the same refits |
| `median_RSD_r`, `median_D_ratio_r`, `pct_RSD_lt_30` | The sQC the recipes were fitted on |
| `remaining_batch_r2`, `sample_remaining_drift_r`, `within_batch_dist_r`, `composite_score` | `batch_R2`, `drift`, `structure_kept` and `score` above |
| `n_batches` | Batches in the data; with one, the score has no batch term |
| `remaining_drift_r` | `drift` in the sQC (partly circular) |
| `qc_permanova_*`, `ltqc_permanova_*` | Whether sQC / ltQC still cluster by batch (PERMANOVA R², p; PERMDISP p). Batches with only one QC / ltQC are left out of the test |
| `*_median_correlation` | Median correlation between the injections of a group (sQC, ltQC, samples) |
| `sample_RSD_r` | Median robust RSD of the samples, per feature, in the output (the fit on all sQC) |
| `ltqc_used_in_selection` | `TRUE` if the recipe used ltQC to choose something: ComBat with `COMBAT_MEAN_ONLY`/`COMBAT_PAR_PRIOR=auto`, `basis=hybrid` validation of a samples fit, `drift=auto`'s samples tier, or a WaveICA search evaluated on ltQC. ltQC is never used to *fit* a correction, but when it's used to *select* one, that recipe's ltQC metrics (and `score`, when it comes from the ltQC) are optimistic compared with recipes that never looked at ltQC. The log lists these recipes under the table when the QC columns come from the ltQC |
| `n_values_nonpositive`, `pct_values_nonpositive` | Values the correction made zero, negative or non-finite (floored, or replaced by SERRF, TIGER or QC-RSC), as a count and as % of all values |
| `n_values_reverted` | Features ComBat could not correct and reverted |

**Held-out sQC check.** Without ltQC, the QC columns come from the sQC the recipes were fitted on. When you compare recipes on such data, turn on the held-out check: `QC_HOLDOUT_FOLDS=5` (in the GUI: the box under the recipes, shown unless there is an ltQC in every batch). The log reminds you when it would apply. The sQC are split into k groups, interleaved along the run within each batch. Each group in turn is relabelled as samples, so no step fits on it, the recipe is rerun, and the group's corrected values are kept. Every sQC is thus corrected by a fit that never saw it. The samples' side of the D-ratio and `sample_RSD` come from the same refits (median over them), so both sides of the ratio come from the same fits. `uncorrected` and `none:none:none` fit nothing, so their held-out values are their raw values. The outputs still come from the fit on all sQC. It costs k extra fits per recipe (without RF imputation); each fit has 1/k fewer sQC, so a batch near `DRIFT_MIN_QC_NONLINEAR` may get a simpler fit in the check than in the output. Only with `QC_REFERENCE=QC`: with sQC pools made per batch, the ltQC are the held-out check. If the data has ltQC too, the QC columns come from the held-out sQC, which cover every batch with sQC; the ltQC metrics are in `method_comparison_all.csv`.

The `uncorrected` row is the data before correction **without** RF imputation, so it is not a like-for-like baseline. Include `none:none:none` in `CORRECTION_METHODS` (it is in the default) for an imputed-but-uncorrected reference.

## Reproducibility

Several steps are random (RF imputation, SERRF, TIGER, ICA, PERMANOVA permutations). `SEED` (default `42`) seeds them all, including parallel workers, so the same input, settings and seed give the same results. The seed is reset before each correction recipe, so a recipe's result doesn't depend on which other recipes ran. `run_parameters.txt` and each workbook's `Settings` sheet record every setting's resolved value, the seed, and the pipeline commit (`GIT_COMMIT` build arg in Docker; read from git otherwise).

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

If a recipe fails, the others still run and write their outputs. The run then ends with an error (exit status 1) that names the failed recipes; `intermediates/{COLUMN}_{POLARITY}/run_log.csv` has the reasons.

```
output/
  {COLUMN}_{POLARITY}/              e.g. RP_POS, HILIC_NEG
    sample_metadata.csv
    method_comparison.csv           # cross-method QC comparison, best-first, one column per metric
    method_comparison_all.csv       # the same with every metric for every QC group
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
    conversion_annotations.rds      # cached conversion result; reused while the input files'
                                    # contents, sample-type rules and converter code are
                                    # unchanged (FORCE_RECONVERT=TRUE to bypass)
    excluded_samples.csv            # samples left out before import, with reasons (empty for MSDIAL input)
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
| `Feature_metadata` | The same columns for every input: `Feature_ID`, `Average_Mz`, `Average_Rt_min`, the annotations `Metabolite_name`, `Adduct_type`, their identity and evidence (`Formula` … `Manually_annotated`, see [MSDIAL export](#msdial-export)), `Fill_pct`, `SN_average` (empty where the input has none — see [Input](#input)), `Annotation_source` (the feature itself, or the cluster member a name and its evidence were taken from: the best supported one, MS/MS match first, then RT match, then `Total_score`), then the QC metrics after correction, from measured values only: `RSD` (SD/mean) and `RSD_r` (MAD/median) of all sQC, `D_ratio`/`D_ratio_r`, per-batch sQC `RSD_r_<batch>`, and with `QC_REFERENCE=ltQC` also `ltQC_RSD_r`, `ltQC_D_ratio_r` and `D_ratio_r_<batch>`. The `_rsdXX` files filter on `RSD_r` (`ltQC_RSD_r` with `QC_REFERENCE=ltQC`), the `_batchrsdXX` files on `RSD_r_<batch>` |
| `Cluster_info` | Cluster ID, member features, cluster size, and MPA — only present in `results_clustered*.xlsx` workbooks |
| `Settings` | All run parameters (resolved values), seed, pipeline commit, correction method, feature-set filter applied, and versions of all loaded packages |

## Feature filtering

Applied before correction, in order:

1. Blank filter — removes features where sample signal ≤ `BLANK_RATIO` × blank signal (SolvBlank samples only; disabled by default)
2. Low-intensity filter — removes features whose median sQC intensity (measured values only) is below `LOW_INT_FILTER` (off by default)
3. QC/ltQC sample quality check — removes individual QC or ltQC samples with feature detection rate below `MIN_QC_SAMPLE_DETECTION` (e.g. empty injections, failed runs)
4. Biological sample quality check — removes biological samples with feature detection rate below `MIN_SAMPLE_DETECTION` (failed injections; not an outlier test)
5. QC/ltQC multivariate outlier check — removes individual QC or ltQC samples that are PCA-space distance outliers relative to their own batch's other samples of the same group (`QC_OUTLIER_MAD_K`; disabled by setting to `0`). Catches a sample that detects fine but has an anomalous intensity profile (contamination, carryover, a degrading/recovering column)
6. Batch rules — flags a whole batch if its median missingness per biological sample is more than `BATCH_MISSING_MAD_K` MADs above the median across batches, or if fewer than `MIN_BATCH_SAMPLES` biological samples are left. Flagged batches are removed unless `BATCH_QC_REMOVE=FALSE`. This runs before the detection-based feature filters, so a bad batch is gone before it can remove features
7. QC detection — removes features not detected in ≥ `QC_DETECTION_LIMIT` of QC samples (in steps 7–12, gap-filled values count as detected)
8. Sample detection — removes features not detected in ≥ `SAMPLE_DETECTION_LIMIT` of biological samples
9. Zero variance — removes features with no variation across samples
10. Per-batch presence — removes features with fewer than `MIN_BATCH_DETECTION` non-missing values (detected or gap-filled) in any batch
11. Per-batch detection (fraction) — removes features detected in less than `MIN_BATCH_DETECTION_FRAC` of a batch's injections (QC included), in more than (1 − `MIN_BATCH_PASS_FRAC`) of batches (disabled by default)
12. sQC above every sample — removes features whose sQC median is above the highest sample in every batch (`QC_ABOVE_SAMPLES_FILTER`). Each batch is compared to its own sQC, or to the study-wide sQC median if it has fewer than 2 sQC values, and needs ≥ 2 sample values to count. Every batch, not a majority: with one study pool, a compound found only in some batches' samples is above the samples of the other batches. Raw values, before correction, where a QC fit would carry these features into the samples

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

## Sample types

With MSDIAL input, sample types come from `IN_SAMPLE_LIST` if given, otherwise
they are inferred from file names (override with `sample_type_rules`) or taken
from MSDIAL's File type row, see [MSDIAL export](#msdial-export); with XCMS input
they come from the sheet's `sample_type` (see the mapping in
[XCMS feature table and sample sheet](#xcms-feature-table-and-sample-sheet)).
The types and the MSDIAL file-name keywords:

| Type | MSDIAL file-name keyword | Role |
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

## Tests

Quick unit tests for the core helpers (filters, drift correction, run order, settings, both converters). Inside the image:

```bash
docker run --rm --entrypoint Rscript your-image-name tests/run_tests.R
```

Or locally, from the repository root, with SummarizedExperiment, MASS and openxlsx installed (`--vanilla` skips renv, whose project library is only filled inside the image): `Rscript --vanilla tests/run_tests.R`.

`tests/smoke_test.sh` runs the unit tests in the image, then writes one small synthetic dataset as both inputs (`tests/make_synthetic_input.R`), runs the whole pipeline on each inside the image (the XCMS run through a `CONFIG_FILE`), and checks that both give the same output (`tests/compare_outputs.R`). Needs a built image:

```bash
tests/smoke_test.sh your-image-name
```
