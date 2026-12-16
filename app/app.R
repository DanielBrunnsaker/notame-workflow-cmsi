# GUI: sets up a run and writes the config.yaml the pipeline reads
# (CONFIG_FILE). It shows only the settings that apply to the chosen input and
# recipes, suggests recipes from the study design (README "Choosing methods"),
# and can start the pipeline where the app runs (same machine or container).
# From the repository root:
#   Rscript -e 'shiny::runApp("app", launch.browser = TRUE)'

library(shiny)
library(bslib)
library(shinyFiles)

repo <- normalizePath("..")   # runApp("app") sets the working directory to app/
for (f in c("R/config.R", "R/method_spec.R", "R/settings.R")) source(file.path(repo, f))
DEFAULTS <- settings_defaults(file.path(repo, "notame-workflow.r"))
# The last run's log and recipes, shared so a reopened browser still shows them.
log_file <- reactiveVal(NULL)
run_recipes <- reactiveVal(character(0))

# Folders the file browser opens: the Docker mounts, else the home folder.
ROOTS <- c(data = "/data", output = "/processed")
ROOTS <- ROOTS[dir.exists(ROOTS)]
if (length(ROOTS) == 0) ROOTS <- c(home = normalizePath("~"))
PATH_ROWS <- SETTINGS[startsWith(SETTINGS$type, "file:") | SETTINGS$type == "dir", ]

# The path picked with Browse, as plain text (NA if none). shinyFiles names it
# by the browser's file index, and a named value reaches the browser as an
# object: the field then showed "[object Object]".
chosen_path <- function(sel, dir = FALSE, roots = ROOTS) {
  p <- if (dir) parseDirPath(roots, sel) else parseFilePaths(roots, sel)$datapath
  as.character(unname(p))[1]
}

# Where a run is, from its log: the pipeline's "==> " step messages and its
# "# METHOD:" headers, matched in order. Steps within a recipe can be skipped
# (not every recipe prints every one), the main steps and recipe starts not.
# Returns one row per step: label, recipe (NA for main steps), state.
run_progress <- function(lines, recipes = character(0)) {
  lines <- grep("^(==> |# METHOD: |--- Run log ---|ERROR |Error)", lines, value = TRUE)
  if (!length(recipes)) recipes <- tolower(sub("^# METHOD: ", "", grep("^# METHOD: ", lines, value = TRUE)))
  step <- function(label, pattern, recipe = NA, anchor = TRUE)
    data.frame(label = label, recipe = recipe, pattern = pattern, anchor = anchor)
  recipe_steps <- lapply(recipes, function(r) {
    p <- parse_correction_method_spec(r)
    keep <- if (!is.list(p)) rep(TRUE, 4)
            else c(p$drift != "none" || p$batch %in% c("pmp_qcrsc", "batchcorr", "tiger"), p$batch != "none", TRUE, TRUE)
    rbind(step(r, paste0("^# METHOD: ", toupper(r), "$"), r),
          step(c("Drift", "Batch", "Imputation", "Output"),
               c("^==> (Drift correction|Processing Batch|QC-based|QC-free|Applying selected|Within-batch drift|Pre-imputation)",
                 "^==> (Between-batch|Log2 transformation|WaveICA|Merging batches|SERRF: (starting|correcting)|Batch correction skipped|Single batch)",
                 "^==> Imputation", "^==> Writing output"), r, FALSE)[keep, ])
  })
  steps <- rbind(step("Start and checks", "^$^"), step("Conversion", "^==> Preflight checks passed"),
                 step("Import", "^==> Importing"), step("Filters", "^==> Pre-correction feature filtering"),
                 do.call(rbind, recipe_steps), step("Report", "^--- Run log ---"))
  cur <- 1; failed_at <- integer(0)
  for (l in lines) {
    if (grepl("^ERROR (in|after correction in) method", l)) failed_at <- c(failed_at, cur)
    for (j in seq_len(nrow(steps))[-seq_len(cur)]) {
      if (grepl(steps$pattern[j], l)) { cur <- j; break }
      if (steps$anchor[j]) break
    }
  }
  i <- seq_len(nrow(steps))
  steps$state <- ifelse(i < cur, "done", ifelse(i == cur, "running", "pending"))
  for (f in failed_at) {
    steps$state[i > f & steps$recipe %in% steps$recipe[f]] <- "skipped"
    steps$state[f] <- "failed"
  }
  steps
}

# The steps as a flowchart: the main steps in a row, then one row per recipe.
# ended: NA while running, else TRUE if the run got through all steps.
progress_ui <- function(steps, ended = NA) {
  if (isTRUE(ended)) steps$state[steps$state %in% c("running", "pending")] <- "done"
  if (identical(ended, FALSE)) steps$state[steps$state == "running"] <- "failed"
  box <- function(label, state, cls = "")
    span(class = paste("step", state, cls),
         switch(state, done = "✓ ", failed = "✗ ",
                running = span(class = "spinner-border spinner-border-sm", role = "status"), ""), label)
  flow <- function(boxes) div(class = "flow", Reduce(function(a, b) tagList(a, span(class = "arrow", "→"), b), boxes))
  rec <- steps[!is.na(steps$recipe), ]
  recipes <- unique(rec$recipe)
  done_n <- sum(vapply(recipes, function(r) all(rec$state[rec$recipe == r] %in% c("done", "failed", "skipped")), TRUE))
  rec_state <- if (!nrow(rec)) "pending" else if (any(rec$state == "running")) "running"
               else if (done_n == length(recipes)) (if (any(rec$state == "failed")) "failed" else "done")
               else if (all(rec$state == "pending")) "pending" else "running"
  main <- steps[is.na(steps$recipe), ]
  boxes <- lapply(seq_len(nrow(main)), function(i) box(main$label[i], main$state[i]))
  n_failed <- length(unique(rec$recipe[rec$state == "failed"]))
  boxes <- append(boxes, list(box(sprintf("Recipes (%d of %d done%s)", done_n, length(recipes),
                                          if (n_failed) sprintf(", %d failed", n_failed) else ""), rec_state)), after = 4)
  tagList(flow(boxes),
          lapply(recipes, function(r) {
            s <- rec[rec$recipe == r, ]
            div(class = "recipe-flow", flow(lapply(seq_len(nrow(s)), function(i)
              box(s$label[i], s$state[i], if (i == 1) "recipe" else ""))))
          }))
}

row_of <- function(name) SETTINGS[SETTINGS$name == name, ]
field_label <- function(row) tagList(row$label, tags$code(row$name, class = "setting-key"))

# One input per setting, by its type. Empty = the pipeline's default, which the
# field shows (greyed text, or the first entry of a list).
setting_field <- function(row, value = NULL) {
  id <- paste0("set_", row$name)
  default <- if (row$name %in% names(DEFAULTS)) DEFAULTS[[row$name]] else ""
  if (tolower(default) %in% c("true", "false")) default <- toupper(default)
  field <- if (row$type == "bool" || startsWith(row$type, "choice:")) {
    opts <- if (row$type == "bool") c("TRUE", "FALSE") else strsplit(sub("^choice:", "", row$type), "/")[[1]]
    selectInput(id, field_label(row), c(setNames("", paste0("Default (", default, ")")), opts),
                selected = value %||% "", selectize = FALSE, width = "100%")
  } else {
    textInput(id, field_label(row), value %||% "", width = "100%",
              placeholder = if (nzchar(default)) paste("default:", default) else "")
  }
  div(class = "setting", field, helpText(row$help))
}

# A path: typed, or picked with Browse.
path_field <- function(row, id, value = NULL) {
  btn <- paste0("browse_", row$name)
  div(class = "setting",
      div(class = "path-row",
          textInput(id, field_label(row), value %||% "", width = "100%"),
          if (row$type == "dir") shinyDirButton(btn, "Browse", "Choose the output folder")
          else shinyFilesButton(btn, "Browse", paste("Choose the", tolower(row$label)), multiple = FALSE)),
      helpText(row$help))
}

ui <- page_navbar(
  title = "notame workflow", theme = bs_theme(version = 5), fillable = FALSE,
  header = tags$style(HTML("
    .tab-content { max-width: 960px; margin: 0 auto; padding-top: 1rem; }
    .setting { margin-bottom: 0.75rem; }
    .setting .form-group { margin-bottom: 0.1rem; }
    .setting-key { font-size: 0.75em; color: #6c757d; background: none; margin-left: 0.5em; }
    .path-row { display: flex; gap: 0.5rem; align-items: flex-end; }
    .path-row .form-group { flex: 1; }
    .advanced { border-left: 4px solid #fd7e14; padding-left: 1rem; margin-top: 1rem; }
    .flow { display: flex; flex-wrap: wrap; align-items: center; gap: 0.35rem; margin-bottom: 0.5rem; }
    .recipe-flow { margin-left: 2rem; }
    .step { padding: 0.25rem 0.6rem; border-radius: 0.4rem; border: 1px solid #ced4da; font-size: 0.9em; }
    .step.done { background: #d1e7dd; border-color: #a3cfbb; }
    .step.running { background: #cfe2ff; border-color: #6ea8fe; font-weight: 600; }
    .step.failed { background: #f8d7da; border-color: #f1aeb5; }
    .step.pending { background: #f8f9fa; color: #6c757d; }
    .step.skipped { background: #f8f9fa; color: #adb5bd; text-decoration: line-through; }
    .step.recipe { font-family: monospace; }
    .arrow { color: #adb5bd; }
  ")),

  nav_panel("1. Data",
    radioButtons("input_type", "Input", c("MSDIAL export" = "msdial",
                                          "XCMS feature table + sample sheet" = "xcms"), inline = TRUE),
    p(class = "text-muted", "Browse opens the folders the app can see: ",
      paste(sprintf("%s (%s)", names(ROOTS), ROOTS), collapse = ", "),
      ". In Docker these are the folders mounted with -v. You can also type or paste a path."),
    uiOutput("input_fields"),
    path_field(row_of("PROJECT_FOLDER"), "PROJECT_FOLDER"),
    layout_columns(
      textInput("COLUMN", field_label(row_of("COLUMN")), placeholder = "e.g. RP or HILIC"),
      selectInput("POLARITY", field_label(row_of("POLARITY")), c("POS", "NEG")))),

  nav_panel("2. Study design and recipes",
    h5("Your study"),
    radioButtons("batches", "How many batches?", c("One" = "one", "Several" = "several"),
                 selected = "several", inline = TRUE),
    conditionalPanel("input.batches == 'several'",
      radioButtons("pool", "Is the sQC (pooled QC) the same in every batch?",
                   c("Yes: one pool for the whole study" = "one", "No: a new pool for each batch" = "per_batch"))),
    radioButtons("ltqc", "Is there a long-term QC (ltQC) in every batch?",
                 c("Yes" = "all", "In some batches" = "some", "No" = "none"), inline = TRUE),
    radioButtons("enough_qc", "Does every batch have enough sQC: at least 5, spread over the whole run?",
                 c("Yes" = "yes", "No: some batches have too few or none, or none at the start or end of the run" = "no")),
    radioButtons("gaps", "Are many values missing (features not found in many injections)?",
                 c("No" = "no", "Yes" = "yes"), inline = TRUE),
    radioButtons("randomised", "Were the samples randomised over the batches and the run order?",
                 c("Yes" = "TRUE", "No: batches differ in biology (site, time point, group)" = "FALSE")),
    hr(),
    h5("Recipes"),
    uiOutput("recipe_choices"),
    layout_columns(col_widths = c(3, 3, 3, 3),
      selectInput("new_drift", "Drift", VALID_DRIFT_METHODS),
      selectInput("new_basis", "Basis", VALID_BASES),
      selectInput("new_batch", "Batch", VALID_BATCH_METHODS),
      div(style = "margin-top: 2rem", actionButton("add_recipe", "Add recipe"))),
    uiOutput("recipe_warnings"),
    conditionalPanel("input.ltqc != 'all'",
      checkboxInput("heldout", paste("Score the recipes on held-out sQC (advised without an ltQC in every batch).",
                                     "Each recipe is refitted 5 more times, each time without a fifth of the sQC,",
                                     "and scored on those.")))),

  nav_panel("3. Settings",
    p("Every setting has a default, shown in its field. Leave a field as it is to use the default;",
      "only what you change goes into the config (see tab 4). Only the settings that apply to your",
      "input and recipes are listed."),
    input_switch("show_adv", "Show advanced settings"),
    uiOutput("settings_fields")),

  nav_panel("4. Save and run",
    p("The app writes your choices to", tags$code("config.yaml"), "in the output folder, and the pipeline",
      "reads that file. Anything not in it uses the default. To run from the command line instead,",
      "download the file and pass it as", tags$code("CONFIG_FILE"), "."),
    uiOutput("problems"),
    h5("Your choices (everything else uses the default)"),
    tableOutput("changes"),
    h5("config.yaml"),
    verbatimTextOutput("yaml"),
    div(downloadButton("download", "Download config.yaml"),
        actionButton("save", "Save to the output folder"),
        actionButton("run", "Save and run the pipeline", class = "btn-primary")),
    br(),
    uiOutput("status"),
    uiOutput("progress"),
    verbatimTextOutput("log"))
)

server <- function(input, output, session) {
  randomised <- reactive(identical(input$randomised, "TRUE"))
  one_batch  <- reactive(identical(input$batches, "one"))
  qc_ref     <- reactive(if (!one_batch() && identical(input$pool, "per_batch")) "ltQC" else "QC")
  ltqc       <- reactive(input$ltqc %||% "all")
  incomplete <- reactive(identical(input$enough_qc, "no"))
  gaps       <- reactive(identical(input$gaps, "yes"))
  heldout    <- reactive(isTRUE(input$heldout) && ltqc() != "all" && qc_ref() == "QC")
  advice     <- reactive(recipe_advice(qc_ref(), randomised(), incomplete(), one_batch(), ltqc(), gaps()))
  custom     <- reactiveVal(character(0))
  recipes    <- reactive(input$recipes %||% character(0))

  # Browse buttons fill in their path field.
  for (i in seq_len(nrow(PATH_ROWS))) local({
    row <- PATH_ROWS[i, ]
    btn <- paste0("browse_", row$name)
    target <- if (row$group == "Run") row$name else paste0("set_", row$name)
    if (row$type == "dir") shinyDirChoose(input, btn, roots = ROOTS)
    else shinyFileChoose(input, btn, roots = ROOTS, filetypes = strsplit(sub("^file:", "", row$type), ",")[[1]])
    observeEvent(input[[btn]], {
      p <- chosen_path(input[[btn]], dir = row$type == "dir")
      if (!is.na(p)) updateTextInput(session, target, value = p)
    })
  })

  # 1. Data: the input files of the chosen input type
  data_rows <- reactive(SETTINGS[SETTINGS$group == "Input" & SETTINGS$level == "main" &
                                 SETTINGS$applies %in% c(input$input_type, "all"), ])
  output$input_fields <- renderUI({
    rows <- data_rows()
    lapply(seq_len(nrow(rows)), function(i) {
      id <- paste0("set_", rows$name[i])
      path_field(rows[i, ], id, isolate(input[[id]]))
    })
  })

  # 2. Recipes: suggestions for the design, plus any the user adds
  output$recipe_choices <- renderUI({
    a <- advice()
    choices <- unique(c("none:none:none", a$start, a$compare, custom()))
    labels  <- ifelse(choices == a$start, paste(choices, "(start with)"),
               ifelse(choices == "none:none:none", paste(choices, "(uncorrected reference)"), choices))
    picked  <- intersect(unique(c(isolate(input$recipes), "none:none:none", a$start, custom())), choices)
    checkboxGroupInput("recipes", "Recipes to run (drift:basis:batch)",
                       choiceNames = labels, choiceValues = choices, selected = picked)
  })
  # A pool per batch: no methods that line batches up on the sQC
  # (design_problems()). One batch: none that only act between batches.
  observe({
    drop <- c(if (identical(qc_ref(), "ltQC")) c("tiger", "pmp_qcrsc", "batchcorr"),
              if (one_batch()) BETWEEN_BATCH_METHODS)
    updateSelectInput(session, "new_batch", choices = setdiff(VALID_BATCH_METHODS, drop))
  })
  observeEvent(input$add_recipe, {
    r <- paste(input$new_drift, input$new_basis, input$new_batch, sep = ":")
    problems <- check_method_spec_legality(parse_correction_method_spec(r))
    if (length(problems) > 0) showNotification(problems[1], type = "error", duration = 8)
    else custom(unique(c(custom(), r)))
  })
  output$recipe_warnings <- renderUI({
    notes <- unlist(lapply(recipes(), function(r) {
      why <- recipe_cautions(r, qc_ref(), randomised(), incomplete(), one_batch(), ltqc(), gaps())
      if (length(why)) paste0(r, ": ", why)
    }))
    if (length(notes)) div(class = "alert alert-warning",
                           strong("Not a good fit for this study:"), tags$ul(lapply(notes, tags$li)))
  })

  # 3. Settings that apply to the chosen input and recipes, by group; the
  # advanced ones behind the switch.
  shown <- reactive({
    rows <- settings_for(recipes(), input$input_type)
    rows[rows$group != "Run" & !rows$name %in% data_rows()$name, ]
  })
  output$settings_fields <- renderUI({
    rows <- shown()
    fields <- function(rs) lapply(seq_len(nrow(rs)), function(i)
      setting_field(rs[i, ], isolate(input[[paste0("set_", rs$name[i])]])))
    panels <- lapply(unique(rows$group), function(g) {
      main <- rows[rows$group == g & rows$level == "main", ]
      adv  <- rows[rows$group == g & rows$level == "advanced", ]
      accordion_panel(g,
        fields(main),
        if (nrow(adv)) conditionalPanel("input.show_adv", div(class = "advanced", h6("Advanced"), fields(adv))),
        if (nrow(adv)) conditionalPanel("!input.show_adv",
          helpText(sprintf("%d advanced setting(s): turn on 'Show advanced settings' above.", nrow(adv)))))
    })
    do.call(accordion, c(panels, list(open = TRUE)))
  })

  # 4. Config: required settings, then every listed setting that was changed
  config <- reactive({
    cfg <- list(PROJECT_FOLDER = input$PROJECT_FOLDER, COLUMN = input$COLUMN, POLARITY = input$POLARITY,
                QC_REFERENCE = qc_ref(),
                CORRECTION_METHODS = paste(recipes(), collapse = ","))
    if (heldout()) cfg$QC_HOLDOUT_FOLDS <- "5"
    for (k in c(data_rows()$name, shown()$name)) {
      v <- trimws(input[[paste0("set_", k)]] %||% "")
      if (nzchar(v)) cfg[[k]] <- v
    }
    cfg[order(match(names(cfg), KNOWN_CONFIG_KEYS))]
  })
  problems <- reactive({
    cfg <- config()
    need <- c("PROJECT_FOLDER", "COLUMN", if (input$input_type == "msdial") "IN_XLSX"
              else c("IN_FEATURE_TABLE", "IN_SAMPLE_SHEET"))
    missing <- need[!nzchar(vapply(need, function(k) trimws(cfg[[k]] %||% ""), ""))]
    c(if (length(missing)) paste("Missing:", paste0(SETTINGS$label[match(missing, SETTINGS$name)], " (", missing, ")", collapse = ", ")),
      if (length(recipes()) == 0) "Pick at least one recipe",
      if (qc_ref() == "ltQC" && ltqc() == "none") "A new sQC pool for each batch needs an ltQC: the ltQC line the batches up",
      design_problems(recipes(), qc_ref()))
  })
  yaml_text <- reactive({
    paste0("# Written by the notame workflow GUI, ", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n",
           "# Study: ", if (one_batch()) "one batch" else if (qc_ref() == "ltQC") "several batches, an sQC pool per batch"
                        else "several batches, one sQC pool",
           "; ltQC: ", c(all = "every batch", some = "some batches", none = "none")[[ltqc()]],
           "; enough sQC: ", if (incomplete()) "no" else "yes", "; many gaps: ", if (gaps()) "yes" else "no",
           "; randomised: ", if (randomised()) "yes" else "no",
           if (heldout()) "; scored on held-out sQC" else "", "\n",
           yaml::as.yaml(config()))
  })
  output$problems <- renderUI({
    p <- problems()
    if (length(p)) div(class = "alert alert-danger", tags$ul(lapply(p, tags$li)))
  })
  output$changes <- renderTable({
    cfg <- config()
    data.frame(Setting = SETTINGS$label[match(names(cfg), SETTINGS$name)], Key = names(cfg),
               Value = unlist(cfg, use.names = FALSE))
  })
  output$yaml <- renderText(yaml_text())
  output$download <- downloadHandler("config.yaml", function(file) writeLines(yaml_text(), file))

  save_config <- function() {
    if (length(problems())) { showNotification("Fix the problems above first", type = "error"); return(NULL) }
    dir.create(input$PROJECT_FOLDER, recursive = TRUE, showWarnings = FALSE)
    path <- file.path(input$PROJECT_FOLDER, "config.yaml")
    writeLines(yaml_text(), path)
    showNotification(paste("Saved", path))
    path
  }
  observeEvent(input$save, save_config())

  # Run: the pipeline as its own process, so it keeps going if the browser
  # closes. sh appends the exit status to the log, so a run killed without an
  # R error (e.g. out of memory) still shows as ended. One run at a time.
  exit_status <- function(l) sub("^==> EXIT STATUS ", "", grep("^==> EXIT STATUS", l, value = TRUE))
  observeEvent(input$run, {
    f <- log_file()
    if (!is.null(f) && file.exists(f) && length(exit_status(readLines(f, warn = FALSE))) == 0) {
      showNotification("A run is still going (log below); start the next one when it has ended.", type = "error")
      return()
    }
    path <- save_config()
    if (is.null(path)) return()
    log <- file.path(input$PROJECT_FOLDER, paste0("pipeline_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
    owd <- setwd(repo); on.exit(setwd(owd))
    system2("sh", c("-c", shQuote('Rscript notame-workflow.r; echo "==> EXIT STATUS $?"')),
            env = paste0("CONFIG_FILE=", shQuote(normalizePath(path))), stdout = log, stderr = log, wait = FALSE)
    log_file(log)
    run_recipes(recipes())
  })
  log_lines <- reactivePoll(2000, session,
    checkFunc = function() { f <- log_file(); if (is.null(f) || !file.exists(f)) 0 else file.mtime(f) },
    valueFunc = function() { f <- log_file(); if (is.null(f) || !file.exists(f)) character(0) else readLines(f, warn = FALSE) })

  # Status, the report link (also after a failed recipe: the others were
  # written), and the steps as a flowchart. The report is served by the app,
  # so it opens in this browser whatever the folder is called outside Docker.
  output$status <- renderUI({
    l <- log_lines()
    code <- exit_status(l)
    if (is.null(log_file())) return(NULL)
    started <- as.POSIXct(sub("^pipeline_(.*)\\.log$", "\\1", basename(log_file())), format = "%Y%m%d_%H%M%S")
    if (length(code) == 0) invalidateLater(10000)
    took <- if (is.na(started)) "" else paste0(" (", round(as.numeric(difftime(
      if (length(code)) file.mtime(log_file()) else Sys.time(), started, units = "mins"))), " min)")
    out <- sub(".*Output at: ", "", tail(grep("Output at: ", l, value = TRUE), 1))
    report <- file.path(out, "report.html")
    link <- if (length(out) && file.exists(report)) {
      addResourcePath("run_output", out)
      tagList(" ", tags$a(href = paste0("run_output/report.html?v=", as.integer(file.mtime(report))),
                          target = "_blank", "Open the report"), paste0(" (", report, ")"))
    }
    if (length(code) == 0)
      div(class = "alert alert-info", paste0("Running", took, ". Now: "),
          tags$code(sub("^==> |^# ", "", tail(grep("^(==> |# METHOD)", l, value = TRUE), 1))),
          br(), "Log: ", log_file())
    else if (code[1] == "0") div(class = "alert alert-success", paste0("Finished", took, "."), link)
    else div(class = "alert alert-danger", paste0(
      "Stopped", took, ": ", c(tail(grep("^Error", l, value = TRUE), 1), "see the log below")[1],
      " (exit status ", code[1], if (code[1] == "137") ", killed: probably out of memory" else "", ")."), link)
  })
  output$progress <- renderUI({
    l <- log_lines()
    if (is.null(log_file())) return(NULL)
    code <- exit_status(l)
    # A run that stops only because a recipe failed got through all steps.
    ended <- if (length(code) == 0) NA else code[1] == "0" || any(grepl("recipe\\(s\\) failed", l))
    progress_ui(run_progress(l, run_recipes()), ended)
  })
  output$log <- renderText(paste(tail(log_lines(), 30), collapse = "\n"))
}

shinyApp(ui, server)
