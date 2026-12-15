# Prototype GUI: sets up a run and writes the config.yaml the pipeline reads
# (CONFIG_FILE). It shows only the settings that apply to the chosen input and
# recipes, and suggests recipes from the study design (README "Choosing
# methods"). It can also start the pipeline, if the app runs where the
# pipeline can run (same machine or container). From the repository root:
#   Rscript -e 'shiny::runApp("app", launch.browser = TRUE)'

library(shiny)

repo <- normalizePath("..")   # runApp("app") sets the working directory to app/
for (f in c("R/config.R", "R/method_spec.R", "R/settings.R")) source(file.path(repo, f))
DEFAULTS <- settings_defaults(file.path(repo, "notame-workflow.r"))
log_file <- reactiveVal(NULL)  # the last run's log, shared so a reopened browser still shows it

# One text field per setting: empty = the pipeline's default (shown greyed).
setting_field <- function(row, value = "") {
  id <- paste0("set_", row$name)
  default <- if (row$name %in% names(DEFAULTS)) DEFAULTS[[row$name]] else ""
  div(textInput(id, row$name, value = if (is.null(value)) "" else value,
                placeholder = if (nzchar(default)) paste("default:", default) else ""),
      helpText(row$help), style = "margin-bottom: 6px")
}

# Main settings first, advanced ones folded away.
settings_block <- function(rows, input) {
  keep <- function(r) setting_field(r, isolate(input[[paste0("set_", r$name)]]))
  fields <- function(rs) lapply(seq_len(nrow(rs)), function(i) keep(rs[i, ]))
  main <- rows[rows$level == "main", ]
  adv  <- rows[rows$level == "advanced", ]
  tagList(fields(main),
          if (nrow(adv) > 0)
            tags$details(tags$summary(sprintf("Advanced (%d)", nrow(adv))), fields(adv)))
}

ui <- fluidPage(
  titlePanel("notame workflow: set up a run"),
  tabsetPanel(
    tabPanel("1. Data",
      br(),
      radioButtons("input_type", "Input", c("MSDIAL export" = "msdial",
                                            "XCMS feature table + sample sheet" = "xcms")),
      helpText("Paths as the pipeline sees them; in Docker, the mounted folders (e.g. /data/...)."),
      uiOutput("input_fields"),
      textInput("PROJECT_FOLDER", "PROJECT_FOLDER", placeholder = "output folder, e.g. /processed in Docker"),
      textInput("COLUMN", "COLUMN", placeholder = "e.g. RP or HILIC"),
      selectInput("POLARITY", "POLARITY", c("POS", "NEG"))),

    tabPanel("2. Study design and recipes",
      br(),
      radioButtons("qc_reference", "How are the QC set up?",
                   c("A. One sQC pool, the same in every batch" = "QC",
                     "B. An sQC pool made per batch, plus an ltQC in every batch" = "ltQC")),
      checkboxInput("incomplete", "C. Some batches have too few sQC, sQC that stop early, or no ltQC"),
      radioButtons("randomised", "Were the samples randomised over batches and run order?",
                   c("Yes" = "TRUE", "No: batches differ in biology (site, time point, group)" = "FALSE")),
      hr(),
      uiOutput("recipe_choices"),
      fluidRow(
        column(3, selectInput("new_drift", "Drift", VALID_DRIFT_METHODS)),
        column(3, selectInput("new_basis", "Basis", VALID_BASES)),
        column(3, selectInput("new_batch", "Batch", VALID_BATCH_METHODS)),
        column(3, br(), actionButton("add_recipe", "Add recipe"))),
      uiOutput("recipe_warnings")),

    tabPanel("3. Settings",
      br(),
      helpText("Only the settings that apply to your input and recipes. Empty = the default."),
      uiOutput("settings_fields")),

    tabPanel("4. Config and run",
      br(),
      uiOutput("problems"),
      verbatimTextOutput("yaml"),
      downloadButton("download", "Download config.yaml"),
      actionButton("save", "Save to PROJECT_FOLDER"),
      actionButton("run", "Save and run the pipeline", class = "btn-primary"),
      br(), br(),
      textOutput("status"),
      verbatimTextOutput("log"))
  )
)

server <- function(input, output, session) {
  randomised <- reactive(identical(input$randomised, "TRUE"))
  advice     <- reactive(recipe_advice(input$qc_reference, randomised(), isTRUE(input$incomplete)))
  custom     <- reactiveVal(character(0))
  recipes    <- reactive(input$recipes %||% character(0))

  # 1. Data
  output$input_fields <- renderUI({
    rows <- SETTINGS[SETTINGS$group == "Input" & SETTINGS$applies %in% c(input$input_type, "all"), ]
    settings_block(rows, input)
  })

  # 2. Recipes: suggestions for the design, plus any the user adds
  output$recipe_choices <- renderUI({
    a <- advice()
    choices <- unique(c("none:none:none", a$start, a$compare, custom()))
    labels  <- ifelse(choices == a$start, paste(choices, "(start with)"),
               ifelse(choices == "none:none:none", paste(choices, "(uncorrected reference)"), choices))
    picked  <- intersect(unique(c(isolate(input$recipes), "none:none:none", a$start, custom())), choices)
    checkboxGroupInput("recipes", "Recipes to run (CORRECTION_METHODS)",
                       choiceNames = labels, choiceValues = choices, selected = picked)
  })
  observeEvent(input$add_recipe, {
    r <- paste(input$new_drift, input$new_basis, input$new_batch, sep = ":")
    problems <- check_method_spec_legality(parse_correction_method_spec(r))
    if (length(problems) > 0) showNotification(problems[1], type = "error", duration = 8)
    else custom(unique(c(custom(), r)))
  })
  output$recipe_warnings <- renderUI({
    notes <- unlist(lapply(recipes(), function(r) {
      why <- recipe_cautions(r, input$qc_reference, randomised(), isTRUE(input$incomplete))
      if (length(why)) paste0(r, ": ", why)
    }))
    if (length(notes)) div(class = "alert alert-warning",
                           strong("Not a good fit for this study:"), tags$ul(lapply(notes, tags$li)))
  })

  # 3. Settings that apply to the chosen input and recipes
  shown <- reactive({
    rows <- settings_for(recipes(), input$input_type)
    rows[!rows$group %in% c("Input", "Run"), ]
  })
  output$settings_fields <- renderUI({
    rows <- shown()
    lapply(unique(rows$group), function(g) tagList(h4(g), settings_block(rows[rows$group == g, ], input)))
  })

  # 4. Config: required settings, then every shown setting that was changed
  config <- reactive({
    inputs <- SETTINGS$name[SETTINGS$group == "Input" & SETTINGS$applies %in% c(input$input_type, "all")]
    cfg <- list(PROJECT_FOLDER = input$PROJECT_FOLDER, COLUMN = input$COLUMN, POLARITY = input$POLARITY,
                QC_REFERENCE = input$qc_reference,
                CORRECTION_METHODS = paste(recipes(), collapse = ","))
    for (k in c(inputs, shown()$name)) {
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
    c(if (length(missing)) paste("Missing:", paste(missing, collapse = ", ")),
      if (length(recipes()) == 0) "Pick at least one recipe")
  })
  yaml_text <- reactive({
    paste0("# Written by the notame workflow GUI, ", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n",
           "# Design: ", if (input$qc_reference == "ltQC") "B (sQC pool per batch + ltQC)" else "A (one sQC pool)",
           if (isTRUE(input$incomplete)) ", incomplete QC (C)" else "",
           "; samples randomised: ", if (randomised()) "yes" else "no", "\n",
           yaml::as.yaml(config()))
  })
  output$problems <- renderUI({
    p <- problems()
    if (length(p)) div(class = "alert alert-danger", tags$ul(lapply(p, tags$li)))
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
  })
  log_lines <- reactivePoll(2000, session,
    checkFunc = function() { f <- log_file(); if (is.null(f) || !file.exists(f)) 0 else file.mtime(f) },
    valueFunc = function() { f <- log_file(); if (is.null(f) || !file.exists(f)) character(0) else readLines(f, warn = FALSE) })
  output$status <- renderText({
    l <- log_lines()
    code <- exit_status(l)
    if (is.null(log_file())) ""
    else if (length(code) == 0) paste("Running... log:", log_file())
    else if (code[1] == "0")
      paste0("Finished: open ", file.path(input$PROJECT_FOLDER, "output", paste0(input$COLUMN, "_", input$POLARITY),
                                          "report.html"))
    else paste0("Stopped: ", c(tail(grep("^Error", l, value = TRUE), 1), "see the log below")[1],
                " (exit status ", code[1], if (code[1] == "137") ", killed: probably out of memory" else "", ")")
  })
  output$log <- renderText(paste(tail(log_lines(), 30), collapse = "\n"))
}

shinyApp(ui, server)
