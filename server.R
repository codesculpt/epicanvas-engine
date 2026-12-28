# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Engine entry point. Loads the registry, then serves JSON-line requests.
# Usage:  Rscript server.R <engine_dir> <port> <token>   (connects to the app)
#         source("server.R") after setting EPI_ENGINE_DIR  (tests; no serving)

.args <- commandArgs(trailingOnly = TRUE)
# An app opened from the desktop can start without a language setting. File names and text need UTF-8.
if (!isTRUE(l10n_info()[["UTF-8"]])) for (.l in c("C.UTF-8", "en_US.UTF-8", "UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", .l)))) break
.dir <- Sys.getenv("EPI_ENGINE_DIR", unset = if (length(.args)) .args[1] else ".")
options(warn = 1, stringsAsFactors = FALSE, digits = 7, width = 120)
# Epicanvas keeps the packages it installs in its own library, ahead of the ones that came with R.
if (nzchar(Sys.getenv("EPICANVAS_R_LIB"))) .libPaths(c(Sys.getenv("EPICANVAS_R_LIB"), .libPaths()))
source(file.path(.dir, "core.R"))
.E$usable <- local({ source(file.path(.dir, "packages.R"), local = TRUE); usable })
source(file.path(.dir, "conflicts.R"))
source(file.path(.dir, "predictors.R"))
source(file.path(.dir, "data.R"))
source(file.path(.dir, "connect.R"))
source(file.path(.dir, "explore.R"))
for (.f in sort(list.files(file.path(.dir, "methods"), pattern = "\\.R$", full.names = TRUE))) source(.f)
source(file.path(.dir, "table_styles.R"))
source(file.path(.dir, "table_format.R"))
source(file.path(.dir, "corrected.R"))
source(file.path(.dir, "project.R"))
source(file.path(.dir, "package_file.R"))
source(file.path(.dir, "examples.R"))
source(file.path(.dir, "review.R"))
source(file.path(.dir, "lessons.R"))
.E$guide <- read_guide()
source(file.path(.dir, "inqerio.R"))
# Extensions: R files the user has placed in the extensions folder. Each calls register() like a built-in
# method. A file that fails to load is reported and skipped; it cannot stop the app from starting.
.E$ext_dir <- Sys.getenv("EPICANVAS_EXT_DIR"); .E$ext_errors <- list(); .E$ext_files <- character()
if (nzchar(.E$ext_dir) && dir.exists(.E$ext_dir)) for (.f in sort(list.files(.E$ext_dir, pattern = "\\.[Rr]$", full.names = TRUE))) {
  .E$loading_ext <- basename(.f); .E$ext_files <- c(.E$ext_files, basename(.f))
  tryCatch(source(.f, local = new.env(parent = globalenv())), error = function(e) .E$ext_errors[[basename(.f)]] <<- conditionMessage(e))
  .E$loading_ext <- NULL
}
extensions_list <- function() list(dir = .E$ext_dir, files = as.list(.E$ext_files),
  methods = unname(lapply(Filter(function(m) !is.null(m$extension), .E$methods), function(m) list(id = m$id, title = m$title, studio = m$studio, file = m$extension))),
  errors = unname(lapply(names(.E$ext_errors), function(f) list(file = f, error = .E$ext_errors[[f]]))))

# ---------- request handling ----------
method_checks <- function(id) {
  if (is.null(.E$checks)) { f <- file.path(.dir, "checks.csv"); .E$checks <- if (file.exists(f)) utils::read.csv(f, stringsAsFactors = FALSE) else data.frame() }
  k <- .E$checks[.E$checks$method == id, , drop = FALSE]
  lapply(seq_len(nrow(k)), function(i) list(kind = k$kind[i], check = k$check[i], pass = isTRUE(as.logical(k$pass[i]))))
}
method_public <- function(m) { m$missing <- as.list(setdiff(unlist(m$needs), installed_now())); m$checks <- method_checks(m$id); m$guide <- .E$guide[[m$id]]; m$formula <- m$formula %||% m$guide$formula; m$example <- !is.null(.worked[[m$id]]); m[setdiff(names(m), "fn")] }

clean_params <- function(spec, params) {
  out <- list()
  for (p in spec$params) {
    v <- params[[p$name]]
    if (is.list(v)) v <- unlist(v)
    if (!has(v)) v <- p$default
    if (p$type == "number" && has(v)) {
      v <- suppressWarnings(as.numeric(v))
      if (is.na(v)) fail("'", p$label, "' must be a number.")
      if (!is.null(p$min) && v < p$min) fail("'", p$label, "' must be at least ", p$min, ".")
      if (!is.null(p$max) && v > p$max) fail("'", p$label, "' must be at most ", p$max, ".")
    }
    if (p$type == "bool") v <- isTRUE(as.logical(v))
    if (p$type == "choice" && has(v) && !as.character(v)[1] %in% as.character(unlist(p$options))) fail("'", p$label, "' must be one of: ", paste(unlist(p$options), collapse = ", "), ".")
    # A field the form hides because of another choice is not asked for.
    hidden <- !is.null(p$only) && !((out[[p$only$of]] %||% "") %in% unlist(p$only$is))
    if (isTRUE(p$required) && !hidden && !has(v)) fail("'", p$label, "' is required.")
    out[[p$name]] <- v
  }
  out
}
# The state every run starts from: the same search path, then the packages the method attaches.
fresh_search <- function(spec) {
  # The formula.tools package (loaded by logistf) changes what as.character() returns for a formula in the
  # whole session, which breaks other packages. Keep that change in place only while a method needs it.
  if ("formula.tools" %in% loadedNamespaces()) { tb <- get(".__S3MethodsTable__.", envir = baseenv()); on <- exists("as.character.formula", envir = tb, inherits = FALSE)
    if (any(c("logistf", "TrialEmulation") %in% unlist(spec$needs))) { if (!on) registerS3method("as.character", "formula", get("as.character.formula", asNamespace("formula.tools")), envir = baseenv()) }
    else if (on) rm(list = "as.character.formula", envir = tb) }
  # Start every run from the same search path, so that a package attached by an earlier method cannot
  # mask a function this one uses. The result then matches the shown code run in a fresh R session.
  if (is.null(.E$base_search)) .E$base_search <- search()
  for (a in setdiff(grep("^package:", search(), value = TRUE), .E$base_search)) try(suppressWarnings(detach(a, character.only = TRUE, force = TRUE)), silent = TRUE)
  for (k in unlist(spec$pkgs)) suppressPackageStartupMessages(library(k, character.only = TRUE))
}

reads_dates <- function(spec) { if (is.null(.E$dates[[spec$id]])) .E$dates[[spec$id]] <- any(grepl("as\\.(Date|POSIXct)|explore_prepare|day_of", deparse(spec$fn))); .E$dates[[spec$id]] }
run_method <- function(id, params, dataset = NULL, seed = NULL, save = TRUE, dry = FALSE) {
  spec <- .E$methods[[id]]
  if (is.null(spec)) fail("Unknown method: ", id)
  .E$needs_now <- unlist(spec$needs)
  p <- clean_params(spec, params %||% list())
  for (n in intersect(c("new", "names_to", "values_to"), names(p))) if (isTRUE(spec$transform) && has(p[[n]])) { typed <- p[[n]]; p[[n]] <- safe_names(typed)
    if (p[[n]] != typed && p[[n]] %in% names(.E$data[[dataset]]$df)) fail("The name \"", typed, "\" would become ", p[[n]], ", which is already a variable in this dataset. Choose another name.") }
  df <- if (isTRUE(spec$data)) get_df(dataset) else NULL
  if (isTRUE(spec$data)) for (ps in spec$params) if (ps$type %in% c("variable", "variables")) {
    bad <- setdiff(unlist(p[[ps$name]]), names(df))
    if (length(bad)) fail("Variable not in the dataset: ", paste(bad, collapse = ", "))
  }
  pre <- character(); pre_notes <- list(); need <- .at_least[[id]]
  for (n in names(need)) if (length(unlist(p[[n]])) < need[[n]]) fail(sprintf("Choose at least %s %s.", c("one", "two", "three")[need[[n]]], c(preds = "predictors", items = "items")[[n]]))
  if (isTRUE(spec$data)) {
    if (!nrow(df) && spec$studio != "Data") fail("This dataset has no rows.")
    # A variable cannot play two parts in one model: the outcome is not also a predictor, nor is follow-up time.
    roles <- c(outcome = "the outcome", y = "the outcome", time = "the follow-up time", start = "the start time", event = "the event indicator",
               exposure = "the exposure", treat = "the exposure", status = "the event indicator", cases = "the case count", count = "the count")
    single <- Filter(function(ps) identical(ps$type, "variable") && ps$name %in% names(roles) && has(p[[ps$name]]), spec$params)
    for (ps in spec$params) if (identical(ps$type, "variables") && !isTRUE(spec$transform) && !isTRUE(ps$overlap)) for (s1 in single) if (p[[s1$name]] %in% unlist(p[[ps$name]]))
      fail(sprintf("%s is %s, so it cannot also be chosen under \"%s\". Untick it there and run again.", p[[s1$name]], roles[[s1$name]], ps$label))
    # A yes/no variable stored as text can stand where a number is expected: it becomes 1 for the chosen value and 0 for the other.
    for (ps in spec$params) if (identical(ps$type, "variable") && identical(ps$kind, "numeric") && ps$name %in% c("outcome", "treat", "exposure", "mediator") && has(p[[ps$name]])) {
      v <- df[[p[[ps$name]]]]; u <- unique(stats::na.omit(as.character(v)))
      if (!is.numeric(v) && !is.logical(v) && length(u) == 2) {
        ev <- params[[paste0(ps$name, "__event")]]; ev <- if (has(ev) && ev %in% u) as.character(ev) else pick_level(v)
        line <- sprintf("df$%s <- as.integer(as.character(df$%s) == %s)  # 1 = %s, 0 = %s", bt(p[[ps$name]]), bt(p[[ps$name]]), q(ev), ev, setdiff(u, ev))
        df <- run_code(line, df)$df; pre <- c(pre, line)
        pre_notes[[length(pre_notes) + 1]] <- finding("info", "Yes/no variable stored as text", sprintf("%s was turned into a number for this analysis: %s = 1 and %s = 0. Estimates describe %s.", p[[ps$name]], ev, setdiff(u, ev), ev))
      }
    }
  }
  gaps <- vapply(unlist(p[.no_gaps[[id]]]), function(v) if (v %in% names(df)) sum(is.na(df[[v]])) else 0L, 1L); gaps <- gaps[gaps > 0]
  if (length(gaps)) fail("Some values are missing: ", paste(sprintf("%s (%d)", unlist(p[.no_gaps[[id]]])[match(names(gaps), names(unlist(p[.no_gaps[[id]]])))], gaps), collapse = ", "), ". This method needs every value in these variables. Fill the gaps, or take those rows out in Data, Apply eligibility criteria, and say so in your report.")
  # A method that works with dates refuses text that could be misread; a variable that only looks like a date elsewhere is left alone.
  if (isTRUE(spec$data) && spec$studio != "Data" && reads_dates(spec)) for (ps in spec$params) if (identical(ps$type, "variable") && has(p[[ps$name]])) need_date(df[[p[[ps$name]]]], p[[ps$name]])
  seed <- as.integer(seed %||% 20261226L); .E$code_warnings <- character()
  miss <- setdiff(unlist(spec$needs), installed_now())
  if (length(miss)) fail("NEEDS_PACKAGES ", paste(miss, collapse = ","), "\nThis method needs ", if (length(miss) == 1) "a free add-on" else "free add-ons", " for R that ", if (length(miss) == 1) "is" else "are", " not here yet: ", paste(miss, collapse = ", "), ".")
  fresh_search(spec)
  if (isTRUE(spec$stochastic)) set.seed(seed)
  if (isTRUE(spec$data) && !isTRUE(spec$transform)) { ready <- prepare_predictors(spec, p, df); p <- ready$p; df <- ready$df; pre <- c(pre, ready$pre); pre_notes <- c(pre_notes, ready$notes) }
  .E$stage <- "before"; .E$labels_for <- df; on.exit(.E$labels_for <- NULL)
  if (dry) {  # the code this form would run, taken at the moment the method hands it over
    on.exit(.E$dry <- NULL, add = TRUE); code <- callCC(function(k) { .E$dry <- k; spec$fn(p, df); "" }); .E$dry <- NULL
    return(list(code = paste(c(if (length(spec$pkgs)) paste0("library(", unlist(spec$pkgs), ")"), pre, if (isTRUE(spec$stochastic)) sprintf("set.seed(%d)", seed), code), collapse = "\n"), language = "R")) }
  warns <- character()
  r <- withCallingHandlers(tryCatch(spec$fn(p, df), packageNotFoundError = function(e)
      fail("NEEDS_PACKAGES ", e$package, "\nThis method needs a free add-on for R that is not here yet: ", e$package, "."),
      error = function(e) if (inherits(e, "epi_fail")) stop(e) else explain_error(e, spec, p, df)),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  head <- c(if (length(spec$pkgs)) paste0("library(", unlist(spec$pkgs), ")"),
            if (isTRUE(spec$data)) sprintf("# df is the dataset %s as prepared in the Data workspace", q(dataset)),
            pre, if (isTRUE(spec$stochastic)) sprintf("set.seed(%d)", seed))
  if (any(vapply(r$review, function(f) grepl("^(Events per variable|Sample size)", f$finding %||% ""), TRUE))) pre_notes <- Filter(function(f) f$finding != "Too many predictors for the data", pre_notes)
  if (length(pre_notes)) r$review <- c(pre_notes, r$review)
  r$review <- c(r$review, warned_findings(.E$code_warnings, unlist(lapply(r$review, function(f) paste(f$finding, f$assessment)))))
  r$review <- review_all(spec, p, df, r)
  r <- label_result(r, df, if (!is.null(df)) used_vars(spec, p, df))
  r$code <- paste(c(head, r$code), collapse = "\n")
  r$warnings <- as.list(unique(warns))
  r$method <- id; r$title <- spec$title; r$studio <- spec$studio; r$simulated <- if (isTRUE(spec$data) && is_simulated(dataset)) TRUE
  r$validated <- spec$validated; r$packages <- lapply(intersect(unlist(spec$needs), installed_now()), function(k)
    list(name = k, version = as.character(utils::packageVersion(k)), tested = tested_version(k)))
  if (isTRUE(spec$transform)) {
    if (is.null(r$df)) fail("Transformation produced no data.")
    add_step(dataset, r$code_step %||% r$code, r$df, label = r$label %||% spec$title)
    r$df <- NULL; r$transformed <- TRUE
    return(r)
  }
  r$df <- NULL
  if (isTRUE(save)) {
    .E$counter <- .E$counter + 1L
    aid <- sprintf("a%04d", .E$counter)
    for (ps in spec$params) if (identical(ps$type, "secret")) params[[ps$name]] <- NULL  # never keep passwords or tokens
    .E$analyses[[aid]] <- list(id = aid, method = id, title = spec$title, studio = spec$studio, params = params,
      dataset = dataset, data_version = if (isTRUE(spec$data)) .E$data[[dataset]]$version else NULL, others = other_versions(id, params),
      seed = seed, time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), result = r, note = "", made_with = ENGINE_VERSION)
    .E$analyses[[aid]] <- track_objects(.E$analyses[[aid]])
    r$analysis_id <- aid
  }
  r
}

handle <- function(req) {
  p <- req$params %||% list()
  if (startsWith(req$method, "inqerio.")) return(inq_handle(req$method, p))
  switch(req$method,
    "ping" = list(ok = TRUE, r = R.version.string),
    "packages.refresh" = { .E$installed <- NULL; list(ok = TRUE) },
    "methods.list" = lapply(unname(.E$methods), method_public),
    "methods.run" = run_method(p$id, p$params, p$dataset, p$seed, save = !identical(p$save, FALSE)),
    "data.import" = data_import(p$path, p$name, p$options),
    "source.import" = source_import(p),
    "source.replace" = source_replace(p),
    "source.info" = source_info(p$name),
    "source.odbc" = source_odbc(p),
    "data.example" = open_example(p$id),
    "data.examples" = data_examples(),
    "methods.code" = run_method(p$id, p$params, p$dataset, dry = TRUE),
    "methods.guides" = .E$guide[grep("^py\\.", names(.E$guide))],
    "methods.example" = method_example(p$id),
    "lessons.list" = lessons_list(),
    "lessons.run" = lesson_run(p$id, p$step),
    "data.list" = data_list(),
    "data.page" = data_page(p$name, p$offset %||% 0, p$limit %||% 200),
    "data.vars" = var_meta(get_df(p$name)),
    "data.steps" = data_steps(p$name),
    "data.checked" = data_checked(p$name),
    "data.undo" = data_undo(p$name, p$index),
    "data.remove" = { .E$data[[p$name]] <- NULL; data_list() },
    "data.export" = data_export(p$name, p$path),
    "analyses.list" = analyses_list(),
    "analyses.put" = analyses_put(p),
    "analyses.get" = analyses_get(p$id),
    "analyses.remove" = { .E$analyses[[p$id]] <- NULL; analyses_list() },
    "analyses.note" = { .E$analyses[[p$id]]$note <- p$note; TRUE },
    "analyses.rerun" = analyses_rerun(p$id),
    "project.new" = { .E$data <- list(); .E$analyses <- list(); .E$counter <- 0L; .E$inqerio <- NULL; .E$table_style <- NULL; TRUE },
    "project.keep" = project_keep(p$dir, isTRUE(p$all)),
    "project.resume" = project_resume(p$dir),
    "project.size" = length(.E$data) + length(.E$analyses) + length(.E$inqerio$sent) + length(.E$inqerio$received),
    "project.save" = project_save(p$path, p$extra),
    "project.share" = project_save(p$path, p$extra, include = p$include %||% list(), ids = p$ids, note = p$note, kind = "package"),
    "project.export_objects" = project_export_objects(p$path, p$ids),
    "analyses.verify" = analyses_verify(p$id, p$result),
    "analyses.replace" = analyses_replace(p$id, p$result),
    "analyses.order" = { k <- unlist(p$ids); k <- c(intersect(k, names(.E$analyses)), setdiff(names(.E$analyses), k)); .E$analyses <- .E$analyses[k]; TRUE },
    "analyses.set" = { if (is.null(.E$analyses[[p$id]])) fail("Analysis not found."); if (has(p$title)) .E$analyses[[p$id]]$title <- as.character(p$title); if (!is.null(p$include)) .E$analyses[[p$id]]$include <- isTRUE(p$include); TRUE },
    "analyses.interpret" = analyses_interpret(p$id, p$text, p$approved),
    "analyses.raw" = { a <- .E$analyses[[p$id]]; list(method = a$method, params = a$params, dataset = a$dataset, seed = a$seed, engine = a$engine %||% "R") },
    "data.attach" = data_attach(p$name, p$from),
    "project.load" = project_load(p$path),
    "project.script" = list(script = project_script()),
    "project.export_repro" = project_export_repro(p$path, p$include),
    "report.styles" = report_styles(),
    "report.style" = table_style_set(p$id),
    "report.tables" = report_tables(p$id),
    "report.table_title" = table_title_set(p$id, p$table, p$title),
    "project.report" = project_report(p$path, p$ids, p$format %||% "html", isTRUE(p$paper)),
    "console.eval" = console_eval(p$code, p$dataset),
    "session.info" = session_info(),
    "extensions.list" = extensions_list(),
    "explore.guess" = explore_guess(p$name),
    "explore.prepare" = explore_prepare(p$name, p$setup),
    "explore.outline" = explore_outline(p$setup, p$areas),
    "explore.layer" = explore_layer(p$name),
    "explore.base" = explore_base(p$box),
    "explore.rows" = explore_rows(p$name, p$rows, p$all),
    "explore.export" = explore_export(p$name, p$rows, p$path, p$all),
    fail("Unknown request: ", req$method))
}

serve <- function(port, token) {
  con <- socketConnection("127.0.0.1", port = as.integer(port), server = FALSE, blocking = TRUE,
                          open = "r+b", timeout = 60 * 60 * 24 * 365, encoding = "UTF-8")
  on.exit(close(con))
  writeLines(toJSON(list(hello = token), auto_unbox = TRUE), con)
  repeat {
    line <- readLines(con, n = 1, warn = FALSE, encoding = "UTF-8")
    if (length(line) == 0) break
    if (!nzchar(line)) next
    req <- tryCatch(fromJSON(line, simplifyVector = FALSE), error = function(e) NULL)
    if (is.null(req)) next
    out <- answer(req)
    js <- tryCatch(toJSON(out, auto_unbox = TRUE, null = "null", na = "null", digits = NA, force = TRUE),
                   error = function(e) toJSON(list(id = req$id, ok = FALSE,
                     error = paste("Could not encode the result:", conditionMessage(e))), auto_unbox = TRUE))
    writeLines(js, con)
  }
}

if (length(.args) >= 3) serve(.args[2], .args[3])
