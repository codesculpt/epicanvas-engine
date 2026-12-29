# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Saved analyses, project files, reproducibility export, reports, console.

is_stale <- function(a) !is.null(a$dataset) && !is.null(a$data_version) &&
  (is.null(.E$data[[a$dataset]]) || .E$data[[a$dataset]]$version != a$data_version || any(vapply(names(a$others), function(n) !identical(as.integer(.E$data[[n]]$version), as.integer(a$others[[n]])), TRUE)))
# The state of the other datasets that an analysis read, such as the map of the case explorer.
other_versions <- function(method, params) { n <- unlist(lapply(Filter(function(ps) identical(ps$type, "dataset"), .E$methods[[method]]$params), function(ps) unlist(params[[ps$name]]))); n <- intersect(n, names(.E$data)); if (length(n)) lapply(.E$data[n], function(d) d$version) }
# The analysis remembers it, because the dataset can be removed or another one can take its name.
on_simulated <- function(a) isTRUE(a$result$simulated) || is_simulated(a$dataset)
data_line <- function(a) if (is.null(a$dataset)) "" else paste0("Dataset: ", a$dataset, ". ", if (on_simulated(a)) "These data are simulated. No real person or place is described. ")
# One line that tells saved analyses of the same method apart: what was studied, by what, in which data.
analysis_detail <- function(a) {
  p <- a$params; one <- function(...) { for (k in c(...)) if (has(p[[k]]) && is.character(unlist(p[[k]]))) return(unlist(p[[k]])); NULL }
  y <- one("outcome", "y", "event", "status", "value", "var", "count", "cases", "vars", "items"); x <- setdiff(one("exposure", "treat", "group", "by", "x", "preds"), y)
  some <- function(v) if (length(v) > 2) sprintf("%s and %d more", v[1], length(v) - 1L) else paste(v, collapse = ", ")
  if (is.null(a$dataset)) "" else paste0(if (length(y)) some(y), if (length(y) && length(x)) " by ", if (length(x)) some(x), "")
}
analyses_list <- function() lapply(unname(.E$analyses), function(a)
  list(id = a$id, method = a$method, title = a$title, studio = a$studio, dataset = a$dataset, detail = analysis_detail(a), time = a$time,
       stale = is_stale(a), corrected = !is.null(corrected_since(a)), check_text = nzchar(trimws(a$interpretation %||% "")) && !isTRUE(a$approved), note = a$note, include = !identical(a$include, FALSE), warnings = length(a$result$warnings),
       issues = sum(vapply(a$result$review, function(f) f$level != "info", logical(1)))))
analyses_get <- function(id) {
  a <- .E$analyses[[id]]; if (is.null(a)) fail("Analysis not found.")
  r <- a$result; r$analysis_id <- id; r$stale <- is_stale(a); r$corrected <- corrected_since(a); r$check_data <- if (has(a$dataset) && !is.null(corrected_data(.E$data[[a$dataset]]))) TRUE; r$params <- a$params; r$dataset <- a$dataset; r$simulated <- on_simulated(a)
  r$note <- a$note; r$written <- a$interpretation; r$approved <- isTRUE(a$approved); r$time <- a$time; r$seed <- a$seed
  r
}
analyses_rerun <- function(id) {
  a <- .E$analyses[[id]]; if (is.null(a)) fail("Analysis not found.")
  if (identical(a$engine, "Python")) fail("Open this analysis and choose Run in its form. It uses Python, which works that way only.")
  r <- run_method(a$method, a$params, a$dataset, a$seed, save = FALSE)
  a$result <- r; a$made_with <- ENGINE_VERSION; a$time <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  a$data_version <- if (!is.null(a$dataset)) .E$data[[a$dataset]]$version else NULL; a$others <- other_versions(a$method, a$params)
  .E$analyses[[id]] <- track_objects(a)
  analyses_get(id)
}

# Stores a result computed by another engine (Python) as a saved analysis in this project.
analyses_put <- function(p) {
  p$result <- label_result(p$result, if (has(p$dataset)) get_df(p$dataset)); p$result$simulated <- if (is_simulated(p$dataset)) TRUE
  .E$counter <- .E$counter + 1L
  aid <- sprintf("a%04d", .E$counter)
  .E$analyses[[aid]] <- list(id = aid, method = p$method, title = p$title, studio = p$studio, params = p$params, dataset = p$dataset,
    data_version = if (has(p$dataset)) .E$data[[p$dataset]]$version else NULL, seed = as.integer(p$seed %||% 20261226L),
    time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), result = p$result, note = "", engine = "Python", made_with = ENGINE_VERSION)
  .E$analyses[[aid]] <- track_objects(.E$analyses[[aid]])
  list(id = aid, result = p$result)
}

# The working copy of the open project, in a private temporary folder of this app. Datasets are written only when
# they changed; analyses each time. The next R process reads it when this one was stopped or failed.
# `all` adds what was made in the console, for a process that is about to be replaced on purpose.
project_keep <- function(dir, all = FALSE) {
  if (!dir.exists(dir)) return(FALSE)
  put <- function(x, f) { t <- file.path(dir, "part"); saveRDS(x, t, compress = FALSE); file.rename(t, file.path(dir, f)) }
  index <- list(); kept <- .E$kept %||% list(); i <- .E$keep_n %||% 0L
  for (n in names(.E$data)) { d <- .E$data[[n]]; tag <- list(d$version, d$steps, d$source, d$absent, length(d$raw), nrow(d$raw), names(d$seen))
    if (!identical(kept[[n]]$tag, tag) || !file.exists(file.path(dir, kept[[n]]$file))) { i <- i + 1L; kept[[n]] <- list(tag = tag, file = sprintf("d%05d.rds", i)); put(d, kept[[n]]$file) }
    index[[n]] <- kept[[n]]$file }
  .E$kept <- kept[names(index)]; .E$keep_n <- i
  put(list(data = index, analyses = .E$analyses, counter = .E$counter, n = i, inqerio = .E$inqerio, table_style = .E$table_style), "project.rds")
  if (all) tryCatch(put(list(made = as.list(.console, all.names = TRUE), attached = setdiff(grep("^package:", search(), value = TRUE), .E$base_search %||% search())), "console.rds"), error = function(e) NULL)
  unlink(setdiff(list.files(dir, "^d[0-9]+\\.rds$", full.names = TRUE), file.path(dir, unlist(index)))); TRUE
}
project_resume <- function(dir) {
  k <- file.path(dir, "console.rds"); if (file.exists(k)) { tryCatch({ x <- readRDS(k); list2env(x$made, .console); if (is.null(.E$base_search)) .E$base_search <- search()
    for (a in rev(x$attached)) suppressWarnings(suppressPackageStartupMessages(try(library(sub("^package:", "", a), character.only = TRUE), silent = TRUE))) }, error = function(e) NULL); unlink(k) }
  f <- file.path(dir, "project.rds"); if (!file.exists(f)) return(FALSE)
  p <- readRDS(f); .E$data <- lapply(p$data, function(x) readRDS(file.path(dir, x))); .E$analyses <- p$analyses; .E$counter <- p$counter; .E$keep_n <- p$n; .E$inqerio <- p$inqerio; .E$table_style <- p$table_style; TRUE
}

project_script <- function(data_dir = "data") {
  out <- c("# Reproducibility script", paste("# Generated", format(Sys.time())), paste("#", R.version.string), "")
  # A dataset that is merged into another one comes first.
  needs <- lapply(.E$data, function(d) { code <- paste(vapply(d$steps, function(s) s$code, ""), collapse = "\n"); Filter(function(o) grepl(sprintf("datasets[[%s]]", q(o)), code, fixed = TRUE), names(.E$data)) })
  sets <- character(); visit <- function(n, from) { if (n %in% c(sets, from)) return(); for (o in needs[[n]]) visit(o, c(from, n)); sets <<- c(sets, n) }; for (n in names(.E$data)) visit(n, character())
  if (length(sets)) out <- c(out, "datasets <- list()", "")
  for (n in sets) {
    d <- .E$data[[n]]
    out <- c(out, sprintf("## Dataset: %s (%s)", n, d$source$label),
             sprintf("df <- readRDS(file.path(%s, %s))", q(data_dir), q(paste0(n, ".rds"))))
    for (s in d$steps) out <- c(out, paste("#", s$label), s$code)
    out <- c(out, sprintf("datasets[[%s]] <- df", q(n)), "")
  }
  for (a in .E$analyses) {
    out <- c(out, sprintf("## %s: %s (%s)%s%s", a$id, a$title, a$time, if (is_stale(a)) "  [results are out of date]" else "", if (nzchar(corrected_line(a))) "  [saved numbers may be wrong: run again]" else ""),
             if (!is.null(a$dataset)) sprintf("df <- datasets[[%s]]", q(a$dataset)),
             if (nzchar(a$note %||% "")) paste("# Note:", a$note), a$result$code, "for (x in intersect(c(\"fit\", \"out\", \"result\"), ls())) print(get(x))", "rm(list = intersect(c(\"fit\", \"out\", \"result\"), ls()))", "")
  }
  paste(out, collapse = "\n")
}

session_info <- function() {
  ip <- as.data.frame(utils::installed.packages()[, c("Package", "Version", "License")], stringsAsFactors = FALSE)
  used <- unique(unlist(lapply(.E$methods, function(m) unlist(m$pkgs))))
  list(r = R.version.string, platform = R.version$platform,
       packages = lapply(sort(used), function(k) list(name = k, version = ip$Version[ip$Package == k][1],
                                                      license = ip$License[ip$Package == k][1])))
}

project_export_repro <- function(path, include = NULL) {
  include <- if (is.null(include)) names(.E$data) else unlist(include)
  dir <- file.path(tempdir(), paste0("repro_", as.integer(Sys.time())))
  dir.create(file.path(dir, "data"), recursive = TRUE)
  for (n in intersect(names(.E$data), include)) {
    if (isTRUE(.E$data[[n]]$absent)) next
    saveRDS(.E$data[[n]]$raw, file.path(dir, "data", paste0(n, ".rds")))
    utils::write.csv(.E$data[[n]]$raw, file.path(dir, "data", paste0(n, ".csv")), row.names = FALSE, na = "")
  }
  writeLines(project_script("data"), file.path(dir, "analysis.R"))
  si <- session_info()
  utils::write.csv(do.call(rbind, lapply(si$packages, as.data.frame)), file.path(dir, "packages.csv"), row.names = FALSE)
  writeLines(c(si$r, si$platform, "", utils::capture.output(print(utils::sessionInfo()))), file.path(dir, "session.txt"))
  writeLines(toJSON(lapply(unname(.E$analyses), function(a) list(id = a$id, method = a$method, title = a$title,
    dataset = a$dataset, params = a$params, seed = a$seed, time = a$time, note = a$note, stale = is_stale(a),
    warnings = a$result$warnings, review = a$result$review)), auto_unbox = TRUE, pretty = TRUE, null = "null"),
    file.path(dir, "analyses.json"))
  held <- setdiff(names(.E$data), include); kern <- any(vapply(.E$analyses, function(a) grepl("EPI_KERNEL", a$result$code %||% "", fixed = TRUE), TRUE))
  writeLines(c("Reproducibility package", "", if (length(held)) c(paste("Data left out by the author:", paste(held, collapse = ", ")), "Put a file with the same variables in data/ before running analysis.R.", ""),
    if (kern) c("The agent-based simulation runs in Epicanvas's own simulation engine. To repeat it, open the project in Epicanvas; the rest runs in R alone.", ""), "analysis.R    every preparation step and analysis, in order",
    "data/         the raw datasets as imported (.rds and .csv)", "analyses.json settings, seeds, notes and review findings",
    "packages.csv  R packages and versions used", "session.txt   R session details", "",
    "Run analysis.R with this folder as the working directory."), file.path(dir, "README.txt"))
  if (file.exists(path)) unlink(path)
  zip::zip(path, files = list.files(dir, recursive = TRUE), root = dir)
  list(path = path, files = length(list.files(dir, recursive = TRUE)))
}

esc <- function(x) { x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE); gsub(">", "&gt;", x, fixed = TRUE) }
block_html <- function(b) {
  h <- if (has(b$title)) sprintf("<h3>%s</h3>", esc(b$title)) else ""
  if (b$type == "table") {
    th <- paste0("<th>", esc(unlist(b$columns)), "</th>", collapse = "")
    tr <- paste(vapply(b$rows, function(r) paste0("<tr>", paste0("<td>", esc(as.character(unlist(lapply(r, function(x) x %||% "")))), "</td>", collapse = ""), "</tr>"), ""), collapse = "\n")
    paste0(h, "<table><thead><tr>", th, "</tr></thead><tbody>", tr, "</tbody></table>",
           if (has(b$notes)) sprintf("<p class='note'>%s</p>", esc(paste(unlist(b$notes), collapse = " "))) else "")
  } else if (b$type == "plot") paste0(h, "<div class='plot'><img alt='", gsub("'", "&#39;", esc(b$title %||% "Figure"), fixed = TRUE), "' src='data:image/svg+xml;base64,", gsub("\n", "", jsonlite::base64_enc(charToRaw(enc2utf8(b$svg))), fixed = TRUE), "'></div>")  # as a picture: a drawing from someone else's file cannot run a script
  else paste0(h, "<p>", gsub("\n", "<br>", esc(b$text)), "</p>")
}
# Word report: one section per analysis, tables in a plain three-line journal style, plots as images.
# Headings for the report: two runs of one method are told apart by what they studied, then by number.
report_titles <- function(ids) {
  t <- vapply(ids, function(id) .E$analyses[[id]]$title, ""); same <- t %in% t[duplicated(t)]
  d <- vapply(ids, function(id) analysis_detail(.E$analyses[[id]]), "")
  t <- ifelse(same & nzchar(d), paste0(t, ": ", d), t)
  k <- stats::ave(seq_along(t), t, FUN = seq_along); stats::setNames(ifelse(k > 1, sprintf("%s (%d)", t, k), t), ids)
}
report_docx <- function(path, ids) {
  for (k in c("officer", "flextable", "rsvg")) if (!requireNamespace(k, quietly = TRUE)) fail("NEEDS_PACKAGES officer,flextable,rsvg\nA Word report needs three free add-ons for R that are not here yet: officer, flextable and rsvg.")
  doc <- officer::read_docx(); doc <- officer::body_add_par(doc, "Analysis report", style = "heading 1")
  doc <- officer::body_add_par(doc, paste0(R.version.string, ". Generated ", format(Sys.time(), "%Y-%m-%d %H:%M"), "."), style = "Normal")
  tmp <- character(); titles <- report_titles(ids); styled <- if (!is.null(table_style())) styled_tables(ids)
  for (id in ids) { a <- .E$analyses[[id]]; r <- a$result
    doc <- officer::body_add_par(doc, titles[[id]], style = "heading 2")
    doc <- officer::body_add_par(doc, paste0(data_line(a), "Run ", a$time, ". Seed ", a$seed, ".", if (is_stale(a)) " These results are out of date: the data changed after the run." else "", corrected_line(a)), style = "Normal")
    if (nzchar(a$note %||% "")) doc <- officer::body_add_par(doc, paste("Note.", a$note), style = "Normal")
    if (isTRUE(a$approved)) doc <- officer::body_add_par(doc, a$interpretation, style = "Normal")
    for (i in seq_along(r$blocks)) { b <- r$blocks[[i]]
      if (!is.null(t <- styled[[id]][[i]])) { doc <- ts_docx(doc, t); next }
      if (has(b$title)) doc <- officer::body_add_par(doc, b$title, style = "heading 3")
      if (b$type == "table") {
        m <- do.call(rbind, lapply(b$rows, function(x) vapply(x, function(z) if (is.null(z)) "" else as.character(z), "")))
        if (is.null(m)) next
        d <- as.data.frame(m, stringsAsFactors = FALSE); names(d) <- make.unique(unlist(b$columns))
        ft <- flextable::flextable(d); ft <- flextable::theme_booktabs(ft); ft <- flextable::fontsize(ft, size = 9, part = "all"); ft <- flextable::autofit(ft); ft <- flextable::fit_to_width(ft, 6.5)
        doc <- flextable::body_add_flextable(doc, ft)
        if (has(b$notes)) doc <- officer::body_add_par(doc, paste(unlist(b$notes), collapse = " "), style = "Normal")
      } else if (b$type == "plot" && has(b$svg)) {
        f <- tempfile(fileext = ".png"); tmp <- c(tmp, f); rsvg::rsvg_png(charToRaw(b$svg), f, width = 1600)
        dm <- as.numeric(regmatches(b$svg, regexec("width='([0-9.]+)pt' height='([0-9.]+)pt'", b$svg))[[1]][2:3]); if (anyNA(dm)) dm <- c(504, 331)
        w <- min(6.5, dm[1] / 72); doc <- officer::body_add_img(doc, f, width = w, height = w * dm[2] / dm[1])
      } else if (has(b$text)) for (ln in strsplit(b$text, "\n")[[1]]) doc <- officer::body_add_par(doc, ln, style = "Normal")
    }
    if (length(r$review)) { doc <- officer::body_add_par(doc, "Methods review", style = "heading 3")
      for (f in r$review) doc <- officer::body_add_par(doc, paste0(f$finding, ". ", f$assessment), style = "Normal") }
  }
  print(doc, target = path); unlink(tmp)
}
# Quarto source: the same analyses as runnable code, so the report can be rebuilt from the data.
report_qmd <- function(path, ids) {
  ddir <- paste0(tools::file_path_sans_ext(path), "_data"); dir.create(ddir, showWarnings = FALSE)
  out <- c("---", "title: \"Analysis report\"", "toc: true", sprintf("date: \"%s\"", Sys.Date()), "format:", "  html:", "    embed-resources: true", "  docx: default", "execute:", "  warning: false", "  message: false", "---", "",
           sprintf("Written by Epicanvas with %s. Render with Quarto (`quarto render %s`). The data are in the folder `%s`.", R.version.string, basename(path), basename(ddir)), "")
  done <- character(); titles <- report_titles(ids); styled <- if (!is.null(table_style())) styled_tables(ids)
  if (!is.null(styled)) out <- c(out, sprintf("Finished tables are in the style of %s, as they were when this file was written. The code above each one makes the numbers again.", table_style()$name), "", "```{=html}", paste0("<style>", TS_CSS, "</style>"), "```", "")
  for (id in ids) { a <- .E$analyses[[id]]; r <- a$result
    out <- c(out, paste("##", titles[[id]]), "", if (on_simulated(a)) c(data_line(a), ""))
    if (nzchar(a$note %||% "")) out <- c(out, a$note, "")
    if (isTRUE(a$approved)) out <- c(out, a$interpretation, "")
    if (!is.null(a$dataset) && !is.null(.E$data[[a$dataset]])) {
      if (!(a$dataset %in% done)) { saveRDS(.E$data[[a$dataset]]$df, file.path(ddir, paste0(a$dataset, ".rds"))); done <- c(done, a$dataset) }
      out <- c(out, "```{r}", sprintf("df <- readRDS(file.path(%s, %s))", q(basename(ddir)), q(paste0(a$dataset, ".rds"))), "```", "")
    }
    if (identical(a$engine, "Python")) out <- c(out, "```{python}", "#| eval: false", r$code %||% "", "```", "")
    else out <- c(out, "```{r}", r$code %||% "", "```", "")
    for (t in styled[[id]]) if (!is.null(t)) out <- c(out, ts_quarto(t))
    if (length(r$review)) out <- c(out, "**Methods review**", "", paste0("- **", vapply(r$review, function(f) f$finding, ""), ".** ", vapply(r$review, function(f) f$assessment, "")), "")
  }
  writeLines(out, path, useBytes = TRUE)
}
project_report <- function(path, ids = NULL, format = "html", paper = FALSE) { # paper: the web page that the app prints to PDF
  ids <- unlist(ids) %||% names(.E$analyses)
  ext <- tolower(tools::file_ext(path))
  if (ext == "docx") { report_docx(path, ids); return(list(path = path, analyses = length(ids))) }
  if (ext == "qmd") { report_qmd(path, ids); return(list(path = path, analyses = length(ids))) }
  titles <- report_titles(ids); styled <- if (!is.null(table_style())) styled_tables(ids)
  body <- vapply(ids, function(id) {
    a <- .E$analyses[[id]]; r <- a$result
    paste0("<section id='", id, "'><h2>", esc(titles[[id]]), "</h2><p class='meta'>", esc(paste0(data_line(a), "Run ", a$time,
      ". Seed ", a$seed, ".", if (is_stale(a)) " These results are out of date: the data changed after the run." else "", corrected_line(a))), "</p>",
      if (nzchar(a$note %||% "")) paste0("<p><b>Note.</b> ", esc(a$note), "</p>") else "", if (isTRUE(a$approved)) paste0("<p>", gsub("\n", "<br>", esc(a$interpretation)), "</p>") else "",
      paste(vapply(seq_along(r$blocks), function(i) if (is.null(t <- styled[[id]][[i]])) block_html(r$blocks[[i]]) else ts_html(t), ""), collapse = "\n"),
      if (length(r$review)) paste0("<h3>Methods review</h3><ul>", paste0("<li><b>", esc(vapply(r$review, function(f) f$finding, "")), ".</b> ",
        esc(vapply(r$review, function(f) f$assessment, "")), "</li>", collapse = ""), "</ul>") else "",
      "<details><summary>R code</summary><pre>", esc(r$code %||% ""), "</pre></details></section>")
  }, "")
  html <- paste0("<!doctype html><html><head><meta charset='utf-8'><title>Analysis report</title><style>",
    "body{font:14px/1.5 Segoe UI,Helvetica,Arial,sans-serif;max-width:900px;margin:40px auto;padding:0 20px;color:#1b1f24}",
    "h1,h2,h3{font-family:Segoe UI,Helvetica,Arial,sans-serif}h2{border-top:1px solid #ccc;padding-top:18px;margin-top:32px}",
    "table{border-collapse:collapse;margin:8px 0;font:13px Segoe UI,Arial,sans-serif}",
    "th{border-top:2px solid #222;border-bottom:1px solid #222;padding:4px 10px;text-align:left}",
    "td{padding:3px 10px}tbody tr:last-child td{border-bottom:2px solid #222}",
    ".note,.meta{color:#555;font-size:12px}pre{background:#f4f5f7;padding:10px;overflow:auto;font-size:12px}.plot img{max-width:100%;height:auto}nav ol{columns:2;padding-left:22px}nav a{color:#1a5fb4;text-decoration:none}",
    if (!is.null(styled)) TS_CSS, if (isTRUE(paper)) "@page{margin:20mm}body{max-width:none;margin:0;padding:0}h2,h3{break-after:avoid}.jt-cap{break-after:avoid}details{display:none}.plot{break-inside:avoid}",
    "</style></head><body><h1>Analysis report</h1><p class='meta'>", esc(R.version.string), ". Generated ", format(Sys.time()), ".</p>",
    if (length(ids) > 2) paste0("<nav><h3>Contents</h3><ol>", paste0("<li><a href='#", ids, "'>", esc(titles), "</a></li>", collapse = ""), "</ol></nav>") else "",
    paste(body, collapse = "\n"), "</body></html>")
  writeLines(html, path, useBytes = TRUE)
  list(path = path, analyses = length(ids))
}

.console <- new.env(parent = globalenv())
console_eval <- function(code, dataset = NULL) {
  if (has(dataset) && !is.null(.E$data[[dataset]])) assign("df", .E$data[[dataset]]$df, envir = .console)
  s <- svglite::svgstring(width = 7, height = 4.6)
  made <- character()
  out <- tryCatch(utils::capture.output({
    exprs <- parse(text = code)
    for (e in exprs) { r <- withVisible(eval(e, envir = .console)); if (r$visible) print(r$value); if (is.call(e) && as.character(e[[1]])[1] %in% c("<-", "=") && is.symbol(e[[2]])) made <- union(made, as.character(e[[2]])) }
  }), error = function(e) paste("Error:", conditionMessage(e)))
  grDevices::dev.off()
  svg <- paste(s(), collapse = "\n")
  drawn <- length(gregexpr("<(path|line|rect|circle|text|polyline|polygon)", svg)[[1]]) > 2
  list(output = paste(out, collapse = "\n"), svg = if (drawn) svg else NULL, made = as.list(setdiff(made, "df")))
}
