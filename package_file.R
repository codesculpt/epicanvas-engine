# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# The .epicanvas file: one format for saved projects and for packages shared with other people.
# It is a zip with a JSON manifest, CSV data and JSON results. Nothing in it is an R object, so opening
# a file never builds or runs R code. Steps and analyses are only replayed when the user asks for it.
FORMAT_VERSION <- 2L
MAX_ENTRIES <- 5000L; MAX_BYTES <- 4e9

# ---- data as text, without losing precision
num_text <- function(v) {
  out <- rep(NA_character_, length(v)); ok <- !is.na(v)
  s <- format(v[ok], digits = 15, trim = TRUE, scientific = NA, drop0trailing = TRUE); s <- vapply(v[ok], function(x) sprintf("%.15g", x), "")
  bad <- suppressWarnings(as.numeric(s)) != v[ok]; bad[is.na(bad)] <- TRUE
  s[bad] <- sprintf("%a", v[ok][bad]); out[ok] <- s
  out[is.nan(v)] <- "NaN"; out
}
col_out <- function(v) {
  sc <- list(class = "character")
  if (is.factor(v)) { sc <- list(class = if (is.ordered(v)) "ordered" else "factor", levels = as.list(levels(v))); x <- as.character(v) }
  else if (inherits(v, "Date")) { sc$class <- "Date"; x <- as.character(v) }
  else if (inherits(v, "POSIXct")) { sc <- list(class = "POSIXct", tz = attr(v, "tzone")[1] %||% "UTC"); x <- num_text(as.numeric(v)) }
  else if (is.logical(v)) { sc$class <- "logical"; x <- as.character(v) }
  else if (is.integer(v)) { sc$class <- "integer"; x <- as.character(v) }
  else if (is.numeric(v)) { sc$class <- "numeric"; x <- num_text(as.numeric(v)) }
  else x <- as.character(v)
  if (has(attr(v, "label"))) sc$label <- as.character(attr(v, "label"))[1]
  list(schema = sc, text = x)
}
col_in <- function(x, sc) {
  v <- switch(sc$class %||% "character", factor = factor(x, levels = unlist(sc$levels)), ordered = factor(x, levels = unlist(sc$levels), ordered = TRUE),
    Date = as.Date(x), POSIXct = as.POSIXct(as.numeric(x), origin = "1970-01-01", tz = sc$tz %||% "UTC"), logical = as.logical(x), integer = as.integer(x), numeric = as.numeric(x), x)
  if (has(sc$label)) attr(v, "label") <- sc$label
  v
}
frame_schema <- function(df) lapply(names(df), function(n) c(list(name = n), col_out(df[[n]][0])$schema))
frame_write <- function(df, file) {
  cols <- lapply(df, col_out)
  # A missing value is an empty unquoted field; an empty text is a quoted empty field.
  esc1 <- function(x) { y <- paste0("\"", gsub("\"", "\"\"", enc2utf8(x), fixed = TRUE), "\""); y[is.na(x)] <- ""; y }
  con <- file(file, "wb"); on.exit(close(con))
  writeLines(paste(esc1(names(df)), collapse = ","), con, sep = "\n", useBytes = TRUE)
  if (nrow(df)) writeLines(do.call(paste, c(lapply(cols, function(k) esc1(k$text)), sep = ",")), con, sep = "\n", useBytes = TRUE)
  Map(function(n, k) c(list(name = n), k$schema), names(df), cols) |> unname()
}
frame_read <- function(file, schema) {
  force(file); if (!length(schema)) fail("This file is incomplete. Copy or download it again, or ask the sender for a new copy.")
  names_ <- vapply(schema, function(s) s$name, "")
  d <- if (length(schema)) data.table::fread(file, header = TRUE, colClasses = "character", na.strings = NULL, quote = "\"", encoding = "UTF-8", data.table = FALSE, blank.lines.skip = FALSE, strip.white = FALSE) else data.frame()
  raw_missing <- frame_missing(file, length(schema), nrow(d))
  out <- lapply(seq_along(schema), function(j) { x <- gsub("\"\"", "\"", d[[j]], fixed = TRUE); Encoding(x) <- "UTF-8"; x[raw_missing[, j]] <- NA_character_; col_in(x, schema[[j]]) })
  names(out) <- names_; as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE, optional = TRUE)
}
# Which fields were left empty without quotes: those are the missing values.
frame_missing <- function(file, p, n) {
  if (!n) return(matrix(FALSE, 0, p))
  b <- readBin(file, "raw", file.info(file)$size); q <- b == as.raw(34L); inq <- cumsum(q) %% 2L == 1L
  sep <- which((b == as.raw(44L) | b == as.raw(10L)) & !inq); start <- c(1L, utils::head(sep, -1L) + 1L)
  m <- matrix(sep == start, ncol = p, byrow = TRUE); m[-1, , drop = FALSE]
}

# ---- tables and figures keep an identity and a version, so a reader can tell when one has changed
md5_text <- function(x) { f <- tempfile(); on.exit(unlink(f)); con <- file(f, "wb"); writeLines(enc2utf8(x), con, useBytes = TRUE); close(con); unname(tools::md5sum(f)) }
block_hash <- function(b) md5_text(as.character(toJSON(b[intersect(names(b), c("title", "columns", "rows", "notes", "svg", "text"))], auto_unbox = TRUE, null = "null", digits = NA)))
track_objects <- function(a) {
  old <- a$objects %||% list(); new <- list(); k <- c(table = 0L, plot = 0L)
  for (b in a$result$blocks) if (b$type %in% names(k)) {
    k[b$type] <- k[b$type] + 1L; id <- sprintf("%s-%s-%d", a$id, if (b$type == "plot") "figure" else "table", k[[b$type]]); h <- block_hash(b); o <- old[[id]]
    new[[id]] <- if (is.null(o)) list(id = id, kind = if (b$type == "plot") "figure" else "table", title = b$title %||% "", version = 1L, hash = h, changed = a$time)
      else if (!identical(o$hash, h)) list(id = id, kind = o$kind, title = b$title %||% "", version = as.integer(o$version) + 1L, hash = h, changed = a$time) else o
  }
  # What a person wrote describes particular numbers. When they change, the text is held back until that person has checked it.
  if (length(old) && isTRUE(a$approved) && !identical(lapply(old, `[[`, "hash"), lapply(new, `[[`, "hash"))) a$approved <- FALSE
  a$objects <- new; a
}

# ---- writing
project_save <- function(path, extra = NULL, include = NULL, ids = NULL, note = NULL, kind = "project") {
  dir <- tempfile("epicanvas_"); dir.create(file.path(dir, "data"), recursive = TRUE); on.exit(unlink(dir, recursive = TRUE))
  include <- if (is.null(include)) names(.E$data) else unlist(include); keep <- if (is.null(ids)) names(.E$analyses) else intersect(names(.E$analyses), unlist(ids))
  sets <- list(); i <- 0L
  for (n in names(.E$data)) { d <- .E$data[[n]]; i <- i + 1L; with <- n %in% include && !isTRUE(d$absent)
    e <- list(name = n, included = with, version = d$version, made_with = d$made_with, rows = nrow(d$df), source = source_out(d$source, shared = kind != "project"),
              steps = lapply(d$steps, function(s) list(label = s$label, code = s$code)))
    if (with) { e$raw_file <- sprintf("data/%03d-raw.csv", i); e$raw_columns <- frame_write(d$raw, file.path(dir, e$raw_file))
      if (length(d$steps)) { e$file <- sprintf("data/%03d-prepared.csv", i); e$columns <- frame_write(d$df, file.path(dir, e$file)) } else { e$file <- e$raw_file; e$columns <- e$raw_columns } }
    else { bare <- function(sc) lapply(sc, function(s) s[c("name", "class")]); e$rows <- NULL; e$raw_columns <- bare(d$raw_columns %||% frame_schema(d$raw)); e$columns <- bare(frame_schema(d$df)) }
    sets[[i]] <- e }
  js <- function(x, file) { con <- file(file.path(dir, file), "wb"); on.exit(close(con)); writeLines(enc2utf8(as.character(toJSON(x, auto_unbox = TRUE, null = "null", digits = NA, pretty = TRUE))), con, useBytes = TRUE) }
  js(unname(lapply(.E$analyses[keep], function(a) { a$result$df <- NULL; a })), "analyses.json")
  js(list(format = "epicanvas", format_version = FORMAT_VERSION, kind = kind, created = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"), r_version = as.character(getRversion()),
          note = note %||% "", table_style = .E$table_style, counter = .E$counter, datasets = sets, extra = extra %||% "",
          inqerio = if (identical(kind, "project")) .E$inqerio), "manifest.json")
  tmp <- tempfile(fileext = ".zip"); zip::zip(tmp, files = list.files(dir, recursive = TRUE), root = dir)
  # Written beside the target first, so a failed save never damages the file that is already there.
  part <- paste0(path, ".part"); if (!file.copy(tmp, part, overwrite = TRUE)) fail("The file could not be saved in ", dirname(path), ". Choose another folder, such as Documents."); unlink(tmp)
  if (file.exists(path)) unlink(path); if (!file.rename(part, path)) fail(path, " could not be saved. If the file is open in another program, close it there, or choose another name.")
  list(path = path)
}

# ---- reading
package_unpack <- function(path) {
  ls <- tryCatch(zip::zip_list(path), error = function(e) fail("This file is damaged or is not an Epicanvas file. If someone sent it, ask for a new copy."))
  if (nrow(ls) > MAX_ENTRIES || sum(as.numeric(ls$uncompressed_size)) > MAX_BYTES) fail("This file is larger than Epicanvas will open.")
  ok <- grepl("^(manifest\\.json|analyses\\.json|data/[0-9]{3,}-(raw|prepared)\\.csv)$", ls$filename)
  if (!"manifest.json" %in% ls$filename) fail("This is not an Epicanvas file.")
  if (anyDuplicated(ls$filename)) fail("This file was changed outside Epicanvas, so it was not opened. Ask the sender for a new copy.")
  dir <- tempfile("open_"); dir.create(dir); zip::unzip(path, files = ls$filename[ok], exdir = dir, junkpaths = FALSE); dir
}
read_json <- function(f) fromJSON(paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n"), simplifyVector = FALSE)
safe_file <- function(dir, f) { if (!is.character(f) || !grepl("^data/[0-9]{3,}-(raw|prepared)\\.csv$", f) || !file.exists(file.path(dir, f))) fail("This file is incomplete: part of the data is missing. Copy or download it again, or ask the sender for a new copy."); file.path(dir, f) }
empty_frame <- function(schema) { d <- lapply(schema, function(s) col_in(character(), s)); names(d) <- vapply(schema, function(s) s$name, ""); as.data.frame(d, stringsAsFactors = FALSE, check.names = FALSE, optional = TRUE) }

# Names from a file become parts of file names when results are exported, so they may not contain a path.
plain_name <- function(x) is.character(x) && length(x) == 1 && !is.na(x) && nzchar(x) && !grepl("[/\\\\:*?\"<>|[:cntrl:]]|^\\.+$", x)
project_load <- function(path) {
  # A folder is what the app hands over after recovering a project from the first test version.
  if (dir.exists(path)) dir <- path else {
    magic <- readBin(path, "raw", 2L)
    if (!identical(magic, as.raw(c(0x50, 0x4b)))) fail("This is not an Epicanvas file.")
    dir <- package_unpack(path); on.exit(unlink(dir, recursive = TRUE)) }
  m <- read_json(file.path(dir, "manifest.json"))
  if (!identical(m$format, "epicanvas")) fail("This is not an Epicanvas file.")
  if ((m$format_version %||% 0L) > FORMAT_VERSION) fail("This file was made with a newer version of Epicanvas. Update Epicanvas to open it.")
  if (!all(vapply(m$datasets, function(e) plain_name(e$name), TRUE))) fail("This file has a dataset with a name that cannot be used, so it was not opened.")
  data <- list()
  for (e in m$datasets) { raw <- if (isTRUE(e$included)) frame_read(safe_file(dir, e$raw_file), e$raw_columns) else empty_frame(e$raw_columns)
    df <- if (!isTRUE(e$included)) empty_frame(e$columns) else if (identical(e$file, e$raw_file)) raw else frame_read(safe_file(dir, e$file), e$columns)
    data[[e$name]] <- list(raw = raw, df = df, steps = e$steps %||% list(), version = as.integer(e$version %||% 1L), source = source_in(e$source), absent = if (!isTRUE(e$included)) TRUE, raw_columns = e$raw_columns, made_with = e$made_with) }
  an <- if (file.exists(file.path(dir, "analyses.json"))) read_json(file.path(dir, "analyses.json")) else list()
  an <- Filter(function(a) is.character(a$id) && length(a$id) == 1 && grepl("^[A-Za-z0-9_-]{1,40}$", a$id) && is.list(a$result) && is.list(a$result$blocks), an)
  names(an) <- vapply(an, function(a) a$id, ""); an <- lapply(an, function(a) { a$seed <- as.integer(a$seed %||% 20261226L); a$data_version <- if (!is.null(a$data_version)) as.integer(a$data_version); a$objects <- if (length(a$objects)) stats::setNames(a$objects, vapply(a$objects, function(o) o$id, "")) else NULL; a })
  .E$data <- data; .E$analyses <- an; .E$counter <- as.integer(m$counter %||% length(an)); .E$inqerio <- if (identical(m$kind %||% "project", "project")) m$inqerio
  .E$table_style <- if (is.character(m$table_style) && length(m$table_style) == 1 && !is.null(STYLES[[m$table_style]])) m$table_style
  c(list(datasets = data_list(), analyses = analyses_list(), extra = m$extra), project_about(m))
}
project_about <- function(m) {
  used <- list(); for (a in .E$analyses) for (k in a$result$packages) used[[paste(k$name)]] <- k$version
  pk <- lapply(names(used), function(n) { have <- tryCatch(as.character(utils::packageVersion(n)), error = function(e) NULL)
    list(name = n, made_with = used[[n]], have = have, state = if (is.null(have)) "missing" else if (package_version(have) == package_version(used[[n]])) "same" else "different") })
  list(kind = m$kind %||% "project", note = m$note %||% "", created = m$created, r_version = m$r_version, packages = pk,
       absent = as.list(names(Filter(function(d) isTRUE(d$absent), .E$data))), has_code = length(.E$analyses) > 0 || any(vapply(.E$data, function(d) length(d$steps) > 0, TRUE)))
}

# Gives a dataset that came without its data to the analyses that need it.
data_attach <- function(name, from) {
  d <- .E$data[[name]]; s <- .E$data[[from]]; if (is.null(d) || is.null(s)) fail("Choose the dataset to use.")
  want <- d$raw_columns; have <- s$raw
  # A package from an earlier version may use the names as they were in the file, before import made them simpler.
  asked <- vapply(want, function(w) w$name, ""); easy <- safe_names(asked); was <- vapply(have, function(v) as.character(attr(v, "label") %||% "")[1], "")
  for (i in which(!asked %in% names(have))) { k <- which(was == asked[i]); if (length(k) != 1) k <- which(names(have) == easy[i]); if (length(k) == 1 && !names(have)[k] %in% asked) names(have)[k] <- asked[i] }
  miss <- setdiff(vapply(want, function(w) w$name, ""), names(have))
  if (length(miss)) fail("The chosen dataset lacks ", if (length(miss) == 1) "a variable" else "variables", " this package needs: ", paste(miss, collapse = ", "), ".")
  num <- c("numeric", "integer", "logical"); diff <- vapply(want, function(w) { k <- class(have[[w$name]])[1]; !(k == w$class || (k %in% num && w$class %in% num) || (k %in% c("character", "factor", "ordered") && w$class %in% c("character", "factor", "ordered"))) }, TRUE)
  if (any(diff)) fail("These variables are of another type than in the package: ", paste(vapply(want[diff], function(w) sprintf("%s should be %s", w$name, w$class), ""), collapse = "; "), ". Change their type under Data, Prepare first.")
  .E$data[[name]] <- list(raw = have, df = replay(have, d$steps), steps = d$steps, version = next_version(name, d), source = s$source, made_with = s$made_with)
  if (!identical(from, name)) .E$data[[from]] <- NULL
  data_summary(name)
}

# ---- does a new run give the stored numbers?
# The size of the last digit shown, so that the same number written with fewer digits does not count as different.
last_digit <- function(x) { m <- regmatches(x, regexec("^[^0-9]*[0-9,]*(?:\\.([0-9]*))?(?:[eE]([-+]?[0-9]+))?", x, perl = TRUE)); vapply(m, function(z) if (length(z) < 3) 0 else 10^((if (nzchar(z[3])) as.numeric(z[3]) else 0) - nchar(z[2])), 1) }
as_number <- function(x) suppressWarnings(as.numeric(gsub("[<>,%]", "", x)))
# Compares the numbers of two runs. Tables are matched by title and columns by name, so a newer version of Epicanvas
# that adds a table or words a label differently does not count as a different result.
compare_results <- function(old, new) {
  tb <- function(r) Filter(function(b) identical(b$type, "table"), r$blocks); a <- tb(old); b <- tb(new); title <- function(t) tolower(trimws(t$title %||% "")); diffs <- character(); lost <- character(); n <- 0L; left <- seq_along(b)
  col <- function(t, j) vapply(t$rows, function(r) { z <- if (length(r) >= j) r[[j]]; if (is.null(z) || !length(z)) "" else as.character(z)[1] }, "")
  for (t in a) { k <- left[vapply(b[left], function(x) identical(title(x), title(t)), TRUE)][1]; name <- if (nzchar(t$title %||% "")) t$title else "A table"
    if (is.na(k)) { lost <- c(lost, name); next }; left <- setdiff(left, k); u <- b[[k]]
    if (length(t$rows) != length(u$rows)) { diffs <- c(diffs, sprintf("%s has %d rows instead of %d", name, length(u$rows), length(t$rows))); next }
    ca <- tolower(unlist(t$columns)); cb <- tolower(unlist(u$columns)); bad <- 0L; seen <- 0L; eg <- NULL
    for (i in seq_along(ca)) { m <- match(ca[i], cb); if (is.na(m)) { if (length(ca) == length(cb) && !cb[i] %in% ca) m <- i else next }
      x <- col(t, i); y <- col(u, m); nx <- as_number(x); ny <- as_number(y); num <- !is.na(nx) | !is.na(ny); seen <- seen + sum(num)
      off <- num & (is.na(nx) | is.na(ny) | abs(nx - ny) > pmax(1e-6 * pmax(1, abs(nx)), 0.500001 * pmax(last_digit(x), last_digit(y)))) & x != y; bad <- bad + sum(off); if (any(off) && is.null(eg)) eg <- c(x[which(off)[1]], y[which(off)[1]]) }
    n <- n + seen; if (bad) diffs <- c(diffs, sprintf("%s: %d of %d numbers differ, for example %s before and %s now", name, bad, seen, eg[1], eg[2])) }
  note <- if (length(lost)) sprintf("Not in this version of the method, so not compared: %s", paste(lost, collapse = ", "))
  list(state = if (length(diffs)) "differs" else if (n == 0 && length(a)) "failed" else "matches", cells = n, detail = paste(c(diffs, if (!length(diffs) && n == 0 && length(a)) "There were no numbers to compare", note), collapse = ". "))
}
analyses_verify <- function(id, result = NULL) {
  a <- .E$analyses[[id]]; if (is.null(a)) fail("Analysis not found.")
  r <- tryCatch(if (is.null(result)) run_method(a$method, a$params, a$dataset, a$seed, save = FALSE) else label_result(result, if (has(a$dataset)) get_df(a$dataset)), error = function(e) e)
  c(list(id = id, title = a$title), if (inherits(r, "error")) list(state = "failed", cells = 0L, detail = sub("^NEEDS_PACKAGES [^\n]*\n", "", conditionMessage(r))) else compare_results(a$result, r))
}
analyses_replace <- function(id, result) {
  a <- .E$analyses[[id]]; if (is.null(a)) fail("Analysis not found.")
  a$result <- label_result(result, if (has(a$dataset)) get_df(a$dataset)); a$made_with <- ENGINE_VERSION; a$time <- format(Sys.time(), "%Y-%m-%d %H:%M:%S"); a$data_version <- if (!is.null(a$dataset)) .E$data[[a$dataset]]$version else NULL; a$others <- other_versions(a$method, a$params)
  .E$analyses[[id]] <- track_objects(a); analyses_get(id)
}
# Text a person writes or keeps is approved by that. Files from before 1.0.4 can hold text that was never approved; it waits to be checked like text whose numbers changed.
analyses_interpret <- function(id, text) {
  if (is.null(.E$analyses[[id]])) fail("Analysis not found.")
  .E$analyses[[id]]$interpretation <- text %||% ""; .E$analyses[[id]]$approved <- nzchar(trimws(text %||% "")); TRUE
}

# ---- tables and figures as files
block_matrix <- function(b) { m <- do.call(rbind, lapply(b$rows, function(x) vapply(x, function(z) if (is.null(z)) "" else as.character(z), ""))); if (is.null(m)) m <- matrix("", 0, length(b$columns)); colnames(m) <- unlist(b$columns); m }
write_objects <- function(dir, ids, docx = TRUE) {
  dir.create(file.path(dir, "tables"), recursive = TRUE, showWarnings = FALSE); dir.create(file.path(dir, "figures"), showWarnings = FALSE); out <- list(); styled <- if (!is.null(table_style())) styled_tables(ids)
  for (id in ids) { a <- track_objects(.E$analyses[[id]]); .E$analyses[[id]] <- a; k <- c(table = 0L, plot = 0L)
    for (i in seq_along(a$result$blocks)) if ((b <- a$result$blocks[[i]])$type %in% names(k)) { k[b$type] <- k[b$type] + 1L; oid <- sprintf("%s-%s-%d", id, if (b$type == "plot") "figure" else "table", k[[b$type]]); o <- a$objects[[oid]]; notes <- paste(unlist(b$notes), collapse = " ")
      files <- if (b$type == "table") { utils::write.csv(block_matrix(b), file.path(dir, "tables", paste0(oid, ".csv")), row.names = FALSE, fileEncoding = "UTF-8"); f <- list(csv = paste0("tables/", oid, ".csv"))
          if (docx && requireNamespace("flextable", quietly = TRUE) && !is.null(t <- styled[[id]][[i]])) { print(ts_docx(officer::read_docx(), t), target = file.path(dir, "tables", paste0(oid, ".docx"))); f$docx <- paste0("tables/", oid, ".docx") }
          else if (docx && requireNamespace("flextable", quietly = TRUE) && length(b$rows)) { d <- as.data.frame(block_matrix(b), stringsAsFactors = FALSE); names(d) <- make.unique(colnames(block_matrix(b))); ft <- flextable::autofit(flextable::theme_booktabs(flextable::flextable(d)))
            dc <- officer::read_docx(); if (has(b$title)) dc <- officer::body_add_par(dc, b$title); dc <- flextable::body_add_flextable(dc, ft); if (nzchar(notes)) dc <- officer::body_add_par(dc, notes); print(dc, target = file.path(dir, "tables", paste0(oid, ".docx"))); f$docx <- paste0("tables/", oid, ".docx") }
          f } else { con <- file(file.path(dir, "figures", paste0(oid, ".svg")), "wb"); writeLines(enc2utf8(b$svg), con, useBytes = TRUE); close(con); f <- list(svg = paste0("figures/", oid, ".svg"))
          if (requireNamespace("rsvg", quietly = TRUE)) { rsvg::rsvg_png(charToRaw(enc2utf8(b$svg)), file.path(dir, "figures", paste0(oid, ".png")), width = 2100); f$png <- paste0("figures/", oid, ".png") }
          f }
      out[[length(out) + 1]] <- list(id = oid, analysis = id, kind = o$kind, title = b$title %||% "", notes = notes, version = o$version, hash = o$hash, changed = o$changed, files = files) } }
  out
}
project_export_objects <- function(path, ids = NULL) {
  dir <- tempfile("objects_"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE)); o <- write_objects(dir, unlist(ids) %||% names(.E$analyses))
  utils::write.csv(do.call(rbind, lapply(o, function(x) data.frame(id = x$id, kind = x$kind, title = x$title, version = x$version, changed = x$changed))), file.path(dir, "index.csv"), row.names = FALSE)
  if (file.exists(path)) unlink(path); zip::zip(path, files = list.files(dir, recursive = TRUE), root = dir); list(path = path, objects = length(o))
}

# ---- references of the packages used, as BibTeX
bib_for <- function(pkgs) unlist(lapply(pkgs, function(k) tryCatch({ b <- utils::toBibtex(utils::citation(k)); x <- paste(b, collapse = "\n"); n <- 0L
  parts <- strsplit(x, "\n(?=@)", perl = TRUE)[[1]]; vapply(seq_along(parts), function(i) sub("^(\\s*@[A-Za-z]+\\{)[^,]*,", sprintf("\\1%s%s,", k, if (i > 1) paste0("-", i) else ""), parts[i]), "") }, error = function(e) NULL)))
