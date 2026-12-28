# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Data that arrive through a connection in the desktop app. The app downloads the data to a temporary file
# and hands it over here with the type of each column. The source, the choices made and the time are kept with
# the dataset, so that the same import can be repeated. No password or token is part of any of this.

source_column <- function(v, type) {
  v[!nzchar(v)] <- NA_character_; ok <- !is.na(v)
  keep <- function(x) if (any(is.na(x) & ok)) v else x   # a value that does not fit the type leaves the column as text
  switch(type %||% "text",
    number = { x <- suppressWarnings(as.numeric(v)); if (any(abs(x) >= 2^53 & grepl("^[-+]?[0-9]+$", v), na.rm = TRUE)) return(v)   # a longer whole number would lose its last digits
      if (any(is.nan(x) & ok & !tolower(v) %in% "nan")) v else { x[is.nan(x)] <- NA; if (any(is.na(x) & ok & !tolower(v) %in% "nan")) v else x } },
    bool = { l <- tolower(v); x <- ifelse(l %in% c("true", "t", "1"), TRUE, ifelse(l %in% c("false", "f", "0"), FALSE, NA)); keep(x) },
    date = keep(as.Date(v, format = "%Y-%m-%d")),
    datetime = { s <- sub("(Z|[+]00(:?00)?)$", "", sub("T", " ", v, fixed = TRUE)); x <- as.POSIXct(strptime(s, "%Y-%m-%d %H:%M:%OS", tz = "UTC")); short <- is.na(x) & ok
      if (any(short)) x[short] <- as.POSIXct(strptime(s[short], "%Y-%m-%d %H:%M", tz = "UTC")); keep(x) },
    v)
}
# Everything is read as text first. Identifiers keep their zeros, and a country code such as NA (Namibia) stays a value.
source_table <- function(path, types) {
  cut <- function(w) if (grepl("^(Stopped early|Discarded)", conditionMessage(w))) fail("Nothing was imported, because not every line that the source sent could be read. The first line that did not fit: ", clip(conditionMessage(w)))
  d <- if (requireNamespace("data.table", quietly = TRUE)) as.data.frame(withCallingHandlers(data.table::fread(path, colClasses = "character", na.strings = NULL, encoding = "UTF-8", header = TRUE, sep = ",", check.names = FALSE, strip.white = FALSE), warning = cut))
       else utils::read.csv(path, colClasses = "character", na.strings = character(), encoding = "UTF-8", check.names = FALSE)
  if (doubled_quotes(d)) d[] <- lapply(d, gsub, pattern = '""', replacement = '"', fixed = TRUE)
  for (n in names(d)) d[[n]] <- source_column(d[[n]], types[[n]])
  d
}
source_read <- function(p) {
  types <- p$types; ext <- tolower(p$ext)
  d <- if (length(types)) source_table(p$path, types) else if (ext == "rds") tidy_df(readRDS(p$path)) else { r <- read_any(p$path, list(sheet = p$sheet)); r$df }
  if (!nrow(d) || !ncol(d)) fail("The source returned no rows.")
  list(df = d, notes = if (!length(types) && ext != "rds") r$notes)
}
source_label <- function(p) paste0(p$label, ", fetched ", substr(p$origin$fetched, 1, 10), " ", substr(p$origin$fetched, 12, 16), " UTC")
source_notes <- function(p, d, said = NULL) c(lapply(unlist(p$origin$notes), function(x) list(title = "About this source", text = x)), said, if (length(p$types) || p$ext == "rds") Filter(function(n) n$title != "Missing values", import_notes(d, "source")) else import_notes(d, p$ext))

source_import <- function(p) {
  got <- source_read(p); z <- with_safe_names(got$df); d <- z$df
  nm <- make.names(gsub("[^[:alnum:]_.]+", "_", p$name)); if (!is.null(.E$data[[nm]])) nm <- utils::tail(make.unique(c(names(.E$data), nm)), 1)
  out <- set_data(nm, d, source = list(label = source_label(p), origin = p$origin)); out$import_notes <- c(source_notes(p, d, got$notes), names_note(z)); out
}
# Fetches again: the raw data are swapped and every preparation step is replayed on them. If a step no longer
# fits the new data, nothing changes. If the data are identical, analyses stay up to date.
source_replace <- function(p) {
  old <- .E$data[[p$name]]; if (is.null(old)) fail("Dataset not found: ", p$name)
  got <- source_read(p); d <- got$df; if (identical(names(old$raw), safe_names(names(old$raw)))) d <- with_safe_names(d)$df
  same <- isTRUE(all.equal(old$raw, d, tolerance = 0, check.attributes = TRUE)); new <- old
  new$source <- list(label = source_label(p), origin = p$origin); new$made_with <- ENGINE_VERSION
  gone <- setdiff(names(old$raw), names(d)); added <- setdiff(names(d), names(old$raw))
  if (!same) {
    new$raw <- d
    new$df <- tryCatch(replay(d, old$steps), error = function(e) fail("The new data do not fit a preparation step of this dataset, so nothing was changed. ", conditionMessage(e), if (length(gone)) paste0(" Columns that are no longer in the source: ", paste(gone, collapse = ", "), ".")))
    new$version <- next_version(p$name, old); new$seen <- NULL
  }
  .E$data[[p$name]] <- new; out <- data_summary(p$name); out$import_notes <- source_notes(p, d, got$notes)
  out$refresh <- list(changed = !same, rows_before = nrow(old$raw), rows_now = nrow(d), added = as.list(added), gone = as.list(gone),
    out_of_date = sum(vapply(.E$analyses, function(a) identical(a$dataset, p$name) && is_stale(a), TRUE)))
  out
}
source_info <- function(name) { s <- .E$data[[name]]$source; if (is.null(s$origin)) return(NULL); c(s$origin, list(label = s$label)) }

# What a saved file says about where a dataset came from. A shared file leaves out the name of the connection,
# which can hold a person's e-mail address.
source_out <- function(s, shared) {
  if (is.null(s$origin)) return(list(label = basename(as.character(s$label %||% ""))))
  o <- s$origin; if (shared) o[c("connection", "connection_name")] <- NULL; list(label = s$label, origin = o)
}
source_in <- function(s) list(label = gsub("[\r\n]+", " ", as.character(s$label %||% "")[1]), origin = if (is.list(s$origin) && is.character(s$origin$kind)) s$origin)

# Databases reached through an ODBC driver. The connection string is used for this call and not kept.
source_odbc <- function(p) {
  for (k in c("DBI", "odbc")) if (!requireNamespace(k, quietly = TRUE)) fail("NEEDS_PACKAGES DBI,odbc\nThis source needs free add-ons for R that are not here yet: DBI and odbc.")
  con <- DBI::dbConnect(odbc::odbc(), .connection_string = p$connection, timeout = 20); on.exit(DBI::dbDisconnect(con))
  dbms <- tryCatch(as.character(DBI::dbGetInfo(con)$dbms.name), error = function(e) ""); if (!has(p$sql)) return(list(dbms = dbms))
  begun <- tryCatch({ DBI::dbBegin(con); TRUE }, error = function(e) FALSE); if (begun) on.exit(try(DBI::dbRollback(con), silent = TRUE), add = TRUE, after = FALSE)
  said <- function(e) { m <- conditionMessage(e); x <- regmatches(m, regexpr("ERROR:[^\n]*", m)); fail("The database said: ", if (length(x)) sub(";$", "", sub("^ERROR: *", "", x)) else m) }
  rs <- tryCatch(DBI::dbSendQuery(con, p$sql), error = said); d <- tryCatch(DBI::dbFetch(rs, n = p$limit), finally = try(DBI::dbClearResult(rs), silent = TRUE), error = said)
  if (!nrow(d)) fail("The query ran but returned no rows.")
  names(d) <- make.unique(names(d), sep = "_"); d <- d[, !vapply(d, is.list, TRUE), drop = FALSE]; saveRDS(d, p$path); list(dbms = dbms, cut = nrow(d) >= p$limit)
}
