# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Datasets: import, paging, the transformation log, examples.
# The raw data are never changed. Every preparation step is R code that is
# replayed on the raw data, so that the working data can always be rebuilt.

too_long <- function(v) any(abs(suppressWarnings(as.numeric(v))) >= 2^53, na.rm = TRUE)
tidy_df <- function(d) {
  d <- as.data.frame(d, stringsAsFactors = FALSE, check.names = FALSE)
  for (n in names(d)) {
    v <- d[[n]]
    if (inherits(v, "haven_labelled")) {
      lab <- attr(v, "label")
      v <- if (length(attr(v, "labels")) && length(attr(v, "labels")) >= length(unique(stats::na.omit(v))))
        haven::as_factor(v) else { w <- unclass(v); attributes(w) <- NULL; w }
      attr(v, "label") <- lab
      d[[n]] <- v
    }
    # Above 2^53 neighbouring whole numbers become the same number, so a long identifier is kept as text.
    if (inherits(v, "integer64")) d[[n]] <- if (too_long(v)) as.character(v) else as.numeric(v)
  }
  d
}

# Many R packages fail on column names with spaces or signs, such as "Age (years)". Such names become Age_years when
# the data come in; the original stays with the column as its label.
safe_names <- function(x) {
  n <- as.character(x); bad <- is.na(n) | make.names(n) != n | grepl("[.]{2,}", n) | duplicated(n); if (!any(bad)) return(x)
  y <- gsub("^_+|_+$", "", gsub("[^[:alnum:]._]+|_{2,}", "_", ifelse(is.na(n), "", n))); y <- ifelse(nzchar(y), y, paste0("column_", seq_along(y)))
  y <- ifelse(grepl("^[^[:alpha:].]|^[.][0-9]", y), paste0("x", y), y); y <- ifelse(make.names(y) != y, make.names(paste0(y, "_")), y)
  # A name that was fine keeps its place; only a changed one gives way.
  n[bad] <- y[bad]; o <- order(bad); n[o] <- make.unique(n[o], sep = "_"); n
}
with_safe_names <- function(d) {
  old <- names(d); new <- safe_names(old); names(d) <- new
  for (i in which(new != old)) if (is.null(attr(d[[i]], "label"))) attr(d[[i]], "label") <- old[i]
  list(df = d, was = old[new != old], now = new[new != old])
}
names_note <- function(r) if (length(r$now)) list(list(title = "Column names made simpler", text = sprintf("Names with spaces or signs stop many R packages from working, so %s: %s. The original is kept as the label of the column.", if (length(r$now) == 1) "one was changed" else sprintf("%d were changed", length(r$now)),
  paste0(paste(sprintf("\"%s\" is now %s", utils::head(r$was, 6), utils::head(r$now, 6)), collapse = ", "), if (length(r$now) > 6) sprintf(" and %d more", length(r$now) - 6) else ""))))
NO_VALUE_WORDS <- c("", "NA", "N/A", "n/a", "#N/A", "NULL", ".")
# Runs the code that reads a file and keeps what the reader package said about it.
heard <- function(code) { said <- character(); d <- withCallingHandlers(eval(parse(text = code)), warning = function(w) { said <<- c(said, conditionMessage(w)); invokeRestart("muffleWarning") }); list(d = d, said = said) }
clip <- function(x) { x <- sub("^.*?<<(.*)>>.*$", "\\1", gsub("[\r\n]+", " ", iconv(x, "UTF-8", "UTF-8", sub = "?"))); if (nchar(x) <= 80) x else paste0(substr(x, 1, 80), "...") }
# A text file is used only when every line of it was read. fread stops at the first line that does not fit and says so in a warning.
read_text <- function(path) {
  text <- function(more = "") sprintf("as.data.frame(data.table::fread(%s, na.strings = %s, keepLeadingZeros = TRUE, encoding = %s%s))", q(path), qv(NO_VALUE_WORDS), q(enc), more)
  enc <- "UTF-8"; short <- "^(Stopped early|Discarded)"; more <- ""; r <- heard(text()); notes <- list(); add <- function(title, text) notes[[length(notes) + 1]] <<- list(title = title, text = text)
  # Excel for Windows writes plain CSV files in an older alphabet, in which accented letters differ.
  if (!all(validUTF8(names(r$d))) || any(vapply(r$d, function(v) is.character(v) && !all(validUTF8(v)), TRUE))) { enc <- "Latin-1"; r <- heard(text()) }
  if (any(grepl(short, r$said))) { more <- ", blank.lines.skip = TRUE"; r <- heard(text(more)) }
  long <- names(r$d)[vapply(r$d, function(v) inherits(v, "integer64") && too_long(v), TRUE)]
  if (length(long)) { more <- paste0(more, sprintf(", colClasses = list(character = %s)", qv(long))); r <- heard(text(more)) }
  sep <- if (tolower(tools::file_ext(path)) == "tsv") "\t" else "[,;\t|]"; why <- "Correct the file and import it again. A text value that holds a comma needs quotation marks around it."
  for (w in grep(short, r$said, value = TRUE)) {
    if (startsWith(w, "Stopped")) fail("Nothing was imported, because not every line of this file could be read. ", sub("has 1 values", "has 1 value", sub("^Stopped early on line ([0-9]+)\\. Expected ([0-9]+) fields but found ([0-9]+)\\..*$", "Line \\1 has \\3 values where \\2 were expected", gsub("[\r\n]+", " ", w))), ": \"", clip(w), "\". ", why)
    if (grepl(sep, clip(w))) fail("Nothing was imported, because the last line of this file does not have the same number of values as the others: \"", clip(w), "\". ", why)
    add("Last line left out", sprintf("The last line has a single value, so it was taken for a remark and not for data: %s", clip(w))) }
  # The line with the names must be the line that was used for them, and it must have a name for every value.
  first <- tryCatch({ l <- suppressWarnings(readLines(path, 50, warn = FALSE, skipNul = TRUE)); l[grepl("[^[:space:]]", l, useBytes = TRUE)][1] }, error = function(e) NA_character_); nm <- names(r$d); own <- nm[!grepl("^V[0-9]+$", nm)][1]; at_top <- is.na(first) || is.na(own) || grepl(own, first, fixed = TRUE, useBytes = TRUE)
  if (any(grepl("^Detected [0-9]+ column names but", r$said))) {
    if (nm[1] == "V1" && all(is.na(r$d[[length(nm)]]))) fail("Nothing was imported, because the rows of this file have one value more than there are column names, and the last one is always empty. The names would stand above the wrong columns. Remove the comma at the end of each row, or add one after the column names.")
    if (nm[1] == "V1") add("First column has no name", sprintf("There is one column name fewer than there are columns, so the first column was called V1 and the names were given to the columns after it (%s). Check that they stand above the right values.", paste(utils::head(nm[-1], 4), collapse = ", ")))
    else if (!at_top) fail("Nothing was imported, because the line with the column names could not be told from the data. The first line is \"", clip(first), "\". Its number of values differs from that of the lines below it.")
    else add("Rows shorter than the line with names", "Some rows have fewer values than there are column names. The columns at the end were filled with missing values.")
  } else if (all(grepl("^V[0-9]+$", nm))) add("No column names", "The first line looks like data and not like column names, so the columns were called V1, V2 and so on.")
  else if (!at_top) add("Lines above the table left out", sprintf("The table starts below the first line. What stands above it was not read: %s", clip(first)))
  list(d = r$d, code = text(more), notes = notes)
}
read_excel_file <- function(path, sheet) {
  # The type of a column is decided from all of its rows. By default only the first 1,000 count, and what does not fit is lost.
  code <- sprintf("as.data.frame(readxl::read_excel(%s, sheet = %s, na = %s, guess_max = 1048576))", q(path), if (has(sheet)) q(sheet) else "1", qv(NO_VALUE_WORDS))
  r <- suppressMessages(heard(code)); d <- r$d; notes <- list(); add <- function(title, text) notes[[length(notes) + 1]] <<- list(title = title, text = text)
  odd <- grep("^Expecting", r$said, value = TRUE)
  if (length(odd)) add("Cells that do not fit their column", sprintf("%d %s another kind of value than the rest of the column, starting with cell %s (%s). A date among numbers was read as the day number that Excel uses, such as 45352. Other values that do not fit were read as missing. Correct these cells in Excel and import the file again.", length(odd), if (length(odd) == 1) "cell holds" else "cells hold", sub("^Expecting [a-z]+ in ([A-Z]+[0-9]+).*$", "\\1", odd[1]), sub("^Expecting ([a-z]+) in .*: got (.*)$", "expected: \\1, found: \\2", odd[1])))
  # Dates in a column that also holds text come as day numbers. Only a second look at the cells tells them from other numbers.
  look <- vapply(d, function(v) is.character(v) && any(grepl("^[1-9][0-9]{4}([.][0-9]+)?$", v)), TRUE)
  if (any(look)) { x <- tryCatch(suppressMessages(suppressWarnings(readxl::read_excel(path, sheet = if (has(sheet)) sheet else 1, col_types = ifelse(look, "list", "skip")))), error = function(e) NULL)
    mix <- names(d)[look][vapply(x, function(v) any(vapply(v, inherits, TRUE, "POSIXct")), TRUE)]
    if (length(mix)) add("Dates mixed with text", sprintf("%s: some cells hold a date and others hold text, so the dates were read as the day numbers that Excel uses, such as 45352. Correct the column in Excel and import the file again.", paste(mix, collapse = ", "))) }
  long <- names(d)[vapply(d, function(v) is.numeric(v) && any(abs(v) >= 1e15 & v == round(v), na.rm = TRUE), TRUE)]
  if (length(long)) add("Numbers longer than 15 digits", sprintf("%s: Excel keeps only the first 15 digits of a number and writes zeros for the rest. If these are identifiers, different people may now have the same one. Go back to the source and store the column as text.", paste(long, collapse = ", ")))
  more <- if (!has(sheet)) readxl::excel_sheets(path)
  if (length(more) > 1) add("Only the first sheet was read", sprintf("This file has %d sheets. The sheet \"%s\" was read. The others were not: %s.", length(more), more[1], paste(utils::head(more[-1], 8), collapse = ", ")))
  list(d = d, code = code, notes = notes)
}
read_any <- function(path, options = list()) {
  ext <- tolower(tools::file_ext(path)); notes <- list()
  if (ext %in% c("csv", "tsv", "txt", "xlsx", "xls")) { r <- if (startsWith(ext, "xls")) read_excel_file(path, options$sheet) else read_text(path); d <- r$d; code <- r$code; notes <- r$notes }
  else { code <- switch(ext,
    sav = sprintf("haven::read_sav(%s)", q(path)),
    dta = sprintf("haven::read_dta(%s)", q(path)),
    sas7bdat = sprintf("haven::read_sas(%s)", q(path)),
    xpt = sprintf("haven::read_xpt(%s)", q(path)),
    rds = sprintf("readRDS(%s)", q(path)),
    # Map files: the outlines are kept as text (WKT) in a geometry column, with longitude and latitude of each area's centre.
    geojson = , json = , shp = , gpkg = , kml = sprintf("local({ g <- sf::st_transform(sf::st_make_valid(sf::st_read(%s, quiet = TRUE)), 4326); xy <- suppressWarnings(sf::st_coordinates(sf::st_point_on_surface(sf::st_geometry(g)))); cbind(sf::st_drop_geometry(g), centre_lon = xy[, 1], centre_lat = xy[, 2], geometry = sf::st_as_text(sf::st_geometry(g))) })", q(path)),
    fail("Epicanvas cannot open .", ext, " files. Open the file in the program that made it, save it as CSV or Excel, and import that."))
  d <- eval(parse(text = code)) }
  # fread leaves a quotation mark inside a quoted cell doubled, as it is written in the file.
  if (ext %in% c("csv", "tsv", "txt") && doubled_quotes(d)) { code <- sprintf("local({ d <- %s; d[] <- lapply(d, function(v) if (is.character(v)) gsub('\"\"', '\"', v, fixed = TRUE) else v); d })", code); d <- heard(code)$d }
  list(df = tidy_df(d), code = code, notes = notes)
}
doubled_quotes <- function(d) any(vapply(d, function(v) is.character(v) && any(grepl('""', v, fixed = TRUE)), TRUE))

set_data <- function(name, df, source) {
  # A name can have been used before: by a dataset that was removed, or by one that this replaces. Saved analyses keep the
  # number of the data they ran on, so the same data get the same number again and other data a number not used yet.
  old <- .E$data[[name]]; k <- state_key(list(), df); seen <- old$seen %||% list(); if (!is.null(old)) seen[[state_key(old$steps, old$df)]] <- old$version
  .E$data[[name]] <- list(raw = df, df = df, steps = list(), version = seen[[k]] %||% next_version(name, old), source = source, seen = seen, made_with = ENGINE_VERSION)
  data_summary(name)
}
# A dataset never replaces another one that happens to share its name.
free_name <- function(name) { n <- name; i <- 1L; while (!is.null(.E$data[[n]])) { i <- i + 1L; n <- paste0(name, "_", i) }; n }
data_summary <- function(name) {
  d <- .E$data[[name]]
  list(name = name, rows = nrow(d$df), cols = ncol(d$df), raw_rows = nrow(d$raw), raw_cols = ncol(d$raw), version = d$version, steps = length(d$steps),
       source = d$source$label, absent = isTRUE(d$absent), simulated = is_simulated(name), corrected = corrected_data(d))
}
# Teaching data that nobody was measured for say so in their label, which is kept with the project. Every screen and
# report that shows such data repeats it, so that made-up cases are never taken for real ones.
is_simulated <- function(name) { s <- if (has(name)) .E$data[[name]]$source$label; has(s) && grepl("\\((simulated|made-up practice data)\\)", s) }
data_import <- function(path, name = NULL, options = list()) {
  if (!file.exists(path)) fail("There is no file at ", path, ". It may have been moved or renamed.")
  if (is.na(file.size(path)) || file.size(path) == 0 || (file.size(path) < 100 && all(readBin(path, "raw", 100) %in% as.raw(c(0, 9:13, 32, 0xef, 0xbb, 0xbf, 0xff, 0xfe))))) fail(basename(path), " is empty. If it is in OneDrive or another cloud folder, open it once so that it is downloaded, then import it again.")
  r <- read_any(path, options %||% list())
  name <- name %||% free_name(tools::file_path_sans_ext(basename(path)))
  z <- with_safe_names(r$df); if (length(z$now)) r$code <- sprintf("setNames(%s, %s)", r$code, qv(names(z$df)))
  out <- set_data(name, z$df, list(label = basename(path), code = r$code, path = path))
  out$import_notes <- c(r$notes, import_notes(z$df, tolower(tools::file_ext(path))), names_note(z))
  out
}
# What the import decided, and what in the file deserves a look before analysis. Nothing here changes the data.
import_notes <- function(df, ext = "csv") {
  notes <- list(); add <- function(title, text) notes[[length(notes) + 1]] <<- list(title = title, text = text)
  some <- function(x, n = 6) paste0(paste(utils::head(x, n), collapse = ", "), if (length(x) > n) sprintf(" and %d more", length(x) - n) else "")
  if (!nrow(df)) add("No rows", "The file has column names but no rows below them.")
  empty <- if (nrow(df) && ncol(df) > 1) sum(rowSums(!is.na(df)) == 0) else 0
  if (empty) add("Empty rows", sprintf("%s without any value. They count as rows with missing values. Remove them with Prepare, Apply eligibility criteria.", if (empty == 1) "There is 1 row" else sprintf("There are %d rows", empty)))
  if (ext %in% c("csv", "tsv", "txt", "xlsx", "xls")) add("Missing values", "Blank cells and the entries NA, N/A, n/a, #N/A, NULL and a single full stop were read as missing. Any other code for missing, such as 999 or \"unknown\", is still a real value: recode it in Prepare.")
  ch <- names(df)[vapply(df, function(v) is.character(v) || is.factor(v), TRUE)]
  lead <- Filter(function(n) { v <- stats::na.omit(as.character(df[[n]])); length(v) > 0 && all(grepl("^[0-9]+$", v)) && any(grepl("^0[0-9]", v)) }, ch)
  if (length(lead)) add("Identifiers kept as text", sprintf("%s: the values start with zeros (for example %s), so they were kept as text and the zeros are preserved.", some(lead), as.character(stats::na.omit(df[[lead[1]]]))[1]))
  for (n in ch) { v <- unique(stats::na.omit(as.character(df[[n]]))); if (length(v) < 2 || length(v) > 60) next
    k <- tolower(trimws(v)); dup <- k[duplicated(k)]
    if (length(dup)) add("Same category written in more than one way", sprintf("%s: %s are counted as different categories. Merge them with Prepare, Recode a variable.", n, some(sprintf("\"%s\"", v[k %in% dup]), 4))) }
  dates <- Filter(function(n) { v <- stats::na.omit(as.character(df[[n]])); length(v) > 0 && mean(grepl("^[0-9]{1,2}[/.-][0-9]{1,2}[/.-][0-9]{2,4}$", v)) > 0.9 }, ch)
  if (length(dates)) add("Dates stored as text", sprintf("%s: these look like dates but day and month order cannot be guessed safely, so they were left as text. Convert them with Prepare, Change variable type, and say how they are written.", some(dates)))
  for (n in names(df)[vapply(df, is.numeric, TRUE)]) { v <- stats::na.omit(df[[n]]); if (length(v) < 10) next
    for (s in c(99, 999, 9999, 99999, -9, -99, -999)) if (any(v == s)) { rest <- v[v != s]
      if (length(rest) >= 5 && ((s > 0 && s > max(rest) + 0.5 * diff(range(rest))) || (s < 0 && s < min(rest) - 0.5 * diff(range(rest)))))
        add("Possible code for missing", sprintf("%s: the value %s appears %d times and lies far outside the other values (%s to %s). If it stands for missing, recode it before analysis.", n, s, sum(v == s), fmt_n(min(rest)), fmt_n(max(rest)))) } }
  notes
}
data_list <- function() lapply(names(.E$data), data_summary)

cell <- function(v) {
  if (is.factor(v) || inherits(v, c("Date", "POSIXct"))) v <- as.character(v)
  if (is.numeric(v)) v <- signif(v, 15)   # hides 0.30000000000000004, and keeps every digit of an identifier
  v
}
data_page <- function(name, offset = 0, limit = 200) {
  df <- get_df(name)
  i <- seq_len(nrow(df)); i <- i[i > offset & i <= offset + limit]
  list(columns = as.list(names(df)), total = nrow(df), offset = offset,
       rows = lapply(i, function(r) lapply(df, function(v) { x <- cell(v[r]); if (is.na(x)) NULL else x }) |> unname()))
}
# The version number names a state of the data. Undoing a step returns to the number that state had before, so
# analyses run on it are current again; a new state always gets a number that no saved analysis has used.
next_version <- function(name, d) as.integer(max(0L, unlist(d$seen), d$version, unlist(lapply(.E$analyses, function(a) c(if (identical(a$dataset, name)) a$data_version, a$others[[name]])))) + 1L)
# The same steps can give other data, for example a merge that is redone after the other dataset changed, so the data count too.
state_key <- function(steps, df) paste(if (length(steps)) md5_text(paste(vapply(steps, function(x) x$code, ""), collapse = "\n--\n")) else "raw", rlang::hash(df))
set_steps <- function(name, d, steps, df) {
  seen <- d$seen %||% list(); seen[[state_key(d$steps, d$df)]] <- d$version; k <- state_key(steps, df)
  if (is.null(seen[[k]])) { d$seen <- seen; seen[[k]] <- next_version(name, d) }
  d$steps <- steps; d$df <- df; d$version <- seen[[k]]; d$seen <- seen
  .E$data[[name]] <- d
}
add_step <- function(name, code, df, label) {
  d <- .E$data[[name]]
  set_steps(name, d, c(d$steps, list(list(label = label, code = code))), df)
}
data_steps <- function(name) lapply(.E$data[[name]]$steps, function(s) list(label = s$label, code = s$code))
replay <- function(raw, steps) {
  df <- raw; sets <- lapply(.E$data, function(d) d$df)   # a merge reads the other dataset
  for (s in steps) df <- run_code(s$code, df, list(datasets = sets))$df
  df
}
data_undo <- function(name, index = NULL) {
  d <- .E$data[[name]]
  if (!length(d$steps)) fail("There is no preparation step to remove.")
  index <- as.integer(index %||% length(d$steps))
  steps <- d$steps[-index]
  set_steps(name, d, steps, replay(d$raw, steps))
  data_summary(name)
}
data_export <- function(name, path) {
  df <- get_df(name); ext <- tolower(tools::file_ext(path))
  # Beside a CSV, record the order of each factor's categories so that Python uses the same reference category as R.
  if (ext == "csv") { lv <- lapply(Filter(is.factor, df), function(x) as.list(levels(x)))
    writeLines(jsonlite::toJSON(lv, auto_unbox = TRUE), paste0(path, ".levels.json")) }
  switch(ext, csv = utils::write.csv(df, path, row.names = FALSE, na = ""),
         xlsx = writexl::write_xlsx(df, path), rds = saveRDS(df, path),
         dta = { names(df) <- make.unique(gsub(".", "_", names(df), fixed = TRUE), sep = "_"); haven::write_dta(df, path) },   # Stata allows no dot in a name
          sav = haven::write_sav(df, path),
         fail("Cannot export to .", ext))
  list(path = path)
}

# ---------- example datasets (all shipped inside established R packages) ----------
# Fetches a dataset that a package ships but does not export.
pkg_data <- function(name, pkg) { e <- new.env(); utils::data(list = name, package = pkg, envir = e); e[[name]] }
.examples <- list(
  list(id = "birthwt", label = "Low birth weight risk factors (Hosmer & Lemeshow)", pkg = "MASS",
       code = "transform(MASS::birthwt, race = factor(race, labels = c('white','black','other')), smoke = factor(smoke, labels = c('no','yes')), ht = factor(ht, labels = c('no','yes')), ui = factor(ui, labels = c('no','yes')))",
       use = "Logistic regression, risk ratios, confounding"),
  list(id = "wcgs", label = "Western Collaborative Group Study (cohort, coronary heart disease)", pkg = "faraway",
       code = "{ e <- new.env(); data('wcgs', package = 'faraway', envir = e); d <- e$wcgs; data.frame(id = 2000L + seq_len(nrow(d)), age0 = d$age, height0 = d$height, weight0 = d$weight, sbp0 = d$sdp, dbp0 = d$dbp, chol0 = d$chol, behpat0 = as.integer(d$behave), ncigs0 = d$cigs, dibpat0 = as.integer(d$dibep == 'A'), chd69 = as.integer(d$chd == 'yes'), typechd = d$typechd, time169 = d$timechd, arcus0 = as.integer(d$arcus == 'present')) }", use = "Cohort analysis, stratified analysis"),
  list(id = "oswego", label = "Oswego church supper outbreak (CDC teaching case)", pkg = "epiDisplay",
       code = "{ e <- new.env(); data('Oswego', package = 'epiDisplay', envir = e); d <- e$Oswego; clock <- function(x) sprintf('%02d:%02d', x %/% 100, x %% 100); food <- ifelse(as.matrix(d[, 7:20]), 'Y', 'N'); colnames(food) <- c('baked.ham', 'spinach', 'mashed.potato', 'cabbage.salad', 'jello', 'rolls', 'brown.bread', 'milk', 'coffee', 'water', 'cakes', 'vanilla.ice.cream', 'chocolate.ice.cream', 'fruit.salad'); data.frame(id = seq_len(nrow(d)), age = d$age, sex = as.character(d$sex), meal.time = ifelse(is.na(d$timesupper), NA, clock(d$timesupper)), ill = ifelse(d$ill, 'Y', 'N'), onset = as.POSIXct(ifelse(d$ill, paste0('1940-', gsub('/', '-', d$onsetdate), ' ', clock(d$onsettime)), NA), format = '%Y-%m-%d %H:%M', tz = 'UTC'), food) }", use = "Outbreak investigation, attack rates"),
  list(id = "lung", label = "NCCTG advanced lung cancer survival", pkg = "survival",
       code = "transform(survival::lung, sex = factor(sex, labels = c('male','female')), status = status - 1)", use = "Kaplan Meier, Cox regression"),
  list(id = "trialdata", label = "Monthly records for emulating a target trial (simulated)", pkg = "TrialEmulation",
       code = "as.data.frame(TrialEmulation::data_censored)", use = "Target trial emulation"),
  list(id = "treathist", label = "Treatment at three visits with changing confounders (simulated)", pkg = "WeightIt",
       code = "local({ e <- new.env(); utils::data('msmdata', package = 'WeightIt', envir = e); e$msmdata })", use = "Marginal structural models"),
  list(id = "bladder", label = "Bladder cancer recurrences (Wei, Lin and Weissfeld)", pkg = "survival",
       code = "transform(survival::bladder2, rx = factor(rx, labels = c('placebo', 'thiotepa')))", use = "Recurrent events"),
  list(id = "orthodont", label = "Growth of the jaw in children (Potthoff and Roy)", pkg = "nlme",
       code = "local({ d <- as.data.frame(nlme::Orthodont); d$Subject <- as.character(d$Subject); d$Sex <- factor(as.character(d$Sex)); d })", use = "Growth curves"),
  list(id = "colon", label = "Colon cancer adjuvant chemotherapy trial", pkg = "survival",
       code = "subset(survival::colon, etype == 2)", use = "Survival analysis in a trial"),
  list(id = "mgus2", label = "Monoclonal gammopathy (competing risks)", pkg = "survival",
       code = "transform(survival::mgus2, etime = ifelse(pstat == 1, ptime, futime), event = factor(ifelse(pstat == 1, 1, 2 * death), 0:2, c('censored','progression','death')))",
       use = "Competing risks"),
  list(id = "lalonde", label = "Lalonde job training study", pkg = "MatchIt",
       code = "{ e <- new.env(); data('lalonde', package = 'MatchIt', envir = e); e$lalonde }", use = "Propensity scores, weighting"),
  list(id = "nhanes2", label = "NHANES subset with missing values", pkg = "mice",
       code = "mice::nhanes2", use = "Missing data, multiple imputation"),
  list(id = "epil", label = "Epilepsy seizure counts (longitudinal trial)", pkg = "MASS",
       code = "MASS::epil", use = "Count models, GEE, mixed models"),
  list(id = "sleepstudy", label = "Sleep deprivation reaction times (repeated measures)", pkg = "lme4",
       code = "lme4::sleepstudy", use = "Mixed effects models"),
  list(id = "bcg", label = "BCG vaccine trials (13 studies)", pkg = "metadat",
       code = "transform(as.data.frame(metadat::dat.bcg), study = paste(author, year), n_vaccinated = tpos + tneg, n_control = cpos + cneg)", use = "Meta analysis"),
  list(id = "bfi", label = "Big Five personality items (2,800 people)", pkg = "psych",
       code = "psych::bfi", use = "Reliability, factor analysis"),
  list(id = "api", label = "California schools, stratified sample", pkg = "survey",
       code = "{ e <- new.env(); data('api', package = 'survey', envir = e); e$apistrat }", use = "Complex survey analysis"),
  list(id = "esoph", label = "Oesophageal cancer case control study (Ille et Vilaine)", pkg = "datasets",
       code = "datasets::esoph", use = "Case control analysis"),
  list(id = "ukdeaths", label = "UK monthly lung disease deaths 1974 to 1979", pkg = "datasets",
       code = "data.frame(date = seq(as.Date('1974-01-01'), by = 'month', length.out = 72), deaths = as.numeric(datasets::ldeaths), male = as.numeric(datasets::mdeaths), female = as.numeric(datasets::fdeaths))",
       use = "Time series, forecasting, surveillance"),
  list(id = "chicago", label = "Chicago daily deaths, temperature and air pollution 1987 to 2000", pkg = "dlnm",
       code = "dlnm::chicagoNMMAPS[, c('date', 'death', 'cvd', 'resp', 'temp', 'dptp', 'rhum', 'pm10', 'o3')]", use = "Distributed lag models, case-crossover"),
  list(id = "flu2009", label = "Influenza A(H1N1) daily cases in a school, Pennsylvania 2009", pkg = "EpiEstim",
       code = "with(pkg_data('Flu2009', 'EpiEstim')$incidence, data.frame(date = as.Date(dates), cases = I))", use = "Reproduction number"),
  list(id = "auditc", label = "AUDIT-C alcohol screening accuracy (14 studies)", pkg = "mada",
       code = "transform(pkg_data('AuditC', 'mada'), study = paste('Study', seq_len(14)))", use = "Diagnostic meta-analysis"),
  list(id = "diabetes_nma", label = "Glucose-lowering drugs added to metformin (network of 26 trials)", pkg = "netmeta",
       code = "pkg_data('Senn2013', 'netmeta')", use = "Network meta-analysis"),
  list(id = "senate", label = "US Senate elections: incumbency advantage at the 50% vote margin", pkg = "rdrobust",
       code = "pkg_data('rdrobust_RDsenate', 'rdrobust')", use = "Regression discontinuity"),
  list(id = "lungdk", label = "Lung cancer in Danish men by age and period 1943 to 1992", pkg = "Epi",
       code = "pkg_data('lungDK', 'Epi')[, c('Ax', 'Px', 'D', 'Y')]", use = "Age-period-cohort models"),
  list(id = "wilms", label = "Wilms tumour trials: case-cohort sample of 4,028 children", pkg = "survival",
       code = "transform(survival::nwtco, in.subcohort = ifelse(in.subcohort, 'yes', 'no'), histol = factor(histol, labels = c('favourable', 'unfavourable')), stage = factor(stage))", use = "Case-cohort analysis"),
  list(id = "mgus", label = "Monoclonal gammopathy: progression to myeloma or death", pkg = "survival",
       code = "with(survival::mgus2, data.frame(id, age, sex, hgb, mspike, months = ifelse(pstat == 1, ptime, futime), state = factor(ifelse(pstat == 1, 'myeloma', ifelse(death == 1, 'death', 'censored')), levels = c('censored', 'myeloma', 'death'))))", use = "Multistate and competing risks"),
  list(id = "colon_si", label = "Colon cancer patients in Slovenia (relative survival)", pkg = "relsurv",
       code = "transform(pkg_data('rdata', 'relsurv'), sex = ifelse(sex == 1, 'male', 'female'), year = as.character(as.Date(year)))", use = "Relative and net survival"),
  list(id = "basque", label = "Basque Country and Spanish regions 1955 to 1997: economic cost of conflict", pkg = "Synth",
       code = "pkg_data('basque', 'Synth')[, c('regionname', 'year', 'gdpcap', 'school.high', 'invest', 'popdens')]", use = "Synthetic control"),
  list(id = "minwage", label = "County teen employment and minimum wage changes 2003 to 2007", pkg = "did",
       code = "pkg_data('mpdta', 'did')", use = "Staggered difference in differences"),
  list(id = "itp_mmr", label = "MMR vaccine and immune thrombocytopenic purpura (self-controlled case series)", pkg = "SCCS",
       code = "SCCS::itpdat", use = "Self-controlled case series"),
  list(id = "leukaemia_ny", label = "Leukaemia in upstate New York census tracts", pkg = "SpatialEpi",
       code = "with(SpatialEpi::NYleukemia, cbind(geo[, c('x', 'y')], data[, c('cases', 'population')]))", use = "Spatial scan, cluster detection"),
  list(id = "sids_nc", label = "Sudden infant deaths in North Carolina counties 1974 to 1978 (with map)", pkg = "sf",
       code = "local({ g <- sf::st_read(system.file('shape/nc.shp', package = 'sf'), quiet = TRUE); xy <- suppressWarnings(sf::st_coordinates(sf::st_centroid(sf::st_geometry(g)))); data.frame(county = g$NAME, births = g$BIR74, sids = g$SID74, centre_lon = xy[, 1], centre_lat = xy[, 2], geometry = sf::st_as_text(sf::st_geometry(g))) })", use = "Disease maps, spatial methods"),
  list(id = "boston", label = "Boston census tracts: house values and neighbourhood measures", pkg = "spData",
       code = "spData::boston.c[, c('TOWN', 'LON', 'LAT', 'CMEDV', 'CRIM', 'NOX', 'RM', 'AGE', 'DIS', 'PTRATIO', 'LSTAT')]", use = "Spatial regression")
)
data_examples <- function() c(lapply(.examples, function(e) e[c("id", "label", "pkg", "use")]),
  list(list(id = "clinic_visits", label = "Emergency visits in 100 counties, with map (simulated)", pkg = "sf", use = "Case explorer, outbreak detection")))
# Opens a teaching dataset. One that is open already and unchanged is used again; one the person has prepared is left alone.
open_example <- function(id) {
  have <- Filter(function(n) identical(.E$data[[n]]$source$example, id) && !length(.E$data[[n]]$steps) && !isTRUE(.E$data[[n]]$absent), names(.E$data))
  if (length(have)) return(data_summary(have[[1]]))
  n <- free_name(id); if (id %in% names(.practice)) practice_data(id, n) else data_example(id, n)
  .E$data[[n]]$source$example <- id
  if (id == "clinic_visits") open_example("county_map")  # the areas that the case explorer shades
  data_summary(n)
}
data_example <- function(id, name = id) {
  e <- Filter(function(x) x$id == id, .examples)
  if (!length(e)) fail("Unknown example: ", id)
  e <- e[[1]]
  d <- eval(parse(text = e$code), new.env(parent = globalenv()))  # its own environment: some examples assign variables
  set_data(name, tidy_df(d), list(label = paste0(e$label, " (", e$pkg, ")"), code = e$code))
}
