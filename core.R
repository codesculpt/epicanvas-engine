# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Engine core: state, method registry, result builders, code runner.
# Every statistical result is produced by running R code against an established
# package. The code that is shown to the user is the code that was run.

suppressPackageStartupMessages(library(jsonlite))

.E <- new.env()
.E$data <- list()      # name -> list(raw, df, steps, version, source)
.E$methods <- list()   # id -> spec
.E$analyses <- list()  # id -> saved analysis
.E$counter <- 0L

# ---------- parameter specs ----------
p_var <- function(name, label, kind = "any", multiple = FALSE, required = TRUE, help = NULL)
  list(name = name, label = label, type = if (multiple) "variables" else "variable",
       kind = kind, required = required, help = help)
# A limit needs a reason. `min` and `max` are allowed values themselves, `above` and `below` are not; `why` says in plain
# words what stands behind the limit and is shown when a number is refused. `whole` refuses fractions.
p_num <- function(name, label, default = NULL, min = NULL, max = NULL, required = TRUE, help = NULL, above = NULL, below = NULL, whole = FALSE, why = NULL)
  list(name = name, label = label, type = "number", default = default, min = min, max = max,
       above = above, below = below, whole = if (whole) TRUE, why = why, required = required, help = help)
check_number <- function(p, v) {
  no <- function(...) fail("'", p$label, "' must be ", ..., ".", if (!is.null(p$why)) paste0(" ", p$why)); n <- function(x) format(x, big.mark = ",", scientific = FALSE, digits = 15, trim = TRUE, drop0trailing = TRUE)
  if (!is.finite(v)) no("an ordinary number")
  if (!is.null(p$above) && v <= p$above) no("more than ", n(p$above))
  if (!is.null(p$below) && v >= p$below) no("less than ", n(p$below))
  if (!is.null(p$min) && v < p$min) no("at least ", n(p$min))
  if (!is.null(p$max) && v > p$max) no("at most ", n(p$max))
  if (isTRUE(p$whole) && abs(v - round(v)) > 1e-8) no("a whole number")
}
p_choice <- function(name, label, options, default = options[[1]], help = NULL)
  list(name = name, label = label, type = "choice", options = as.list(options), default = default,
       required = TRUE, help = help)
p_bool <- function(name, label, default = FALSE, help = NULL)
  list(name = name, label = label, type = "bool", default = default, required = FALSE, help = help)
p_text <- function(name, label, default = "", required = FALSE, help = NULL, long = FALSE)
  list(name = name, label = label, type = if (long) "longtext" else "text", default = default,
       required = required, help = help)
# A password or token: typed into a masked box, handed to the method once, never stored or shown.
p_secret <- function(name, label, help = NULL) list(name = name, label = label, type = "secret", required = FALSE, help = help)
# Another dataset in the project.
p_dataset <- function(name, label, help = NULL) list(name = name, label = label, type = "dataset", required = TRUE, help = help)
p_level <- function(name, label, of, required = FALSE, help = NULL)
  list(name = name, label = label, type = "level", of = of, required = required, help = help)

# Shows a field only while another field has one of these values.
only_if <- function(param, of, ...) { param$only <- list(of = of, is = as.list(c(...))); param }

register <- function(id, studio, title, fn, params = list(), desc = "", data = TRUE,
                     group = NULL, pkgs = character(), validated = NULL, stochastic = FALSE,
                     transform = FALSE, assumptions = NULL, formula = NULL) {
  # Every package the method touches: the ones it attaches plus any it calls as pkg::function.
  body <- paste(deparse(fn), collapse = "\n")
  used <- sub("::$", "", unlist(regmatches(body, gregexpr("(?<![\\^A-Za-z0-9._])[A-Za-z][A-Za-z0-9.]*::", body, perl = TRUE))))
  needs <- setdiff(unique(c(pkgs, used)), c("base", "stats", "utils", "graphics", "grDevices", "methods", "datasets", "tools", "parallel", "grid", "splines"))
  ext <- .E$loading_ext
  if (!is.null(ext)) {  # a method from the user's extensions folder
    if (!grepl("^ext\\.", id)) id <- paste0("ext.", id)
    if (!is.null(.E$methods[[id]]) && is.null(.E$methods[[id]]$extension)) stop("An extension cannot replace a built-in method: ", id)
    validated <- paste0("Extension from ", ext, ". Written outside Epicanvas and not checked by it.", if (has(validated)) paste0(" Its author states: ", validated) else "")
  }
  .E$methods[[id]] <- list(id = id, studio = studio, title = title, fn = fn, params = params,
                           desc = desc, data = data, group = group, pkgs = as.list(pkgs), needs = as.list(needs),
                           validated = validated, stochastic = stochastic, transform = transform,
                           assumptions = assumptions, formula = formula, extension = ext)
  invisible(NULL)
}

installed_now <- function() { if (is.null(.E$installed)) .E$installed <- .E$usable(); .E$installed }
# Versions the methods were tested with (tested.csv is written by tests/record_versions.R).
tested_version <- function(k) {
  if (is.null(.E$tested)) { f <- file.path(.dir, "tested.csv")
    .E$tested <- if (file.exists(f)) { t <- utils::read.csv(f, stringsAsFactors = FALSE); stats::setNames(t$version, t$package) } else character() }
  v <- .E$tested[k]; if (is.na(v)) NULL else unname(v)
}

# ---------- helpers ----------
bt <- function(x) ifelse(make.names(x) == x, x, paste0("`", gsub("`", "\\`", gsub("\\", "\\\\", x, fixed = TRUE), fixed = TRUE), "`"))
q <- function(x) paste0('"', gsub('"', '\\"', gsub("\\", "\\\\", x, fixed = TRUE), fixed = TRUE), '"')
qv <- function(x) paste0("c(", paste(q(x), collapse = ", "), ")")
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.character(a) && !nzchar(a))) b else a
fail <- function(...) stop(structure(class = c("epi_fail", "error", "condition"), list(message = paste0(...), call = NULL)))
has <- function(x) !is.null(x) && length(x) > 0 && !(length(x) == 1 && is.character(x) && !nzchar(x))
num <- function(x) suppressWarnings(as.numeric(x))
rhs <- function(vars) if (length(vars)) paste(bt(unlist(vars)), collapse = " + ") else "1"

fmt_p <- function(p) { out <- ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
  # 0.0496 and 0.0504 would both read 0.050. Show on which side of 0.05 the value lies.
  for (i in which(out == "0.050" & abs(p - 0.05) > 1e-9)) for (d in 4:8) { out[i] <- formatC(p[i], format = "f", digits = d); if (as.numeric(out[i]) != 0.05) break }
  out }
fmt_n <- function(x, d = 3) {
  if (!is.numeric(x)) return(as.character(x))
  x[!is.na(x) & abs(x) < 1e-11] <- 0   # rounding noise of the arithmetic, not a result
  out <- ifelse(is.na(x), "", ifelse(abs(x) >= 1e12 | (abs(x) < 1e-4 & x != 0), formatC(x, format = "e", digits = 2),
                ifelse(abs(x) >= 1e5, formatC(x, format = "f", digits = 0), formatC(x, format = "f", digits = d))))
  int <- !is.na(x) & abs(x - round(x)) < 1e-9 & abs(x) < 1e9 & (x == 0 | abs(x) >= 0.5)
  out[int] <- formatC(x[int], format = "f", digits = 0)
  # A number that is not zero must not read as zero.
  low <- which(is.finite(x) & x != 0 & grepl("^-?0(\\.0*)?$", out)); out[low] <- formatC(x[low], format = "g", digits = 2)
  out
}

# ---------- result blocks ----------
tbl <- function(df, title = NULL, notes = NULL, digits = 3) {
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  rownames(df) <- NULL
  cols <- names(df)
  # The numbers before rounding, for table styles that show fewer or more decimals. Not part of what is compared or fingerprinted.
  exact <- if (nrow(df) && nrow(df) <= 500 && any(vapply(df, is.numeric, TRUE))) unname(lapply(df, function(v) if (is.numeric(v)) as.list(ifelse(is.na(v), "", sprintf("%.9g", as.numeric(v))))))
  for (j in seq_along(df)) {
    v <- df[[j]]
    if (is.factor(v)) v <- as.character(v)
    if (is.numeric(v)) {
      isp <- grepl("^(p|P)([ ._-]?value)?$|^Pr\\(", cols[j])
      v <- if (isp) fmt_p(v) else fmt_n(v, digits)
    }
    v[is.na(v)] <- ""
    df[[j]] <- as.character(v)
  }
  list(type = "table", title = title, columns = as.list(cols),
       rows = lapply(seq_len(nrow(df)), function(i) as.list(unname(unlist(df[i, , drop = TRUE])))),
       notes = notes, exact = exact)
}
plt <- function(expr, title = NULL, w = 7, h = 4.6) {
  s <- svglite::svgstring(width = w, height = h, standalone = TRUE)
  ok <- tryCatch({
    r <- withVisible(force(expr))
    if (inherits(r$value, "ggplot") || inherits(r$value, "gg")) print(r$value)
    TRUE
  }, error = function(e) { conditionMessage(e) })
  grDevices::dev.off()
  if (!isTRUE(ok)) return(list(type = "text", title = title, text = paste("Plot could not be drawn:", ok)))
  list(type = "plot", title = title, svg = paste(s(), collapse = "\n"))
}
# Paths of a diagram as people draw them.
arrows <- function(x) gsub("<->", "\u2194", gsub("<-(?!>)", "\u2190", gsub("(?<!<)->", "\u2192", x, perl = TRUE), perl = TRUE), fixed = TRUE)
txt <- function(text, title = NULL) list(type = "text", title = title, text = paste(text, collapse = "\n"))
finding <- function(level, finding, assessment) list(level = level, finding = finding, assessment = gsub("p = <", "p < ", assessment, fixed = TRUE))
res <- function(..., code = NULL, review = list(), interpretation = NULL, df = NULL) {
  b <- list(...)
  b <- b[!vapply(b, is.null, logical(1))]
  flat <- list()
  for (x in b) if (!is.null(x$type)) flat[[length(flat) + 1]] <- x else flat <- c(flat, x[!vapply(x, is.null, logical(1))])
  review <- review[!vapply(review, is.null, logical(1))]
  list(blocks = flat, code = code, review = review, interpretation = interpretation, df = df)
}

theme_epi <- function() ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom",
                 plot.title = ggplot2::element_text(face = "bold", size = 11))
PAL <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")  # validated categorical order, never cycled

# ---------- dates and places ----------
# as.Date() reads "05/01/2025" as the year 5 without a word. Text is used as a date only when it is written year first.
is_text <- function(v) is.character(v) || is.factor(v)
odd_dates <- function(v) { if (!is_text(v)) return(character()); u <- unique(trimws(as.character(v))); u <- u[!is.na(u) & nzchar(u)]
  iso <- grepl("^[12][0-9]{3}[-/][0-9]{1,2}[-/][0-9]{1,2}([ T].*)?$", u); like <- grepl("^[0-9]{1,4}[-/. ][0-9A-Za-z]{1,9}[-/. ][0-9]{1,4}([ T].*)?$", u)
  if (any(like)) u[!iso] else character() }
need_date <- function(v, name) { bad <- odd_dates(v); if (length(bad)) fail(name, " holds dates in a form that can be misread, such as \"", bad[1], "\". Turn it into a date first: Data, Change variable type, date, and say whether the day or the month comes first."); invisible(TRUE) }
# Metres or kilometres taken for degrees give wrong neighbours without an error.
need_lonlat <- function(df, x, y) if (any(abs(num(df[[x]])) > 180, na.rm = TRUE) || any(abs(num(df[[y]])) > 90, na.rm = TRUE)) fail(x, " and ", y, " are not longitude and latitude in degrees: longitude runs from -180 to 180 and latitude from -90 to 90. Untick that option if they are map coordinates in metres or kilometres.")

# ---------- readable term names ----------
# Model packages glue a variable and its category together ("raceblack", "smoke[T.yes]", "smoke_yes").
# Tables show "race: black" instead, whichever engine produced them, and a note names the reference category.
# `rows` says which rows the model used, so that the reference is a category that was there.
term_labels <- function(terms, df, rows = TRUE) {
  map <- c("(Intercept)" = "Intercept"); cats <- list()
  for (v in names(df)) { x <- df[[v]]; if (is.numeric(x) && length(unique(x)) > 30) next
    lv <- if (is.factor(x)) levels(x) else sort(unique(as.character(stats::na.omit(x)))); if (!length(lv) || length(lv) > 200) next
    lv <- as.character(lv); nm <- unique(c(v, bt(v))); if (!is.numeric(x)) cats[[v]] <- lv
    for (n in nm) { keys <- c(paste0("factor(", n, ")", lv), paste0("as.factor(", n, ")", lv), if (!is.numeric(x)) c(paste0(n, lv), paste0(n, "[T.", lv, "]"), paste0(n, "_", lv), paste0(n, "=", lv)))
      add <- stats::setNames(rep(paste0(v, ": ", lv), length.out = length(keys)), keys); add <- add[!names(add) %in% names(df)]
      # Two variables can make the same name: a with category b1, and ab with category 1. Such a name stays as it is.
      two <- intersect(names(add), names(map)); two <- two[map[two] != add[two]]; map[two] <- two; map <- c(map, add[!names(add) %in% names(map)]) }
    if (is.ordered(x)) for (n in nm) map <- c(map, stats::setNames(paste0(v, c(", linear trend", ", quadratic trend", ", cubic trend")), paste0(n, c(".L", ".Q", ".C"))))
    if (bt(v) != v) map <- c(map, stats::setNames(v, bt(v))) }
  for (v in names(df)) if (bt(v) != v && !bt(v) %in% names(map)) map <- c(map, stats::setNames(v, bt(v)))
  one <- function(t) if (t %in% names(map)) unname(map[t]) else NA_character_
  out <- vapply(as.character(terms), function(t) {
    a <- one(t); if (!is.na(a)) return(a)
    if (grepl(":", t, fixed = TRUE)) { parts <- strsplit(t, ":", fixed = TRUE)[[1]]; b <- vapply(parts, one, ""); if (any(!is.na(b)) && all(!is.na(b) | parts %in% names(df))) return(paste(ifelse(is.na(b), parts, b), collapse = " and ")) }
    t }, "", USE.NAMES = FALSE)
  ref <- unlist(lapply(names(cats), function(v) { l <- cats[[v]]; on <- paste0(v, ": ", l) %in% unlist(strsplit(out, " and ", fixed = TRUE)); if (sum(!on) > 1 && any(on)) { l <- l[on | l %in% as.character(df[[v]][rows])]; on <- paste0(v, ": ", l) %in% unlist(strsplit(out, " and ", fixed = TRUE)) }
    if (sum(!on) == 1 && length(l) > 1) paste0(v, " = ", l[!on]) }))
  list(terms = out, reference = ref)
}
label_result <- function(r, df, used = NULL) {
  if (is.null(df) || !length(r$blocks)) return(r)
  rows <- if (length(used)) stats::complete.cases(df[, used, drop = FALSE]) else TRUE
  r$blocks <- lapply(r$blocks, function(b) {
    if (!identical(b$type, "table") || !length(b$rows)) return(b)
    cols <- unlist(b$columns); j <- which(cols %in% c("term", "predictor", "covariate")); if (!length(j)) return(b); j <- j[1]
    was <- vapply(b$rows, function(x) as.character(x[[j]] %||% ""), ""); lab <- term_labels(was, df, rows)
    b$rows <- Map(function(x, t) { x[[j]] <- t; x }, b$rows, lab$terms)
    if (length(lab$reference) && any(lab$terms != was)) b$notes <- trimws(paste(b$notes %||% "", sprintf("Compared with: %s.", paste(lab$reference, collapse = ", "))))
    b })
  r
}

# ---------- running code ----------
# Evaluates the code text with `df` bound to the working data. Returns the
# environment so that the method can build tables from the fitted objects.
run_code <- function(code, df = NULL, extra = list()) {
  if (!is.null(.E$dry)) .E$dry(code)
  # The code sees attached packages but not the engine's own functions, as it would in a fresh R session.
  env <- new.env(parent = parent.env(globalenv()))
  if (!is.null(df)) env$df <- df
  .E$stage <- "running"
  for (n in names(extra)) env[[n]] <- extra[[n]]
  warns <- character()
  withCallingHandlers(
    eval(parse(text = code), envir = env),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  # A differential equation solver that gives up returns the part it managed: never show that as the whole run.
  for (n in ls(env)) { x <- env[[n]]; if (inherits(x, "deSolve") && isTRUE(attr(x, "istate")[1] < 0)) fail("The model could not be solved to the end: its rates change too fast for the solver. Check the parameter values and units.") }
  if (any(grepl("an excessive amount of work|Returning early", warns))) fail("The model could not be solved to the end: its rates change too fast for the solver. Check the parameter values and units.")
  env$.warnings <- unique(warns); .E$stage <- "done"; .E$code_warnings <- unique(c(.E$code_warnings, warns, if (predicts_perfectly(env)) "fitted probabilities numerically 0 or 1"))
  env
}

get_df <- function(name) {
  d <- .E$data[[name %||% ""]]
  if (is.null(d)) fail("No dataset is open. Open or import a dataset first.")
  if (isTRUE(d$absent)) fail("The package you opened came without the data for ", name, ". Import a file with the same variables, then choose Use my data in the bar at the top.")
  d$df
}

# An error from inside an R package, in words for people who do not write R. Something is given as the cause only when the
# error itself says so. What the data merely suggest is offered as a thing to check, and R's own words come last.
.known_errors <- c(
  "y values must be 0 <= y <= 1" = "This model needs an outcome with two values, 0 and 1, with 1 for having it. Recode the outcome first (Data, Recode a variable), or choose the model for a measurement.",
  "outcome values must be counts" = "This model needs an outcome that is a count: 0, 1, 2 and so on. Choose the model for a measurement, or another outcome.",
  "requires exactly 2 unique categor" = "This model needs items with two answers each, such as yes and no. Choose a model for items with more answers, or recode the items first.",
  "negative cell\\(s\\) in adjusted" = "With these values the confounder would explain more people than the table holds, so they cannot all be true. Try a weaker link with the outcome, or prevalences closer to each other.",
  "contrasts can be applied only to factors with 2 or more levels" = "One of the variables has a single category in the rows that are used, so there is nothing to compare.",
  "cannot allocate (vector|memory)|vector memory (exhausted|limit)" = "The computer ran out of memory. Close other programs, or use fewer rows or variables.",
  "resolve host|cannot open URL|internet connection|Timeout was reached" = "This needs the internet, which could not be reached. Check the connection and try again.",
  "rank.?deficient|exactly singular|computationally singular|singular (design )?matrix|matrix is singular|singular fit" = "The calculation could not separate the effects of the variables from each other. This happens when variables overlap, or when there are too many categories for the number of rows. Try fewer variables, or join small categories.",
  "(not|n't|failed to|did not|without) conver|no convergence|iteration limit|maximum (number of )?iterations" = "The calculation did not settle on an answer. This is more likely with many variables or very small categories, so try fewer variables or join small categories.")
explain_error <- function(e, spec, p, df) {
  said <- trimws(gsub("\\s+", " ", conditionMessage(e))); vars <- if (is.null(df)) character() else used_vars(spec, p, df)
  known <- .known_errors[vapply(names(.known_errors), function(k) grepl(k, said, ignore.case = TRUE), TRUE)]
  if (length(vars) && !nrow(df)) known <- "The dataset has no rows."
  if (length(known)) fail("This analysis could not be run. ", known[[1]], " Technical detail: ", said)
  # The code shown to the user ran to its end, so the fault lies in how the result was put together.
  if (identical(.E$stage, "done")) fail("The calculation ran, but Epicanvas could not put the result together. This is most likely a fault in Epicanvas, or in an R package it uses, and not in your data. Technical detail: ", said)
  check <- character(); vals <- function(v) length(unique(stats::na.omit(v)))
  if (length(vars)) {
    d <- df[, vars, drop = FALSE]; full <- d[stats::complete.cases(d), , drop = FALSE]; some <- function(x) paste(utils::head(x, 4), collapse = ", ")
    empty <- vars[colSums(is.na(d)) == nrow(d)]; const <- if (nrow(full)) setdiff(vars[vapply(full, vals, 1L) < 2], empty)
    if (length(empty)) check <- c(check, sprintf("%s: no values at all", some(empty)))
    else if (!nrow(full)) check <- c(check, "no row has a value for every variable you chose")
    else if (nrow(full) < 20 && nrow(full) < nrow(d)) check <- c(check, sprintf("only %d of %d rows have a value for every variable you chose", nrow(full), nrow(d)))
    if (length(const)) check <- c(check, sprintf("%s: the same value in all %d complete rows", some(const), nrow(full)))
    word <- vars[vapply(vars, function(v) (is.character(d[[v]]) || is.factor(d[[v]])) && any(vapply(spec$params, function(ps) identical(ps$kind, "numeric") && v %in% unlist(p[[ps$name]]), TRUE)), TRUE)]
    if (length(word)) check <- c(check, sprintf("%s: holds text, and this field expects numbers", some(word)))
    wide <- vars[vapply(full, function(v) !is.numeric(v) && vals(v) > 15, TRUE)]; if (length(wide)) check <- c(check, sprintf("%s: many different categories", some(wide)))
  }
  fail("This analysis could not be run, and Epicanvas could not tell why. ", if (length(check)) paste0("Worth checking, though it may not be the cause: ", paste(check, collapse = "; "), ".")
    else "Check what you entered in the form, then run it again.", " Technical detail: ", said)
}
# R does not always warn when a logistic model predicts perfectly. The signs are a chance of almost exactly 0 or 1 and an estimate with an enormous standard error.
predicts_perfectly <- function(env) {
  of <- function(f) inherits(f, "glm") && !inherits(f, "gam") && identical(f$family$family, "binomial") && any(pmin(f$fitted.values, 1 - f$fitted.values) < 1e-7) && {
    x <- tryCatch(stats::model.matrix(f), error = function(e) NULL); V <- tryCatch(stats::vcov(f), error = function(e) NULL)
    !is.null(x) && !is.null(V) && { k <- intersect(colnames(x), colnames(V)); any(sqrt(diag(V)[k]) * apply(x[, k, drop = FALSE], 2, stats::sd) > 20, na.rm = TRUE) } }
  for (n in ls(env)) { f <- env[[n]]; if (inherits(f, "glm")) { if (isTRUE(of(f))) return(TRUE) } else if (is.list(f) && !is.data.frame(f) && length(f) && length(f) < 100 && !is.object(f)) for (g in f) if (isTRUE(of(g))) return(TRUE) }
  FALSE }
# Warnings from R that mean the numbers may not hold, in plain words. The others are remarks about the package itself.
.warned <- c("NAs introduced by coercion" = "Some values could not be read as numbers and were treated as missing. Check the variables you chose.",
  "(not|n't|failed to|did not|without) conver|no convergence|iteration limit|(maximum|max).{0,20}iterations|infinite" = "The calculation may not have settled on an answer, so do not rely on these numbers as they are. Very small categories or many variables are the usual cause: join categories, or use fewer variables.",
  "fitted (probabilities|rates) numerically 0" = "For some people the model predicts a chance of exactly 0 or 1. A category in which everyone, or no one, has the outcome does this. Estimates that are very large or very small, with very wide limits, cannot be used. Join categories, or use Firth regression.")
warned_findings <- function(w, have = character()) { out <- list()
  for (k in names(.warned)) if (any(grepl(k, w, ignore.case = TRUE)) && !any(grepl(c("missing", "converge|settle", "separat|predicts")[match(k, names(.warned))], have, ignore.case = TRUE))) out[[length(out) + 1]] <- finding("warn", c("Values that could not be read", "The calculation may not have settled", "Perfect prediction")[match(k, names(.warned))], .warned[[k]])
  out }

# How many variables a method needs at least, where one is not enough.
.at_least <- list(reg.penalized = c(preds = 2), psy.reliability = c(items = 2), psy.irt = c(items = 3), psy.efa = c(items = 3))
# Methods in which every row is a total, a study or a period: a gap cannot be left out without changing the answer, so it is refused.
.no_gaps <- list(burden.daly = c("group", "deaths", "le", "cases", "dw", "pop"), meta.dta = c("TP", "FN", "FP", "TN", "study"),
  meta.network = c("TE", "seTE", "treat1", "treat2", "study"), pharm.sccs = c("id", "start", "end", "event"), causal.synth = c("outcome", "unit", "time"))

# Complete-case accounting, reported with every model.
cc_note <- function(df, vars) {
  vars <- intersect(unique(unlist(vars)), names(df))
  n <- nrow(df); k <- sum(stats::complete.cases(df[, vars, drop = FALSE]))
  gaps <- colSums(is.na(df[, vars, drop = FALSE])); gaps <- sort(gaps[gaps > 0], decreasing = TRUE)
  where <- if (length(gaps)) paste0(" (", paste(sprintf("%s: %d", names(gaps), as.integer(gaps))[seq_len(min(5, length(gaps)))], collapse = ", "), if (length(gaps) > 5) sprintf(", and %d more variables", length(gaps) - 5), ")") else ""
  list(n = n, used = k, dropped = n - k, where = where,
       note = if (k == n) sprintf("All %d rows used; no value is missing in the model variables.", n) else sprintf("%d of %d rows used; %d excluded for missing values in the model variables%s.", k, n, n - k, where))
}
missing_finding <- function(cc) {
  if (cc$dropped == 0) return(NULL)
  pct <- 100 * cc$dropped / cc$n
  finding(if (pct > 10) "warn" else "info", "Missing data",
          sprintf("%d %s (%.1f%%) %s excluded by complete case analysis. %s", cc$dropped, if (cc$dropped == 1) "row" else "rows", pct, if (cc$dropped == 1) "was" else "were",
                  if (pct > 5) "This needs justification; consider multiple imputation and a sensitivity analysis." else
                    "The loss is small, but state it in the report."))
}

# ---------- multiple imputation inside a model ----------
# Refits a model in each completed dataset and pools with Rubin's rules (mice). `body` is the code that turns `d` into `fit`;
# `coef` and `vcov` say how to read the estimates from it, and `dfcom` the degrees of freedom the model would have without gaps:
# one number, or one for each coefficient. Without it they are rows less coefficients, which is too many for clustered data.
mi_param <- function() p_num("mi", "Multiple imputation: completed datasets (0 = none)", 0, min = 0, max = 100, required = FALSE,
  help = "With 0, rows with a missing value in the chosen variables are left out, and the result says how many. A number adds a second set of estimates that keeps those rows. 20 is a common choice; use at least as many as the percentage of incomplete rows.")
mi_pool <- function(p, df, vars, body, coef, vcov, exp = FALSE, name = "coefficient", prep = NULL, cluster = NULL, dfcom = NULL) {
  m <- as.integer(p$mi %||% 0L); if (!has(p$mi) || is.na(m) || m < 1) return(NULL)
  if (m < 2) fail("Use at least 2 completed datasets for multiple imputation, or 0 for none."); if (!"mice" %in% installed_now()) fail("NEEDS_PACKAGES mice\nMultiple imputation needs a free add-on for R that is not here yet: mice.")
  vars <- unique(unlist(vars)); share <- 100 * mean(!stats::complete.cases(df[, vars, drop = FALSE]))
  if (share == 0) return(list(blocks = NULL, code = NULL, review = list(finding("info", "Nothing to impute", "No value is missing in the model variables, so multiple imputation was skipped."))))
  code <- paste0("# The same model after multiple imputation, pooled with Rubin's rules\n", sprintf("v <- df[, %s, drop = FALSE]\nv[] <- lapply(v, function(x) if (is.character(x)) factor(x) else x)\n", qv(vars)), if (length(prep)) paste0(prep, "\n"),
    sprintf("imp <- mice::mice(v, m = %d, maxit = 10, printFlag = FALSE, seed = 1)\nparts <- lapply(seq_len(%d), function(i) {\n  d <- mice::complete(imp, i)\n  %s\n  b <- %s; V <- as.matrix(%s)\n  list(b = b, se = sqrt(diag(V)[names(b)]), %s)\n})\n", m, m, gsub("\n", "\n  ", body), coef, vcov, if (is.null(dfcom)) "n = nrow(d)" else paste("df =", dfcom)),
    "pooled <- do.call(rbind, lapply(names(parts[[1]]$b), function(t) {\n", if (!is.null(dfcom)) "  df <- mean(sapply(parts, function(x) rep_len(x$df, length(x$b))[match(t, names(x$b))]))   # without gaps the model would have these\n",
    sprintf("  s <- mice::pool.scalar(sapply(parts, function(x) x$b[[t]]), sapply(parts, function(x) x$se[[t]]^2), %s)\n", if (is.null(dfcom)) "n = parts[[1]]$n, k = length(parts[[1]]$b)" else "n = df + 1, k = 1"), "  data.frame(term = t, b = s$qbar, se = sqrt(s$t), df = s$df, fmi = s$fmi)\n}))")
  e <- run_code(code, df); o <- e$pooled; tr <- if (exp) base::exp else identity; k <- stats::qt(.975, o$df)
  t <- data.frame(term = o$term, est = tr(o$b), lower = tr(o$b - k * o$se), upper = tr(o$b + k * o$se), p = 2 * stats::pt(-abs(o$b / o$se), o$df), `information lost to missing values (%)` = 100 * o$fmi, check.names = FALSE); names(t)[2] <- name
  list(blocks = list(tbl(t, sprintf("Estimates after multiple imputation (%d completed datasets)", m), sprintf("All %d rows are used. Pooled with Rubin's rules; 95%% confidence intervals from the t distribution.", nrow(df)))), code = code, estimates = t,
    review = c(list(finding("info", "Missing at random", "Multiple imputation assumes that, given the variables in this model, whether a value is missing does not depend on the value itself. If these results and the complete case results differ, report both and discuss why.")),
      if (m < share) list(finding("warn", "Few completed datasets", sprintf("%.0f%% of rows are incomplete. Use at least %d completed datasets so that the result does not depend on the random draw.", share, ceiling(share)))),
      if (length(cluster)) list(finding("warn", "Clusters are not in the imputation model", "Values were imputed as if rows were independent. With strong clustering or many missing values, use a multilevel imputation model instead."))))
}

# ---------- variable metadata ----------
# The type of a variable in plain words. It is kept as text too, because the data dictionary shows it in its R code.
plain_type_code <- "plain_type <- function(x) {
  if (inherits(x, 'POSIXct')) { if (all(format(x[!is.na(x)], '%H:%M:%S') == '00:00:00')) 'Date' else 'Date and time' }
  else if (inherits(x, 'Date')) 'Date'
  else if (inherits(x, 'difftime')) 'Length of time'
  else if (is.factor(x)) 'Categories'
  else if (is.logical(x)) 'True or false'
  else if (is.numeric(x)) 'Number'
  else if (is.character(x)) 'Text'
  else class(x)[1]
}"
eval(parse(text = plain_type_code))
var_kind <- function(v) {
  if (is.factor(v) || is.character(v) || is.logical(v)) "categorical"
  else if (inherits(v, c("Date", "POSIXct"))) "date"
  else if (is.numeric(v)) { if (length(unique(stats::na.omit(v))) <= 2) "binary" else "numeric" }
  else "other"
}
var_meta <- function(df) lapply(names(df), function(n) {
  v <- df[[n]]; u <- unique(stats::na.omit(v))
  list(name = n, kind = var_kind(v), class = class(v)[1], missing = sum(is.na(v)), unique = length(u),
       label = attr(v, "label") %||% NULL,
       levels = if (length(u) <= 30) as.list(as.character(if (is.factor(v)) levels(droplevels(v)) else sort(u))) else NULL)
})

# Coerce a variable to a 0/1 outcome and say how it was coded.
as01 <- function(v, event = NULL) {
  if (has(event)) return(list(y = as.integer(as.character(v) == as.character(event)), event = as.character(event)))
  if (is.logical(v)) return(list(y = as.integer(v), event = "TRUE"))
  u <- sort(unique(stats::na.omit(v)))
  if (length(u) != 2) fail("The outcome must have exactly two values; it has ", length(u), ".")
  ev <- if (is.factor(v)) levels(droplevels(v))[2] else as.character(u[2])
  list(y = as.integer(as.character(v) == ev), event = ev)
}
code01 <- function(var, event) sprintf("as.integer(as.character(df$%s) == %s)", bt(var), q(event))
