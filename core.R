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
p_num <- function(name, label, default = NULL, min = NULL, max = NULL, required = TRUE, help = NULL)
  list(name = name, label = label, type = "number", default = default, min = min, max = max,
       required = required, help = help)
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

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
fmt_n <- function(x, d = 3) {
  if (!is.numeric(x)) return(as.character(x))
  out <- ifelse(is.na(x), "", ifelse(abs(x) >= 1e12 | (abs(x) < 1e-4 & x != 0), formatC(x, format = "e", digits = 2),
                ifelse(abs(x) >= 1e5, formatC(x, format = "f", digits = 0), formatC(x, format = "f", digits = d))))
  int <- !is.na(x) & abs(x - round(x)) < 1e-9 & abs(x) < 1e9
  out[int] <- formatC(x[int], format = "f", digits = 0)
  out
}

# ---------- result blocks ----------
tbl <- function(df, title = NULL, notes = NULL, digits = 3) {
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  rownames(df) <- NULL
  cols <- names(df)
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
       notes = notes)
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

# ---------- readable term names ----------
# Model packages glue a variable and its category together ("raceblack", "smoke[T.yes]", "smoke_yes").
# Tables show "race: black" instead, whichever engine produced them, and a note names the reference category.
term_labels <- function(terms, df) {
  map <- c("(Intercept)" = "Intercept"); cats <- list()
  for (v in names(df)) { x <- df[[v]]; if (is.numeric(x) && length(unique(x)) > 30) next
    lv <- if (is.factor(x)) levels(x) else sort(unique(as.character(stats::na.omit(x)))); if (!length(lv) || length(lv) > 200) next
    lv <- as.character(lv); nm <- unique(c(v, bt(v))); if (!is.numeric(x)) cats[[v]] <- lv
    for (n in nm) { keys <- c(paste0("factor(", n, ")", lv), paste0("as.factor(", n, ")", lv), if (!is.numeric(x)) c(paste0(n, lv), paste0(n, "[T.", lv, "]"), paste0(n, "_", lv), paste0(n, "=", lv)))
      add <- stats::setNames(rep(paste0(v, ": ", lv), length.out = length(keys)), keys); map <- c(map, add[!names(add) %in% c(names(map), names(df))]) }
    if (is.ordered(x)) for (n in nm) map <- c(map, stats::setNames(paste0(v, c(", linear trend", ", quadratic trend", ", cubic trend")), paste0(n, c(".L", ".Q", ".C"))))
    if (bt(v) != v) map <- c(map, stats::setNames(v, bt(v))) }
  for (v in names(df)) if (bt(v) != v && !bt(v) %in% names(map)) map <- c(map, stats::setNames(v, bt(v)))
  one <- function(t) if (t %in% names(map)) unname(map[t]) else NA_character_
  out <- vapply(as.character(terms), function(t) {
    a <- one(t); if (!is.na(a)) return(a)
    if (grepl(":", t, fixed = TRUE)) { parts <- strsplit(t, ":", fixed = TRUE)[[1]]; b <- vapply(parts, one, ""); if (any(!is.na(b)) && all(!is.na(b) | parts %in% names(df))) return(paste(ifelse(is.na(b), parts, b), collapse = " and ")) }
    t }, "", USE.NAMES = FALSE)
  ref <- unlist(lapply(names(cats), function(v) { l <- cats[[v]]; on <- paste0(v, ": ", l) %in% unlist(strsplit(out, " and ", fixed = TRUE)); if (sum(!on) == 1 && length(l) > 1) paste0(v, " = ", l[!on]) }))
  list(terms = out, reference = ref)
}
label_result <- function(r, df) {
  if (is.null(df) || !length(r$blocks)) return(r)
  r$blocks <- lapply(r$blocks, function(b) {
    if (!identical(b$type, "table") || !length(b$rows)) return(b)
    cols <- unlist(b$columns); j <- which(cols %in% c("term", "predictor", "covariate")); if (!length(j)) return(b); j <- j[1]
    was <- vapply(b$rows, function(x) as.character(x[[j]] %||% ""), ""); lab <- term_labels(was, df)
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
  for (n in names(extra)) env[[n]] <- extra[[n]]
  warns <- character()
  withCallingHandlers(
    eval(parse(text = code), envir = env),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  # A differential equation solver that gives up returns the part it managed: never show that as the whole run.
  for (n in ls(env)) { x <- env[[n]]; if (inherits(x, "deSolve") && isTRUE(attr(x, "istate")[1] < 0)) fail("The model could not be solved to the end: its rates change too fast for the solver. Check the parameter values and units.") }
  if (any(grepl("an excessive amount of work|Returning early", warns))) fail("The model could not be solved to the end: its rates change too fast for the solver. Check the parameter values and units.")
  env$.warnings <- unique(warns)
  env
}

get_df <- function(name) {
  d <- .E$data[[name %||% ""]]
  if (is.null(d)) fail("No dataset is open. Open or import a dataset first.")
  if (isTRUE(d$absent)) fail("The package you opened came without the data for ", name, ". Import a file with the same variables, then choose Use my data in the bar at the top.")
  d$df
}

# An error from inside an R package, with what in the chosen variables may have caused it.
explain_error <- function(e, spec, p, df) {
  said <- gsub("\\s+", " ", conditionMessage(e)); vars <- if (is.null(df)) character() else intersect(unique(unlist(lapply(spec$params, function(ps) if (ps$type %in% c("variable", "variables")) p[[ps$name]]))), names(df))
  why <- character(); vals <- function(v) length(unique(stats::na.omit(v)))
  if (length(vars)) {
    d <- df[, vars, drop = FALSE]; full <- d[stats::complete.cases(d), , drop = FALSE]; some <- function(x) paste(utils::head(x, 4), collapse = ", ")
    gaps <- vapply(d, function(v) sum(is.na(v)), 1L); empty <- vars[gaps == nrow(d)]; const <- setdiff(vars[vapply(full, vals, 1L) < 2], empty)
    if (!nrow(d)) why <- "The dataset has no rows."
    else if (length(empty)) why <- sprintf("%s: no values at all. Leave it out.", some(empty))
    else if (!nrow(full)) why <- "No row has a value for every variable you chose. Leave out the variables with the most missing values."
    else {
      if (length(const)) why <- c(why, sprintf("%s: only one value among the %d complete rows, so there is nothing to compare. Leave it out.", some(const), nrow(full)))
      if (any(gaps > 0)) why <- c(why, sprintf("Missing values in %s. This method may need complete data: fill the gaps, or remove those rows in Data, Filter rows.", some(vars[gaps > 0])))
      few <- vars[vapply(full, function(v) is.numeric(v) && vals(v) < 5, TRUE)]; if (!length(why) && length(few)) why <- c(why, sprintf("%s: only a few different values, which may be too few for this method.", some(few)))
    }
  }
  fail("This analysis could not be run. ", if (length(why)) paste0(paste(why, collapse = " "), " "), "R said: ", said)
}
# How many variables a method needs at least, where one is not enough.
.at_least <- list(reg.penalized = c(preds = 2), psy.reliability = c(items = 2), psy.irt = c(items = 3), psy.efa = c(items = 3))

# Complete-case accounting, reported with every model.
cc_note <- function(df, vars) {
  vars <- intersect(unique(unlist(vars)), names(df))
  n <- nrow(df); k <- sum(stats::complete.cases(df[, vars, drop = FALSE]))
  list(n = n, used = k, dropped = n - k,
       note = sprintf("%d of %d rows used; %d excluded for missing values in the model variables.", k, n, n - k))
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
# `coef` and `vcov` say how to read the estimates from it.
mi_param <- function() p_num("mi", "Multiple imputation: completed datasets (0 = complete cases only)", 0, min = 0, max = 100, required = FALSE,
  help = "Adds a second set of estimates that keeps the rows with missing values. 20 is a common choice; use at least as many as the percentage of incomplete rows.")
mi_pool <- function(p, df, vars, body, coef, vcov, exp = FALSE, name = "coefficient", prep = NULL, cluster = NULL) {
  m <- as.integer(p$mi %||% 0L); if (!has(p$mi) || is.na(m) || m < 1) return(NULL)
  if (m < 2) fail("Use at least 2 completed datasets for multiple imputation, or 0 for none."); if (!"mice" %in% installed_now()) fail("NEEDS_PACKAGES mice\nMultiple imputation needs the R package mice.")
  vars <- unique(unlist(vars)); share <- 100 * mean(!stats::complete.cases(df[, vars, drop = FALSE]))
  if (share == 0) return(list(blocks = NULL, code = NULL, review = list(finding("info", "Nothing to impute", "No value is missing in the model variables, so multiple imputation was skipped."))))
  code <- paste0("# The same model after multiple imputation, pooled with Rubin's rules\n", sprintf("v <- df[, %s, drop = FALSE]\nv[] <- lapply(v, function(x) if (is.character(x)) factor(x) else x)\n", qv(vars)), if (length(prep)) paste0(prep, "\n"),
    sprintf("imp <- mice::mice(v, m = %d, maxit = 10, printFlag = FALSE, seed = 1)\nparts <- lapply(seq_len(%d), function(i) {\n  d <- mice::complete(imp, i)\n  %s\n  b <- %s; V <- as.matrix(%s)\n  list(b = b, se = sqrt(diag(V)[names(b)]), n = nrow(d))\n})\n", m, m, gsub("\n", "\n  ", body), coef, vcov),
    "pooled <- do.call(rbind, lapply(names(parts[[1]]$b), function(t) {\n  s <- mice::pool.scalar(sapply(parts, function(x) x$b[[t]]), sapply(parts, function(x) x$se[[t]]^2), n = parts[[1]]$n, k = length(parts[[1]]$b))\n  data.frame(term = t, b = s$qbar, se = sqrt(s$t), df = s$df, fmi = s$fmi)\n}))")
  e <- run_code(code, df); o <- e$pooled; tr <- if (exp) base::exp else identity; k <- stats::qt(.975, o$df)
  t <- data.frame(term = o$term, est = tr(o$b), lower = tr(o$b - k * o$se), upper = tr(o$b + k * o$se), p = 2 * stats::pt(-abs(o$b / o$se), o$df), `information lost to missing values (%)` = 100 * o$fmi, check.names = FALSE); names(t)[2] <- name
  list(blocks = list(tbl(t, sprintf("Estimates after multiple imputation (%d completed datasets)", m), sprintf("All %d rows are used. Pooled with Rubin's rules; 95%% confidence intervals from the t distribution.", nrow(df)))), code = code, estimates = t,
    review = c(list(finding("info", "Missing at random", "Multiple imputation assumes that, given the variables in this model, whether a value is missing does not depend on the value itself. If these results and the complete case results differ, report both and discuss why.")),
      if (m < share) list(finding("warn", "Few completed datasets", sprintf("%.0f%% of rows are incomplete. Use at least %d completed datasets so that the result does not depend on the random draw.", share, ceiling(share)))),
      if (length(cluster)) list(finding("warn", "Clusters are not in the imputation model", "Values were imputed as if rows were independent. With strong clustering or many missing values, use a multilevel imputation model instead."))))
}

# ---------- variable metadata ----------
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
