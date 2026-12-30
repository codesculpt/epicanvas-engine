# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Studio 2: data management. Transformations append a replayable step.

xform <- function(code, df, label = NULL, show = NULL) {
  env <- run_code(code, df)
  out <- env$df
  if (!is.data.frame(out)) fail("The step did not produce a data table.")
  r <- res(txt(sprintf("The working data now have %d rows and %d variables (before: %d rows, %d variables). The raw data are unchanged.",
                       nrow(out), ncol(out), nrow(df), ncol(df))),
           if (!is.null(show) && all(show %in% names(out))) tbl(utils::head(out[, show, drop = FALSE], 8), "First rows of the affected variables"),
           code = code, df = out)
  r$label <- label
  r
}

register("data.missing", "Data", "Missing data assessment", group = "Assess", pkgs = "mice",
  desc = "Missing values per variable, the number of complete rows, and which variables are missing together.",
  params = list(p_var("vars", "Variables (blank for all)", multiple = TRUE, required = FALSE)),
  fn = function(p, df) {
    v <- if (has(p$vars)) p$vars else names(df)
    code <- sprintf("d <- df[, %s, drop = FALSE]\nper_var <- data.frame(variable = names(d), missing = colSums(is.na(d)), percent = 100 * colMeans(is.na(d)))\npattern <- if (anyNA(d) && nrow(d) > 1 && ncol(d) > 1) mice::md.pattern(d, plot = FALSE)\ncomplete <- sum(complete.cases(d))", qv(v))
    e <- run_code(code, df)
    if (!is.null(e$pattern)) { pat <- as.data.frame(e$pattern); pat <- cbind(rows = rownames(e$pattern), pat); names(pat)[ncol(pat)] <- "n missing"
    pat$rows[nrow(pat)] <- "missing per variable" }
    rev <- list()
    pc <- 100 * (1 - e$complete / nrow(df))
    if (isTRUE(pc > 0)) rev[[1]] <- finding(if (pc > 10) "warn" else "info", "Complete cases",
      sprintf("%.1f%% of rows have at least one missing value among these variables. A complete case analysis is unbiased only under restrictive assumptions about why data are missing.", pc))
    res(txt(sprintf("%d of %d rows are complete on the %d variables.", e$complete, nrow(df), length(v))),
        tbl(e$per_var[order(-e$per_var$missing), ], "Missing values by variable", digits = 1),
        if (!is.null(e$pattern)) tbl(pat, "Missingness patterns", "Each row is a pattern: 1 = observed, 0 = missing. The first column is the number of rows with that pattern."),
        plt({ m <- e$per_var[e$per_var$missing > 0, ]; if (nrow(m)) ggplot2::ggplot(m, ggplot2::aes(stats::reorder(variable, percent), percent)) +
              ggplot2::geom_col(fill = PAL[1]) + ggplot2::coord_flip() + ggplot2::labs(x = NULL, y = "Percent missing") + theme_epi() else
              { plot.new(); text(.5, .5, "No missing values") } }, "Percent missing"),
        code = code, review = rev)
  })

register("data.duplicates", "Data", "Duplicate detection", group = "Assess",
  desc = "Finds rows that repeat on the chosen key variables.",
  params = list(p_var("keys", "Key variables (blank for whole row)", multiple = TRUE, required = FALSE)),
  fn = function(p, df) {
    k <- if (has(p$keys)) p$keys else names(df)
    code <- sprintf("key <- df[, %s, drop = FALSE]\ndup <- duplicated(key) | duplicated(key, fromLast = TRUE)\nduplicates <- df[dup, , drop = FALSE]", qv(k))
    e <- run_code(code, df)
    res(txt(sprintf("%d rows belong to a duplicated key (%d surplus rows).", sum(e$dup), sum(duplicated(e$key)))),
        if (sum(e$dup)) tbl(utils::head(e$duplicates[do.call(order, e$duplicates[, k, drop = FALSE]), ], 50), "Duplicated rows (first 50)"), code = code)
  })

register("data.outliers", "Data", "Outlier investigation", group = "Assess",
  desc = "Flags values beyond 1.5 or 3 interquartile ranges from the quartiles (Tukey fences). Flagged values are for inspection, not automatic removal.",
  params = list(p_var("vars", "Numeric variables", kind = "numeric", multiple = TRUE)),
  fn = function(p, df) {
    code <- sprintf("out <- do.call(rbind, lapply(%s, function(v) {\n  x <- df[[v]]; qs <- quantile(x, c(.25, .75), na.rm = TRUE); i <- diff(qs)\n  data.frame(variable = v, n = sum(!is.na(x)), min = min(x, na.rm = TRUE), q1 = qs[1], median = median(x, na.rm = TRUE), q3 = qs[2], max = max(x, na.rm = TRUE),\n    mild = sum(x < qs[1] - 1.5 * i | x > qs[2] + 1.5 * i, na.rm = TRUE), extreme = sum(x < qs[1] - 3 * i | x > qs[2] + 3 * i, na.rm = TRUE))\n}))", qv(p$vars))
    e <- run_code(code, df)
    long <- do.call(rbind, lapply(p$vars, function(v) data.frame(variable = v, value = as.numeric(df[[v]]))))
    res(tbl(e$out, "Tukey fences", "mild: beyond 1.5 IQR; extreme: beyond 3 IQR."),
        plt(ggplot2::ggplot(long, ggplot2::aes(variable, value)) + ggplot2::geom_boxplot(fill = "#dbe9ee", outlier.colour = PAL[2]) +
              ggplot2::facet_wrap(~variable, scales = "free") + ggplot2::labs(x = NULL, y = NULL) + theme_epi() +
              ggplot2::theme(axis.text.x = ggplot2::element_blank()), "Box plots"), code = code)
  })

register("data.dictionary", "Data", "Data dictionary", group = "Assess",
  desc = "One row per variable: type, completeness, range or categories.",
  params = list(),
  fn = function(p, df) {
    code <- paste0(plain_type_code, "\ndict <- do.call(rbind, lapply(names(df), function(n) { x <- df[[n]]\n  data.frame(variable = n, type = plain_type(x), n = sum(!is.na(x)), missing = sum(is.na(x)), distinct = length(unique(na.omit(x))),\n    summary = if (all(is.na(x))) 'all missing' else if (inherits(x, c('Date', 'POSIXct', 'difftime'))) paste(unique(format(range(x, na.rm = TRUE))), collapse = ' to ')\n      else if (is.numeric(x)) sprintf('%.4g to %.4g, mean %.4g', min(x, na.rm = TRUE), max(x, na.rm = TRUE), mean(x, na.rm = TRUE)) else paste(head(names(sort(table(x), decreasing = TRUE)), 6), collapse = ', '))\n}))")
    if (any(vapply(df, function(v) !is.null(attr(v, "label")), TRUE))) code <- paste0(code, "\ndict$label <- vapply(df, function(x) paste(attr(x, 'label'), collapse = ' '), '')")
    e <- run_code(code, df)
    res(tbl(e$dict, "Data dictionary"), code = code)
  })

register("data.recode", "Data", "Recode a variable", group = "Prepare", transform = TRUE,
  desc = "Maps old values to new values into a new variable. Write one rule per line as old = new. Unlisted values are kept. Leave the right side empty, as in 999 =, to set a value to missing.",
  params = list(p_var("var", "Variable"), p_text("rules", "Rules (old = new, one per line)", required = TRUE, long = TRUE),
                p_text("new", "New variable name", required = TRUE), p_bool("factor", "Store as categories", TRUE)),
  fn = function(p, df) {
    rl <- trimws(strsplit(p$rules, "\n")[[1]]); rl <- rl[nzchar(rl)]; bad <- rl[!grepl("=", rl, fixed = TRUE)]; if (length(bad)) fail("This line is not a rule: ", bad[1], ". Write rules as old = new, one per line.")
    if (!length(rl)) fail("No valid rule found. Write rules as old = new.")
    from <- trimws(sub("=[^=]*$", "", rl)); to <- trimws(sub("^.*=", "", rl)); to[to == ""] <- "NA"; v <- df[[p$var]]   # the last = sign divides a rule, because a value can hold one
    if (is.numeric(v)) { k <- num(from); from <- ifelse(is.na(k), from, vapply(k, format, "", digits = 15, scientific = FALSE)) }
    same <- unique(from[duplicated(from)]); same <- same[vapply(same, function(k) length(unique(to[from == k])) > 1, TRUE)]; if (length(same)) fail("There are two different rules for ", same[1], ".")
    code <- sprintf("v <- df$%s; map <- setNames(%s, %s)\nold <- if (is.factor(v)) levels(v) else sort(unique(v))   # each value once, in order\nnew <- %s\nnew[new %%in%% names(map)] <- map[new[new %%in%% names(map)]]\nx <- unname(new)[match(v, old)]\nx[is.na(v)] <- map[\"NA\"]   # stays missing unless a rule for NA says otherwise\nx[x %%in%% \"NA\"] <- NA\ndf$%s <- %s",
                    bt(p$var), qv(to), qv(from), if (is.numeric(v)) "vapply(old, format, \"\", digits = 15, scientific = FALSE)" else "as.character(old)", bt(p$new), if (p$factor) "factor(x, intersect(new, x))" else "type.convert(x, as.is = TRUE)")
    r <- xform(code, df, paste("Recode", p$var, "into", p$new), c(p$var, p$new)); old <- if (is.factor(v)) levels(droplevels(v)) else sort(unique(v)); seen <- if (is.numeric(v)) vapply(old, format, "", digits = 15, scientific = FALSE) else as.character(old); idle <- setdiff(from, c(seen, if (anyNA(v)) "NA"))
    t <- as.data.frame(table(factor(ifelse(is.na(v), "(missing)", seen[match(v, old)]), unique(c(seen, "(missing)"))), ifelse(is.na(r$df[[p$new]]), "(missing)", as.character(r$df[[p$new]]))), stringsAsFactors = TRUE); t <- t[t$Freq > 0, ]; t <- t[order(t[[1]]), ]; names(t) <- c("old", "new", "rows")
    if (nrow(t) <= 40) r$blocks <- c(r$blocks, list(tbl(t, "Old and new values", if (isTRUE(p$factor)) sprintf("Order of the categories: %s. The first is the reference category in a model.", paste(levels(r$df[[p$new]]), collapse = ", ")))))
    if (length(idle)) r$review <- c(r$review, list(finding("warn", "A rule changed nothing", sprintf("No row has the value %s. Rules must match a value exactly, including capital letters and spaces. They do not understand ranges such as >= 5: use Categorise a numeric variable for those.", paste0("\"", idle, "\"", collapse = ", ")))))
    r
  })

# Conditions and expressions are typed by hand: say what is wrong in plain words before R's own parser does.
# The names an expression needs from outside: not the argument of function(x), nor a function handed to sapply, ave and the like.
TAKES_FUNCTION <- c("sapply", "lapply", "vapply", "mapply", "tapply", "ave", "Map", "Reduce", "Filter", "outer", "do.call")
free_names <- function(e, vars, bound = character()) {
  if (is.symbol(e)) { n <- as.character(e); return(if (nzchar(n) && !n %in% bound) n) }
  if (is.expression(e)) return(unique(unlist(lapply(as.list(e), free_names, vars, bound))))
  if (!is.call(e)) return(NULL)
  h <- if (is.symbol(e[[1]])) as.character(e[[1]]) else ""
  if (h %in% c("::", ":::")) return(NULL)
  if (h == "function") return(unique(unlist(lapply(c(as.list(e[[2]]), e[[3]]), free_names, vars, c(bound, names(e[[2]]))))))
  a <- as.list(e)[if (nzchar(h)) -1 else TRUE]
  if (h %in% TAKES_FUNCTION) a <- Filter(function(z) !(is.symbol(z) && nzchar(as.character(z)) && !as.character(z) %in% vars && exists(as.character(z), globalenv(), mode = "function")), a)
  unique(unlist(lapply(a, free_names, vars, bound)))
}
# Expressions that R runs without complaint and that give something else than was meant.
check_types <- function(e, df, what, help) {
  if (!is.call(e)) return(invisible()); h <- if (is.symbol(e[[1]])) as.character(e[[1]]) else ""; a <- as.list(e)[-1]; a <- a[!vapply(a, function(z) is.symbol(z) && !nzchar(as.character(z)), TRUE)]
  col <- function(z) { while (is.call(z) && identical(z[[1]], as.name("("))) z <- z[[2]]; if (is.symbol(z) && as.character(z) %in% names(df)) as.character(z) }
  value <- function(z) if (!length(all.vars(z))) tryCatch(eval(z, baseenv()), error = function(e) NULL)
  if (h %in% c("=", "<-", "<<-", "->")) fail("Use == (two equals signs) to compare values in this ", what, ".", help)
  if (h %in% c("<", ">", "<=", ">=") && length(a) == 2) for (k in 1:2) { n <- col(a[[k]]); v <- value(a[[3 - k]]); if (is.null(n) || is.null(v)) next; x <- df[[n]]
    if (is_text(x) && !is.ordered(x) && is.numeric(v)) fail(n, " is stored as ", if (is.factor(x)) "categories" else "text", ", so it cannot be compared with a number: \"10\" would come before \"9\". Turn it into a number first with Change variable type.")
    if (is.numeric(x) && is.character(v)) fail(n, " is a number. Write the value without quotes, or it is compared as text, in which \"10\" comes before \"9\".")
    if (inherits(x, c("Date", "POSIXct")) && is.numeric(v)) fail(n, " is a date. Write the date in quotes, year first, such as ", n, " >= \"2024-03-31\".") }
  code_of <- function(z, instead) { n <- col(z); if (!is.null(n) && is.factor(df[[n]])) fail(n, " is stored as categories. ", h, "() would use the position of each category in the list (1, 2, 3) and not its name. ", instead) }
  if (h %in% c("as.numeric", "as.integer", "as.double") && length(a)) code_of(a[[1]], sprintf("Write %s(as.character(%s)), or turn it into a number first with Change variable type.", h, col(a[[1]]) %||% ""))
  if (h %in% c("ifelse", "if_else") && length(a) > 1) for (z in a[-1]) code_of(z, sprintf("Write as.character(%s) there.", col(z) %||% ""))
  for (z in as.list(e)) check_types(z, df, what, help)
}
check_expr <- function(x, df, what = "condition", example = "age >= 18 & sex == \"female\"") {
  help <- paste0(" For example: ", example)
  if (grepl("\\b(and|or|not)\\b", gsub("\"[^\"]*\"|'[^']*'", "", x), ignore.case = TRUE)) fail("Write & instead of \"and\", | instead of \"or\" and ! instead of \"not\" in this ", what, ".", help)
  bare <- gsub("\"[^\"]*\"|'[^']*'", "", x); if (what == "condition" && grepl("(^|[^<>=!])=($|[^=])", bare) && !grepl("\\(.*=.*\\)", bare)) fail("Use == (two equals signs) to compare values in this ", what, ".", help)
  if (grepl("[\u201c\u201d\u2018\u2019]", x)) fail("Use straight quotes (\") around text in this ", what, ".", help)
  ex <- tryCatch(parse(text = x), error = function(e) fail("This ", what, " is not complete or has a typing mistake: ", x, ".", help))
  if (length(ex) != 1) fail("Write one ", what, " only.", help)
  check_types(ex[[1]], df, what, help)
  no <- setdiff(free_names(ex, names(df)), c(names(df), "pi", "T", "F", "LETTERS", "letters", "month.name", "month.abb"))
  if (length(no)) fail(paste0("\"", no, "\"", collapse = ", "), if (length(no) == 1) " is not a variable" else " are not variables", " in this dataset. Put text values in quotes, and write names exactly as they appear in the list on the left.", help)
  x
}
# A result that is missing although every input is there points to a mistake in the expression.
none_lost <- function(r, p, df) { v <- intersect(all.vars(parse(text = p$expr)), names(df)); x <- r$df[[p$new]]; k <- if (length(v)) sum(is.na(x) & stats::complete.cases(df[, v, drop = FALSE])) else 0
  if (k) r$review <- c(r$review, list(finding("warn", "Rows without a result", sprintf("%d %s no result although no value is missing in %s. Text or categories in a calculation, the logarithm of a negative number, or 0 divided by 0 do this.", k, if (k == 1) "row has" else "rows have", paste(v, collapse = ", "))))); r }
register("data.compute", "Data", "Compute a variable", group = "Prepare", transform = TRUE,
  desc = "Creates a variable from an R expression that uses the other variables, for example weight / (height / 100)^2.",
  params = list(p_text("new", "New variable name", required = TRUE), p_text("expr", "Expression", required = TRUE)),
  fn = function(p, df) xform(sprintf("df$%s <- with(df, %s)", bt(p$new), check_expr(p$expr, df, "expression", "weight / (height / 100)^2")), df, paste("Compute", p$new), p$new) |> none_lost(p, df))

register("data.categorise", "Data", "Categorise a numeric variable", group = "Prepare", transform = TRUE,
  desc = "Cuts a numeric variable at the given points, or into quantile groups.",
  params = list(p_var("var", "Variable", kind = "numeric"), p_text("breaks", "Cut points, comma separated (blank to use quantiles)"),
                p_num("groups", "Quantile groups", 4, min = 2, max = 20, required = FALSE), p_text("new", "New variable name", required = TRUE),
                p_bool("right", "Intervals closed on the right", FALSE)),
  fn = function(p, df) {
    if (has(p$breaks) && anyNA(num(strsplit(p$breaks, ",")[[1]]))) fail("Write the cut points as numbers with a comma between them, such as 18.5, 25, 30.")
    br <- if (has(p$breaks)) sprintf("c(-Inf, %s, Inf)", p$breaks) else
      sprintf("unique(quantile(df$%s, seq(0, 1, length.out = %d), na.rm = TRUE))", bt(p$var), as.integer(p$groups) + 1L)
    r <- xform(sprintf("df$%s <- cut(df$%s, breaks = %s, right = %s, include.lowest = TRUE, dig.lab = 10)   # dig.lab: the labels give the limits in full", bt(p$new), bt(p$var), br, p$right), df,
          paste("Categorise", p$var), c(p$var, p$new))
    g <- table(r$df[[p$new]]); r$blocks <- c(r$blocks, list(tbl(data.frame(group = names(g), rows = as.integer(g)), "Groups", if (p$right) "( means the limit is not in the group, ] that it is." else "[ means the limit is in the group, ) that it is not.")))
    if (!has(p$breaks) && length(g) < p$groups) r$review <- c(r$review, list(finding("warn", "Fewer groups than asked", sprintf("Many rows of %s have the same value, so %d equal groups cannot be made. There are %d groups, of %s rows.", p$var, as.integer(p$groups), length(g), paste(g, collapse = ", ")))))
    r
  })

register("data.filter", "Data", "Apply eligibility criteria", group = "Prepare", transform = TRUE,
  desc = "Keeps the rows that meet a condition, for example age >= 18 & !is.na(sex). Rows where the condition is missing are dropped.",
  params = list(p_text("cond", "Condition", required = TRUE)),
  fn = function(p, df) {
    r <- xform(sprintf("keep <- with(df, %s)\nunknown <- sum(is.na(keep))   # rows where a value is missing, so that the condition cannot be judged\ndf <- df[keep %%in%% TRUE, , drop = FALSE]", check_expr(p$cond, df)), df, paste("Keep rows where", p$cond))
    k <- sum(is.na(rep_len(eval(parse(text = p$cond), df), nrow(df)))); if (k) r$review <- list(finding("warn", "Dropped because a value is missing", sprintf("%d of the %d rows that were dropped have a missing value, so the condition could not be judged for them. Report them apart from the rows that did not meet it.", k, nrow(df) - nrow(r$df)))); r
  })

register("data.type", "Data", "Change variable type", group = "Prepare", transform = TRUE,
  desc = "Converts variables to categories, numbers, or dates.",
  params = list(p_var("vars", "Variables", multiple = TRUE), p_choice("to", "Convert to", c("categories", "number", "date", "text")),
                p_text("ref", "Reference category (categories only, one variable)"),
                p_choice("datefmt", "How the dates are written (dates only)", c("year-month-day (2024-03-31)", "day/month/year (31/03/2024)", "month/day/year (03/31/2024)"))),
  fn = function(p, df) {
    how <- substr(p$datefmt %||% "year", 1, 3); at <- switch(how, day = c(3, 2, 1), mon = c(3, 1, 2), 1:3)   # where the year, the month and the day stand
    f <- switch(p$to, categories = "factor(df[[v]])", number = "if (is.logical(df[[v]])) as.integer(df[[v]]) else as.numeric(as.character(df[[v]]))", date = "to_date(df[[v]])", text = "as.character(df[[v]])")
    # as.Date() alone reads 31/03/24 as the year 24 and 31-03-2024 as the year 31, so each value has to match the way of writing in full.
    pre <- if (p$to == "date") sprintf("to_date <- function(x) {\n  if (inherits(x, c(\"Date\", \"POSIXct\"))) return(as.Date(format(x, \"%%Y-%%m-%%d\")))\n  x <- trimws(as.character(x)); form <- %s\n  year <- sub(form, \"\\\\%d\", x); short <- nchar(year) == 2   # two digits: 00 to 68 are 2000 to 2068, 69 to 99 are 1969 to 1999\n  year <- paste0(ifelse(!short, \"\", ifelse(year < \"69\", \"20\", \"19\")), year)\n  as.Date(ifelse(grepl(form, x), paste(year, sub(form, \"\\\\%d\", x), sub(form, \"\\\\%d\", x), sep = \"-\"), NA), format = \"%%Y-%%m-%%d\")   # a day that does not exist becomes missing\n}\n",
      q(if (at[1] == 1) "^([12][0-9]{3})[-/.]([0-9]{1,2})[-/.]([0-9]{1,2})([ T].*)?$" else "^([0-9]{1,2})[-/.]([0-9]{1,2})[-/.]([12][0-9]{3}|[0-9]{2})([ T].*)?$"), at[1], at[2], at[3]) else ""
    code <- sprintf("%sfor (v in %s) df[[v]] <- %s", pre, qv(p$vars), f)
    if (p$to == "categories" && has(p$ref)) code <- paste0(code, sprintf("\ndf$%s <- relevel(df$%s, ref = %s)", bt(p$vars[1]), bt(p$vars[1]), q(p$ref)))
    r <- xform(code, df, paste("Convert", paste(p$vars, collapse = ", "), "to", p$to), p$vars)
    # Say which values could not be converted. They must not vanish unseen.
    for (v in p$vars) { old <- trimws(as.character(df[[v]])); had <- !is.na(old) & nzchar(old); lost <- had & is.na(r$df[[v]]); if (!any(lost)) next
      eg <- paste0("\"", utils::head(unique(old[lost]), 3), "\"", collapse = ", "); tip <- if (p$to == "number") " A number is read only when it is written with digits and a decimal point, without a comma, a unit or a sign such as <." else sprintf(" Chosen way of writing: %s.", p$datefmt)
      if (all(lost[had])) fail("None of the values of ", v, " could be read as a ", p$to, ", so nothing was changed. Examples: ", eg, ".", tip)
      r$review <- c(r$review, list(finding("warn", sprintf("%s: %d %s missing", v, sum(lost), if (sum(lost) == 1) "value became" else "values became"), sprintf("%d of %d values could not be read as a %s and are now missing, for example %s.%s Undo this step if they matter, and correct them first.", sum(lost), sum(had), p$to, eg, tip)))) }
    if (p$to == "date") for (v in p$vars) { k <- sum(grepl("[-/.][0-9]{2}([ T].*)?$", trimws(as.character(df[[v]]))) & !is.na(r$df[[v]])); if (k && how != "yea" && !inherits(df[[v]], c("Date", "POSIXct"))) r$review <- c(r$review, list(finding("warn", "Years written with two digits", sprintf("%s holds two-digit years (%d of its dates). 00 to 68 were read as 2000 to 2068 and 69 to 99 as 1969 to 1999.%s", v, k, if (late <- sum(r$df[[v]] > Sys.Date(), na.rm = TRUE)) sprintf(" %d now %s in the future. For dates of birth the century is wrong there: write the year with four digits in the source.", late, if (late == 1) "lies" else "lie") else "")))) }
    r
  })

# Published scoring rules only. The questions themselves are not in the app: they belong to their owners.
INSTRUMENTS <- list(
  "PHQ-9 (depression)" = list(n = 9, lo = 0, hi = 3, cuts = c(5, 10, 15, 20), labels = c("minimal", "mild", "moderate", "moderately severe", "severe"), from = "Kroenke, Spitzer and Williams 2001; PHQ and GAD-7 instruction manual", terms = "Free to use, no permission needed."),
  "PHQ-2 (depression, short)" = list(n = 2, lo = 0, hi = 3, cuts = 3, labels = c("negative screen", "positive screen"), from = "Kroenke, Spitzer and Williams 2003; PHQ and GAD-7 instruction manual", terms = "Free to use, no permission needed."),
  "GAD-7 (anxiety)" = list(n = 7, lo = 0, hi = 3, cuts = c(5, 10, 15), labels = c("minimal", "mild", "moderate", "severe"), from = "Spitzer, Kroenke, Williams and Lowe 2006; PHQ and GAD-7 instruction manual", terms = "Free to use, no permission needed."),
  "GAD-2 (anxiety, short)" = list(n = 2, lo = 0, hi = 3, cuts = 3, labels = c("negative screen", "positive screen"), from = "Kroenke and others 2007; PHQ and GAD-7 instruction manual", terms = "Free to use, no permission needed."),
  "AUDIT (alcohol)" = list(n = 10, lo = 0, hi = 4, only = list(`9` = c(0, 2, 4), `10` = c(0, 2, 4)), cuts = c(8, 16, 20), labels = c("zone I", "zone II", "zone III", "zone IV"), from = "Babor and others, AUDIT manual, 2nd edition, WHO 2001", terms = "WHO allows free use that is not for sale. The manual suggests a cut-off of 7 instead of 8 for women and for men over 65."),
  "AUDIT-C (alcohol, short)" = list(n = 3, lo = 0, hi = 4, from = "Bush and others 1998", terms = "The usual cut-offs differ by sex: 4 or more for men, 3 or more for women. Set them with a recode after scoring."),
  "WHO-5 (well-being)" = list(n = 5, lo = 0, hi = 5, times = 4, cuts = 50, labels = c("poor well-being", "not poor"), from = "World Health Organization 1998, 2024 edition", terms = "Licence CC BY-NC-SA 3.0 IGO: not for commercial use. The score runs from 0 to 100 and a higher score is better."),
  "K6 (psychological distress)" = list(n = 6, lo = 0, hi = 4, cuts = 13, labels = c("below 13", "serious distress"), from = "Kessler and others 2002 and 2003", terms = "0 must mean none of the time and 4 all of the time; many questionnaires print the answers the other way round. The cut-off of 13 was set for the United States population."),
  "K10 (psychological distress)" = list(n = 10, lo = 1, hi = 5, cuts = c(16, 22, 30), labels = c("low", "moderate", "high", "very high"), from = "Kessler and others 2002; bands used by the Australian Bureau of Statistics", terms = "1 must mean none of the time and 5 all of the time. The bands are the Australian ones; other countries use others."),
  "CES-D (depression, 20 items)" = list(n = 20, lo = 0, hi = 3, rev = c(4, 8, 12, 16), cuts = 16, labels = c("below 16", "16 or more"), from = "Radloff 1977", terms = "In the public domain."),
  "EPDS (postnatal depression)" = list(n = 10, lo = 0, hi = 3, rev = c(3, 5:10), cuts = c(10, 13), labels = c("0 to 9", "10 to 12", "13 or more"), from = "Cox, Holden and Sagovsky 1987", terms = "Copyright of the Royal College of Psychiatrists: the questionnaire may be reproduced if the authors, title and source are quoted. Any answer above 0 on item 10 (self-harm) needs follow-up whatever the total."))

own_only <- function(param) only_if(param, "instrument", "my own scale")
register("data.scale", "Data", "Scale builder", group = "Prepare", transform = TRUE,
  desc = "Scores a questionnaire: a published instrument by its own rules, or your own scale with reverse coded items, a missing item rule and thresholds. The item variables are kept; the score is a new variable.",
  params = list(p_choice("instrument", "Instrument", c("my own scale", names(INSTRUMENTS))), p_var("items", "Items", kind = "numeric", multiple = TRUE, help = "For a published instrument, the items are taken in the order they appear in the dataset, which must be the order of the questionnaire."),
                only_if(p_choice("coding", "How the answers were entered", c("as in the scoring manual", "one higher than in the manual")), "instrument", names(INSTRUMENTS)),
                only_if(p_choice("reversed", "Items the manual scores in reverse", c("reverse them now", "already reversed in the data")), "instrument", names(Filter(function(i) length(i$rev), INSTRUMENTS))),
                own_only(p_var("reverse", "Reverse coded items", kind = "numeric", multiple = TRUE, required = FALSE)),
                own_only(p_num("lo", "Lowest item value", 0)), own_only(p_num("hi", "Highest item value", 3)),
                own_only(p_choice("score", "Score", c("sum", "mean"))),
                p_num("max_missing", "Items allowed to be missing", 0, min = 0, help = "With more missing items the score is missing. Otherwise missing items take the person's mean of answered items (prorating)."),
                p_text("new", "Score variable name", required = TRUE),
                own_only(p_text("cuts", "Thresholds, comma separated (optional)", help = "For example 5, 10, 15")),
                own_only(p_text("labels", "Category labels, comma separated (optional)"))),
  fn = function(p, df) {
    ins <- INSTRUMENTS[[p$instrument %||% ""]]; shift <- 0; pre <- NULL; vars <- p$items
    if (!is.null(ins)) {
      vars <- names(df)[names(df) %in% p$items]
      if (length(vars) != ins$n) fail(p$instrument, " has ", ins$n, " items; you chose ", length(vars), ".")
      if (identical(p$coding, "one higher than in the manual")) shift <- 1
      p$items <- vars; p$reverse <- if (length(ins$rev) && !identical(p$reversed, "already reversed in the data")) vars[ins$rev]; p$lo <- ins$lo; p$hi <- ins$hi
      p$score <- "sum"; p$cuts <- if (length(ins$cuts)) paste(ins$cuts, collapse = ", "); p$labels <- if (length(ins$cuts)) paste(ins$labels, collapse = ", ")
      pre <- paste0("# ", p$instrument, ", scored as in: ", ins$from, "\n")
    }
    if (!has(p$lo) || !has(p$hi)) fail("Give the lowest and highest item values.")
    for (i in seq_along(vars)) { x <- df[[vars[i]]] - shift; ok <- if (!is.null(ins$only[[as.character(i)]])) ins$only[[as.character(i)]] else if (!is.null(ins)) p$lo:p$hi
      bad <- sort(unique(x[!is.na(x) & (if (is.null(ok)) x < p$lo | x > p$hi else !x %in% ok)]))
      if (length(bad)) fail(vars[i], if (!is.null(ins)) paste0(" (item ", i, ")"), " has values that cannot be scored: ", paste(utils::head(bad + shift, 5), collapse = ", "), ". Allowed: ", if (is.null(ok)) paste(p$lo, "to", p$hi) else paste(ok + shift, collapse = ", "), ". Set codes for missing answers to missing first.") }
    rev <- intersect(p$reverse %||% character(), p$items)
    code <- sprintf("%sitems <- df[, %s, drop = FALSE]%s\n", pre %||% "", qv(p$items), if (shift) " - 1" else "")
    if (length(rev)) code <- paste0(code, sprintf("items[, %s] <- %s + %s - items[, %s]\n", qv(rev), p$lo, p$hi, qv(rev)))
    code <- paste0(code, sprintf("n_miss <- rowSums(is.na(items))\nprorated <- round(rowMeans(items, na.rm = TRUE)%s, 10)   # without rounding 15 can come out as 14.999999999999998, below a threshold of 15\ndf$%s <- ifelse(n_miss > %s, NA, prorated)",
                                 if (p$score == "sum") sprintf(" * %d", length(p$items) * (ins$times %||% 1)) else "", bt(p$new), p$max_missing))
    show <- p$new
    if (has(p$cuts)) {
      nm <- paste0(p$new, "_cat")
      lab <- if (has(p$labels)) sprintf(", labels = %s", qv(trimws(strsplit(p$labels, ",")[[1]]))) else ""
      code <- paste0(code, sprintf("\ndf$%s <- cut(df$%s, breaks = c(-Inf, %s, Inf), right = FALSE, dig.lab = 10%s)", bt(nm), bt(p$new), p$cuts, lab))
      show <- c(show, nm)
    }
    r <- xform(code, df, paste("Score scale", p$new), show)
    if (!is.null(ins)) { lab <- vapply(vars, function(v) attr(df[[v]], "label", exact = TRUE) %||% "", "")
      m <- data.frame(item = seq_along(vars), variable = vars, label = lab, reversed = ifelse(vars %in% rev, "yes", "no")); if (!any(nzchar(lab))) m$label <- NULL
      r$blocks <- c(r$blocks, list(tbl(m, "Which variable was taken as which item", "If a row is wrong, the score is wrong: put the variables in the order of the questionnaire first.")))
      r$review <- list(finding("info", "Scoring rules used", paste0(ins$from, ". ", ins$terms)),
        if (p$max_missing > 0) finding("warn", "Missing answers", "Replacing a missing answer by the person's own mean is a common convention, not a rule from this instrument's manual. Report how many scores it affects.")) ; r$review <- Filter(Negate(is.null), r$review) }
    r
  })

register("data.merge", "Data", "Merge two datasets", group = "Prepare", transform = TRUE,
  desc = "Joins another open dataset to this one on key variables.",
  params = list(p_dataset("other", "Other dataset"), p_var("by", "Key variables", multiple = TRUE),
                p_choice("how", "Keep", c("rows in this dataset", "rows in both", "all rows"))),
  fn = function(p, df) {
    o <- .E$data[[p$other]]$df; if (is.null(o)) fail("Dataset not open: ", p$other)
    keys <- unlist(p$by); no <- setdiff(keys, names(o)); if (length(no)) fail("Key variable not in the dataset ", p$other, ": ", paste(no, collapse = ", "), ". The key needs the same name in both datasets.")
    how <- switch(p$how, "rows in this dataset" = ", all.x = TRUE", "rows in both" = "", "all rows" = ", all = TRUE")
    code <- sprintf("keys <- %s; other <- datasets[[%s]]\n# merge() alone would match one missing key with another. A number of its own keeps such a row apart.\nno_key <- function(d) Reduce(`|`, lapply(d[keys], function(v) is.na(v) | !nzchar(trimws(as.character(v)))))\ndf$.row <- ifelse(no_key(df), seq_len(nrow(df)), 0)\nother$.row <- ifelse(no_key(other), -seq_len(nrow(other)), 0)\ndf <- merge(df, other, by = c(keys, \".row\")%s)\ndf$.row <- NULL", qv(keys), q(p$other), how)
    out <- run_code(code, df, list(datasets = lapply(.E$data, function(d) d$df)))$df
    id <- function(d) do.call(paste, c(lapply(d[keys], as.character), sep = "\r")); none <- function(d) Reduce(`|`, lapply(d[keys], function(v) is.na(v) | !nzchar(trimws(as.character(v)))))
    a <- id(df)[!none(df)]; b <- id(o)[!none(o)]; hit <- a %in% b; many <- sum(a %in% b[duplicated(b)]); same <- setdiff(intersect(names(df), names(o)), keys)
    t <- data.frame(quantity = c("Rows in this dataset", "of these, with a match in the other dataset", "of these, without a key", "Rows in the other dataset", "of these, with a match in this dataset", "of these, without a key", "Rows after merging"), number = c(nrow(df), sum(hit), sum(none(df)), nrow(o), sum(b %in% a), sum(none(o)), nrow(out)))
    r <- res(txt(sprintf("Merged: %d rows before, %d rows after.", nrow(df), nrow(out))), tbl(t, "What was matched", "A row without a key is never matched."), code = code, df = out)
    r$review <- c(if (!any(hit)) list(finding("issue", "No row was matched", sprintf("No key in this dataset occurs in %s. Check that the keys are written the same way in both, with the same zeros, spaces and capital letters.", p$other))),
      if (many) list(finding("warn", "Rows were repeated", sprintf("%d %s of this dataset %s more than one row in %s, because the key repeats there, and so came out more than once. Check for duplicates before analysing.%s", many, if (many == 1) "row" else "rows", if (many == 1) "matches" else "match", p$other, if (anyDuplicated(a[hit])) " The key also repeats in this dataset, so every pair of rows with the same key was made." else ""))),
      if (sum(none(df)) + sum(none(o))) list(finding("warn", "Rows without a key", sprintf("The key is missing in %d rows of this dataset and in %d rows of %s. They were not matched with anything%s.", sum(none(df)), sum(none(o)), p$other, switch(p$how, "rows in this dataset" = "; those of this dataset were kept", "rows in both" = " and were left out", " and were kept as rows of their own")))),
      if (length(same)) list(finding("info", "Variables with the same name", sprintf("%s: present in both datasets. The one from this dataset now ends in .x and the one from %s in .y.", paste(same, collapse = ", "), p$other))))
    r$label <- paste("Merge with", p$other); r
  })

register("data.reshape_long", "Data", "Restructure wide to long", group = "Prepare", transform = TRUE, pkgs = "tidyr",
  desc = "Turns repeated measure columns into one row per person and time.",
  params = list(p_var("cols", "Repeated measure columns", multiple = TRUE), p_text("names_to", "Name of the time variable", "time", required = TRUE),
                p_text("values_to", "Name of the value variable", "value", required = TRUE)),
  fn = function(p, df) xform(sprintf("df <- as.data.frame(tidyr::pivot_longer(df, cols = dplyr::all_of(%s), names_to = %s, values_to = %s))", qv(p$cols), q(p$names_to), q(p$values_to)),
                             df, "Wide to long", c(p$names_to, p$values_to)))

register("data.reshape_wide", "Data", "Restructure long to wide", group = "Prepare", transform = TRUE, pkgs = "tidyr",
  desc = "Turns one row per person and time into one row per person.",
  params = list(p_var("names_from", "Time variable"), p_var("values_from", "Value variable")),
  fn = function(p, df) {
    rest <- setdiff(names(df), c(p$names_from, p$values_from)); if (!length(rest)) fail("Nothing says which rows belong to the same person. The dataset needs an identifier beside the time and the value.")
    if (k <- sum(duplicated(df[, c(rest, p$names_from), drop = FALSE]))) fail(sprintf("%d %s a person and a time that another row already has, so there would be two values for one cell. Find them with Duplicate detection, or add a variable that tells them apart.", k, if (k == 1) "row repeats" else "rows repeat"))
    r <- xform(sprintf("old <- names(df)\ndf <- as.data.frame(tidyr::pivot_wider(df, names_from = %s, values_from = %s, names_prefix = %s))\nmade <- !names(df) %%in%% old\nnames(df)[made] <- gsub(\"[^[:alnum:]_.]+\", \"_\", gsub(\">\", \"over_\", gsub(\"<\", \"under_\", names(df)[made])))\nnames(df) <- make.unique(names(df), sep = \"_\")", bt(p$names_from), bt(p$values_from), q(paste0(p$values_from, "_"))),
                             df, "Long to wide")
    # A column that differs between the rows of one person, such as the date of the visit, keeps those rows apart.
    n <- function(k) nrow(unique(df[, k, drop = FALSE])); id <- Filter(function(k) n(k) < nrow(r$df) && !anyDuplicated(df[, c(k, p$names_from)]), rest); id <- id[order(vapply(id, n, 1L))][1]
    vary <- if (!is.na(id)) Filter(function(k) n(c(id, k)) > n(id), setdiff(rest, id))
    r$review <- list(if (length(vary)) finding("warn", "People still have several rows", sprintf("%s changed between the rows of the same %s, so they could not be joined into one row. The empty cells come from this. Undo this step, leave those variables out or spread them as well, and run it again.", paste(vary, collapse = ", "), id))
                     else finding("info", "Empty cells are missing visits", "Check that they were missed and not lost in the data."))
    r
  })

register("data.impute", "Data", "Multiple imputation (chained equations)", group = "Missing data", pkgs = "mice", stochastic = TRUE,
  desc = "Imputes missing values with mice, fits a regression in each imputed dataset and pools with Rubin's rules. Compare with the complete case result.",
  assumptions = "Data are missing at random given the variables in the imputation model. Include the outcome and auxiliary variables related to missingness.",
  params = list(p_var("outcome", "Outcome"), p_var("preds", "Predictors", multiple = TRUE),
                p_var("aux", "Auxiliary variables for imputation only", multiple = TRUE, required = FALSE),
                p_choice("family", "Model", c("linear", "logistic", "Poisson")), p_num("m", "Imputed datasets", 20, min = 2, max = 200),
                p_num("maxit", "Iterations", 10, min = 1, max = 100)),
  fn = function(p, df) {
    fam <- switch(p$family, linear = "gaussian", logistic = "binomial", Poisson = "poisson")
    v <- unique(c(p$outcome, p$preds, p$aux))
    f <- sprintf("%s ~ %s", bt(p$outcome), rhs(p$preds))
    if (p$family == "logistic") { y <- df[[p$outcome]]; u <- unique(y[!is.na(y)]); if (length(u) != 2 || is.numeric(y) && !all(u %in% 0:1)) fail(p$outcome, " must have two values: 0 and 1, or two categories. Change it with Recode a variable first.") }
    code <- sprintf("d <- df[, %s, drop = FALSE]\nd[] <- lapply(d, function(x) if (is.character(x)) factor(x) else x)   # mice imputes categories, not text\nimp <- mice(d, m = %d, maxit = %d, printFlag = FALSE)\nfits <- with(imp, glm(%s, family = %s))\npooled <- summary(pool(fits), conf.int = TRUE)\ncomplete_case <- glm(%s, family = %s, data = d)",
                    qv(v), as.integer(p$m), as.integer(p$maxit), f, fam, f, fam)
    e <- run_code(code, df)
    po <- e$pooled; ex <- p$family != "linear"
    tr <- function(x) if (ex) exp(x) else x
    t1 <- data.frame(term = as.character(po$term), estimate = tr(po$estimate), lower = tr(po$`conf.low`), upper = tr(po$`conf.high`), p = po$p.value)
    cc <- summary(e$complete_case)$coefficients; k <- if (ex) stats::qnorm(.975) else stats::qt(.975, e$complete_case$df.residual); ci <- cbind(cc[, 1] - k * cc[, 2], cc[, 1] + k * cc[, 2])
    used <- range(vapply(e$fits$analyses, stats::nobs, 1)); y <- e$d[[p$outcome]]; lost <- unique(e$imp$loggedEvents$out)
    t2 <- data.frame(term = rownames(cc), estimate = tr(cc[, 1]), lower = tr(ci[, 1]), upper = tr(ci[, 2]), p = cc[, 4])
    nm <- if (ex) (if (p$family == "logistic") "odds ratio" else "rate ratio") else "coefficient"
    names(t1)[2] <- names(t2)[2] <- nm
    res(txt(c(sprintf("Each fit after imputation uses %s of %d rows.", if (used[1] == used[2]) used[1] else paste(used, collapse = " to "), nrow(df)), if (p$family == "logistic" && is.factor(y)) sprintf("Event: %s = %s.", p$outcome, levels(y)[2]), sprintf("Imputation methods used: %s.", paste(sprintf("%s (%s)", names(e$imp$method)[e$imp$method != ""], e$imp$method[e$imp$method != ""]), collapse = ", ")))),
        tbl(t1, sprintf("Pooled over %d imputations (Rubin's rules)", as.integer(p$m)), "95% confidence intervals."),
        tbl(t2, sprintf("Complete case analysis (n = %d)", stats::nobs(e$complete_case)), if (ex) "Wald 95% confidence intervals." else "t based 95% confidence intervals."),
        if (any(vapply(e$d, function(x) is.numeric(x) && anyNA(x), TRUE))) plt(print(mice::densityplot(e$imp)), "Observed (blue) and imputed (red) distributions"),
        code = code, review = list(finding("info", "Missing at random", "Multiple imputation assumes missingness depends only on observed variables. If the pooled and complete case results differ, report both and discuss why."),
          if (used[1] < nrow(df)) finding("warn", "Rows left out after imputation", sprintf("%d rows still miss a value, so they are not in every fit.", nrow(df) - as.integer(used[1]))),
          if (length(lost)) finding("warn", "Variables left out of the imputation", sprintf("%s could not be used to predict the missing values, because %s always the same value or repeats another variable.", paste(lost, collapse = ", "), if (length(lost) == 1) "it has" else "each has"))))
  })
