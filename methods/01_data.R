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
  desc = "Missing values per variable, missingness patterns, and a check of whether missingness relates to other variables.",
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
    code <- "dict <- do.call(rbind, lapply(names(df), function(n) { x <- df[[n]]\n  data.frame(variable = n, type = class(x)[1], n = sum(!is.na(x)), missing = sum(is.na(x)), distinct = length(unique(na.omit(x))),\n    summary = if (all(is.na(x))) 'all missing' else if (is.numeric(x)) sprintf('%.4g to %.4g, mean %.4g', min(x, na.rm = TRUE), max(x, na.rm = TRUE), mean(x, na.rm = TRUE)) else paste(head(names(sort(table(x), decreasing = TRUE)), 6), collapse = ', '))\n}))"
    if (any(vapply(df, function(v) !is.null(attr(v, "label")), TRUE))) code <- paste0(code, "\ndict$label <- vapply(df, function(x) paste(attr(x, 'label'), collapse = ' '), '')")
    e <- run_code(code, df)
    res(tbl(e$dict, "Data dictionary"), code = code)
  })

register("data.recode", "Data", "Recode a variable", group = "Prepare", transform = TRUE,
  desc = "Maps old values to new values into a new variable. Write one rule per line as old = new. Unlisted values are kept.",
  params = list(p_var("var", "Variable"), p_text("rules", "Rules (old = new, one per line)", required = TRUE, long = TRUE),
                p_text("new", "New variable name", required = TRUE), p_bool("factor", "Store as categories", TRUE)),
  fn = function(p, df) {
    rl <- strsplit(trimws(strsplit(p$rules, "\n")[[1]]), "\\s*=\\s*"); rl <- rl[vapply(rl, length, 1L) == 2]
    if (!length(rl)) fail("No valid rule found. Write rules as old = new.")
    from <- vapply(rl, `[`, "", 1); to <- vapply(rl, `[`, "", 2)
    code <- sprintf("x <- as.character(df$%s)\nmap <- setNames(%s, %s)\nx[x %%in%% names(map)] <- map[x[x %%in%% names(map)]]\nx[x == \"NA\"] <- NA\ndf$%s <- %s",
                    bt(p$var), qv(to), qv(from), bt(p$new), if (p$factor) "factor(x)" else "type.convert(x, as.is = TRUE)")
    xform(code, df, paste("Recode", p$var, "into", p$new), c(p$var, p$new))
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
check_expr <- function(x, df, what = "condition", example = "age >= 18 & sex == \"female\"") {
  help <- paste0(" For example: ", example)
  if (grepl("\\b(and|or|not)\\b", gsub("\"[^\"]*\"|'[^']*'", "", x), ignore.case = TRUE)) fail("Write & instead of \"and\", | instead of \"or\" and ! instead of \"not\" in this ", what, ".", help)
  bare <- gsub("\"[^\"]*\"|'[^']*'", "", x); if (what == "condition" && grepl("(^|[^<>=!])=($|[^=])", bare) && !grepl("\\(.*=.*\\)", bare)) fail("Use == (two equals signs) to compare values in this ", what, ".", help)
  if (grepl("[\u201c\u201d\u2018\u2019]", x)) fail("Use straight quotes (\") around text in this ", what, ".", help)
  ex <- tryCatch(parse(text = x), error = function(e) fail("This ", what, " is not complete or has a typing mistake: ", x, ".", help))
  if (length(ex) != 1) fail("Write one ", what, " only.", help)
  no <- setdiff(free_names(ex, names(df)), c(names(df), "pi", "T", "F", "LETTERS", "letters", "month.name", "month.abb"))
  if (length(no)) fail(paste0("\"", no, "\"", collapse = ", "), if (length(no) == 1) " is not a variable" else " are not variables", " in this dataset. Put text values in quotes, and write names exactly as they appear in the list on the left.", help)
  x
}
register("data.compute", "Data", "Compute a variable", group = "Prepare", transform = TRUE,
  desc = "Creates a variable from an R expression that uses the other variables, for example weight / (height / 100)^2.",
  params = list(p_text("new", "New variable name", required = TRUE), p_text("expr", "Expression", required = TRUE)),
  fn = function(p, df) xform(sprintf("df$%s <- with(df, %s)", bt(p$new), check_expr(p$expr, df, "expression", "weight / (height / 100)^2")), df, paste("Compute", p$new), p$new))

register("data.categorise", "Data", "Categorise a numeric variable", group = "Prepare", transform = TRUE,
  desc = "Cuts a numeric variable at the given points, or into quantile groups.",
  params = list(p_var("var", "Variable", kind = "numeric"), p_text("breaks", "Cut points, comma separated (blank to use quantiles)"),
                p_num("groups", "Quantile groups", 4, min = 2, max = 20, required = FALSE), p_text("new", "New variable name", required = TRUE),
                p_bool("right", "Intervals closed on the right", FALSE)),
  fn = function(p, df) {
    br <- if (has(p$breaks)) sprintf("c(-Inf, %s, Inf)", p$breaks) else
      sprintf("unique(quantile(df$%s, seq(0, 1, length.out = %d), na.rm = TRUE))", bt(p$var), as.integer(p$groups) + 1L)
    xform(sprintf("df$%s <- cut(df$%s, breaks = %s, right = %s, include.lowest = TRUE)", bt(p$new), bt(p$var), br, p$right), df,
          paste("Categorise", p$var), c(p$var, p$new))
  })

register("data.filter", "Data", "Apply eligibility criteria", group = "Prepare", transform = TRUE,
  desc = "Keeps the rows that meet a condition, for example age >= 18 & !is.na(sex). Rows where the condition is missing are dropped.",
  params = list(p_text("cond", "Condition", required = TRUE)),
  fn = function(p, df) xform(sprintf("df <- df[with(df, %s) %%in%% TRUE, , drop = FALSE]", check_expr(p$cond, df)), df, paste("Keep rows where", p$cond)))

register("data.type", "Data", "Change variable type", group = "Prepare", transform = TRUE,
  desc = "Converts variables to categories, numbers, or dates.",
  params = list(p_var("vars", "Variables", multiple = TRUE), p_choice("to", "Convert to", c("categories", "number", "date", "text")),
                p_text("ref", "Reference category (categories only, one variable)"),
                p_choice("datefmt", "How the dates are written (dates only)", c("year-month-day (2024-03-31)", "day/month/year (31/03/2024)", "month/day/year (03/31/2024)"))),
  fn = function(p, df) {
    fmt <- switch(substr(p$datefmt %||% "year", 1, 3), day = c("%d/%m/%Y", "%d-%m-%Y", "%d.%m.%Y", "%d/%m/%y"), mon = c("%m/%d/%Y", "%m-%d-%Y", "%m/%d/%y"), c("%Y-%m-%d", "%Y/%m/%d"))
    f <- switch(p$to, categories = "factor(df[[v]])", number = "as.numeric(as.character(df[[v]]))",
                date = sprintf("as.Date(as.character(df[[v]]), tryFormats = %s, optional = TRUE)", qv(fmt)), text = "as.character(df[[v]])")
    code <- sprintf("for (v in %s) df[[v]] <- %s", qv(p$vars), f)
    if (p$to == "categories" && has(p$ref)) code <- paste0(code, sprintf("\ndf$%s <- relevel(df$%s, ref = %s)", bt(p$vars[1]), bt(p$vars[1]), q(p$ref)))
    xform(code, df, paste("Convert", paste(p$vars, collapse = ", "), "to", p$to), p$vars)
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
    code <- paste0(code, sprintf("n_miss <- rowSums(is.na(items))\nprorated <- rowMeans(items, na.rm = TRUE)%s\ndf$%s <- ifelse(n_miss > %s, NA, prorated)",
                                 if (p$score == "sum") sprintf(" * %d", length(p$items) * (ins$times %||% 1)) else "", bt(p$new), p$max_missing))
    show <- p$new
    if (has(p$cuts)) {
      nm <- paste0(p$new, "_cat")
      lab <- if (has(p$labels)) sprintf(", labels = %s", qv(trimws(strsplit(p$labels, ",")[[1]]))) else ""
      code <- paste0(code, sprintf("\ndf$%s <- cut(df$%s, breaks = c(-Inf, %s, Inf), right = FALSE%s)", bt(nm), bt(p$new), p$cuts, lab))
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
  params = list(p_text("other", "Other dataset name", required = TRUE), p_var("by", "Key variables", multiple = TRUE),
                p_choice("how", "Keep", c("rows in this dataset", "rows in both", "all rows"))),
  fn = function(p, df) {
    o <- .E$data[[p$other]]; if (is.null(o)) fail("Dataset not open: ", p$other)
    how <- switch(p$how, "rows in this dataset" = "all.x = TRUE", "rows in both" = "", "all rows" = "all = TRUE")
    code <- sprintf("df <- merge(df, datasets[[%s]], by = %s%s)", q(p$other), qv(p$by), if (nzchar(how)) paste0(", ", how) else "")
    env <- run_code(code, df, list(datasets = lapply(.E$data, function(d) d$df)))
    r <- res(txt(sprintf("Merged: %d rows before, %d rows after.", nrow(df), nrow(env$df))), code = code, df = env$df)
    if (nrow(env$df) > nrow(df)) r$review <- list(finding("warn", "Row count grew", "The key is not unique in the other dataset, so rows were multiplied. Check for duplicates before analysing."))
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
  fn = function(p, df) xform(sprintf("old <- names(df)\ndf <- as.data.frame(tidyr::pivot_wider(df, names_from = %s, values_from = %s, names_prefix = %s))\nmade <- !names(df) %%in%% old\nnames(df)[made] <- gsub(\"[^[:alnum:]_.]+\", \"_\", gsub(\">\", \"over_\", gsub(\"<\", \"under_\", names(df)[made])))\nnames(df) <- make.unique(names(df), sep = \"_\")", bt(p$names_from), bt(p$values_from), q(paste0(p$values_from, "_"))),
                             df, "Long to wide"))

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
    code <- sprintf("d <- df[, %s]\nimp <- mice(d, m = %d, maxit = %d, printFlag = FALSE)\nfits <- with(imp, glm(%s, family = %s))\npooled <- summary(pool(fits), conf.int = TRUE)\ncomplete_case <- glm(%s, family = %s, data = d)",
                    qv(v), as.integer(p$m), as.integer(p$maxit), f, fam, f, fam)
    e <- run_code(code, df)
    po <- e$pooled; ex <- p$family != "linear"
    tr <- function(x) if (ex) exp(x) else x
    t1 <- data.frame(term = as.character(po$term), estimate = tr(po$estimate), lower = tr(po$`conf.low`), upper = tr(po$`conf.high`), p = po$p.value)
    cc <- summary(e$complete_case)$coefficients; ci <- suppressMessages(stats::confint.default(e$complete_case))
    t2 <- data.frame(term = rownames(cc), estimate = tr(cc[, 1]), lower = tr(ci[, 1]), upper = tr(ci[, 2]), p = cc[, 4])
    nm <- if (ex) (if (p$family == "logistic") "odds ratio" else "rate ratio") else "coefficient"
    names(t1)[2] <- names(t2)[2] <- nm
    res(txt(sprintf("Imputation methods used: %s.", paste(sprintf("%s (%s)", names(e$imp$method)[e$imp$method != ""], e$imp$method[e$imp$method != ""]), collapse = ", "))),
        tbl(t1, sprintf("Pooled over %d imputations (Rubin's rules)", as.integer(p$m)), "95% confidence intervals."),
        tbl(t2, sprintf("Complete case analysis (n = %d)", stats::nobs(e$complete_case)), "Wald 95% confidence intervals."),
        plt(print(mice::densityplot(e$imp)), "Observed (blue) and imputed (red) distributions"),
        code = code, review = list(finding("info", "Missing at random", "Multiple imputation assumes missingness depends only on observed variables. If the pooled and complete case results differ, report both and discuss why.")))
  })
