# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Turns a result table into a table in the style of a journal (table_styles.R).
#
# The saved result never changes: ts_table() makes a finished table from it, and the screen, Word, web
# page, PDF, Quarto and Inqerio exports all draw that same finished table. Text in it can carry marks
# for raised, bold and italic letters, as control characters that never occur in the data.

SUP <- "\001"; BOLD <- "\003"; ITAL <- "\005"                          # each is closed by the next character
sup <- function(x) paste0(SUP, x, "\002"); bold <- function(x) paste0(BOLD, x, "\004"); ital <- function(x) paste0(ITAL, x, "\006")
unmark <- function(x) gsub("[\001-\006]", "", x)

NUMBER <- "^[-\u2212]?[0-9]+(\\.[0-9]+)?(e[-+]?[0-9]+)?$"
ts_blank <- function(x) is.na(x) | !nzchar(trimws(x))

# ---------- numbers ----------
# Every number that is shown goes through here: thousands, the sign, the decimal point, powers of ten.
ts_digits <- function(x, s, zero = TRUE, thousands = TRUE) {
  if (!length(x)) return(x)
  neg <- grepl("^[-\u2212]", x); x <- sub("^[-\u2212]", "", x); e <- regmatches(x, regexec("^([0-9.]+)e([-+]?)0*([0-9]+)$", x))
  sci <- lengths(e) > 0; x[sci] <- vapply(e[sci], `[[`, "", 2L)
  int <- sub("\\..*$", "", x); frac <- ifelse(grepl(".", x, fixed = TRUE), sub("^[0-9]*\\.", "", x), "")
  if (thousands && nzchar(s$thou)) { big <- grepl("^[0-9]+$", int) & nchar(int) < 16 & suppressWarnings(as.numeric(int)) >= s$thou_from; big[is.na(big)] <- FALSE
    while (any(more <- big & grepl("^[0-9]{4,}", int))) int[more] <- sub("^([0-9]+)([0-9]{3})", paste0("\\1", s$thou, "\\2"), int[more]) }
  if (!zero) int[int == "0" & nzchar(frac)] <- ""
  out <- paste0(int, ifelse(nzchar(frac), paste0(s$dot, frac), ""))
  out[sci] <- vapply(which(sci), function(i) paste0(out[i], "\u00d710", sup(paste0(if (e[[i]][3] == "-") "\u2212" else "", e[[i]][4]))), "")
  paste0(ifelse(neg, "\u2212", ""), out)
}
# Numbers inside other text, such as "12 (3.4)". Versions like 4.3.1 and names like x1.5 are left alone.
ts_inline <- function(x, s, thousands = TRUE) {
  re <- "(?<![\\w.])([0-9]{1,3}(,[0-9]{3})+(?![0-9])|[0-9]+)(\\.[0-9]+)?(?![\\w]|\\.[0-9])"; m <- gregexpr(re, x, perl = TRUE)
  # A whole number that came without a separator and could be a year, as in "9 June 2026", stays as it is.
  regmatches(x, m) <- lapply(regmatches(x, m), function(n) { year <- grepl("^(1[5-9]|2[01])[0-9]{2}$", n); n[!year] <- ts_digits(gsub(",", "", n[!year], fixed = TRUE), s, thousands = thousands); n }); x
}
ts_places <- function(x) ifelse(grepl(".", x, fixed = TRUE), nchar(sub("e.*$", "", sub("^[^.]*\\.", "", x))), 0L)
# How many decimals a set of numbers needs: two as a rule, three where two would leave nothing of a number or little of most.
ts_need <- function(v, dec) { v <- abs(v[is.finite(v) & v != 0]); if (!length(v)) return(if (is.numeric(dec)) dec else 2)
  if (identical(dec, "sig2")) { x <- min(v); return(if (x >= 10) 0 else if (x >= 1) 1 else if (x >= 0.1) 2 else 3) }
  if (all(v >= 100)) min(1, dec) else if (dec < 3 && (min(v) < 0.005 || mean(v < 0.095) > 0.5)) 3 else dec }
ts_round <- function(v, d) { x <- formatC(v, format = "f", digits = d)
  # A number that is not zero gets the decimals it needs to show that.
  low <- which(is.finite(v) & abs(v) > 1e-14 & grepl("^-?0(\\.0*)?$", x)); x[low] <- vapply(v[low], function(k) formatC(k, format = "f", digits = -floor(log10(abs(signif(k, 1))))), ""); sub("^-(0(\\.0+)?)$", "\\1", x) }

# The full numbers behind a table that was made with this version; shown text is used where they do not agree with it.
ts_exact <- function(b, m) {
  out <- matrix(NA_real_, nrow(m), ncol(m)); ex <- b$exact; if (length(ex) != ncol(m)) return(out)
  for (j in seq_len(ncol(m))) { v <- unlist(ex[[j]]); if (length(v) != nrow(m)) next
    v <- suppressWarnings(as.numeric(v)); shown <- suppressWarnings(as.numeric(sub("^<", "", m[, j]))); d <- ts_places(m[, j])
    ok <- is.finite(v) & !is.na(shown) & (abs(v - shown) <= 0.51 * 10^-d | abs(v - shown) <= 0.006 * abs(v) | (grepl("^<", m[, j]) & v < shown)); out[ok, j] <- v[ok] }
  out
}

ts_p <- function(text, v, s) {
  f <- s$p$form; n <- ifelse(is.finite(v), v, suppressWarnings(as.numeric(sub("^[<>]\\s*", "", text)))); full <- is.finite(v)
  out <- text; min <- if (f == "sig2") 1e-4 else 1e-3
  for (i in which(!is.na(n) & !ts_blank(text))) {
    if (!full[i] && grepl("^[<>]", text[i])) { out[i] <- text[i]; next }          # an older result kept only "<0.001"
    if (n[i] < min) { out[i] <- paste0("<", formatC(min, format = "f", digits = if (f == "sig2") 4 else 3)); next }
    d <- switch(f, two = if (n[i] < 0.01) 3 else 2, three = 3, annals = if (n[i] > 0.2) 2 else 3, sig2 = max(2, min(4, 1 - floor(log10(n[i])))))
    if (!full[i]) d <- min(d, ts_places(text[i]))
    if (d == 2 && !full[i] && grepl("5$", text[i]) && ts_places(text[i]) == 3) d <- 3     # rounding twice could give the wrong last figure
    x <- ts_round(n[i], d)
    while (as.numeric(x) == 0.05 && abs(n[i] - 0.05) > 1e-9 && d < (if (full[i]) 8 else ts_places(text[i]))) { d <- d + 1; x <- ts_round(n[i], d) }   # rounding never hides which side of 0.05 it is on
    if (as.numeric(x) >= 1) x <- paste0(">", ts_round(1 - 10^-d, d)); out[i] <- x }
  k <- grepl("^[<>]?", out) & !ts_blank(out); sign <- ifelse(grepl("^[<>]", out), substr(out, 1, 1), ""); num <- sub("^[<>]\\s*", "", out); ok <- k & grepl(NUMBER, num)
  out[ok] <- paste0(sign[ok], ts_digits(num[ok], s, zero = s$p$zero)); out
}

# ---------- words ----------
ts_capital <- function(x) sub("^([a-z])", "\\U\\1", x, perl = TRUE)
SMALL <- c("a", "an", "and", "as", "at", "but", "by", "for", "from", "if", "in", "into", "is", "nor", "of", "off", "on", "or", "per", "than", "the", "to", "up", "via", "vs", "vs.", "with")
# Words with capitals, digits or signs inside keep their spelling, and so do names of variables that are not ordinary words.
ts_case <- function(x, how, keep = character()) {
  keep <- keep[!grepl("^([a-z]{4,}|age|sex)$", keep)]
  if (!nzchar(x)) return(x); if (how == "sentence") return(if (strsplit(x, "[ ,:]")[[1]][1] %in% keep) x else ts_capital(x))
  w <- strsplit(x, " ", fixed = TRUE)[[1]]; core <- gsub("^[^A-Za-z]+|[^A-Za-z.]+$", "", w); after <- c(TRUE, grepl("[:.]$", w))[seq_along(w)]
  plain <- grepl("^\\(?[A-Za-z]?[a-z'\u2019]*([-/][a-z]+)*[,;:.)?!]*$", w) & !core %in% keep
  if (how == "upper") w[plain] <- toupper(w[plain]) else { small <- tolower(core) %in% SMALL & !after & seq_along(w) < length(w)
    w[plain & !small] <- gsub("(^\\(?|[-/])([a-z])", "\\1\\U\\2", w[plain & !small], perl = TRUE); w[plain & small] <- tolower(w[plain & small]) }
  paste(w, collapse = " ")
}
ts_roman <- function(n) as.character(utils::as.roman(n))
ts_stop <- function(x) if (nzchar(x) && !grepl("[.!?]$", unmark(x))) paste0(x, ".") else x
# Notes are split so that what they say about the interval or the P values can stand at a footnote mark.
ts_sentences <- function(x) { x <- trimws(paste(unlist(x), collapse = " ")); if (!nzchar(x)) return(character())
  s <- strsplit(gsub("(?<![ .][A-Za-z])(?<!vs)(?<!e\\.g)(?<!i\\.e)([.!?]) +(?=[A-Z0-9\u201c])", "\\1\001", x, perl = TRUE), "\001", fixed = TRUE)[[1]]; s[nzchar(s)] }

ABBREVIATIONS <- c(CI = "confidence interval", CrI = "credible interval", SD = "standard deviation", SE = "standard error", IQR = "interquartile range", OR = "odds ratio", RR = "risk ratio", HR = "hazard ratio", IRR = "incidence rate ratio",
  RD = "risk difference", AUC = "area under the curve", AIC = "Akaike information criterion", BIC = "Bayesian information criterion", ICC = "intraclass correlation coefficient", PMR = "proportionate mortality ratio", SMR = "standardised mortality ratio",
  PRR = "proportional reporting ratio", ROR = "reporting odds ratio", VIF = "variance inflation factor", RMSE = "root mean square error", MAE = "mean absolute error", PAF = "population attributable fraction", PPV = "positive predictive value", NPV = "negative predictive value",
  NNT = "number needed to treat", QALY = "quality-adjusted life year", QALYs = "quality-adjusted life years", ICER = "incremental cost-effectiveness ratio", RERI = "relative excess risk due to interaction", SMD = "standardised mean difference", DALY = "disability-adjusted life year", NA. = "not applicable or not available", ND = "no data")

# ---------- what the interval is ----------
# Says "95% CI" only when the analysis or its words show it. Otherwise the heading says lower and upper limit.
ts_interval <- function(b, about) {
  words <- paste(c(b$title, unlist(b$notes), unlist(b$columns)), collapse = " "); if (grepl("envelope|\\brange\\b|prediction|under these assumptions|draws between", words, ignore.case = TRUE)) return(NULL)
  lv <- suppressWarnings(as.numeric(about$params$conf %||% NA)); if (is.na(lv) || length(lv) != 1) { m <- regmatches(words, regexpr("[0-9.]+(?=% *(confidence|credible|CI\\b|interval|limits))", words, perl = TRUE))
      lv <- if (length(m)) as.numeric(m) else if (grepl("1\\.96|0?\\.975|conf\\.?int|conf\\.level = 0?\\.95|conf_int|ci\\.lb", about$code %||% "")) 95 else NA } else if (lv <= 1) lv <- 100 * lv
  if (is.na(lv)) return(NULL); list(label = sprintf("%s%% %s", format(lv), if (grepl("credible|posterior|\\bRhat\\b", words, ignore.case = TRUE)) "CrI" else "CI"))
}

# ---------- the table ----------
# b: a table of a result. s: a style. n: its number. about: the analysis it comes from (params, code, names of variables).
ts_table <- function(b, s, n = 1L, about = list()) {
  m <- gsub("[\001-\006]", "", block_matrix(b)); cols <- gsub("[\001-\006]", "", trimws(unlist(b$columns))); keep <- about$vars %||% character(); k <- length(cols); rows <- nrow(m)
  ex <- ts_exact(b, m); blank <- matrix(ts_blank(m), rows, k); lc <- tolower(cols)
  is_p <- grepl("^(exact |corrected exact )?p([ ._-]?values?)?(,.*)?$|^pr\\(", lc) & !cols %in% setdiff(keep, c("p", "P"))
  numeric <- vapply(seq_len(k), function(j) any(!blank[, j]) && all(grepl(NUMBER, sub("^<", "", m[!blank[, j], j]))), TRUE); numeric[1] <- numeric[1] && k > 1 && FALSE
  # Years and codes get no thousands separator: by their heading, or because every number could only be a year.
  year <- vapply(seq_len(k), function(j) { v <- suppressWarnings(as.numeric(m[!blank[, j], j])); years <- length(v) > 0 && all(!is.na(v) & v == round(v) & v >= 1500 & v < 2200)
    grepl("\\b(id|code|postcode)s?\\b", lc[j]) || !numeric[j] && grepl("\\b(years?|periods?|dates?)\\b", lc[j]) || years && (grepl("\\b(years?|periods?|date|born|birth|since)\\b", lc[j]) || length(unique(v)) > 2 && all(v >= 1880 & v < 2101) && !grepl("^n$|count|cases|people|number|total|events|deaths|population|births|weight|cost|score|median|mean|^q[13]$", lc[j])) }, TRUE)
  # Headings inside the table: a row with only a first cell, whose levels are indented under it.
  lead <- grepl("^[\u2003 ]", m[, 1]); empty <- if (k > 1) rowSums(!blank[, -1, drop = FALSE]) == 0 else rep(FALSE, rows)
  group <- c(lead[-1], FALSE)[seq_len(rows)] & !lead; heading <- group | (empty & !lead)

  usual <- c(est = "Estimate", sd = "SD", se = "SE", `std. error` = "SE", std.error = "SE", `standard error` = "SE", df = "df", edf = "edf", ref.df = "Reference df", chisq = "Chi-square", q1 = "Q1", q3 = "Q3")
  cell <- m; head <- ifelse(lc %in% names(usual) & !cols %in% keep, usual[lc], cols); type <- ifelse(is_p, "p", ifelse(numeric, "number", "text")); drop <- integer(); ci_at <- integer(); level <- ts_interval(b, about)
  mixed <- lc %in% c("value", "estimate", "result", "amount")          # rows that hold different things, such as a count under a ratio
  put <- function(j, d = NULL) { v <- ex[, j]; t <- m[, j]; x <- t; f <- is.finite(v) & grepl(NUMBER, t) & !grepl("e", t); whole <- !grepl(".", t, fixed = TRUE); most <- max(0, ts_places(t[f]))
    if (any(f)) { use <- d %||% ts_need(v[f & !whole], s$dec); if (all(whole[f])) use <- 0
      for (i in which(f)) x[i] <- if (whole[i] && (mixed[j] || abs(v[i]) >= 1e5)) t[i] else ts_round(v[i], if (mixed[j]) min(ts_places(t[i]), ts_need(v[i], s$dec)) else min(most, use)) }
    x }
  show <- function(x, j) { ok <- grepl(NUMBER, sub("^<", "", x)); lt <- grepl("^<", x); x[ok] <- paste0(ifelse(lt[ok], "<", ""), ts_digits(sub("^<", "", x[ok]), s, zero = s$zero, thousands = !year[j])); x }

  for (j in which(type == "p")) cell[, j] <- ts_p(m[, j], ex[, j], s)
  lows <- which(grepl("(^|, )lower( [0-9.]+%)? *$", lc) & numeric)
  for (j in lows) if (j < k && grepl("(^|, )upper( [0-9.]+%)? *$", lc[j + 1]) && numeric[j + 1]) {
    e <- j - 1L; own <- e < 2 || !numeric[e] || is_p[e] || grepl("^(sd|se|s\\.e\\.|standard error|design effect|n)$", lc[e]) || e %in% drop
    d <- if (own || !mixed[e]) { v <- c(ex[, c(j, j + 1)], if (!own) ex[, e]); shown <- c(m[, c(j, j + 1)], if (!own) m[, e]); if (any(grepl(".", shown[is.finite(v)], fixed = TRUE))) ts_need(if (!own && !identical(s$dec, "sig2") || own) v else ex[, e], s$dec) }
    lo <- ex[, j]; hi <- ex[, j + 1]; if (!is.null(d) && d < 3 && any(is.finite(lo) & is.finite(hi) & lo != hi & round(lo, d) == round(hi, d) & abs(hi) < 100)) d <- 3   # the limits must stay apart
    if (!is.null(d)) { fixed <- function(i, r) { v <- ex[r, i]; if (is.finite(v) && !grepl("e", m[r, i]) && abs(v) < 1e5) ts_round(v, min(d, max(ts_places(m[, c(j, j + 1)]), if (!own) ts_places(m[, e])))) else m[r, i] }
      a <- vapply(seq_len(rows), function(r) fixed(j, r), ""); z <- vapply(seq_len(rows), function(r) fixed(j + 1L, r), ""); if (!own) est <- vapply(seq_len(rows), function(r) fixed(e, r), "") }
    else { each <- vapply(seq_len(rows), function(r) { v <- ex[r, e:(j + 1L)]; if (all(!is.finite(v))) NA_real_ else ts_need(v, s$dec) }, 0); one <- function(i) vapply(seq_len(rows), function(r) if (is.finite(ex[r, i]) && !grepl("e", m[r, i]) && grepl(".", m[r, i], fixed = TRUE)) ts_round(ex[r, i], min(each[r], ts_places(m[r, i]))) else m[r, i], ""); a <- one(j); z <- one(j + 1L); est <- one(e) }
    below <- grepl("^-", a) | grepl("^-", z); a <- show(a, j); z <- show(z, j); pair <- paste0(a, ifelse(below, s$ci$neg, s$ci$sep), z); none <- blank[, j] & blank[, j + 1]; pair[none] <- ""
    said <- regmatches(lc[j], regexpr("[0-9.]+%", lc[j])); kind <- if (is.null(level)) "interval" else sub(".* ", "", level$label)      # a heading such as "Lower 95%" says which interval it is
    lab <- if (length(said)) paste(said, kind) else if (is.null(level)) "lower to upper limit" else level$label
    if (own) { cell[, j] <- pair; head[j] <- ts_capital(lab); type[j] <- "pair"; ci_at <- c(ci_at, j); drop <- c(drop, j + 1L) }
    else { est <- show(est, e); cell[, e] <- ifelse(none | blank[, e], est, paste0(est, " ", s$ci$open, pair, s$ci$close)); head[e] <- paste0(head[e], " ", s$ci$open, lab, s$ci$close); type[e] <- "pair"; ci_at <- c(ci_at, e); drop <- c(drop, j, j + 1L) }
  }
  # A count and its percentage share a cell where the style wants them together.
  if (nzchar(s$count)) for (j in which(lc %in% c("n", "count", "cases", "people", "number"))) if (j < k && j > 1 && numeric[j] && numeric[j + 1] && lc[j + 1] %in% c("%", "percent", "percentage", paste0(lc[j], " (%)")) && !(j %in% drop)) {
    x <- show(put(j), j); q <- show(put(j + 1L, 1), j + 1L); cell[, j] <- ifelse(blank[, j + 1], x, paste0(x, " (", q, if (s$pct) "%" else "", ")"))
    head[j] <- if (lc[j] %in% c("n", "count", "number")) s$count else paste0(ts_case(cols[j], "sentence", keep), ", ", s$count); type[j] <- "pair"; drop <- c(drop, j + 1L) }
  for (j in setdiff(which(type == "number"), drop)) cell[, j] <- show(put(j, if (grepl("%", lc[j], fixed = TRUE)) 1), j)

  # Text that holds numbers, as in a characteristics table: 29 (25%), 3.2 (2.1, 4.5), 14.7 (4.6).
  notes <- ts_sentences(gsub("[\001-\006]", "", unlist(b$notes))); all_notes <- paste(notes, collapse = " "); means <- grepl("Mean (SD)", all_notes, fixed = TRUE); swap <- FALSE; stripped <- FALSE
  for (j in setdiff(which(type == "text"), c(1L, drop))) { x <- cell[, j]; num <- "-?[0-9][0-9,]*\\.?[0-9]*"
    pct <- grepl("^[0-9][0-9,]* \\([<0-9.]+%\\)$", x); if (!s$pct && any(pct)) { x[pct] <- sub("%)", ")", x[pct], fixed = TRUE); stripped <- TRUE }
    msd <- !pct & means & grepl(sprintf("^%s \\(%s\\)$", num, num), x); if (s$pm && any(msd)) { x[msd] <- sub(" \\((.*)\\)$", "\u00b1\\1", x[msd]); swap <- TRUE }
    r <- sprintf("\\((%s)(?:,| to|-|\u2013) ?(%s)\\)", num, num); two <- grepl(r, x, perl = TRUE) & !pct
    if (any(two)) x[two] <- vapply(x[two], function(t) { p <- regmatches(t, regexec(r, t, perl = TRUE))[[1]]; sub(p[1], paste0(s$ci$open, p[2], if (any(grepl("^-", p[2:3]))) s$ci$neg else s$ci$sep, p[3], s$ci$close), t, fixed = TRUE) }, "")
    x <- gsub("(?<![\\w)])-(?=[0-9])", "\u2212", x, perl = TRUE); if (identical(s$ci$sep, "-")) x[two] <- gsub("(?<=[0-9])\u2212(?=[0-9])", "-", x[two], perl = TRUE)
    cell[, j] <- ts_inline(x, s, !year[j]); if (any(pct | msd | two)) type[j] <- "pair" }
  label <- grepl(NUMBER, cell[, 1]); if (any(label) && !cols[1] %in% keep) cell[label, 1] <- ts_digits(cell[label, 1], s, thousands = FALSE)

  # Empty cells. A heading inside the table stays empty.
  if (nzchar(s$blank) && k > 1) for (j in setdiff(2:k, drop)) { hole <- ts_blank(cell[, j]) & !heading & !(is_p[j] & lead); if (!all(hole)) cell[hole, j] <- s$blank }
  if (s$groups) cell[group, 1] <- bold(cell[group, 1])
  bolded <- FALSE; stars <- FALSE; pj <- setdiff(which(type == "p"), drop)
  if (length(pj)) { pv <- ifelse(is.finite(ex[, pj[1]]), ex[, pj[1]], suppressWarnings(as.numeric(sub("^<", "", m[, pj[1]])))); low <- !is.na(pv) & pv < 0.05
    if (s$sig && any(low)) { cell[low, pj[1]] <- bold(cell[low, pj[1]]); bolded <- TRUE }
    if (s$stars && any(low)) { e <- intersect(c(ci_at, which(type == "number")), seq_len(k)); e <- setdiff(e[e < pj[1]], drop); if (length(e)) { stars <- TRUE; cell[low, e[1]] <- paste0(cell[low, e[1]], sup(ifelse(pv[low] < 0.001, "***", ifelse(pv[low] < 0.01, "**", "*")))) } } }

  # Headings.
  ph <- if (s$p$i) sub("^([Pp])", ital("\\1"), s$p$head) else s$p$head; bare <- if (s$p$i) ital(substr(s$p$head, 1, 1)) else substr(s$p$head, 1, 1)
  heads <- vapply(seq_len(k), function(j) { h <- head[j]
    if (type[j] == "p") return(if (grepl("^p([ ._-]?values?)?$", lc[j])) ph else if (grepl("^p,", lc[j])) paste0(ph, sub("^p", "", cols[j])) else sub("p$", bare, ts_capital(cols[j])))
    if (lc[j] == "n" && head[j] == cols[j] && nzchar(s$count)) return(if (grepl("^No\\.? ", s$count)) sub(" .*$", "", s$count) else "n")
    if (cols[j] %in% keep) return(h); h <- ts_inline(h, s); if (grepl("^[a-z]{2,}([ ,(/%-]|$)", h) && !h %in% c(s$count, "df", "edf")) ts_capital(h) else h }, "")
  used <- setdiff(seq_len(k), drop); cell <- cell[, used, drop = FALSE]; heads <- heads[used]; ty <- type[used]

  # Notes: general ones, abbreviations, and those that belong to a heading.
  count_word <- function(x) if (s$count %in% c("", "n (%)")) x else gsub("\\bn \\(%\\)", s$count, x)
  heads <- count_word(heads); notes <- count_word(notes); if (swap) notes <- sub("Mean (SD) for numeric variables", "Plus\u2013minus values are means \u00b1 SD", notes, fixed = TRUE)
  tidy <- function(x) { x <- ts_inline(gsub(" - ", " \u2013 ", x, fixed = TRUE), s); if (s$p$i) x <- gsub("\\b[Pp](?= (values?|<|=))", ital(substr(s$p$head, 1, 1)), x, perl = TRUE) else x <- gsub("\\b[Pp](?= values?)", substr(s$p$head, 1, 1), x, perl = TRUE); ts_stop(ts_capital(x)) }
  about_ci <- length(ci_at) > 0 & grepl("confidence (interval|limit)|credible interval|95% (limits|interval)|standard error", notes, ignore.case = TRUE); about_p <- length(pj) > 0 & !about_ci & grepl("^p values?\\b", notes, ignore.case = TRUE)
  signs <- if (identical(s$marks, "letters")) letters else if (identical(s$marks, "capitals")) LETTERS else s$marks; next_sign <- 0L; at <- list(title = "", head = rep("", length(heads)))
  general <- notes[!about_ci & !about_p]; marked <- list()
  lift <- function(x) if (s$raised && (s$star_raised || !grepl("^\\*+$", x))) sup(x) else x
  give <- function(text) { next_sign <<- next_sign + 1L; x <- signs[(next_sign - 1L) %% length(signs) + 1L]; marked[[length(marked) + 1L]] <<- list(sign = x, text = text); lift(x) }
  if (s$title_mark && length(general)) { at$title <- give(paste(vapply(general, tidy, ""), collapse = " ")); general <- character() }
  places <- rbind(if (any(about_ci)) c(match(ci_at[1], used), 1), if (any(about_p)) c(match(pj[1], used), 2)); if (length(places)) for (r in order(places[, 1])) at$head[places[r, 1]] <- give(paste(vapply(notes[if (places[r, 2] == 1) about_ci else about_p], tidy, ""), collapse = " "))
  heads <- paste0(heads, at$head)
  seen <- unmark(paste(c(heads, cell, notes, b$title), collapse = " ")); ab <- names(ABBREVIATIONS)[vapply(names(ABBREVIATIONS), function(a) grepl(sprintf("\\b%s\\b", sub("\\.$", "", a)), seen) && (a != "NA." || s$blank == "NA" && any(cell == "NA")) && (a != "ND" || s$blank == "ND" && any(cell == "ND")), TRUE)]
  if (s$pm) ab <- setdiff(ab, "SD"); ab <- ab[order(tolower(ab))]; ab_text <- if (length(ab)) ts_stop(paste0(if (length(ab) == 1) sub("ions: $", "ion: ", s$abbr) else s$abbr, paste0(sub("\\.$", "", ab), s$eq, ABBREVIATIONS[ab], collapse = "; ")))
  lines <- list(general = if (length(general)) paste(vapply(general, tidy, ""), collapse = " "), abbr = ab_text, marks = vapply(marked, function(x) paste0(lift(x$sign), if (s$gap || grepl("^[A-Za-z]$", x$sign) && !s$raised) " " else "", x$text), ""))
  foot <- unlist(lines[s$order], use.names = FALSE)
  if (bolded) foot <- c(foot, sprintf("Boldface indicates statistical significance (%s<%s).", bare, ts_digits("0.05", s, zero = s$p$zero)))
  if (stars) { z <- function(x) ts_digits(x, s, zero = s$p$zero); foot <- c(foot, sprintf("%s%s < %s. %s%s < %s. %s%s < %s.", sup("*"), ital("p"), z("0.05"), sup("**"), ital("p"), z("0.01"), sup("***"), ital("p"), z("0.001"))) }
  if (s$oneline && length(foot) > 1) foot <- paste(foot, collapse = " ")
  if (nzchar(s$note) && length(foot)) foot[1] <- paste(ital(s$note), foot[1])

  # Title.
  c0 <- s$cap; title <- ts_inline(gsub("[\001-\006]", "", b$title %||% ""), s); title <- ts_case(sub("\\.$", "", title), c0$case, keep); if (c0$stop) title <- ts_stop(title)
  number <- paste0(c0$label, " ", if (is.character(n)) { if (c0$roman) "{I}" else "{1}" } else if (c0$roman) ts_roman(n) else n, if (nzchar(title)) c0$after); if (c0$ni) number <- ital(number); if (c0$nb) number <- bold(number)
  if (c0$ti) title <- ital(title); if (c0$tb) title <- bold(title); title <- paste0(title, at$title)
  # A column of plain numbers can line up on the decimal point; other cells are centred or at the left.
  side <- ifelse(ty == "text", "left", if (s$values == "decimal") ifelse(ty %in% c("number", "p"), "right", "center") else s$values); side[1] <- "left"
  tops <- if (s$head$align == "values") side else rep(s$head$align, length(side)); if (s$head$align == "center" && s$values != "center") tops[1] <- "center"
  list(style = s$id, inq = s$inq, number = number, title = title, own_line = isTRUE(c0$line), title_align = c0$align, heads = as.list(heads), rows = lapply(seq_len(rows), function(i) as.list(unname(cell[i, ]))), align = as.list(unname(side)), head_align = as.list(unname(tops)),
       notes = as.list(foot), rules = s$rules, head_bold = s$head$b, font = s$font, size = s$size, cap_size = s$cap_size %||% s$size, line = s$line)
}

# ---------- as HTML ----------
ts_html_text <- function(x) { x <- esc(x); for (r in list(c("\001", "<sup>"), c("\002", "</sup>"), c("\003", "<strong>"), c("\004", "</strong>"), c("\005", "<em>"), c("\006", "</em>"))) x <- gsub(r[1], r[2], x, fixed = TRUE); gsub("\u2003", "&emsp;", x) }
ts_font <- function(f) sprintf("'%s',%s", f, if (f == "Arial") "Helvetica,'Liberation Sans',sans-serif" else if (f == "Times New Roman") "Times,'Liberation Serif',serif" else "Palatino,'Book Antiqua',serif")
ts_html <- function(t) {
  pt <- function(x) if (x > 0) sprintf("%spt solid #000", x) else "none"; r <- t$rules; last <- length(t$rows); un <- unlist
  box <- function(where, i = 0) if (r$grid) sprintf("border:%s;", pt(r$top)) else paste0(if (where == "head") sprintf("border-top:%s;border-bottom:%s;", pt(r$top), pt(r$head)), if (where == "body" && i == last && r$bottom > 0) sprintf("border-bottom:%s;", pt(r$bottom)))
  th <- paste0("<th style=\"", box("head"), "text-align:", un(t$head_align), ";font-weight:", if (t$head_bold) "bold" else "normal", "\">", ts_html_text(un(t$heads)), "</th>", collapse = "")
  tr <- vapply(seq_along(t$rows), function(i) paste0("<tr>", paste0("<td style=\"", box("body", i), "text-align:", un(t$align), "\">", ts_html_text(un(t$rows[[i]])), "</td>", collapse = ""), "</tr>"), "")
  paste0("<div class=\"jt", if (length(t$rows) <= 25) " keep", "\" style=\"font-family:", gsub("\"", "", ts_font(t$font)), ";font-size:", t$size, "pt;line-height:", c("1" = 1.25, "1.5" = 1.6, "2" = 2)[[as.character(t$line)]], "\"><p class=\"jt-cap\" style=\"text-align:", t$title_align, ";font-size:", t$cap_size, "pt\">", ts_html_text(t$number), if (t$own_line) "<br>" else " ", ts_html_text(t$title), "</p>",
         "<table data-table-style=\"", t$style, "\"", if (t$title_align == "center") " style=\"margin:0 auto\"", "><thead><tr>", th, "</tr></thead><tbody>", paste(tr, collapse = "\n"), "</tbody></table>", paste0("<p class=\"jt-note\">", ts_html_text(un(t$notes)), "</p>", collapse = "")[length(t$notes) > 0], "</div>")
}
TS_CSS <- ".jt{margin:18px 0 22px}.jt p{margin:0 0 5px}.jt .jt-note{margin:4px 0 0}.jt table{border-collapse:collapse;margin:0;font:inherit}.jt thead{display:table-header-group}.jt tr,.jt.keep{break-inside:avoid}.jt th,.jt td{padding:.2em .7em;vertical-align:top;border:0;color:#000}.jt th{vertical-align:bottom}.jt td:first-child,.jt th:first-child{padding-left:.2em}.jt sup{line-height:0}"

# ---------- in Word ----------
ts_runs <- function(x) { # the pieces of a text, each with its own letters
  p <- regmatches(x, gregexpr("[\001-\006\n]|[^\001-\006\n]+", x))[[1]]; on <- c(s = FALSE, b = FALSE, i = FALSE); out <- list()
  for (q in p) switch(q, "\001" = on["s"] <- TRUE, "\002" = on["s"] <- FALSE, "\003" = on["b"] <- TRUE, "\004" = on["b"] <- FALSE, "\005" = on["i"] <- TRUE, "\006" = on["i"] <- FALSE, out[[length(out) + 1]] <- list(text = q, on = on)); out }
ts_par <- function(x, font, size, align = "left", line = 1, next_too = FALSE, after = 4) do.call(officer::fpar, c(
  lapply(ts_runs(x), function(r) if (r$text == "\n") officer::run_linebreak() else officer::ftext(r$text, officer::fp_text(font.size = size, font.family = font, bold = r$on[["b"]], italic = r$on[["i"]], vertical.align = if (r$on[["s"]]) "superscript" else "baseline"))),
  list(fp_p = officer::fp_par(text.align = align, line_spacing = line, padding.bottom = after, keep_with_next = next_too))))
ts_flextable <- function(t, width = 6.5) {
  d <- as.data.frame(do.call(rbind, lapply(t$rows, unlist)), stringsAsFactors = FALSE); names(d) <- paste0("c", seq_along(d)); k <- length(d); f <- t$font; plain <- d; plain[] <- lapply(d, unmark); r <- t$rules
  line <- function(w) officer::fp_border(color = "black", width = w); ft <- flextable::border_remove(flextable::flextable(plain))
  ft <- flextable::set_header_labels(ft, values = stats::setNames(as.list(unmark(unlist(t$heads))), names(d)))
  piece <- function(x, b0) flextable::as_paragraph(list_values = lapply(ts_runs(x), function(q) flextable::as_chunk(q$text, props = officer::fp_text(font.size = t$size, font.family = f, bold = q$on[["b"]] || b0, italic = q$on[["i"]], vertical.align = if (q$on[["s"]]) "superscript" else "baseline"))))
  ft <- flextable::font(ft, fontname = f, part = "all"); ft <- flextable::fontsize(ft, size = t$size, part = "all"); ft <- flextable::bold(ft, bold = isTRUE(t$head_bold), part = "header")
  for (j in seq_len(k)) { ft <- flextable::align(ft, j = j, align = t$align[[j]], part = "body"); ft <- flextable::align(ft, j = j, align = t$head_align[[j]], part = "header")
    if (grepl("[\001-\006]", t$heads[[j]])) ft <- flextable::compose(ft, i = 1, j = j, value = piece(t$heads[[j]], isTRUE(t$head_bold)), part = "header")
    for (i in grep("[\001-\006]", d[[j]])) ft <- flextable::compose(ft, i = i, j = j, value = piece(d[i, j], FALSE), part = "body") }
  ft <- flextable::line_spacing(ft, space = t$line, part = "all"); ft <- flextable::padding(ft, padding.top = 2, padding.bottom = 2, padding.left = 4, padding.right = 4, part = "all"); ft <- flextable::valign(ft, valign = "bottom", part = "header"); ft <- flextable::valign(ft, valign = "top", part = "body")
  if (r$grid) ft <- flextable::border_outer(flextable::border_inner(ft, border = line(r$top), part = "all"), border = line(r$top), part = "all") else {
    if (r$top > 0) ft <- flextable::hline_top(ft, border = line(r$top), part = "header"); if (r$head > 0) ft <- flextable::hline_bottom(ft, border = line(r$head), part = "header"); if (r$bottom > 0) ft <- flextable::hline_bottom(ft, border = line(r$bottom), part = "body") }
  ft <- flextable::set_table_properties(ft, layout = "fixed", align = t$title_align, opts_word = list(split = FALSE, keep_with_next = nrow(d) <= 15, repeat_headers = TRUE))
  flextable::fit_to_width(flextable::autofit(ft, add_w = 0, add_h = 0), width)
}
ts_docx <- function(doc, t) {
  doc <- officer::body_add_fpar(doc, ts_par(paste0(t$number, if (t$own_line) "\n" else " ", t$title), t$font, t$cap_size, t$title_align, t$line, next_too = TRUE))
  doc <- flextable::body_add_flextable(doc, ts_flextable(t), align = t$title_align); for (x in unlist(t$notes)) doc <- officer::body_add_fpar(doc, ts_par(x, t$font, t$size, "left", t$line, after = 0))
  officer::body_add_par(doc, "", style = "Normal")
}

# In a Quarto file: the finished table for a web page and for Word. Each kind of output ignores the other.
ts_quarto <- function(t) {
  xml <- tryCatch({ f <- tempfile(fileext = ".docx"); print(ts_docx(officer::read_docx(), t), target = f); x <- paste(readLines(unz(f, "word/document.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "\n"); unlink(f)
    sub("(?s)<w:sectPr.*$", "", sub("(?s)^.*?<w:body>", "", x, perl = TRUE), perl = TRUE) }, error = function(e) NULL)
  c("```{=html}", ts_html(t), "```", "", if (!is.null(xml)) c("```{=openxml}", xml, "```", ""))
}
# For Inqerio, which numbers the tables itself and keeps the style's name on the table: {1} or {I} stands for the number.
ts_inqerio <- function(b, s, a) { t <- ts_table(b, s, "", ts_about(a)); cells <- function(tag, x, side) paste0("<", tag, " style=\"text-align:", unlist(side), "\">", ts_html_text(unlist(x)), "</", tag, ">", collapse = "")
  list(number = ts_html_text(t$number), title = ts_html_text(t$title), own_line = t$own_line, notes = as.list(ts_html_text(as.character(unlist(t$notes)))),
       table = paste0("<table data-table-style=\"", if (t$rules$grid) "grid" else s$inq %||% s$id, "\"><thead><tr>", cells("th", t$heads, t$head_align), "</tr></thead><tbody>", paste(vapply(t$rows, function(r) paste0("<tr>", cells("td", r, t$align), "</tr>"), ""), collapse = ""), "</tbody></table>")) }

# ---------- the open project ----------
table_style <- function() { id <- .E$table_style; if (is.character(id) && length(id) == 1) STYLES[[id]] }
table_style_set <- function(id = NULL) { id <- id %||% ""; if (nzchar(id) && is.null(STYLES[[id]])) fail("This table style is not known."); .E$table_style <- if (nzchar(id)) id; id }
# The title a person has given a table, or the one the method gave it.
table_title <- function(a, k, b) a$titles[[sprintf("t%d", k)]] %||% b$title
table_title_set <- function(id, k, title = NULL) { if (is.null(.E$analyses[[id]])) fail("Analysis not found."); .E$analyses[[id]]$titles[[sprintf("t%d", as.integer(k))]] <- if (nzchar(trimws(title %||% ""))) trimws(title); TRUE }
ts_about <- function(a) list(params = a$params, code = a$result$code, vars = if (has(a$dataset)) names(.E$data[[a$dataset]]$df))
# The finished tables of some analyses, numbered in the order given. The list for each analysis follows its blocks; what is not a table is NULL.
styled_tables <- function(ids, s = table_style()) { n <- 0L
  stats::setNames(lapply(ids, function(id) { a <- .E$analyses[[id]]; k <- 0L; lapply(a$result$blocks, function(b) { if (!identical(b$type, "table")) return(NULL); k <<- k + 1L; if (!length(b$rows)) return(NULL); n <<- n + 1L; b$title <- table_title(a, k, b); if (!has(b$title)) b$title <- a$title; c(ts_table(b, s, n, ts_about(a)), list(k = k, plain_title = b$title, older = is.null(b$exact) && nrow(block_matrix(b)) <= 500 && any(grepl("^-?[0-9]+\\.[0-9]+$", block_matrix(b))))) }) }), ids) }
report_order <- function() names(Filter(function(a) !identical(a$include, FALSE), .E$analyses))
report_tables <- function(id) { if (is.null(table_style()) || is.null(.E$analyses[[id]])) return(NULL)
  before <- report_order(); before <- if (id %in% before) before[seq_len(match(id, before) - 1)] else before
  n <- sum(vapply(before, function(i) sum(vapply(.E$analyses[[i]]$result$blocks, function(b) identical(b$type, "table") && length(b$rows) > 0, TRUE)), 0L))
  lapply(styled_tables(id)[[1]], function(t) if (is.null(t)) NULL else { x <- STYLES[[t$style]]; t$number <- renumber(t$number, x, n); t }) }
renumber <- function(text, s, add) { if (!add) return(text); if (s$cap$roman) sub("[IVXLCDM]+(?=[^A-Z]*$)", ts_roman(as.integer(utils::as.roman(regmatches(text, regexpr("[IVXLCDM]+(?=[^A-Z]*$)", text, perl = TRUE)))) + add), text, perl = TRUE) else { i <- as.integer(regmatches(text, regexpr("[0-9]+", text))); sub("[0-9]+", i + add, text) } }

# ---------- for the list to choose from ----------
# Made-up numbers that show every point on which styles differ. They are labelled as an example wherever they appear.
STYLE_SAMPLE <- list(type = "table", title = "Factors associated with low birth weight", columns = list("term", "n", "%", "odds ratio", "lower", "upper", "p"),
  rows = list(list("Smoker", "1240", "31.6", "2.021", "1.254", "3.257", "0.004"), list("Previous preterm birth", "312", "8.0", "3.436", "1.710", "6.905", "<0.001"), list("Age, per 5 years", "3920", "100.0", "0.857", "0.698", "1.052", "0.140")),
  exact = list(NULL, list("1240", "312", "3920"), list("31.63", "7.96", "100"), list("2.0214", "3.4362", "0.8571"), list("1.2541", "1.7102", "0.6983"), list("3.2574", "6.9048", "1.0521"), list("0.0038", "0.00052", "0.1402")),
  notes = "Adjusted for all variables shown. Wald 95% confidence intervals.")
style_info <- function(s) list(id = s$id, name = s$name, group = s$group, also = s$also, facts = unname(Map(function(t, x) list(topic = t, text = sub("^~", "", x), print = startsWith(x, "~")), names(s$facts), s$facts)), silent = as.list(setdiff(STYLE_TOPICS, names(s$facts))),
  sources = unname(Map(function(n, u) list(name = n, url = u), names(s$src), s$src)), sample = ts_table(STYLE_SAMPLE, s, 1L, list()))
report_styles <- function() list(current = .E$table_style %||% "", read = STYLES_READ, styles = lapply(unname(STYLES), style_info))
