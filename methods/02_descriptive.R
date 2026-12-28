# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Studio 3: descriptive epidemiology. Estimates come from epiR, gtsummary and stats.

pick_level <- function(v, chosen = NULL) {
  if (has(chosen)) return(as.character(chosen))
  if (is.logical(v)) return("TRUE")
  u <- if (is.factor(v)) levels(droplevels(v)) else as.character(sort(unique(stats::na.omit(v))))
  if (length(u) < 2) fail("A variable used as exposure or outcome has fewer than two values.")
  # Surveys write 1 = yes and 2 = no, survival data 1 = alive and 2 = dead. A guess would turn half of them upside down.
  if (setequal(trimws(u), c("1", "2"))) fail("A variable you chose is coded 1 and 2, which can mean yes and no or the reverse. Choose the category that counts in the box beside or below it.")
  ev <- u[tolower(trimws(u)) %in% c("yes", "y", "true", "1", "positive", "pos", "case", "cases", "event", "dead", "died", "death", "ill", "sick", "exposed", "treated", "present")]
  if (length(ev) == 1) ev else u[length(u)]
}
# One colour per group; past the eight fixed colours the scale is filled in between them, so that no two groups look alike.
group_colours <- function(v) { n <- length(unique(v)); if (n <= length(PAL)) PAL else grDevices::colorRampPalette(PAL)(n) }
# Categories in the order of the first number in their names ("<5", "5-9", "10-19"), or NULL when the names do not give one.
by_first_number <- function(u) { n <- num(sub("^[^0-9]*([0-9]+(\\.[0-9]+)?).*$", "\\1", u)) - ifelse(grepl("^\\s*(<|under|less|below)", u, ignore.case = TRUE), 1e-6, 0); if (anyNA(n) || anyDuplicated(n)) NULL else u[order(n)] }
# A measurement used where the method needs categories: "case = 4.9" is never what was meant.
need_groups <- function(df, vars) for (v in vars) if (is.numeric(df[[v]]) && length(unique(stats::na.omit(df[[v]]))) > 10) fail(sprintf("%s has %d different values, and this table needs groups. Put it into groups first with Data, Categorise a numeric variable.", v, length(unique(stats::na.omit(df[[v]])))))
clean_measure <- function(x) {
  map <- c("Inc risk ratio" = "Risk ratio", "Inc odds ratio" = "Odds ratio", "Odds ratio" = "Odds ratio", "Exposure odds ratio" = "Odds ratio",
           "Attrib inc risk" = "Risk difference", "Attrib fraction in exposed (%)" = "Attributable fraction in the exposed (%)",
           "Attrib inc risk in population" = "Population attributable risk", "Attrib fraction in population (%)" = "Population attributable fraction (%)",
           "Inc rate ratio" = "Rate ratio", "Attrib inc rate" = "Rate difference", "Attrib inc rate in population" = "Population attributable rate",
           "Prev risk ratio" = "Prevalence ratio", "Prev odds ratio" = "Prevalence odds ratio", "Attrib prev" = "Prevalence difference", "Attributable prev" = "Prevalence difference",
           "Attrib prev in population" = "Population attributable prevalence", "Attrib fraction (est) in exposed (crude %)" = "Attributable fraction in the exposed, estimated (crude, %)", "Attrib fraction (est) in population (crude %)" = "Population attributable fraction, estimated (crude, %)",
           "Attrib fraction (est) in exposed (%)" = "Attributable fraction in the exposed, estimated (%)",
           "Attrib fraction (est) in population (%)" = "Population attributable fraction, estimated (%)")
  y <- trimws(gsub("\\*", "", x))
  for (k in names(map)[order(-nchar(names(map)))]) y <- ifelse(startsWith(y, k), paste0(map[[k]], substring(y, nchar(k) + 1)), y)
  y
}
# epiR 3.0.2 gives limits for the two population measures that do not hold their level: those of the fraction are too narrow
# and those of the difference are too wide. These come from the counts: Walter (1978) for the fraction, on the scale
# ln(1 - fraction), and the delta method for the difference. Same formulas as Beyond the Basics, app. A.
population_impact <- function(method, units) paste0("\n# limits for the population measures, from the counts\nx <- ", if (method == "cohort.time") "as.numeric(t(tab)); a <- x[1]; ta <- x[2]; c0 <- x[3]; tc <- x[4]; n <- ta + tc
excess <- (a + c0) / n - c0 / tc; se_excess <- sqrt(a / n^2 + c0 * (1 / tc - 1 / n)^2); left <- (c0 / tc) / ((a + c0) / n); se_left <- sqrt(a / (c0 * (a + c0)))"
  else paste0("as.numeric(t(if (length(dim(tab)) == 3) apply(tab, 1:2, sum) else tab)); a <- x[1]; b <- x[2]; c0 <- x[3]; d0 <- x[4]; n <- sum(x)\n",
    if (method == "case.control") "excess <- se_excess <- NA; left <- c0 * (b + d0) / (d0 * (a + c0)); se_left <- sqrt(a / (c0 * (a + c0)) + b / (d0 * (b + d0)))"
    else "excess <- (a + c0) / n - c0 / (c0 + d0); g <- c(1, 0, 1 - n * d0 / (c0 + d0)^2, n * c0 / (c0 + d0)^2); se_excess <- sqrt((sum(x * g^2) / n - (sum(x * g) / n)^2) / n)
left <- (c0 / (c0 + d0)) / ((a + c0) / n); se_left <- sqrt((a * d0 * (n - c0) + b * c0^2) * c0 * n / ((a + c0)^3 * (c0 + d0)^3)) / left"),
  sprintf("\npopulation <- rbind(fraction = 100 * (1 - left * exp(c(0, 1.96, -1.96) * se_left)), excess = %s * (excess + c(0, -1.96, 1.96) * se_excess))", format(units, scientific = FALSE)))
# epiR stops when a cell of the table is empty. The exact methods below do not need every cell to be filled.
empty_cell <- function(tab, case_control) {
  code <- paste0("\nx <- as.numeric(t(tab)); exact <- fisher.test(tab); ratio <- c(exact$estimate, exact$conf.int)     # exact, conditional odds ratio",
    if (!case_control) r"---(
wilson <- function(k, n) { p <- k / n; m <- 1.96^2; (p + m / (2 * n) + c(-1, 1) * 1.96 * sqrt(p * (1 - p) / n + m / (4 * n^2))) / (1 + m / n) }
p1 <- x[1] / (x[1] + x[2]); p0 <- x[3] / (x[3] + x[4]); w1 <- wilson(x[1], x[1] + x[2]); w0 <- wilson(x[3], x[3] + x[4])
difference <- p1 - p0 + c(0, -sqrt((p1 - w1[1])^2 + (w0[2] - p0)^2), sqrt((w1[2] - p1)^2 + (p0 - w0[1])^2))     # Newcombe
h <- x + 0.5; near <- log(h[1] / (h[1] + h[2])) - log(h[3] / (h[3] + h[4])); se <- sqrt(1 / h[1] - 1 / (h[1] + h[2]) + 1 / h[3] - 1 / (h[3] + h[4])); half <- exp(near + c(0, -1.96, 1.96) * se))---")
  list(code = code, show = function(e, units) {
    rows <- c(list(e$ratio), if (!case_control) list(units * e$difference, e$half)); m <- as.data.frame(do.call(rbind, lapply(rows, unname))); names(m) <- c("estimate", "lower", "upper"); m[] <- lapply(m, function(v) ifelse(is.finite(v), v, NA))
    m <- cbind(measure = c("Odds ratio, exact", if (!case_control) c("Risk difference", "Risk ratio, 0.5 added to each cell")), m)
    list(tbl(m, "Measures of association", sprintf("95%% limits. An empty box is a ratio without an upper bound.%s", if (case_control) "" else sprintf(" The difference is per %s.", units))), tbl(data.frame(test = "Fisher exact", p = e$exact$p.value), "Test"))
  }, review = list(finding("warn", "An empty cell", "One of the four counts is 0, so the usual ratios and their intervals cannot be worked out. The exact odds ratio and the difference can. Read the limits, not the ratio itself.")),
    said = function(e) sprintf("One cell is empty. The exact odds ratio lies between %s and %s (95%% CI), Fisher p %s.", fmt_n(e$ratio[2]), if (is.finite(e$ratio[3])) fmt_n(e$ratio[3]) else "no upper limit", sub("^([0-9])", "= \\1", fmt_p(e$exact$p.value))))
}
use_population <- function(s, population) {
  for (k in rownames(population)) { i <- grepl("^Population attributable", s$measure) & grepl("fraction", s$measure) == (k == "fraction"); v <- population[k, 2:3]; v[!is.finite(v)] <- NA; if (any(i)) { s$lower[i] <- v[1]; s$upper[i] <- v[2] } }
  s
}
# Woolf's test of equal ratios over the strata, from the counts. epiR adds 0.5 to every cell for the odds ratio, also when no cell is empty.
woolf_tests <- function(method) paste0(r"---(
# do the strata agree? Woolf's test, over the strata in which the ratio and its variance exist
cells <- apply(tab, 3, function(k) as.numeric(t(k)))
woolf <- function(l, v) { ok <- is.finite(l) & is.finite(v) & v > 0; l <- l[ok]; w <- 1 / v[ok]; c(chisq = sum(w * (l - sum(w * l) / sum(w))^2), df = sum(ok) - 1) }
same_or <- woolf(log(cells[1, ] * cells[4, ] / (cells[2, ] * cells[3, ])), colSums(1 / cells)))---", if (method != "case.control") "\nn1 <- cells[1, ] + cells[2, ]; n0 <- cells[3, ] + cells[4, ]\nsame_rr <- woolf(log(cells[1, ] / n1 / (cells[3, ] / n0)), 1 / cells[1, ] - 1 / n1 + 1 / cells[3, ] - 1 / n0)")
two_by_two_blocks <- function(e, method, units, strat) {
  s <- e$fit$massoc.summary; s$var <- clean_measure(as.character(s$var)); names(s) <- c("measure", "estimate", "lower", "upper"); s <- use_population(s, e$population)
  d <- e$fit$massoc.detail
  # The Mantel-Haenszel risk difference is reported with Greenland and Robins limits (epiR's own Greenland-Robins result).
  mh_rd <- grepl("(M-H)", s$measure, fixed = TRUE) & grepl("difference", s$measure, ignore.case = TRUE) & !grepl("crude:", s$measure)
  if (strat && any(mh_rd) && !is.null(d$ARisk.mh.green)) { s$lower[mh_rd] <- d$ARisk.mh.green$lower[1]; s$upper[mh_rd] <- d$ARisk.mh.green$upper[1] }
  tests <- list(); rev <- list()
  cs <- if (strat) d$chi2.crude.uncor else d$chi2.strata.uncor
  fs <- if (strat) d$chi2.crude.fisher else d$chi2.strata.fisher
  if (!is.null(cs)) tests[[1]] <- data.frame(test = "Chi-square (uncorrected)", statistic = cs$test.statistic[1], df = cs$df[1], p = cs$p.value.2s[1])
  if (!is.null(fs)) tests[[2]] <- data.frame(test = "Fisher exact", statistic = NA, df = NA, p = fs$p.value.2s[1])
  if (strat) {
    if (!is.null(d$chi2.mh)) tests[[3]] <- data.frame(test = "Mantel-Haenszel chi-square", statistic = d$chi2.mh$test.statistic, df = d$chi2.mh$df, p = d$chi2.mh$p.value.2s)
    pt <- if (method == "cross.sectional") "prevalence ratios" else "risk ratios"
    for (h in list(list(e$same_rr, pt), list(e$same_or, "odds ratios"))) if (!is.null(h[[1]]) && h[[1]][["df"]] > 0) {
      pv <- stats::pchisq(h[[1]][["chisq"]], h[[1]][["df"]], lower.tail = FALSE)
      tests[[length(tests) + 1]] <- data.frame(test = sprintf("Homogeneity of %s (Woolf)", h[[2]]), statistic = h[[1]][["chisq"]], df = h[[1]][["df"]], p = pv)
      if (pv < 0.05) rev[[length(rev) + 1]] <- finding("warn", "Effect measure modification",
        sprintf("%s differ across strata (p = %s). A single Mantel-Haenszel summary may hide this; report stratum-specific estimates.", sub("^(.)", "\\U\\1", h[[2]], perl = TRUE), fmt_p(pv)))
    }
    bd <- d$bOR.homog %||% d$OR.homog.brday     # epiR names its results differently for each design
    if (!is.null(bd)) tests[[length(tests) + 1]] <- data.frame(test = "Homogeneity of odds ratios (Breslow-Day)", statistic = bd$test.statistic, df = bd$df, p = bd$p.value)
    kind <- c(case.control = "OR", cross.sectional = "PR", cohort.count = "RR", cohort.time = "IRR")[[method]]; key <- paste0(kind, c(".crude.wald", ".mh.wald"))
    if (all(key %in% names(d))) {
      cr <- d[[key[1]]]$est; mh <- d[[key[2]]]$est; ch <- 100 * abs(cr - mh) / mh
      rev[[length(rev) + 1]] <- finding(if (ch > 10) "warn" else "info", "Confounding by the stratifying variable",
        sprintf("The crude estimate (%.2f) and the Mantel-Haenszel adjusted estimate (%.2f) differ by %.1f%%. %s", cr, mh, ch,
                if (ch > 10) "A change above 10% is commonly read as confounding; prefer the adjusted estimate." else "This is little evidence of confounding by this variable."))
    }
  }
  ex <- suppressWarnings(stats::chisq.test(if (strat) apply(e$tab, 1:2, sum) else e$tab)$expected)
  if (any(ex < 5)) rev[[length(rev) + 1]] <- finding("warn", "Small expected counts",
    "At least one expected cell count is below 5. Use the Fisher exact p value; Wald confidence intervals may be poor.")
  st <- NULL
  if (strat) {
    st <- cbind(stratum = dimnames(e$tab)[[3]], d[[paste0(kind, ".strata.wald")]])
    names(st)[names(st) == "est"] <- c(OR = "odds ratio", PR = "prevalence ratio", RR = "risk ratio", IRR = "rate ratio")[[kind]]
  }
  # A case-control table cannot show whether the disease is common, and the E-value depends on it.
  ev <- if (method == "case.control") { o <- s[grepl("^Odds ratio", s$measure) & !grepl("crude", s$measure), ][1, ]; if (is.na(o$estimate)) "" else { if (o$estimate < 1) o[2:4] <- 1 / o[c(2, 4, 3)]; v <- function(x) if (x > 1) x + sqrt(x * (x - 1)) else 1
    sprintf(" The E-value depends on how common the disease is in the population. If it is rare, as in most case-control studies, it is %s for the %sodds ratio and %s for the limit nearest to 1. If it is common, it is %s and %s.", fmt_n(v(o$estimate), 2), if (strat) "adjusted " else "", fmt_n(v(o$lower), 2), fmt_n(v(sqrt(o$estimate)), 2), fmt_n(v(sqrt(max(1, o$lower))), 2)) } } else ""
  list(summary = s, blocks = list(tbl(s, "Measures of association and impact", paste0(sprintf("95%% confidence intervals. Differences are per %s. E-value: the minimum strength of association an unmeasured confounder would need with both exposure and outcome to explain away the estimate.", units), ev)),
                     if (!is.null(st)) tbl(st, "Stratum-specific estimates"),
                     if (length(tests)) tbl(do.call(rbind, tests), "Tests", if (strat) "Woolf's tests leave out strata in which an empty cell makes the ratio impossible to work out.")), review = rev)
}

# Number needed to treat or harm: one over the risk difference. When the interval for the difference includes zero
# the number has no single interval (it passes through infinity), so both directions are given (Altman 1998).
nnt_table <- function(ms, units, adjusted) {
  v <- as.character(ms$var); i <- which(startsWith(v, "Risk difference")); if (adjusted) i <- i[grepl("M-H", v[i]) & !grepl("crude", v[i])]
  if (!length(i)) return(NULL); r <- unlist(ms[i[1], c("est", "lower", "upper")]) / units; if (is.na(r[1]) || abs(r[1]) < 1e-12) return(NULL)
  n1 <- function(x) fmt_n(1 / abs(x), 1); harm <- r[1] > 0
  ci <- if (r[2] > 0 || r[3] < 0) { z <- sort(1 / abs(r[2:3])); sprintf("%s to %s", fmt_n(z[1], 1), fmt_n(z[2], 1)) } else sprintf("%s (event avoided) to infinity to %s (event caused)", n1(r[2]), n1(r[3]))
  tbl(data.frame(measure = if (harm) "Number needed to harm" else "Number needed to treat", estimate = n1(r[1]), `95% confidence interval` = ci, check.names = FALSE), "Number needed to treat or harm",
      sprintf("One divided by the %srisk difference: how many people would have to be exposed for one %s event. It applies only if the association is causal, and only over the follow-up period of these data.", if (adjusted) "adjusted " else "", if (harm) "extra" else "fewer"))
}
register("desc.2by2", "Describe", "Exposure and outcome (2 by 2 table)", group = "Association", pkgs = "epiR",
  desc = "Risk ratio, odds ratio, risk difference, attributable fractions, with optional stratification and Mantel-Haenszel adjustment.",
  validated = "epiR 2 by 2 routines; checked against Rothman, Epidemiology: An Introduction, and OpenEpi. Limits of the population measures are worked out from the counts and checked against Beyond the Basics, app. A.",
  formula = "RR = [a/(a+b)] / [c/(c+d)];  OR = ad/bc;  RD = a/(a+b) - c/(c+d);  AFe = (RR-1)/RR;  PAF = Pe(RR-1)/[1+Pe(RR-1)]",
  assumptions = "Causal reading needs no confounding, selection bias or measurement error. Odds ratios approximate risk ratios only when the outcome is rare.",
  params = list(p_var("exposure", "Exposure"), p_level("exposed", "Exposed category", of = "exposure"),
                p_var("outcome", "Outcome"), p_level("event", "Outcome category that counts as the event", of = "outcome"),
                p_var("stratum", "Stratify by (optional)", kind = "categorical", required = FALSE),
                p_choice("design", "Study design", c("cohort (risks)", "case control", "cross sectional")),
                p_num("units", "Report differences per", 100, min = 1)),
  fn = function(p, df) {
    need_groups(df, c(p$exposure, p$outcome))
    xl <- pick_level(df[[p$exposure]], p$exposed); yl <- pick_level(df[[p$outcome]], p$event)
    method <- switch(p$design, "cohort (risks)" = "cohort.count", "case control" = "case.control", "cross sectional" = "cross.sectional")
    strat <- has(p$stratum)
    if (strat && is.factor(df[[p$stratum]])) df[[p$stratum]] <- as.character(df[[p$stratum]])   # a category nobody is in is not a stratum
    code <- sprintf("exposed <- factor(as.character(df$%s) == %s, c(TRUE, FALSE), c(\"exposed\", \"unexposed\"))\noutcome <- factor(as.character(df$%s) == %s, c(TRUE, FALSE), c(\"event\", \"no event\"))\ntab <- table(exposed, outcome%s)\nfit <- epi.2by2(tab, method = %s, conf.level = 0.95, units = %s)",
                    bt(p$exposure), q(xl), bt(p$outcome), q(yl), if (strat) sprintf(", stratum = df$%s", bt(p$stratum)) else "", q(method), p$units)
    code <- paste0(code, population_impact(method, p$units), if (strat) woolf_tests(method))
    if (strat) { ok <- !is.na(df[[p$outcome]]) & !is.na(df[[p$exposure]]); g <- table(factor(as.character(df[[p$exposure]])[ok] == xl, c(TRUE, FALSE)), as.character(df[[p$stratum]])[ok]); lone <- colnames(g)[colSums(g == 0) > 0]
      if (length(lone)) fail(sprintf("Everyone with %s = %s is in the same exposure group, so nothing can be compared there. Leave these people out with Data, Apply eligibility criteria, or join the category with another one. They add nothing to the adjusted estimate.", p$stratum, paste(utils::head(lone, 5), collapse = ", "))) }
    if (!strat) { seen <- table(factor(as.character(df[[p$exposure]]) == xl, c(TRUE, FALSE)), factor(as.character(df[[p$outcome]]) == yl, c(TRUE, FALSE))); if (any(seen == 0) && all(rowSums(seen) > 0) && all(colSums(seen) > 0)) {
      z <- empty_cell(seen, method == "case.control"); e <- run_code(paste0(sub("\nfit <- .*", "", code), z$code), df); cc <- cc_note(df, c(p$exposure, p$outcome)); t2 <- e$tab
      return(res(txt(sprintf("Exposed: %s = %s. Event: %s = %s. %s", p$exposure, xl, p$outcome, yl, cc$note)), tbl(data.frame(group = rownames(t2), event = t2[, 1], `no event` = t2[, 2], total = rowSums(t2), check.names = FALSE), "Counts"), z$show(e, p$units), code = paste0(sub("\nfit <- .*", "", code), z$code), review = c(z$review, list(missing_finding(cc))), interpretation = z$said(e))) } }
    e <- run_code(code, df)
    t2 <- if (strat) apply(e$tab, 1:2, sum) else e$tab
    cnt <- data.frame(group = rownames(t2), event = t2[, 1], `no event` = t2[, 2], total = rowSums(t2),
                      `risk (%)` = 100 * t2[, 1] / rowSums(t2), check.names = FALSE)
    if (method == "case.control") names(cnt)[5] <- "cases among group (%)"
    b <- two_by_two_blocks(e, method, p$units, strat)
    cc <- cc_note(df, c(p$exposure, p$outcome, p$stratum))
    ms <- b$summary; names(ms) <- c("var", "est", "lower", "upper"); rr <- ms[1, ]; adj <- strat && any(grepl("M-H", ms$var, fixed = TRUE) & !grepl("crude", ms$var, ignore.case = TRUE)); if (adj) rr <- ms[which(grepl("M-H", ms$var, fixed = TRUE) & !grepl("crude", ms$var, ignore.case = TRUE))[1], ]
    nnt <- if (method == "cohort.count") nnt_table(ms, p$units, adj)
    res(txt(sprintf("Exposed: %s = %s. Event: %s = %s. %s", p$exposure, xl, p$outcome, yl, cc$note)),
        tbl(cnt, "Counts", digits = 1), b$blocks, nnt, code = code, review = c(b$review, list(missing_finding(cc))),
        interpretation = sprintf("%s %s is %.2f (95%% CI %.2f to %.2f).", if (adj) sprintf("Adjusted for %s, the", p$stratum) else "The", tolower(trimws(gsub("\\(M-H\\)|\\(crude:M-H\\)", "", clean_measure(as.character(rr$var))))), rr$est, rr$lower, rr$upper))
  })

register("desc.2by2calc", "Describe", "2 by 2 calculator (from counts)", group = "Association", pkgs = "epiR", data = FALSE,
  desc = "Enter the four cell counts of a table directly.",
  validated = "epiR; checked against OpenEpi Two by Two Table.",
  params = list(p_num("a", "Exposed with event", min = 0), p_num("b", "Exposed without event", min = 0),
                p_num("c", "Unexposed with event", min = 0), p_num("d", "Unexposed without event", min = 0),
                p_choice("design", "Study design", c("cohort (risks)", "case control", "cross sectional")), p_num("units", "Report differences per", 100, min = 1)),
  fn = function(p, df) {
    method <- switch(p$design, "cohort (risks)" = "cohort.count", "case control" = "case.control", "cross sectional" = "cross.sectional")
    code <- sprintf("tab <- as.table(matrix(c(%s, %s, %s, %s), 2, byrow = TRUE, dimnames = list(exposure = c(\"exposed\", \"unexposed\"), outcome = c(\"event\", \"no event\"))))\nfit <- epi.2by2(tab, method = %s, conf.level = 0.95, units = %s)",
                    p$a, p$b, p$c, p$d, q(method), p$units)
    code <- paste0(code, population_impact(method, p$units))
    seen <- matrix(c(p$a, p$b, p$c, p$d), 2, byrow = TRUE); if (any(rowSums(seen) == 0) || any(colSums(seen) == 0)) fail("A whole row or column of the table is empty, so there is nothing to compare."); if (any(abs(seen - round(seen)) > 1e-8)) fail("The four counts must be whole numbers.")
    if (any(seen == 0)) { z <- empty_cell(seen, method == "case.control"); code <- paste0(sub("\nfit <- .*", "", code), z$code); e <- run_code(code); return(res(z$show(e, p$units), code = code, review = z$review, interpretation = z$said(e))) }
    e <- run_code(code)
    b <- two_by_two_blocks(e, method, p$units, FALSE)
    res(b$blocks, code = code, review = b$review)
  })

register("desc.rates", "Describe", "Incidence rates and rate ratio", group = "Frequency", pkgs = "epiR",
  desc = "Events per person-time by group with exact Poisson confidence intervals, and the rate ratio between two groups.",
  validated = "epiR epi.conf (exact) and epi.2by2 cohort.time.",
  formula = "rate = events / person-time;  IRR = rate1 / rate0",
  params = list(p_var("event", "Event indicator (0/1) or count", kind = "numeric"), p_var("time", "Person-time", kind = "numeric"),
                p_var("group", "Group (optional)", kind = "categorical", required = FALSE), p_level("exposed", "Exposed group, compared with the other (optional)", of = "group"), p_num("units", "Report per", 1000, min = 1)),
  fn = function(p, df) {
    ev <- df[[p$event]]; pt <- df[[p$time]]; if (any(ev < 0, na.rm = TRUE) || any(pt < 0, na.rm = TRUE)) fail("Events and person-time cannot be negative.")
    use <- !is.na(ev) & !is.na(pt); if (!any(use) || any(tapply(pt[use], if (has(p$group)) droplevels(factor(df[[p$group]][use])) else rep(1, sum(use)), sum) <= 0)) fail("The person-time adds up to zero in the data or in one of the groups, so there is no rate.")
    g <- if (has(p$group)) sprintf("df$%s", bt(p$group)) else "rep(\"all\", nrow(df))"
    code <- sprintf("ok <- complete.cases(df$%s, df$%s)\nagg <- aggregate(cbind(events = df$%s, persontime = df$%s)[ok, ], list(group = %s[ok]), sum)\nci <- epi.conf(as.matrix(agg[, c(\"events\", \"persontime\")]), ctype = \"inc.rate\", method = \"exact\", conf.level = 0.95)[, c(\"est\", \"lower\", \"upper\")] * %s\nrates <- cbind(agg, ci)",
                    bt(p$event), bt(p$time), bt(p$event), bt(p$time), g, p$units)
    two <- has(p$group) && length(unique(stats::na.omit(df[[p$group]][use]))) == 2
    if (two && has(p$exposed) && !p$exposed %in% as.character(df[[p$group]][use])) fail(sprintf("%s has no group called %s.", p$group, p$exposed))
    if (two && has(p$exposed)) code <- paste0(code, sprintf("\nagg <- agg[order(agg$group == %s), ]     # the exposed group goes last and is compared with the other", q(p$exposed)))
    none <- two && any(tapply(ev[use], as.character(df[[p$group]])[use], sum) == 0)
    if (none) code <- paste0(code, "\nratio <- poisson.test(agg$events[2:1], agg$persontime[2:1])") else if (two) code <- paste0(code, "\ntab <- as.table(as.matrix(agg[2:1, c(\"events\", \"persontime\")]))\nfit <- epi.2by2(tab, method = \"cohort.time\", conf.level = 0.95, units = ", p$units, ")", population_impact("cohort.time", p$units))
    e <- run_code(code, df)
    if (two) e$rates <- e$rates[match(as.character(e$agg$group), as.character(e$rates$group)), ]
    r <- e$rates; names(r)[3] <- "person-time"; names(r)[4:6] <- c(paste("rate per", format(p$units, big.mark = ",", scientific = FALSE)), "lower", "upper")
    out <- list(tbl(r, "Incidence rates", "Exact Poisson 95% confidence intervals."))
    if (none) { v <- c(e$ratio$estimate, e$ratio$conf.int); v[!is.finite(v)] <- NA; out[[2]] <- tbl(data.frame(measure = "Rate ratio, exact", estimate = v[1], lower = v[2], upper = v[3], p = e$ratio$p.value), sprintf("%s compared with %s", r$group[2], r$group[1]), "One group had no events. An empty box is a ratio without a bound.") }
    else if (two) { s <- e$fit$massoc.summary; s$var <- clean_measure(as.character(s$var)); names(s) <- c("measure", "estimate", "lower", "upper"); s <- use_population(s, e$population)
      out[[2]] <- tbl(s, sprintf("%s compared with %s", r$group[2], r$group[1]), sprintf("Differences are per %s person-time units. \"Exposed\" means %s here.", format(p$units, big.mark = ",", scientific = FALSE), r$group[2])) }
    res(out, code = code, review = list(if (setequal(unique(ev[use]), 1:2)) finding("warn", "Events coded 1 and 2", sprintf("%s holds only the values 1 and 2, and they were added up as numbers of events. If 1 means no and 2 means yes, or the reverse, every rate here is wrong. Recode the variable to 0 and 1 first.", p$event))))
  })

register("desc.proportion", "Describe", "Prevalence or incidence proportion", group = "Frequency", pkgs = "epiR",
  desc = "A proportion with confidence interval, overall or by group.",
  validated = "epiR epi.conf; exact (Clopper-Pearson) and Wilson limits checked against binom.test and prop.test.",
  formula = "p = cases / n",
  params = list(p_var("outcome", "Outcome"), p_level("event", "Category that counts as a case", of = "outcome"),
                p_var("group", "Group (optional)", kind = "categorical", required = FALSE),
                p_choice("ci", "Confidence interval", c("exact", "wilson", "jeffreys")), p_num("units", "Report per", 100, min = 1)),
  fn = function(p, df) {
    need_groups(df, p$outcome); yl <- pick_level(df[[p$outcome]], p$event)
    g <- if (has(p$group)) sprintf("df$%s", bt(p$group)) else "rep(\"all\", nrow(df))"
    code <- sprintf("case <- as.character(df$%s) == %s\nok <- !is.na(case) & !is.na(%s)\nagg <- aggregate(cbind(cases = case, n = 1)[ok, , drop = FALSE], list(group = %s[ok]), sum)\nci <- epi.conf(as.matrix(agg[, c(\"cases\", \"n\")]), ctype = \"prevalence\", method = %s, conf.level = 0.95)[, c(\"est\", \"lower\", \"upper\")] * %s\nprops <- cbind(agg, ci)",
                    bt(p$outcome), q(yl), g, g, q(p$ci), p$units)
    e <- run_code(code, df); r <- e$props; names(r)[4:6] <- c(paste("per", fmt_n(p$units)), "lower", "upper")
    res(txt(sprintf("Case: %s = %s.", p$outcome, yl)), tbl(r, "Proportions", sprintf("95%% confidence intervals, %s.", c(exact = "exact (Clopper-Pearson)", wilson = "Wilson", jeffreys = "Jeffreys")[[p$ci]])),
        if (nrow(r) > 1) plt({ d <- r; names(d)[4] <- "est"; ggplot2::ggplot(d, ggplot2::aes(group, est)) + ggplot2::geom_pointrange(ggplot2::aes(ymin = lower, ymax = upper), colour = PAL[1]) +
            ggplot2::labs(x = p$group, y = paste("Per", fmt_n(p$units))) + ggplot2::expand_limits(y = 0) + theme_epi() }, "Proportion by group"), code = code)
  })

register("desc.table1", "Describe", "Characteristics table (Table 1)", group = "Summaries", pkgs = "gtsummary",
  desc = "Summary of participant characteristics, overall or by group, ready for a manuscript.",
  params = list(p_var("vars", "Characteristics", multiple = TRUE), p_var("by", "Compare across (optional)", kind = "categorical", required = FALSE),
                p_choice("stat", "Numeric summary", c("mean (SD)", "median (IQR)")), p_bool("pvalues", "Add p values", FALSE),
                p_bool("missing", "Show missing counts", TRUE), p_choice("journal", "Journal style", c("none", "JAMA", "Lancet", "NEJM"), help = "Formats numbers, percentages and p values the way the journal asks.")),
  fn = function(p, df) {
    st <- if (p$stat == "mean (SD)") "\"{mean} ({sd})\"" else "\"{median} ({p25}, {p75})\""
    jr <- if (has(p$journal) && p$journal != "none") sprintf("theme_gtsummary_journal(%s)\n", q(tolower(p$journal))) else "reset_gtsummary_theme()\n"
    code <- sprintf(paste0(jr, "t1 <- tbl_summary(df[, %s, drop = FALSE], %sstatistic = list(all_continuous() ~ %s), missing = %s)%s\ntab <- as.data.frame(as_tibble(t1, col_labels = TRUE))"),
                    qv(unique(c(p$vars, p$by))), if (has(p$by)) sprintf("by = %s, ", q(p$by)) else "", st, q(if (p$missing) "ifany" else "no"),
                    if (p$pvalues && has(p$by)) " |> add_p()" else "")
    e <- run_code(code, df); tab <- e$tab; gtsummary::reset_gtsummary_theme()
    level <- e$t1$table_body$row_type != "label"; if (length(level) == nrow(tab)) tab[[1]][level] <- paste0("\u2003", tab[[1]][level]) # levels are indented under their variable, as in print
    names(tab) <- gsub("\\*\\*", "", names(tab)); if (has(p$by)) names(tab) <- sub("^(.*?)(\\s*N = )", paste0(p$by, ": \\1\\2"), names(tab), perl = TRUE); names(tab) <- gsub("\\s*\\n\\s*", ", ", names(tab))
    used <- if (p$pvalues && has(p$by)) { m <- unique(stats::na.omit(e$t1$table_body[, c("label", "test_name", "var_label")])); m <- m[!duplicated(m$var_label), ]
      nice <- c(chisq.test = "Pearson chi-square test", chisq.test.no.correct = "Pearson chi-square test", fisher.test = "Fisher exact test", wilcox.test = "Wilcoxon rank sum test", kruskal.test = "Kruskal-Wallis test", t.test = "t test", aov = "one-way ANOVA", oneway.test = "one-way ANOVA")
      g <- split(m$var_label, ifelse(is.na(nice[m$test_name]), m$test_name, nice[m$test_name])); paste0(" P values: ", paste(vapply(names(g), function(k) sprintf("%s for %s", k, paste(g[[k]], collapse = ", ")), ""), collapse = "; "), ".") } else ""
    listed <- Filter(function(v) is.numeric(df[[v]]) && length(unique(stats::na.omit(df[[v]]))) > 2 && any(e$t1$table_body$variable == v & e$t1$table_body$var_type == "categorical"), unique(unlist(p$vars)))
    asis <- if (length(listed)) sprintf(" Numeric variables with fewer than 10 different values are listed value by value, as n (%%): %s.", paste(listed, collapse = ", ")) else ""
    lost <- if (has(p$by)) sum(is.na(df[[p$by]])) else 0
    rev <- list(if (lost > 0) finding(if (lost > 0.1 * nrow(df)) "warn" else "info", "People without a group", sprintf("%d of %d rows have no value for %s, so they are not in this table.", lost, nrow(df), p$by)))
    if (p$pvalues) rev[[2]] <- finding("info", "P values in a characteristics table",
      "In a randomised trial, baseline p values test a null that is true by design; in observational data they do not measure confounding. Standardised differences are usually more informative.")
    res(tbl(tab, "Participant characteristics", paste0(if (p$stat == "mean (SD)") "Mean (SD) for numeric variables; n (%) for categories." else "Median (IQR) for numeric variables; n (%) for categories.", asis, used)),
        code = code, review = rev)
  })

register("desc.explore", "Describe", "Explore one variable", group = "Summaries",
  desc = "Distribution of a single variable, with a plot.",
  params = list(p_var("var", "Variable"), p_var("by", "Split by (optional)", kind = "categorical", required = FALSE)),
  fn = function(p, df) {
    x <- df[[p$var]]; isnum <- is.numeric(x) && length(unique(stats::na.omit(x))) > 10
    g <- if (has(p$by)) sprintf("df$%s", bt(p$by)) else "rep(\"all\", nrow(df))"
    if (isnum) {
      code <- sprintf("summ <- do.call(rbind, lapply(split(df$%s, %s), function(x) data.frame(n = sum(!is.na(x)), missing = sum(is.na(x)), mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE), min = quantile(x, 0, na.rm = TRUE), q1 = quantile(x, .25, na.rm = TRUE), median = median(x, na.rm = TRUE), q3 = quantile(x, .75, na.rm = TRUE), max = quantile(x, 1, na.rm = TRUE))))", bt(p$var), g)
      e <- run_code(code, df)
      d <- data.frame(x = x, g = if (has(p$by)) factor(df[[p$by]]) else "all")
      res(tbl(cbind(group = rownames(e$summ), e$summ), "Summary"),
          plt(ggplot2::ggplot(d[!is.na(d$x), ], ggplot2::aes(x, fill = g)) + ggplot2::geom_histogram(bins = 30, alpha = .8, position = "identity", colour = "white") +
                ggplot2::scale_fill_manual(values = group_colours(d$g), name = p$by) + ggplot2::labs(x = p$var, y = "Count") + theme_epi() +
                (if (has(p$by)) ggplot2::facet_wrap(~g, ncol = 1) else ggplot2::guides(fill = "none")), "Distribution"), code = code)
    } else {
      code <- sprintf("tab <- table(df$%s, %s, useNA = \"ifany\")\nnamed <- function(x) ifelse(is.na(x), \"(missing)\", x); values <- named(rownames(tab)); groups <- named(colnames(tab))\nfreq <- as.data.frame(matrix(tab, nrow(tab))); pct <- as.data.frame(matrix(100 * prop.table(tab, 2), nrow(tab)))\nnames(freq) <- names(pct) <- groups", bt(p$var), g)
      e <- run_code(code, df)
      out <- cbind(value = e$values, e$freq, stats::setNames(e$pct, paste0(names(e$pct), " (%)")))
      d <- as.data.frame(e$tab); names(d) <- c("v", "g", "n")
      res(tbl(out, "Frequencies", digits = 1),
          plt(ggplot2::ggplot(d, ggplot2::aes(v, n, fill = g)) + ggplot2::geom_col(position = "dodge") + ggplot2::scale_fill_manual(values = group_colours(d$g), name = p$by) +
                ggplot2::labs(x = p$var, y = "Count") + theme_epi() + (if (!has(p$by)) ggplot2::guides(fill = "none")), "Frequencies"), code = code)
    }
  })

register("desc.crosstab", "Describe", "Cross tabulation and trend", group = "Association",
  desc = "An r by c table with chi-square and Fisher tests, and a test for trend when the outcome is binary and the exposure ordered.",
  params = list(p_var("row", "Row variable (exposure)"), p_var("col", "Column variable (outcome)")),
  fn = function(p, df) {
    v <- df[[p$row]]; u <- if (is.factor(v)) levels(droplevels(v)) else as.character(sort(unique(stats::na.omit(v)))); byn <- if (!is.numeric(v) && !is.ordered(v)) by_first_number(u)
    # The trend test needs an order. Numbers have one, and so do categories that name a number or that somebody put in order. The alphabet is not one.
    known <- is.numeric(v) || is.ordered(v) || !is.null(byn) || (is.factor(v) && (!identical(u, sort(u)) || any(grepl("[0-9]", u)))); trend <- length(unique(stats::na.omit(df[[p$col]]))) == 2 && length(u) > 2
    many <- length(u) * length(unique(stats::na.omit(df[[p$col]]))) > 12
    code <- sprintf("tab <- table(%s, droplevels(factor(df$%s)))\nchi <- chisq.test(tab, correct = FALSE)\n%sfis <- tryCatch(fisher.test(tab%s), error = function(e) NULL)%s",
                    if (!is.null(byn) && !identical(byn, u)) sprintf("factor(df$%s, %s)", bt(p$row), qv(byn)) else sprintf("droplevels(factor(df$%s))", bt(p$row)), bt(p$col),
                    if (many) "set.seed(1)     # the same random tables every time\n" else "", if (many) ", simulate.p.value = TRUE, B = 20000" else "", if (trend && known) "\ntrend <- if (ncol(tab) == 2 && nrow(tab) > 2) prop.trend.test(tab[, 2], rowSums(tab)) else NULL" else "")
    e <- run_code(code, df)
    tab <- as.data.frame.matrix(e$tab); pc <- as.data.frame.matrix(100 * prop.table(e$tab, 1))
    out <- cbind(` ` = rownames(tab), tab, total = rowSums(tab), stats::setNames(pc, paste0(names(pc), " (row %)")))
    tt <- data.frame(test = "Chi-square", statistic = unname(e$chi$statistic), df = unname(e$chi$parameter), p = e$chi$p.value)
    if (!is.null(e$fis)) tt <- rbind(tt, data.frame(test = if (many) "Fisher exact, p from 20,000 random tables" else "Fisher exact", statistic = NA, df = NA, p = e$fis$p.value))
    if (!is.null(e$trend)) tt <- rbind(tt, data.frame(test = "Chi-square for linear trend in proportions", statistic = unname(e$trend$statistic), df = 1, p = e$trend$p.value))
    rev <- if (any(e$chi$expected < 5)) list(finding("warn", "Small expected counts", sprintf("%d of %d cells have an expected count below 5. Prefer the Fisher exact result.", sum(e$chi$expected < 5), length(e$chi$expected)))) else list()
    if (trend && !known) rev[[length(rev) + 1]] <- finding("info", "No test for trend", sprintf("%s is text, and text has no order that can be relied on (high, low, medium is alphabetical). If the categories have an order, begin their names with a number, such as 1 low, 2 medium, 3 high (Data, Recode a variable), and run again.", p$row))
    res(tbl(out, "Counts and row percentages", digits = 1), tbl(tt, "Tests", if (!is.null(e$trend)) sprintf("The trend runs over %s, in that order and in equal steps. It has no meaning if this is not a real order.", paste(rownames(e$tab), collapse = ", "))), code = code, review = rev)
  })

register("desc.direct", "Describe", "Direct standardisation", group = "Standardisation", pkgs = "epiR",
  desc = "Age (or other stratum) adjusted rates for each population, weighted to a standard population. Data need one row per population and stratum.",
  validated = "epiR epi.directadj (Fay and Feuer gamma confidence intervals).",
  formula = "adjusted rate = sum over strata of (stratum rate x standard weight)",
  params = list(p_var("group", "Population", kind = "categorical"), p_var("stratum", "Stratum (for example age group)"),
                p_var("events", "Events", kind = "numeric"), p_var("pop", "Population at risk or person-time", kind = "numeric"),
                p_var("std", "Standard population (blank: pooled population in the data)", kind = "numeric", required = FALSE), p_num("units", "Report per", 100000, min = 1)),
  fn = function(p, df) {
    need <- c(p$group, p$stratum, p$events, p$pop, p$std); gap <- need[colSums(is.na(df[need])) > 0]; if (length(gap)) fail(sprintf("%s has missing values. Every population needs a complete row for every stratum, or its rate would be too low or too high.", gap[1]))
    if (has(p$std) && any(tapply(df[[p$std]], as.character(df[[p$stratum]]), function(v) length(unique(v))) > 1)) fail(sprintf("%s has more than one value within a stratum. The standard population must be the same in every row of a stratum.", p$std))
    code <- sprintf("obs <- xtabs(%s ~ %s + %s, df, drop.unused.levels = TRUE)\ntar <- xtabs(%s ~ %s + %s, df, drop.unused.levels = TRUE)\nstd <- %s\nadj <- epi.directadj(unclass(obs), unclass(tar), std = matrix(std, nrow = 1, dimnames = list(\"\", colnames(obs))), units = %s, conf.level = 0.95)",
                    bt(p$events), bt(p$group), bt(p$stratum), bt(p$pop), bt(p$group), bt(p$stratum),
                    if (has(p$std)) sprintf("tapply(df$%s, df$%s, function(x) x[1])[colnames(obs)]", bt(p$std), bt(p$stratum)) else "colSums(tar)", p$units)
    e <- run_code(code, df)
    hole <- which(e$tar <= 0, arr.ind = TRUE); if (nrow(hole)) fail(sprintf("%s has no population for %s = %s, so its standardised rate would leave that stratum out and be too low. Add the missing row, or leave the stratum out for every population.", rownames(e$tar)[hole[1, 1]], p$stratum, colnames(e$tar)[hole[1, 2]]))
    said <- function(x) { x <- as.data.frame(x); stats::setNames(x, c("group", "events", "population", "rate", "lower", "upper")) }; cr <- said(e$adj$crude.strata); ad <- said(e$adj$adj.strata)
    res(tbl(ad, sprintf("Directly standardised rates per %s", format(p$units, big.mark = ",", scientific = FALSE)), "Gamma 95% confidence intervals (Fay and Feuer)."),
        tbl(cr, sprintf("Crude rates per %s", format(p$units, big.mark = ",", scientific = FALSE))), code = code)
  })

register("desc.smr", "Describe", "Indirect standardisation (SMR)", group = "Standardisation", pkgs = "epiR",
  desc = "Standardised mortality or morbidity ratio: observed events against those expected from reference rates. Data need one row per population and stratum.",
  validated = "epiR epi.indirectadj; exact Poisson limits.",
  formula = "SMR = observed / expected;  expected = sum over strata of (population x reference rate)",
  params = list(p_var("group", "Population", kind = "categorical"), p_var("stratum", "Stratum (for example age group)"),
                p_var("events", "Observed events", kind = "numeric"), p_var("pop", "Population at risk or person-time", kind = "numeric"),
                p_var("rate", "Reference rate per person (same for each population)", kind = "numeric")),
  fn = function(p, df) {
    need <- c(p$group, p$stratum, p$events, p$pop, p$rate); gap <- need[colSums(is.na(df[need])) > 0]; if (length(gap)) fail(sprintf("%s has missing values. Observed and expected events must come from the same complete rows.", gap[1]))
    if (any(tapply(df[[p$rate]], as.character(df[[p$stratum]]), function(v) length(unique(v))) > 1)) fail(sprintf("%s has more than one value within a stratum. The reference rate must be the same in every row of a stratum.", p$rate))
    code <- sprintf("obs <- as.matrix(tapply(df$%s, df$%s, sum))\npop <- unclass(xtabs(%s ~ %s + %s, df))\nstd <- matrix(tapply(df$%s, df$%s, function(x) x[1])[colnames(pop)], nrow = 1)\nsmr <- epi.indirectadj(obs, pop, std, units = 1, conf.level = 0.95)",
                    bt(p$events), bt(p$group), bt(p$pop), bt(p$group), bt(p$stratum), bt(p$rate), bt(p$stratum))
    e <- run_code(code, df)
    res(tbl({ s <- as.data.frame(e$smr$smr.strata); if (ncol(s) == 5) s <- cbind(rownames(e$smr$smr.strata) %||% "", s); stats::setNames(s, c("group", "observed", "expected", "standardised ratio", "lower", "upper")) }, "Standardised ratio", "95% confidence interval."), code = code)
  })

register("desc.epicurve", "Describe", "Epidemic curve", group = "Outbreaks",
  desc = "Cases by date of onset.",
  params = list(p_var("date", "Onset date or time"), p_choice("by", "Interval", c("day", "week", "month", "hour")),
                p_var("group", "Colour by (optional)", kind = "categorical", required = FALSE)),
  fn = function(p, df) {
    x <- x0 <- df[[p$date]]
    if (!inherits(x, c("Date", "POSIXct"))) x <- tryCatch(as.POSIXct(as.character(x), tz = "UTC"), error = function(e) fail("The onset variable could not be read as a date. Convert it in the Data workspace first."))
    code <- sprintf(if (inherits(x0, "POSIXct")) "onset <- as.POSIXct(format(df$%s, \"%%Y-%%m-%%d %%H:%%M:%%S\"), tz = \"UTC\")     # the time on the clock, so that summer time moves no case to another day\nbin <- cut(onset, %s)\ncounts <- as.data.frame(table(interval = bin%s))" else "onset <- as.POSIXct(as.character(df$%s), tz = \"UTC\")\nbin <- cut(onset, %s)\ncounts <- as.data.frame(table(interval = bin%s))", bt(p$date), q(p$by),
                    if (has(p$group)) sprintf(", group = df$%s", bt(p$group)) else "")
    e <- run_code(code, df); d <- e$counts
    if (p$by == "hour" && !inherits(x0, "POSIXct") && all(format(x[!is.na(x)], "%H:%M") == "00:00")) fail("This variable holds dates without a time of day. Choose day, week or month.")
    lv <- levels(d$interval); at <- as.POSIXct(ifelse(nchar(lv) > 10, lv, paste(lv, "00:00:00")), tz = "UTC"); every <- ceiling(length(lv) / 24)
    say <- if (p$by == "hour") format(at, ifelse(seq_along(at) == 1 | format(at, "%H") == "00", "%d %b %H:%M", "%H:%M")) else if (p$by == "month") format(at, "%b %Y") else format(at, "%d %b %Y")
    res(plt(ggplot2::ggplot(d, ggplot2::aes(interval, Freq, fill = if (has(p$group)) group else "x")) + ggplot2::geom_col(width = 1, colour = "white") +
              ggplot2::scale_fill_manual(values = if (has(p$group)) group_colours(d$group) else PAL, name = p$group) + ggplot2::labs(x = paste("Onset by", p$by), y = "Cases") + ggplot2::scale_x_discrete(breaks = lv[seq(1, length(lv), every)], labels = say[seq(1, length(lv), every)]) + ggplot2::scale_y_continuous(breaks = function(l) unique(round(pretty(l)))) + theme_epi() +
              ggplot2::theme(axis.text.x = ggplot2::element_text(angle = if (length(lv) > 8) 60 else 0, hjust = if (length(lv) > 8) 1 else 0.5, size = 8)) + (if (!has(p$group)) ggplot2::guides(fill = "none")), "Epidemic curve", w = 8),
        tbl(stats::setNames(d[d$Freq > 0, ], c(paste("starting"), if (has(p$group)) p$group, "cases")), "Cases per interval"), code = code)
  })

register("desc.attack", "Describe", "Attack rates by exposure (outbreak)", group = "Outbreaks",
  desc = "For each suspected exposure: attack rate in those exposed and unexposed, risk ratio and Fisher exact p value.",
  validated = "Checked against epiR; reproduces the CDC Oswego teaching case (vanilla ice cream RR 5.57).",
  params = list(p_var("ill", "Illness indicator"), p_level("event", "Category that counts as ill", of = "ill"),
                p_var("items", "Exposures (for example food items)", multiple = TRUE), p_text("exposed", "Value meaning exposed", "Y", required = TRUE)),
  fn = function(p, df) {
    need_groups(df, p$ill); yl <- pick_level(df[[p$ill]], p$event)
    none <- Filter(function(v) !any(as.character(df[[v]]) == p$exposed, na.rm = TRUE), unlist(p$items))
    if (length(none)) fail(sprintf("Nobody has the value \"%s\" in %s, so everyone would count as unexposed. The values of %s are: %s. Type the value that means exposed exactly as it stands in the data, and untick exposures that nobody had.", p$exposed, paste(none, collapse = ", "), none[1], paste(utils::head(unique(stats::na.omit(as.character(df[[none[1]]]))), 6), collapse = ", ")))
    code <- sprintf("ill <- as.character(df$%s) == %s\nattack <- do.call(rbind, lapply(%s, function(v) {\n  ex <- as.character(df[[v]]) == %s\n  tab <- table(factor(ex, c(TRUE, FALSE)), factor(ill, c(TRUE, FALSE)))\n  n <- rowSums(tab); rr <- (tab[1, 1] / n[[1]]) / (tab[2, 1] / n[[2]])\n  se <- if (all(tab[, 1] > 0)) sqrt(1 / tab[1, 1] - 1 / n[[1]] + 1 / tab[2, 1] - 1 / n[[2]]) else NA     # Wald interval on the log scale\n  data.frame(exposure = v, ill_exposed = tab[1, 1], n_exposed = sum(tab[1, ]), ar_exposed = 100 * tab[1, 1] / sum(tab[1, ]),\n    ill_unexposed = tab[2, 1], n_unexposed = sum(tab[2, ]), ar_unexposed = 100 * tab[2, 1] / sum(tab[2, ]),\n    rr = rr, lower = rr * exp(-qnorm(0.975) * se), upper = rr * exp(qnorm(0.975) * se), p = fisher.test(tab)$p.value)\n}))\nattack <- attack[order(-attack$rr), ]",
                    bt(p$ill), q(yl), qv(p$items), q(p$exposed))
    e <- run_code(code, df); a <- e$attack
    names(a) <- c("exposure", "ill", "exposed", "attack rate % (exposed)", "ill ", "unexposed", "attack rate % (unexposed)", "risk ratio", "lower", "upper", "p")
    res(tbl(a, "Exposure-specific attack rates", paste0("Sorted by risk ratio.", if (any(is.infinite(e$attack$rr))) " Inf: nobody without the exposure fell ill, so the ratio has no upper bound. Such an exposure deserves a close look; it cannot be drawn in the plot." else "", " Fisher exact p values. With many exposures tested, some small p values arise by chance."), digits = 2),
        plt({ d <- e$attack[is.finite(e$attack$rr) & e$attack$rr > 0, ]; ggplot2::ggplot(d, ggplot2::aes(stats::reorder(exposure, rr), rr)) + ggplot2::geom_hline(yintercept = 1, linetype = 2) +
            ggplot2::geom_pointrange(ggplot2::aes(ymin = lower, ymax = upper), colour = PAL[1]) + ggplot2::scale_y_log10() + ggplot2::coord_flip() + ggplot2::labs(x = NULL, y = "Risk ratio (log scale)") + theme_epi() }, "Risk ratios"),
        code = code)
  })

register("desc.pyramid", "Describe", "Population pyramid", group = "Summaries",
  desc = "Age and sex structure of a population.",
  params = list(p_var("age", "Age group", kind = "categorical"), p_var("sex", "Sex", kind = "categorical"),
                p_var("count", "Count (blank: one row per person)", kind = "numeric", required = FALSE)),
  fn = function(p, df) {
    sexes <- unique(stats::na.omit(as.character(df[[p$sex]]))); if (length(sexes) > 2) fail(sprintf("A pyramid has two sides, and %s has %d categories: %s. Leave the others out first with Data, Apply eligibility criteria.", p$sex, length(sexes), paste(utils::head(sexes, 6), collapse = ", ")))
    ages <- if (is.numeric(df[[p$age]]) || is.ordered(df[[p$age]])) NULL else by_first_number(unique(stats::na.omit(as.character(df[[p$age]]))))
    code <- sprintf("pyr <- as.data.frame(xtabs(%s ~ %s + %s, df, drop.unused.levels = TRUE))", if (has(p$count)) bt(p$count) else "", if (is.null(ages)) bt(p$age) else sprintf("factor(%s, %s)", bt(p$age), qv(ages)), bt(p$sex))
    e <- run_code(code, df); d <- e$pyr; names(d) <- c("age", "sex", "n")
    lv <- levels(factor(d$sex)); d$v <- ifelse(d$sex == lv[1], -d$n, d$n)
    res(plt(ggplot2::ggplot(d, ggplot2::aes(age, v, fill = sex)) + ggplot2::geom_col(width = .9) + ggplot2::coord_flip() +
              ggplot2::scale_y_continuous(labels = function(x) format(abs(x), big.mark = ",")) + ggplot2::scale_fill_manual(values = PAL[1:2]) + ggplot2::labs(x = p$age, y = "Population") + theme_epi(), "Population pyramid"),
        tbl({ w <- stats::reshape(d[, 1:3], idvar = "age", timevar = "sex", direction = "wide"); names(w) <- sub("^n\\.", "", names(w)); w }, "Counts"), code = code)
  })
