# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Further methods: design, quantitative bias analysis, regression discontinuity, reproduction number,
# control charts, distributed lag models, case-crossover, equity, diagnostic and network meta-analysis,
# age-period-cohort, external validation, nonlinear regression, genetic association, spatial models.

# ---------- study design ----------
register("design.ss_noninf", "Design", "Sample size: non-inferiority and equivalence", group = "Sample size and power", pkgs = "epiR", data = FALSE,
  desc = "People needed per group to show that a new treatment is not worse than, or is equivalent to, a control by more than a margin, for a yes/no outcome.",
  validated = "epiR::epi.ssninfb and epi.ssequb (Stevenson et al.), after Chow, Shao and Wang.",
  assumptions = "The margin is fixed before the study and is clinically defensible. Outcomes are independent between people.",
  params = list(p_choice("kind", "Aim", c("non-inferiority", "equivalence")), p_num("treat", "Expected proportion with success, new treatment", 0.85, min = 0.001, max = 0.999),
                p_num("control", "Expected proportion with success, control", 0.85, min = 0.001, max = 0.999), p_num("delta", "Margin (absolute difference in proportions)", 0.10, min = 0.001, max = 0.9),
                p_num("power", "Power", 0.80, min = 0.5, max = 0.999), p_num("alpha", "Alpha (one-sided for non-inferiority)", 0.025, min = 0.0001, max = 0.2), p_num("ratio", "Allocation ratio, new to control", 1, min = 0.1, max = 10)),
  fn = function(p, df) {
    if (p$kind == "non-inferiority" && p$treat - p$control <= -p$delta + 1e-9) fail("With these proportions the new treatment is worse by the whole margin or more, so non-inferiority cannot be shown with any number of people. Use a wider margin, or other expected proportions.")
    if (p$kind == "equivalence" && abs(p$treat - p$control) >= p$delta - 1e-9) fail("With these proportions the treatments differ by the whole margin or more, so equivalence cannot be shown with any number of people. Use a wider margin, or other expected proportions.")
    code <- if (p$kind == "non-inferiority") sprintf("n <- epi.ssninfb(treat = %s, control = %s, delta = %s, n = NA, power = %s, r = %s, nfractional = TRUE, alpha = %s)", p$treat, p$control, p$delta, p$power, p$ratio, p$alpha)
            else sprintf("n <- epi.ssequb(treat = %s, control = %s, delta = %s, n = NA, power = %s, r = %s, type = \"equivalence\", nfractional = TRUE, alpha = %s)", p$treat, p$control, p$delta, p$power, p$ratio, p$alpha)
    code <- paste0(code, "\nsizes <- ceiling(c(n$n.treat, n$n.control))   # each group is rounded up")
    e <- run_code(code)
    res(tbl(data.frame(group = c("New treatment", "Control", "Total"), `needed for analysis` = c(e$sizes, sum(e$sizes)), check.names = FALSE), "Sample size", if (p$kind == "equivalence" && p$treat != p$control) "The formula splits the risk of missing equivalence evenly between the two sides. That is exact when the proportions are equal; when they differ, as here, it asks for more people than the power you set needs."),
        code = code, review = list(finding("info", "The margin drives everything", "Halving the margin roughly quadruples the sample size. Justify the margin from the smallest difference that would change practice, not from the budget.")))
  })

register("design.ss_diag", "Design", "Sample size: diagnostic accuracy study", group = "Sample size and power", data = FALSE,
  desc = "People needed to estimate sensitivity or specificity to within a chosen margin, allowing for how common the disease is among those tested.",
  validated = "The formula of Buderer (1996), written out in the code.",
  formula = "Sensitivity: people with the disease = z^2 Se (1 - Se) / d^2;  total = that / prevalence.  Specificity: people without it = z^2 Sp (1 - Sp) / d^2;  total = that / (1 - prevalence)",
  params = list(p_choice("target", "Estimate", c("sensitivity", "specificity")), p_num("value", "Expected value", 0.90, min = 0.01, max = 0.999), p_num("prev", "Prevalence of disease among those tested", 0.20, min = 0.001, max = 0.999),
                p_num("eps", "Margin of error (absolute)", 0.05, min = 0.001, max = 0.5), p_num("conf", "Confidence level", 0.95, min = 0.5, max = 0.999)),
  fn = function(p, df) {
    se <- p$target == "sensitivity"; who <- if (se) "with" else "without"
    code <- sprintf("z <- qnorm(1 - (1 - %s) / 2)\nneeded <- z^2 * %s * (1 - %s) / %s^2   # people %s the disease\ntotal <- needed / %s                    # %s is known only from them", p$conf, p$value, p$value, p$eps, who, if (se) p$prev else sprintf("(1 - %s)", p$prev), p$target)
    e <- run_code(code); up <- function(x) ceiling(x - 1e-9)
    res(tbl(data.frame(quantity = c("People to recruit", sprintf("Of whom %s the disease", who)), value = up(c(e$total, e$needed))), "Sample size", sprintf("To estimate %s of %s to within %s, at prevalence %s.", p$target, p$value, p$eps, p$prev)), code = code)
  })

# ---------- quantitative bias analysis ----------
zero_cell <- function(p) if (any(c(p$a, p$b, p$c, p$d) == 0)) finding("warn", "A cell is 0", "One of the four counts is 0. Ratios then come out as 0, infinite (Inf) or empty, and their intervals cannot be used.")
bias_tab <- function(p) sprintf("tab <- matrix(c(%s, %s, %s, %s), 2, byrow = TRUE, dimnames = list(c(\"cases\", \"non-cases\"), c(\"exposed\", \"unexposed\")))", p$a, p$b, p$c, p$d)
bias_counts <- list(p_num("a", "Exposed cases", min = 0), p_num("b", "Unexposed cases", min = 0), p_num("c", "Exposed non-cases", min = 0), p_num("d", "Unexposed non-cases", min = 0))
bias_out <- function(m, title, notes = NULL) { m <- as.matrix(m); d <- data.frame(measure = trimws(sub(":$", "", rownames(m))), m, check.names = FALSE); names(d)[2] <- "estimate"
  if (ncol(d) >= 4) names(d)[3:4] <- c("lower", "upper"); tbl(d, title, notes) }

register("bias.confounding", "Bias", "Unmeasured confounder", group = "Quantitative bias analysis", pkgs = "episensr", data = FALSE,
  desc = "Shows what the association would be after adjusting for a confounder you did not measure, given how strongly you think it relates to the outcome and to the exposure.",
  validated = "episensr::confounders (Haine), implementing Lash, Fox and Fink, Applying Quantitative Bias Analysis to Epidemiologic Data.",
  assumptions = "One binary confounder, no effect modification by it. The answer is only as good as the three bias parameters you supply.",
  params = c(bias_counts, list(p_choice("measure", "Measure", c("RR", "OR", "RD")), p_num("assoc", "Association of the confounder with the outcome (same scale as the measure)", 2),
                               p_num("p1", "Prevalence of the confounder among the exposed", 0.5, min = 0, max = 1), p_num("p0", "Prevalence of the confounder among the unexposed", 0.2, min = 0, max = 1))),
  fn = function(p, df) {
    code <- sprintf("%s\nout <- confounders(tab, type = %s, bias_parms = c(%s, %s, %s))", bias_tab(p), q(p$measure), p$assoc, p$p1, p$p0)
    e <- run_code(code)
    # The rows for people with and without the confounder are already adjusted.
    ob <- e$out$obs_measures; ad <- e$out$adj_measures
    res(bias_out(ob[1, , drop = FALSE], "Observed"), bias_out(rbind(ad[, 1, drop = FALSE], ob[-1, 1, drop = FALSE]), "Adjusted for the unmeasured confounder", "Confounder + and - are the people with and without the confounder."),
        tbl(stats::setNames(data.frame(trimws(sub(":$", "", rownames(ad))), ad[, 2]), c("measure", if (p$measure == "RD") "observed minus adjusted" else "ratio of observed to adjusted")), "Size of the confounding"), code = code,
        review = list(zero_cell(p), finding("info", "This is a what-if", "Report the bias parameters and where they came from. Try a range of values; if the conclusion changes within a plausible range, say so.")))
  })

register("bias.misclass", "Bias", "Exposure or outcome misclassification", group = "Quantitative bias analysis", pkgs = "episensr", data = FALSE,
  desc = "Corrects a two by two table for imperfect measurement of the exposure or the outcome, given sensitivity and specificity.",
  validated = "episensr::misclass (Haine), implementing Lash, Fox and Fink.",
  assumptions = "Sensitivity and specificity are known. Setting them equal in both groups means non-differential misclassification.",
  params = c(bias_counts, list(p_choice("what", "Misclassified", c("exposure", "outcome")), p_num("se1", "Sensitivity, first group", 0.9, min = 0, max = 1), p_num("se0", "Sensitivity, second group", 0.9, min = 0, max = 1),
                               p_num("sp1", "Specificity, first group", 0.95, min = 0, max = 1), p_num("sp0", "Specificity, second group", 0.95, min = 0, max = 1))),
  fn = function(p, df) {
    code <- sprintf("%s\nout <- misclass(tab, type = %s, bias_parms = c(%s, %s, %s, %s))", bias_tab(p), q(p$what), p$se1, p$se0, p$sp1, p$sp0)
    e <- tryCatch(run_code(code), error = function(err) if (grepl("negative cell", conditionMessage(err))) fail("With this sensitivity and specificity a corrected count would be negative, so they do not fit these data. Check the counts and the four values.") else stop(err))
    cd <- as.data.frame(round(e$out$corr_data, 1)); names(cd) <- c("exposed", "unexposed"); cd <- cbind(` ` = c("cases", "non-cases"), cd)
    res(txt(if (p$what == "exposure") "For exposure misclassification the two groups are cases (first) and non-cases (second)." else "For outcome misclassification the two groups are the exposed (first) and the unexposed (second)."),
        bias_out(e$out$obs_measures, "Observed"), tbl(cd, "Table corrected for misclassification"), bias_out(e$out$adj_measures, "Corrected"), code = code,
        review = list(zero_cell(p), if (p$se1 == p$se0 && p$sp1 == p$sp0) finding("info", "Non-differential misclassification", "With equal accuracy in both groups and a two-level variable, the observed association is usually biased towards no effect.")
                      else finding("warn", "Differential misclassification", "Accuracy differs between the groups, so the bias can go in either direction.")))
  })

register("bias.selection", "Bias", "Selection bias", group = "Quantitative bias analysis", pkgs = "episensr", data = FALSE,
  desc = "Corrects an association for unequal chances of being in the study, given the selection probability in each of the four exposure by outcome groups.",
  validated = "episensr::selection (Haine), implementing Lash, Fox and Fink.",
  params = c(bias_counts, list(p_num("s_a", "Selection probability, exposed cases", 0.9, min = 0.0001, max = 1), p_num("s_b", "Selection probability, unexposed cases", 0.9, min = 0.0001, max = 1),
                               p_num("s_c", "Selection probability, exposed non-cases", 0.7, min = 0.0001, max = 1), p_num("s_d", "Selection probability, unexposed non-cases", 0.7, min = 0.0001, max = 1))),
  fn = function(p, df) {
    code <- sprintf("%s\nout <- selection(tab, bias_parms = c(%s, %s, %s, %s))", bias_tab(p), p$s_a, p$s_b, p$s_c, p$s_d)
    e <- run_code(code)
    res(bias_out(e$out$obs_measures, "Observed"), bias_out(e$out$adj_measures, "Corrected for selection"),
        tbl(data.frame(quantity = "Selection bias odds ratio", value = e$out$selbias_or), "Size of the bias", "Equal to 1 when selection does not depend jointly on exposure and outcome."), code = code, review = list(zero_cell(p)))
  })

register("bias.probabilistic", "Bias", "Probabilistic bias analysis (misclassification)", group = "Quantitative bias analysis", pkgs = "episensr", data = FALSE, stochastic = TRUE,
  desc = "Instead of single values for sensitivity and specificity, give ranges. The table is corrected many times with values drawn from the ranges, giving an interval that includes both systematic and random error.",
  validated = "episensr::probsens (Haine), implementing Lash, Fox and Fink.",
  assumptions = "Non-differential misclassification, with sensitivity and specificity drawn uniformly from the ranges given.",
  params = c(bias_counts, list(p_choice("what", "Misclassified", c("exposure", "outcome")), p_num("se_lo", "Sensitivity, lowest plausible", 0.75, min = 0, max = 1), p_num("se_hi", "Sensitivity, highest plausible", 0.95, min = 0, max = 1),
                               p_num("sp_lo", "Specificity, lowest plausible", 0.90, min = 0, max = 1), p_num("sp_hi", "Specificity, highest plausible", 1, min = 0, max = 1), p_num("reps", "Draws", 5000, min = 500, max = 100000))),
  fn = function(p, df) {
    if (p$se_lo > p$se_hi || p$sp_lo > p$sp_hi) fail("Each lowest value must not exceed its highest value.")
    from <- function(lo, hi) if (lo == hi) sprintf("list(\"constant\", %s)", lo) else sprintf("list(\"uniform\", c(%s, %s))", lo, hi)
    code <- sprintf("%s\nout <- probsens(tab, type = %s, reps = %d, seca = %s, spca = %s)", bias_tab(p), q(p$what), as.integer(p$reps), from(p$se_lo, p$se_hi), from(p$sp_lo, p$sp_hi))
    none <- function() fail("No draw gave a possible table: with any sensitivity and specificity in these ranges, a corrected count would be negative. The ranges do not fit these data.")
    e <- tryCatch(run_code(code), error = function(err) if (inherits(err, "epi_fail")) stop(err) else none()); kept <- NROW(e$out$sim_df); if (!kept || all(is.na(e$out$adj_measures[, 1]))) none()
    lost <- 1 - kept / e$out$reps; a <- as.matrix(e$out$adj_measures)
    d <- data.frame(measure = trimws(sub(":$", "", rownames(a))), median = a[, 1], `2.5th percentile` = a[, 2], `97.5th percentile` = a[, 3], check.names = FALSE)
    res(bias_out(e$out$obs_measures, "Observed"), tbl(d, "Corrected, over all draws", sprintf("From %d of %d draws. Systematic error: uncertainty in the bias parameters only. Total error: that plus sampling variation.", kept, as.integer(e$out$reps))), code = code,
        review = list(zero_cell(p), finding(if (lost > 0.1) "warn" else "info", "Draws that gave impossible tables are dropped", sprintf("%d of %d draws (%.1f%%) were discarded, because their sensitivity and specificity would need negative cell counts. %s", as.integer(e$out$reps) - kept, as.integer(e$out$reps), 100 * lost, if (lost > 0.1) "That is many: part of the ranges does not fit these data, and the result describes only the part that does." else "If many are, the ranges do not fit these data."))))
  })

# ---------- regression discontinuity ----------
register("causal.rd", "Causal", "Regression discontinuity", group = "Quasi-experimental designs", pkgs = c("rdrobust", "rddensity"),
  desc = "Estimates the effect of a treatment given to everyone on one side of a cut-off in a continuous score, by comparing people just either side of it.",
  validated = "rdrobust (Calonico, Cattaneo, Farrell, Titiunik): local linear estimate, robust bias-corrected interval, data-driven bandwidth. rddensity for the manipulation test.",
  assumptions = "People cannot precisely manipulate their score around the cut-off, and nothing else changes at the cut-off. The effect applies to people near the cut-off only.",
  params = list(p_var("outcome", "Outcome", kind = "numeric"), p_var("score", "Running variable (score)", kind = "numeric"), p_num("cutoff", "Cut-off", 0), p_var("fuzzy", "Treatment actually received (optional, for a fuzzy design)", required = FALSE), p_level("fuzzy_level", "Category that means treated", of = "fuzzy")),
  fn = function(p, df) {
    vars <- c(p$outcome, p$score, p$fuzzy); cc <- cc_note(df, vars)
    tr <- if (has(p$fuzzy)) { v <- df[[p$fuzzy]]; if (is.numeric(v) && !has(p$fuzzy_level) && !setequal(unique(stats::na.omit(v)), 1:2)) NULL else pick_level(v, p$fuzzy_level) }
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nfit <- rdrobust(y = d$%s, x = d$%s, c = %s%s)\ndens <- rddensity(X = d$%s, c = %s)", qv(vars), bt(p$outcome), bt(p$score), p$cutoff,
                    if (length(tr)) sprintf(", fuzzy = as.numeric(as.character(d$%s) == %s)", bt(p$fuzzy), q(tr)) else if (has(p$fuzzy)) sprintf(", fuzzy = d$%s", bt(p$fuzzy)) else "", bt(p$score), p$cutoff)
    e <- run_code(code, df); f <- e$fit; d <- e$d
    est <- data.frame(estimate = c("Conventional", "Bias-corrected", "Robust"), effect = f$coef[, 1], SE = f$se[, 1], lower = f$ci[, 1], upper = f$ci[, 2], p = f$pv[, 1])
    info <- data.frame(statistic = c("Bandwidth, left and right of the cut-off", "Observations used, left", "Observations used, right", "Manipulation test p (density of the score at the cut-off)"),
                       value = c(sprintf("%.3f, %.3f", f$bws[1, 1], f$bws[1, 2]), f$N_h[1], f$N_h[2], fmt_p(e$dens$test$p_jk)))
    x <- d[[p$score]]; y <- d[[p$outcome]]; keep <- abs(x - p$cutoff) <= 3 * max(f$bws[1, ])
    pd <- data.frame(x = x[keep], y = y[keep], side = ifelse(x[keep] >= p$cutoff, "at or above", "below"))
    pd$bin <- ave(pd$x, pd$side, FUN = function(v) cut(v, 20, labels = FALSE)); bn <- stats::aggregate(cbind(x, y) ~ bin + side, pd, mean)
    rev <- list(missing_finding(cc), if (!is.na(e$dens$test$p_jk) && e$dens$test$p_jk < 0.05) finding("warn", "Possible manipulation of the score", "The number of people changes abruptly at the cut-off. If people could push themselves over it, those on each side are no longer comparable."),
                finding("info", "Local effect", "The estimate describes people with scores near the cut-off. It need not apply further away."))
    res(txt(paste(c(if (length(tr)) sprintf("Treated: %s = %s.", p$fuzzy, tr), cc$note), collapse = " ")), tbl(est, "Effect at the cut-off", "Report the robust interval. The conventional interval ignores the bias of the local fit."), tbl(info, "Bandwidth and checks"),
        plt(ggplot2::ggplot(bn, ggplot2::aes(x, y, colour = side)) + ggplot2::geom_point() + ggplot2::geom_smooth(data = pd, method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.8) + ggplot2::geom_vline(xintercept = p$cutoff, linetype = 2) +
              ggplot2::scale_colour_manual(values = PAL[1:2]) + ggplot2::labs(x = p$score, y = p$outcome, colour = "Side of the cut-off") + theme_epi(), "Binned means either side of the cut-off"), code = code, review = rev)
  })

# ---------- surveillance ----------
register("surveil.rt", "Surveillance", "Time-varying reproduction number", group = "Transmission", pkgs = "EpiEstim",
  desc = "Estimates the average number of people each case infects, over sliding weekly windows, from daily case counts and the serial interval.",
  validated = "EpiEstim::estimate_R (Cori, Ferguson, Fraser, Cauchemez 2013), parametric serial interval.",
  assumptions = "Counts are by date of symptom onset and complete; the serial interval is known; reporting does not change over the period. Recent days are under-counted when reports arrive late.",
  params = list(p_var("count", "New cases per day", kind = "numeric"), p_var("date", "Date (optional; rows are taken in order if empty)", required = FALSE), p_num("mean_si", "Mean serial interval (days)", 2.6, min = 0.1), p_num("sd_si", "Standard deviation of the serial interval (days)", 1.5, min = 0.1)),
  fn = function(p, df) {
    blank <- sum(is.na(df[[p$count]])); if (blank) fail(sprintf("%d %s no count in %s. A missing count is not zero cases: enter the real count, and 0 only for a day that had no cases.", blank, if (blank == 1) "row has" else "rows have", p$count))
    if (has(p$date) && (k <- sum(is.na(df[[p$date]])))) fail(sprintf("%d %s no date in %s, so its cases cannot be put on a day. Fill in the dates, or remove those rows in Data if the cases do not belong here.", k, if (k == 1) "row has" else "rows have", p$date))
    code <- sprintf("%s\nfit <- estimate_R(incid = d$%s, method = \"parametric_si\", config = make_config(list(mean_si = %s, std_si = %s)))\nR <- fit$R", if (has(p$date)) sprintf("# one row per day: counts on the same date are added, days without a row count as zero\nd <- aggregate(list(.n = df$%s), list(.day = as.Date(df$%s)), sum)\nd <- merge(data.frame(.day = seq(min(d$.day), max(d$.day), by = \"day\")), d, all.x = TRUE)\nd$.n[is.na(d$.n)] <- 0", bt(p$count), bt(p$date)) else "d <- df", if (has(p$date)) ".n" else bt(p$count), p$mean_si, p$sd_si)
    e <- run_code(code, df); R <- e$R
    o <- data.frame(day = R$t_end, R = R$`Median(R)`, lower = R$`Quantile.0.025(R)`, upper = R$`Quantile.0.975(R)`)
    if (has(p$date)) { o$date <- e$d$.day[o$day]; gaps <- nrow(e$d) - length(unique(stats::na.omit(as.Date(df[[p$date]])))) } else { o$date <- o$day; gaps <- 0 }
    last <- o[nrow(o), ]
    res(tbl(data.frame(quantity = c("Most recent window, median R", "95% credible interval", "Windows with the whole interval above 1"), value = c(fmt_n(last$R), sprintf("%s to %s", fmt_n(last$lower), fmt_n(last$upper)), sum(o$lower > 1))), "Summary"),
        plt(ggplot2::ggplot(o, ggplot2::aes(date, R)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = PAL[1], alpha = 0.2) + ggplot2::geom_line(colour = PAL[1], linewidth = 0.8) + ggplot2::geom_hline(yintercept = 1, linetype = 2) +
              ggplot2::labs(x = if (has(p$date)) "Last day of the 7-day window" else "Day (end of the 7-day window)", y = "Reproduction number") + theme_epi(), "Reproduction number over time", w = 8),
        tbl({ z <- utils::tail(o, 14); if (has(p$date)) { z$day <- as.character(z$date) }; z$date <- NULL; names(z)[1] <- if (has(p$date)) "last day of window" else "day"; z }, "Last 14 windows"), code = code,
        review = list(if (gaps > 0) finding("warn", "Days without a row", sprintf("%d %s no row in the data and %s counted as zero cases. If those days were not reported at all, the estimates around them are wrong.", gaps, if (gaps == 1) "day has" else "days have", if (gaps == 1) "was" else "were")),
                      if (any(R$`Std(R)` / R$`Mean(R)` > 0.3, na.rm = TRUE)) finding("warn", "Imprecise windows", "Some windows hold too few cases for a stable estimate (coefficient of variation above 0.3). Read those with care."),
                      finding("info", "Reporting delay", "The last few days usually look lower than they are because reports are still arriving. Do not read a recent fall as real until the counts are complete.")))
  })

register("surveil.ewma", "Surveillance", "EWMA control chart", group = "Outbreak detection", pkgs = "qcc",
  desc = "Exponentially weighted moving average chart: smooths the series and flags periods where the smoothed value leaves its control limits. Sensitive to small sustained shifts.",
  validated = "qcc::ewma (Scrucca).",
  assumptions = "The baseline periods represent the process when in control, and counts are roughly independent between periods. Strong seasonality should be removed first.",
  params = list(p_var("count", "Count or rate per period", kind = "numeric"), p_var("date", "Period (optional, for ordering)", required = FALSE), p_num("baseline", "Number of first periods used as baseline", 24, min = 5),
                p_num("lambda", "Smoothing weight (0 to 1)", 0.2, min = 0.01, max = 1), p_num("nsigmas", "Width of control limits (sigmas)", 3, min = 1, max = 6)),
  fn = function(p, df) {
    blank <- sum(is.na(df[[p$count]])); if (blank) fail(sprintf("%d %s no value in %s. The chart needs a value for every period: enter it, and 0 only if there were none.", blank, if (blank == 1) "row has" else "rows have", p$count))
    if (nrow(df) < 6) fail("This chart needs at least 6 periods: 5 for the baseline and 1 to watch. The data have ", nrow(df), ".")
    if (has(p$date)) { v <- df[[p$date]]; need_date(v, p$date); if (anyNA(v)) fail(p$date, " is missing in some rows, so they cannot be put in order. Fill it in or remove those rows in Data.")
      if (!sorts_well(v)) fail(p$date, " is text that does not sort by time, because it is put in the order of the alphabet. Turn it into a date or a number in Data, or leave the field empty if the rows are in order already.") }
    nb <- as.integer(min(p$baseline, nrow(df) - 1))
    code <- sprintf("d <- df%s\nx <- d$%s\nbase <- x[1:%d]\nch <- ewma(base, lambda = %s, nsigmas = %s, newdata = x[-(1:%d)], plot = FALSE)", if (has(p$date)) sprintf("[order(df$%s), ]", bt(p$date)) else "", bt(p$count), nb, p$lambda, p$nsigmas, nb)
    e <- run_code(code, df); ch <- e$ch
    o <- data.frame(period = seq_along(ch$y), ewma = as.numeric(ch$y), lower = ch$limits[, 1], upper = ch$limits[, 2], observed = c(ch$statistics, ch$newstats)); o$signal <- o$ewma > o$upper | o$ewma < o$lower; o$side <- ifelse(o$ewma > o$upper, "above", "below")
    if (has(p$date)) o$date <- as.character(e$d[[p$date]])
    sig <- o[o$signal & o$period > nb, ]
    res(txt(sprintf("%d of the %d monitored periods %s outside the control limits.%s", nrow(sig), nrow(o) - nb, if (nrow(sig) == 1) "is" else "are", if (nb < p$baseline) sprintf(" The baseline is the first %d periods, not %s, because the series is short.", nb, fmt_n(p$baseline)) else "")),
        plt(ggplot2::ggplot(o, ggplot2::aes(period)) + ggplot2::geom_point(ggplot2::aes(y = observed), colour = "#9aa3ad", size = 1) + ggplot2::geom_line(ggplot2::aes(y = ewma), colour = PAL[1], linewidth = 0.8) +
              ggplot2::geom_line(ggplot2::aes(y = upper), linetype = 2) + ggplot2::geom_line(ggplot2::aes(y = lower), linetype = 2) + ggplot2::geom_point(data = sig, ggplot2::aes(y = ewma), colour = PAL[2], shape = 17, size = 2.5) +
              ggplot2::geom_vline(xintercept = nb + 0.5, colour = "#9aa3ad") + ggplot2::labs(x = "Period", y = "Value") + theme_epi(), "Smoothed series (line), observations (grey), control limits (dashed), signals (triangles)", w = 8),
        if (nrow(sig)) tbl(sig[, intersect(c("date", "period", "observed", "ewma", "lower", "upper", "side"), names(sig))], "Signals", "Side says whether the smoothed value lies above the upper limit or below the lower one."), code = code)
  })

# ---------- environmental epidemiology ----------
# A lag in days needs one row for each day. Returns how many days between the first and the last have no row.
daily <- function(df, date) {
  v <- tryCatch(as.Date(as.character(df[[date]])), error = function(e) fail(date, " could not be read as dates. Set it as a date in Data first.")); v <- v[!is.na(v)]; if (!length(v)) fail(date, " holds no dates.")
  if (anyDuplicated(v)) fail(sprintf("%s has more than one row for the same day, for example %s. This method needs one row a day: add up the counts for each day, or keep one place or group with a filter in Data.", date, format(v[duplicated(v)][1])))
  as.integer(diff(range(v))) + 1L - length(v)
}
no_history <- function(cc, used) if (used < cc$used) sprintf(" %d of these days could not be analysed, because the exposure on the earlier days is not known.", cc$used - used) else ""
days_missing <- function(gaps, what) if (gaps > 0) finding("warn", "Days without a row", sprintf("%d %s between the first and the last date %s no row. %s", gaps, if (gaps == 1) "day" else "days", if (gaps == 1) "has" else "have", what))
register("ts.dlnm", "Forecast", "Distributed lag non-linear model", group = "Environmental epidemiology", pkgs = c("dlnm", "splines"),
  desc = "Relates daily counts of a health outcome to an exposure such as temperature or air pollution, allowing the effect to be curved and to be spread over the following days.",
  validated = "dlnm (Gasparrini 2011): crossbasis and crosspred, fitted with quasi-Poisson regression.",
  assumptions = "Seasonal and long-term trends are removed by the spline of time; no unmeasured factor varies day to day with both the exposure and the outcome.",
  params = list(p_var("count", "Daily count of the outcome", kind = "numeric"), p_var("exposure", "Exposure (for example temperature)", kind = "numeric"), p_var("date", "Date"),
                p_num("maxlag", "Longest lag (days)", 21, min = 1, max = 60), p_num("dfyear", "Flexibility of the time trend (degrees of freedom per year)", 7, min = 1, max = 14),
                p_var("adj", "Other daily variables to adjust for", multiple = TRUE, required = FALSE), p_num("ref", "Reference exposure value (empty = value with the lowest risk)", required = FALSE)),
  fn = function(p, df) {
    vars <- c(p$count, p$exposure, p$date, unlist(p$adj)); cc <- cc_note(df, vars); gaps <- daily(df, p$date); lag <- as.integer(p$maxlag)
    code <- sprintf("d <- df[!is.na(df$%s), ]; d$.date <- as.Date(as.character(d$%s))\n# one row for every day, empty where the data have none, so that a lag counts days and not rows\nd <- merge(data.frame(.date = seq(min(d$.date), max(d$.date), by = \"day\")), d, by = \".date\", all.x = TRUE)\nd$.time <- as.numeric(d$.date - min(d$.date))\n.years <- max(1, round(diff(range(d$.time)) / 365.25))\n.cb <- crossbasis(d$%s, lag = %d, argvar = list(fun = \"ns\", df = 4), arglag = %s)\nfit <- glm(%s ~ .cb + ns(.time, %s * .years) + factor(weekdays(.date))%s, family = quasipoisson(), data = d)\nfirst <- crosspred(.cb, fit, cumul = TRUE)\ncentre <- %s\npred <- crosspred(.cb, fit, cen = centre, cumul = TRUE)",
                    bt(p$date), bt(p$date), bt(p$exposure), lag, if (lag < 4) "list(fun = \"integer\")" else sprintf("list(fun = \"ns\", knots = logknots(%d, 3))", lag), bt(p$count), p$dfyear, if (length(p$adj)) paste0(" + ", rhs(p$adj)) else "",
                    if (has(p$ref)) p$ref else "{ inner <- first$predvar >= quantile(d$%s, 0.01, na.rm = TRUE) & first$predvar <= quantile(d$%s, 0.99, na.rm = TRUE); first$predvar[inner][which.min(first$allfit[inner])] }" |> sprintf(bt(p$exposure), bt(p$exposure)))
    e <- run_code(code, df); pr <- e$pred
    o <- data.frame(exposure = pr$predvar, RR = pr$allRRfit, lower = pr$allRRlow, upper = pr$allRRhigh)
    qs <- stats::quantile(e$d[[p$exposure]], c(0.01, 0.10, 0.90, 0.99), na.rm = TRUE); at <- vapply(qs, function(v) which.min(abs(o$exposure - v)), 1L)
    t <- data.frame(`exposure at` = c("1st percentile", "10th percentile", "90th percentile", "99th percentile"), value = o$exposure[at], `cumulative RR` = o$RR[at], lower = o$lower[at], upper = o$upper[at], check.names = FALSE)
    disp <- summary(e$fit)$dispersion
    res(txt(c(paste0(cc$note, no_history(cc, stats::nobs(e$fit))), sprintf("Risk is compared with an exposure of %s, cumulated over lags 0 to %d days.", fmt_n(e$centre, 1), as.integer(p$maxlag)))), tbl(t, "Cumulative relative risk at selected exposure values"),
        plt(ggplot2::ggplot(o, ggplot2::aes(exposure, RR)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = PAL[1], alpha = 0.2) + ggplot2::geom_line(colour = PAL[1], linewidth = 0.8) + ggplot2::geom_hline(yintercept = 1, linetype = 2) +
              ggplot2::labs(x = p$exposure, y = "Cumulative relative risk") + theme_epi(), "Overall exposure-response curve"),
        tbl(data.frame(statistic = c("Days analysed", "Dispersion (1 = Poisson)"), value = c(stats::nobs(e$fit), disp)), "Model"), code = code,
        review = list(missing_finding(cc), days_missing(gaps, "The days up to the longest lag after each of them are left out too, because their earlier exposure is not known."), finding("info", "Choices that matter", "The curve can change with the longest lag, the flexibility of the time trend and the knots. Re-run with other values and report whether the conclusion holds.")))
  })

register("env.casecrossover", "Forecast", "Case-crossover (time-stratified and others)", group = "Environmental epidemiology", pkgs = c("gnm", "survival"),
  desc = "Compares exposure on days with events to exposure on the other same weekdays in the same month. Each person or place is its own control, so anything constant within a month cancels out.",
  validated = "Conditional Poisson regression on time strata with gnm (Armstrong, Gasparrini, Tobias 2014), which gives the same estimate as conditional logistic regression on the expanded data.",
  assumptions = "Within a month and weekday, days differ only by chance apart from the exposure and the variables adjusted for. Exposure is not affected by earlier events.",
  params = list(p_var("count", "Daily count of events", kind = "numeric"), p_var("exposure", "Exposure", kind = "numeric"), p_var("date", "Date"), p_num("lag", "Lag of exposure (days)", 0, min = 0, max = 30),
                p_num("per", "Report the effect per ... units of exposure", 10, min = 0.0001), p_var("adj", "Other daily variables to adjust for", multiple = TRUE, required = FALSE), p_choice("scheme", "Compare the day with", c("same weekday, same month (time-stratified)", "one to four weeks before", "one week before and after", "one and two weeks before and after"), help = "The first is preferred. The others show how much the choice matters.")),
  fn = function(p, df) {
    vars <- c(p$count, p$exposure, p$date, unlist(p$adj)); cc <- cc_note(df, vars); gone <- days_missing(daily(df, p$date), "Days whose exposure or comparison days fall on them are left out."); sch <- p$scheme %||% "same weekday, same month (time-stratified)"
    if (!startsWith(sch, "same")) {
      back <- if (startsWith(sch, "one to four")) "c(-7, -14, -21, -28)" else if (startsWith(sch, "one week")) "c(-7, 7)" else "c(-14, -7, 7, 14)"
      code <- fill(r"---(
d <- df[!is.na(df${{d}}), ]; d$.date <- as.Date(as.character(d${{d}})); d$.x <- d${{x}}[match(d$.date - {{lag}}, d$.date)]; d$.n <- d${{n}}
day <- which(d$.n > 0); away <- c(0, {{back}})                                          # the day itself, then the days it is compared with
long <- do.call(rbind, lapply(away, function(k) { i <- match(d$.date[day] + k, d$.date); data.frame(.set = day, .case = as.integer(k == 0), .n = d$.n[day], d[i, c(".x"{{adj}}), drop = FALSE], check.names = FALSE) })); long <- long[complete.cases(long), ]
long <- long[long$.set %in% long$.set[long$.case == 1], ]
fit <- clogit(.case ~ .x{{rhs}} + strata(.set), data = long, weights = .n, method = "breslow"); b <- coef(fit)[".x"]; se <- sqrt(vcov(fit)[".x", ".x"])
)---", d = bt(p$date), x = bt(p$exposure), n = bt(p$count), lag = as.integer(p$lag), back = back, adj = if (length(p$adj)) paste0(", ", paste(q(unlist(p$adj)), collapse = ", ")) else "", rhs = if (length(p$adj)) paste0(" + ", rhs(p$adj)) else "")
      e <- run_code(code, df); b <- unname(e$b) * p$per; se <- unname(e$se) * p$per; case <- e$long[e$long$.case == 1, ]; ref <- e$long[e$long$.case == 0, ]
      return(res(txt(cc$note), tbl(data.frame(effect = sprintf("Odds ratio per %s units of %s, lag %d", fmt_n(p$per), p$exposure, as.integer(p$lag)), estimate = exp(b), lower = exp(b - 1.96 * se), upper = exp(b + 1.96 * se), p = 2 * stats::pnorm(-abs(b / se))), "Effect", "Conditional logistic regression, one set for each day with events."), tbl(data.frame(statistic = c("Days with events", "Comparison days", "Mean exposure on days with events", "Mean exposure on comparison days"), value = c(nrow(case), nrow(ref), stats::weighted.mean(case$.x, case$.n), stats::weighted.mean(ref$.x, ref$.n))), "Design"), code = code,
        review = list(missing_finding(cc), gone, if (startsWith(sch, "one to four")) finding("warn", "A trend in exposure biases this", "Comparison days all lie before the event. If exposure rises or falls over the months, or with the season, the result is off."), finding("warn", "Overlap bias", "The comparison days depend on the day of the event, and conditional logistic regression is then slightly biased. The time-stratified choice avoids this, so use it for the main result.")))) }
    code <- sprintf("d <- df[!is.na(df$%s), ]; d$.date <- as.Date(as.character(d$%s))\nd$.x <- d$%s[match(d$.date - %d, d$.date)]   # the exposure that many days before, found by its date\nd$.stratum <- factor(paste(format(d$.date, \"%%Y-%%m\"), weekdays(d$.date)))\nd <- droplevels(d[complete.cases(d[, c(%s, \".x\")]), ])\nfit <- gnm(%s ~ .x%s, family = quasipoisson(), eliminate = .stratum, data = d)\nb <- coef(fit)[\".x\"]; se <- sqrt(diag(vcov(fit)))[\".x\"]",
                    bt(p$date), bt(p$date), bt(p$exposure), as.integer(p$lag), paste(q(c(p$count, unlist(p$adj))), collapse = ", "), bt(p$count), if (length(p$adj)) paste0(" + ", rhs(p$adj)) else "")
    e <- run_code(code, df); b <- unname(e$b) * p$per; se <- unname(e$se) * p$per
    res(txt(paste0(cc$note, no_history(cc, nrow(e$d)))), tbl(data.frame(effect = sprintf("Rate ratio per %s units of %s, lag %d", fmt_n(p$per), p$exposure, as.integer(p$lag)), estimate = exp(b), lower = exp(b - 1.96 * se), upper = exp(b + 1.96 * se), p = 2 * stats::pnorm(-abs(b / se))), "Effect"),
        tbl(data.frame(statistic = c("Days analysed", "Strata (month by weekday)"), value = c(nrow(e$d), nlevels(droplevels(e$d$.stratum)))), "Design"), code = code, review = list(missing_finding(cc), gone))
  })

# ---------- health equity ----------
register("equity.ci", "Burden", "Concentration index and inequality gradient", group = "Health equity", pkgs = "rineq",
  desc = "Measures how unequally a health outcome is spread across a socioeconomic ranking: the concentration index, and the slope and relative index of inequality.",
  validated = "Concentration index: rineq::ci (Schlotheuber and others; O'Donnell et al. 2008). Slope and relative index of inequality: regression of the outcome on the fractional rank.",
  assumptions = "The ranking variable orders people from worst off to best off. The slope index assumes the outcome changes linearly across the ranking.",
  params = list(p_var("outcome", "Health outcome", kind = "numeric"), p_var("rank", "Socioeconomic position (higher = better off)", kind = "numeric"), p_var("weights", "Sampling weights (optional)", kind = "numeric", required = FALSE),
                p_choice("type", "Index", c("CI", "CIg", "CIc", "CIw"), help = "CI standard; CIg generalised; CIc Erreygers' corrected (bounded outcomes); CIw Wagstaff's"),
                only_if(p_num("lowest", "Lowest value the outcome can take", 0, required = FALSE, help = "The corrected indices need the ends of the scale: 0 and 1 for a yes/no outcome or a proportion, 0 and 100 for a score from 0 to 100."), "type", "CIc", "CIw"), only_if(p_num("highest", "Highest value the outcome can take", 1, required = FALSE), "type", "CIc", "CIw")),
  fn = function(p, df) {
    vars <- c(p$outcome, p$rank, p$weights); cc <- cc_note(df, vars)
    fixed <- p$type %in% c("CIc", "CIw"); lo <- p$lowest %||% 0; hi <- p$highest %||% 1; y <- df[[p$outcome]][stats::complete.cases(df[, vars])]
    if (fixed && lo >= hi) fail("The highest value the outcome can take must be above the lowest.")
    if (fixed && any(y < lo | y > hi)) fail(sprintf("%s runs from %s to %s in these data, outside the ends of the scale you gave (%s and %s). Enter the lowest and highest value it can take, or choose the standard index (CI).", p$outcome, fmt_n(min(y)), fmt_n(max(y)), fmt_n(lo), fmt_n(hi)))
    if (has(p$weights) && any(df[[p$weights]] < 0, na.rm = TRUE)) fail("Sampling weights cannot be negative.")
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nw <- %s\n# fractional rank: share of the weighted population worse off, taken at the midpoint; people with equal rank share one value\nmid <- function(x, wt) { tot <- tapply(wt, x, sum); unname(((cumsum(tot) - tot / 2) / sum(wt))[as.character(x)]) }\n%s\nridit <- as.numeric(mid(d$%s, w))\nsii_fit <- lm(d$%s ~ ridit, weights = w)\nsii <- coef(sii_fit)[2]; sii_ci <- confint(sii_fit)[2, ]\nends <- coef(sii_fit)[1] + c(0, sii)   # fitted outcome of the worst off and the best off\nrii <- if (all(ends > 0)) ends[2] / ends[1] else NA",
                    qv(vars), if (has(p$weights)) sprintf("d$%s", bt(p$weights)) else "rep(1, nrow(d))",
                    if (fixed) sprintf("h <- (d$%s - %s) / (%s - %s)   # the outcome as a share of its scale\nidx <- ci(ineqvar = d$%s, outcome = h, weights = w, type = \"CI\", rank_function = mid)\nk <- %s\nindex <- k * idx$concentration_index; index_ci <- k * confint(idx)", bt(p$outcome), lo, hi, lo, bt(p$rank), if (p$type == "CIc") "4 * weighted.mean(h, w)       # Erreygers" else "1 / (1 - weighted.mean(h, w))   # Wagstaff")
                    else sprintf("idx <- ci(ineqvar = d$%s, outcome = d$%s, weights = w, type = %s, rank_function = mid)\nindex <- idx$concentration_index; index_ci <- confint(idx)", bt(p$rank), bt(p$outcome), q(p$type)), bt(p$rank), bt(p$outcome))
    e <- run_code(code, df); ci95 <- e$index_ci
    t <- data.frame(measure = c(sprintf("Concentration index (%s)", p$type), "Slope index of inequality (best off minus worst off)", "Relative index of inequality (best off / worst off)"),
                    estimate = c(e$index, unname(e$sii), unname(e$rii)), lower = c(ci95[1], e$sii_ci[1], NA), upper = c(ci95[2], e$sii_ci[2], NA))
    # People who share a rank are one step of the curve, so the order of the rows does not matter.
    lw <- tapply(e$w, e$d[[p$rank]], sum); ly <- tapply(e$w * e$d[[p$outcome]], e$d[[p$rank]], sum); cv <- data.frame(pop = c(0, cumsum(lw) / sum(lw)), share = c(0, cumsum(ly) / sum(ly)))
    res(txt(cc$note), tbl(t, "Inequality measures", trimws(paste("A negative concentration index means the outcome is concentrated among the worse off.", if (fixed) sprintf("The outcome is taken to run from %s to %s.", fmt_n(lo), fmt_n(hi)) else "", if (is.na(e$rii)) "The relative index is left empty: the fitted line falls to 0 or below at one end, so a ratio of the ends has no meaning." else ""))),
        plt(ggplot2::ggplot(cv, ggplot2::aes(pop, share)) + ggplot2::geom_abline(linetype = 2) + ggplot2::geom_line(colour = PAL[1], linewidth = 0.8) + ggplot2::labs(x = "Cumulative share of people, worst off first", y = "Cumulative share of the outcome") + theme_epi(), "Concentration curve"),
        code = code, review = list(missing_finding(cc), if (var_kind(df[[p$outcome]]) == "binary" && p$type == "CI") finding("warn", "Bounded outcome", "For a yes/no outcome the standard index depends on how common the outcome is. Erreygers' corrected index (CIc) is preferred.")))
  })

# ---------- evidence synthesis ----------
register("meta.dta", "Synthesis", "Meta-analysis of diagnostic accuracy", group = "Meta-analysis", pkgs = "mada",
  desc = "Pools sensitivity and specificity across studies with the bivariate random-effects model, which allows for the trade-off between the two, and draws the summary ROC curve.",
  validated = "mada::reitsma (Doebler), the bivariate model of Reitsma et al. (2005).",
  assumptions = "Studies used comparable reference standards. Differences in threshold between studies are absorbed by the correlation between sensitivity and specificity.",
  params = list(p_var("TP", "True positives", kind = "numeric"), p_var("FN", "False negatives", kind = "numeric"), p_var("FP", "False positives", kind = "numeric"), p_var("TN", "True negatives", kind = "numeric"), p_var("study", "Study label (optional)", required = FALSE)),
  fn = function(p, df) {
    code <- sprintf("d <- data.frame(TP = df$%s, FN = df$%s, FP = df$%s, TN = df$%s)\nfit <- reitsma(d)\ns <- summary(fit)", bt(p$TP), bt(p$FN), bt(p$FP), bt(p$TN))
    e <- run_code(code, df); co <- e$s$coefficients; d <- e$d
    t <- data.frame(measure = c("Sensitivity", "Specificity"), estimate = c(co["sensitivity", "Estimate"], 1 - co["false pos. rate", "Estimate"]),
                    lower = c(co["sensitivity", "95%ci.lb"], 1 - co["false pos. rate", "95%ci.ub"]), upper = c(co["sensitivity", "95%ci.ub"], 1 - co["false pos. rate", "95%ci.lb"]))
    sr <- as.data.frame(mada::sroc(e$fit)); names(sr) <- c("fpr", "sens"); pts <- data.frame(fpr = d$FP / (d$FP + d$TN), sens = d$TP / (d$TP + d$FN), n = rowSums(d))
    res(tbl(t, "Pooled accuracy (bivariate model)"), tbl(data.frame(statistic = c("Studies", "Area under the summary ROC curve"), value = c(nrow(d), e$s$AUC$AUC)), "Summary"),
        plt(ggplot2::ggplot(pts, ggplot2::aes(fpr, sens)) + ggplot2::geom_point(ggplot2::aes(size = n), colour = PAL[1], alpha = 0.6) + ggplot2::geom_line(data = sr, colour = PAL[2], linewidth = 0.8) + ggplot2::scale_size_area(max_size = 6, guide = "none") +
              ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) + ggplot2::labs(x = "1 - specificity", y = "Sensitivity") + theme_epi(), "Studies (circles sized by number of people) and the summary ROC curve", w = 5.5, h = 5.2), code = code,
        review = list(if (nrow(d) < 5) finding("warn", "Few studies", "With fewer than five studies the between-study variances and correlation are poorly estimated.")))
  })

register("meta.network", "Synthesis", "Network meta-analysis", group = "Meta-analysis", pkgs = "netmeta",
  desc = "Compares several treatments at once by combining direct comparisons from trials with indirect ones through common comparators. Each row is one comparison from one study.",
  validated = "netmeta (Rücker, Schwarzer and others): frequentist graph-theoretical method.",
  assumptions = "Transitivity: the trials of different comparisons are similar in everything that modifies the effect. Check consistency between direct and indirect evidence.",
  params = list(p_var("TE", "Effect estimate (log scale for ratios)", kind = "numeric"), p_var("seTE", "Standard error", kind = "numeric"), p_var("treat1", "Treatment 1"), p_var("treat2", "Treatment 2"), p_var("study", "Study"),
                p_choice("sm", "Effect measure", c("MD", "SMD", "OR", "RR", "HR")), p_text("ref", "Reference treatment (optional)"), p_choice("small", "Smaller values are", c("desirable", "undesirable"))),
  fn = function(p, df) {
    code <- sprintf("fit <- netmeta(TE = %s, seTE = %s, treat1 = %s, treat2 = %s, studlab = %s, data = df, sm = %s, common = FALSE, random = TRUE%s)\nrank <- netrank(fit, small.values = %s)",
                    bt(p$TE), bt(p$seTE), bt(p$treat1), bt(p$treat2), bt(p$study), q(p$sm), if (has(p$ref)) sprintf(", reference.group = %s", q(p$ref)) else "", q(p$small))
    e <- run_code(code, df); f <- e$fit; ref <- if (has(p$ref)) p$ref else f$trts[1]; ratio <- p$sm %in% c("OR", "RR", "HR"); tr <- if (ratio) exp else identity
    t <- data.frame(treatment = f$trts, estimate = tr(f$TE.random[, ref]), lower = tr(f$lower.random[, ref]), upper = tr(f$upper.random[, ref]), `P-score` = e$rank$ranking.random[f$trts], check.names = FALSE)
    t <- t[t$treatment != ref, ]; t <- t[order(-t$`P-score`), ]
    h <- data.frame(statistic = c("Studies", "Treatments", "Pairwise comparisons", "Tau squared", "I squared (%)", "Q for inconsistency between designs, p"),
                    value = c(f$k, f$n, f$m, fmt_n(f$tau2, 4), fmt_n(100 * f$I2, 1), fmt_p(f$pval.Q.inconsistency)))
    res(tbl(t, sprintf("Each treatment against %s, random effects (%s)", ref, p$sm), "P-score: the mean extent of certainty that a treatment is better than the others; 1 is best."), tbl(h, "Network"),
        plt(netmeta::netgraph(f, plastic = FALSE, col = "#9aa3ad", col.points = PAL[1], cex.points = 3, number.of.studies = TRUE), "Network of comparisons (numbers are studies)", w = 6, h = 5.5), code = code,
        review = list(if (!is.na(f$pval.Q.inconsistency) && f$pval.Q.inconsistency < 0.1) finding("warn", "Inconsistency", "Direct and indirect evidence disagree more than chance explains. Look for differences between the trials of different comparisons before trusting the pooled ranking."),
                      finding("info", "Rankings exaggerate", "Small differences in P-scores are rarely meaningful. Report the effect estimates and their intervals first.")))
  })

# ---------- cancer epidemiology ----------
register("cancer.apc", "Burden", "Age-period-cohort model", group = "Cancer epidemiology", pkgs = "Epi",
  desc = "Separates trends in rates into the effect of age, of calendar period and of birth cohort, from a table of cases and person-years by age and period.",
  validated = "Epi::apc.fit (Carstensen 2007).",
  assumptions = "Age, period and cohort are exactly linked (cohort = period - age), so their linear trends cannot be separated from data alone. The split shown rests on the chosen constraint: period effects average zero with zero slope.",
  params = list(p_var("age", "Age (midpoint of the age group)", kind = "numeric"), p_var("period", "Calendar period (midpoint)", kind = "numeric"), p_var("cases", "Cases", kind = "numeric"), p_var("py", "Person-years", kind = "numeric"), p_num("units", "Rates per", 100000, min = 1)),
  fn = function(p, df) {
    code <- sprintf("d <- df[complete.cases(df[, %s]), ]\nfit <- apc.fit(A = d$%s, P = d$%s, D = d$%s, Y = d$%s, parm = \"ACP\", model = \"ns\", scale = %s, print.AOV = FALSE)", qv(c(p$age, p$period, p$cases, p$py)), bt(p$age), bt(p$period), bt(p$cases), bt(p$py), p$units)
    e <- run_code(code, df); f <- e$fit
    mk <- function(m, what, x) data.frame(component = what, x = m[, 1], value = m[, 2], lower = m[, 3], upper = m[, 4])
    cv <- rbind(mk(f$Age, "Age: rate in the reference cohort", 1), mk(f$Per, "Period: rate ratio", 1), mk(f$Coh, "Cohort: rate ratio", 1))
    an <- as.data.frame(f$Anova); an <- stats::setNames(an[, 1:7], c("model", "AIC", "residual df", "residual deviance", "df", "deviance", "p"))
    res(tbl(an, "Sequence of models (analysis of deviance)", "Each row is compared with the one above. Down to age-period-cohort a term is added, and a small p value means that it improves the fit. After that a term is taken out, and a small p value means that it was needed."),
        plt(ggplot2::ggplot(cv, ggplot2::aes(x, value)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = PAL[1], alpha = 0.2) + ggplot2::geom_line(colour = PAL[1], linewidth = 0.8) + ggplot2::facet_wrap(~component, scales = "free") + ggplot2::scale_y_log10() +
              ggplot2::labs(x = NULL, y = NULL) + theme_epi(), "Age, period and cohort effects", w = 9, h = 4),
        tbl(data.frame(quantity = c("Drift (annual change in rates, %)", "Reference cohort"), value = c(fmt_n(100 * (f$Drift[nrow(f$Drift), 1] - 1), 2), fmt_n(f$Ref[2], 0))), "Summary"), code = code,
        review = list(finding("info", "Identification", "The overall trend (drift) is well defined. Whether it belongs to period or to cohort is a convention, not something the data can settle.")))
  })

# ---------- prediction ----------
register("pred.external", "Predict", "External validation of a prediction model", group = "Clinical prediction", pkgs = "rms",
  desc = "Tests predicted probabilities from an existing model in new data: discrimination, calibration slope and intercept, and a calibration curve.",
  validated = "rms::val.prob (Harrell).",
  assumptions = "The predicted probabilities were produced without using these data.",
  params = list(p_var("outcome", "Observed outcome (two categories)"), p_level("event", "Category that counts as the event", of = "outcome"), p_var("pred", "Predicted probability from the model", kind = "numeric")),
  fn = function(p, df) {
    ev <- pick_level(df[[p$outcome]], p$event); cc <- cc_note(df, c(p$outcome, p$pred))
    if (any(df[[p$pred]] < 0 | df[[p$pred]] > 1, na.rm = TRUE)) fail("Predicted probabilities must lie between 0 and 1.")
    code <- sprintf("d <- df[complete.cases(df[, %s]), ]\ny <- as.integer(as.character(d$%s) == %s)\nprob <- pmin(pmax(d$%s, 1e-6), 1 - 1e-6)\nv <- val.prob(prob, y, pl = FALSE)\nlarge <- unname(coef(glm(y ~ offset(qlogis(prob)), family = binomial)))   # calibration in the large: the slope is held at 1", qv(c(p$outcome, p$pred)), bt(p$outcome), q(ev), bt(p$pred))
    e <- run_code(code, df); v <- e$v
    t <- data.frame(statistic = c("Observations", "Events", "C statistic (area under the ROC curve)", "Mean predicted probability", "Observed proportion", "Calibration in the large (0 is ideal)", "Calibration slope (1 is ideal)", "Intercept fitted together with the slope (0 is ideal)", "Brier score", "Largest calibration error (Emax)"),
                    value = c(length(e$y), sum(e$y), v["C (ROC)"], mean(e$prob), mean(e$y), round(e$large, 4) + 0, v["Slope"], round(v["Intercept"], 6) + 0, v["Brier"], v["Emax"]))
    g <- cut(e$prob, unique(stats::quantile(e$prob, 0:10 / 10)), include.lowest = TRUE); cal <- data.frame(predicted = tapply(e$prob, g, mean), observed = tapply(e$y, g, mean))
    res(txt(sprintf("Event: %s = %s. %s", p$outcome, ev, cc$note)), tbl(t, "Performance in these data", "Calibration in the large says whether risk is too high (below 0) or too low (above 0) on average. The intercept fitted together with the slope says that only when the slope is 1."),
        plt(ggplot2::ggplot(cal, ggplot2::aes(predicted, observed)) + ggplot2::geom_abline(linetype = 2) + ggplot2::geom_point(colour = PAL[1], size = 2.5) + ggplot2::geom_line(colour = PAL[1]) + ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
              ggplot2::labs(x = "Predicted probability (tenths of the data)", y = "Observed proportion") + theme_epi(), "Calibration", w = 5.2, h = 5), code = code,
        review = list(missing_finding(cc), if (v["Slope"] < 0.8) finding("warn", "Predictions too extreme", "A calibration slope well below 1 means high predictions are too high and low ones too low, the usual sign of an overfitted model."),
                      if (abs(e$large) > 0.3) finding("warn", "Predictions off on average", sprintf("The model %s risk overall in this population: the mean prediction is %.3f and the observed proportion %.3f. Updating the intercept may be enough.", if (e$large < 0) "overestimates" else "underestimates", mean(e$prob), mean(e$y))),
                      if (sum(e$y) < 100 || sum(1 - e$y) < 100) finding("info", "Small validation sample", "Fewer than 100 events or non-events gives imprecise calibration estimates.")))
  })

# ---------- regression ----------
register("reg.nls", "Regress", "Nonlinear regression", group = "Nonlinear relationships", data = TRUE,
  desc = "Fits a curve you write as a formula, such as a dose-response or growth curve, by least squares. You supply starting values for its parameters.",
  validated = "stats::nls (Bates and Watts).",
  assumptions = "The curve has the right shape; errors have constant spread. Poor starting values can stop the fit from converging.",
  params = list(p_text("formula", "Model, written in R", "bwt ~ a + b * exp(-c * lwt)", required = TRUE, help = "Outcome on the left; parameters are the names that are not variables."), p_text("start", "Starting values", "a = 3000, b = -2000, c = 0.01", required = TRUE), p_bool("force", "Show estimates even if the fit did not converge", FALSE)),
  fn = function(p, df) {
    f <- tryCatch(stats::as.formula(p$formula), error = function(e) fail("The model is not a valid formula."))
    vars <- intersect(all.vars(f), names(df)); if (!length(vars)) fail("The formula uses no variable from the dataset.")
    st <- parse_kv(p$start); miss <- setdiff(setdiff(all.vars(f), names(df)), names(st)); if (length(miss)) fail("Give a starting value for: ", paste(miss, collapse = ", "))
    cc <- cc_note(df, vars)
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nfit <- nls(%s, data = d, start = list(%s), control = nls.control(maxiter = 200, warnOnly = TRUE))\ns <- summary(fit)", qv(vars), p$formula, paste(sprintf("%s = %s", names(st), unlist(st)), collapse = ", "))
    e <- run_code(code, df); fit <- e$fit; conv <- isTRUE(fit$convInfo$isConv)
    if (!conv && !isTRUE(p$force)) return(res(txt(c("The fit did not converge, so the estimates are withheld.", paste("Reason:", fit$convInfo$stopMessage), "Try other starting values, or a simpler curve.")), code = code,
                                               review = list(finding("issue", "Convergence", "The fitting algorithm stopped without finding a minimum. Estimates from such a fit are not reliable."))))
    co <- as.data.frame(e$s$coefficients); t <- data.frame(parameter = rownames(co), estimate = co[, 1], SE = co[, 2], lower = co[, 1] - stats::qt(.975, e$s$df[2]) * co[, 2], upper = co[, 1] + stats::qt(.975, e$s$df[2]) * co[, 2], p = co[, 4])
    pd <- data.frame(fitted = stats::fitted(fit), residual = stats::residuals(fit))
    res(txt(cc$note), tbl(t, "Estimates", "Intervals use the linear approximation; for strongly curved models they can mislead."),
        tbl(data.frame(statistic = c("Observations", "Residual standard error", "Iterations", "Converged"), value = c(nrow(e$d), fmt_n(e$s$sigma), fit$convInfo$finIter, if (conv) "yes" else "no")), "Fit"),
        plt(ggplot2::ggplot(pd, ggplot2::aes(fitted, residual)) + ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_point(colour = PAL[1], alpha = 0.6) + ggplot2::labs(x = "Fitted value", y = "Residual") + theme_epi(), "Residuals against fitted values"), code = code,
        review = list(missing_finding(cc), if (!conv) finding("issue", "Convergence", "The fit did not converge. The estimates are shown because you asked, but they are not reliable.")))
  })

# ---------- descriptive ----------
register("desc.sar", "Describe", "Secondary attack rate", group = "Outbreaks", pkgs = "binom",
  desc = "Share of the contacts of first cases who went on to become cases, overall and by group, from one row per household or contact group.",
  validated = "Exact (Clopper-Pearson) intervals from binom::binom.confint.",
  assumptions = "All later cases among contacts were infected by the first case and not from outside. Intervals treat contacts as independent; clustering within households makes them too narrow.",
  params = list(p_var("contacts", "Susceptible contacts (not counting the first case)", kind = "numeric"), p_var("cases", "Secondary cases among them", kind = "numeric"), p_var("group", "Compare groups (optional)", kind = "categorical", required = FALSE)),
  fn = function(p, df) {
    vars <- c(p$contacts, p$cases, p$group); if (any(unlist(df[c(p$contacts, p$cases)]) < 0, na.rm = TRUE)) fail("Contacts and secondary cases cannot be negative. Correct those rows in Data.")
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\ng <- %s\nsar <- do.call(rbind, lapply(split(d, g), function(x) binom.confint(sum(x$%s), sum(x$%s), methods = \"exact\")))\nall <- binom.confint(sum(d$%s), sum(d$%s), methods = \"exact\")",
                    qv(vars), if (has(p$group)) sprintf("d$%s", bt(p$group)) else "rep(\"All\", nrow(d))", bt(p$cases), bt(p$contacts), bt(p$cases), bt(p$contacts))
    e <- run_code(code, df); if (any(e$d[[p$cases]] > e$d[[p$contacts]])) fail("A row has more secondary cases than contacts.")
    mk <- function(x, lab) data.frame(group = lab, `secondary cases` = x$x, contacts = x$n, `secondary attack rate (%)` = 100 * x$mean, lower = 100 * x$lower, upper = 100 * x$upper, check.names = FALSE)
    t <- if (has(p$group)) rbind(mk(e$sar, rownames(e$sar)), mk(e$all, "All")) else mk(e$all, "All"); empty <- t$contacts == 0; t[empty, 4:6] <- NA
    res(tbl(t, "Secondary attack rate", if (any(empty)) "Empty where nobody was a contact, so there is no rate to estimate.", digits = 1), code = code, review = list(finding("info", "Clustering", "Contacts in the same household share exposure, so these intervals are narrower than they should be. For a formal comparison use a model with a household effect (GEE or mixed model in Regress).")))
  })

# ---------- genetic epidemiology ----------
register("gen.assoc", "Genetic", "Genetic association (single variant)", group = "Association", data = TRUE,
  desc = "Tests whether a genetic variant, coded as 0, 1 or 2 copies of an allele, is associated with a yes/no trait, with the additive, dominant and recessive models and the trend test.",
  validated = "stats::glm logistic regression and stats::prop.trend.test (Cochran-Armitage).",
  assumptions = "Unrelated people from one ancestral population. Population structure produces false associations unless adjusted for, for example with principal components.",
  params = list(p_var("trait", "Trait (two categories)"), p_level("event", "Category that counts as affected", of = "trait"), p_var("snp", "Genotype (0, 1 or 2 copies of the allele)", kind = "numeric"), p_var("covs", "Adjust for (for example ancestry components)", multiple = TRUE, required = FALSE)),
  fn = function(p, df) {
    ev <- pick_level(df[[p$trait]], p$event); vars <- c(p$trait, p$snp, unlist(p$covs)); cc <- cc_note(df, vars)
    if (!all(stats::na.omit(df[[p$snp]]) %in% 0:2)) fail("The genotype must be coded 0, 1 or 2.")
    adj <- if (length(p$covs)) paste0(" + ", rhs(p$covs)) else ""
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nd$.y <- as.integer(as.character(d$%s) == %s); d$.g <- d$%s\nadditive <- glm(.y ~ .g%s, binomial, d)\ndominant <- glm(.y ~ I(.g > 0)%s, binomial, d)\nrecessive <- glm(.y ~ I(.g == 2)%s, binomial, d)\ncounts <- table(factor(d$.g, 0:2), d$.y); has <- rowSums(counts) > 0\ntrend <- prop.trend.test(counts[has, 2], rowSums(counts)[has], score = (0:2)[has])",
                    qv(vars), bt(p$trait), q(ev), bt(p$snp), adj, adj, adj)
    e <- run_code(code, df)
    # A model whose genotype groups are empty has no estimate; the next row of its table would be a covariate.
    one <- function(f, lab) { b <- stats::coef(f)[2]; s <- if (is.na(b)) rep(NA_real_, 4) else summary(f)$coefficients[names(b), ]; data.frame(model = lab, `odds ratio` = exp(s[1]), lower = exp(s[1] - 1.96 * s[2]), upper = exp(s[1] + 1.96 * s[2]), p = s[4], check.names = FALSE) }
    ct <- e$counts; none <- c(if (!sum(ct[1, ])) "nobody has 0 copies, so the dominant model has nobody to compare with.", if (!sum(ct[3, ])) "nobody has 2 copies, so the recessive model cannot be fitted."); maf <- sum(ct[2, ]) / (2 * sum(ct)) + sum(ct[3, ]) / sum(ct)
    res(txt(sprintf("Affected: %s = %s. %s", p$trait, ev, cc$note)), tbl(data.frame(copies = 0:2, unaffected = ct[, 1], affected = ct[, 2]), "Genotype counts"),
        tbl(rbind(one(e$additive, "Additive (per copy)"), one(e$dominant, "Dominant (1 or 2 copies against 0)"), one(e$recessive, "Recessive (2 copies against 0 or 1)")), "Association", if (length(none)) paste("Empty rows have no estimate:", paste(none, collapse = " "))),
        tbl(data.frame(statistic = c("Cochran-Armitage trend chi-square", "Trend p", "Frequency of the counted allele"), value = c(fmt_n(unname(e$trend$statistic)), fmt_p(e$trend$p.value), fmt_n(maf))), "Trend test"), code = code,
        review = list(missing_finding(cc), if (min(ct) < 5) finding("warn", "Sparse genotype group", "A genotype group has fewer than 5 people in one trait category. The recessive model in particular is unstable."),
                      finding("info", "Many variants", "If this variant is one of many tested, the p value needs a correction for multiple testing (5e-8 is the convention genome-wide).")))
  })

# ---------- spatial ----------
register("spatial.reg", "Spatial", "Spatial regression", group = "Spatial models", pkgs = c("spdep", "spatialreg"),
  desc = "Regression for data collected at locations, where neighbours resemble each other. Fits the ordinary model, tests its residuals for spatial pattern, then fits the spatial lag and spatial error models.",
  validated = "spatialreg::lagsarlm and errorsarlm (Bivand, Piras); spdep::lm.morantest.",
  assumptions = "Neighbours are defined by the k nearest locations, which is a choice: results can change with k.",
  params = list(p_var("outcome", "Outcome", kind = "numeric"), p_var("preds", "Predictors", multiple = TRUE), p_var("x", "Longitude or x coordinate", kind = "numeric"), p_var("y", "Latitude or y coordinate", kind = "numeric"),
                p_num("k", "Neighbours per location", 5, min = 1, max = 30), p_bool("lonlat", "Coordinates are longitude and latitude", TRUE)),
  fn = function(p, df) {
    vars <- c(p$outcome, unlist(p$preds), p$x, p$y); cc <- cc_note(df, vars); fm <- sprintf("%s ~ %s", bt(p$outcome), rhs(p$preds)); if (isTRUE(p$lonlat)) need_lonlat(df, p$x, p$y)
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s]), ])\nw <- nb2listw(knn2nb(knearneigh(as.matrix(d[, %s]), k = %d, longlat = %s)), style = \"W\")\nols <- lm(%s, data = d)\nmoran <- lm.morantest(ols, w)\nlag <- lagsarlm(%s, data = d, listw = w)\nerr <- errorsarlm(%s, data = d, listw = w)",
                    qv(vars), qv(c(p$x, p$y)), as.integer(p$k), if (isTRUE(p$lonlat)) "TRUE" else "FALSE", fm, fm, fm)
    e <- run_code(code, df)
    co <- function(m, lab) { s <- summary(m)$Coef; data.frame(model = lab, term = rownames(s), coefficient = s[, 1], SE = s[, 2], p = s[, ncol(s)]) }
    so <- summary(e$ols)$coefficients; t <- rbind(data.frame(model = "Ordinary least squares", term = rownames(so), coefficient = so[, 1], SE = so[, 2], p = so[, 4]), co(e$lag, "Spatial lag"), co(e$err, "Spatial error"))
    fit <- data.frame(model = c("Ordinary least squares", "Spatial lag", "Spatial error"), AIC = c(stats::AIC(e$ols), stats::AIC(e$lag), stats::AIC(e$err)), `spatial parameter` = c(NA, e$lag$rho, e$err$lambda), check.names = FALSE)
    mp <- e$moran$p.value
    res(txt(cc$note), tbl(data.frame(statistic = c("Moran's I of the ordinary model's residuals", "p"), value = c(fmt_n(unname(e$moran$estimate[1])), fmt_p(mp))), "Is there spatial pattern left over?"),
        tbl(fit, "Model comparison", "Lower AIC is better. The spatial parameter is rho (lag model) or lambda (error model)."), tbl(t[t$term != "(Intercept)", ], "Coefficients"), code = code,
        review = list(missing_finding(cc), if (mp < 0.05) finding("warn", "Residuals are spatially patterned", "The ordinary model's standard errors are too small here. Prefer the spatial model with the lower AIC.")
                      else finding("info", "No clear spatial pattern in the residuals", "The ordinary model may be adequate; the spatial models are shown for comparison."),
                      finding("info", "Reading the lag model", "In the spatial lag model a coefficient is not the full effect: a change in one place spills over to its neighbours. Report direct and indirect impacts if you interpret it causally.")))
  })
