# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Comparing groups and estimates: means, correlation, several estimates, many tests, and tables that need a second look.
# Books cited in `validated`: Szklo and Nieto, Epidemiology: Beyond the Basics, 4th ed.; Celentano and Szklo, Gordis Epidemiology, 6th ed.;
# Rothman, Greenland and Lash, Modern Epidemiology, 3rd ed.

.ci_col <- c("lower", "upper")
.need_two <- function(g, what = "group") { l <- unique(stats::na.omit(as.character(g))); if (length(l) != 2) fail(sprintf("The %s must have exactly two values; it has %d.", what, length(l))); l }
# A typed table in which no needed value was left empty.
typed_full <- function(text, cols, ..., optional = 0, what = "table") {
  x <- typed(text, cols, ..., optional = optional, what = what); bad <- which(!stats::complete.cases(x$d[cols[seq_len(length(cols) - optional)]]))
  if (length(bad)) fail(sprintf("Row %d of the %s has an empty place between two commas. Fill in the number that belongs there.", bad[1], what)); x }

# ---------- means ----------
register("desc.means", "Describe", "Compare means (t test, ANOVA, paired)", group = "Association",
  desc = "Compares the mean of a measurement between two or more groups, or between two measurements of the same people, with the difference and its interval first and the test second.",
  validated = "stats::t.test, stats::oneway.test, stats::wilcox.test. Paired comparison as in Beyond the Basics, ch. 8.",
  formula = "difference = mean 1 - mean 2;  t = difference / standard error, with the Welch degrees of freedom",
  assumptions = "People are independent of each other, or the two measurements belong to the same person. With small groups the values, or their differences, should be roughly normal.",
  params = list(p_choice("kind", "Comparison", c("between groups", "two measurements of the same people")), p_var("y", "Measurement", kind = "numeric"), only_if(p_var("group", "Groups"), "kind", "between groups"), only_if(p_var("y2", "Second measurement", kind = "numeric"), "kind", "two measurements of the same people"), conf_param()),
  fn = function(p, df) {
    pair <- grepl("same people", p$kind); if (pair && !has(p$y2)) fail("Choose the second measurement."); if (!pair && !has(p$group)) fail("Choose the variable that defines the groups.")
    vars <- c(p$y, if (pair) p$y2 else p$group); if (vars[1] == vars[2]) fail("Choose two different variables."); cc <- cc_note(df, vars); d0 <- df[stats::complete.cases(df[vars]), vars]; if (nrow(d0) < 4) fail("There are too few complete rows.")
    if (!pair) { n <- table(as.character(d0[[2]])); if (length(n) < 2) fail("There is only one group."); if (min(n) < 2) fail("Every group needs at least two people."); if (length(n) > 20) fail("There are more than 20 groups. Choose a variable with fewer values.") }
    if (stats::sd(d0[[1]]) == 0) fail("The measurement has the same value for everyone.")
    code <- if (pair) fill(r"---(
d <- df[complete.cases(df[, {{v}}]), {{v}}]
change <- d[[1]] - d[[2]]
test <- t.test(change, conf.level = {{cl}})
rank_p <- wilcox.test(change, exact = FALSE)$p.value
)---", v = qv(vars), cl = ci_pct(p)) else fill(r"---(
d <- df[complete.cases(df[, {{v}}]), {{v}}]; names(d) <- c("y", "group"); d$group <- factor(d$group)
one <- function(y) { t <- t.test(y, conf.level = {{cl}}); c(n = length(y), mean = mean(y), sd = sd(y), lower = t$conf.int[1], upper = t$conf.int[2]) }
groups <- do.call(rbind, tapply(d$y, d$group, function(y) if (sd(y) > 0) one(y) else c(length(y), mean(y), 0, NA, NA)))
overall <- oneway.test(y ~ group, data = d); equal <- oneway.test(y ~ group, data = d, var.equal = TRUE)
rank_p <- kruskal.test(y ~ group, data = d)$p.value
pairs <- combn(levels(d$group), 2)
differences <- do.call(rbind, apply(pairs, 2, function(g) { t <- t.test(d$y[d$group == g[2]], d$y[d$group == g[1]], conf.level = {{cl}}); data.frame(comparison = paste(g[2], "-", g[1]), difference = unname(t$estimate[1] - t$estimate[2]), lower = t$conf.int[1], upper = t$conf.int[2], p = t$p.value) }))
differences$adjusted <- p.adjust(differences$p, "holm")
)---", v = qv(vars), cl = ci_pct(p)); if (!pair && any(tapply(d0[[1]], as.character(d0[[2]]), stats::sd) == 0)) fail("In one group everybody has the same value, so its spread is unknown.")
    if (pair && stats::sd(d0[[1]] - d0[[2]]) == 0) fail("The two measurements differ by the same amount in everyone.")
    e <- run_code(code, df)
    if (pair) { t <- e$test
      return(res(txt(cc$note), tbl(stats::setNames(data.frame(length(e$change), t$estimate, stats::sd(e$change), t$conf.int[1], t$conf.int[2], t$statistic, t$p.value), c("people", "mean difference", "SD of differences", ci_names(p), "t", "p")), sprintf("%s minus %s, within people", vars[1], vars[2])),
        plt(ggplot2::ggplot(data.frame(x = e$change), ggplot2::aes(x)) + ggplot2::geom_histogram(bins = 25, fill = PAL[1], colour = "white") + ggplot2::geom_vline(xintercept = 0, linetype = 2) + ggplot2::labs(x = "Difference within a person", y = "People") + theme_epi(), "Differences within people", h = 3.4),
        tbl(data.frame(test = c("Paired t test", "Wilcoxon signed rank test"), p = c(t$p.value, e$rank_p)), "With and without the normal assumption"), code = code, review = list(missing_finding(cc), if (length(e$change) < 20) finding("info", "Few pairs", "With few people the t test needs differences that look normal. Compare it with the rank test.")),
        interpretation = sprintf("On average the first measurement is %s %s than the second (%s%% CI %s to %s).", fmt_n(abs(t$estimate)), if (t$estimate > 0) "higher" else "lower", format(p$conf %||% 95), fmt_n(t$conf.int[1]), fmt_n(t$conf.int[2])))) }
    g <- data.frame(group = rownames(e$groups), e$groups); names(g) <- c("group", "people", "mean", "SD", ci_names(p)); f <- e$differences; two <- nrow(g) == 2
    ft <- stats::setNames(if (two) f[1:5] else f, c("comparison", "difference in means", ci_names(p), "p", if (!two) "p, corrected"))
    res(txt(cc$note), tbl(g, "Mean in each group"), tbl(ft, "Differences between groups", paste0("Each group keeps its own spread (Welch).", if (!two) " The last column is corrected for the number of comparisons (Holm).")),
      plt(forest_plot(data.frame(label = f$comparison, est = f$difference, lower = f$lower, upper = f$upper), null = 0, log = FALSE, xlab = paste("Difference in", p$y)), "Differences and their intervals", h = max(2.2, 1.1 + 0.3 * nrow(f))),
      tbl(data.frame(test = c(if (two) "t test, separate spreads" else "ANOVA, separate spreads (Welch)", if (two) "t test, one common spread" else "ANOVA, one common spread", if (two) "Wilcoxon rank sum test" else "Kruskal-Wallis test"), statistic = c(e$overall$statistic, e$equal$statistic, NA), p = c(e$overall$p.value, e$equal$p.value, e$rank_p)), "Test that all groups are alike", if (two) "With two groups the statistic is the square of t."), code = code,
      review = list(missing_finding(cc), if (max(g$SD) > 2 * min(g$SD)) finding("info", "The groups differ in spread", "Read the rows with separate spreads. A difference in spread can matter as much as one in the mean."), if (min(g$people) < 15) finding("info", "A small group", "With fewer than about 15 people the t test needs values that look normal. Compare it with the rank test."), finding("info", "Not adjusted", "Nothing else is taken into account here. Use linear regression to adjust for confounders.")),
      interpretation = if (two) sprintf("%s: %s (%s%% CI %s to %s).", f$comparison[1], fmt_n(f$difference[1]), format(p$conf %||% 95), fmt_n(f$lower[1]), fmt_n(f$upper[1])) else sprintf("Means range from %s to %s; the test that all groups are alike gives p %s.", fmt_n(min(g$mean)), fmt_n(max(g$mean)), sub("^([0-9])", "= \\1", fmt_p(e$overall$p.value))))
  })

# ---------- correlation ----------
register("desc.correlation", "Describe", "Correlation between two measurements", group = "Association",
  desc = "How closely two numeric variables move together: Pearson and Spearman correlation with intervals and the least squares line, and how much the answer depends on extreme values and on the range covered.",
  validated = "Beyond the Basics, ch. 8 (correlation, and what restricting the range does to it). stats::cor.test.",
  formula = "95% limits for r = tanh(atanh(r) +/- 1.96 / sqrt(n - 3))",
  assumptions = "Pearson's r describes a straight line. People are independent of each other.",
  params = list(p_var("x", "First measurement", kind = "numeric"), p_var("y", "Second measurement", kind = "numeric"), p_var("by", "Separate by (optional)", required = FALSE), conf_param()),
  fn = function(p, df) {
    if (p$x == p$y) fail("Choose two different variables."); vars <- c(p$x, p$y, p$by); cc <- cc_note(df, vars); d0 <- df[stats::complete.cases(df[vars]), vars, drop = FALSE]; if (nrow(d0) < 6) fail("At least 6 complete rows are needed."); if (stats::sd(d0[[1]]) == 0 || stats::sd(d0[[2]]) == 0) fail("One of the variables has the same value for everyone.")
    code <- fill(r"---(
d <- df[complete.cases(df[, {{v}}]), {{v}}]; x <- d[[1]]; y <- d[[2]]; z <- qnorm(1 - (1 - {{cl}}) / 2)
limits <- function(r, n, k = 1) tanh(atanh(r) + c(-1, 1) * z * sqrt(k / (n - 3)))
one <- function(x, y) { n <- length(x); if (n < 6 || sd(x) == 0 || sd(y) == 0) return(c(n, rep(NA, 8))); a <- cor(x, y); s <- cor(x, y, method = "spearman")
  c(n, a, limits(a, n), suppressWarnings(cor.test(x, y)$p.value), s, limits(s, n, 1 + s^2 / 2), suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE)$p.value)) }     # Bonett and Wright (2000) for Spearman
all <- one(x, y); fit <- lm(y ~ x)
middle <- x >= quantile(x, 0.25) & x <= quantile(x, 0.75); inner <- one(x[middle], y[middle])
away <- abs(x - median(x)) <= 3 * mad(x) & abs(y - median(y)) <= 3 * mad(y); kept <- one(x[away], y[away])
{{by}}
)---", v = qv(vars), cl = ci_pct(p), by = if (has(p$by)) "groups <- do.call(rbind, by(d, factor(d[[3]]), function(g) one(g[[1]], g[[2]])))" else "")
    e <- run_code(code, df); mk <- function(m, lab) { m <- matrix(m, ncol = 9); o <- data.frame(lab, m[, 1:5, drop = FALSE], m[, 6:8, drop = FALSE]); names(o) <- c("rows", "n", "Pearson r", ci_names(p), "p", "Spearman r", "Spearman lower", "Spearman upper"); o }
    few <- function(m) if (anyNA(m[, 2])) "An empty row has fewer than 6 people, or one value for everybody."
    b <- stats::coef(e$fit); g <- if (has(p$by)) factor(e$d[[3]]); if (!is.null(g) && nlevels(g) > 8) g <- NULL
    pl <- data.frame(x = e$x, y = e$y); if (!is.null(g)) pl$g <- g
    res(txt(cc$note), tbl(mk(rbind(e$all, e$inner, e$kept), c("everyone", "middle half of the first measurement", "without extreme values")), "Correlation", paste0("Extreme means further from the median than 3 median absolute deviations, scaled to match a standard deviation. ", few(rbind(e$all, e$inner, e$kept)))), plt((if (is.null(g)) ggplot2::ggplot(pl, ggplot2::aes(x, y)) + ggplot2::geom_point(colour = PAL[1], alpha = 0.6) else ggplot2::ggplot(pl, ggplot2::aes(x, y, colour = g)) + ggplot2::geom_point(alpha = 0.6) + ggplot2::scale_colour_manual(values = PAL, name = p$by)) + ggplot2::geom_abline(intercept = b[1], slope = b[2], colour = "grey30") + ggplot2::labs(x = p$x, y = p$y) + theme_epi(), "The two measurements, with the line"),
      if (has(p$by)) tbl(mk(e$groups, rownames(e$groups)), sprintf("Within each %s", p$by), few(e$groups)), tbl(data.frame(quantity = c("Slope", "Intercept", "Share of variance explained (%)"), value = c(b[2], b[1], 100 * e$all[2]^2)), "Least squares line"), code = code,
      review = list(missing_finding(cc), if (abs(e$all[2] - e$all[6]) > 0.15) finding("warn", "Pearson and Spearman disagree", "A few extreme values, or a curved relationship, decide the answer. Look at the picture."), finding("info", "Correlation is not agreement", "Two instruments can correlate perfectly and still give different values. To compare two ways of measuring the same thing use the agreement method."), finding("info", "The range matters", "The same relationship gives a smaller r in a narrower group of people, so r from different studies cannot be compared directly.")),
      interpretation = sprintf("Pearson correlation %.2f (%s%% CI %.2f to %.2f).", e$all[2], format(p$conf %||% 95), e$all[3], e$all[4]))
  })

# ---------- several estimates ----------
register("desc.compare", "Describe", "Compare two or more estimates", group = "Association", data = FALSE,
  desc = "Is the effect really different in men and women, or in two studies? Compares published or stratum estimates directly, instead of looking at which of them is significant.",
  validated = "Modern Epidemiology, ch. 33: difference 0.048, SE 0.049, Z 0.98, and between-group chi-square 11; ch. 10: heavy against moderate use, lower limit 0.71. Beyond the Basics, appendix C.",
  formula = "ratio of ratios = exp(b1 - b2), with SE = sqrt(SE1^2 + SE2^2);  homogeneity chi-square = sum (b - pooled b)^2 / SE^2",
  assumptions = "The estimates come from different people. If they share a reference group, the comparison is only approximate.",
  params = list(p_choice("scale", "Estimates are", c("ratios (OR, RR, HR)", "differences or coefficients")), p_table("rows", "Estimates", "name, estimate, lower limit, upper limit"), p_num("level", "Level of the limits typed above (%)", 95, min = 50, max = 99.9), p_text("zone", "Range that counts as no real difference", help = "Optional. Two numbers, such as 0.8, 1.25. Each estimate, and each comparison of two, is tested against both ends: an equivalence test.")),
  fn = function(p, df) {
    ratio <- grepl("ratios", p$scale); x <- typed_full(p$rows, c("est", "lower", "upper"), "name", min_rows = 1, what = "table of estimates"); d <- x$d; if (any(d$lower >= d$upper) || any(d$est < d$lower) || any(d$est > d$upper)) fail("Every estimate must lie between its limits."); if (ratio && any(d$lower <= 0)) fail("Ratios and their limits must be above 0."); if (nrow(d) > 30) fail("Enter at most 30 estimates.")
    zone <- if (has(p$zone)) nums(p$zone); if (!is.null(zone) && (length(zone) != 2 || zone[1] >= zone[2] || (ratio && zone[1] <= 0))) fail("The range needs two numbers, the smaller one first."); if (nrow(d) < 2 && is.null(zone)) fail("Enter at least two estimates to compare.")
    code <- paste0(x$code, "\n", fill(r"---(
d$b <- {{t}}(d$est); d$se <- ({{t}}(d$upper) - {{t}}(d$lower)) / (2 * {{z}}); w <- 1 / d$se^2
limits <- function(b, se) {{back}}(cbind(b, b - 1.96 * se, b + 1.96 * se)); each <- limits(d$b, d$se)      # estimate and 95% limits
)---", t = if (ratio) "log" else "identity", back = if (ratio) "exp" else "identity", z = format(stats::qnorm(1 - (1 - p$level / 100) / 2), digits = 10)), "\n", if (nrow(d) > 1) r"---(
pooled <- sum(w * d$b) / sum(w); pooled_se <- sqrt(1 / sum(w))
Q <- sum(w * (d$b - pooled)^2); df_q <- nrow(d) - 1; p_same <- pchisq(Q, df_q, lower.tail = FALSE); I2 <- max(0, 100 * (Q - df_q) / Q)
k <- combn(nrow(d), 2); diff <- d$b[k[2, ]] - d$b[k[1, ]]; diff_se <- sqrt(d$se[k[2, ]]^2 + d$se[k[1, ]]^2); p_diff <- 2 * pnorm(-abs(diff / diff_se))
pairs <- limits(diff, diff_se); together <- limits(pooled, pooled_se)
)---", if (!is.null(zone)) "\n", if (!is.null(zone)) fill(r"---(
zone <- {{t}}({{zone}})
inside <- function(b, se) pmax(pnorm((b - zone[1]) / se, lower.tail = FALSE), pnorm((b - zone[2]) / se)); p_equivalent <- inside(d$b, d$se)
)---", t = if (ratio) "log" else "identity", zone = lit(zone)), if (!is.null(zone) && nrow(d) > 1) "\np_alike <- inside(diff, diff_se)")
    e <- run_code(code); tr <- if (ratio) exp else identity; d <- e$d; skew <- ratio & abs(log(d$est) - (log(d$lower) + log(d$upper)) / 2) > 0.1 * (log(d$upper) - log(d$lower)); blocks <- list(); k <- e$k; many <- nrow(d) > 6
    if (nrow(d) > 1) { pr <- data.frame(comparison = paste(d$name[k[2, ]], if (ratio) "/" else "-", d$name[k[1, ]]), est = e$pairs[, 1], lower = e$pairs[, 2], upper = e$pairs[, 3], z = e$diff / e$diff_se, p = e$p_diff); names(pr)[2] <- if (ratio) "ratio of the two" else "difference"
      blocks <- list(tbl(pr[seq_len(min(nrow(pr), 45)), ], "Each pair compared", paste0("95% limits.", if (nrow(pr) > 45) " The first 45 pairs.")), tbl(data.frame(quantity = c("Homogeneity chi-square", "Degrees of freedom", "p, all estimates alike", "I squared (%)", "Pooled estimate", "lower", "upper"), value = c(e$Q, e$df_q, e$p_same, e$I2, e$together[1, ])), "All estimates together", "The pooled estimate weights each one by its precision, and assumes they measure the same effect.")) }
    z <- if (!is.null(zone)) { n2 <- if (nrow(d) > 1) seq_len(min(nrow(pr), 45)); b <- c(d$b, e$diff[n2]); se <- c(d$se, e$diff_se[n2]); pe <- c(e$p_equivalent, e$p_alike[n2])
      tbl(data.frame(name = c(d$name, if (nrow(d) > 1) pr$comparison[n2]), `90% lower` = tr(b - 1.645 * se), `90% upper` = tr(b + 1.645 * se), `p for equivalence` = pe, `inside the range` = ifelse(pe < 0.05, "yes", "not shown"), check.names = FALSE), sprintf("Equivalence: inside %s to %s?", fmt_n(zone[1]), fmt_n(zone[2])), paste0("Two one-sided tests at 5%. The same as asking whether the 90% interval lies inside the range.", if (nrow(d) > 1) " The first rows test each estimate on its own, the others test each comparison.")) }
    do.call(res, c(list(tbl(data.frame(name = d$name, estimate = d$est, lower = e$each[, 2], upper = e$each[, 3], `standard error` = d$se, check.names = FALSE), "Estimates", paste0("95% limits, whatever level was typed.", if (ratio) " The standard error is on the log scale.")), plt(forest_plot(data.frame(label = d$name, est = d$est, lower = e$each[, 2], upper = e$each[, 3]), null = if (ratio) 1 else 0, log = ratio, xlab = if (ratio) "Ratio" else "Difference"), "Estimates side by side", h = max(2.2, 1.1 + 0.3 * nrow(d)))), blocks, list(z), list(code = code,
      review = list(if (any(skew)) finding("warn", "Limits do not fit the estimate", sprintf("%s: the estimate is not in the middle of its limits on the log scale. Check for a typing error, or exact limits.", paste(d$name[skew], collapse = ", "))), finding("info", "Significant in one, not in the other", "That alone does not mean the effects differ. Only the direct comparison answers that."), if (nrow(d) > 1 && e$p_same > 0.05) finding("info", "No difference shown is not the same as no difference", "Tests of homogeneity have little power. Read the interval of the comparison to see which differences remain possible."), if (nrow(d) > 1 && e$p_same < 0.1) finding("warn", "The estimates disagree", "One pooled number would hide the difference. Report them separately and look for the reason.")),
      interpretation = if (nrow(d) == 2) sprintf("%s: %s (95%% CI %s to %s), p %s.", pr$comparison[1], fmt_n(pr[1, 2]), fmt_n(pr$lower[1]), fmt_n(pr$upper[1]), sub("^([0-9])", "= \\1", fmt_p(pr$p[1]))) else if (nrow(d) > 2) sprintf("Test that all %d estimates are alike: p %s; I squared %.0f%%.", nrow(d), sub("^([0-9])", "= \\1", fmt_p(e$p_same)), e$I2) else sprintf("Equivalence test: p %s.", sub("^([0-9])", "= \\1", fmt_p(e$p_equivalent[1]))))))
  })

# ---------- crude against adjusted ----------
register("desc.explained", "Describe", "How much does adjustment explain?", group = "Association", data = FALSE,
  desc = "Compares an estimate before and after adjusting for one or more factors: how far it moved, and which share of the excess risk, or of the reduction in risk, the factors account for.",
  validated = "Beyond the Basics, ch. 5 (3.2 and 2.8: 18% of the excess). Modern Epidemiology, ch. 15 (1.44 and 1.33: a change of 8%).",
  formula = "excess explained = (crude - adjusted) / (crude - 1);  on the log scale = 1 - ln(adjusted) / ln(crude)",
  assumptions = "Both models used the same people. Reading the share as the part that passes through a mediator needs more: no confounding of the mediator and no interaction with it.",
  params = list(p_num("crude", "Ratio before adjustment", min = 0.0001), p_table("rows", "Ratios after adjustment", "what was adjusted for, ratio"), p_num("cut", "Change that counts as important (%)", 10, min = 1, max = 100)),
  fn = function(p, df) {
    x <- typed_full(p$rows, "adjusted", "adjusted_for", what = "table of adjusted ratios"); if (any(x$d$adjusted <= 0)) fail("Ratios must be above 0.")
    code <- paste0(x$code, "\n", fill(r"---(
crude <- {{c}}
d$change <- 100 * (crude - d$adjusted) / d$adjusted
d$additive <- 100 * (crude - d$adjusted) / (crude - 1); d$log <- 100 * (1 - log(d$adjusted) / log(crude))
d$bias <- crude / d$adjusted
)---", c = p$crude)); if (p$crude == 1) fail("The ratio before adjustment is 1, so there is no excess to explain.")
    e <- run_code(code); d <- e$d; same <- (log(d$adjusted) * log(p$crude)) >= 0; kind <- ifelse(!same, "reversed (qualitative)", ifelse(abs(d$change) < p$cut, "little change", ifelse(abs(log(d$adjusted)) < abs(log(p$crude)), "crude was too strong", "crude was too weak"))); part <- if (p$crude < 1) "reduction" else "excess"
    res(tbl(data.frame(`adjusted for` = d$adjusted_for, `adjusted ratio` = d$adjusted, `crude / adjusted` = d$bias, `change (%)` = d$change, share = ifelse(same, d$additive, NA), `same, log scale (%)` = ifelse(same, d$log, NA), reading = kind, check.names = FALSE) |> (\(t) { names(t)[5] <- sprintf("%s explained (%%)", part); t })(), sprintf("Crude ratio %s, and what adjustment does", fmt_n(p$crude)), "Change is relative to the adjusted ratio. A negative share means the ratio moved away from 1.", digits = 2),
      plt(ggplot2::ggplot(data.frame(l = factor(c("crude", d$adjusted_for), rev(unique(c("crude", d$adjusted_for)))), v = c(p$crude, d$adjusted)), ggplot2::aes(v, l)) + ggplot2::geom_vline(xintercept = 1, linetype = 2) + ggplot2::geom_segment(ggplot2::aes(x = p$crude, xend = v, yend = l), colour = "grey60") + ggplot2::geom_point(size = 3, colour = PAL[1]) + ggplot2::scale_x_log10() + ggplot2::labs(x = "Ratio (log scale)", y = NULL) + theme_epi(), "How far the ratio moves", h = max(2.2, 1.2 + 0.3 * nrow(d))), code = code,
      review = list(finding("info", "Confounder or mediator?", "The numbers cannot tell. If the factor lies on the path from exposure to disease, the share is a rough guide to the part that passes through it. If it causes both, the crude ratio was confounded."), finding("info", "Odds ratios can move without confounding", "When the outcome is common, an adjusted odds ratio differs from the crude one even with no confounding."), if (any(!same)) finding("warn", "The direction changed", "Adjustment moved the ratio to the other side of 1. Check the coding and the strata before you believe it.")),
      interpretation = sprintf("Adjusting for %s moves the ratio from %s to %s%s.", d$adjusted_for[nrow(d)], fmt_n(p$crude), fmt_n(d$adjusted[nrow(d)]), if (same[nrow(d)]) sprintf(", %.0f%% of the %s", d$additive[nrow(d)], part) else ""))
  })

# ---------- many tests ----------
register("desc.multiple", "Describe", "Many comparisons at once", group = "Association", data = FALSE,
  desc = "When you run many tests, some come out significant by chance. Shows how many to expect, and corrects a list of p values in several ways.",
  validated = "Modern Epidemiology, ch. 13 (100 intervals: 5 miss at 95%, 1 at 99%; Bonferroni 0.0005 each). stats::p.adjust.",
  formula = "expected by chance = tests x alpha;  Bonferroni: p x tests;  Holm: step by step;  Benjamini-Hochberg: share of false findings",
  assumptions = "Corrections treat the tests as one family. Whether they are one is a choice, and should be made before seeing the results.",
  params = list(p_table("rows", "P values", "name, p value"), p_num("alpha", "Significance level", 0.05, min = 0.0001, max = 0.5), p_num("n", "Tests made in all, if more than listed", required = FALSE, min = 1, help = "Count everything that was tried, also what was not reported.")),
  fn = function(p, df) {
    x <- typed_full(p$rows, "p", "name", what = "list of p values"); if (any(x$d$p < 0 | x$d$p > 1)) fail("P values lie between 0 and 1."); m <- if (has(p$n)) as.integer(p$n) else nrow(x$d); if (m < nrow(x$d)) fail("The number of tests cannot be smaller than the list.")
    code <- paste0(x$code, "\n", fill(r"---(
tests <- {{m}}; alpha <- {{a}}
d$bonferroni <- p.adjust(d$p, "bonferroni", tests); d$holm <- p.adjust(d$p, "holm", tests); d$fdr <- p.adjust(d$p, "BH", tests)
expected <- tests * alpha; any_false <- 1 - (1 - alpha)^tests; found <- sum(d$p < alpha); this_many <- pbinom(found - 1, tests, alpha, lower.tail = FALSE)
width <- qnorm(1 - alpha / tests / 2) / qnorm(1 - alpha / 2)
)---", m = m, a = p$alpha)); e <- run_code(code); d <- e$d; o <- order(d$p); n <- nrow(d)
    res(tbl(data.frame(name = d$name, p = d$p, Bonferroni = d$bonferroni, Holm = d$holm, `false discovery (BH)` = d$fdr, check.names = FALSE)[o, ], "P values, smallest first", digits = 4), plt(ggplot2::ggplot(data.frame(i = seq_len(n), p = sort(d$p)), ggplot2::aes(i, p)) + ggplot2::geom_abline(slope = 1 / (m + 1), intercept = 0, linetype = 2, colour = "grey50") + ggplot2::geom_abline(slope = p$alpha / m, intercept = 0, colour = PAL[2]) + ggplot2::geom_point(colour = PAL[1], size = 2.2) + ggplot2::labs(x = "Rank, smallest first", y = "p value") + theme_epi(), "Expected by chance (dashed) and discovery limit (orange)", h = 3.6),
      tbl(data.frame(quantity = c("Tests made", "Expected to be significant by chance", "Found significant", "Chance of at least one if nothing is true (%)", "Chance of finding this many or more (%)", "Level per test after Bonferroni", "Intervals become wider by (%)"), value = c(m, e$expected, e$found, 100 * e$any_false, 100 * e$this_many, p$alpha / m, 100 * (e$width - 1))), "What chance alone would do", "The chances assume independent tests.", digits = 4), code = code,
      review = list(finding("info", "Correct, or report everything?", "Correcting protects against chance findings and hides real ones. For planned questions it is often better to report every estimate with its interval, and to say how many were looked at."), if (!has(p$n)) finding("warn", "Count all the tests", "Only the listed p values were counted. Add outcomes, subgroups and cut points that were tried and left out.")),
      interpretation = sprintf("%d of %d tests are below %s, and %s would be expected by chance. After the Holm correction %d remain.", as.integer(e$found), m, format(p$alpha), fmt_n(e$expected, 1), sum(d$holm < p$alpha)))
  })

# ---------- randomisation test ----------
register("desc.permutation", "Describe", "Randomisation test", group = "Association", stochastic = TRUE,
  desc = "How often would shuffling the group labels alone give a difference as large as the one seen? Needs no formula and no normal distribution, and follows the randomisation of a trial.",
  validated = "Modern Epidemiology, ch. 6 and 17. Without blocks it agrees with the two-sided p of Fisher's exact test for a yes/no outcome, and with blocks with the exact Mantel-Haenszel test.",
  formula = "p = (1 + shuffles with a difference at least as large) / (1 + shuffles);  with blocks, difference = sum of w x (difference in the block) / sum of w, with w = n1 x n0 / n",
  assumptions = "Under the hypothesis of no effect the labels could have fallen on anyone, or on anyone within the same block.",
  params = c(.event_params(), list(p_var("group", "Groups (two)"), p_var("block", "Shuffle within (optional)", required = FALSE, help = "The blocks or strata used when people were randomised."), p_choice("stat", "Compare", c("means or proportions", "medians")), p_num("B", "Number of shuffles", 5000, min = 200, max = 100000))),
  fn = function(p, df) {
    y <- .outcome01(p, df); vars <- c(p$outcome, p$group, p$block); cc <- cc_note(df, vars); d0 <- df[stats::complete.cases(df[vars]), vars]; l <- .need_two(d0[[p$group]]); if (nrow(d0) < 4) fail("There are too few complete rows."); med <- p$stat == "medians"
    code <- fill(r"---(
d <- df[complete.cases(df[, {{v}}]), ]; y <- {{y}}; g <- as.character(d${{g}}) == {{l}}; block <- {{b}}
{{gap}}
seen <- gap(g); set.seed(20261228)
shuffled <- replicate({{B}}, { s <- g; for (i in split(seq_along(g), block)) s[i] <- g[i][sample.int(length(i))]; gap(s) })
p <- (1 + sum(abs(shuffled) >= abs(seen) - 1e-12)) / (1 + {{B}})
)---", v = qv(vars), y = y$code, g = bt(p$group), l = q(sort(l)[2]), b = if (has(p$block)) sprintf("as.character(d$%s)", bt(p$block)) else "rep(1, length(y))", gap = if (!has(p$block)) gsub("F", if (med) "median" else "mean", "gap <- function(g) F(y[g]) - F(y[!g])", fixed = TRUE) else if (!med) r"---(centred <- y - ave(y, block); weight <- sum(g * (1 - ave(as.numeric(g), block)))
gap <- function(g) sum(centred[g]) / weight      # difference within blocks, each block weighted by n1 * n0 / n)---" else r"---(both <- Filter(function(i) any(g[i]) && !all(g[i]), split(order(y), block[order(y)])); weight <- sapply(both, function(i) sum(g[i]) * sum(!g[i]) / length(i))
middle <- function(v) { n <- length(v); (v[(n + 1) %/% 2] + v[n %/% 2 + 1]) / 2 }      # the median of values already in order
gap <- function(g) sum(weight * sapply(both, function(i) middle(y[i][g[i]]) - middle(y[i][!g[i]]))) / sum(weight)      # difference within blocks)---", B = as.integer(p$B)); if (has(p$block)) { k <- table(d0[[p$block]], d0[[p$group]]); if (all(k[, 1] == 0 | k[, 2] == 0)) fail("No block contains both groups, so nothing can be shuffled.") }
    e <- run_code(code, df); se <- sqrt(e$p * (1 - e$p) / p$B)
    res(txt(paste(y$said, cc$note)), tbl(data.frame(comparison = sprintf("%s - %s", sort(l)[2], sort(l)[1]), difference = e$seen, p = e$p, `simulation error of p` = se, check.names = FALSE), sprintf("Difference in %s%s", if (med) "medians" else if (y$bin) "proportions" else "means", if (has(p$block)) sprintf(", within %s", p$block) else ""), if (has(p$block)) "Groups are compared inside each block, and the differences are averaged with more weight for larger and better balanced blocks. A block with only one of the groups adds nothing.", digits = 4),
      plt(ggplot2::ggplot(data.frame(x = e$shuffled), ggplot2::aes(x)) + ggplot2::geom_histogram(bins = 40, fill = "#b9d3dc") + ggplot2::geom_vline(xintercept = c(-1, 1) * abs(e$seen), colour = PAL[2], linewidth = 0.9) + ggplot2::labs(x = "Difference after shuffling", y = "Shuffles") + theme_epi(), "What chance alone gives, and the difference seen (orange)", h = 3.6), code = code,
      review = list(missing_finding(cc), finding("info", "A test, not an estimate", "The p value says nothing about size. Report the difference with an interval as well."), if (p$B < 2000) finding("info", "Few shuffles", "Use 5,000 or more for a p value that you will report.")),
      interpretation = sprintf("A difference at least as large as %s, in either direction, came up in %.1f%% of the shuffles.", fmt_n(abs(e$seen)), 100 * e$p))
  })

# ---------- episodes ----------
register("desc.episodes", "Describe", "Prevalence and incidence from episodes", group = "Frequency",
  desc = "From the start and end of each person's illness, counts who was ill on any date, who became ill in a period, and how long illness lasted.",
  validated = "Gordis, ch. 3 (counting new and existing cases from lines that show each illness).",
  formula = "point prevalence = people ill on the date / population;  period prevalence = people ill at any time in the period / population",
  assumptions = "Every episode in the population is listed, and the population stayed about the same size. An empty end date means still ill.",
  params = list(p_var("start", "Start of illness (date or number)"), p_var("end", "End of illness (empty if still ill)"), p_num("pop", "Population", min = 1), p_text("from", "Period: from", help = "A date such as 2025-01-01. Left empty, the first start is used."), p_text("to", "Period: to", help = "Left empty, the last date in the data is used."), p_num("dates", "Number of dates to count on", 6, min = 2, max = 60), p_num("units", "Report per", 1000, min = 1)),
  fn = function(p, df) {
    if (p$start == p$end) fail("Start and end must be different variables."); s0 <- df[[p$start]]; e0 <- df[[p$end]]; isnum <- is.numeric(s0) && (is.numeric(e0) || all(is.na(e0)))
    rd <- function(v, what) { o <- if (isnum) v else suppressWarnings(tryCatch(as.Date(as.character(v)), error = function(x) fail(what, " could not be read as dates. Write them as year-month-day."))); bad <- is.na(o) & !is.na(v) & nzchar(as.character(v)); if (any(bad)) fail(sprintf("%s: %d values could not be read as dates.", what, sum(bad))); o }; S <- rd(s0, "Start"); E <- rd(e0, "End"); if (all(is.na(S))) fail("There are no start dates."); if (any(E < S, na.rm = TRUE)) fail(sprintf("%d episodes end before they start.", sum(E < S, na.rm = TRUE)))
    one <- function(t, d, what) { if (!has(t)) return(d); if (!isnum && length(odd_dates(t))) fail(what, " could be misread. Write it as year-month-day, such as 2025-01-31."); v <- if (isnum) num(t) else suppressWarnings(tryCatch(as.Date(t), error = function(x) NA)); if (is.na(v)) fail(what, " could not be read."); v }; a <- one(p$from, min(S, na.rm = TRUE), "The start of the period"); z <- one(p$to, max(c(S, E), na.rm = TRUE), "The end of the period"); if (z <= a) fail("The period must end after it starts."); w <- function(v) if (isnum) format(v, digits = 12) else sprintf("as.Date(%s)", q(as.character(v))); cv <- if (isnum) "identity" else "(function(v) as.Date(as.character(v)))"
    code <- fill(r"---(
start <- {{cv}}(df${{s}}); end <- {{cv}}(df${{e}}); use <- !is.na(start); start <- start[use]; end <- end[use]
from <- {{a}}; to <- {{z}}; population <- {{pop}}
ill_on <- function(day) sum(start <= day & (is.na(end) | end >= day))
dates <- seq(from, to, length.out = {{k}}){{r}}; ill <- sapply(seq_along(dates), function(i) ill_on(dates[i]))
new <- sum(start >= from & start <= to); already <- ill_on(from) - sum(start == from); period <- sum(start <= to & (is.na(end) | end >= from))
duration <- as.numeric(end - start); ci <- function(x) binom.test(x, population)$conf.int
)---", cv = cv, s = bt(p$start), e = bt(p$end), a = w(a), z = w(z), pop = format(p$pop, digits = 12), k = as.integer(p$dates), r = if (isnum) "" else "; dates <- unique(as.Date(floor(as.numeric(dates)), origin = \"1970-01-01\"))"); if (sum(!is.na(S)) > p$pop) fail("There are more episodes than people in the population.")
    e <- run_code(code, df); k <- p$units; row <- function(l, x) { c0 <- e$ci(x); data.frame(measure = l, count = x, est = k * x / p$pop, lower = k * c0[1], upper = k * c0[2]) }; t <- rbind(row("New in the period (incidence)", e$new), row("Ill at any time (period prevalence)", e$period), row("Already ill when the period began", e$already)); names(t)[3] <- sprintf("per %s", fmt_n(k))
    pc <- t(sapply(e$ill, function(x) e$ci(x))); pt <- data.frame(date = as.character(e$dates), ill = e$ill, est = k * e$ill / p$pop, lower = k * pc[, 1], upper = k * pc[, 2]); names(pt)[3] <- sprintf("per %s", fmt_n(k)); n <- min(60, length(e$start)); o <- order(e$start)[seq_len(n)]; L <- data.frame(i = seq_len(n), a = e$start[o], b = e$end[o]); L$open <- is.na(L$b); L$b[L$open] <- z
    res(tbl(t, sprintf("Between %s and %s", a, z), "Every count is divided by the whole population. For new cases that includes the people who were already ill.", digits = 2), tbl(pt, "Point prevalence on each date", digits = 2), plt(ggplot2::ggplot(L, ggplot2::aes(y = i, yend = i, x = a, xend = b)) + ggplot2::geom_vline(xintercept = e$dates, colour = "grey85") + ggplot2::geom_segment(linewidth = 1.4, colour = PAL[1]) + ggplot2::geom_point(data = L[L$open, ], ggplot2::aes(x = b, y = i), shape = 62, size = 4, colour = PAL[1]) + ggplot2::scale_y_reverse(breaks = NULL) + ggplot2::labs(x = NULL, y = "Episodes") + theme_epi(), sprintf("Each line is one illness%s", if (length(e$start) > n) sprintf(" (first %d)", n) else ""), h = max(2.6, min(7, 1 + 0.12 * n))),
      tbl(data.frame(quantity = c("Episodes that ended", "Still ill", "Median duration", "Mean duration"), value = c(sum(!is.na(e$duration)), sum(is.na(e$duration)), stats::median(e$duration, na.rm = TRUE), mean(e$duration, na.rm = TRUE))), "How long illness lasted", paste0(if (!isnum) "In days, among illnesses that ended. " else "Among illnesses that ended. ", "End minus start, so an illness that starts and ends on the same day lasts 0.")), code = code,
      review = list(if (anyNA(S) || anyNA(E[!is.na(S)])) finding(if (mean(is.na(S)) > 0.1) "warn" else "info", "Missing dates", paste0(sprintf("%d of %d rows are used.", sum(!is.na(S)), length(S)), if (anyNA(S)) sprintf(" Rows without a start date, left out: %d.", sum(is.na(S))), if (anyNA(E[!is.na(S)])) sprintf(" Rows without an end date, counted as still ill: %d.", sum(is.na(E[!is.na(S)]))))), finding("info", "Prevalence is not risk", "It mixes how often people fall ill with how long they stay ill. Use new cases to study causes."), if (mean(is.na(e$duration)) > 0.2) finding("warn", "Many people are still ill", "The mean duration leaves them out, so it is too short. Use Kaplan-Meier for the duration."), finding("info", "One line per person", "Someone with two episodes at the same time, or listed twice, is counted twice.")),
      interpretation = sprintf("%d new cases in the period, and %s to %s people ill per %s on the dates counted.", e$new, fmt_n(min(pt[, 3]), 1), fmt_n(max(pt[, 3]), 1), fmt_n(k)))
  })

# ---------- age and birth cohort ----------
register("desc.agecohort", "Describe", "Rates by age and by birth cohort", group = "Frequency",
  desc = "Reads the same rates two ways: across ages in one survey year, and along the life of people born at the same time. The two can tell opposite stories.",
  validated = "Beyond the Basics, ch. 1: people born in 1930 have 10, 15, 20 and 27 per 1,000 at ages 25 to 55, while single surveys show a fall with age. Gordis, ch. 4.",
  formula = "year of birth = calendar year - age",
  assumptions = "Age and calendar groups have about the same width, so that the diagonals follow one birth cohort. The pictures cannot separate age, period and cohort effects from each other completely; nothing can.",
  params = list(p_var("age", "Age (middle of the group)", kind = "numeric"), p_var("period", "Calendar year (middle of the group)", kind = "numeric"), p_var("cases", "Rate, or number of cases", kind = "numeric"), p_var("py", "Population or person-years (optional)", kind = "numeric", required = FALSE, help = "Leave empty if the first number is already a rate."), p_num("units", "Report rates per", 1000, min = 1), p_bool("log", "Log scale for the rate", FALSE)),
  fn = function(p, df) {
    vars <- c(p$age, p$period, p$cases, p$py); if (anyDuplicated(vars)) fail("Choose a different variable for each question."); cc <- cc_note(df, vars); d0 <- df[stats::complete.cases(df[vars]), vars]; empty <- if (has(p$py)) sum(d0[[p$py]] == 0) else 0L
    if (has(p$py) && any(d0[[p$py]] < 0 | (d0[[p$py]] == 0 & d0[[p$cases]] != 0))) fail("Some rows have cases but no population, or a population below 0. Correct them first."); twice <- if (has(p$py)) 0L else sum(table(paste(d0[[p$age]], d0[[p$period]])) > 1)
    code <- fill(r"---(
d <- df[complete.cases(df[, {{v}}]), ]; d <- data.frame(age = d${{a}}, period = d${{p}}, x = d${{x}}{{py}}){{some}}
d <- aggregate(cbind(x{{pc}}) ~ age + period, d, {{f}}); d$rate <- {{r}}; d$cohort <- d$period - d$age
by_period <- tapply(d$rate, list(d$age, d$period), mean); by_cohort <- tapply(d$rate, list(d$cohort, d$age), mean)
)---", v = qv(vars), a = bt(p$age), p = bt(p$period), x = bt(p$cases), py = if (has(p$py)) sprintf(", py = d$%s", bt(p$py)) else "", pc = if (has(p$py)) ", py" else "", some = if (empty) "; d <- d[d$py > 0, ]" else "", f = if (has(p$py)) "sum" else "mean", r = if (has(p$py)) sprintf("%s * d$x / d$py", format(p$units, scientific = FALSE)) else "d$x")
    e <- run_code(code, df); d <- e$d; if (length(unique(d$age)) < 2 || length(unique(d$period)) < 2) fail("At least two ages and two calendar years are needed."); if (length(unique(d$cohort)) > 60) fail("There are too many different ages and years. Group them into bands first and use the middle of each band."); lg <- isTRUE(p$log) && all(d$rate > 0)
    many <- table(d$cohort) >= 2; keep <- d[d$cohort %in% names(many)[many], ]; w <- function(m) { o <- data.frame(rownames(m), m, check.names = FALSE); rownames(o) <- NULL; o }; tp <- w(e$by_period); names(tp)[1] <- "age"; tc <- w(e$by_cohort); names(tc)[1] <- "born"; ylab <- if (has(p$py)) sprintf("Rate per %s", fmt_n(p$units)) else p$cases
    draw <- function(x, g, lab, dd) { dd$g <- factor(dd[[g]]); q0 <- ggplot2::ggplot(dd, ggplot2::aes(.data[[x]], rate, group = g, colour = .data[[g]])) + ggplot2::geom_line(linewidth = 0.8) + ggplot2::geom_point(size = 1.6) + ggplot2::scale_colour_gradient(low = "#a9cdf5", high = "#0b3f86", name = lab, breaks = function(l) { b <- pretty(l, 3); b[b >= l[1] & b <= l[2]] }, guide = ggplot2::guide_colourbar(barwidth = 10, barheight = 0.6)) + ggplot2::labs(x = if (x == "age") "Age" else "Year of birth", y = ylab) + theme_epi(); if (lg) q0 + ggplot2::scale_y_log10() else q0 }
    coh <- if (nrow(keep)) stats::coef(stats::lm(if (length(unique(keep$cohort)) > 1) rate ~ factor(cohort) + age else rate ~ age, keep))[["age"]] else NA; per <- stats::coef(stats::lm(rate ~ factor(period) + age, d))[["age"]]
    res(txt(cc$note), tbl(tp, "Each column is one calendar year", digits = 2), plt(draw("age", "period", "Calendar year", d), "By age, a line for each calendar year"), tbl(tc, "Each row is one birth cohort, columns are ages", digits = 2), if (nrow(keep)) plt(draw("age", "cohort", "Born", keep), "By age, a line for each birth cohort"), plt(draw("cohort", "age", "Age", d), "By year of birth, a line for each age"), code = code,
      review = list(missing_finding(cc), if (twice) finding("warn", "Several rows for the same age and year", sprintf("Combinations of age and calendar year with more than one row, such as men and women: %d. Their rates were averaged as if the groups were equally large. Choose the population as well, or keep one row for each age and year.", twice)), if (empty) finding("info", "Rows without population", sprintf("Rows with a population of 0, left out: %d.", empty)), if (is.finite(coh) && coh * per < 0) finding("warn", "The two readings point in opposite directions", "Within a calendar year the rate goes one way with age, and within a birth cohort the other way. People born at different times differ; the cohort lines show what happened to people as they grew older."), finding("info", "Next step", "To put numbers on the trends use the age-period-cohort model. It cannot split a steady trend between period and cohort either.")),
      interpretation = sprintf("Per year of age the rate changes by %s on average within a calendar year%s.", fmt_n(per, 2), if (is.finite(coh)) sprintf(", and by %s within a birth cohort", fmt_n(coh, 2)) else ""))
  })

# ---------- rates from a case-control study ----------
register("desc.ccrates", "Describe", "Rates from a case-control study", group = "Frequency", data = FALSE,
  desc = "A case-control study gives ratios, but with one outside number, the rate in the source population or the share of controls sampled, it gives the rate at every level of exposure too.",
  validated = "Modern Epidemiology, ch. 8 and 21: rate = (cases / controls) x sampling rate. The rates add up to the rate given.",
  formula = "sampling rate = overall rate x controls / cases;  rate in a group = cases / controls x sampling rate",
  assumptions = "Controls represent the time at risk (or the people) that gave rise to the cases, in every exposure group, and cases were included without regard to exposure.",
  params = list(p_table("rows", "Exposure groups, reference first", "name, cases, controls"), p_choice("know", "What is known", c("the rate in the whole population", "the share of person-time or people sampled as controls")), only_if(p_num("rate", "Rate in the population (per number below)", min = 0), "know", "the rate in the whole population"), only_if(p_num("sampled", "Controls per person-year (or person)", min = 0), "know", "the share of person-time or people sampled as controls"), p_num("units", "Rates per", 100000, min = 1)),
  fn = function(p, df) {
    x <- typed_full(p$rows, c("cases", "controls"), "group", min_rows = 2, what = "table of groups"); d <- x$d; whole(d$cases, d$controls); if (any(d$controls == 0) || d$cases[1] == 0) fail("Every group needs controls, and the reference group needs cases."); pop <- grepl("whole", p$know); v <- if (pop) p$rate else p$sampled; if (!has(v) || v <= 0) fail(if (pop) "Enter the rate in the population." else "Enter how many controls were taken per person-year.")
    code <- paste0(x$code, "\n", fill(r"---(
A <- d$cases; B <- d$controls; unit <- {{u}}
sampling <- {{s}}
d$rate <- A / B * sampling
d$se <- sqrt(pmax(0, 1 / A + 1 / B{{extra}}))
d$or <- (A / B) / (A[1] / B[1]); d$or_se <- c(NA, sqrt(1 / A[-1] + 1 / B[-1] + 1 / A[1] + 1 / B[1]))
d$extra <- d$rate - d$rate[1]; share <- B / sum(B); without <- 100 * (1 - d$rate[1] / sum(share * d$rate))
rate_limits <- unit * d$rate * exp(cbind(-1.96 * d$se, 1.96 * d$se)); or_limits <- d$or * exp(cbind(-1.96 * d$or_se, 1.96 * d$or_se))      # 95%
)---", u = format(p$units, scientific = FALSE), s = if (pop) sprintf("%s / unit * sum(B) / sum(A)", format(p$rate, digits = 12)) else format(p$sampled, digits = 12), extra = if (pop) " - 1 / sum(A) - 1 / sum(B)" else ""))
    e <- run_code(code); d <- e$d; u <- p$units; none <- if (any(d$cases == 0)) " A group without cases has no upper limit with this formula."; t <- data.frame(group = d$group, cases = d$cases, controls = d$controls, rate = u * d$rate, lower = e$rate_limits[, 1], upper = e$rate_limits[, 2], extra = u * d$extra); names(t)[c(4, 7)] <- c(sprintf("rate per %s", fmt_n(u)), "above the reference")
    res(tbl(t, "Rate in each group", paste0(if (pop) "95% limits, which take the population rate as known." else "95% limits.", none), digits = 2), plt(ggplot2::ggplot(transform(t, g = factor(group, group)), ggplot2::aes(g, .data[[names(t)[4]]])) + ggplot2::geom_col(fill = PAL[1], width = 0.6) + ggplot2::geom_errorbar(ggplot2::aes(ymin = lower, ymax = upper), width = 0.15) + ggplot2::labs(x = NULL, y = names(t)[4]) + theme_epi(), "Rates by exposure", h = 3.6), tbl(data.frame(group = d$group, `odds ratio` = d$or, lower = e$or_limits[, 1], upper = e$or_limits[, 2], check.names = FALSE), "Ratio to the reference group", paste0("95% limits.", none)), tbl(data.frame(quantity = c("Controls per person-year or person", "Share of cases due to exposure (%)"), value = c(e$sampling, e$without)), "Sampling, and the burden", digits = 6), code = code,
      review = list(finding("info", "Not adjusted", "These are crude rates. For adjusted ones, type the groups within one stratum at a time with the rate of that stratum."), finding("info", "Where the outside number comes from", "The rate must describe the population that gave rise to the cases, for the same ages, place and years."), if (any(d$cases < 5)) finding("warn", "Few cases in a group", "Its rate is very uncertain.")),
      interpretation = sprintf("The rate runs from %s to %s per %s.", fmt_n(min(t[, 4]), 1), fmt_n(max(t[, 4]), 1), fmt_n(u)))
  })

# ---------- bounds from margins ----------
register("desc.ecobounds", "Describe", "Ecologic data: what the margins allow", group = "Association", data = FALSE,
  desc = "When each area gives only how many were exposed and how many fell ill, works out the lowest and highest risk that exposed and unexposed people could have had. No model, no assumption.",
  validated = "Modern Epidemiology, ch. 25 (the method of bounds of Duncan and Davis). Checked by listing every possible table.",
  formula = "exposed cases lie between max(0, cases - unexposed) and min(cases, exposed)",
  assumptions = "The counts in each area are right. Everything else is left open.",
  params = list(p_table("rows", "Areas", "name, people, exposed people, cases")),
  fn = function(p, df) {
    x <- typed_full(p$rows, c("people", "exposed", "cases"), "area", what = "table of areas"); d <- x$d; whole(d$people, d$exposed, d$cases); if (any(d$exposed > d$people | d$cases > d$people)) fail("Exposed people and cases cannot exceed the people in the area."); if (sum(d$exposed) == 0 || sum(d$exposed) == sum(d$people)) fail("There must be both exposed and unexposed people.")
    code <- paste0(x$code, "\n", r"---(
least <- pmax(0, d$cases - (d$people - d$exposed)); most <- pmin(d$cases, d$exposed); none <- d$people - d$exposed
N1 <- sum(d$exposed); N0 <- sum(none); M <- sum(d$cases)
risk1 <- c(sum(least), sum(most)) / N1; risk0 <- (M - c(sum(least), sum(most))) / N0
ratio <- risk1 / risk0; difference <- risk1 - risk0
)---"); e <- run_code(code); f <- function(a, b) ifelse(b > 0, 100 * a / b, NA)
    res(tbl(data.frame(area = d$area, `exposed (%)` = f(d$exposed, d$people), `cases (%)` = f(d$cases, d$people), `exposed, lowest (%)` = f(e$least, d$exposed), `exposed, highest (%)` = f(e$most, d$exposed), `unexposed, lowest (%)` = f(d$cases - e$most, e$none), `unexposed, highest (%)` = f(d$cases - e$least, e$none), check.names = FALSE), "Possible risks in each area", digits = 1),
      tbl(data.frame(measure = c("Risk in exposed people (%)", "Risk in unexposed people (%)", "Risk difference (points)", "Risk ratio"), `at one end` = c(100 * e$risk1[1], 100 * e$risk0[1], 100 * e$difference[1], if (is.finite(e$ratio[1])) e$ratio[1] else NA), `at the other end` = c(100 * e$risk1[2], 100 * e$risk0[2], 100 * e$difference[2], if (is.finite(e$ratio[2])) e$ratio[2] else NA), check.names = FALSE), "Over all areas together", if (sum(d$cases) == 0) "Nobody fell ill, so there is no risk ratio." else "An empty ratio has no upper bound."), code = code,
      review = list(finding("info", "Wide bounds are the honest answer", "They show how much of an ecologic result comes from the model and how little from the data. A model that gives a narrower answer does so by assuming that areas are alike."), if (e$difference[1] < 0 && e$difference[2] > 0) finding("warn", "The direction is open", "These data are compatible with harm and with protection.")),
      interpretation = if (sum(d$cases) == 0) "Nobody fell ill, so the risk ratio is not defined." else if (!is.finite(e$ratio[1])) "No unexposed person can have fallen ill in these areas, so the risk ratio has no upper limit." else sprintf("The risk ratio over all areas can be anything from %s to %s.", fmt_n(e$ratio[1], 2), if (is.finite(e$ratio[2])) fmt_n(e$ratio[2], 2) else "no upper limit"))
  })

# ---------- before and after, two groups, from counts ----------
register("causal.didcalc", "Causal", "Before and after with a comparison group (from counts)", group = "Quasi-experimental designs", data = FALSE,
  desc = "A programme area and a comparison area, before and after: how much each changed, and how much more the programme area changed than would be expected from the other.",
  validated = "Gordis, ch. 17 (rheumatic fever and comprehensive care: 26.8 to 10.6, a fall of 60%, against 14.6 to 14.9, a rise of 2%).",
  formula = "ratio of rate ratios = (after / before in the programme group) / (after / before in the comparison group)",
  assumptions = "Without the programme both groups would have changed by the same factor (for the ratio) or the same amount (for the difference). People did not move between the groups because of it.",
  params = c(list(p_choice("kind", "Counts are", c("events and person-time", "events and people"))), do.call(c, lapply(list(c("p0", "Programme group, before"), c("p1", "Programme group, after"), c("c0", "Comparison group, before"), c("c1", "Comparison group, after")), function(k) list(p_num(paste0("a_", k[1]), paste0(k[2], ": events"), min = 0), p_num(paste0("n_", k[1]), paste0(k[2], ": people or person-time"), min = 0.0001)))), list(p_num("units", "Report per", 100000, min = 1))),
  fn = function(p, df) {
    A <- c(p$a_p0, p$a_p1, p$a_c0, p$a_c1); N <- c(p$n_p0, p$n_p1, p$n_c0, p$n_c1); if (length(A) < 4 || length(N) < 4) fail("Enter events and people for both groups, before and after."); whole(A); if (any(A == 0)) fail("Each of the four cells needs at least one event."); pt <- grepl("person-time", p$kind); if (!pt && any(A > N)) fail("There cannot be more events than people.")
    code <- fill(r"---(
A <- {{A}}; N <- {{N}}                      # programme before, after; comparison before, after
rate <- A / N; v <- {{v}}; vl <- {{vl}}
change <- c(programme = rate[2] / rate[1], comparison = rate[4] / rate[3]); change_se <- sqrt(c(vl[1] + vl[2], vl[3] + vl[4]))
net <- change[[1]] / change[[2]]; net_se <- sqrt(sum(vl)); p_ratio <- 2 * pnorm(-abs(log(net) / net_se))
extra <- (rate[2] - rate[1]) - (rate[4] - rate[3]); extra_se <- sqrt(sum(v)); p_diff <- 2 * pnorm(-abs(extra / extra_se))
expected <- N[2] * rate[1] * change[[2]]; avoided <- expected - A[2]
limits <- function(ratio, se) ratio * exp(cbind(-1.96 * se, 1.96 * se)); change_limits <- limits(change, change_se); net_limits <- limits(net, net_se); extra_limits <- extra + c(-1.96, 1.96) * extra_se      # 95%
)---", A = lit(A), N = lit(N), v = if (pt) "A / N^2" else "rate * (1 - rate) / N", vl = if (pt) "1 / A" else "1 / A - 1 / N"); e <- run_code(code); u <- p$units; ch <- unname(e$change); cl <- unname(e$change_limits)
    res(tbl(data.frame(group = c("programme", "comparison"), before = u * e$rate[c(1, 3)], after = u * e$rate[c(2, 4)], `change (%)` = 100 * (ch - 1), lower = 100 * (cl[, 1] - 1), upper = 100 * (cl[, 2] - 1), check.names = FALSE), sprintf("%s per %s, and the change", if (pt) "Rates" else "Risks", fmt_n(u)), digits = 1),
      plt(ggplot2::ggplot(data.frame(t = factor(rep(c("before", "after"), 2), c("before", "after")), r = u * e$rate, g = rep(c("programme", "comparison"), each = 2)), ggplot2::aes(t, r, group = g, colour = g)) + ggplot2::geom_line(linewidth = 1) + ggplot2::geom_point(size = 2.6) + ggplot2::scale_colour_manual(values = PAL, name = NULL) + ggplot2::expand_limits(y = 0) + ggplot2::labs(x = NULL, y = sprintf("Per %s", fmt_n(u))) + theme_epi(), "Before and after in both groups", h = 3.6),
      tbl(data.frame(effect = c("Ratio of the two changes", sprintf("Difference of the two changes, per %s", fmt_n(u))), estimate = c(e$net, u * e$extra), lower = c(e$net_limits[1], u * e$extra_limits[1]), upper = c(e$net_limits[2], u * e$extra_limits[2]), p = c(e$p_ratio, e$p_diff)), "Change beyond the comparison group"), tbl(data.frame(quantity = c("Events expected from the comparison group", "Events seen", if (e$avoided < 0) "More than expected" else "Fewer than expected"), value = c(e$expected, A[2], abs(e$avoided))), "Programme group, after", digits = 1), code = code,
      review = list(if (max(e$rate[1], e$rate[3]) > 1.5 * min(e$rate[1], e$rate[3])) finding("warn", "The groups started at different levels", "The ratio and the difference then answer different questions and can disagree. A group chosen because its rate was high would also have come down by itself."), finding("info", "Two points do not show a trend", "With several years before the programme you can check that both groups moved in parallel. Use difference in differences on yearly data.")),
      interpretation = sprintf("The programme group changed by %.0f%% and the comparison group by %.0f%%; ratio of the changes %.2f (95%% CI %.2f to %.2f).", 100 * (ch[1] - 1), 100 * (ch[2] - 1), e$net, e$net_limits[1], e$net_limits[2]))
  })

# ---------- probability of causation ----------
register("burden.causation", "Burden", "Was this case caused by the exposure?", group = "Burden of disease", data = FALSE,
  desc = "From a relative risk, the chance that an exposed person's disease was due to the exposure, and how that depends on something no study can see: whether exposure also brought forward cases that would have happened anyway.",
  validated = "Modern Epidemiology, ch. 4 and 16 (fraction 1 - (1 - F) / RR, and the rule that a relative risk above 2 means more likely than not). Gordis, ch. 13 and 19.",
  formula = "lowest = (RR - 1) / RR;  with a share F of the other cases brought forward = 1 - (1 - F) / RR;  ill only if exposed = R1 - R0 of all people, or (R1 - R0) / (1 - R0) of those who stay well without exposure",
  assumptions = "The relative risk is free of bias, applies to this person, and exposure never prevents the disease.",
  params = list(p_num("est", "Relative risk", min = 0.0001), p_num("lower", "Lower 95% limit (optional)", required = FALSE, min = 0.0001), p_num("upper", "Upper 95% limit (optional)", required = FALSE, min = 0.0001), p_num("r0", "Risk without exposure (%, optional)", required = FALSE, min = 0, max = 99.9, help = "Gives the share of people who would fall ill only if exposed.")),
  fn = function(p, df) {
    if (p$est <= 1) fail("The relative risk must be above 1. For a protective exposure, turn the comparison round."); if (has(p$lower) && p$lower > p$est || has(p$upper) && p$upper < p$est) fail("The limits must lie on either side of the relative risk."); if (has(p$r0) && p$r0 * p$est > 100) fail("With this relative risk the exposed risk would be above 100%.")
    code <- fill(r"---(
rr <- {{rr}}; f <- seq(0, 1, 0.25)
share <- sapply(rr, function(r) pmax(0, 1 - (1 - f) / r))      # f: share of the other cases that exposure brought forward
needed <- pmax(0, 1 - rr / 2)                                  # f at which the chance reaches one half
{{s}}
)---", rr = lit(c(p$est, if (has(p$lower)) p$lower else NA, if (has(p$upper)) p$upper else NA)), s = if (has(p$r0)) sprintf("r0 <- %s; r1 <- rr * r0; r1[r1 > 1 + 1e-9] <- NA; only <- pmax(0, r1 - r0); among_well <- only / (1 - r0)", p$r0 / 100) else ""); e <- run_code(code); s <- 100 * e$share; g <- seq(0, 1, 0.02); L <- do.call(rbind, lapply(which(!is.na(e$rr)), function(i) data.frame(f = 100 * g, v = 100 * pmax(0, 1 - (1 - g) / e$rr[i]), w = sprintf("RR %s", fmt_n(e$rr[i]))))); L$w <- factor(L$w, unique(L$w))
    res(tbl(data.frame(`brought forward (%)` = 100 * e$f, estimate = s[, 1], `at lower limit` = s[, 2], `at upper limit` = s[, 3], check.names = FALSE), "Chance that the exposure caused the case (%)", "First row: exposure only added cases. Last row: it also brought forward all the others.", digits = 1), plt(ggplot2::ggplot(L, ggplot2::aes(f, v, colour = w)) + ggplot2::geom_hline(yintercept = 50, linetype = 2) + ggplot2::geom_line(linewidth = 1) + ggplot2::scale_colour_manual(values = PAL, name = NULL) + ggplot2::scale_y_continuous(limits = c(0, 100)) + ggplot2::labs(x = "Other cases that exposure brought forward (%)", y = "Caused by exposure (%)") + theme_epi(), "How the hidden part matters", h = 3.6),
      if (has(p$r0)) tbl(data.frame(quantity = c("Estimate", "At the lower limit", "At the upper limit"), `of all people (%)` = 100 * e$only, `of people who stay well without exposure (%)` = 100 * e$among_well, check.names = FALSE)[!is.na(e$rr), ], "People who fall ill only if exposed", if (any(!is.na(e$rr) & is.na(e$r1))) "Empty: not possible, because the risk with exposure would pass 100%."), code = code,
      review = list(finding("info", "The lowest value, not the chance itself", "A relative risk gives a floor. Studies cannot see cases that exposure brought forward, so a relative risk below 2 does not show that exposure was an unlikely cause."), if (has(p$lower) && p$lower < 1) finding("warn", "The interval includes no effect", "The chance could be zero.")),
      interpretation = sprintf("At least %.0f%% of exposed cases are due to the exposure%s.", s[1, 1], if (p$est > 2) ", so for a single case it is more likely than not" else ""))
  })
