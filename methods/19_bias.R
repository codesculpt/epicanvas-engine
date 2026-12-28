# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Bias analysis beyond a single two-by-two correction, and measurement error in numbers.

# A distribution from 1 to 4 numbers: fixed, uniform, triangular, or trapezoidal.
.draw_code <- r"---(
draw <- function(v, u) { k <- length(v)
  if (k == 1) return(rep(v, length(u)))
  if (k == 2) return(v[1] + u * (v[2] - v[1]))                     # uniform
  if (k == 3) v <- v[c(1, 2, 2, 3)]                                # triangular is a trapezoid with no flat part
  if (v[1] == v[4]) return(rep(v[1], length(u)))                    # all the same number
  h <- 2 / (v[4] + v[3] - v[2] - v[1]); left <- h * (v[2] - v[1]) / 2; flat <- left + h * (v[3] - v[2])
  ifelse(u < left, v[1] + sqrt(pmax(0, 2 * u * (v[2] - v[1]) / h)), ifelse(u < flat, v[2] + (u - left) / h, v[4] - sqrt(pmax(0, 2 * (1 - u) * (v[4] - v[3]) / h)))) }
)---"
.spread <- function(x, what, lo = 0, hi = 100) {
  v <- num(strsplit(as.character(x %||% ""), "[,;]")[[1]]); if (!length(v) || length(v) > 4 || anyNA(v)) fail(what, ": type 1 to 4 numbers separated by commas."); if (is.unsorted(v)) fail(what, ": the numbers must go from low to high."); if (any(v < lo) || any(v > hi)) fail(sprintf("%s: the numbers must lie between %s and %s.", what, fmt_n(lo), fmt_n(hi))); v
}

register("bias.matrix", "Bias", "Misclassification with several categories", group = "Quantitative bias analysis", data = FALSE,
  desc = "When an exposure has three or more levels, people can be put in the wrong one in many ways. Works out what the true table gives after the errors, or what the observed table must have been without them.",
  validated = "Szklo and Nieto, ch. 4: three-level examples (odds ratios 1, 3.14, 6 and 1, 0.82, 2.47). With two levels it equals the usual correction (Modern Epidemiology, ch. 19).",
  assumptions = "The error percentages are known. Cases and controls have the same errors unless you give a second table.",
  params = list(p_choice("way", "Direction", c("correct the observed counts", "show what errors do to the true counts")), p_table("rows", "Counts", "category, cases, controls"),
                p_text("errors", "How each true category is recorded (%)", long = TRUE, help = "One line for each true category, in the same order. Give the percentage recorded in each category; every line adds up to 100. For example 90, 10, 0."), p_text("errors0", "For controls, if different (optional)", long = TRUE, required = FALSE), p_num("ref", "Reference category: line number", 1, min = 1)),
  fn = function(p, df) {
    x <- typed(p$rows, c("cases", "controls"), "category", min_rows = 2, what = "table of counts"); k <- nrow(x$d); if (any(x$d[, 2:3] < 0)) fail("Counts cannot be negative."); if (p$ref > k) fail("The reference line does not exist.")
    mat <- function(t, w) { m <- as.matrix(typed(t, paste0("c", seq_len(k)), NULL, min_rows = k, what = w)$d); if (nrow(m) != k) fail(sprintf("The %s needs %d lines.", w, k)); if (any(abs(rowSums(m) - 100) > 0.01) || any(m < 0)) fail(sprintf("Every line of the %s must add up to 100.", w)); unname(m) }
    m1 <- mat(p$errors, "table of errors"); m0 <- if (has(p$errors0) && nzchar(trimws(p$errors0))) mat(p$errors0, "table of errors for controls") else m1; fix <- startsWith(p$way, "correct"); if (fix && min(abs(det(m1 / 100)), abs(det(m0 / 100))) < 1e-6) fail("With these errors the recorded categories say nothing about the true ones, so the counts cannot be corrected.")
    code <- paste0(x$code, fill(r"---(

P1 <- matrix({{m1}}, {{k}}, byrow = TRUE) / 100        # rows: true category; columns: recorded category (cases)
P0 <- matrix({{m0}}, {{k}}, byrow = TRUE) / 100        # controls
{{do}}
or <- function(a, b) (a / a[{{ref}}]) / (b / b[{{ref}}])
before <- or(d$cases, d$controls); after <- or(new1, new0)
)---", m1 = lit(as.vector(t(m1))), m0 = lit(as.vector(t(m0))), k = k, ref = as.integer(p$ref), do = if (fix) "new1 <- drop(solve(t(P1), d$cases)); new0 <- drop(solve(t(P0), d$controls))        # undo the errors" else "new1 <- drop(d$cases %*% P1); new0 <- drop(d$controls %*% P0)                        # apply the errors"))
    e <- run_code(code); a <- if (fix) c("recorded", "corrected") else c("true", "recorded"); t <- data.frame(x$d$category, x$d$cases, x$d$controls, e$new1, e$new0, e$before, e$after); names(t) <- c("category", paste("cases,", a[1]), paste("controls,", a[1]), paste("cases,", a[2]), paste("controls,", a[2]), paste("odds ratio,", a[1]), paste("odds ratio,", a[2])); odd <- !is.finite(c(e$before, e$after)); for (i in 6:7) t[[i]] <- ifelse(is.finite(t[[i]]), t[[i]], NA); neg <- any(c(e$new1, e$new0) < 0)
    if (neg) t[[7]] <- NA; same <- identical(m1, m0)
    res(tbl(t, if (fix) "Before and after correction" else "Before and after the errors", if (any(odd)) "An empty odds ratio cannot be calculated: a count is zero.", digits = 2), code = code, review = list(if (neg) finding("issue", "These errors do not fit the data", "The correction gives a negative count. At least one error percentage is too high for this table."), if (same) finding("info", "Equal errors do not always weaken an association", "With more than two levels, the odds ratio of a middle level can move away from 1, or past it, even when cases and controls have the same errors."), if (fix) finding("info", "No interval is given", "The usual interval after a correction would be too narrow, because the error percentages are uncertain as well. Try a range of values.")),
        interpretation = if (neg) "The error percentages are not compatible with this table." else if (!all(is.finite(c(e$before, e$after)[c(0, k) + (if (p$ref == k) 1 else k)]))) "The odds ratio cannot be calculated, because a count is zero." else sprintf("%s: %s odds ratio %.2f, %s %.2f.", x$d$category[if (p$ref == k) 1 else k], a[1], e$before[if (p$ref == k) 1 else k], a[2], e$after[if (p$ref == k) 1 else k]))
  })

register("bias.prevalence", "Bias", "Prevalence or rates corrected for test errors", group = "Quantitative bias analysis", data = FALSE,
  desc = "Turns the share of positive tests into the share who truly have the condition, or corrects two rates for missed and false cases.",
  validated = "Rogan and Gladen (1978); agrees with epiR::epi.prev. When the size of the test study is given, the limits are those of Lang and Reiczigel (2014). Rates as in Modern Epidemiology, ch. 19.",
  assumptions = "Sensitivity and specificity are those of the people tested here.",
  params = list(p_choice("kind", "Correct", c("a prevalence", "two rates")), only_if(p_num("pos", "Positive tests", min = 0), "kind", "a prevalence"), only_if(p_num("n", "People tested", min = 1), "kind", "a prevalence"),
                only_if(p_num("r1", "Observed rate, exposed (per 1,000)", min = 0), "kind", "two rates"), only_if(p_num("r0", "Observed rate, unexposed (per 1,000)", min = 0), "kind", "two rates"), p_num("se", "Sensitivity (%)", min = 0.1, max = 100), only_if(p_num("sp", "Specificity (%)", min = 0, max = 100), "kind", "a prevalence"),
                only_if(p_num("fp", "False cases per 1,000 person-years", 0, min = 0), "kind", "two rates"), only_if(p_num("nse", "Sick people tested (optional)", min = 1, required = FALSE, help = "The number in whom sensitivity was measured."), "kind", "a prevalence"), only_if(p_num("nsp", "Healthy people tested (optional)", min = 1, required = FALSE, help = "The number in whom specificity was measured."), "kind", "a prevalence")),
  fn = function(p, df) {
    if (p$kind == "two rates") {
      if (min(p$r1, p$r0) <= p$fp) fail("The false cases alone are more than one of the observed rates."); code <- fill("observed <- c({{a}}, {{b}}); se <- {{se}} / 100; false <- {{fp}}\ntrue <- (observed - false) / se                 # observed = sensitivity x true rate + false cases", a = p$r1, b = p$r0, se = p$se, fp = p$fp); e <- run_code(code)
      f <- function(r) c(r, r[1] / r[2], r[1] - r[2]); return(res(tbl(data.frame(measure = c("Rate, exposed (per 1,000)", "Rate, unexposed (per 1,000)", "Rate ratio", "Rate difference (per 1,000)"), observed = f(e$observed), corrected = f(e$true)), "Rates"), code = code, review = list(finding("info", "Missed cases and false cases do different harm", "Missing the same share of cases in both groups leaves the ratio alone and shrinks the difference. False cases shrink the ratio and leave the difference alone.")), interpretation = sprintf("The rate ratio changes from %.2f to %.2f.", e$observed[1] / e$observed[2], e$true[1] / e$true[2])))
    }
    whole(p$pos, p$n); if (p$pos > p$n) fail("There cannot be more positive tests than people."); if (p$se + p$sp <= 100) fail("Sensitivity and specificity must add up to more than 100%."); known <- !(has(p$nse) || has(p$nsp)); if (!known) whole(p$nse, p$nsp); if (any(c(p$nse, p$nsp) < 5)) fail("A test measured in fewer than 5 people says too little about its errors. Leave the number empty to take sensitivity and specificity as known, or use a larger study of the test.")
    part <- function(s, n) if (has(n)) sprintf("%s2 <- (%s * %s + 1) / (%s + 2); v_%s <- %s2 * (1 - %s2) / %s", s, n, s, n, s, s, s, n) else sprintf("%s2 <- %s; v_%s <- 0", s, s, s)
    code <- fill(r"---(
apparent <- {{pos}} / {{n}}; se <- {{se}} / 100; sp <- {{sp}} / 100; J <- se + sp - 1
true <- (apparent + sp - 1) / J                                             # Rogan and Gladen
{{limits}}
at <- true; ppv <- se * at / (se * at + (1 - sp) * (1 - at)); npv <- sp * (1 - at) / (sp * (1 - at) + (1 - se) * at)
)---", pos = p$pos, n = p$n, se = p$se, sp = p$sp, limits = if (known) fill("limits <- (prop.test({{pos}}, {{n}}, correct = FALSE)$conf.int + sp - 1) / J   # Wilson limits, corrected in the same way", pos = p$pos, n = p$n) else fill(r"---(
# Limits of Lang and Reiczigel (2014). They also count the chance error of sensitivity and specificity, and keep their width when a share is 0 or 100%
z <- 1.96; n2 <- {{n}} + z^2; p2 <- ({{pos}} + z^2 / 2) / n2
{{a}}
{{b}}
J2 <- se2 + sp2 - 1; true2 <- (p2 + sp2 - 1) / J2; shift <- 2 * z^2 * (true2 * v_se - (1 - true2) * v_sp)
limits <- true2 + shift + c(-1, 1) * z * sqrt(p2 * (1 - p2) / n2 + true2^2 * v_se + (1 - true2)^2 * v_sp) / J2
)---", pos = p$pos, n = p$n, a = part("se", p$nse), b = part("sp", p$nsp))); e <- run_code(code); if (!known && e$J2 <= 0) fail("The study of the test is too small: its sensitivity and specificity could be no better than chance. The prevalence cannot be corrected with them."); cl <- function(v) 100 * pmin(1, pmax(0, v)); lim <- cl(e$limits); w <- as.numeric(stats::prop.test(p$pos, p$n, correct = FALSE)$conf.int)
    res(tbl(data.frame(measure = c("Share of positive tests (%)", "True prevalence (%)"), estimate = c(100 * e$apparent, cl(e$true)), lower = c(100 * w[1], lim[1]), upper = c(100 * w[2], lim[2])), "Prevalence", if (known) "The interval treats sensitivity and specificity as known." else sprintf("The interval includes the uncertainty of %s (Lang and Reiczigel).", if (!has(p$nsp)) "the sensitivity, and treats the specificity as known" else if (!has(p$nse)) "the specificity, and treats the sensitivity as known" else "the test")), if (e$true > 0 && e$true < 1) tbl(data.frame(measure = c("Positive tests that are right (%)", "Negative tests that are right (%)"), value = 100 * c(e$ppv, e$npv)), "At this prevalence", digits = 1), code = code,
      review = list(if (e$true < 0) finding("issue", "Fewer positives than false positives alone would give", "The specificity must be higher than the figure you typed, or the prevalence is close to zero."), if (e$true > 1) finding("issue", "More positives than the test can explain", "The sensitivity must be higher than the figure you typed."), if (known) finding("info", "Accuracy is treated as exact", "If sensitivity and specificity come from a small study, type its size to widen the interval."), if (e$apparent < 2 * (1 - p$sp / 100)) finding("warn", "Specificity decides this result", "False positives make up a large part of all positives. A change of one point in specificity matters more than the sample size.")),
      interpretation = sprintf("%.1f%% test positive; the true prevalence is about %.1f%% (95%% CI %.1f%% to %.1f%%).", 100 * e$apparent, cl(e$true), lim[1], lim[2]))
  })

register("bias.multiple", "Bias", "Several biases at once (Monte Carlo)", group = "Quantitative bias analysis", data = FALSE, stochastic = TRUE,
  desc = "Puts misclassification, selection and an unmeasured confounder into one analysis. You give a plausible range for each; the result shows how far the estimate moves and how uncertain it is once these are counted.",
  validated = "Modern Epidemiology, ch. 19: occupational resins and lung cancer. Confounding alone: median 1.77, limits 1.25 to 2.50.",
  assumptions = "The ranges express what you believe about each bias. Biases act in this order: confounding first, then selection, then misclassification; they are undone in reverse.",
  params = list(p_num("a", "Exposed cases", min = 0), p_num("b", "Unexposed cases", min = 0), p_num("c", "Exposed controls", min = 0), p_num("d", "Unexposed controls", min = 0),
                p_bool("mis", "Exposure was misclassified"), only_if(p_text("se1", "Sensitivity in cases (%)", "80, 85, 95, 100", help = "One number is fixed. Two give a flat range, three a peak, four a plateau: lowest, likely from, likely to, highest."), "mis", TRUE), only_if(p_text("sp1", "Specificity in cases (%)", "90, 95, 98, 100"), "mis", TRUE), only_if(p_text("se0", "Sensitivity in controls (%)", help = "Empty: as in cases."), "mis", TRUE), only_if(p_text("sp0", "Specificity in controls (%)", help = "Empty: as in cases."), "mis", TRUE), only_if(p_num("cor", "Link between cases and controls (0 to 1)", 0.8, min = 0, max = 1, help = "1 means that a high value in cases always goes with a high value in controls."), "mis", TRUE),
                p_bool("sel", "Selection was biased"), only_if(p_text("sf", "Selection odds ratio", "0.8, 0.9, 1.1, 1.25", help = "Compares the chance of being in the study."), "sel", TRUE),
                p_bool("conf", "A confounder was not measured"), only_if(p_text("p1", "Confounder in the exposed (%)", "40, 70"), "conf", TRUE), only_if(p_text("p0", "Confounder in the unexposed (%)", "40, 70"), "conf", TRUE), only_if(p_num("rl", "Odds ratio with disease: probably above", 5, min = 0.001, help = "For the confounder and the disease."), "conf", TRUE), only_if(p_num("ru", "and probably below (95% range)", 15, min = 0.001), "conf", TRUE), p_num("n", "Number of draws", 50000, min = 1000, max = 500000)),
  fn = function(p, df) {
    whole(p$a, p$b, p$c, p$d); if (min(p$a, p$b, p$c, p$d) == 0) fail("Every cell of the table needs at least one person."); if (!any(isTRUE(p$mis), isTRUE(p$sel), isTRUE(p$conf))) fail("Tick at least one bias.")
    code <- paste0(fill("a <- {{a}}; b <- {{b}}; c <- {{c}}; d <- {{d}}; n <- {{n}}\nobserved <- a * d / (b * c); se <- sqrt(1 / a + 1 / b + 1 / c + 1 / d)", a = p$a, b = p$b, c = p$c, d = p$d, n = format(p$n, scientific = FALSE)), "\n", .draw_code, "steps <- list(); or <- rep(observed, n); keep <- rep(TRUE, n)")
    if (isTRUE(p$mis)) { s1 <- .spread(p$se1, "Sensitivity in cases"); q1 <- .spread(p$sp1, "Specificity in cases"); s0 <- if (has(p$se0)) .spread(p$se0, "Sensitivity in controls") else s1; q0 <- if (has(p$sp0)) .spread(p$sp0, "Specificity in controls") else q1
      code <- paste0(code, "\n", fill(r"---(
# 1. Misclassification. Two uniform numbers with rank correlation, so that cases and controls have similar errors
pair <- function() { z <- rnorm(n); r <- 2 * sin(pi * {{r}} / 6); list(pnorm(z), pnorm(r * z + sqrt(1 - r^2) * rnorm(n))) }
u <- pair(); se1 <- draw({{s1}}, u[[1]]) / 100; se0 <- draw({{s0}}, u[[2]]) / 100
u <- pair(); sp1 <- draw({{q1}}, u[[1]]) / 100; sp0 <- draw({{q0}}, u[[2]]) / 100
A <- (a - (1 - sp1) * (a + b)) / (se1 + sp1 - 1); C <- (c - (1 - sp0) * (c + d)) / (se0 + sp0 - 1); B <- a + b - A; D <- c + d - C
keep <- A > 0 & B > 0 & C > 0 & D > 0 & se1 + sp1 > 1 & se0 + sp0 > 1           # draws that cannot have produced this table
or <- ifelse(keep, A * D / (B * C), NA); steps[["Misclassification"]] <- or
)---", r = p$cor, s1 = lit(s1), s0 = lit(s0), q1 = lit(q1), q0 = lit(q0))) }
    if (isTRUE(p$sel)) code <- paste0(code, "\n", fill("# 2. Selection: divide by the selection odds ratio\nor <- or / draw({{s}}, runif(n)); steps[[\"Selection\"]] <- or", s = lit({ s <- .spread(p$sf, "Selection odds ratio", 0, Inf); if (s[1] <= 0) fail("Selection odds ratios must be above zero."); s })))
    if (isTRUE(p$conf)) { if (p$ru < p$rl) fail("The upper value for the confounder must be above the lower one."); code <- paste0(code, "\n", fill(r"---(
# 3. Confounding: divide by the ratio that the confounder alone would produce
p1 <- draw({{p1}}, runif(n)) / 100; p0 <- draw({{p0}}, runif(n)) / 100; rd <- exp(rnorm(n, (log({{l}}) + log({{u}})) / 2, (log({{u}}) - log({{l}})) / (2 * qnorm(0.975))))
or <- or / ((p1 * rd + 1 - p1) / (p0 * rd + 1 - p0)); steps[["Confounding"]] <- or
)---", p1 = lit(.spread(p$p1, "Confounder in the exposed")), p0 = lit(.spread(p$p0, "Confounder in the unexposed")), l = p$rl, u = p$ru)) }
    code <- paste0(code, "\n", "total <- or * exp(rnorm(n, 0, se))                                   # add random error\nq <- function(x) quantile(x, c(0.5, 0.025, 0.975), na.rm = TRUE, names = FALSE)"); e <- run_code(code); if (mean(e$keep) < 0.01) fail("Almost none of these error percentages could have produced your table. Raise sensitivity or specificity.")
    nm <- names(e$steps); r <- rbind(c(e$observed, e$observed * exp(-1.96 * e$se), e$observed * exp(1.96 * e$se)), t(vapply(e$steps, e$q, numeric(3)))); lab <- c("As observed (random error only)", if (length(nm) == 1) paste(nm, "undone") else c(paste(nm[1], "undone"), paste("and then", tolower(nm[-1])))); r <- rbind(r, e$q(e$total)); lab <- c(lab, "All biases and random error"); t <- data.frame(analysis = lab, `odds ratio (median)` = r[, 1], `lower (2.5%)` = r[, 2], `upper (97.5%)` = r[, 3], check.names = FALSE); v <- e$total[!is.na(e$total)]
    res(tbl(t, "Step by step"), plt({ x <- log(v); lo <- stats::quantile(x, c(0.001, 0.999)); dn <- stats::density(x, from = lo[1], to = lo[2]); xs <- dn$x; g <- rbind(data.frame(x = exp(xs), y = dn$y, w = "with biases"), data.frame(x = exp(xs), y = stats::dnorm(xs, log(e$observed), e$se), w = "random error only")); ggplot2::ggplot(g, ggplot2::aes(.data$x, .data$y, colour = .data$w)) + ggplot2::geom_vline(xintercept = 1, linetype = 2, colour = "grey55") + ggplot2::geom_line(linewidth = 1) + ggplot2::scale_x_log10() + ggplot2::scale_colour_manual(values = c("with biases" = PAL[2], "random error only" = PAL[1]), name = NULL) + ggplot2::labs(x = "Odds ratio", y = "Density") + theme_epi() }, "The odds ratio before and after"), tbl(data.frame(measure = c("Interval width, ratio of limits: as observed", "Interval width, ratio of limits: with biases", "Draws with an odds ratio above 1 (%)"), value = c(r[1, 3] / r[1, 2], utils::tail(r[, 3], 1) / utils::tail(r[, 2], 1), 100 * mean(v > 1))), "What it adds"), code = code,
        review = list(finding("info", "The answer is only as good as the ranges", "They are judgements. Say where each came from, and show how the result changes with other ranges."), if (mean(!e$keep) > 0.05) finding("warn", "Some draws do not fit the table", sprintf("%.0f%% of the draws would have needed negative counts and were dropped. The data rule out part of your range for sensitivity or specificity.", 100 * mean(!e$keep)))),
        interpretation = sprintf("The observed odds ratio is %.2f. Allowing for these biases and chance it is %.2f, with 95%% of draws between %.2f and %.2f.", e$observed, utils::tail(r[, 1], 1), utils::tail(r[, 2], 1), utils::tail(r[, 3], 1)))
  })

register("bias.measurement", "Bias", "Measurement error in a numeric exposure (regression calibration)", group = "Quantitative bias analysis",
  desc = "Random error in an exposure flattens its association with disease. Uses a better measurement, or a repeat, in some or all people to estimate how much, and corrects the slope.",
  validated = "Modern Epidemiology, ch. 19 on regression calibration; simulated data with a known slope are recovered. Standard error by the delta method (Rosner, Willett and Spiegelman 1989).",
  assumptions = "The second measure is right on average and its errors are unrelated to those of the first and to the outcome. For odds ratios, the effect is not very large or the outcome is uncommon.",
  params = list(p_var("outcome", "Outcome"), p_level("event", "Category that counts as the event", of = "outcome", help = "For a yes/no outcome."), p_var("w", "Exposure as measured in everyone", kind = "numeric"), p_var("x", "Better measure, or a repeat", kind = "numeric", help = "Some people may lack it."), p_var("covs", "Adjust for (optional)", multiple = TRUE, required = FALSE), p_num("unit", "Show the effect of an increase of", 1)),
  fn = function(p, df) {
    y <- df[[p$outcome]]; bin <- has(p$event) || !is.numeric(y) || all(stats::na.omit(y) %in% 0:1); vars <- c(p$outcome, p$w, unlist(p$covs)); if (p$x %in% vars || anyDuplicated(vars)) fail("A variable cannot play two parts."); if (p$unit == 0) fail("The increase in the exposure cannot be 0."); cc <- cc_note(df, vars); r <- if (length(unlist(p$covs))) paste0(" + ", rhs(p$covs)) else ""
    code <- fill(r"---(
d <- droplevels(df[complete.cases(df[, {{vars}}, drop = FALSE]), ])
d$.y <- {{y}}; d$.w <- d${{w}}; d$.x <- d${{x}}
fit <- glm(.y ~ .w{{r}}, family = {{fam}}, data = d)
calibration <- lm(.x ~ .w{{r}}, data = d)                          # uses the people who have both measures
b <- coef(fit)[[".w"]]; vb <- vcov(fit)[".w", ".w"]; k <- coef(calibration)[[".w"]]; vk <- vcov(calibration)[".w", ".w"]
corrected <- b / k; se <- sqrt(vb / k^2 + b^2 * vk / k^4)
crit <- {{crit}}; slope <- k + c(0, -1, 1) * qt(0.975, df.residual(calibration)) * sqrt(vk)      # 95% limits: estimate and crit standard errors on each side
)---", vars = qv(vars), y = if (bin) sprintf("as.integer(as.character(d$%s) == %s)", bt(p$outcome), q(ev <- pick_level(y, p$event))) else paste0("d$", bt(p$outcome)), w = bt(p$w), x = bt(p$x), r = r, fam = if (bin) "binomial" else "gaussian", crit = if (bin) "1.96" else "qt(0.975, df.residual(fit))"); e <- run_code(code, df); nv <- length(stats::residuals(e$calibration)); if (nv < 10) fail("At least 10 people need both measures."); if (e$k <= 0) fail("The two measures do not go together, so the error cannot be corrected.")
    tr <- if (bin) function(v) exp(v * p$unit) else function(v) v * p$unit; f <- function(l, b, s) data.frame(analysis = l, v = tr(b), lower = min(tr(b - e$crit * s), tr(b + e$crit * s)), upper = max(tr(b - e$crit * s), tr(b + e$crit * s))); t <- rbind(f("As measured", e$b, sqrt(e$vb)), f("Corrected for measurement error", e$corrected, e$se)); names(t)[2] <- sprintf("%s per %s", if (bin) "odds ratio" else "difference in mean", fmt_n(p$unit)); fp <- t; names(fp)[1:2] <- c("label", "est"); kl <- e$slope
    res(txt(paste(if (bin) sprintf("Event: %s = %s.", p$outcome, ev), sprintf("%d people in the main analysis, %d with the second measure.", nrow(e$d), nv), cc$note)), tbl(t, "Effect of the exposure"), plt(forest_plot(fp, null = if (bin) 1 else 0, log = bin, xlab = names(t)[2]), "Before and after", h = 2.3), tbl(data.frame(measure = "Calibration slope", estimate = kl[1], lower = kl[2], upper = kl[3]), "How much signal is in the measurement", "The true difference for each unit of measured difference. 1 means no flattening. 0.5 means that the slope is cut in half."), code = code,
        review = list(missing_finding(cc), if (kl[1] < 0.4) finding("warn", "Most of the variation is error", "The correction is large and leans on the calibration study. Small faults in it are magnified."), if (kl[1] > 1.02) finding("info", "The slope is above 1", "The second measure varies more than the first explains, for example because of a different scale. Check that both use the same unit."), finding("info", "Only random error is handled", "If people with the disease report their exposure differently, this correction does not help."), if (nv < 50) finding("warn", "Small calibration group", sprintf("Only %d people have both measures.", nv))),
        interpretation = sprintf("The %s changes from %.2f to %.2f (95%% CI %.2f to %.2f) after correction.", names(t)[2], t[1, 2], t[2, 2], t[2, 3], t[2, 4]))
  })

register("bias.attenuate", "Bias", "Measurement error calculator (attenuation)", group = "Quantitative bias analysis", data = FALSE,
  desc = "What random error does to a published slope, ratio or correlation, given the reliability of the measurement, and how much larger a study it needs.",
  validated = "Classical formulas (Szklo and Nieto, ch. 8, Modern Epidemiology, ch. 9): observed slope = true slope x reliability.",
  assumptions = "Error is random, with the same size for everyone, and unrelated to the outcome.",
  params = list(p_choice("kind", "Result to correct", c("ratio (OR, RR, HR)", "slope or difference", "correlation")), p_num("est", "Estimate"), p_num("lower", "Lower limit (optional)", required = FALSE), p_num("upper", "Upper limit (optional)", required = FALSE), p_num("rel", "Reliability of the exposure measure", min = 0.01, max = 1, help = "The intraclass correlation, from 0 to 1."), only_if(p_num("rely", "Reliability of the outcome measure", 1, min = 0.01, max = 1), "kind", "correlation")),
  fn = function(p, df) {
    ra <- startsWith(p$kind, "ratio"); co <- p$kind == "correlation"; x <- c(p$est, p$lower %||% NA, p$upper %||% NA); if (ra && any(x <= 0, na.rm = TRUE)) fail("A ratio must be above zero."); if (co && any(abs(x) > 1, na.rm = TRUE)) fail("A correlation must be between -1 and 1."); if (any(c(x[2] > x[1], x[3] < x[1], x[2] >= x[3]), na.rm = TRUE)) fail("The estimate must lie between its limits, with the lower limit first.")
    code <- sprintf("observed <- %s; reliability <- %s\n%s", lit(x), p$rel, if (ra) "corrected <- exp(log(observed) / reliability)" else if (co) sprintf("corrected <- observed / sqrt(reliability * %s)", p$rely) else "corrected <- observed / reliability"); code <- paste0(code, "\nlarger <- 1 / ", if (co) sprintf("(reliability * %s)", p$rely) else "reliability", "                    # sample size needed, against a perfect measure\nr <- seq(0.2, 1, 0.01); true <- corrected[1]"); e <- run_code(code)
    cur <- data.frame(r = e$r, y = if (ra) exp(log(e$true) * e$r) else if (co) e$true * sqrt(e$r * p$rely) else e$true * e$r)
    res(tbl(data.frame(result = c("As observed", "Without measurement error"), estimate = c(e$observed[1], e$corrected[1]), lower = c(e$observed[2], e$corrected[2]), upper = c(e$observed[3], e$corrected[3])), "Correction", "The limits treat the reliability as known."), plt(ggplot2::ggplot(cur, ggplot2::aes(.data$r, .data$y)) + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::annotate("point", x = p$rel, y = x[1], colour = PAL[2], size = 3) + ggplot2::labs(x = "Reliability", y = "What a study would observe") + theme_epi(), "The same truth, seen with worse and worse measures"), tbl(data.frame(measure = "Study size needed, against a perfect measure (times)", value = e$larger), "Cost of the error"), code = code,
      review = list(if (co && abs(e$corrected[1]) > 1) finding("issue", "Correlation above 1", "The reliabilities are too low for this correlation, or errors of the two measures are related."), finding("info", "Adjusted estimates need more", "With other variables in the model the right figure is lower than the plain reliability. If you have the data, use regression calibration.")), interpretation = sprintf("Without measurement error the result would be about %.2f instead of %.2f.", e$corrected[1], x[1]))
  })

register("bias.rtm", "Bias", "Regression to the mean", group = "Quantitative bias analysis", data = FALSE,
  desc = "People chosen because a measurement was high will be lower next time, treatment or not. Works out how much of a change is due to this.",
  validated = "Gardner and Heady (1973) formula; checked by simulation. Szklo and Nieto, ch. 8.",
  assumptions = "The measurement follows a normal distribution and nothing else changed.",
  params = list(p_num("mean", "Mean in the whole population"), p_num("sd", "Standard deviation of one measurement", min = 0.000001), p_num("r", "Correlation between two measurements", min = 0, max = 1, help = "Of the same person."), p_choice("side", "People were chosen when the measurement was", c("above a value", "below a value")), p_num("cut", "That value"), p_num("k", "Number of measurements averaged", 1, min = 1, max = 10, help = "From 1 to 10."), p_num("change", "Change observed in the study (optional)", required = FALSE)),
  fn = function(p, df) {
    whole(p$k, .what = "The number of measurements"); if (p$k < 1 || p$k > 10) fail("The number of measurements averaged must be from 1 to 10.")
    code <- fill(r"---(
mean <- {{m}}; sd <- {{sd}}; r <- {{r}}; cut <- {{c}}; side <- {{s}}; k <- 1:10      # k: measurements averaged
sd_k <- sd * sqrt((1 + (k - 1) * r) / k)                                    # spread of an average of k
z <- side * (cut - mean) / sd_k; chosen <- pnorm(-z); far <- dnorm(z) / chosen     # share chosen; how far their mean lies beyond
start <- mean + side * sd_k * far; later <- mean + side * sd^2 * r / sd_k * far
change <- later - start
)---", m = p$mean, sd = p$sd, r = p$r, c = p$cut, s = if (startsWith(p$side, "above")) 1 else -1); e <- run_code(code); if (e$chosen[1] < 1e-8) fail("Almost nobody would be chosen with this value."); i <- p$k
    t <- data.frame(measure = c("People chosen (%)", "Their mean when chosen", "Their expected mean next time, with no treatment", "Change from regression to the mean", if (has(p$change)) c("Change observed", "Change left for other reasons")), value = c(100 * e$chosen[i], e$start[i], e$later[i], e$change[i], if (has(p$change)) c(p$change, p$change - e$change[i])))
    res(tbl(t, "Expected without any effect"), tbl(data.frame(`measurements averaged` = e$k, `expected change` = e$change, check.names = FALSE), "Repeating the first measurement helps"), code = code, review = list(finding("info", "A control group settles it", "Untreated people chosen in the same way show the same drift. The difference between the groups is the effect of treatment.")), interpretation = sprintf("With no treatment at all, the mean of the chosen group would move by %.2f.%s", e$change[i], if (has(p$change)) sprintf(" The observed change was %s, so about %.2f is left to explain.", fmt_n(p$change), p$change - e$change[i]) else ""))
  })

register("bias.negcontrol", "Bias", "Negative controls and calibration", group = "Robustness", data = FALSE,
  desc = "A negative control is an outcome or exposure that cannot be affected. If it shows an association, that is bias. Uses one or more of them to test for bias and to correct the main result.",
  validated = "With one control: ratio of the two ratios. With several: empirical calibration (Schuemie et al. 2014), here with restricted maximum likelihood and limits from the t distribution, which keep 95% coverage with few controls in simulated data. Szklo and Nieto, ch. 5.",
  assumptions = "The bias in the negative controls is like the bias in the main result, and the true ratio of every control is 1.",
  params = list(p_num("est", "Main result (ratio)", min = 0), p_num("lower", "Lower 95% limit", min = 0), p_num("upper", "Upper 95% limit", min = 0), p_table("rows", "Negative controls", "name, ratio, lower 95% limit, upper 95% limit")),
  fn = function(p, df) {
    x <- typed(p$rows, c("ratio", "lower", "upper"), "control", what = "table of negative controls"); d <- x$d; ok <- function(a, b, c) a > 0 && a < b && b < c; if (!ok(p$lower, p$est, p$upper)) fail("The main result must lie between its limits, all above zero."); if (!all(mapply(ok, d$lower, d$ratio, d$upper))) fail("Every negative control must lie between its two limits, all above zero.")
    code <- paste0(x$code, fill(r"---(

main <- log({{est}}); s_main <- (log({{hi}}) - log({{lo}})) / (2 * qnorm(0.975))
y <- log(d$ratio); s <- (log(d$upper) - log(d$lower)) / (2 * qnorm(0.975)); d$p <- 2 * pnorm(-abs(y / s)); k <- length(y)
if (k == 1) { bias <- y; spread <- 0; v <- s^2 } else {
  # Bias varies between controls: normal with this mean and spread, fitted by restricted maximum likelihood (REML)
  nll <- function(t) { w <- s^2 + t^2; m <- sum(y / w) / sum(1 / w); -sum(dnorm(y, m, sqrt(w), log = TRUE)) + 0.5 * log(sum(1 / w)) }
  spread <- optimize(nll, c(0, 5), tol = 1e-8)$minimum; if (nll(0) <= nll(spread)) spread <- 0
  w <- 1 / (s^2 + spread^2); bias <- sum(w * y) / sum(w); v <- 1 / sum(w) }
corrected <- main - bias; se <- sqrt(s_main^2 + spread^2 + v)
free <- if (k == 1) Inf else k - 1                            # t distribution: few controls say little about the spread
)---", est = p$est, hi = p$upper, lo = p$lower)); e <- run_code(code); f <- function(l, b, s, free = e$free) data.frame(result = l, ratio = exp(b), lower = exp(b - stats::qt(0.975, free) * s), upper = exp(b + stats::qt(0.975, free) * s), p = 2 * stats::pt(-abs(b / s), free)); t <- rbind(f("Main result", e$main, e$s_main, Inf), f("Bias seen in the negative controls", e$bias, sqrt(e$v)), f("Main result, corrected", e$corrected, e$se)); fp <- rbind(data.frame(label = d$control, est = d$ratio, lower = d$lower, upper = d$upper), data.frame(label = c("Main result", "Main result, corrected"), est = t$ratio[c(1, 3)], lower = t$lower[c(1, 3)], upper = t$upper[c(1, 3)])); bad <- sum(e$d$p < 0.05)
    res(tbl(t, "Correction"), tbl(data.frame(control = d$control, ratio = d$ratio, lower = d$lower, upper = d$upper, p = e$d$p), "Negative controls", if (e$k > 1) sprintf("Spread of the bias between controls (SD of the log ratio): %.3f.", e$spread)), plt(forest_plot(fp, xlab = "Ratio", highlight = c("Main result", "Main result, corrected")), "Negative controls and the main result", h = max(2.8, 1.3 + 0.3 * nrow(fp))), code = code,
      review = list(if (if (e$k == 1) bad == 1 else bad > max(1, 0.1 * e$k)) finding("warn", "The negative controls show bias", if (e$k == 1) "The control differs from 1 by more than chance. The main result is likely to be biased too." else sprintf("%d of %d controls differ from 1 by more than chance. The main result is likely to be biased too.", bad, e$k)), if (e$k == 1) finding("warn", "One control", "Dividing by a single control assumes exactly the same bias in both. Use it as a warning light first and as a correction second."), if (e$k > 1 && e$k < 10) finding(if (e$k < 5) "warn" else "info", "Few controls", "The spread of the bias is poorly known with fewer than about 10 controls. The interval after correction allows for this, so it can be very wide."), finding("info", "No association proves little", "A clean negative control rules out only the biases that it shares with the main result.")),
      interpretation = sprintf("Corrected for the bias in the negative controls, the ratio is %.2f (95%% CI %.2f to %.2f) instead of %.2f.", t$ratio[3], t$lower[3], t$upper[3], p$est))
  })
