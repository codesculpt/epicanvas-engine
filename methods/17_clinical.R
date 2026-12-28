# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Tests used together, agreement from a table, repeated measurements, and trials with their usual complications.

register("clin.sequential", "Clinical", "Two tests together (in sequence or side by side)", group = "Diagnostic accuracy", data = FALSE,
  desc = "Sensitivity, specificity and predictive values of a programme that uses two tests: a positive needs both, or either one is enough.",
  validated = "Szklo and Nieto, ch. 8: 0.85 and 0.70 then 0.93 and 0.98 give 0.79 and 0.99. Gordis, ch. 5: 70% and 80% then 90% and 90% give 63% and 98%; side by side 98% and 54%.",
  assumptions = "Given the disease, the results of the two tests are independent, unless you give a correlation.",
  params = list(p_num("se1", "First test: sensitivity (%)", min = 0, max = 100), p_num("sp1", "First test: specificity (%)", min = 0, max = 100), p_num("se2", "Second test: sensitivity (%)", min = 0, max = 100), p_num("sp2", "Second test: specificity (%)", min = 0, max = 100),
                p_num("prev", "Prevalence (%)", min = 0, max = 100), p_num("n", "People tested", 10000, min = 1), p_num("rho", "Correlation of the two results", 0, min = 0, max = 1, help = "In people of the same disease state. 0 means independent.")),
  fn = function(p, df) {
    code <- fill(r"---(
se <- c({{se1}}, {{se2}}) / 100; sp <- c({{sp1}}, {{sp2}}) / 100; prev <- {{prev}} / 100; n <- {{n}}; rho <- {{rho}}
# Chance that both tests are positive in the sick, and that both are negative in the healthy; correlation adds to the product
both <- function(x) min(prod(x) + rho * sqrt(prod(x * (1 - x))), min(x))
plans <- data.frame(plan = c("First test alone", "Second test alone", "In sequence: positive if both are", "Side by side: positive if either is"),
                    se = c(se, both(se), sum(se) - both(se)), sp = c(sp, sum(sp) - both(sp), both(sp)))
plans$tp <- n * prev * plans$se; plans$fn <- n * prev - plans$tp; plans$tn <- n * (1 - prev) * plans$sp; plans$fp <- n * (1 - prev) - plans$tn
plans$ppv <- plans$tp / (plans$tp + plans$fp); plans$npv <- plans$tn / (plans$tn + plans$fn)
second <- n * prev * se[1] + n * (1 - prev) * (1 - sp[1])       # people who need the second test when the tests are done in sequence
)---", se1 = p$se1, se2 = p$se2, sp1 = p$sp1, sp2 = p$sp2, prev = p$prev, n = p$n, rho = p$rho)
    e <- run_code(code); capped <- function(x) p$rho > 0 && prod(x) + p$rho * sqrt(prod(x * (1 - x))) > min(x) + 1e-9; cap <- c(if (capped(e$se)) "people with the disease", if (capped(e$sp)) "people without it"); o <- e$plans; a <- data.frame(plan = o$plan, `sensitivity (%)` = 100 * o$se, `specificity (%)` = 100 * o$sp, `positive predictive value (%)` = 100 * o$ppv, `negative predictive value (%)` = 100 * o$npv, check.names = FALSE)
    b <- data.frame(plan = o$plan, `sick, found` = o$tp, `sick, missed` = o$fn, `healthy, false alarm` = o$fp, `healthy, cleared` = o$tn, `second tests done` = c(0, NA, e$second, p$n), check.names = FALSE)
    res(tbl(a, "Accuracy of each plan", digits = 1), tbl(b, sprintf("What happens to %s people", format(p$n, big.mark = ",", scientific = FALSE)), digits = 0), code = code,
      review = list(if (p$rho == 0) finding("warn", "Independence is assumed", "Two tests that work in the same way tend to miss the same people. Then a second test adds less than shown here. Try a correlation above 0."), if (length(cap)) finding("warn", "The correlation was lowered", sprintf("Two tests with these accuracies cannot be correlated as strongly as %s in %s. The highest correlation that is possible was used there.", fmt_n(p$rho, 2), paste(cap, collapse = " and in "))), finding("info", "The order does not change accuracy, only the cost", "In sequence, only those positive on the first test get the second. Put the cheaper or safer test first.")),
      interpretation = sprintf("In sequence: sensitivity %.0f%%, specificity %.0f%%. Side by side: sensitivity %.0f%%, specificity %.0f%%.", 100 * o$se[3], 100 * o$sp[3], 100 * o$se[4], 100 * o$sp[4]))
  })

# Kappa with any weights. The standard error is the large-sample one for an interval (Fleiss, Cohen and Everitt, 1969).
.kappa_code <- r"---(
kappa_w <- function(tab, w) {
  n <- sum(tab); P <- tab / n; r <- rowSums(P); k <- colSums(P); po <- sum(w * P); pe <- sum(w * outer(r, k)); est <- (po - pe) / (1 - pe)
  m <- outer(drop(w %*% k), drop(r %*% w), "+")                    # mean weight of each row plus mean weight of each column
  c(est = est, se = sqrt(max(0, sum(P * (w - m * (1 - est))^2) - (est - pe * (1 - est))^2) / (n * (1 - pe)^2)),
    se0 = sqrt(max(0, sum(outer(r, k) * (w - m)^2) - pe^2) / (n * (1 - pe)^2)), po = po, pe = pe)      # se0: if there were no agreement, for the test
}
)---"
.kappa_weights <- function(kind, own) switch(kind, "none (exact agreement only)" = "(d == 0) * 1", "equal steps" = "1 - d / max(d)", "squared steps" = "1 - (d / max(d))^2", sprintf("matrix(%s[d + 1], nrow(d))", lit(own)))

register("clin.agreementcalc", "Clinical", "Agreement calculator (from a table)", group = "Agreement", data = FALSE,
  desc = "Type the cross-table of two raters or two methods. Gives kappa, weighted kappa with your own weights, agreement on positives, and tests of whether one rater scores higher.",
  validated = "Szklo and Nieto, ch. 8: kappa 0.547, 3 by 3 table 0.576, body mass index 0.75 and 0.82 weighted, positive agreement 49.7% and 33.1%. Gordis, ch. 5: 83.3%.",
  assumptions = "Every subject was rated once by each rater, and subjects are independent.",
  params = list(p_text("table", "Table of counts", long = TRUE, help = "One line for each category of the first rater, with the counts for the second rater separated by commas, in the same order."), p_text("labels", "Category names (optional)", help = "Separated by commas."), p_choice("weight", "Credit for near misses", c("none (exact agreement only)", "equal steps", "squared steps", "my own")), only_if(p_text("own", "Credit for 0, 1, 2 ... steps apart", "1, 0.5, 0"), "weight", "my own"), conf_param()),
  fn = function(p, df) {
    rows <- trimws(strsplit(p$table, "\n")[[1]]); rows <- rows[nzchar(rows)]; k <- length(rows); if (k < 2) fail("The table needs at least two lines."); m <- typed(p$table, paste0("c", seq_len(k)), NULL, min_rows = 2, what = "table"); whole(m$d); M <- as.matrix(m$d); if (sum(M) == 0) fail("The table is empty.")
    lab <- trimws(strsplit(p$labels %||% "", ",")[[1]]); if (length(lab) != k) { if (length(lab)) fail(sprintf("There are %d categories, and %d names.", k, length(lab))); lab <- if (k == 2) c("positive", "negative") else as.character(seq_len(k)) }; own <- num(strsplit(p$own %||% "", ",")[[1]]); if (p$weight == "my own" && (length(own) != k || anyNA(own) || own[1] != 1)) fail(sprintf("Give %d numbers for the credit, starting with 1.", k))
    code <- paste0(fill("tab <- matrix({{v}}, {{k}}, byrow = TRUE)\nd <- abs(row(tab) - col(tab))                               # steps apart", v = lit(as.vector(t(M))), k = k), "\n", .kappa_code, fill(r"---(
plain <- kappa_w(tab, (d == 0) * 1)
weighted <- kappa_w(tab, {{w}})
z <- qnorm(1 - (1 - {{conf}}) / 2); n <- sum(tab)
adjusted <- ({{k}} * plain[["po"]] - 1) / ({{k}} - 1)                 # kappa if every category were equally common
own <- 2 * diag(tab) / (rowSums(tab) + colSums(tab))         # agreement on each category
same <- diag(tab) / (rowSums(tab) + colSums(tab) - diag(tab))   # of all subjects put in it by either rater, share put in it by both
# Does one rater score higher? Marginal totals compared (Stuart-Maxwell; McNemar with two categories)
diffs <- rowSums(tab) - colSums(tab); S <- -(tab + t(tab)); diag(S) <- rowSums(tab) + colSums(tab) - 2 * diag(tab)
r <- qr(S)$rank                                              # one less than the categories, or fewer if some are never confused
marginal <- if (r > 0) c(chisq = drop(diffs %*% MASS::ginv(S) %*% diffs), df = r) else c(chisq = 0, df = 1)
)---", w = .kappa_weights(p$weight, own), conf = ci_pct(p), k = k)); e <- run_code(code)
    ro <- function(l, x) data.frame(measure = l, estimate = x[["est"]], SE = x[["se"]], lower = x[["est"]] - e$z * x[["se"]], upper = min(1, x[["est"]] + e$z * x[["se"]])); wt <- p$weight != "none (exact agreement only)"; t <- rbind(ro("Kappa", e$plain), if (wt) ro("Weighted kappa", e$weighted)); names(t)[4:5] <- ci_names(p); lone <- !is.finite(e$plain[["est"]])
    s <- data.frame(measure = c("Observed agreement (%)", if (wt) "Observed agreement with credit for near misses (%)", "Agreement expected by chance (%)", "Kappa if every category were equally common (PABAK)", if (k == 2) c("Difference between the raters in share positive (bias index)", "Imbalance of positives and negatives (prevalence index)")), value = c(100 * e$plain[["po"]], if (wt) 100 * e$weighted[["po"]], 100 * e$plain[["pe"]], e$adjusted, if (k == 2) c((M[1, 2] - M[2, 1]) / sum(M), (M[1, 1] - M[2, 2]) / sum(M))))
    u <- as.data.frame(M); names(u) <- lab; pv <- stats::pchisq(e$marginal[["chisq"]], e$marginal[["df"]], lower.tail = FALSE)
    res(tbl(cbind(`first \\ second` = lab, u), "Table"), tbl(t, "Agreement beyond chance"), tbl(s, "Other measures"), tbl(data.frame(category = lab, `agreement on it (%)` = 100 * e$own, `Chamberlain (%)` = 100 * e$same, check.names = FALSE), "Agreement category by category", "The first is the positive (or negative) agreement. The second is Chamberlain's measure.", digits = 1), tbl(data.frame(test = if (k == 2) "McNemar" else "Stuart-Maxwell", `chi-square` = e$marginal[["chisq"]], df = e$marginal[["df"]], p = pv, check.names = FALSE), "Do the raters use the categories equally often?"), code = code,
      review = list(if (lone) finding("warn", "Kappa cannot be worked out", "Both raters put everyone in the same category, so all their agreement could be chance. Report the percentage agreement only.") else if (max((rowSums(M) + colSums(M)) / (2 * sum(M))) > 0.85) finding("warn", "One category holds almost everyone", "Kappa is low in this situation even when raters agree well. Report agreement on each category too, and do not compare kappa with studies where the condition is more or less common."), if (pv < 0.05) finding("warn", "The raters differ systematically", "One uses some categories more often than the other. That can be fixed by training or by a correction, unlike random disagreement."), if (wt) finding("info", "Weights are a choice", "Decide on the weights before seeing the table, and report the unweighted kappa too.")),
      interpretation = if (lone) sprintf("The raters agree on %.1f%% of subjects. Kappa cannot be worked out, because everyone is in one category.", 100 * e$plain[["po"]]) else sprintf("The raters agree on %.1f%% of subjects; kappa is %.2f (%s%% CI %.2f to %.2f).", 100 * e$plain[["po"]], t$estimate[1], fmt_n(p$conf %||% 95), t[1, 4], t[1, 5]))
  })

register("clin.repeat", "Clinical", "Repeated measurements: reliability of a measure", group = "Agreement",
  desc = "How far do repeated measurements of the same people differ? Gives the within-person error, coefficient of variation, intraclass correlation, and how many repeats you need.",
  validated = "Szklo and Nieto, ch. 8 (intraclass correlation from the analysis of variance, coefficient of variation). Checked against irr::icc.",
  assumptions = "Nothing real changed between the measurements, and the error is about the same at low and high values.",
  params = list(p_var("cols", "Repeated measurements (two or more columns)", kind = "numeric", multiple = TRUE), p_num("target", "Reliability you want", 0.9, min = 0.01, max = 0.999)),
  fn = function(p, df) {
    v <- unlist(p$cols); if (length(v) < 2) fail("Choose at least two columns of the same measurement."); cc <- cc_note(df, v); if (cc$used < 3) fail("At least three people with complete measurements are needed.")
    code <- fill(r"---(
x <- as.matrix(na.omit(df[, {{v}}])); n <- nrow(x); k <- ncol(x)
person <- rowMeans(x); within <- sum((x - person)^2) / (n * (k - 1)); between <- k * var(person)
sw <- sqrt(within)                                             # typical error of one measurement
repeatability <- qnorm(0.975) * sqrt(2) * sw                   # two measurements of one person differ by less than this 95% of the time
icc <- (between - within) / (between + (k - 1) * within)
F <- between / within; lo <- F / qf(0.975, n - 1, n * (k - 1)); hi <- F * qf(0.975, n * (k - 1), n - 1)
icc_ci <- c((lo - 1) / (lo + k - 1), (hi - 1) / (hi + k - 1))
cv_each <- apply(x, 1, sd) / person; cv <- sw / mean(x)
repeats <- 1:10; reliability <- repeats * icc / (1 + (repeats - 1) * icc)       # Spearman-Brown
size <- cor.test(person, apply(x, 1, sd), method = "spearman", exact = FALSE)
drift <- t(sapply(2:k, function(j) { z <- x[, j] - x[, 1]; c(mean(z), sd(z), if (sd(z) > 1e-9 * max(abs(x))) t.test(z)$conf.int else c(NA, NA)) }))
)---", v = qv(v)); e <- run_code(code, df); if (e$within == 0) fail("The repeated measurements are identical, so there is no error to measure."); pos <- all(e$x > 0)
    t <- data.frame(measure = c("Within-person standard deviation", "Repeatability: 95% of repeat pairs differ by less than", "Between-person standard deviation (true differences)", "Intraclass correlation", "  lower 95%", "  upper 95%", if (pos) c("Coefficient of variation, from the within-person SD (%)", "Coefficient of variation, mean over people (%)")), value = c(e$sw, e$repeatability, sqrt(max(0, (e$between - e$within) / e$k)), e$icc, e$icc_ci, if (pos) 100 * c(e$cv, mean(e$cv_each))))
    dr <- data.frame(comparison = paste(v[-1], "minus", v[1]), `mean difference` = e$drift[, 1], SD = e$drift[, 2], lower = e$drift[, 3], upper = e$drift[, 4], check.names = FALSE); same <- is.na(dr$lower); need <- if (e$icc > 0) max(1, ceiling(p$target * (1 - e$icc) / (e$icc * (1 - p$target)) - 1e-9)) else NA
    res(txt(sprintf("%d people with %d measurements each. %s", e$n, e$k, cc$note)), tbl(t, "Error and reliability"), plt(ggplot2::ggplot(data.frame(m = e$person, s = apply(e$x, 1, stats::sd)), ggplot2::aes(.data$m, .data$s)) + ggplot2::geom_point(colour = PAL[1], alpha = 0.7, size = 2) + ggplot2::geom_hline(yintercept = e$sw, linetype = 2, colour = PAL[2]) + ggplot2::labs(x = "Mean of the person's measurements", y = "SD of the person's measurements") + theme_epi(), "Does the error grow with the value?"), tbl(dr, "Is there a shift between occasions?", if (any(same)) "Where everyone changed by the same amount there is nothing to work out limits from, so they are blank."), if (e$icc > 0) tbl(data.frame(`measurements averaged` = e$repeats, reliability = e$reliability, check.names = FALSE), "Reliability of an average", "Spearman-Brown formula."), code = code,
        review = list(missing_finding(cc), if (isTRUE(e$size$p.value < 0.05)) finding("warn", "The error depends on the value", "People with other values have a different error, so one standard deviation does not fit all. Try the logarithm, or report the coefficient of variation."), if (any(ifelse(is.na(dr$lower), dr[[2]] != 0, dr$lower * dr$upper > 0))) finding("warn", "The measurements shift between occasions", "The mean changed. This is a systematic error, such as learning or a drifting instrument, and repeating does not remove it."), finding("info", "The intraclass correlation depends on who was measured", "The same instrument looks more reliable in a varied group than in a uniform one. Report the within-person standard deviation too.")),
        interpretation = sprintf("The intraclass correlation is %.2f (95%% CI %.2f to %.2f). %s", e$icc, e$icc_ci[1], e$icc_ci[2], if (is.na(need)) "People do not differ by more than the error, so averaging will not help." else if (need == 1) sprintf("One measurement reaches a reliability of %s.", p$target) else sprintf("The mean of %d measurements would reach a reliability of %s.", need, p$target)))
  })

register("clin.levels", "Clinical", "Test with several result levels", group = "Diagnostic accuracy", data = FALSE,
  desc = "Keeps all levels of a test instead of cutting it into positive and negative. Gives the likelihood ratio of every level, the chance of disease after each result, and what each cut-off would do.",
  validated = "Modern Epidemiology, ch. 32: three-level test; 2 by 2 case with sensitivity 90.9%, specificity 69.9%, predictive values 35.5% and 97.7%.",
  params = list(p_table("rows", "Results, most suspicious first", "name, people with the disease, people without it"), p_num("prev", "Chance of disease before the test (%)", min = 0.0001, max = 99.9999, required = FALSE, help = "Empty: as in the table.")),
  fn = function(p, df) {
    x <- typed(p$rows, c("sick", "healthy"), "level", min_rows = 2, what = "table of results"); whole(x$d$sick, x$d$healthy); if (sum(x$d$sick) == 0 || sum(x$d$healthy) == 0) fail("The table needs people with and people without the disease.")
    code <- paste0(x$code, fill(r"---(

N1 <- sum(d$sick); N0 <- sum(d$healthy); prior <- {{prior}}
d$lr <- (d$sick / N1) / (d$healthy / N0)
se <- sqrt(1 / d$sick - 1 / N1 + 1 / d$healthy - 1 / N0); d$lower <- d$lr * exp(-1.96 * se); d$upper <- d$lr * exp(1.96 * se)
d$after <- prior * d$sick / N1 / (prior * d$sick / N1 + (1 - prior) * d$healthy / N0)
# Each possible cut-off: this level or more suspicious counts as positive
sens <- cumsum(d$sick) / N1; spec <- 1 - cumsum(d$healthy) / N0
auc <- sum(diff(c(0, 1 - spec)) * (c(0, head(sens, -1)) + sens) / 2)
# Standard error of the area (DeLong), from the rank of every person
r <- rev(seq_len(nrow(d))); v1 <- sapply(r, function(k) (sum(d$healthy[r < k]) + sum(d$healthy[r == k]) / 2) / N0); v0 <- sapply(r, function(k) (sum(d$sick[r > k]) + sum(d$sick[r == k]) / 2) / N1)
auc_se <- sqrt(sum(d$sick * (v1 - auc)^2) / (N1 - 1) / N1 + sum(d$healthy * (v0 - auc)^2) / (N0 - 1) / N0)
)---", prior = if (has(p$prev)) paste(p$prev, "/ 100") else "N1 / (N1 + N0)")); e <- run_code(code); d <- e$d; k <- nrow(d); pr <- e$prior
    cuts <- data.frame(`positive if` = c(d$level[1], if (k > 2) paste(d$level[2:(k - 1)], "or more suspicious")), `sensitivity (%)` = 100 * e$sens[-k], `specificity (%)` = 100 * e$spec[-k], ppv = 100 * pr * e$sens[-k] / (pr * e$sens[-k] + (1 - pr) * (1 - e$spec[-k])), npv = 100 * (1 - pr) * e$spec[-k] / ((1 - pr) * e$spec[-k] + pr * (1 - e$sens[-k])), check.names = FALSE); names(cuts)[4:5] <- c("positive predictive value (%)", "negative predictive value (%)")
    lim <- function(v) ifelse(is.finite(v), v, NA)
    res(tbl(data.frame(result = d$level, `with disease` = d$sick, `without` = d$healthy, `likelihood ratio` = d$lr, lower = lim(d$lower), upper = lim(d$upper), `chance of disease after it (%)` = 100 * d$after, check.names = FALSE), "Every result", sprintf("Chance of disease before the test: %.1f%%.", 100 * pr)), plt(ggplot2::ggplot(data.frame(x = c(0, 1 - e$spec), y = c(0, e$sens)), ggplot2::aes(100 * .data$x, 100 * .data$y)) + ggplot2::geom_abline(linetype = 2, colour = "grey55") + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::geom_point(colour = PAL[1], size = 2.6) + ggplot2::labs(x = "False positives (%)", y = "Sensitivity (%)") + theme_epi(), "ROC curve", w = 5.2, h = 4.6), tbl(cuts, "If it were cut in two", digits = 1), tbl(data.frame(measure = "Area under the ROC curve", estimate = e$auc, lower = max(0, e$auc - 1.96 * e$auc_se), upper = min(1, e$auc + 1.96 * e$auc_se)), "Overall"), code = code,
      review = list(if (is.unsorted(rev(ifelse(is.finite(d$lr), d$lr, 1e9)))) finding("warn", "The levels are not in order", "A less suspicious result has a higher likelihood ratio than a more suspicious one. Check the order, or join levels."), if (!has(p$prev)) finding("info", "Predictive values belong to this table", "They use the share of sick people in the table. If you chose how many sick and healthy people to test, type the chance of disease in your setting."), if (any(d$sick == 0 | d$healthy == 0)) finding("warn", "An empty cell", "A likelihood ratio of 0 or infinity comes from few people. Join that level with its neighbour.")),
      interpretation = sprintf("After \"%s\" the chance of disease goes from %.1f%% to %.1f%%; after \"%s\" it goes to %.1f%%.", d$level[1], 100 * pr, 100 * d$after[1], d$level[k], 100 * d$after[k]))
  })

# ---------- trials ----------
register("clin.trial", "Clinical", "Trial analysis when people do not follow the plan", group = "Trials", pkgs = c("ivreg", "sandwich"),
  desc = "Compares people as they were assigned (intention to treat), then shows the per-protocol and as-treated results beside it and the effect in those who follow their assignment.",
  validated = "Limits of the risk difference: the example in Newcombe (1998), 56 of 70 against 48 of 80 (0.0524 to 0.3339). Limits for means against stats::t.test. The effect in compliers equals the ratio of the two intention-to-treat differences (Gordis, ch. 10, Modern Epidemiology, ch. 6).",
  assumptions = "Assignment was random. The effect in compliers also needs that assignment works only through the treatment received, and that nobody does the opposite of what they are told.",
  params = list(p_var("arm", "Assigned to"), p_level("treat", "New treatment", of = "arm"), p_var("received", "Actually received (same categories)", required = FALSE), p_var("outcome", "Outcome"), p_level("event", "Category that counts as the event", of = "outcome", help = "For a yes/no outcome.")),
  fn = function(p, df) {
    y <- df[[p$outcome]]; bin <- has(p$event) || !is.numeric(y) || all(stats::na.omit(y) %in% 0:1); vars <- c(p$arm, p$outcome); cc <- cc_note(df, vars); tr <- pick_level(df[[p$arm]], p$treat); lv <- unique(as.character(stats::na.omit(df[[p$arm]]))); if (length(lv) != 2) fail("The assignment must have two arms."); rc <- has(p$received); if (rc && !(tr %in% as.character(df[[p$received]]))) fail(sprintf("Nobody received \"%s\". The two variables must use the same names for the treatments.", tr))
    # The comparison can have another name among the treatments received, if there is only one it can be.
    got0 <- setdiff(lv, tr); if (rc) { full <- df[stats::complete.cases(df[, c(vars, p$received), drop = FALSE]), , drop = FALSE]; other <- setdiff(as.character(full[[p$received]]), tr); if (!got0 %in% other && length(other) > 1) fail(sprintf("The comparison arm is called \"%s\", and nobody received that. The two variables must use the same names for the treatments.", got0)); if (!got0 %in% other && length(other) == 1) got0 <- other; neither <- sum(!as.character(full[[p$received]]) %in% c(tr, got0)); unknown <- cc$used - nrow(full) }
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), , drop = FALSE]
d <- data.frame(y = {{y}}, assigned = as.integer(as.character(d${{arm}}) == {{tr}}){{rec}})
{{limits}}
compare <- function(x, g) { n1 <- sum(g == 1); n0 <- sum(g == 0); m1 <- mean(x$y[g == 1]); m0 <- mean(x$y[g == 0]); v1 <- var(x$y[g == 1]) / n1; v0 <- var(x$y[g == 0]) / n0
  c(n1 = n1, n0 = n0, m1 = m1, m0 = m0, diff = m1 - m0, limits(m1, m0, v1, v0, n1, n0), log_se = sqrt(v1 / m1^2 + v0 / m0^2)) }
itt <- compare(d, d$assigned)
)---", vars = qv(vars), y = if (bin) sprintf("as.integer(as.character(d$%s) == %s)", bt(p$outcome), q(ev <- pick_level(y, p$event))) else paste0("d$", bt(p$outcome)), arm = bt(p$arm), tr = q(tr), rec = if (rc) sprintf(", received = c(1, 0)[match(as.character(d$%s), %s)], known = !is.na(d$%s)", bt(p$received), qv(c(tr, got0)), bt(p$received)) else "",
      limits = if (bin) r"---(# 95% limits for a difference between two risks: Newcombe's method, from the Wilson limits of each risk
wilson <- function(m, n) { z <- qnorm(0.975); (m + z^2 / (2 * n) + c(-1, 1) * z * sqrt(m * (1 - m) / n + z^2 / (4 * n^2))) / (1 + z^2 / n) }
limits <- function(m1, m0, v1, v0, n1, n0) { w1 <- wilson(m1, n1); w0 <- wilson(m0, n0)
  m1 - m0 + c(lower = -sqrt((m1 - w1[1])^2 + (w0[2] - m0)^2), upper = sqrt((w1[2] - m1)^2 + (m0 - w0[1])^2)) })---" else r"---(# 95% limits for a difference between two means, from the t distribution (Welch)
limits <- function(m1, m0, v1, v0, n1, n0) { v <- v1 + v0; t <- if (is.na(v) || v == 0) NA else qt(0.975, v^2 / (v1^2 / (n1 - 1) + v0^2 / (n0 - 1)))
  m1 - m0 + c(lower = -1, upper = 1) * t * sqrt(v) })---")
    if (rc) code <- paste0(code, "\n# The other results need the treatment received, so people without a record of it count in the first result only\nx <- d[d$known, ]; kept <- !is.na(x$received) & x$received == x$assigned; per_protocol <- compare(x[kept, ], x$assigned[kept])\nboth <- x[!is.na(x$received), ]; as_treated <- compare(both, both$received)          # without people who received neither\n# Effect in people who follow their assignment: assignment is the instrument for treatment\nx$new <- as.integer(x$received %in% 1); follow <- tapply(x$new, x$assigned, mean)\nfit <- ivreg(y ~ new | assigned, data = x); V <- sandwich::vcovHC(fit, type = \"HC0\")")
    e <- run_code(code, df); if (min(e$itt[1:2]) < 2) fail("Each arm needs at least two people."); rows <- list(`As assigned (intention to treat)` = e$itt, `Per protocol (only those who followed the plan)` = if (rc) e$per_protocol, `As treated (by treatment received)` = if (rc) e$as_treated); rows <- rows[!vapply(rows, is.null, TRUE)]; K <- if (bin) 100 else 1
    a <- do.call(rbind, lapply(names(rows), function(n) { r <- as.list(rows[[n]]); data.frame(analysis = n, n1 = r$n1, n0 = r$n0, m1 = K * r$m1, m0 = K * r$m0, d = K * r$diff, lo = K * r$lower, hi = K * r$upper, rr = r$m1 / r$m0, rl = r$m1 / r$m0 * exp(-1.96 * r$log_se), ru = r$m1 / r$m0 * exp(1.96 * r$log_se)) })); a[-1] <- lapply(a[-1], function(v) ifelse(is.finite(v), v, NA)); names(a) <- c("analysis", "n, new", "n, comparison", if (bin) c("risk, new (%)", "risk, comparison (%)", "risk difference (points)") else c("mean, new", "mean, comparison", "difference"), "lower", "upper", "risk ratio", "ratio, lower", "ratio, upper"); if (!bin) a <- a[, 1:8]
    cb <- NULL; if (rc && length(e$follow) == 2 && diff(e$follow) > 0.05) { b <- stats::coef(e$fit)[["new"]]; s <- sqrt(e$V["new", "new"]); s <- if (s > 1e-9) s * if (bin) 1 else stats::qt(0.975, nrow(e$x) - 2) / 1.96 else NA; cb <- data.frame(measure = c("Assigned to the new treatment and got it (%)", "Assigned to the comparison but got the new treatment (%)", paste("Effect in people who follow their assignment", if (bin) "(points)" else "")), estimate = c(100 * e$follow[["1"]], 100 * e$follow[["0"]], K * b), lower = c(NA, NA, K * (b - 1.96 * s)), upper = c(NA, NA, K * (b + 1.96 * s))) }
    i <- a[1, ]; nnt <- if (bin && i$lower * i$upper > 0) { v <- sort(abs(100 / c(i[[6]], i$lower, i$upper))); data.frame(measure = if (i[[6]] < 0) "People to treat for one fewer event" else "People to treat for one more event", estimate = abs(100 / i[[6]]), lower = v[1], upper = v[3]) }
    fp <- data.frame(label = a$analysis, est = a[[6]], lower = a$lower, upper = a$upper); if (!is.null(cb)) fp <- rbind(fp, data.frame(label = "In those who follow their assignment", est = cb$estimate[3], lower = cb$lower[3], upper = cb$upper[3]))
    res(txt(paste(c(if (bin) sprintf("Event: %s = %s.", p$outcome, ev), cc$note, if (rc && unknown > 0) sprintf("%d people have no record of the treatment received. They count as assigned, and not in the other results.", unknown), if (rc && neither > 0) sprintf("%d people received neither \"%s\" nor \"%s\". They did not follow the plan, and they are not in the result by treatment received.", neither, tr, got0)), collapse = " ")), tbl(a, sprintf("%s against the other arm", tr), if (bin) "95% limits of the risk difference by Newcombe's method." else "95% limits from Welch's t distribution."), if (nrow(fp) > 1) plt(forest_plot(fp, null = 0, log = FALSE, xlab = if (bin) "Risk difference (points)" else "Difference in means", highlight = a$analysis[1]), "The same trial, analysed in different ways", h = 2.8), if (!is.null(nnt)) tbl(nnt, "Number needed to treat (as assigned)", digits = 1), if (!is.null(cb)) tbl(cb, "Following the plan"), code = code,
        review = list(missing_finding(cc), if (anyNA(df[[p$arm]])) finding("warn", "People without an assignment", sprintf("%d people have no arm recorded, so they cannot be compared as assigned. Find out why.", sum(is.na(df[[p$arm]])))), if (anyNA(y)) finding("warn", "People without an outcome", "Leaving them out breaks the balance that randomisation gave. Report how many there are in each arm."), if (rc && mean(!e$kept) > 0) finding("warn", "Only the first line keeps the randomisation", sprintf("%.0f%% did not get what they were assigned. People who switch or stop differ from those who do not, so per-protocol and as-treated results can be confounded.", 100 * mean(!e$kept))), if (rc && unknown > 0) finding("warn", "Treatment received is not known for everyone", sprintf("%d people are left out of every line but the first. If they differ from the others, those lines are biased.", unknown)), if (rc) finding("info", "In a non-inferiority trial, look at both", "Not following the plan makes two treatments look alike, which favours a claim of non-inferiority.")),
        interpretation = sprintf("As assigned, the %s is %s%s.", if (bin) "risk difference" else "difference in means", paste0(fmt_n(i[[6]], 2), if (bin) " points" else ""), if (is.na(i$lower)) "" else sprintf(" (95%% CI %s to %s)", fmt_n(i$lower, 2), fmt_n(i$upper, 2))))
  })

register("clin.crossover", "Clinical", "Crossover trial", group = "Trials", pkgs = c("lme4", "lmerTest", "survival"),
  desc = "Each person gets both treatments in turn. Compares the treatments within people, allows for the period, and, with two periods, checks whether the first treatment carries over.",
  validated = "Two-period design: agrees with the t test on half the difference of period differences (Gordis, ch. 11, Modern Epidemiology, ch. 6 on crossover designs).",
  assumptions = "The effect of the first treatment is gone before the second starts, and the condition is stable.",
  params = list(p_var("id", "Person"), p_var("treat", "Treatment"), p_level("new", "New treatment", of = "treat"), p_var("period", "Period (1, 2, ...)"), p_var("outcome", "Outcome (one row per person and period)"), p_level("event", "Category that counts as the event", of = "outcome", help = "For a yes/no outcome.")),
  fn = function(p, df) {
    y <- df[[p$outcome]]; bin <- has(p$event) || !is.numeric(y) || all(stats::na.omit(y) %in% 0:1); vars <- c(p$id, p$treat, p$period, p$outcome); cc <- cc_note(df, vars); nw <- pick_level(df[[p$treat]], p$new); if (length(unique(stats::na.omit(df[[p$treat]]))) != 2) fail("The treatment must have two categories.")
    full <- df[stats::complete.cases(df[, vars, drop = FALSE]), , drop = FALSE]; nn <- as.character(full[[p$treat]]) == nw; id <- as.character(full[[p$id]]); mixed <- tapply(nn, id, function(v) length(unique(v)) == 2); w <- id %in% names(which(mixed)); if (!any(w)) fail("Nobody received both treatments.")
    if (all(tapply(nn[w], as.character(full[[p$period]])[w], function(v) length(unique(v)) == 1))) fail("Everyone had the treatments in the same order, so the effect of the treatment cannot be told from the effect of the period.")
    # Totals per person show a carry-over only with two periods, one row in each, and two orders to compare.
    first <- if (!bin && length(unique(full[[p$period]][w])) == 2 && !anyDuplicated(data.frame(id, full[[p$period]])[w, ])) { o <- order(id[w], full[[p$period]][w]); nn[w][o][!duplicated(id[w][o])] }; carry <- length(first) > 0 && min(sum(first), sum(!first)) >= 2
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), , drop = FALSE]
d <- data.frame(id = factor(d${{id}}), new = as.integer(as.character(d${{t}}) == {{nw}}), period = factor(d${{p}}), y = {{y}})
both <- tapply(d$new, d$id, function(v) length(unique(v)) == 2); d <- droplevels(d[d$id %in% names(both)[both], ])
{{model}}
)---", vars = qv(vars), id = bt(p$id), t = bt(p$treat), nw = q(nw), p = bt(p$period), y = if (bin) sprintf("as.integer(as.character(d$%s) == %s)", bt(p$outcome), q(ev <- pick_level(y, p$event))) else paste0("d$", bt(p$outcome)),
      model = if (bin) "fit <- clogit(y ~ new + period + strata(id), data = d)          # compares each person with himself or herself\nraw <- aggregate(y ~ new + period, d, mean)" else paste0("fit <- lmerTest::lmer(y ~ new + period + (1 | id), data = d)\n# If people do not differ more than chance allows, the mixed model gives limits that are too narrow: compare within people only\nif (lme4::isSingular(fit)) fit <- lm(y ~ new + period + id, data = d)\neffect <- summary(fit)$coefficients[\"new\", ]; df_new <- if (inherits(fit, \"lm\")) df.residual(fit) else effect[[\"df\"]]\nlimits <- effect[[\"Estimate\"]] + c(-1, 1) * qt(0.975, df_new) * effect[[\"Std. Error\"]]", if (carry) "\nd <- d[order(d$id, d$period), ]; d$sequence <- factor(ave(d$new, d$id, FUN = function(v) v[1]), 1:0, c(\"new first\", \"new second\"))\nper_person <- aggregate(y ~ id + sequence, d, sum); carry <- t.test(y ~ sequence, data = per_person)      # carry-over shows in the total per person" else "", "\nraw <- aggregate(y ~ new + period, d, mean)"))
    e <- run_code(code, df); r <- data.frame(treatment = ifelse(e$raw$new == 1, nw, "comparison"), period = as.character(e$raw$period), v = if (bin) 100 * e$raw$y else e$raw$y); names(r)[3] <- if (bin) "had the event (%)" else "mean"
    if (bin) { s <- summary(e$fit)$coefficients["new", ]; t <- data.frame(measure = "Odds ratio within people", estimate = exp(s[1]), lower = exp(s[1] - 1.96 * s[3]), upper = exp(s[1] + 1.96 * s[3]), p = s[5]) } else t <- data.frame(measure = "Difference in means within people", estimate = e$effect[["Estimate"]], lower = e$limits[1], upper = e$limits[2], p = e$effect[["Pr(>|t|)"]])
    res(txt(sprintf("%d people had both treatments. %s", nlevels(e$d$id), cc$note)), tbl(t, paste(nw, "against the comparison")), tbl(r, "By period"), plt(ggplot2::ggplot(r, ggplot2::aes(.data$period, .data[[names(r)[3]]], colour = .data$treatment, group = .data$treatment)) + ggplot2::geom_line(linewidth = 0.9) + ggplot2::geom_point(size = 2.6) + ggplot2::scale_colour_manual(values = PAL, name = NULL) + ggplot2::labs(x = "Period") + theme_epi(), "By treatment and period"), if (carry) tbl(data.frame(test = "Totals per person, by order of treatment", difference = diff(rev(e$carry$estimate)), lower = e$carry$conf.int[1], upper = e$carry$conf.int[2], p = e$carry$p.value), "Is there a sign of carry-over?"), code = code,
        review = list(missing_finding(cc), if (length(e$both) > sum(e$both)) finding("warn", "People with only one treatment were left out", sprintf("%d people. If they stopped because of the treatment, the result is biased.", sum(!e$both))), if (carry && e$carry$p.value < 0.1) finding("warn", "Possible carry-over", "The order of treatments seems to matter. The comparison within people may be wrong. The first period alone is a fair parallel trial."), if (!carry) finding("info", "Carry-over was not checked", if (bin) "There is no simple check for a yes/no outcome. A long enough gap between treatments is the real protection." else "The check compares totals per person, which only works with two periods, one row in each, and at least two people in each order. A long enough gap between treatments is the real protection.") else finding("info", "The carry-over test is weak", "It compares people with each other, so it can miss a real carry-over. A long enough gap between treatments is the real protection.")),
        interpretation = sprintf("Within the same people, the %s is %.2f (95%% CI %.2f to %.2f).", if (bin) "odds ratio" else "difference", t$estimate, t$lower, t$upper))
  })

register("clin.factorial", "Clinical", "Factorial trial (two treatments at once)", group = "Trials", pkgs = "sandwich",
  desc = "People get neither, one, or both of two treatments. Gives the effect of each treatment over everyone, the effects inside the table, and a check that the treatments do not change each other's effect.",
  validated = "Cell means and differences checked by hand; robust errors from the sandwich package (Gordis, ch. 10).",
  assumptions = "Both treatments were assigned at random. The overall effects are easy to read only if the treatments do not interact.",
  params = list(p_var("a", "First treatment"), p_level("al", "Category that got it", of = "a"), p_var("b", "Second treatment"), p_level("bl", "Category that got it", of = "b"), p_var("outcome", "Outcome"), p_level("event", "Category that counts as the event", of = "outcome", help = "For a yes/no outcome.")),
  fn = function(p, df) {
    if (p$a == p$b) fail("Choose two different treatments."); y <- df[[p$outcome]]; bin <- has(p$event) || !is.numeric(y) || all(stats::na.omit(y) %in% 0:1); vars <- c(p$a, p$b, p$outcome); cc <- cc_note(df, vars); al <- pick_level(df[[p$a]], p$al); bl <- pick_level(df[[p$b]], p$bl); K <- if (bin) 100 else 1
    for (v in c(p$a, p$b)) if (length(unique(stats::na.omit(as.character(df[[v]])))) > 2) fail(v, " has more than two categories, and this design needs two: got the treatment, or did not. Keep two of them in Data, or join categories.")
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), , drop = FALSE]
d <- data.frame(y = {{y}}, a = as.integer(as.character(d${{a}}) == {{al}}), b = as.integer(as.character(d${{b}}) == {{bl}}))
cells <- aggregate(y ~ a + b, d, function(v) c(n = length(v), mean = mean(v)))
main <- lm(y ~ a + b, data = d); Vm <- sandwich::vcovHC(main, type = "HC3")            # over everyone
fit <- lm(y ~ a * b, data = d); V <- sandwich::vcovHC(fit, type = "HC3")               # inside the table
)---", vars = qv(vars), y = if (bin) sprintf("as.integer(as.character(d$%s) == %s)", bt(p$outcome), q(ev <- pick_level(y, p$event))) else paste0("d$", bt(p$outcome)), a = bt(p$a), b = bt(p$b), al = q(al), bl = q(bl)); full <- df[stats::complete.cases(df[, vars, drop = FALSE]), , drop = FALSE]; if (min(table(factor(as.character(full[[p$a]]) == al, c(FALSE, TRUE)), factor(as.character(full[[p$b]]) == bl, c(FALSE, TRUE)))) < 2) fail("Each of the four combinations needs at least two people."); e <- run_code(code, df)
    na <- if (al %in% c("1", "yes", "Yes", "TRUE")) p$a else al; nb <- if (bl %in% c("1", "yes", "Yes", "TRUE")) p$b else bl; if (na == nb) { na <- paste0(p$a, ": ", al); nb <- paste0(p$b, ": ", bl) }; est <- function(m, V, L) { b <- sum(L * stats::coef(m)); s <- sqrt(drop(L %*% V %*% L)) * stats::qt(0.975, stats::df.residual(m)); K * c(b, b - s, b + s) }; pv <- function(m, V, L) 2 * stats::pt(-abs(sum(L * stats::coef(m)) / sqrt(drop(L %*% V %*% L))), stats::df.residual(m)); mk <- function(l, m, V, L) { r <- est(m, V, L); data.frame(effect = l, estimate = r[1], lower = r[2], upper = r[3], p = pv(m, V, L)) }
    o <- rbind(mk(paste(na, "(over everyone)"), e$main, e$Vm, c(0, 1, 0)), mk(paste(nb, "(over everyone)"), e$main, e$Vm, c(0, 0, 1))); i <- rbind(mk(paste(na, "alone against neither"), e$fit, e$V, c(0, 1, 0, 0)), mk(paste(nb, "alone against neither"), e$fit, e$V, c(0, 0, 1, 0)), mk("Both against neither", e$fit, e$V, c(0, 1, 1, 1)), mk("Interaction: more than the sum of the two", e$fit, e$V, c(0, 0, 0, 1))); names(o)[2] <- names(i)[2] <- if (bin) "risk difference (points)" else "difference in means"
    ce <- data.frame(group = ifelse(e$cells$a == 1, ifelse(e$cells$b == 1, "both", paste(na, "only")), ifelse(e$cells$b == 1, paste(nb, "only"), "neither")), n = e$cells$y[, "n"], v = K * e$cells$y[, "mean"]); names(ce)[3] <- if (bin) "risk (%)" else "mean"
    fp <- rbind(o, i); names(fp) <- c("label", "est", "lower", "upper", "p")
    res(txt(paste(if (bin) sprintf("Event: %s = %s.", p$outcome, ev), cc$note)), tbl(ce, "The four groups"), tbl(o, "Each treatment over everyone", "Uses all participants twice, which is why this design is efficient. Limits from robust standard errors and the t distribution."), tbl(i, "Inside the table"), plt(forest_plot(fp, null = 0, log = FALSE, xlab = names(o)[2]), "Effects", h = 3.2), code = code,
        review = list(missing_finding(cc), if (i$p[4] < 0.1) finding("warn", "The treatments may change each other's effect", "The overall effects then mix two different things. Report the effects inside the table.") else finding("info", "No clear interaction, but the test is weak", "A factorial trial sized for the overall effects needs about four times as many people to detect an interaction of the same size.")),
        interpretation = sprintf("Over everyone, %s changes the %s by %s (95%% CI %s to %s), and %s by %s (%s to %s).", na, if (bin) "risk in percentage points" else "mean", fmt_n(o[1, 2], 2), fmt_n(o$lower[1], 2), fmt_n(o$upper[1], 2), nb, fmt_n(o[2, 2], 2), fmt_n(o$lower[2], 2), fmt_n(o$upper[2], 2)))
  })
