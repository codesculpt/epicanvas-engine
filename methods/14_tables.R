# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Tables, rates and measures from counts: the hand calculations of the standard textbooks, done exactly.
# Books cited in `validated`: Szklo and Nieto, Epidemiology: Beyond the Basics, 4th ed.; Celentano and Szklo, Gordis Epidemiology, 6th ed.;
# Rothman, Greenland and Lash, Modern Epidemiology, 3rd ed.

# ---------- helpers for methods that work from typed numbers ----------
# Fills {{name}} in a piece of R code.
fill <- function(.tpl, ...) {
  v <- list(...)
  for (n in names(v)) .tpl <- gsub(paste0("{{", n, "}}"), paste(v[[n]], collapse = ""), .tpl, fixed = TRUE)
  sub("\\s+$", "", sub("^\\n", "", .tpl))
}
lit <- function(x) paste0("c(", paste(vapply(x, function(v) if (is.na(v)) "NA" else format(v, digits = 15, scientific = FALSE, trim = TRUE), ""), collapse = ", "), ")")
conf_param <- function() p_num("conf", "Confidence level (%)", 95, min = 50, max = 99.9)
p_table <- function(name, label, columns, required = TRUE) p_text(name, label, required = required, long = TRUE, help = paste0("One row per line, values separated by commas: ", columns, "."))
# Reads rows typed into a form. `cols` names the numeric columns; with `label` the first value of each row is a name.
# `optional` is how many columns at the end may be left out.
typed <- function(text, cols, label = "row", optional = 0, min_rows = 1, what = "table", name = "d", blank = character()) {
  l <- trimws(strsplit(text %||% "", "\n", fixed = TRUE)[[1]]); l <- l[nzchar(l)]
  if (length(l) < min_rows) fail(sprintf("Enter at least %d %s in the %s, one per line.", min_rows, if (min_rows == 1) "row" else "rows", what))
  parts <- lapply(strsplit(l, "[,;\t]"), trimws); first <- if (is.null(label)) 0L else 1L
  out <- lapply(seq_along(parts), function(i) {
    x <- parts[[i]]; v <- x[seq_along(x) > first]; k <- length(v)
    if (k > length(cols) || k < length(cols) - optional) fail(sprintf("Row %d of the %s has %d numbers, and it needs %s: %s.", i, what, k, if (optional) sprintf("%d to %d", length(cols) - optional, length(cols)) else length(cols), paste(cols, collapse = ", ")))
    n <- num(v); if (anyNA(n[nzchar(v)])) fail(sprintf("Row %d of the %s has something that is not a number: %s.", i, what, v[is.na(n) & nzchar(v)][1]))
    if (anyNA(n[setdiff(seq_len(length(cols) - optional), match(blank, cols))])) fail(sprintf("Row %d of the %s has an empty place. Type 0 if the number is zero.", i, what))
    c(n, rep(NA_real_, length(cols) - k)) })
  m <- do.call(rbind, out); colnames(m) <- cols; d <- as.data.frame(m)
  code <- paste0(name, " <- data.frame(", paste(c(if (first) sprintf("%s = %s", label, qv(vapply(parts, function(x) x[1], ""))), sprintf("%s = %s", cols, vapply(d, lit, ""))), collapse = ", "), ")")
  if (first) d <- cbind(stats::setNames(data.frame(vapply(parts, function(x) x[1], ""), stringsAsFactors = FALSE), label), d)
  list(d = d, code = code)
}
whole <- function(..., .what = "Counts") { x <- unlist(list(...)); x <- x[!is.na(x)]; if (any(x < 0) || any(abs(x - round(x)) > 1e-8)) fail(.what, " must be whole numbers, zero or more.") }
ci_pct <- function(p) (p$conf %||% 95) / 100
ci_names <- function(p) paste0(c("lower ", "upper "), format(p$conf %||% 95), "%")
# Estimates as points with intervals, on a log scale for ratios.
forest_plot <- function(d, null = 1, log = TRUE, xlab = "Ratio", highlight = NULL) {
  d <- d[is.finite(d$est), , drop = FALSE]; d$label <- factor(d$label, rev(unique(d$label))); d$kind <- if (is.null(highlight)) "a" else ifelse(d$label %in% highlight, "b", "a")
  d$lo <- d$lower; d$hi <- d$upper; r <- range(c(d$est, d$lo[is.finite(d$lo) & (!log | d$lo > 0)], d$hi[is.finite(d$hi)], null)); if (log) { d$lo <- pmax(d$lo, r[1] / 1.5, na.rm = TRUE); d$hi <- pmin(d$hi, r[2] * 1.5, na.rm = TRUE) }
  g <- ggplot2::ggplot(d, ggplot2::aes(.data$est, .data$label, colour = .data$kind)) + ggplot2::geom_vline(xintercept = null, colour = "grey55", linetype = 2) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lo, xend = .data$hi, yend = .data$label), linewidth = 0.7) + ggplot2::geom_point(size = 2.8) +
    ggplot2::scale_colour_manual(values = c(a = PAL[1], b = PAL[2]), guide = "none") + ggplot2::labs(x = xlab, y = NULL) + theme_epi()
  if (log) g + ggplot2::scale_x_log10() else g
}

# ---------- one group ----------
register("desc.onegroup", "Describe", "One group: exact interval for a count, rate, risk or SMR", group = "Frequency", data = FALSE,
  desc = "Exact, mid-P and large-sample confidence intervals side by side for a single count: a rate, a proportion, or observed cases against an expected number. Made for small numbers.",
  validated = "Modern Epidemiology, ch. 14: vinyl chloride and liver cancer (7 observed, 0.436 expected), neural tube defects after in vitro fertilisation (6 of 1,694). Exact limits checked against stats::poisson.test and binom.test.",
  params = list(p_choice("kind", "What the count is compared with", c("person-time (rate)", "people at risk (proportion)", "an expected number (SMR)")), p_num("cases", "Cases observed", min = 0),
                only_if(p_num("pt", "Person-time", min = 0), "kind", "person-time (rate)"), only_if(p_num("n", "People at risk", min = 1), "kind", "people at risk (proportion)"),
                only_if(p_num("expected", "Cases expected", min = 0), "kind", "an expected number (SMR)"),
                only_if(p_num("ref", "Rate or risk to compare with (optional)", min = 0, required = FALSE, help = "Per person, or per unit of person-time."), "kind", c("person-time (rate)", "people at risk (proportion)")),
                only_if(p_num("units", "Report per", 1000, min = 1), "kind", c("person-time (rate)", "people at risk (proportion)")), conf_param()),
  fn = function(p, df) {
    prop <- p$kind == "people at risk (proportion)"; whole(p$cases, if (prop) p$n); smr <- p$kind == "an expected number (SMR)"
    den <- if (prop) p$n else if (smr) p$expected else p$pt
    if (!has(den) || den <= 0) fail("Enter the ", if (prop) "number of people at risk." else if (smr) "expected number of cases." else "person-time.")
    if (prop && p$cases > p$n) fail("There cannot be more cases than people at risk.")
    ref <- if (smr) 1 else if (has(p$ref)) p$ref else NA
    code <- fill(if (prop) r"---(
A <- {{A}}; N <- {{D}}; alpha <- {{alpha}}; z <- qnorm(1 - alpha / 2)
# Share of the probability at A that is counted: 1 gives exact limits, 0.5 gives mid-P limits
above <- function(R, w) 1 - pbinom(A, N, R) + w * dbinom(A, N, R)
below <- function(R, w) pbinom(A, N, R) - (1 - w) * dbinom(A, N, R)
solve_for <- function(f, target) uniroot(function(R) f(R) - target, c(1e-12, 1 - 1e-12), tol = 1e-12)$root
limits <- function(w) c(if (A == 0) 0 else solve_for(function(R) above(R, w), alpha / 2), if (A == N) 1 else solve_for(function(R) below(R, w), alpha / 2))
exact <- limits(1); midp <- limits(0.5)
median_unbiased <- if (A == 0) 0 else if (A == N) 1 else solve_for(function(R) below(R, 0.5), 0.5)
wald <- if (A > 0 && A < N) plogis(qlogis(A / N) + c(-1, 1) * z * sqrt(1 / A + 1 / (N - A))) else c(NA, NA)
estimate <- A / N
)---" else r"---(
A <- {{A}}; D <- {{D}}; alpha <- {{alpha}}; z <- qnorm(1 - alpha / 2)
# m is the average count. Share of the probability at A that is counted: 1 gives exact limits, 0.5 gives mid-P limits
above <- function(m, w) 1 - ppois(A, m) + w * dpois(A, m)
below <- function(m, w) ppois(A, m) - (1 - w) * dpois(A, m)
solve_for <- function(f, target) uniroot(function(m) f(m) - target, c(1e-10, 10 * A + 100), tol = 1e-10)$root
limits <- function(w) c(if (A == 0) 0 else solve_for(function(m) above(m, w), alpha / 2), solve_for(function(m) below(m, w), alpha / 2)) / D
exact <- limits(1); midp <- limits(0.5)
median_unbiased <- if (A == 0) 0 else solve_for(function(m) below(m, 0.5), 0.5) / D
wald <- if (A > 0) A * exp(c(-1, 1) * z / sqrt(A)) / D else c(NA, NA)
estimate <- A / D
)---", A = p$cases, D = format(den, digits = 15), alpha = format(1 - ci_pct(p)))
    if (!is.na(ref)) code <- paste0(code, fill(if (prop) r"---(

ref <- {{r}}
p_values <- c(exact = min(1, 2 * min(above(ref, 1), below(ref, 1))), midp = min(1, 2 * min(above(ref, 0.5), below(ref, 0.5))), score = 2 * pnorm(-abs(A - N * ref) / sqrt(N * ref * (1 - ref))))
)---" else r"---(

ref <- {{r}}
p_values <- c(exact = min(1, 2 * min(above(ref * D, 1), below(ref * D, 1))), midp = min(1, 2 * min(above(ref * D, 0.5), below(ref * D, 0.5))), score = 2 * pnorm(-abs(A - ref * D) / sqrt(ref * D)))
)---", r = format(ref, digits = 15)))
    if (!is.na(ref) && (ref <= 0 || (prop && ref >= 1))) fail("The value to compare with must be above 0", if (prop) " and below 1." else ".")
    e <- run_code(code); k <- if (smr) 1 else p$units; nm <- if (prop) sprintf("risk per %s", fmt_n(k)) else if (smr) "SMR" else sprintf("rate per %s", fmt_n(k))
    t <- data.frame(method = c("Exact", "Mid-P", "Large sample (Wald)"), est = k * c(e$estimate, e$median_unbiased, e$estimate), lower = k * c(e$exact[1], e$midp[1], e$wald[1]), upper = k * c(e$exact[2], e$midp[2], e$wald[2]))
    names(t) <- c("method", nm, ci_names(p)); if (!is.na(ref)) t$p <- e$p_values
    rt <- if (!is.na(ref) && !smr) { r <- data.frame(method = t$method, est = c(e$estimate, e$median_unbiased, e$estimate) / ref, lower = c(e$exact[1], e$midp[1], e$wald[1]) / ref, upper = c(e$exact[2], e$midp[2], e$wald[2]) / ref); names(r) <- c("method", if (prop) "risk ratio" else "rate ratio", ci_names(p)); tbl(r, "Compared with the reference") }
    ex <- if (is.na(ref)) NA else ref * den
    res(tbl(t, "Estimate and intervals", paste0("The mid-P row shows the median-unbiased estimate, the value the data put as often too high as too low.", if (!is.na(ref)) sprintf(" p tests the observed count against %s expected; the last row uses the score test.", fmt_n(ex, 2)) else "")), rt, code = code,
      review = list(if (p$cases < 5) finding("warn", "Few cases", "Use the exact or mid-P interval. The large-sample one is a poor approximation with fewer than 5 cases."), if (!is.na(ex) && ex < 5) finding("info", "Small expected number", "The score test needs an expected number of 5 or more. Read the exact or mid-P value.")),
      interpretation = sprintf("The %s is %s (%s%% mid-P interval %s to %s).", nm, fmt_n(t[1, 2]), format(p$conf %||% 95), fmt_n(t[2, 3]), fmt_n(t[2, 4])))
  })

# ---------- two rates ----------
register("desc.ratecalc", "Describe", "Rate calculator: compare two rates (from counts)", group = "Frequency", data = FALSE,
  desc = "Cases and person-time in two groups: rate ratio and rate difference, with exact and mid-P intervals that hold up when cases are few.",
  validated = "Modern Epidemiology, ch. 14: breast cancer after chest fluoroscopy. Exact limits checked against stats::poisson.test.",
  params = list(p_num("a1", "Cases, exposed", min = 0), p_num("t1", "Person-time, exposed", min = 0), p_num("a0", "Cases, unexposed", min = 0), p_num("t0", "Person-time, unexposed", min = 0), p_num("units", "Report rates per", 100000, min = 1), conf_param()),
  fn = function(p, df) {
    whole(p$a1, p$a0); if (p$t1 <= 0 || p$t0 <= 0) fail("Person-time must be more than zero in both groups."); if (p$a1 + p$a0 == 0) fail("There are no cases in either group, so the rates cannot be compared.")
    code <- fill(r"---(
A1 <- {{a1}}; T1 <- {{t1}}; A0 <- {{a0}}; T0 <- {{t0}}; alpha <- {{alpha}}; z <- qnorm(1 - alpha / 2)
rate <- c(A1 / T1, A0 / T0); M <- A1 + A0
ratio <- rate[1] / rate[2]; difference <- rate[1] - rate[2]
ratio_wald <- exp(log(ratio) + c(-1, 1) * z * sqrt(1 / A1 + 1 / A0))
difference_ci <- difference + c(-1, 1) * z * sqrt(A1 / T1^2 + A0 / T0^2)
# Given the total number of cases, the exposed cases are binomial with probability s = IR T1 / (IR T1 + T0)
above <- function(s, w) 1 - pbinom(A1, M, s) + w * dbinom(A1, M, s)
below <- function(s, w) pbinom(A1, M, s) - (1 - w) * dbinom(A1, M, s)
solve_for <- function(f, target) uniroot(function(s) f(s) - target, c(1e-12, 1 - 1e-12), tol = 1e-12)$root
to_ratio <- function(s) s / (1 - s) * T0 / T1
limits <- function(w) to_ratio(c(if (A1 == 0) 0 else solve_for(function(s) above(s, w), alpha / 2), if (A0 == 0) 1 else solve_for(function(s) below(s, w), alpha / 2)))
exact <- limits(1); midp <- limits(0.5)
median_unbiased <- if (A1 == 0) 0 else if (A0 == 0) Inf else to_ratio(solve_for(function(s) below(s, 0.5), 0.5))
s0 <- T1 / (T1 + T0)
p_values <- c(exact = min(1, 2 * min(above(s0, 1), below(s0, 1))), midp = min(1, 2 * min(above(s0, 0.5), below(s0, 0.5))), score = 2 * pnorm(-abs(A1 - M * s0) / sqrt(M * s0 * (1 - s0))))
)---", a1 = p$a1, t1 = format(p$t1, digits = 15), a0 = p$a0, t0 = format(p$t0, digits = 15), alpha = format(1 - ci_pct(p)))
    e <- run_code(code); k <- p$units; inf <- function(x) ifelse(is.infinite(x), "no upper limit", fmt_n(x))
    r <- data.frame(group = c("exposed", "unexposed"), cases = c(p$a1, p$a0), `person-time` = c(p$t1, p$t0), rate = k * e$rate, check.names = FALSE); names(r)[4] <- paste("rate per", fmt_n(k))
    t <- data.frame(method = c("Exact", "Mid-P", "Large sample (Wald)"), est = c(inf(e$ratio), inf(e$median_unbiased), inf(e$ratio)), lower = fmt_n(c(e$exact[1], e$midp[1], if (min(p$a1, p$a0) > 0) e$ratio_wald[1] else NA)), upper = inf(c(e$exact[2], e$midp[2], if (min(p$a1, p$a0) > 0) e$ratio_wald[2] else NA)), p = e$p_values); names(t)[2:4] <- c("rate ratio", ci_names(p))
    dd <- data.frame(measure = c(paste("Rate difference per", fmt_n(k)), if (e$ratio > 1 && is.finite(e$ratio)) "Share of the exposed rate due to exposure (%)"), est = c(k * e$difference, if (e$ratio > 1 && is.finite(e$ratio)) 100 * (e$ratio - 1) / e$ratio), lower = c(k * e$difference_ci[1], if (e$ratio > 1 && is.finite(e$ratio)) 100 * (1 - 1 / e$exact[1])), upper = c(k * e$difference_ci[2], if (e$ratio > 1 && is.finite(e$ratio)) 100 * (1 - 1 / e$exact[2]))); names(dd)[3:4] <- ci_names(p)
    res(tbl(r, "Rates"), tbl(t, "Rate ratio", "The mid-P row shows the median-unbiased estimate. The last p value is the score test."), tbl(dd, "Difference and attributable share"), code = code,
      review = list(if (min(p$a1, p$a0) < 5) finding("warn", "Few cases", "At least one group has fewer than 5 cases. Report the exact or mid-P interval. The interval for the rate difference has no exact version here and is rough.")),
      interpretation = if (is.finite(e$ratio)) sprintf("The rate in the exposed is %s times the rate in the unexposed (%s%% mid-P interval %s to %s).", fmt_n(e$ratio), format(p$conf %||% 95), fmt_n(e$midp[1]), inf(e$midp[2])) else sprintf("Nobody among the unexposed became a case, so the rate ratio has no upper limit. Its lower limit is %s (%s%% mid-P interval).", fmt_n(e$midp[1]), format(p$conf %||% 95)))
  })

# ---------- stratified tables ----------
.strata_cols <- list("cohort: cases and people" = c("a1", "n1", "a0", "n0"), "cohort: cases and person-time" = c("a1", "n1", "a0", "n0"), "case control" = c("a1", "a0", "b1", "b0"), "case-cohort" = c("a11", "a01", "a10", "a00", "b1", "b0"))
register("desc.strata", "Describe", "Stratified tables: Mantel-Haenszel and standardised estimates (from counts)", group = "Association", data = FALSE,
  desc = "Type one line of counts per stratum. Gives stratum estimates, the crude estimate, Mantel-Haenszel, maximum likelihood and standardised summaries, and a test of whether the strata agree. For people, person-time, case-control and case-cohort data.",
  validated = "Modern Epidemiology, ch. 15: British doctors and smoking (rate ratio 1.42, difference 11.44), tolbutamide trial (risk ratio 1.33), spermicides and Down syndrome (odds ratio 3.78). Szklo and Nieto, ch. 7: malaria, oral contraceptives.",
  params = list(p_choice("kind", "Study", names(.strata_cols)),
                only_if(p_table("rates", "Strata", "name of the stratum, exposed cases, exposed people or person-time, unexposed cases, unexposed people or person-time"), "kind", names(.strata_cols)[1:2]),
                only_if(p_table("cc", "Strata", "name of the stratum, exposed cases, unexposed cases, exposed controls, unexposed controls"), "kind", "case control"),
                only_if(p_table("cch", "Strata", "name of the stratum, exposed cases outside the subcohort, unexposed cases outside it, exposed cases inside it, unexposed cases inside it, exposed non-cases, unexposed non-cases"), "kind", "case-cohort"),
                p_num("units", "Report rates and differences per", 1000, min = 1), conf_param()),
  fn = function(p, df) {
    k <- p$kind; cols <- .strata_cols[[k]]; x <- typed(if (k == "case control") p$cc else if (k == "case-cohort") p$cch else p$rates, cols, "stratum", what = "table of strata"); d <- x$d
    if (any(d[cols] < 0, na.rm = TRUE)) fail("Numbers in the table cannot be negative.")
    whole(d[setdiff(cols, if (k == "cohort: cases and person-time") c("n1", "n0"))])
    if (k == "cohort: cases and people" && any(d$a1 > d$n1 | d$a0 > d$n0)) fail("A stratum has more cases than people. The second and fourth numbers are everyone at risk, cases included.")
    if (sum(d[intersect(c("a1", "a0", "a11", "a01", "a10", "a00"), cols)]) == 0) fail("The table has no cases."); if (k == "case control" && min(sum(d$a1 + d$b1), sum(d$a0 + d$b0), sum(d$b1 + d$b0)) == 0) fail("The table needs exposed and unexposed people, and controls.")
    size <- rowSums(d[if (startsWith(k, "cohort")) c("n1", "n0") else cols]); if (any(size == 0)) fail(sprintf("The stratum %s is empty. Leave its line out.", d$stratum[size == 0][1]))
    head <- paste0(x$code, "\nz <- qnorm(1 - ", format(1 - ci_pct(p)), " / 2); U <- ", p$units, "\n")
    ratio_name <- c("cohort: cases and people" = "risk ratio", "cohort: cases and person-time" = "rate ratio", "case control" = "odds ratio", "case-cohort" = "risk ratio")[[k]]
    code <- paste0(head, if (k == "cohort: cases and people") r"---(
d <- within(d, { b1 <- n1 - a1; b0 <- n0 - a0; n <- n1 + n0; m1 <- a1 + a0; r1 <- a1 / n1; r0 <- a0 / n0 })
stratum <- with(d, data.frame(stratum, est = r1 / r0, se = sqrt(1 / a1 - 1 / n1 + 1 / a0 - 1 / n0), diff = r1 - r0, dse = sqrt(a1 * b1 / (n1^2 * pmax(n1 - 1, 1)) + a0 * b0 / (n0^2 * pmax(n0 - 1, 1)))))
s <- colSums(d[c("a1", "n1", "a0", "n0")])
crude <- c(est = s[["a1"]] / s[["n1"]] / (s[["a0"]] / s[["n0"]]), se = sqrt(1 / s[["a1"]] - 1 / s[["n1"]] + 1 / s[["a0"]] - 1 / s[["n0"]]))
crude_diff <- s[["a1"]] / s[["n1"]] - s[["a0"]] / s[["n0"]]
# Mantel-Haenszel risk ratio, risk difference and odds ratio, with variances that stay valid when strata are small
P <- with(d, sum(a1 * n0 / n)); Q <- with(d, sum(a0 * n1 / n))
mh <- c(est = P / Q, se = sqrt(with(d, sum(m1 * n1 * n0 / n^2 - a1 * a0 / n)) / (P * Q)))
w <- with(d, n1 * n0 / n)
u <- w > 0; mh_diff <- c(est = sum((w * stratum$diff)[u]) / sum(w), se = sqrt(sum((w * stratum$dse)[u]^2)) / sum(w))     # a stratum with only one of the groups has no difference
G <- with(d, a1 * b0 / n); H <- with(d, a0 * b1 / n); PP <- with(d, (a1 + b0) / n); QQ <- with(d, (a0 + b1) / n)
mh_or <- c(est = sum(G) / sum(H), se = sqrt(sum(G * PP) / (2 * sum(G)^2) + sum(G * QQ + H * PP) / (2 * sum(G) * sum(H)) + sum(H * QQ) / (2 * sum(H)^2)))
score <- with(d, (sum(a1) - sum(m1 * n1 / n)) / sqrt(sum(m1 * (n - m1) * n1 * n0 / (n^2 * pmax(n - 1, 1)))))
# Standardised risks: the same weights for both groups
v1 <- with(d, a1 * b1 / (n1^2 * pmax(n1 - 1, 1))); v0 <- with(d, a0 * b0 / (n0^2 * pmax(n0 - 1, 1)))
)---" else if (k == "cohort: cases and person-time") r"---(
d <- within(d, { n <- n1 + n0; m1 <- a1 + a0; r1 <- a1 / n1; r0 <- a0 / n0 })
stratum <- with(d, data.frame(stratum, est = r1 / r0, se = sqrt(1 / a1 + 1 / a0), diff = r1 - r0, dse = sqrt(a1 / n1^2 + a0 / n0^2)))
s <- colSums(d[c("a1", "n1", "a0", "n0")])
crude <- c(est = s[["a1"]] / s[["n1"]] / (s[["a0"]] / s[["n0"]]), se = sqrt(1 / s[["a1"]] + 1 / s[["a0"]]))
crude_diff <- s[["a1"]] / s[["n1"]] - s[["a0"]] / s[["n0"]]
# Mantel-Haenszel rate ratio and rate difference
P <- with(d, sum(a1 * n0 / n)); Q <- with(d, sum(a0 * n1 / n))
mh <- c(est = P / Q, se = sqrt(with(d, sum(m1 * n1 * n0 / n^2)) / (P * Q)))
w <- with(d, n1 * n0 / n)
u <- w > 0; mh_diff <- c(est = sum((w * stratum$diff)[u]) / sum(w), se = sqrt(sum((w * stratum$dse)[u]^2)) / sum(w))     # a stratum with only one of the groups has no difference
score <- with(d, (sum(a1) - sum(m1 * n1 / n)) / sqrt(sum(m1 * n1 * n0 / n^2)))
# Maximum likelihood: one rate ratio for every stratum. Strata without cases, or with one group only, say nothing about it
keep <- with(d, m1 > 0 & n1 > 0 & n0 > 0)
long <- with(d, data.frame(stratum = factor(rep(seq_along(stratum), 2)), exposed = rep(1:0, each = nrow(d)), cases = c(a1, a0), pt = c(n1, n0)))
ml <- glm(if (sum(keep) > 1) cases ~ exposed + stratum else cases ~ exposed, family = poisson, offset = log(pt), data = long[rep(keep, 2), ])
fit <- ml; ml <- c(est = exp(coef(fit)[["exposed"]]), se = summary(fit)$coefficients["exposed", 2])
# Standardised rates: the same weights for both groups
v1 <- with(d, a1 / n1^2); v0 <- with(d, a0 / n0^2)
)---" else if (k == "case control") r"---(
d <- within(d, { n <- a1 + a0 + b1 + b0; m1 <- a1 + a0; n1 <- a1 + b1; n0 <- a0 + b0 })
stratum <- with(d, data.frame(stratum, est = a1 * b0 / (a0 * b1), se = sqrt(1 / a1 + 1 / a0 + 1 / b1 + 1 / b0)))
s <- colSums(d[c("a1", "a0", "b1", "b0")]); crude <- c(est = s[["a1"]] * s[["b0"]] / (s[["a0"]] * s[["b1"]]), se = sqrt(sum(1 / s)))
G <- with(d, a1 * b0 / n); H <- with(d, a0 * b1 / n); PP <- with(d, (a1 + b0) / n); QQ <- with(d, (a0 + b1) / n)
mh <- c(est = sum(G) / sum(H), se = sqrt(sum(G * PP) / (2 * sum(G)^2) + sum(G * QQ + H * PP) / (2 * sum(G) * sum(H)) + sum(H * QQ) / (2 * sum(H)^2)))
score <- with(d, (sum(a1) - sum(m1 * n1 / n)) / sqrt(sum(m1 * (n - m1) * n1 * n0 / (n^2 * pmax(n - 1, 1)))))
# Maximum likelihood: one odds ratio for every stratum. Strata without cases, without controls or with one group only say nothing about it
keep <- with(d, m1 > 0 & m1 < n & n1 > 0 & n0 > 0)
long <- with(d, data.frame(stratum = factor(rep(seq_along(stratum), 4)), exposed = rep(c(1, 0, 1, 0), each = nrow(d)), case = rep(c(1, 1, 0, 0), each = nrow(d)), count = c(a1, a0, b1, b0)))
fit <- glm(if (sum(keep) > 1) case ~ exposed + stratum else case ~ exposed, family = binomial, weights = count, data = long[rep(keep, 4) & long$count > 0, ])
ml <- c(est = exp(coef(fit)[["exposed"]]), se = summary(fit)$coefficients["exposed", 2])
# Conditional likelihood also holds when strata are small: given the totals of its table, the exposed cases of a stratum follow a
# noncentral hypergeometric distribution. The estimate makes the expected number of exposed cases equal to the observed one
expected <- function(b) rowSums(sapply(seq_len(nrow(d)), function(i) { v <- max(0, d$m1[i] - d$n0[i]):min(d$m1[i], d$n1[i])
  l <- lchoose(d$n1[i], v) + lchoose(d$n0[i], d$m1[i] - v) + v * b; w <- exp(l - max(l)); w <- w / sum(w); m <- sum(w * v); c(mean = m, var = sum(w * (v - m)^2)) }))
cond <- tryCatch({ b <- uniroot(function(b) expected(b)[["mean"]] - sum(d$a1), c(-20, 20), tol = 1e-10)$root; c(est = exp(b), se = 1 / sqrt(expected(b)[["var"]])) }, error = function(e) c(est = NA, se = NA))
# Standardised to the exposed (SMR), to the unexposed, and to everyone
E1 <- with(d, b1 * a0 / b0); E0 <- with(d, a1 * b0 / b1)
var1 <- with(d, sum(E1^2 * (1 / a0 + 1 / b1 + 1 / b0))); var0 <- with(d, sum(E0^2 * (1 / a1 + 1 / b1 + 1 / b0)))
# For everyone, the two standardised numbers of cases share the same controls, so their errors go together (delta method)
S1 <- d$a1 + E0; S0 <- d$a0 + E1; v_all <- with(d, sum(S1^2 / a1) / sum(S1)^2 + sum(S0^2 / a0) / sum(S0)^2 + sum((E0 / sum(S1) + E1 / sum(S0))^2 * (1 / b1 + 1 / b0)))
std <- data.frame(standard = c("the exposed (SMR)", "the unexposed", "everyone"),
  est = c(s[["a1"]] / sum(E1), sum(E0) / s[["a0"]], (s[["a1"]] + sum(E0)) / (sum(E1) + s[["a0"]])),
  se = sqrt(c(1 / s[["a1"]] + var1 / sum(E1)^2, var0 / sum(E0)^2 + 1 / s[["a0"]], v_all)))
std$est[c(!all(is.finite(E1)), !all(is.finite(E0)), !all(is.finite(c(E1, E0))))] <- NA     # a stratum without controls in one of the groups
)---" else r"---(
# The subcohort stands for the whole cohort: controls are its cases and its non-cases together
d <- within(d, { a1 <- a11 + a10; a0 <- a01 + a00; c1 <- a10 + b1; c0 <- a00 + b0; n <- a11 + a01 + a10 + a00 + b1 + b0 })
mh_rr <- function(d) { P <- sum(d$a1 * d$c0 / d$n); Q <- sum(d$a0 * d$c1 / d$n)
  c(est = P / Q, se = sqrt(with(d, sum(((a01 + b0) * a1 * c1 + (a11 + b1) * a0 * c0 + a11 * b0 + a01 * b1) / n^2)) / (P * Q))) }
stratum <- data.frame(stratum = d$stratum, do.call(rbind, lapply(seq_len(nrow(d)), function(i) mh_rr(d[i, ]))))
all <- as.data.frame(as.list(colSums(d[setdiff(names(d), "stratum")]))); crude <- mh_rr(all); mh <- mh_rr(d)
score <- log(mh[["est"]]) / mh[["se"]]
)---", if (startsWith(k, "cohort")) r"---(
standard <- list(`the exposed (SMR)` = d$n1, `the unexposed` = d$n0, everyone = d$n1 + d$n0, `minimum variance` = d$n1 * d$n0 / (d$n1 + d$n0))
std <- do.call(rbind, lapply(names(standard), function(k) { w <- standard[[k]] / sum(standard[[k]]); r1 <- sum(w * d$r1); r0 <- sum(w * d$r0); s1 <- sum(w^2 * v1); s0 <- sum(w^2 * v0)
  data.frame(standard = k, r1, r0, est = r1 / r0, se = sqrt(s1 / r1^2 + s0 / r0^2), diff = r1 - r0, dse = sqrt(s1 + s0)) }))
)---", r"---(
# Do the strata agree? Each stratum's distance from the summary, in standard errors
ok <- is.finite(log(stratum$est)) & is.finite(stratum$se)
homogeneity <- c(chisq = sum((log(stratum$est[ok]) - log(mh[["est"]]))^2 / stratum$se[ok]^2), df = sum(ok) - 1)
)---", if (startsWith(k, "cohort")) "ok <- is.finite(stratum$dse) & stratum$dse > 0          # a stratum without any cases has no standard error\nhomogeneity_diff <- c(chisq = sum((stratum$diff[ok] - mh_diff[[\"est\"]])^2 / stratum$dse[ok]^2), df = sum(ok) - 1)\n", r"---(
# Limits: on the log scale for ratios
limits <- function(x) c(x[["est"]], x[["est"]] * exp(c(-1, 1) * z * x[["se"]]))
stratum$lower <- stratum$est * exp(-z * stratum$se); stratum$upper <- stratum$est * exp(z * stratum$se)
)---", if (k != "case-cohort") "std$lower <- std$est * exp(-z * std$se); std$upper <- std$est * exp(z * std$se)\n", if (startsWith(k, "cohort")) "std$diff_lower <- std$diff - z * std$dse; std$diff_upper <- std$diff + z * std$dse; mh_diff <- c(mh_diff, lower = mh_diff[[1]] - z * mh_diff[[2]], upper = mh_diff[[1]] + z * mh_diff[[2]])\n",
      "rbind(crude = limits(crude), mantel_haenszel = limits(mh)", if (k == "case control") ", maximum_likelihood = limits(ml), conditional = limits(cond)", if (k == "cohort: cases and person-time") ", maximum_likelihood = limits(ml)", if (k == "cohort: cases and people") ", odds_ratio = limits(mh_or)", ")")
    e <- run_code(code); if (!isTRUE(is.finite(log(e$mh[["est"]])) && is.finite(e$mh[["se"]]))) fail("The stratified ", ratio_name, " cannot be estimated. In the strata that hold both groups, one side has no cases", if (k == "case control") ", or no controls, to compare with." else ".")
    ci <- function(x) if (is.null(x)) NULL else e$limits(x); U <- p$units; nm <- ci_names(p)
    st <- data.frame(stratum = e$stratum$stratum, est = e$stratum$est, lower = e$stratum$lower, upper = e$stratum$upper); st[!is.finite(st$lower) | !is.finite(st$upper), 3:4] <- NA; st$est[!is.finite(st$est)] <- NA; sf <- st; names(st) <- c("stratum", ratio_name, nm)
    if (!is.null(e$stratum$diff)) { dd <- cbind(e$d$r1, e$d$r0, e$stratum$diff) * U; st <- cbind(st[1], stats::setNames(as.data.frame(dd), paste(c("exposed", "unexposed", "difference"), "per", fmt_n(U))), st[-1]) }
    pr <- function(x) 2 * stats::pnorm(-abs(log(x[["est"]]) / x[["se"]]))
    rows <- list(Crude = e$crude, `Mantel-Haenszel` = e$mh, `Maximum likelihood` = e$ml, `Conditional maximum likelihood` = e$cond); rows <- rows[!vapply(rows, is.null, TRUE)]
    su <- as.data.frame(do.call(rbind, lapply(rows, ci))); su <- cbind(summary = names(rows), su, p = vapply(rows, pr, 1)); names(su)[2:4] <- c(ratio_name, nm)
    if (!is.null(e$mh_or)) { o <- ci(e$mh_or); su <- rbind(su, stats::setNames(data.frame("Mantel-Haenszel odds ratio", o[1], o[2], o[3], pr(e$mh_or)), names(su))) }
    sd <- if (!is.null(e$std)) { q0 <- e$std; o <- data.frame(standard = q0$standard, est = q0$est, lower = q0$lower, upper = q0$upper); o[!is.finite(o$est) | !is.finite(o$upper), 3:4] <- NA; o$est[!is.finite(o$est)] <- NA; names(o)[2:4] <- c(ratio_name, nm)
      if (!is.null(q0$diff)) o <- cbind(o, stats::setNames(data.frame(U * q0$r1, U * q0$r0, U * q0$diff, U * q0$diff_lower, U * q0$diff_upper), c("exposed", "unexposed", "difference", paste("difference,", nm)))); o }
    md <- if (!is.null(e$mh_diff)) { o <- data.frame(measure = c("Crude difference", "Mantel-Haenszel difference"), est = U * c(e$crude_diff, e$mh_diff[["est"]]), lower = c(NA, U * e$mh_diff[["lower"]]), upper = c(NA, U * e$mh_diff[["upper"]])); names(o)[2:4] <- c(paste("per", fmt_n(U)), nm); o }
    h <- e$homogeneity; hp <- if (h[["df"]] > 0) stats::pchisq(h[["chisq"]], h[["df"]], lower.tail = FALSE) else NA
    te <- data.frame(test = c(if (k == "case-cohort") "Wald test of no association (from the Mantel-Haenszel risk ratio)" else "Score (Mantel-Haenszel) test of no association", if (h[["df"]] > 0) paste("Same", ratio_name, "in every stratum")), statistic = c(e$score^2, if (h[["df"]] > 0) h[["chisq"]]), df = c(1, if (h[["df"]] > 0) h[["df"]]), p = c(2 * stats::pnorm(-abs(e$score)), if (h[["df"]] > 0) hp))
    if (!is.null(e$homogeneity_diff) && e$homogeneity_diff[["df"]] > 0) te <- rbind(te, data.frame(test = "Same difference in every stratum", statistic = e$homogeneity_diff[["chisq"]], df = e$homogeneity_diff[["df"]], p = stats::pchisq(e$homogeneity_diff[["chisq"]], e$homogeneity_diff[["df"]], lower.tail = FALSE)))
    ch <- 100 * (e$crude[["est"]] / e$mh[["est"]] - 1); mm <- ci(e$mh)
    one <- if (startsWith(k, "cohort")) d$n1 == 0 | d$n0 == 0 else if (k == "case control") d$a1 + d$b1 == 0 | d$a0 + d$b0 == 0 else d$a11 + d$a10 + d$b1 == 0 | d$a01 + d$a00 + d$b0 == 0; blank <- !is.null(sd) && anyNA(sd[[2]])
    fp <- rbind(data.frame(label = sf$stratum, est = sf$est, lower = sf$lower, upper = sf$upper), data.frame(label = c("Crude", "Mantel-Haenszel"), rbind(stats::setNames(ci(e$crude), c("est", "lower", "upper")), stats::setNames(mm, c("est", "lower", "upper")))))
    res(tbl(st, "Stratum estimates", if (anyNA(st[[ratio_name]])) "An empty box is a ratio with nothing to divide by."), tbl(su, "Summary estimates"), plt(forest_plot(fp, xlab = ratio_name, highlight = "Mantel-Haenszel"), "Strata and summary"), if (!is.null(md)) tbl(md, "Difference"), if (!is.null(sd)) tbl(sd, "Standardised estimates", paste0("Both groups are given the same mix of strata. These do not assume that the effect is the same in every stratum.", if (blank) " An empty row cannot be worked out, because a stratum lacks one of the groups or its controls.")), tbl(te, "Tests"), code = code,
      review = list(if (any(one)) finding("warn", "Strata with only one of the groups", sprintf("%s: nothing can be compared there, so the stratified estimates leave %s out. The crude estimate still counts these people, which is part of its distance from the stratified one.", paste(d$stratum[one], collapse = ", "), if (sum(one) == 1) "this stratum" else "these strata")),
        if (abs(ch) > 10) finding("warn", "The crude estimate is confounded", sprintf("It is %.0f%% %s than the stratified one. Report the stratified estimate.", abs(ch), if (ch > 0) "higher" else "lower")) else finding("info", "Little confounding by these strata", sprintf("The crude and stratified estimates differ by %.0f%%.", abs(ch))),
        if (!is.na(hp) && hp < 0.1) finding("warn", "The effect may differ between strata", sprintf("The test gives p = %s. One summary hides that. Report the strata, or a standardised estimate and say which standard you used.", fmt_p(hp))) else if (h[["df"]] > 0) finding("info", "No clear difference between strata", "This test has little power. Look at the estimates themselves before you call them the same."),
        if (any(d[intersect(cols, c("a1", "a0", "b1", "b0"))] < 5)) finding("info", "Small counts", "Some strata are thin. Mantel-Haenszel and conditional estimates hold up; standardised estimates and unconditional maximum likelihood do not.")),
      interpretation = sprintf("After stratifying, the %s is %.2f (%s%% CI %.2f to %.2f); before, it was %.2f.", ratio_name, mm[1], format(p$conf %||% 95), mm[2], mm[3], e$crude[["est"]]))
  })

# ---------- matched data ----------
register("desc.matched", "Describe", "Matched pairs and sets", group = "Association", pkgs = "survival",
  desc = "For studies that matched cases to controls, or exposed to unexposed people. Keeps the matching in the analysis: Mantel-Haenszel over sets, McNemar's test for pairs, and conditional logistic regression with other variables.",
  validated = "Conditional logistic regression from the survival package, checked against the matched-pair formulas of Modern Epidemiology, ch. 16 and Szklo and Nieto, ch. 7.",
  assumptions = "Sets were formed by matching. Everyone in a set shares the matching variables, so those variables cannot have an estimate of their own.",
  params = list(p_choice("design", "Study", c("case control (controls matched to cases)", "cohort or trial (unexposed matched to exposed)")), p_var("set", "Matched set or pair"), p_var("outcome", "Outcome"), p_level("event", "Outcome category that counts as a case", of = "outcome"),
                p_var("exposure", "Exposure"), p_level("exposed", "Exposed category (for a yes/no exposure)", of = "exposure"), p_var("covs", "Also adjust for (optional)", multiple = TRUE, required = FALSE)),
  fn = function(p, df) {
    cc_study <- startsWith(p$design, "case"); vars <- c(p$set, p$outcome, p$exposure, p$covs); cc <- cc_note(df, vars); ev <- pick_level(df[[p$outcome]], p$event)
    if (cc_study && length(unlist(p$covs)) && p$set %in% unlist(p$covs)) fail("The matched set cannot also be a covariate.")
    two <- length(unique(stats::na.omit(df[[p$exposure]]))) == 2 || has(p$exposed); if (!cc_study && !two) fail("For a matched cohort the exposure must have two categories.")
    xl <- if (two) pick_level(df[[p$exposure]], p$exposed)
    code <- fill(r"---(
d <- droplevels(df[complete.cases(df[, {{vars}}, drop = FALSE]), ])
d$.case <- as.integer(as.character(d${{y}}) == {{ev}}); d$.set <- d${{set}}
{{x}}
# Sets that say something about the association have both {{both}}
)---", vars = qv(vars), y = bt(p$outcome), ev = q(ev), set = bt(p$set), x = if (two) sprintf("d$.exposed <- as.integer(as.character(d$%s) == %s)", bt(p$exposure), q(xl)) else sprintf("d$.exposed <- d$%s", bt(p$exposure)), both = if (cc_study) "a case and a control" else "an exposed and an unexposed person")
    code <- paste0(code, if (cc_study) "\nfull <- tapply(d$.case, d$.set, function(v) any(v == 1) && any(v == 0))" else "\nfull <- tapply(d$.exposed, d$.set, function(v) any(v == 1) && any(v == 0))", "\nd <- d[d$.set %in% names(full)[full], ]")
    if (two) code <- paste0(code, r"---(
k <- data.frame(a = tapply(d$.case * d$.exposed, d$.set, sum), b = tapply((1 - d$.case) * d$.exposed, d$.set, sum), c = tapply(d$.case * (1 - d$.exposed), d$.set, sum), e = tapply((1 - d$.case) * (1 - d$.exposed), d$.set, sum))
k <- k[!is.na(k$a), ]; n <- rowSums(k)
)---", if (cc_study) r"---(
G <- k$a * k$e / n; H <- k$c * k$b / n; P <- (k$a + k$e) / n; Q <- (k$c + k$b) / n
mh <- c(est = sum(G) / sum(H), se = sqrt(sum(G * P) / (2 * sum(G)^2) + sum(G * Q + H * P) / (2 * sum(G) * sum(H)) + sum(H * Q) / (2 * sum(H)^2)))
crude <- c(est = sum(k$a) * sum(k$e) / (sum(k$b) * sum(k$c)), se = sqrt(1 / sum(k$a) + 1 / sum(k$b) + 1 / sum(k$c) + 1 / sum(k$e)))
)---" else r"---(
n1 <- k$a + k$b; n0 <- k$c + k$e; P <- sum(k$a * n0 / n); Q <- sum(k$c * n1 / n)
mh <- c(est = P / Q, se = sqrt(sum((k$a + k$c) * n1 * n0 / n^2 - k$a * k$c / n) / (P * Q)))
crude <- c(est = sum(k$a) / sum(n1) / (sum(k$c) / sum(n0)), se = sqrt(1 / sum(k$a) - 1 / sum(n1) + 1 / sum(k$c) - 1 / sum(n0)))
)---", r"---(
pairs <- all(n == 2) && all(k$a + k$c <= 2)
)---", if (cc_study) "if (pairs) tab <- table(factor(k$a, 1:0, c(\"case exposed\", \"case unexposed\")), factor(k$b, 1:0, c(\"control exposed\", \"control unexposed\")))" else "if (pairs) tab <- table(factor(k$a, 1:0, c(\"exposed: case\", \"exposed: not a case\")), factor(k$c, 1:0, c(\"unexposed: case\", \"unexposed: not a case\")))",
      "\nif (pairs) exact <- binom.test(tab[1, 2], tab[1, 2] + tab[2, 1])$p.value")
    covs <- unlist(p$covs)
    if (cc_study) code <- paste0(code, sprintf("\nfit <- clogit(.case ~ .exposed%s + strata(.set), data = d)", if (length(covs)) paste0(" + ", rhs(covs)) else ""))
    else if (length(covs)) code <- paste0(code, sprintf("\n# Risk ratio with adjustment, and standard errors that allow for the matched sets\nfit <- glm(.case ~ .exposed + %s, family = poisson, data = d)\nV <- sandwich::vcovCL(fit, cluster = d$.set)", rhs(covs)))
    code <- paste0(code, if (two) "\n# 95% limits\nlimits <- function(x) c(x[[\"est\"]], x[[\"est\"]] * exp(c(-1, 1) * 1.96 * x[[\"se\"]]))\nrbind(matched = limits(mh), crude = limits(crude))", if (cc_study || length(covs)) paste0("\nb <- coef(fit); s <- sqrt(diag(", if (cc_study) "vcov(fit)" else "V", ")); adjusted <- data.frame(est = exp(b), lower = exp(b - 1.96 * s), upper = exp(b + 1.96 * s))"))
    e <- run_code(code, df); mn <- if (cc_study) "odds ratio" else "risk ratio"
    if (two && !(is.finite(log(e$mh[["est"]])) && is.finite(e$mh[["se"]]))) fail(if (cc_study) "Among the sets that differ in exposure, every case or no case is the exposed one" else "One side of the comparison has no cases", ", so the matched ", mn, " has no finite estimate. For pairs, the Matched pair calculator still gives the exact test", if (cc_study) " and exact limits" else "", ": count the pairs of each kind and type them there.")
    ci <- function(x) c(e$limits(x), 2 * stats::pnorm(-abs(log(x[["est"]]) / x[["se"]])))
    row <- function(l, v) stats::setNames(data.frame(l, v[1], v[2], v[3], v[4]), c("estimate", mn, "lower", "upper", "p")); t1 <- NULL
    if (two) t1 <- rbind(row("Matched (Mantel-Haenszel)", ci(e$mh)), row("Ignoring the matching", ci(e$crude)))
    mt <- NULL; if (!is.null(e$fit)) { b <- e$b; s <- e$s; i <- names(b) != "(Intercept)"; mt <- data.frame(term = sub("^\\.exposed", if (two) paste0(p$exposure, ": ", xl) else p$exposure, names(b)[i]), e$adjusted[i, ], p = 2 * stats::pnorm(-abs(b[i] / s[i]))); names(mt)[2] <- mn }
    prs <- two && isTRUE(e$pairs); disc <- if (prs) c(e$tab[1, 2], e$tab[2, 1])
    say <- function(v) sprintf("%.2f (95%% CI %.2f to %.2f)", v[[1]], v[[2]], v[[3]]); own <- if (!is.null(mt)) which(startsWith(names(e$b)[names(e$b) != "(Intercept)"], ".exposed")); x0 <- e$d$.exposed
    told <- if (two) paste0("The matched ", mn, " is ", say(ci(e$mh)), if (length(covs)) paste0(" before adjustment and ", say(mt[own[1], 2:4]), " after adjustment for ", paste(covs, collapse = ", ")), ".")
      else if (is.numeric(x0)) sprintf("The matched odds ratio for one unit more of %s is %s%s.", p$exposure, say(mt[own[1], 2:4]), if (length(covs)) paste(", adjusted for", paste(covs, collapse = ", ")) else "")
      else sprintf("Matched odds ratios against %s = %s%s: %s.", p$exposure, levels(factor(x0))[1], if (length(covs)) paste(", adjusted for", paste(covs, collapse = ", ")) else "", paste(vapply(own, function(j) paste(sub(p$exposure, "", mt$term[j], fixed = TRUE), say(mt[j, 2:4])), ""), collapse = "; "))
    ns <- length(unique(e$d$.set)); lost <- length(unique(stats::na.omit(df[[p$set]]))) - ns
    res(txt(sprintf("%d matched sets used. %s", ns, cc$note)), if (prs) { u <- as.data.frame.matrix(e$tab); tbl(cbind(` ` = rownames(u), u), "Pairs", "Only the pairs where the two people differ carry information about the association.") },
        if (!is.null(t1)) tbl(t1, "Estimates"), if (prs && sum(disc)) tbl(data.frame(test = c("McNemar", "McNemar, continuity corrected", "Exact (binomial)"), `chi-square` = c((disc[1] - disc[2])^2, (max(abs(disc[1] - disc[2]) - 1, 0))^2, NA) / sum(disc), p = c(stats::pchisq((disc[1] - disc[2])^2 / sum(disc), 1, lower.tail = FALSE), stats::pchisq(max(abs(disc[1] - disc[2]) - 1, 0)^2 / sum(disc), 1, lower.tail = FALSE), e$exact), check.names = FALSE), "Tests for pairs"),
        if (!is.null(mt)) tbl(mt, if (cc_study) "Conditional logistic regression" else "Adjusted model (Poisson with errors by matched set)"), code = code,
        review = list(missing_finding(cc), if (lost > 0) finding("warn", "Sets that could not be used", sprintf("%d %s lack one of the two sides of the comparison and were dropped.", lost, if (lost == 1) "set" else "sets")),
          if (prs && sum(disc) < 25) finding("warn", "Few informative pairs", sprintf("Only %d pairs differ. Report the exact p value.", sum(disc))), if (two && cc_study && abs(e$crude[["est"]] / e$mh[["est"]] - 1) > 0.1) finding("info", "The matching mattered", "The estimate that ignores the sets differs by more than 10%. Matching a case-control study builds in a bias that only a matched or stratified analysis takes out."),
          finding("info", "Matching variables have no estimate", "Their effect was fixed by the design. They can still enter as an interaction with the exposure.")),
        interpretation = told)
  })

register("desc.paircalc", "Describe", "Matched pair calculator (from counts)", group = "Association", data = FALSE,
  desc = "Matched pairs, or cases with several matched controls each, typed as counts. Gives the matched odds or risk ratio, McNemar's test and exact limits.",
  validated = "Modern Epidemiology, ch. 16: motorcycle riders (risk ratio 1.278), fruit and vegetables and polyps (odds ratio 1.875). Szklo and Nieto, ch. 7: pairs and two controls per case (4.56). Gordis, ch. 7.",
  params = list(p_choice("kind", "Data", c("case-control pairs", "cohort pairs", "cases with several controls")),
                only_if(p_num("t", "Both exposed", min = 0), "kind", "case-control pairs"), only_if(p_num("u", "Case exposed, control not", min = 0), "kind", "case-control pairs"), only_if(p_num("v", "Control exposed, case not", min = 0), "kind", "case-control pairs"), only_if(p_num("w", "Neither exposed", min = 0), "kind", "case-control pairs"),
                only_if(p_num("ct", "Both got the disease", min = 0), "kind", "cohort pairs"), only_if(p_num("cu", "Only the exposed person got it", min = 0), "kind", "cohort pairs"), only_if(p_num("cv", "Only the unexposed person got it", min = 0), "kind", "cohort pairs"), only_if(p_num("cw", "Neither got it", min = 0), "kind", "cohort pairs"),
                only_if(p_table("sets", "Sets", "case exposed (1 or 0), number of controls exposed, number of controls, number of such sets"), "kind", "cases with several controls"), conf_param()),
  fn = function(p, df) {
    z <- "z <- qnorm(1 - %s / 2)\n"; al <- format(1 - ci_pct(p))
    if (p$kind == "cases with several controls") {
      x <- typed(p$sets, c("case", "exposed", "controls", "sets"), NULL, what = "table of sets"); whole(x$d); if (any(!x$d$case %in% 0:1)) fail("The first number of each row is 1 if the case was exposed and 0 if not."); if (any(x$d$exposed > x$d$controls)) fail("A row has more exposed controls than controls.")
      dif <- x$d[with(x$d, sets > 0 & case + exposed > 0 & case + exposed < controls + 1), ]; if (!any(dif$case == 1) || !any(dif$case == 0)) fail(if (nrow(dif)) "Among the sets that differ in exposure, every case or no case is exposed, so the odds ratio has no finite estimate." else "No set differs in exposure, so these sets say nothing about the association.")
      code <- paste0(x$code, "\n", sprintf(z, al), r"---(
d <- within(d, { n <- controls + 1; m <- case + exposed })              # m of the n people in the set are exposed
G <- with(d, sets * case * (controls - exposed) / n); H <- with(d, sets * (1 - case) * exposed / n)
P <- with(d, (case + controls - exposed) / n); Q <- 1 - P
mh <- c(est = sum(G) / sum(H), se = sqrt(sum(G * P) / (2 * sum(G)^2) + sum(G * Q + H * P) / (2 * sum(G) * sum(H)) + sum(H * Q) / (2 * sum(H)^2)))
# Conditional likelihood: given m exposed among n, the case is one of them with odds OR x m / (n - m)
s <- d[d$m > 0 & d$m < d$n, ]
fit <- glm(case ~ 1, offset = log(m / (n - m)), family = binomial, weights = sets, data = s)
ml <- c(est = exp(coef(fit)[[1]]), se = summary(fit)$coefficients[1, 2])
limits <- function(x) c(x[["est"]], x[["est"]] * exp(c(-1, 1) * z * x[["se"]]))
rbind(mantel_haenszel = limits(mh), conditional = limits(ml))
)---")
      e <- run_code(code); f <- e$limits; t <- data.frame(estimate = c("Mantel-Haenszel", "Conditional maximum likelihood"), rbind(f(e$mh), f(e$ml)), p = 2 * stats::pnorm(-abs(log(c(e$mh[["est"]], e$ml[["est"]])) / c(e$mh[["se"]], e$ml[["se"]])))); names(t)[2:4] <- c("odds ratio", ci_names(p))
      return(res(tbl(t, "Matched odds ratio"), tbl(data.frame(sets = sum(x$d$sets), `sets that differ in exposure` = sum(e$s$sets), check.names = FALSE), "Information"), code = code, review = list(if (sum(e$s$sets) < 25) finding("warn", "Few informative sets", "Sets in which everyone, or no one, is exposed say nothing about the association.")),
        interpretation = sprintf("The matched odds ratio is %.2f (%s%% CI %.2f to %.2f).", t[1, 2], format(p$conf), t[1, 3], t[1, 4])))
    }
    ccs <- p$kind == "case-control pairs"; n <- if (ccs) c(p$t, p$u, p$v, p$w) else c(p$ct, p$cu, p$cv, p$cw); whole(n); if (n[2] + n[3] == 0) fail("The two people never differ, so these pairs say nothing about the association.")
    code <- paste0(sprintf("T <- %s; U <- %s; V <- %s; W <- %s; ", n[1], n[2], n[3], n[4]), sprintf(z, al), if (ccs) r"---(
matched <- c(est = U / V, se = sqrt(1 / U + 1 / V))
crude <- c(est = (T + U) * (U + W) / ((T + V) * (V + W)), se = sqrt(1 / (T + U) + 1 / (V + W) + 1 / (T + V) + 1 / (U + W)))
b <- binom.test(U, U + V, conf.level = 2 * pnorm(z) - 1); exact <- b$conf.int / (1 - b$conf.int)
)---" else r"---(
matched <- c(est = (T + U) / (T + V), se = sqrt((U + V) / ((T + U) * (T + V))))
pairs <- T + U + V + W; difference <- (U - V) / pairs + c(0, -1, 1) * z * sqrt(U + V - (U - V)^2 / pairs) / pairs
crude <- c(est = (T + U) / (T + V), se = sqrt(1 / (T + U) + 1 / (T + V) - 2 / pairs))
b <- binom.test(U, U + V)
)---", "mcnemar <- c(plain = (U - V)^2, corrected = max(abs(U - V) - 1, 0)^2) / (U + V)")
    code <- paste0(code, "\nlimits <- function(x) c(x[[\"est\"]], x[[\"est\"]] * exp(c(-1, 1) * z * x[[\"se\"]]))\nrbind(matched = limits(matched), crude = limits(crude))")
    e <- run_code(code); f <- function(x) { v <- e$limits(x); if (is.finite(x[["se"]])) v else c(v[1], NA, NA) }; t <- data.frame(estimate = c("Matched", if (ccs) "Matched, exact limits", "Ignoring the matching"), rbind(f(e$matched), if (ccs) c(n[2] / n[3], e$exact), f(e$crude))); names(t)[2:4] <- c(if (ccs) "odds ratio" else "risk ratio", ci_names(p))
    open <- any(is.infinite(t[[4]]) | is.infinite(t[[2]])); part <- !ccs && !is.finite(e$matched[["se"]]); t[2:4] <- lapply(t[2:4], function(v) ifelse(is.finite(v), v, NA)); lim <- t[if (ccs && is.na(t[1, 3])) 2 else 1, ]
    res(tbl(t, "Estimates", if (open || part) "An empty box is a ratio or a limit that has no finite value, because one of the counts is 0."), if (!ccs) { dd <- data.frame(measure = "Risk difference (per 100)", t(100 * e$difference)); names(dd)[2:4] <- c("estimate", ci_names(p)); tbl(dd, "Difference") },
        tbl(data.frame(test = c("McNemar", "McNemar, continuity corrected", "Exact (binomial)"), `chi-square` = c(e$mcnemar, NA), p = c(stats::pchisq(e$mcnemar, 1, lower.tail = FALSE), e$b$p.value), check.names = FALSE), "Tests"), code = code,
        review = list(if (n[2] + n[3] < 25) finding("warn", "Few informative pairs", "Fewer than 25 pairs differ. Report the exact limits and p value.")), interpretation = if (part) sprintf("One side of the pairs has no cases, so the risk ratio has no interval. The risk difference is %.1f per 100 (%s%% CI %.1f to %.1f), exact p %s.", 100 * e$difference[1], format(p$conf), 100 * e$difference[2], 100 * e$difference[3], sub("^([0-9])", "= \\1", fmt_p(e$b$p.value)))
          else if (is.na(lim[[4]])) sprintf("In every pair that differs, the case is the exposed one, so the matched odds ratio has no upper limit. Its exact %s%% lower limit is %.2f.", format(p$conf), lim[[3]]) else sprintf("The matched %s is %.2f (%s%% CI %.2f to %.2f).", names(t)[2], t[1, 2], format(p$conf), lim[[3]], lim[[4]]))
  })

# ---------- interaction on both scales ----------
# Works from the log relative risks b (first only, second only, both) and their covariance V.
.interaction_code <- r"---(
rr <- exp(b)
reri <- rr[3] - rr[1] - rr[2] + 1; g <- c(-rr[1], -rr[2], rr[3]); reri_se <- sqrt(drop(t(g) %*% V %*% g))
ap <- reri / rr[3]; g <- c(-rr[1] / rr[3], -rr[2] / rr[3], (rr[1] + rr[2] - 1) / rr[3]); ap_se <- sqrt(drop(t(g) %*% V %*% g))
synergy <- (rr[3] - 1) / (rr[1] + rr[2] - 2)
g <- c(-rr[1] / (rr[1] + rr[2] - 2), -rr[2] / (rr[1] + rr[2] - 2), rr[3] / (rr[3] - 1)); synergy_se <- sqrt(drop(t(g) %*% V %*% g))
mult <- exp(b[3] - b[1] - b[2]); g <- c(-1, -1, 1); mult_se <- sqrt(drop(t(g) %*% V %*% g))
# estimates and limits
groups <- exp(cbind(b, b - z * sqrt(diag(V)), b + z * sqrt(diag(V))))
measures <- rbind(RERI = reri + c(0, -1, 1) * z * reri_se, AP = ap + c(0, -1, 1) * z * ap_se, S = synergy * exp(c(0, -1, 1) * z * synergy_se), ratio_of_ratios = mult * exp(c(0, -1, 1) * z * mult_se))
)---"
interaction_blocks <- function(e, p, nx, nz, mn, nm = c("lower", "upper")) {
  rr <- unname(e$rr); g <- c("Neither", paste(nx, "only"), paste(nz, "only"), "Both")
  t0 <- data.frame(group = g, est = c(1, rr), lower = c(NA, e$groups[, 2]), upper = c(NA, e$groups[, 3])); names(t0)[2:4] <- c(mn, nm)
  exp_add <- rr[1] + rr[2] - 1; exp_mult <- rr[1] * rr[2]
  t1 <- data.frame(`if the two` = c("add up (no interaction on the additive scale)", "multiply (no interaction on the multiplicative scale)"), `expected for both` = c(exp_add, exp_mult), observed = rr[3], check.names = FALSE)
  synergy_ok <- is.finite(e$synergy) && e$synergy > 0 && rr[1] + rr[2] - 2 > 0
  lim <- e$measures; if (is.na(e$reri_se)) lim[, 1] <- c(e$reri, e$ap, e$synergy, e$mult); if (!synergy_ok) lim[3, ] <- NA
  m <- data.frame(measure = c("Relative excess risk due to interaction (RERI)", "Attributable proportion due to interaction (AP)", "Synergy index (S)", "Ratio of ratios (multiplicative)"), unname(as.data.frame(lim)), `no interaction` = c(0, 0, 1, 1), check.names = FALSE); names(m)[2:4] <- c("estimate", nm)
  parts <- data.frame(bar = factor(c(rep("Expected if they add up", 3), rep("Observed", 4)), c("Observed", "Expected if they add up")), part = factor(c("baseline", nx, nz, "baseline", nx, nz, "interaction"), c("interaction", nz, nx, "baseline")), y = c(1, rr[1] - 1, rr[2] - 1, 1, rr[1] - 1, rr[2] - 1, e$reri))
  draw <- all(parts$y >= 0)
  list(blocks = list(tbl(t0, paste("Each combination:", mn), "Compared with people who have neither."), tbl(t1, "Joint effect: observed against expected"),
      if (draw) plt(ggplot2::ggplot(parts, ggplot2::aes(.data$y, .data$bar, fill = .data$part)) + ggplot2::geom_col(width = 0.55, colour = "white", linewidth = 0.8) + ggplot2::scale_fill_manual(values = stats::setNames(c("#b8bec8", PAL[1], PAL[3], PAL[2]), c("baseline", nx, nz, "interaction")), breaks = c("baseline", nx, nz, "interaction")) + ggplot2::labs(x = mn, y = NULL, fill = NULL) + theme_epi(), "What the joint effect is made of", h = 2.8),
      tbl(m, "Measures of interaction", if (!synergy_ok) "The synergy index has no meaning when an exposure protects or the sum of the two excess risks is not above zero.")),
    review = list(if (min(rr[1:2]) < 1) finding("warn", "An exposure protects", "RERI, AP and S are meant for exposures that raise risk. Swap the categories so that the group with the lowest risk is the reference, then run again."),
      if (sign(e$reri) != sign(e$mult - 1) && abs(e$reri) > 0.05 && abs(e$mult - 1) > 0.02) finding("info", "The two scales disagree", "Whether there is interaction depends on the scale. For deciding whom to target, the additive scale counts cases and is the one to read."),
      finding("info", "Report the whole table", "Give the four groups with one reference, and both scales, so that readers can judge for themselves.")),
    interpretation = sprintf("With both, the %s is %.2f. Adding the two separate effects would give %.2f and multiplying them %.2f. RERI is %.2f%s.", mn, rr[3], exp_add, exp_mult, e$reri, if (is.na(e$reri_se)) "" else sprintf(" (CI %.2f to %.2f)", m[1, 3], m[1, 4])))
}
register("desc.interaction", "Describe", "Interaction between two exposures (additive and multiplicative)", group = "Association", pkgs = "sandwich",
  desc = "Do two exposures together do more than the sum, or the product, of what each does alone? Gives the four-group table, RERI, attributable proportion, synergy index and the ratio of ratios, with adjustment if you want it.",
  validated = "Formulas of Hosmer and Lemeshow (1992) as in Modern Epidemiology, ch. 16 and Szklo and Nieto, ch. 6; checked against epiR::epi.interaction.",
  assumptions = "Both exposures raise risk. In a case-control study the odds ratio stands in for the risk ratio, which needs a rare outcome or controls sampled from everyone at risk.",
  params = list(p_var("outcome", "Outcome"), p_level("event", "Outcome category that counts as the event", of = "outcome"), p_var("x", "First exposure"), p_level("xl", "Exposed category", of = "x"), p_var("z", "Second exposure"), p_level("zl", "Exposed category", of = "z"),
                p_var("covs", "Adjust for (optional)", multiple = TRUE, required = FALSE), p_choice("measure", "Measure", c("risk ratios (cohort, trial, cross-sectional)", "odds ratios (case control)"))),
  fn = function(p, df) {
    if (p$x == p$z) fail("Choose two different exposures."); vars <- c(p$outcome, p$x, p$z, p$covs); if (anyDuplicated(vars)) fail("A variable cannot play two parts. Untick it under \"Adjust for\"."); cc <- cc_note(df, vars); ev <- pick_level(df[[p$outcome]], p$event); xl <- pick_level(df[[p$x]], p$xl); zl <- pick_level(df[[p$z]], p$zl); rrs <- startsWith(p$measure, "risk")
    code <- paste0(fill(r"---(
d <- droplevels(df[complete.cases(df[, {{vars}}, drop = FALSE]), ])
d$.y <- as.integer(as.character(d${{y}}) == {{ev}}); d$.x1 <- as.character(d${{x}}) == {{xl}}; d$.z1 <- as.character(d${{z}}) == {{zl}}
d$.combo <- factor(1 + d$.x1 + 2 * d$.z1, 1:4, c("neither", "first", "second", "both"))
counts <- table(d$.combo, d$.y)
{{model}}
b <- unname(coef(fit)[2:4]); V <- unname({{V}}[2:4, 2:4])
)---", vars = qv(vars), y = bt(p$outcome), ev = q(ev), x = bt(p$x), xl = q(xl), z = bt(p$z), zl = q(zl), V = if (rrs) "sandwich::vcovHC(fit, type = \"HC0\")" else "vcov(fit)",
      model = sprintf(if (rrs) "# Poisson regression with robust errors estimates risk ratios\nfit <- glm(.y ~ .combo%s, family = poisson, data = d)" else "fit <- glm(.y ~ .combo%s, family = binomial, data = d)", if (length(unlist(p$covs))) paste0(" + ", rhs(p$covs)) else "")),
      "\nz <- 1.96\n", .interaction_code, if (rrs) r"---(
# Interaction as a difference of risk differences (no adjustment)
r <- counts[, 2] / rowSums(counts); contrast <- r[4] - r[2] - r[3] + r[1]
contrast_se <- sqrt(sum(r * (1 - r) / rowSums(counts)))
)---")
    e <- run_code(code, df); if (any(e$counts == 0)) fail("One of the four combinations has no events, or nothing but events, so the measures cannot be estimated.")
    nx <- paste0(p$x, " = ", xl); nz <- paste0(p$z, " = ", zl); o <- interaction_blocks(e, p, nx, nz, if (rrs) "risk ratio" else "odds ratio"); n <- rowSums(e$counts)
    ct <- data.frame(group = c("Neither", paste(nx, "only"), paste(nz, "only"), "Both"), n = n, events = e$counts[, 2]); if (rrs) ct$`risk (%)` <- 100 * e$counts[, 2] / n
    within_ <- function(i, j) { d <- e$b[j] - if (i) e$b[i] else 0; s <- sqrt(if (i) e$V[i, i] + e$V[j, j] - 2 * e$V[i, j] else e$V[j, j]); exp(d + c(0, -1.96, 1.96) * s) }
    si <- data.frame(effect = c(paste("Effect of", nx), paste("Effect of", nx), paste("Effect of", nz), paste("Effect of", nz)), among = c(paste("without", nz), paste("with", nz), paste("without", nx), paste("with", nx)), rbind(within_(0, 1), within_(2, 3), within_(0, 2), within_(1, 3))); names(si)[3:5] <- c(if (rrs) "risk ratio" else "odds ratio", "lower", "upper")
    res(txt(paste("Event:", p$outcome, "=", ev, "\n", cc$note)), tbl(ct, "Counts"), o$blocks, tbl(si, "Effect of each exposure within levels of the other"), if (rrs) tbl(data.frame(measure = "Interaction contrast (per 100 people)", estimate = 100 * e$contrast, lower = 100 * (e$contrast - 1.96 * e$contrast_se), upper = 100 * (e$contrast + 1.96 * e$contrast_se)), "Extra cases when both are present", "Unadjusted. Above zero: the pair causes more cases than the two apart."), code = code, review = c(list(missing_finding(cc), if (min(e$counts) < 5) finding("warn", "A small group", "One of the four groups has fewer than 5 events or non-events. Tests of interaction need far more people than tests of a single effect.")), o$review), interpretation = o$interpretation)
  })

register("desc.interactioncalc", "Describe", "Interaction calculator (from counts or relative risks)", group = "Association", data = FALSE,
  desc = "Type the four groups (neither, first only, second only, both) as counts, person-time or published relative risks. Compares the joint effect with the sum and the product of the separate effects.",
  validated = "Gordis, ch. 15: aflatoxin, hepatitis B and liver cancer. Szklo and Nieto, ch. 6: clubfoot, smoking and family history; expected joint effects.",
  params = list(p_choice("kind", "You have", c("cases and controls", "cases and people at risk", "cases and person-time", "relative risks only")), p_text("nx", "Name of the first exposure", "First exposure"), p_text("nz", "Name of the second exposure", "Second exposure"),
                only_if(p_table("counts", "The four groups", "In this order: neither, first only, second only, both. cases, then controls, people or person-time"), "kind", c("cases and controls", "cases and people at risk", "cases and person-time")),
                only_if(p_num("r10", "Relative risk, first only", min = 0), "kind", "relative risks only"), only_if(p_num("r01", "Relative risk, second only", min = 0), "kind", "relative risks only"), only_if(p_num("r11", "Relative risk, both", min = 0), "kind", "relative risks only"), conf_param()),
  fn = function(p, df) {
    z <- sprintf("\nz <- qnorm(1 - %s / 2)\n", format(1 - ci_pct(p)))
    if (p$kind == "relative risks only") { if (min(p$r10, p$r01, p$r11) <= 0) fail("Relative risks must be above zero."); code <- paste0(sprintf("b <- log(c(%s, %s, %s)); V <- matrix(NA_real_, 3, 3)   # no intervals without counts", p$r10, p$r01, p$r11), z, .interaction_code); mn <- "relative risk" }
    else {
      x <- typed(p$counts, c("cases", "others"), NULL, min_rows = 4, what = "table"); if (nrow(x$d) != 4) fail("Enter four rows: neither, first only, second only, both."); whole(x$d$cases); if (any(x$d <= 0)) fail("Every group needs at least one case and one non-case for these measures.")
      if (p$kind == "cases and people at risk" && any(x$d$cases >= x$d$others)) fail("The second number is everyone at risk in the group, so it must be larger than the number of cases.")
      mn <- c("cases and controls" = "odds ratio", "cases and people at risk" = "risk ratio", "cases and person-time" = "rate ratio")[[p$kind]]
      code <- paste0(x$code, "\nlevel <- log(d$cases / d$others)\nv <- ", c("odds ratio" = "1 / d$cases + 1 / d$others", "risk ratio" = "1 / d$cases - 1 / d$others", "rate ratio" = "1 / d$cases")[[mn]], "\nb <- level[2:4] - level[1]; V <- diag(v[2:4]) + v[1]   # the three share one reference group", z, .interaction_code)
    }
    e <- run_code(code); o <- interaction_blocks(e, p, p$nx, p$nz, mn, ci_names(p))
    rt <- if (mn %in% c("risk ratio", "rate ratio")) { r <- e$d$cases / e$d$others; u <- 1000; tbl(data.frame(group = c("Neither", paste(p$nx, "only"), paste(p$nz, "only"), "Both"), value = u * r, `excess over neither` = u * (r - r[1]), check.names = FALSE), "Rates or risks per 1,000", sprintf("If the two only added up, both together would give %s per 1,000. The observed value is %s.", fmt_n(u * (r[2] + r[3] - r[1]), 2), fmt_n(u * r[4], 2))) }
    res(rt, o$blocks, code = code, review = o$review, interpretation = o$interpretation)
  })

# ---------- P-value function ----------
register("desc.pvalue", "Describe", "P-value function, compatibility intervals and likelihood", group = "Association", data = FALSE,
  desc = "Shows how compatible the data are with every possible size of effect, not only with no effect. Start from a published estimate and interval, from two rates, or from a 2 by 2 table.",
  validated = "Modern Epidemiology, ch. 10: rate ratio 3.1 from 9 and 2 cases (likelihood interval 0.79 to 20). Exact limits checked against stats::poisson.test (0.64 to 29.5).",
  params = list(p_choice("kind", "Start from", c("an estimate and its confidence interval", "two rates (exact)", "a 2 by 2 table (exact odds ratio)")),
                only_if(p_choice("scale", "The estimate is a", c("ratio (RR, OR, HR)", "difference")), "kind", "an estimate and its confidence interval"), only_if(p_num("est", "Estimate"), "kind", "an estimate and its confidence interval"), only_if(p_num("lower", "Lower limit"), "kind", "an estimate and its confidence interval"), only_if(p_num("upper", "Upper limit"), "kind", "an estimate and its confidence interval"), only_if(p_num("level", "Confidence level of that interval (%)", 95, min = 50, max = 99.9), "kind", "an estimate and its confidence interval"),
                only_if(p_num("a1", "Cases, exposed", min = 0), "kind", c("two rates (exact)", "a 2 by 2 table (exact odds ratio)")), only_if(p_num("a0", "Cases, unexposed", min = 0), "kind", c("two rates (exact)", "a 2 by 2 table (exact odds ratio)")),
                only_if(p_num("t1", "Person-time, exposed", min = 0), "kind", "two rates (exact)"), only_if(p_num("t0", "Person-time, unexposed", min = 0), "kind", "two rates (exact)"), only_if(p_num("b1", "Non-cases, exposed", min = 0), "kind", "a 2 by 2 table (exact odds ratio)"), only_if(p_num("b0", "Non-cases, unexposed", min = 0), "kind", "a 2 by 2 table (exact odds ratio)"),
                p_text("test", "P values for these effect sizes (optional)", help = "Values separated by commas, for example 0.5, 1.5, 2.")),
  fn = function(p, df) {
    ratio <- p$kind != "an estimate and its confidence interval" || startsWith(p$scale, "ratio")
    if (p$kind == "an estimate and its confidence interval") {
      if (!(p$lower < p$est && p$est < p$upper)) fail("The estimate must lie between its two limits."); if (ratio && p$lower <= 0) fail("Limits of a ratio must be above zero.")
      code <- fill(r"---(
tr <- {{tr}}; back <- {{back}}
est <- tr({{est}}); se <- (tr({{hi}}) - tr({{lo}})) / (2 * qnorm(1 - {{a}} / 2))
p_value <- function(x) 2 * pnorm(-abs(tr(x) - est) / se)
likelihood <- function(x) exp(-((tr(x) - est) / se)^2 / 2)      # relative to the best supported value
centre <- back(est)
grid <- back(est + seq(-4, 4, length.out = 401) * se)
interval <- function(level) back(est + c(-1, 1) * qnorm(1 - (1 - level) / 2) * se)
support <- back(est + c(-1, 1) * sqrt(2 * log(7)) * se)          # at least one seventh of the best support
)---", tr = if (ratio) "log" else "identity", back = if (ratio) "exp" else "identity", est = p$est, lo = p$lower, hi = p$upper, a = format(1 - p$level / 100))
    } else {
      whole(p$a1, p$a0, p$b1, p$b0); if (min(p$a1, p$a0) == 0 || (p$kind != "two rates (exact)" && min(p$b1, p$b0) == 0)) fail("This curve needs at least one person in every cell.")
      code <- paste0(if (p$kind == "two rates (exact)") { if (min(p$t1, p$t0) <= 0) fail("Person-time must be more than zero."); fill(r"---(
A1 <- {{a1}}; A0 <- {{a0}}; T1 <- {{t1}}; T0 <- {{t0}}; M <- A1 + A0
prob <- function(x, k) dbinom(k, M, x * T1 / (x * T1 + T0))      # exposed cases, given all cases, when the rate ratio is x
values <- 0:M
centre <- (A1 / T1) / (A0 / T0)
)---", a1 = p$a1, a0 = p$a0, t1 = p$t1, t0 = p$t0) } else fill(r"---(
A1 <- {{a1}}; A0 <- {{a0}}; B1 <- {{b1}}; B0 <- {{b0}}; N1 <- A1 + B1; N0 <- A0 + B0; M <- A1 + A0
values <- max(0, M - N0):min(M, N1)
prob <- function(x, k) { l <- lchoose(N1, values) + lchoose(N0, M - values) + values * log(x); w <- exp(l - max(l)); (w / sum(w))[match(k, values)] }   # all margins fixed
centre <- exp(optimize(function(l) log(prob(exp(l), A1)), c(-15, 15), maximum = TRUE, tol = 1e-9)$maximum)
)---", a1 = p$a1, a0 = p$a0, b1 = p$b1, b0 = p$b0), r"---(
tails <- function(x, w) { f <- prob(x, values); c(sum(f[values > A1]) + w * prob(x, A1), sum(f[values < A1]) + w * prob(x, A1)) }
p_value <- function(x) vapply(x, function(v) min(1, 2 * min(tails(v, 0.5))), 1)       # mid-P
likelihood <- function(x) vapply(x, function(v) prob(v, A1), 1) / prob(centre, A1)
root <- function(f) exp(uniroot(f, c(-20, 20), tol = 1e-9, extendInt = "yes")$root)
interval <- function(level, w = 0.5) c(root(function(l) tails(exp(l), w)[1] - (1 - level) / 2), root(function(l) tails(exp(l), w)[2] - (1 - level) / 2))
edge <- function(l) log(likelihood(exp(l))) + log(7)
support <- exp(c(uniroot(edge, c(log(centre) - 10, log(centre)), extendInt = "upX")$root, uniroot(edge, c(log(centre), log(centre) + 10), extendInt = "downX")$root))
grid <- exp(seq(log(interval(0.999)[1]), log(interval(0.999)[2]), length.out = 301))
exact95 <- interval(0.95, 1)
)---")
    }
    ask <- num(strsplit(p$test %||% "", ",")[[1]]); ask <- ask[!is.na(ask)]; null <- if (ratio) 1 else 0; if (ratio && any(ask <= 0)) fail("Effect sizes of a ratio must be above zero.")
    code <- paste0(code, "\nask <- ", lit(unique(c(null, ask))), "\ncurve <- data.frame(effect = grid, p = p_value(grid), likelihood = likelihood(grid))\nlevels <- c(0.5, 0.8, 0.9, 0.95, 0.99); intervals <- t(sapply(levels, interval))")
    e <- run_code(code); a <- data.frame(`effect size` = e$ask, p = e$p_value(e$ask), `bits of information against it` = -log2(e$p_value(e$ask)), `relative support` = e$likelihood(e$ask), check.names = FALSE)
    iv <- data.frame(interval = c(paste0(100 * e$levels, "%", if (!is.null(e$exact95)) " (mid-P)" else ""), if (!is.null(e$exact95)) "95% (exact)", "Likelihood (at least 1/7 of the best support)"), lower = c(e$intervals[, 1], e$exact95[1], e$support[1]), upper = c(e$intervals[, 2], e$exact95[2], e$support[2]))
    g <- function(y, lab, col, h) { q1 <- ggplot2::ggplot(e$curve, ggplot2::aes(.data$effect, .data[[y]])) + ggplot2::geom_vline(xintercept = null, linetype = 2, colour = "grey55") + ggplot2::geom_hline(yintercept = h, linetype = 3, colour = "grey55") + ggplot2::geom_line(colour = col, linewidth = 1) + ggplot2::labs(x = if (ratio) "Ratio" else "Difference", y = lab) + theme_epi(); if (ratio) q1 + ggplot2::scale_x_log10() else q1 }
    p0 <- a$p[1]; typed_ci <- is.null(e$exact95); off <- if (typed_ci) abs(e$est - (e$tr(p$lower) + e$tr(p$upper)) / 2) / e$se else 0
    # The effect on the other side of the estimate that has the same p value as no effect
    twin <- if (p0 > 0.99 || p0 <= 0.05) NA else if (typed_ci) e$back(2 * e$est - e$tr(null)) else { far <- log(e$interval(0.999)[if (e$centre > 1) 2 else 1]); exp(stats::uniroot(function(l) e$p_value(exp(l)) - p0, sort(c(log(e$centre), far)))$root) }
    res(tbl(a, "How compatible are the data with each effect size?", "The bits of information are the surprise value: 1 bit is one head in one coin toss, 4 bits four heads in a row."), tbl(iv, "Nested intervals", sprintf("Best supported value: %s.", fmt_n(e$centre))), plt(g("p", "p value", PAL[1], 0.05), "P-value function"), plt(g("likelihood", "Relative likelihood", PAL[2], 1 / 7), "Likelihood function"), code = code,
      review = list(if (off > 0.1) finding("warn", "The estimate is not in the middle of its interval", sprintf("The curve assumes that it is%s, and uses only the width of the interval you typed. Its limits therefore differ from yours. Check the numbers for a typing error. If they are right, as with exact limits, start from the counts instead.", if (ratio) ", on the log scale" else "")),
        if (p0 > 0.05) finding("warn", "A large p value is not evidence of no effect", if (is.na(twin)) sprintf("No effect has p = %s, but so have small effects in either direction. The intervals show how large an effect the data still allow.", fmt_p(p0)) else sprintf("No effect has p = %s, and so has an effect of about %s, on the other side of the estimate.", fmt_p(p0), fmt_n(twin, 2))) else finding("info", "Read the width, not only the null", "A narrow curve around a small effect can have a tiny p value and still rule out any effect that matters.")),
      interpretation = sprintf("The data fit best with %s, and fit reasonably (p above 0.05) with anything from %s to %s.", fmt_n(e$centre, 2), fmt_n(e$intervals[4, 1], 2), fmt_n(e$intervals[4, 2], 2)))
  })
