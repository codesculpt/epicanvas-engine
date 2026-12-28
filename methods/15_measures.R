# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Dose and response, converting measures, standardised comparisons, mortality measures, impact and outbreak timing.

# ---------- trend across ordered categories ----------
register("desc.trend", "Describe", "Dose-response: trend across exposure categories", group = "Association",
  desc = "Odds or rates at each level of an ordered exposure, compared with a reference level and with the level just below, a trend test with the scores you choose, a test for departure from a straight trend, and a smoothed curve.",
  validated = "Modern Epidemiology, ch. 17: fruit and vegetables and colon polyps (trend chi -3.33; Pearson 9.1). Szklo and Nieto, app. B: Mantel's test (9.65 and 10.08).",
  assumptions = "Levels have a natural order. The trend test looks for a straight line on the chosen scores and can miss a U-shaped relation.",
  params = list(p_choice("design", "Data", c("cases and non-cases", "cases and person-time")), p_var("exposure", "Exposure (a number, or ordered categories)"),
                only_if(p_var("outcome", "Outcome", required = FALSE), "design", "cases and non-cases"), only_if(p_level("event", "Outcome category that counts as a case", of = "outcome"), "design", "cases and non-cases"), only_if(p_var("weight", "People in each row (optional)", kind = "numeric", required = FALSE, help = "For data that are already counts."), "design", "cases and non-cases"),
                only_if(p_var("cases", "Cases", kind = "numeric", required = FALSE), "design", "cases and person-time"), only_if(p_var("pt", "Person-time", kind = "numeric", required = FALSE), "design", "cases and person-time"),
                p_text("cuts", "Cut a numeric exposure at (optional)", help = "Upper limits of the categories, separated by commas. Empty: five groups of similar size if there are more than 10 values."),
                p_choice("score", "Scores for the trend", c("mean exposure in the category", "category number", "my own")), only_if(p_text("own", "My scores, lowest category first"), "score", "my own"), p_choice("ref", "Reference category", c("lowest", "highest")), p_var("stratum", "Stratify by (optional)", kind = "categorical", required = FALSE)),
  fn = function(p, df) {
    cnc <- p$design == "cases and non-cases"; if (cnc && !has(p$outcome)) fail("Choose the outcome."); if (!cnc && !(has(p$cases) && has(p$pt))) fail("Choose the cases and the person-time.")
    vars <- c(p$exposure, if (cnc) c(p$outcome, p$weight) else c(p$cases, p$pt), p$stratum); cc <- cc_note(df, vars); x <- df[[p$exposure]]; numx <- is.numeric(x); if (cnc) ev <- pick_level(df[[p$outcome]], p$event)
    cuts <- num(strsplit(p$cuts %||% "", ",")[[1]]); cuts <- sort(cuts[!is.na(cuts)]); if (length(cuts) && !numx) fail("Cut points need a numeric exposure.")
    cutline <- if (!numx) "d$level <- if (is.factor(d$x)) droplevels(d$x) else factor(d$x); d$value <- as.integer(d$level)" else if (length(cuts)) sprintf("d$level <- droplevels(cut(d$x, c(-Inf, %s, Inf))); d$value <- d$x", paste(cuts, collapse = ", ")) else if (length(unique(stats::na.omit(x))) > 10) "d$level <- droplevels(cut(d$x, unique(quantile(d$x, 0:5 / 5)), include.lowest = TRUE)); d$value <- d$x" else "d$level <- factor(d$x); d$value <- d$x"
    st <- if (has(p$stratum)) sprintf("factor(d$%s)", bt(p$stratum)) else "factor(\"all\")"
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), ]
{{prep}}
{{cut}}
size <- {{size}}
t <- data.frame(level = levels(d$level), cases = tapply(d$n1, d$level, sum), other = tapply(d$n0, d$level, sum), mean = tapply(d$value * size, d$level, sum) / tapply(size, d$level, sum))
t$score <- {{score}}
d$s <- t$score[as.integer(d$level)]
# Observed sum of the cases' scores, and its expected value and variance within strata if exposure did not matter
parts <- do.call(rbind, lapply(split(d, d$stratum), function(k) {
  M <- sum(k$n1); {{nm}}; w <- {{w}}; mean_s <- sum(w * k$s) / N; var_s <- sum(w * k$s^2) / N - mean_s^2
  data.frame(S = sum(k$n1 * k$s), E = M * mean_s, V = {{V}}) }))
trend <- (sum(parts$S) - sum(parts$E)) / sqrt(sum(parts$V))
{{pearson}}
g <- {{model}}
categories <- glm({{lhs}} ~ {{rel}}(level){{strat}}, family = {{fam}}, data = g{{off}})
line <- glm({{lhs}} ~ score{{strat}}, family = {{fam}}, data = g{{off}})
departure <- c(chisq = deviance(line) - deviance(categories), df = df.residual(line) - df.residual(categories))
fit <- categories
)---", vars = qv(vars), cut = cutline,
      prep = if (cnc) sprintf("w <- %s; case <- as.character(d$%s) == %s\nd <- data.frame(x = d$%s, stratum = %s, n1 = w * case, n0 = w * !case)", if (has(p$weight)) paste0("d$", bt(p$weight)) else "rep(1, nrow(d))", bt(p$outcome), q(ev), bt(p$exposure), st) else sprintf("d <- data.frame(x = d$%s, stratum = %s, n1 = d$%s, n0 = d$%s)", bt(p$exposure), st, bt(p$cases), bt(p$pt)),
      size = if (cnc) "d$n1 + d$n0" else "d$n0",
      score = switch(p$score, "mean exposure in the category" = "t$mean", "category number" = "seq_len(nrow(t))", { o <- num(strsplit(p$own %||% "", ",")[[1]]); if (!length(o) || anyNA(o)) fail("Type your scores as numbers separated by commas."); lit(o) }),
      nm = if (cnc) "N <- sum(k$n1 + k$n0)" else "N <- sum(k$n0)", w = if (cnc) "k$n1 + k$n0" else "k$n0", V = if (cnc) "M * (N - M) / (N - 1) * var_s" else "M * var_s",
      pearson = if (cnc) "e <- cbind(t$cases + t$other) %*% c(sum(t$cases), sum(t$other)) / sum(t$cases + t$other)\npearson <- sum((as.matrix(t[c(\"cases\", \"other\")]) - e)^2 / e)" else "e <- sum(t$cases) * t$other / sum(t$other); pearson <- sum((t$cases - e)^2 / e)",
      model = "aggregate(cbind(n1, n0) ~ level + stratum, data = d, FUN = sum); g$score <- t$score[as.integer(g$level)]", lhs = if (cnc) "cbind(n1, n0)" else "n1", rel = if (p$ref == "highest") "relevel_last" else "identity", fam = if (cnc) "binomial" else "poisson", strat = if (has(p$stratum)) " + stratum" else "", off = if (cnc) "" else ", offset = log(n0)")
    if (p$ref == "highest") code <- sub("g <- aggregate", "relevel_last <- function(f) relevel(f, ref = tail(levels(f), 1))\ng <- aggregate", code, fixed = TRUE) else code <- gsub("identity(level)", "level", code, fixed = TRUE)
    e <- run_code(code, df); t <- e$t; k <- nrow(t); if (k < 2) fail("There is only one exposure category."); if (length(t$score) != k || anyNA(t$score)) fail(sprintf("There are %d categories, so %d scores are needed.", k, k))
    mn <- if (cnc) "odds ratio" else "rate ratio"; b <- stats::coef(e$categories); V <- stats::vcov(e$categories); r <- if (p$ref == "highest") k else 1; at <- function(i) if (i == r) 0 else which(names(b) == paste0(if (p$ref == "highest") "relevel_last(level)" else "level", t$level[i]))
    pair <- function(i, j) { L <- rep(0, length(b)); if (at(i)) L[at(i)] <- 1; if (at(j)) L[at(j)] <- L[at(j)] - 1; if (all(L == 0)) return(c(1, NA, NA)); s <- sqrt(drop(L %*% V %*% L)); exp(sum(L * b) + c(0, -1.96, 1.96) * s) }
    zero <- any(t$cases == 0) || (cnc && any(t$other == 0)); a <- t(vapply(seq_len(k), pair, numeric(3), j = r)); s <- rbind(c(NA, NA, NA), t(vapply(2:k, function(i) pair(i, i - 1), numeric(3)))); say <- function(m) ifelse(is.na(m[, 2]), ifelse(is.na(m[, 1]), "", "1 (reference)"), sprintf("%s (%s to %s)", fmt_n(m[, 1], 2), fmt_n(m[, 2], 2), fmt_n(m[, 3], 2)))
    o <- data.frame(category = t$level, score = t$score, cases = t$cases, other = t$other, ratio = if (cnc) t$cases / t$other else 1000 * t$cases / t$other, against_ref = say(a), against_last = say(s)); names(o)[4:7] <- c(if (cnc) "non-cases" else "person-time", if (cnc) "case to non-case ratio" else "rate per 1,000", paste0(mn, " against the ", p$ref), "against the level below")
    te <- data.frame(test = c("Any difference between categories (Pearson)", "Trend over the scores (Mantel)", "Departure from that trend"), `chi-square` = c(e$pearson, e$trend^2, e$departure[["chisq"]]), df = c(k - 1, 1, e$departure[["df"]]), check.names = FALSE); if (te$df[3] < 1) te <- te[1:2, ]; te$p <- stats::pchisq(te[[2]], te$df, lower.tail = FALSE)
    bl <- summary(e$line)$coefficients["score", ]; pd <- data.frame(x = t$score, y = if (cnc) t$cases / t$other else 1000 * t$cases / t$other); pd$se <- sqrt(1 / t$cases + if (cnc) 1 / t$other else 0); pd$lo <- pd$y * exp(-1.96 * pd$se); pd$hi <- pd$y * exp(1.96 * pd$se); pd <- pd[is.finite(pd$se), ]
    sm <- if (k >= 5 && nrow(pd) >= 5) { h <- diff(range(t$score)) / 4; xs <- seq(min(t$score), max(t$score), length.out = 80); data.frame(x = xs, y = vapply(xs, function(x0) { w <- pmax(0, 1 - (t$score - x0)^2 / h^2); sum(w * t$cases) / sum(w * t$other) }, 1) * if (cnc) 1 else 1000) }
    res(txt(paste(c(if (cnc) paste("Case:", p$outcome, "=", ev), cc$note), collapse = "\n")), tbl(o, "Exposure categories"), plt({ g1 <- ggplot2::ggplot(pd, ggplot2::aes(.data$x, .data$y)) + ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), width = 0, colour = PAL[1], alpha = 0.6) + ggplot2::geom_point(colour = PAL[1], size = 2.6) + ggplot2::scale_y_log10() + ggplot2::labs(x = "Score", y = if (cnc) "Case to non-case ratio" else "Rate per 1,000", caption = if (!is.null(sm)) "Line: weighted moving average over a quarter of the range") + theme_epi(); if (!is.null(sm)) g1 + ggplot2::geom_line(data = sm[is.finite(sm$y) & sm$y > 0, ], colour = PAL[2], linewidth = 0.9) else g1 }, "Dose and response"), tbl(te, "Tests"), tbl(data.frame(measure = paste(mn, "per one unit of score"), estimate = exp(bl[1]), lower = exp(bl[1] - 1.96 * bl[2]), upper = exp(bl[1] + 1.96 * bl[2]), p = bl[4]), "Slope of the trend"), code = code,
        review = list(missing_finding(cc), if (zero) finding("warn", "An empty category", "A category with no cases, or only cases, has no usable ratio. Join it with its neighbour."), if (p$score == "category number") finding("info", "Category numbers as scores", "This assumes that each step is the same size. Mean exposure in the category is usually closer to the truth."),
          if (nrow(te) == 3 && te$p[3] < 0.1) finding("warn", "The relation is not a straight line", sprintf("Departure from trend has p = %s. Describe the shape, and try a spline or fractional polynomials.", fmt_p(te$p[3]))), if (te$p[2] < 0.05 && te$p[1] < 0.05) finding("info", "A trend is not proof of a dose-response at every level", "The unexposed, or one extreme group, can produce a trend on its own. Look at the ratios between neighbouring levels.")),
        interpretation = sprintf("Trend over the scores: chi-square %.2f, p %s. Each unit of score multiplies the %s by %.3f.", e$trend^2, sub("^([0-9])", "= \\1", fmt_p(te$p[2])), if (cnc) "odds" else "rate", exp(bl[1])))
  })

# ---------- one exposure, several outcomes ----------
register("desc.outcomes", "Describe", "One exposure, several outcomes", group = "Association", pkgs = "nnet",
  desc = "Is an exposure related to any of several diseases, and to some more than others? Compares each outcome with the same reference group and tests them one by one, together, and against each other.",
  validated = "Comparison of several outcomes as in Modern Epidemiology, ch. 17. Odds ratios checked against separate 2 by 2 tables, and the joint test against the likelihood ratio from stats::loglin.",
  params = list(p_var("exposure", "Exposure", help = "Categories, or a number for a trend."), p_level("xref", "Reference exposure category", of = "exposure"), p_var("outcome", "Outcome with several categories", kind = "categorical"), p_level("ref", "Reference outcome (for example, controls)", of = "outcome", required = TRUE),
                p_var("weight", "People in each row (optional)", kind = "numeric", required = FALSE, help = "For data that are already counts."), p_var("covs", "Adjust for (optional)", multiple = TRUE, required = FALSE)),
  fn = function(p, df) {
    vars <- c(p$exposure, p$outcome, p$weight, p$covs); cc <- cc_note(df, vars); x <- df[[p$exposure]]; cont <- is.numeric(x) && length(unique(stats::na.omit(x))) > 6; lv <- sort(unique(as.character(stats::na.omit(x)))); xr <- if (has(p$xref)) p$xref else setdiff(lv, pick_level(x))[1]
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), ]
d$.y <- relevel(factor(d${{y}}), ref = {{ref}}); d$.x <- {{x}}; d$.w <- {{w}}
fit <- multinom(.y ~ .x{{covs}}, data = d, weights = .w, trace = FALSE, maxit = 500)
none <- multinom(.y ~ {{null}}, data = d, weights = .w, trace = FALSE, maxit = 500)
B <- coef(fit); V <- vcov(fit); if (is.null(dim(B))) B <- matrix(B, 1, dimnames = list(levels(d$.y)[2], names(B)))
terms <- grep("^[.]x", colnames(B), value = TRUE)
joint <- c(chisq = deviance(none) - deviance(fit), df = length(terms) * nrow(B))
# The same effect on every outcome? Wald test of the differences
b <- as.vector(t(B[, terms, drop = FALSE])); id <- as.vector(t(outer(rownames(B), terms, paste, sep = ":"))); Vb <- V[id, id, drop = FALSE]
L <- if (nrow(B) > 1) cbind(diag(nrow(B) - 1), -1) %x% diag(length(terms))
same <- if (nrow(B) > 1) c(chisq = drop(t(L %*% b) %*% solve(L %*% Vb %*% t(L)) %*% (L %*% b)), df = nrow(L))
)---", vars = qv(vars), y = bt(p$outcome), ref = q(p$ref), x = if (cont) paste0("d$", bt(p$exposure)) else sprintf("relevel(factor(d$%s), ref = %s)", bt(p$exposure), q(xr)), w = if (has(p$weight)) paste0("d$", bt(p$weight)) else "1", covs = if (length(unlist(p$covs))) paste0(" + ", rhs(p$covs)) else "", null = if (length(unlist(p$covs))) rhs(p$covs) else "1")
    e <- run_code(code, df); se <- sqrt(diag(e$Vb)); grd <- expand.grid(term = e$terms, outcome = rownames(e$B), stringsAsFactors = FALSE)
    o <- data.frame(outcome = grd$outcome, exposure = if (cont) paste(p$exposure, "(per unit)") else paste0(p$exposure, ": ", sub("^\\.x", "", grd$term)), `odds ratio` = exp(e$b), lower = exp(e$b - 1.96 * se), upper = exp(e$b + 1.96 * se), p = 2 * stats::pnorm(-abs(e$b / se)), check.names = FALSE)
    te <- data.frame(test = c("Exposure related to any of the outcomes", if (!is.null(e$same)) "Same effect on every outcome"), `chi-square` = c(e$joint[["chisq"]], if (!is.null(e$same)) e$same[["chisq"]]), df = c(e$joint[["df"]], if (!is.null(e$same)) e$same[["df"]]), check.names = FALSE); te$p <- stats::pchisq(te[[2]], te$df, lower.tail = FALSE)
    ct <- if (!cont) { m <- stats::xtabs(.w ~ .y + .x, data = e$d); m2 <- as.data.frame.matrix(m); cbind(outcome = rownames(m2), m2) }; fp <- data.frame(label = if (length(e$terms) > 1) paste(o$outcome, "|", sub("^\\.x", "", grd$term)) else o$outcome, est = o[[3]], lower = o$lower, upper = o$upper)
    res(txt(sprintf("Every outcome is compared with %s = %s%s. %s", p$outcome, p$ref, if (cont) "" else sprintf(", and every exposure category with %s", xr), cc$note)), if (!is.null(ct)) tbl(ct, "Counts"), tbl(o, "Odds ratios"), plt(forest_plot(fp, xlab = "Odds ratio"), "Odds ratios by outcome", h = max(3, 1.4 + 0.3 * nrow(fp))), tbl(te, "Joint tests"), code = code,
        review = list(missing_finding(cc), if (sum(o$p < 0.05) && te$p[1] > 0.1) finding("warn", "One small p value among several", "The joint test shows little association with the outcomes as a group. Report every outcome you looked at, not only the one that stood out."), finding("info", "Single and joint tests answer different questions", "Is this outcome related to the exposure? Use its own interval. Is any of them? Use the joint test.")),
        interpretation = sprintf("Joint test over %d outcomes: p %s. %s", nrow(e$B), sub("^([0-9])", "= \\1", fmt_p(te$p[1])), if (nrow(te) > 1) sprintf("Test that the effect is the same for all: p %s.", sub("^([0-9])", "= \\1", fmt_p(te$p[2]))) else ""))
  })

# ---------- prevalence, incidence and duration ----------
register("desc.previnc", "Describe", "Prevalence, incidence and duration", group = "Frequency", data = FALSE,
  desc = "In a stable population any two of these give the third. For two groups, shows how far a prevalence ratio is from the rate ratio, because of duration and because prevalence is bounded.",
  validated = "Szklo and Nieto, ch. 2 and 4: prevalence odds = incidence x duration (0.56/0.44/0.05 = 25.5 years). Modern Epidemiology, ch. 3.",
  assumptions = "Steady state: incidence and duration have been constant, and people do not move in or out because of the disease.",
  params = list(p_choice("kind", "Question", c("find the duration", "find the prevalence", "find the incidence", "compare two groups")),
                only_if(p_num("P", "Prevalence (%)", min = 0.0001, max = 99.9999), "kind", c("find the duration", "find the incidence")), only_if(p_num("I", "Incidence rate (per 1,000 a year)", min = 0, help = "Among people without the disease."), "kind", c("find the duration", "find the prevalence")), only_if(p_num("D", "Average duration (years)", min = 0), "kind", c("find the prevalence", "find the incidence")),
                only_if(p_num("I1", "Incidence in the exposed (per 1,000 a year)", min = 0), "kind", "compare two groups"), only_if(p_num("D1", "Duration in the exposed (years)", min = 0), "kind", "compare two groups"), only_if(p_num("I0", "Incidence in the unexposed (per 1,000 a year)", min = 0), "kind", "compare two groups"), only_if(p_num("D0", "Duration in the unexposed (years)", min = 0), "kind", "compare two groups")),
  fn = function(p, df) {
    if (p$kind == "compare two groups") {
      if (min(p$I1, p$D1, p$I0, p$D0) <= 0) fail("Incidence and duration must be above zero.")
      code <- fill("I <- c({{a}}, {{b}}) / 1000; D <- c({{c}}, {{d}})     # exposed, unexposed\nodds <- I * D; P <- odds / (1 + odds)\nrate_ratio <- I[1] / I[2]; duration_ratio <- D[1] / D[2]\nprevalence_odds_ratio <- odds[1] / odds[2]; prevalence_ratio <- P[1] / P[2]\ncomplement <- (1 - P[1]) / (1 - P[2])                 # prevalence ratio = rate ratio x duration ratio x this", a = p$I1, b = p$I0, c = p$D1, d = p$D0); e <- run_code(code)
      return(res(tbl(data.frame(group = c("exposed", "unexposed"), `incidence per 1,000` = 1000 * e$I, `duration (years)` = e$D, `prevalence (%)` = 100 * e$P, check.names = FALSE), "The two groups"), tbl(data.frame(measure = c("Rate ratio", "Prevalence odds ratio", "Prevalence ratio"), value = c(e$rate_ratio, e$prevalence_odds_ratio, e$prevalence_ratio), `times the rate ratio` = c(1, e$duration_ratio, e$prevalence_ratio / e$rate_ratio), check.names = FALSE), "What a cross-sectional study would report"),
        tbl(data.frame(source = c("Difference in duration", "Prevalence cannot exceed 100%"), factor = c(e$duration_ratio, e$complement)), "Why the prevalence ratio differs", "Prevalence ratio = rate ratio x the two factors."), code = code, review = list(if (abs(e$duration_ratio - 1) > 0.05) finding("warn", "Duration differs", "The exposure changes how long people live with the disease, so prevalence does not reflect causes of the disease alone.")), interpretation = sprintf("The rate ratio is %.2f, but a cross-sectional study would find a prevalence ratio of %.2f.", e$rate_ratio, e$prevalence_ratio)))
    }
    set <- c(if (p$kind != "find the prevalence") sprintf("P <- %s / 100", p$P), if (p$kind != "find the incidence") sprintf("I <- %s / 1000", p$I), if (p$kind != "find the duration") sprintf("D <- %s", p$D)); if (p$kind != "find the incidence" && p$I <= 0 || p$kind != "find the duration" && p$D <= 0) fail("Incidence and duration must be above zero.")
    code <- paste(c(set, switch(p$kind, "find the duration" = "D <- P / (1 - P) / I", "find the prevalence" = "P <- I * D / (1 + I * D)", "I <- P / (1 - P) / D"), "rough <- I * D                     # the short cut that ignores 1 - P"), collapse = "\n"); e <- run_code(code)
    res(tbl(data.frame(quantity = c("Prevalence (%)", "Prevalence odds", "Incidence per 1,000 a year", "Average duration (years)"), value = c(100 * e$P, e$P / (1 - e$P), 1000 * e$I, e$D)), "In a stable population", "Prevalence / (1 - prevalence) = incidence x duration."), if (p$kind == "find the prevalence") tbl(data.frame(method = c("Exact relation", "Short cut: incidence x duration"), `prevalence (%)` = 100 * c(e$P, e$rough), check.names = FALSE), "How good is the short cut?"), code = code,
        review = list(if (e$P > 0.1) finding("info", "The disease is common", "The short cut, prevalence = incidence x duration, is only good when prevalence is low.")), interpretation = switch(p$kind, "find the duration" = sprintf("People live with the disease for %.1f years on average.", e$D), "find the prevalence" = sprintf("Expected prevalence is %.2f%%.", 100 * e$P), sprintf("The incidence behind this prevalence is %.2f per 1,000 a year.", 1000 * e$I)))
  })

# ---------- converting measures ----------
register("desc.convert", "Describe", "Convert between odds ratio, risk ratio, rate and risk", group = "Association", data = FALSE,
  desc = "Turns an odds ratio or hazard ratio into a risk ratio for a baseline risk you give, a risk ratio into an odds ratio, and rates into risks and back. Also restates a ratio for another number of units, or in amounts of another risk factor, and takes people who can no longer get the disease out of a rate.",
  validated = "Szklo and Nieto, ch. 3: odds ratio 2.5 with baseline risk 0.30 is a risk ratio of 1.72. Modern Epidemiology, ch. 3: exponential formula (0.517 against a true 0.555).",
  assumptions = "The estimate is not confounded, and the baseline risk belongs to the same kind of people.",
  params = list(p_choice("kind", "Convert", c("odds ratio to risk ratio", "risk ratio to odds ratio", "hazard or rate ratio to risk ratio", "rates over time to a risk", "risk to a rate", "ratio for another number of units", "one factor in units of another", "rate among people still at risk")),
                only_if(p_num("est", "Ratio", min = 0), "kind", c("odds ratio to risk ratio", "risk ratio to odds ratio", "hazard or rate ratio to risk ratio")), only_if(p_num("lower", "Lower limit (optional)", min = 0, required = FALSE), "kind", c("odds ratio to risk ratio", "risk ratio to odds ratio", "hazard or rate ratio to risk ratio")), only_if(p_num("upper", "Upper limit (optional)", min = 0, required = FALSE), "kind", c("odds ratio to risk ratio", "risk ratio to odds ratio", "hazard or rate ratio to risk ratio")),
                only_if(p_num("p0", "Risk in the unexposed (%)", min = 0.0001, max = 99.9999), "kind", c("odds ratio to risk ratio", "risk ratio to odds ratio", "hazard or rate ratio to risk ratio")),
                only_if(p_table("rates", "Periods", "length of the period, rate during it per 1,000 person-years"), "kind", "rates over time to a risk"), only_if(p_num("risk", "Risk (%)", min = 0, max = 99.9999), "kind", "risk to a rate"), only_if(p_num("years", "Over how many years", min = 0), "kind", "risk to a rate"),
                only_if(p_num("ratio", "Ratio", min = 0.0001), "kind", c("ratio for another number of units", "one factor in units of another")), only_if(p_num("ratio_l", "Its lower limit (optional)", min = 0.0001, required = FALSE), "kind", "ratio for another number of units"), only_if(p_num("ratio_u", "Its upper limit (optional)", min = 0.0001, required = FALSE), "kind", "ratio for another number of units"),
                only_if(p_num("per", "It belongs to this many units", 1, min = 0.0001), "kind", "ratio for another number of units"), only_if(p_num("new", "Wanted for this many units", 5), "kind", "ratio for another number of units"), only_if(p_num("other", "Ratio of the other factor, for one unit of it", min = 0.0001, help = "For example 1.05 for each year of age."), "kind", "one factor in units of another"),
                only_if(p_num("rate", "Rate in all people", min = 0), "kind", "rate among people still at risk"), only_if(p_num("gone", "People who cannot get the disease (%)", min = 0, max = 99.9, help = "For example women without a uterus, for cancer of the uterus."), "kind", "rate among people still at risk")),
  fn = function(p, df) {
    if (p$kind == "rates over time to a risk") {
      x <- typed(p$rates, c("years", "rate"), NULL, what = "table of periods"); if (any(x$d < 0)) fail("Lengths and rates cannot be negative.")
      code <- paste0(x$code, "\nd$hazard <- d$rate / 1000 * d$years\nd$risk <- 1 - exp(-d$hazard)                     # risk during each period, for those who reach it\nd$cumulative <- 1 - exp(-cumsum(d$hazard))      # exponential formula\nsimple <- sum(d$hazard)"); e <- run_code(code)
      return(res(tbl(data.frame(period = seq_len(nrow(e$d)), years = e$d$years, `rate per 1,000` = e$d$rate, `risk in the period (%)` = 100 * e$d$risk, `risk by its end (%)` = 100 * e$d$cumulative, check.names = FALSE), "Risk from rates"), tbl(data.frame(method = c("Exponential formula", "Rate x time"), `risk (%)` = 100 * c(utils::tail(e$d$cumulative, 1), e$simple), check.names = FALSE), "Compared with the short cut"), code = code, review = list(finding("info", "Risk in the absence of other causes", "This is the risk if nobody died of anything else first. With strong competing risks use the competing risks method."), if (e$simple > 0.1) finding("warn", "The short cut is too high here", "Rate times time is only close to the risk when it is below about 10%.")), interpretation = sprintf("The risk over %s years is %.2f%%.", fmt_n(sum(e$d$years)), 100 * utils::tail(e$d$cumulative, 1))))
    }
    if (p$kind == "risk to a rate") { if (p$years <= 0) fail("The number of years must be above zero."); code <- sprintf("R <- %s / 100; years <- %s\nrate <- -log(1 - R) / years", p$risk, p$years); e <- run_code(code); return(res(tbl(data.frame(quantity = c("Rate per 1,000 person-years", "Risk per year (%)"), value = c(1000 * e$rate, 100 * (1 - exp(-e$rate)))), "Constant rate that gives this risk"), code = code, interpretation = sprintf("A constant rate of %.2f per 1,000 person-years gives a risk of %s%% over %s years.", 1000 * e$rate, fmt_n(p$risk, 2), fmt_n(p$years)))) }
    if (p$kind == "ratio for another number of units") { r <- c(p$ratio, p$ratio_l %||% NA, p$ratio_u %||% NA); code <- sprintf("ratio <- %s; per <- %s; new <- %s\nout <- exp(log(ratio) * new / per)\nmore <- exp(outer(c(1, 2, 5, 10, 20) * per, log(ratio[1]) / per))", lit(r), p$per, p$new); e <- run_code(code); o <- exp(log(r) * p$new / p$per); if (p$new < 0) o[2:3] <- o[3:2]
      return(res(tbl(data.frame(units = c(p$per, p$new), ratio = c(r[1], o[1]), lower = c(r[2], o[2]), upper = c(r[3], o[3])), "The same effect for another number of units"), tbl(data.frame(units = c(1, 2, 5, 10, 20) * p$per, ratio = as.vector(e$more)), "Along the scale"), code = code, review = list(finding("info", "A straight line on the log scale", "This holds if the effect is the same at every level. A curved relationship needs the data.")), interpretation = sprintf("A ratio of %s for %s units is %s for %s units.", fmt_n(r[1]), fmt_n(p$per), fmt_n(o[1]), fmt_n(p$new)))) }
    if (p$kind == "one factor in units of another") { if (p$other == 1) fail("The other factor has no effect, so nothing can be expressed in it."); code <- sprintf("equal <- log(%s) / log(%s)", p$ratio, p$other); e <- run_code(code)
      return(res(tbl(data.frame(quantity = "Units of the other factor with the same effect", value = e$equal), "Equivalent amount"), code = code, review = list(finding("info", "For explaining, not for proving", "It helps readers judge the size of an effect. It does not mean that the two factors act in the same way.")), interpretation = sprintf("A ratio of %s equals %s units of a factor with a ratio of %s for each unit.", fmt_n(p$ratio), fmt_n(e$equal, 1), fmt_n(p$other)))) }
    if (p$kind == "rate among people still at risk") { code <- sprintf("corrected <- %s / (1 - %s / 100)", p$rate, p$gone); e <- run_code(code)
      return(res(tbl(data.frame(denominator = c("all people", "people still at risk"), rate = c(p$rate, e$corrected)), "Rate before and after the correction"), code = code, review = list(finding("info", "Compare like with like", "Do this for each age group and period. When the share of people who cannot get the disease changes over time, the uncorrected trend is misleading.")), interpretation = sprintf("Among people still at risk the rate is %s in place of %s.", fmt_n(e$corrected), fmt_n(p$rate)))) }
    est <- c(p$est, p$lower %||% NA, p$upper %||% NA); if (est[1] <= 0) fail("The ratio must be above zero."); fromor <- p$kind == "odds ratio to risk ratio"; toor <- p$kind == "risk ratio to odds ratio"
    code <- fill("x <- {{x}}; p0 <- {{p0}} / 100                       # estimate and its limits; risk in the unexposed\nconvert <- function(x, p0) {{f}}\nout <- convert(x, p0)\nrisk1 <- {{r}}                                   # risk in the exposed\ncurve <- data.frame(p0 = seq(0.001, {{top}}, length.out = 200)); curve$y <- convert(x[1], curve$p0)", x = lit(est), p0 = p$p0, f = if (fromor) "x / (1 - p0 + p0 * x)" else if (toor) "x * (1 - p0) / (1 - x * p0)" else "(1 - (1 - p0)^x) / p0", r = if (toor) "x * p0" else "out * p0", top = if (toor && est[1] > 1) format(0.98 / est[1]) else "0.95")
    if (toor && any(est * p$p0 / 100 >= 1, na.rm = TRUE)) fail("This risk ratio with this baseline would put the risk in the exposed above 100%."); e <- run_code(code); a <- if (fromor) "Odds ratio" else if (toor) "Risk ratio" else "Hazard ratio"; b <- if (toor) "Odds ratio" else "Risk ratio"
    t <- data.frame(measure = c(paste(a, "(given)"), b, "Risk in the exposed (%)", "Risk difference (per 100)"), estimate = c(est[1], e$out[1], 100 * e$risk1[1], 100 * (e$risk1[1] - e$p0)), lower = c(est[2], e$out[2], 100 * e$risk1[2], 100 * (e$risk1[2] - e$p0)), upper = c(est[3], e$out[3], 100 * e$risk1[3], 100 * (e$risk1[3] - e$p0)))
    res(tbl(t, "Converted", sprintf("Baseline risk %s%%. The limits treat the baseline risk as known.", fmt_n(p$p0, 2))), plt(ggplot2::ggplot(e$curve, ggplot2::aes(100 * .data$p0, .data$y)) + ggplot2::geom_hline(yintercept = est[1], linetype = 2, colour = "grey55") + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::annotate("point", x = p$p0, y = e$out[1], colour = PAL[2], size = 3.2) + ggplot2::labs(x = "Risk in the unexposed (%)", y = b) + theme_epi(), "It depends on the baseline risk"), code = code,
      review = list(if (fromor) finding("warn", "Not for adjusted odds ratios", "With an adjusted odds ratio this formula is only rough, and its interval is too narrow. If you have the data, get adjusted risk ratios from G-computation or a modified Poisson model."), if (fromor && est[1] / e$out[1] > 1.1) finding("info", "The odds ratio overstates the risk ratio here", sprintf("It is %.0f%% further out, because the outcome is common.", 100 * (est[1] / e$out[1] - 1)))), interpretation = sprintf("With a baseline risk of %s%%, %s %s of %.2f corresponds to %s %s of %.2f.", fmt_n(p$p0, 2), if (fromor) "an" else "a", tolower(a), est[1], if (toor) "an" else "a", tolower(b), e$out[1]))
  })

# ---------- standardised comparison ----------
register("desc.stdcompare", "Describe", "Compare two groups after standardisation", group = "Standardisation",
  desc = "Direct standardisation for a comparison: the rates of two groups under several standard populations side by side, with the ratio and difference and their intervals. Shows how much the answer depends on the standard.",
  validated = "Szklo and Nieto, ch. 7: tables 7-4 and 7-5 (young, old and minimum-variance standards). Modern Epidemiology, ch. 15 variance formulas.",
  params = list(p_var("group", "Group (two are compared)"), p_level("one", "Group of interest", of = "group"), p_level("two", "Compared with", of = "group"), p_var("stratum", "Age group or other stratum"), p_var("events", "Events", kind = "numeric"), p_var("pop", "Population or person-time", kind = "numeric"), p_var("std", "Your own standard population (optional)", kind = "numeric", required = FALSE), p_num("units", "Report per", 1000, min = 1)),
  fn = function(p, df) {
    lv <- sort(unique(as.character(stats::na.omit(df[[p$group]])))); if (length(lv) < 2) fail("The group variable needs at least two groups."); g1 <- if (has(p$one)) p$one else lv[1]; g0 <- if (has(p$two)) p$two else setdiff(lv, g1)[1]; if (g1 == g0) fail("Choose two different groups.")
    vars <- c(p$group, p$stratum, p$events, p$pop, p$std); cc <- cc_note(df, vars)
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), ]
one <- aggregate(cbind(events, pop) ~ stratum, data.frame(events = d${{e}}, pop = d${{n}}, stratum = as.character(d${{s}}))[as.character(d${{g}}) == {{g1}}, ], sum)
two <- aggregate(cbind(events, pop) ~ stratum, data.frame(events = d${{e}}, pop = d${{n}}, stratum = as.character(d${{s}}))[as.character(d${{g}}) == {{g0}}, ], sum)
m <- merge(one, two, by = "stratum", suffixes = c("1", "0")); m <- m[order(match(m$stratum, unique(as.character(d${{s}})))), ]
m$rate1 <- m$events1 / m$pop1; m$rate0 <- m$events0 / m$pop0
standards <- list(`both groups together` = m$pop1 + m$pop0, `the first group` = m$pop1, `the second group` = m$pop0, `minimum variance` = m$pop1 * m$pop0 / (m$pop1 + m$pop0), `the same weight for every stratum` = rep(1, nrow(m)){{own}})
out <- do.call(rbind, lapply(names(standards), function(k) { w <- standards[[k]] / sum(standards[[k]])
  r1 <- sum(w * m$rate1); r0 <- sum(w * m$rate0); v1 <- sum(w^2 * m$events1 / m$pop1^2); v0 <- sum(w^2 * m$events0 / m$pop0^2)
  data.frame(standard = k, r1, r0, difference = r1 - r0, dse = sqrt(v1 + v0), ratio = r1 / r0, rse = sqrt(v1 / r1^2 + v0 / r0^2)) }))
crude <- c(sum(m$events1) / sum(m$pop1), sum(m$events0) / sum(m$pop0))
)---", vars = qv(vars), e = bt(p$events), n = bt(p$pop), s = bt(p$stratum), g = bt(p$group), g1 = q(g1), g0 = q(g0), own = if (has(p$std)) sprintf(", `your standard` = d$%s[as.character(d$%s) == %s][match(m$stratum, as.character(d$%s)[as.character(d$%s) == %s])]", bt(p$std), bt(p$group), q(g1), bt(p$stratum), bt(p$group), q(g1)) else "")
    e <- run_code(code, df); U <- p$units; o <- e$out; if (!nrow(e$m)) fail("The two groups have no stratum in common.")
    s <- data.frame(stratum = e$m$stratum, U * e$m$rate1, U * e$m$rate0, U * (e$m$rate1 - e$m$rate0), e$m$rate1 / e$m$rate0); names(s) <- c("stratum", g1, g0, "difference", "ratio"); w <- data.frame(standard = c("none (crude)", o$standard), U * c(e$crude[1], o$r1), U * c(e$crude[2], o$r0), U * c(diff(rev(e$crude)), o$difference), c(NA, U * (o$difference - 1.96 * o$dse)), c(NA, U * (o$difference + 1.96 * o$dse)), c(e$crude[1] / e$crude[2], o$ratio), c(NA, o$ratio * exp(-1.96 * o$rse)), c(NA, o$ratio * exp(1.96 * o$rse))); names(w) <- c("standard", g1, g0, "difference", "difference, lower", "difference, upper", "ratio", "ratio, lower", "ratio, upper")
    rs <- range(o$ratio); lost <- length(unique(stats::na.omit(as.character(df[[p$stratum]])))) - nrow(e$m)
    res(tbl(s, paste("Rates by stratum, per", fmt_n(U))), tbl(w, paste("Standardised rates per", fmt_n(U)), "95% intervals treat events as Poisson counts. The minimum-variance standard gives the narrowest interval and is meant for small numbers."), plt(forest_plot(data.frame(label = o$standard, est = o$ratio, lower = o$ratio * exp(-1.96 * o$rse), upper = o$ratio * exp(1.96 * o$rse)), xlab = paste("Standardised ratio,", g1, "to", g0)), "The ratio under each standard", h = 3), code = code,
        review = list(missing_finding(cc), if (lost > 0) finding("warn", "Strata left out", sprintf("%d strata are missing in one of the groups and were left out.", lost)), if (rs[2] / rs[1] > 1.15) finding("warn", "The answer depends on the standard", "The ratio changes with the standard because it differs between strata. Show the rates by stratum, or say why your standard is the right one.") else finding("info", "The standard hardly matters here", "The ratio is much the same under every standard."), if (any(s$ratio < 1, na.rm = TRUE) && any(s$ratio > 1, na.rm = TRUE)) finding("warn", "The groups cross over", "One group has the higher rate in some strata and the lower in others. A single standardised figure hides that.")),
        interpretation = sprintf("Before standardising, the ratio is %.2f. With both groups together as the standard it is %.2f (95%% CI %.2f to %.2f).", e$crude[1] / e$crude[2], o$ratio[1], o$ratio[1] * exp(-1.96 * o$rse[1]), o$ratio[1] * exp(1.96 * o$rse[1])))
  })

# ---------- mortality measures ----------
register("desc.mortality", "Describe", "Mortality rate, case fatality and proportionate mortality", group = "Frequency", data = FALSE,
  desc = "Four measures of dying that are often mixed up, from the same counts, for one population or two. Shows why a cause can take a larger share of deaths without killing more people.",
  validated = "Gordis, ch. 4: 20 sick and 18 deaths among 100,000 people (mortality 0.018%, case fatality 90%).",
  params = list(p_num("pop", "People, or person-years", min = 1), p_num("cases", "People with the disease", min = 0), p_num("dd", "Deaths from the disease", min = 0), p_num("da", "Deaths from all causes", min = 0), p_bool("two", "Compare with a second population"),
                only_if(p_num("pop2", "Second population: people, or person-years", min = 1, required = FALSE), "two", TRUE), only_if(p_num("cases2", "Second population: people with the disease", min = 0, required = FALSE), "two", TRUE), only_if(p_num("dd2", "Second population: deaths from the disease", min = 0, required = FALSE), "two", TRUE), only_if(p_num("da2", "Second population: deaths from all causes", min = 0, required = FALSE), "two", TRUE), p_num("units", "Report mortality per", 100000, min = 1)),
  fn = function(p, df) {
    whole(p$cases, p$dd, p$da, p$cases2, p$dd2, p$da2); two <- isTRUE(p$two); if (two && !all(vapply(p[c("pop2", "cases2", "dd2", "da2")], has, TRUE))) fail("Fill in all four numbers for the second population.")
    ok <- function(n, c, d, a) { if (d > a) fail("Deaths from the disease cannot exceed deaths from all causes."); if (a > n) fail("There cannot be more deaths than people.") }; ok(p$pop, p$cases, p$dd, p$da); if (two) ok(p$pop2, p$cases2, p$dd2, p$da2)
    if (p$dd > p$cases || (two && p$dd2 > p$cases2)) fail("Deaths from the disease cannot exceed people with the disease. Count cases and deaths among the same people.")
    code <- fill(r"---(
d <- data.frame(pop = {{pop}}, cases = {{cases}}, deaths = {{dd}}, all = {{da}})
rate <- function(x, n) { r <- poisson.test(x, n); c(x / n, r$conf.int) }                       # exact Poisson limits
share <- function(x, n) if (n == 0) c(NA, NA, NA) else c(x / n, binom.test(x, n)$conf.int)      # exact binomial limits
out <- lapply(seq_len(nrow(d)), function(i) with(d[i, ], rbind(all_causes = rate(all, pop), cause = rate(deaths, pop), fatality = share(deaths, cases), proportionate = share(deaths, all))))
)---", pop = lit(c(p$pop, if (two) p$pop2)), cases = lit(c(p$cases, if (two) p$cases2)), dd = lit(c(p$dd, if (two) p$dd2)), da = lit(c(p$da, if (two) p$da2)))
    e <- run_code(code); U <- p$units; nm <- c(paste("Deaths from all causes per", fmt_n(U)), paste("Deaths from the disease per", fmt_n(U)), "Case fatality (% of the sick who die)", "Proportionate mortality (% of deaths due to the disease)"); k <- c(U, U, 100, 100)
    bl <- lapply(seq_along(e$out), function(i) tbl(data.frame(measure = nm, estimate = k * e$out[[i]][, 1], lower = k * e$out[[i]][, 2], upper = k * e$out[[i]][, 3]), if (two) c("First population", "Second population")[i] else "Measures", if (i == 1) "Exact 95% intervals."))
    r <- if (two) e$out[[1]][, 1] / e$out[[2]][, 1]
    res(bl, if (two) tbl(data.frame(measure = c("Mortality, all causes", "Mortality from the disease", "Case fatality", "Proportionate mortality"), ratio = r), "First population against second"), code = code,
      review = list(if (two && is.finite(r[2]) && is.finite(r[4]) && (r[2] - 1) * (r[4] - 1) < 0) finding("warn", "Proportionate mortality points the wrong way", "The share of deaths and the death rate disagree, because deaths from other causes differ. Use the rate to compare the risk of dying."), finding("info", "Case fatality is not a rate", "It is a proportion, and it has no time in it. Say over what period deaths were counted."), if (p$cases > 0 && p$dd / p$cases > 0.5) finding("info", "Mortality is close to incidence here", "When most cases die, mortality says a good deal about how often the disease arises.")),
      interpretation = sprintf("Mortality from the disease is %s per %s, and %s%% of those who have it die.", fmt_n(U * e$out[[1]][2, 1], 2), fmt_n(U), fmt_n(100 * e$out[[1]][3, 1], 1)))
  })

register("burden.ypll", "Burden", "Years of potential life lost", group = "Burden of disease",
  desc = "Weights each death by the years between it and a chosen age, so causes that kill the young count for more. Per population, and by cause or group.",
  validated = "Gordis, ch. 4 method, midpoint of each age group against age 75; checked against hand calculation.",
  assumptions = "Deaths in an age group happen, on average, at its midpoint. Deaths after the chosen age count as zero.",
  params = list(p_var("age", "Age at death", kind = "numeric", help = "The start of each age group, or the exact age."), p_var("deaths", "Deaths (empty: one per row)", kind = "numeric", required = FALSE), p_var("pop", "Population of the age group (optional)", kind = "numeric", required = FALSE), p_var("group", "Cause, sex or place (optional)", kind = "categorical", required = FALSE), p_num("upto", "Count years up to age", 75, min = 1), p_bool("exact", "Ages are exact, not the start of a group"), p_num("units", "Report rates per", 1000, min = 1)),
  fn = function(p, df) {
    vars <- c(p$age, p$deaths, p$pop, p$group); cc <- cc_note(df, vars)
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), ]
d <- data.frame(age = d${{age}}, deaths = {{deaths}}, pop = {{pop}}, group = {{g}})
starts <- sort(unique(d$age)); top <- {{upto}}
{{mid}}
d$lost <- pmax(top - d$at, 0) * d$deaths
early <- d$age < top
out <- do.call(rbind, lapply(split(d, d$group), function(k) { e <- k$age < top; data.frame(deaths = sum(k$deaths), early = sum(k$deaths[e]), ypll = sum(k$lost), pop = sum(k$pop[e])) }))
)---", vars = qv(vars), age = bt(p$age), deaths = if (has(p$deaths)) paste0("d$", bt(p$deaths)) else "1", pop = if (has(p$pop)) paste0("d$", bt(p$pop)) else "NA_real_", g = if (has(p$group)) sprintf("as.character(d$%s)", bt(p$group)) else "\"all deaths\"", upto = p$upto, mid = if (isTRUE(p$exact)) "d$at <- d$age" else "ends <- c(starts[-1], Inf); d$at <- pmin((d$age + pmin(ends[match(d$age, starts)], top)) / 2, top)   # midpoint of the group")
    e <- run_code(code, df); o <- e$out; t <- data.frame(group = rownames(o), deaths = o$deaths, before = o$early, years = o$ypll, per = o$ypll / o$early, share = 100 * o$ypll / sum(o$ypll)); names(t) <- c(if (has(p$group)) p$group else "group", "deaths", paste("deaths before", p$upto), "years lost", "years per early death", "share of years lost (%)"); if (!anyNA(o$pop)) t[[paste("years lost per", fmt_n(p$units), "people under", p$upto)]] <- p$units * o$ypll / o$pop
    a <- stats::aggregate(cbind(deaths, lost) ~ age, e$d, sum); a <- rbind(data.frame(age = a$age, what = "deaths", y = 100 * a$deaths / sum(a$deaths)), data.frame(age = a$age, what = "years lost", y = 100 * a$lost / sum(a$lost)))
    res(tbl(t, paste("Years of potential life lost before age", p$upto), digits = 1), plt(ggplot2::ggplot(a, ggplot2::aes(.data$age, .data$y, colour = .data$what)) + ggplot2::geom_line(linewidth = 1) + ggplot2::geom_point(size = 2) + ggplot2::scale_colour_manual(values = PAL[c(1, 2)]) + ggplot2::labs(x = "Age", y = "Share of the total (%)", colour = NULL) + theme_epi(), "Deaths and years lost by age"), code = code,
      review = list(missing_finding(cc), finding("info", "The cut-off is a value judgement", sprintf("Deaths after %s count for nothing here. State the age you used, and try another.", p$upto)), if (has(p$group) && !anyNA(o$pop)) finding("info", "Not adjusted for age", "Groups with more young people lose more years. Standardise the age-specific rates before comparing places or periods.")),
      interpretation = sprintf("%s years of life were lost before age %s, %.1f for each early death.", format(round(sum(o$ypll)), big.mark = ","), p$upto, sum(o$ypll) / sum(o$early)))
  })

register("occ.pmr", "Regress", "Proportionate mortality ratio", group = "Occupational epidemiology",
  desc = "When you have deaths by cause but not the people at risk: compares the share of each cause with its share in a reference population, and gives the mortality odds ratio, which avoids the seesaw between causes.",
  validated = "Observed and expected as in Gordis, ch. 4 and Modern Epidemiology, ch. 6; exact limits checked against stats::poisson.test.",
  params = list(p_var("cause", "Cause of death"), p_var("obs", "Deaths in the study group", kind = "numeric"), p_var("ref", "Deaths in the reference population", kind = "numeric"), p_var("stratum", "Age group or other stratum (optional)", kind = "categorical", required = FALSE), p_level("control", "Comparison cause for the odds ratio", of = "cause", help = "Empty: all other causes.")),
  fn = function(p, df) {
    vars <- c(p$cause, p$obs, p$ref, p$stratum); cc <- cc_note(df, vars)
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), ]
d <- aggregate(cbind(obs, ref) ~ cause + stratum, data.frame(cause = as.character(d${{c}}), stratum = {{s}}, obs = d${{o}}, ref = d${{r}}), sum)
# Expected deaths from a cause: all deaths in the stratum x the share of that cause in the reference population
d$expected <- ave(d$obs, d$stratum, FUN = sum) * d$ref / ave(d$ref, d$stratum, FUN = sum)
out <- aggregate(cbind(obs, expected) ~ cause, d, sum)
out$pmr <- 100 * out$obs / out$expected
ci <- t(mapply(function(o, e) poisson.test(o, e)$conf.int, out$obs, out$expected)); out$lower <- 100 * ci[, 1]; out$upper <- 100 * ci[, 2]
# Mortality odds ratio, Mantel-Haenszel over strata
mor <- t(sapply(out$cause, function(k) { x <- split(d, d$stratum)
  q <- sapply(x, function(s) { i <- s$cause == k; j <- {{ctrl}}; a <- sum(s$obs[i]); b <- sum(s$obs[j]); c <- sum(s$ref[i]); e <- sum(s$ref[j]); n <- a + b + c + e
    if (n == 0) return(rep(0, 5)); G <- a * e / n; H <- b * c / n; P <- (a + e) / n; c(G, H, G * P, G * (1 - P) + H * P, H * (1 - P)) })
  g <- rowSums(q); c(g[1] / g[2], sqrt(g[3] / (2 * g[1]^2) + g[4] / (2 * g[1] * g[2]) + g[5] / (2 * g[2]^2))) }))
)---", vars = qv(vars), c = bt(p$cause), o = bt(p$obs), r = bt(p$ref), s = if (has(p$stratum)) sprintf("as.character(d$%s)", bt(p$stratum)) else "\"all\"", ctrl = if (has(p$control)) sprintf("s$cause == %s", q(p$control)) else "!i")
    e <- run_code(code, df); o <- e$out; m <- e$mor; if (has(p$control)) m[o$cause == p$control, ] <- NA
    t <- data.frame(cause = o$cause, observed = o$obs, expected = o$expected, PMR = o$pmr, lower = o$lower, upper = o$upper, `mortality odds ratio` = m[, 1], `odds ratio, lower` = m[, 1] * exp(-1.96 * m[, 2]), `odds ratio, upper` = m[, 1] * exp(1.96 * m[, 2]), check.names = FALSE); t <- t[order(-t$PMR), ]
    res(tbl(t, "Proportionate mortality", "PMR 100 means the same share of deaths as in the reference population."), plt(forest_plot(data.frame(label = t$cause, est = t$PMR, lower = t$lower, upper = t$upper), null = 100, xlab = "Proportionate mortality ratio"), "PMR by cause", h = max(3, 1.4 + 0.3 * nrow(t))), code = code,
      review = list(missing_finding(cc), finding("warn", "Shares must add up to 100%", "If one cause is low in the study group, as heart disease often is in workers, other causes look high even when nobody dies of them more often. Read the odds ratio with a comparison cause that the exposure does not affect."), if (!has(p$control)) finding("info", "Choose the comparison cause", "By default each cause is compared with all the others, which mixes in causes the exposure may affect.")),
      interpretation = sprintf("The largest proportionate mortality ratio is for %s: %.0f (95%% CI %.0f to %.0f).", t$cause[1], t$PMR[1], t$lower[1], t$upper[1]))
  })

# ---------- impact ----------
register("burden.pafcases", "Burden", "Attributable fraction from the exposure of cases", group = "Burden of disease", data = FALSE,
  desc = "The population attributable fraction with an adjusted relative risk. Uses the share of cases that were exposed, which stays right under confounding, where the usual formula with population prevalence does not.",
  validated = "Modern Epidemiology, ch. 16: British doctors (0.255; 95% limits 0.108 to 0.377), spermicides (0.18). Szklo and Nieto, ch. 3.",
  assumptions = "The relative risk is causal and adjusted. Every level is compared with the same unexposed level.",
  params = list(p_table("rows", "Exposure levels, without the unexposed level", "name, cases at that level, adjusted relative risk, lower limit, upper limit"), p_num("total", "All cases, exposed and unexposed", min = 1)),
  fn = function(p, df) {
    x <- typed(p$rows, c("cases", "rr", "lower", "upper"), "level", optional = 2, what = "table of levels"); d <- x$d; if (any(d$cases < 0) || any(d$rr <= 0)) fail("Cases cannot be negative and relative risks must be above zero."); if (sum(d$cases) > p$total) fail("The levels hold more cases than the total."); if (any(is.na(d$upper) & !is.na(d$lower))) fail("Give both limits or neither.")
    lim <- !anyNA(d$lower); if (lim && any(d$lower <= 0 | d$lower > d$rr | d$upper < d$rr)) fail("A relative risk must lie between its two limits.")
    code <- paste0(x$code, "\ntotal <- ", p$total, "\npart <- d$cases / total * (d$rr - 1) / d$rr          # share of all cases due to each level\npaf <- sum(part)\nexposed <- 1 - 1 / d$rr                             # share of the cases at that level due to the exposure",
      if (lim && nrow(d) == 1) r"---(
# Limits on the scale log(1 - PAF)
V <- ((log(d$upper) - log(d$lower)) / (2 * qnorm(0.975)))^2; A1 <- d$cases; A0 <- total - A1
var_h <- (paf / (1 - paf))^2 * (V / (d$rr - 1)^2 + 2 * V / (A1 * (d$rr - 1)) + A0 / (A1 * total))
limits <- 1 - exp(log(1 - paf) + c(1, -1) * qnorm(0.975) * sqrt(var_h))
)---" else if (lim) r"---(
# Limits by simulation: relative risks from their intervals, the spread of cases over levels from a multinomial
set.seed(1); se <- (log(d$upper) - log(d$lower)) / (2 * qnorm(0.975))
sims <- replicate(20000, { rr <- exp(rnorm(nrow(d), log(d$rr), se)); n <- rmultinom(1, total, c(d$cases, total - sum(d$cases)))[seq_len(nrow(d))]; sum(n / total * (rr - 1) / rr) })
limits <- quantile(sims, c(0.025, 0.975))
)---")
    e <- run_code(code); t <- data.frame(level = d$level, cases = d$cases, `relative risk` = d$rr, `due to exposure (%)` = 100 * e$exposed, `of all cases (%)` = 100 * e$part, `cases due to exposure` = e$part * p$total, check.names = FALSE)
    s <- data.frame(measure = c("Population attributable fraction (%)", "Cases due to the exposure"), estimate = c(100, p$total) * e$paf); if (lim) { s$lower <- c(100, p$total) * e$limits[1]; s$upper <- c(100, p$total) * e$limits[2] }
    res(tbl(s, "In the whole population", digits = 1), tbl(t, "By level", "The last share counts all cases, also those at other levels.", digits = 1), code = code, review = list(if (any(d$rr < 1)) finding("warn", "A level with a relative risk below 1", "Its contribution is negative. Use the group with the lowest risk as the reference, or report a prevented fraction."), finding("info", "An excess fraction is a lower bound", "It counts the cases that would not have happened. An exposure can also bring forward cases that would have happened later, and no study can count those without further assumptions. So this is not the probability that the exposure caused a given person's disease."), finding("info", "Fractions for different causes can add up to more than 100%", "A case with two causes could have been prevented by removing either.")),
      interpretation = sprintf("If the exposure were removed and nothing else changed, %.1f%% of cases would not occur%s.", 100 * e$paf, if (lim) sprintf(" (95%% CI %.1f%% to %.1f%%)", 100 * e$limits[1], 100 * e$limits[2]) else ""))
  })

register("burden.strategy", "Burden", "High-risk or whole-population prevention", group = "Burden of disease", data = FALSE,
  desc = "Compares two ways to prevent disease: treating the people at the highest risk, and shifting everyone's exposure down a little.",
  validated = "Szklo and Nieto, ch. 10 exercise: 76,875 cases; 500 prevented by treating the top group, 2,118 by a 15% shift of everyone.",
  params = list(p_table("rows", "Exposure levels, lowest first", "name, people, relative risk"), p_num("base", "Risk at the lowest level (%)", min = 0, max = 100), p_num("top", "High risk: number of top levels treated", 1, min = 1), p_num("reach", "High risk: share found and treated (%)", 100, min = 0, max = 100), p_num("shift", "Everyone: share moving down a level (%)", 15, min = 0, max = 100, help = "The share of every level that moves to the level below.")),
  fn = function(p, df) {
    x <- typed(p$rows, c("people", "rr"), "level", min_rows = 2, what = "table of levels"); d <- x$d; if (any(d$people < 0) || any(d$rr <= 0)) fail("People cannot be negative and relative risks must be above zero."); if (p$top >= nrow(d)) fail("At least one level must be left untreated."); if (any(d$rr * p$base > 100)) fail("The risk at one level would be above 100%.")
    code <- paste0(x$code, fill(r"---(

risk <- {{base}} / 100 * d$rr; k <- nrow(d); cases <- d$people * risk
# High-risk strategy: the top levels move down to the level just below them
high <- d$people; treated <- (k - {{top}} + 1):k; moved <- high[treated] * {{reach}} / 100
high[treated] <- high[treated] - moved; high[min(treated) - 1] <- high[min(treated) - 1] + sum(moved)
# Population strategy: part of every level moves down one level
down <- c(0, d$people[-1] * {{shift}} / 100); all <- d$people - down + c(down[-1], 0)
prevented <- c(high = sum(cases) - sum(high * risk), all = sum(cases) - sum(all * risk))
)---", base = p$base, top = p$top, reach = p$reach, shift = p$shift))
    e <- run_code(code); tot <- sum(e$cases); t <- data.frame(level = d$level, people = d$people, `risk (%)` = 100 * e$risk, cases = e$cases, `share of all cases (%)` = 100 * e$cases / tot, `people, high-risk strategy` = e$high, `people, population strategy` = e$all, check.names = FALSE)
    s <- data.frame(strategy = c("Treat the highest levels", "Shift everyone"), `people whose exposure changes` = c(sum(e$moved), sum(e$down)), `cases prevented` = e$prevented, `share of all cases (%)` = 100 * e$prevented / tot, `people per case prevented` = c(sum(e$moved), sum(e$down)) / e$prevented, check.names = FALSE)
    res(tbl(s, sprintf("Out of %s cases expected with no programme", format(round(tot), big.mark = ",")), digits = 1), tbl(t, "Levels", digits = 1), plt(ggplot2::ggplot(data.frame(level = factor(d$level, d$level), what = rep(c("people", "cases"), each = nrow(d)), y = 100 * c(d$people / sum(d$people), e$cases / tot)), ggplot2::aes(.data$level, .data$y, fill = .data$what)) + ggplot2::geom_col(position = ggplot2::position_dodge(0.75), width = 0.68) + ggplot2::scale_fill_manual(values = c(people = PAL[1], cases = PAL[2])) + ggplot2::labs(x = NULL, y = "Share (%)", fill = NULL) + theme_epi(), "Where people and cases are"), code = code,
      review = list(finding("info", "Both assume that moving down removes the excess risk", "People who lower their exposure are given the risk of their new level at once. In practice part of the excess often remains."), if (e$prevented[2] > e$prevented[1]) finding("info", "Most cases come from ordinary risk", "Many people at a small extra risk can produce more cases than a few at a high one.")),
      interpretation = sprintf("Treating the highest levels prevents %s cases; shifting everyone prevents %s.", format(round(e$prevented[1]), big.mark = ","), format(round(e$prevented[2]), big.mark = ",")))
  })

register("burden.effectiveness", "Burden", "From efficacy to effect in the community", group = "Burden of disease", data = FALSE,
  desc = "A treatment that works in a trial reaches only some of the people who need it. Multiplies efficacy by every step on the way, and shows which step loses the most.",
  validated = "Szklo and Nieto, ch. 10 decision-tree logic; Gordis, ch. 17 (efficacy and effectiveness). Products checked by hand.",
  assumptions = "People lost at a step get no benefit, and those who drop out have the same risk as those who stay.",
  params = list(p_num("efficacy", "Efficacy (%)", min = 0, max = 100, help = "The fall in risk among people who take the treatment as planned."), p_num("risk", "Risk without treatment (%)", min = 0, max = 100), p_table("steps", "Steps from community to full treatment", "name of the step, share who get through it (%)"), p_num("pop", "People who need the treatment", 10000, min = 1)),
  fn = function(p, df) {
    x <- typed(p$steps, "share", "step", what = "table of steps"); if (any(x$d$share < 0 | x$d$share > 100)) fail("Shares are percentages between 0 and 100.")
    code <- paste0(x$code, fill(r"---(

efficacy <- {{e}} / 100; risk <- {{r}} / 100; people <- {{n}}
d$left <- cumprod(d$share / 100)
effectiveness <- efficacy * tail(d$left, 1)
prevented <- people * risk * c(possible = efficacy, expected = effectiveness)
# What fixing one step alone would add
d$gain <- people * risk * efficacy * (tail(d$left, 1) / (d$share / 100) - tail(d$left, 1))
)---", e = p$efficacy, r = p$risk, n = format(p$pop, scientific = FALSE)))
    if (any(x$d$share == 0)) fail("A step that nobody passes leaves no effect. Remove it or give its share."); e <- run_code(code)
    t <- data.frame(step = e$d$step, `get through (%)` = e$d$share, `still on track (%)` = 100 * e$d$left, `prevented if step perfect` = e$d$gain, check.names = FALSE); s <- data.frame(measure = c("Efficacy (%)", "Effectiveness in the community (%)", "Cases without treatment", "Cases prevented", "Cases prevented if every step were perfect", "People in need per case prevented"), value = c(100 * e$efficacy, 100 * e$effectiveness, e$people * e$risk, e$prevented[["expected"]], e$prevented[["possible"]], 1 / (e$risk * e$effectiveness)))
    pd <- data.frame(step = factor(c("in need", e$d$step), rev(c("in need", e$d$step))), y = c(100, 100 * e$d$left))
    res(tbl(s, "Effect in the community", digits = 1), tbl(t, "Where the effect is lost", "The last column shows the cases prevented if everyone got through that step.", digits = 1), plt(ggplot2::ggplot(pd, ggplot2::aes(.data$y, .data$step)) + ggplot2::geom_col(fill = PAL[1], width = 0.6) + ggplot2::labs(x = "Still on track (%)", y = NULL) + theme_epi(), "The cascade", h = max(2.6, 1.2 + 0.4 * nrow(pd))), code = code,
      review = list(finding("info", "The weakest step is the best target", sprintf("Fixing \"%s\" alone would prevent the most extra cases.", t$step[which.max(t[[4]])]))), interpretation = sprintf("An efficacy of %s%% becomes an effectiveness of %.1f%% in the community.", fmt_n(p$efficacy, 1), 100 * e$effectiveness))
  })

# ---------- time from exposure to illness ----------
register("desc.incubation", "Describe", "Incubation period and time of exposure", group = "Outbreaks", pkgs = "survival",
  desc = "Fits the spread of incubation periods or serial intervals, or, when the exposure is unknown, works back from the onset times to when a common source was most likely active.",
  validated = "Log-normal, gamma and Weibull fits checked against direct maximum likelihood. Gordis, ch. 2: common-vehicle outbreaks.",
  assumptions = "To date the exposure: everyone was exposed at about the same time, and cases are not infected by each other.",
  params = list(p_choice("kind", "You have", c("the time from exposure to illness", "onset times only")), p_var("time", "Time to illness, or time of onset", help = "Hours or days from exposure to illness, or the date or time each person fell ill."), only_if(p_num("min", "Shortest incubation period of the agent", min = 0, required = FALSE, help = "In the same unit as the times."), "kind", "onset times only"), only_if(p_num("median", "Usual incubation period of the agent", min = 0, required = FALSE), "kind", "onset times only"), only_if(p_num("max", "Longest incubation period of the agent", min = 0, required = FALSE), "kind", "onset times only"), p_text("unit", "Unit of time", "days")),
  fn = function(p, df) {
    cc <- cc_note(df, p$time); v <- df[[p$time]]; dt <- inherits(v, c("Date", "POSIXct")); if (!dt && !is.numeric(v)) fail("Choose a number or a date.")
    if (p$kind == "the time from exposure to illness") {
      if (dt) fail("Choose the time between exposure and illness as a number. Compute it first in Data, Compute a variable."); if (any(v <= 0, na.rm = TRUE)) fail("Times must be above zero."); if (length(unique(stats::na.omit(v))) < 3) fail("At least three different times are needed to fit a curve.")
      code <- fill(r"---(
t <- na.omit(df${{t}}); n <- length(t); levels <- c(0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975)
logn <- c(mean(log(t)), sqrt(mean((log(t) - mean(log(t)))^2)))                      # maximum likelihood
gam <- optim(c(log(mean(t)^2 / var(t)), log(mean(t) / var(t))), function(b) -sum(dgamma(t, exp(b[1]), exp(b[2]), log = TRUE)), control = list(reltol = 1e-12, maxit = 5000))
wei <- survreg(Surv(t) ~ 1)
fits <- data.frame(curve = c("Log-normal", "Gamma", "Weibull"), loglik = c(sum(dlnorm(t, logn[1], logn[2], log = TRUE)), -gam$value, wei$loglik[1]))
fits$AIC <- 4 - 2 * fits$loglik
quantiles <- cbind(`Log-normal` = qlnorm(levels, logn[1], logn[2]), Gamma = qgamma(levels, exp(gam$par[1]), exp(gam$par[2])), Weibull = qweibull(levels, 1 / wei$scale, exp(coef(wei))))
median_ci <- exp(mean(log(t)) + c(-1, 1) * qt(0.975, n - 1) * sd(log(t)) / sqrt(n)); dispersion <- exp(sd(log(t)))
fit <- wei
)---", t = bt(p$time)); e <- run_code(code, df); best <- which.min(e$fits$AIC); u <- p$unit %||% "days"
      xs <- seq(max(min(e$t) * 0.3, 1e-6), max(e$t) * 1.15, length.out = 250); den <- list(function(x) stats::dlnorm(x, e$logn[1], e$logn[2]), function(x) stats::dgamma(x, exp(e$gam$par[1]), exp(e$gam$par[2])), function(x) stats::dweibull(x, 1 / e$wei$scale, exp(stats::coef(e$wei))))[[best]]
      return(res(txt(cc$note), tbl(data.frame(measure = c(paste("Median,", u), "Dispersion factor (geometric SD)"), estimate = c(exp(e$logn[1]), e$dispersion), lower = c(e$median_ci[1], NA), upper = c(e$median_ci[2], NA)), "Log-normal summary", "About two thirds of people fall between the median divided by the dispersion factor and the median times it."), tbl(cbind(`share of cases by then` = paste0(100 * e$levels, "%"), as.data.frame(e$quantiles)), paste("Percentiles,", u)), plt(ggplot2::ggplot(data.frame(t = as.numeric(e$t)), ggplot2::aes(.data$t)) + ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = min(30, max(6, ceiling(sqrt(e$n) * 1.5))), fill = "#b8cdea", colour = "white") + ggplot2::geom_line(data = data.frame(x = xs, y = den(xs)), ggplot2::aes(.data$x, .data$y), colour = PAL[2], linewidth = 1) + ggplot2::labs(x = u, y = "Density") + theme_epi(), paste("Observed times and the", tolower(e$fits$curve[best]), "curve")), tbl(e$fits, "Which curve fits best?", "The lowest AIC fits best."), code = code,
        review = list(missing_finding(cc), if (e$n < 30) finding("warn", "Few cases", "The tails, which set the length of quarantine, are poorly known with fewer than 30 cases."), finding("info", "Exact times are assumed", "If exposure lasted days, or you only know the day of onset, the spread is overstated. Growing outbreaks also show short intervals first.")), interpretation = sprintf("Median %.1f %s (95%% CI %.1f to %.1f); 95%% of people fall ill within %.1f %s.", exp(e$logn[1]), u, e$median_ci[1], e$median_ci[2], e$quantiles[6, best], u)))
    }
    code <- fill(r"---(
onset <- sort(na.omit(df${{t}})); x <- as.numeric(onset); n <- length(x)
# From the shape of the curve: the shift that makes the log-normal symmetrical (needs a clear tail to the right)
z <- quantile(x, c(0.16, 0.5, 0.84), names = FALSE)
start <- (z[1] * z[3] - z[2]^2) / (z[1] + z[3] - 2 * z[2])
{{known}}
)---", t = bt(p$time), known = if (has(p$min) && has(p$max)) { if (p$min >= p$max) fail("The shortest incubation period must be below the longest."); k <- if (inherits(v, "POSIXct")) { if (grepl("^hour", p$unit)) 3600 else 86400 } else 1; fill("# From the known incubation period: after the last case minus the longest, before the first case minus the shortest\nunit <- {{k}}\nwindow <- c(from = max(x) - {{max}} * unit, to = min(x) - {{min}} * unit){{m}}", k = k, max = p$max, min = p$min, m = if (has(p$median)) sprintf("; likely <- median(x) - %s * unit", p$median) else "") } else "window <- NULL")
    e <- run_code(code, df); if (e$n < 3) fail("At least three onset times are needed."); back <- function(x) if (inherits(v, "POSIXct")) format(as.POSIXct(x, origin = "1970-01-01", tz = attr(v, "tzone") %||% "UTC"), "%Y-%m-%d %H:%M") else if (inherits(v, "Date")) format(as.Date(round(x), origin = "1970-01-01")) else fmt_n(x, 1)
    ok <- is.finite(e$start) && e$start < min(e$x) && (e$z[3] - e$z[2]) > (e$z[2] - e$z[1]); w <- e$window; r <- data.frame(quantity = c("First case", "Median onset", "Last case", if (!is.null(w)) c("Exposure not before", "Exposure not after"), if (!is.null(e$likely)) "Most likely exposure (median onset less the usual incubation period)", if (ok) "Most likely exposure (from the shape of the curve)"), time = c(back(min(e$x)), back(stats::median(e$x)), back(max(e$x)), if (!is.null(w)) back(w), if (!is.null(e$likely)) back(e$likely), if (ok) back(e$start)))
    res(txt(cc$note), tbl(r, "Dating the exposure"), code = code, review = list(missing_finding(cc), if (!is.null(w) && w[["from"]] > w[["to"]]) finding("warn", "One common exposure does not fit", "The cases are spread over more time than one exposure allows. The source may have been active for longer, or later cases were infected by earlier ones."), if (!ok) finding("info", "The curve has no clear tail to the right", "The exposure time cannot be read from its shape. Use the known incubation period."), if (e$n < 20) finding("info", "Few cases", "With fewer than 20 cases the first and last can be odd ones out. Check that both belong to the outbreak.")),
        interpretation = if (!is.null(w) && w[["from"]] <= w[["to"]]) sprintf("The common exposure most likely took place between %s and %s.", back(w[["from"]]), back(w[["to"]])) else if (ok) sprintf("The shape of the curve points to exposure at about %s.", back(e$start)) else "The exposure could not be dated from these onset times.")
  })

# ---------- ecologic regression ----------
register("desc.ecologic", "Describe", "Ecologic study: rate ratio from group data", group = "Association",
  desc = "When you know only how common an exposure and a disease are in each place, estimates the rate ratio that comparing individuals would give if the groups were alike in everything else.",
  validated = "Modern Epidemiology, ch. 25: Durkheim's provinces (3.66 + 24.0 x; rate ratio 7.6 linear, 4.1 log-linear).",
  assumptions = "The effect of exposure and the background rate are the same in every group. Nothing in group data can test this.",
  params = list(p_var("rate", "Disease rate in the group", kind = "numeric"), p_var("exposure", "Share exposed in the group (0 to 1, or %)", kind = "numeric"), p_var("covs", "Group-level covariates (optional)", kind = "numeric", multiple = TRUE, required = FALSE), p_var("weight", "Population of each group (optional)", kind = "numeric", required = FALSE, help = "Used as a weight."), p_num("se", "Sensitivity of the exposure measure (%)", 100, min = 1, max = 100), p_num("sp", "Specificity of the exposure measure (%)", 100, min = 1, max = 100)),
  fn = function(p, df) {
    vars <- c(p$rate, p$exposure, p$covs, p$weight); cc <- cc_note(df, vars); x <- df[[p$exposure]]; pc <- max(x, na.rm = TRUE) > 1; if (min(x, na.rm = TRUE) < 0 || max(x, na.rm = TRUE) > 100) fail("The exposure must be a share between 0 and 1, or a percentage."); covs <- unlist(p$covs); if (cc$used < length(covs) + 3) fail("There are too few groups for this model."); if (p$se + p$sp <= 100) fail("Sensitivity and specificity must add up to more than 100%."); pos <- all(df[[p$rate]] > 0, na.rm = TRUE)
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), ]
d$.y <- d${{y}}; d$.x <- d${{x}}{{pc}}; d$.w <- {{w}}
fit <- lm(.y ~ .x{{covs}}, data = d, weights = .w)
at <- c(1, 0{{means}}); b <- coef(fit); V <- vcov(fit); Se <- {{se}}; Sp <- {{sp}}
r1 <- sum(replace(at, 2, Se) * b); r0 <- sum(replace(at, 2, 1 - Sp) * b)     # predicted rate if everyone, and if no one, is exposed
ratio <- r1 / r0
g <- replace(at, 2, Se) / r1 - replace(at, 2, 1 - Sp) / r0; ratio_se <- sqrt(drop(t(g) %*% V %*% g))     # on the log scale
)---", vars = qv(vars), y = bt(p$rate), x = bt(p$exposure), pc = if (pc) " / 100" else "", w = if (has(p$weight)) paste0("d$", bt(p$weight)) else "1", covs = if (length(covs)) paste0(" + ", rhs(covs)) else "", means = if (length(covs)) paste0(", ", paste(sprintf("weighted.mean(d$%s, d$.w)", bt(covs)), collapse = ", ")) else "", se = p$se / 100, sp = p$sp / 100)
    if (pos) code <- paste0(code, sprintf("\nloglin <- lm(log(.y) ~ .x%s, data = d, weights = .w)", if (length(covs)) paste0(" + ", rhs(covs)) else ""))
    e <- run_code(code, df); k <- stats::qt(0.975, e$fit$df.residual); ok <- e$r1 > 0 && e$r0 > 0; r2 <- function(m) summary(m)$r.squared
    t <- data.frame(model = "Straight line", ratio = if (ok) e$ratio else NA, lower = if (ok) e$ratio * exp(-k * e$ratio_se) else NA, upper = if (ok) e$ratio * exp(k * e$ratio_se) else NA, r2 = r2(e$fit)); if (pos) { s <- summary(e$loglin)$coefficients[".x", 1:2]; t <- rbind(t, data.frame(model = "Log-linear", ratio = exp(s[1]), lower = exp(s[1] - k * s[2]), upper = exp(s[1] + k * s[2]), r2 = r2(e$loglin))) }; names(t) <- c("model", "rate ratio", "lower", "upper", "R-squared")
    cf <- summary(e$fit)$coefficients; o <- data.frame(term = sub("^[.]x$", paste("share exposed:", p$exposure), rownames(cf)), estimate = cf[, 1], `std. error` = cf[, 2], p = cf[, 4], check.names = FALSE); n <- nrow(e$d)
    res(txt(sprintf("%d groups. %s", n, cc$note)), tbl(t, "Rate ratio, everyone exposed against no one", if (!ok) "The straight line predicts a rate below zero, so it gives no ratio."), tbl(data.frame(group = c("everyone exposed", "no one exposed", "difference"), `predicted rate` = c(e$r1, e$r0, e$r1 - e$r0), check.names = FALSE), "Predicted by the straight line"), tbl(o, "Straight line model"),
        if (!length(covs)) plt(ggplot2::ggplot(e$d, ggplot2::aes(100 * .data$.x, .data$.y)) + ggplot2::geom_abline(intercept = e$b[1], slope = e$b[2] / 100, colour = PAL[2], linewidth = 0.9) + ggplot2::geom_point(ggplot2::aes(size = .data$.w), colour = PAL[1], alpha = 0.8) + ggplot2::scale_size_area(guide = "none", max_size = if (has(p$weight)) 8 else 3) + ggplot2::expand_limits(x = c(0, 100), y = max(0, e$b[1])) + ggplot2::labs(x = paste0(p$exposure, " (% exposed)"), y = p$rate) + theme_epi(), "Groups and fitted line"), code = code,
        review = list(missing_finding(cc), finding("warn", "Groups are not people", "An association between places can differ from the association between people in size and even in direction. This happens when background risk, or the effect, varies between places. Do not read the ratio as a person's risk."), finding("info", "A good fit is no comfort", "A high R-squared says the groups lie close to the line. It does not make ecologic bias less likely."), if (n < 20) finding("info", "Few groups", sprintf("Only %d points decide the line, and one can move it.", n)), if (diff(range(e$d$.x)) < 0.3) finding("warn", "The line is stretched far beyond the data", sprintf("The groups range from %.0f%% to %.0f%% exposed, and the ratio needs 0%% and 100%%.", 100 * min(e$d$.x), 100 * max(e$d$.x)))),
        interpretation = if (ok) sprintf("The group data imply a rate ratio of %.1f with a straight line%s.", e$ratio, if (pos) sprintf(" and %.1f with a log-linear model", t[2, 2]) else "") else "The straight line gives a rate below zero for one of the extremes. Use the log-linear model.")
  })
