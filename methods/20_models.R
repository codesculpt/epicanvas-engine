# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Regression with prior information, clustered and two-phase data, influence and curved effects, and evidence from published tables.

.outcome01 <- function(p, df) { y <- df[[p$outcome]]; bin <- has(p$event) || !is.numeric(y) || all(stats::na.omit(y) %in% 0:1); ev <- if (bin) pick_level(y, p$event); list(bin = bin, ev = ev, code = if (bin) sprintf("as.integer(as.character(d$%s) == %s)", bt(p$outcome), q(ev)) else paste0("d$", bt(p$outcome)), said = if (bin) sprintf("Event: %s = %s.", p$outcome, ev) else "") }
.event_params <- function() list(p_var("outcome", "Outcome"), p_level("event", "Category that counts as the event", of = "outcome", help = "For a yes/no outcome."))

register("reg.prior", "Regress", "Combine a result with prior information", group = "Penalised and Bayesian", data = FALSE,
  desc = "Adds what was known before the study to its result, without heavy software. Also shows how strong a prior belief would have to be to change the conclusion.",
  validated = "Modern Epidemiology, ch. 18: magnetic fields and leukaemia (3.51; posterior 1.80, 0.65 to 4.94; with prior data 1.76, 0.59 to 5.23; conflict p 0.47).",
  assumptions = "The prior is a normal distribution on the log scale, chosen before seeing the result.",
  params = list(p_choice("kind", "Result of the study", c("ratio with its limits", "2 by 2 table")), only_if(p_num("est", "Ratio", min = 0), "kind", "ratio with its limits"), only_if(p_num("lower", "Lower 95% limit", min = 0), "kind", "ratio with its limits"), only_if(p_num("upper", "Upper 95% limit", min = 0), "kind", "ratio with its limits"),
                only_if(p_num("a", "Exposed cases", min = 0), "kind", "2 by 2 table"), only_if(p_num("b", "Unexposed cases", min = 0), "kind", "2 by 2 table"), only_if(p_num("c", "Exposed non-cases", min = 0), "kind", "2 by 2 table"), only_if(p_num("d", "Unexposed non-cases", min = 0), "kind", "2 by 2 table"),
                p_num("pl", "Prior 95% limits for the ratio: from", 0.25, min = 0.0001, help = "What you thought before the study: the true ratio was 95% likely to lie between these limits."), p_num("pu", "and below", 4, min = 0.0001)),
  fn = function(p, df) {
    if (p$pl >= p$pu) fail("The prior needs a lower value and a higher value."); tab <- p$kind == "2 by 2 table"; if (tab) { whole(p$a, p$b, p$c, p$d); if (min(p$a, p$b, p$c, p$d) == 0) fail("Every cell needs at least one person.") } else if (!(p$lower > 0 && p$lower < p$est && p$est < p$upper)) fail("The ratio must lie between its limits, all above zero.")
    code <- paste0(if (tab) fill("a <- {{a}}; b <- {{b}}; c <- {{c}}; d <- {{d}}\nest <- log(a * d / (b * c)); v <- 1 / a + 1 / b + 1 / c + 1 / d", a = p$a, b = p$b, c = p$c, d = p$d) else fill("est <- log({{e}}); v <- ((log({{u}}) - log({{l}})) / (2 * qnorm(0.975)))^2", e = p$est, u = p$upper, l = p$lower), "\n", fill(r"---(
prior <- (log({{pl}}) + log({{pu}})) / 2; vp <- ((log({{pu}}) - log({{pl}})) / (2 * qnorm(0.975)))^2
# Weights are one over the variance: the more precise source counts for more
w <- c(prior = 1 / vp, study = 1 / v); post <- (prior * w[["prior"]] + est * w[["study"]]) / sum(w); vpost <- 1 / sum(w)
conflict <- (est - prior) / sqrt(v + vp)
z <- est / sqrt(v)
# The prior centred on no effect that would just bring the limit nearest to 1 onto 1
need <- if (abs(z) > 1.96) v / (z^2 / qnorm(0.975)^2 - 1)
equal <- 2 / vp                       # the prior is worth a huge trial with this many cases in each arm
)---", pl = p$pl, pu = p$pu), if (tab) r"---(
# The same prior entered as data: an extra stratum with equal numbers of cases, very rare disease, and the prior ratio built in
big <- 1e5
x <- data.frame(case = c(a, b, equal, equal), non = c(c, d, big * equal, big * equal), exposed = c(1, 0, 1, 0), stratum = c(1, 1, 2, 2), shift = c(0, 0, -prior, 0))
fit <- suppressWarnings(glm(cbind(case, non) ~ exposed + factor(stratum) + offset(shift), family = binomial, data = x, control = list(epsilon = 1e-12)))
exact <- summary(fit)$coefficients["exposed", 1:2])---"); e <- run_code(code)
    f <- function(l, b, s) data.frame(source = l, ratio = exp(b), lower = exp(b - 1.96 * s), upper = exp(b + 1.96 * s)); t <- rbind(f("Prior", e$prior, sqrt(e$vp)), f("Study", e$est, sqrt(e$v)), f("Combined", e$post, sqrt(e$vpost)), if (tab) f("Combined, prior entered as data", e$exact[1], e$exact[2])); fp <- t; names(fp)[1:2] <- c("label", "est"); pc <- 2 * stats::pnorm(-abs(e$conflict))
    res(tbl(t, "Before, the study, and after"), plt(forest_plot(fp, xlab = "Ratio", highlight = "Combined"), "Prior, study and combined", h = 2.7), tbl(data.frame(measure = c("Weight of the prior in the result (%)", "The prior is worth a trial with this many cases in each arm", "p for conflict between prior and study", if (!is.null(e$need)) "Sceptical limit that removes the finding"), value = c(fmt_n(100 * e$w[["prior"]] / sum(e$w), 1), fmt_n(e$equal, 1), fmt_p(pc), if (!is.null(e$need)) fmt_n(exp(1.96 * sqrt(e$need)), 2))), "How strong is the prior?", if (!is.null(e$need)) "Sceptical limit: a prior that puts the ratio between 1 over this number and this number would remove the finding."), code = code,
      review = list(if (pc < 0.05) finding("warn", "The study contradicts the prior", "Averaging two things that disagree hides the disagreement. Find out why before you report a combined value."), if (e$w[["prior"]] > e$w[["study"]]) finding("info", "The prior counts for more than the study", "Most of the combined result comes from what you typed as the prior. Say so."), finding("info", "Say where the prior comes from", "Write it down before the analysis, and show the result under another reasonable prior too."), if (!is.null(e$need)) finding("info", "How sceptical must a reader be?", sprintf("Someone who was 95%% sure beforehand that the ratio lies between %.2f and %.2f would still not be convinced by this study.", exp(-1.96 * sqrt(e$need)), exp(1.96 * sqrt(e$need))))),
      interpretation = sprintf("Study alone: %.2f. With the prior: %.2f (95%% interval %.2f to %.2f).", t$ratio[2], t$ratio[3], t$lower[3], t$upper[3]))
  })

register("reg.influence", "Regress", "Influential observations", group = "Core models",
  desc = "Which people change the result most when they are left out? Refits the model without the most influential ones and shows how far the estimate moves.",
  validated = "Leave-one-out changes from stats::dfbeta, checked by refitting (Modern Epidemiology, ch. 21 on model checking).",
  params = c(.event_params(), list(p_var("exposure", "Exposure"), p_var("covs", "Adjust for (optional)", multiple = TRUE, required = FALSE), p_num("k", "Leave out the most influential", 5, min = 1, max = 50))),
  fn = function(p, df) {
    y <- .outcome01(p, df); vars <- c(p$outcome, p$exposure, unlist(p$covs)); if (anyDuplicated(vars)) fail("A variable cannot play two parts."); cc <- cc_note(df, vars); r <- rhs(c(p$exposure, unlist(p$covs)))
    code <- fill(r"---(
use <- which(complete.cases(df[, {{vars}}, drop = FALSE])); d <- df[use, ]; d$.y <- {{y}}
fit <- glm(.y ~ {{r}}, family = {{fam}}, data = d)
term <- which(attr(model.matrix(fit), "assign") == 1)[1]; name <- names(coef(fit))[term]; b <- coef(fit)[[name]]; se <- sqrt(vcov(fit)[name, name])
change <- -dfbeta(fit)[, term]                              # change in the coefficient if this row is left out (one-step value, to rank the rows)
pick <- order(-abs(change))[seq_len(min({{k}}, nrow(d) - length(coef(fit)) - 1))]
without <- update(fit, data = d[-pick, ]); b2 <- coef(without)[[name]]; se2 <- sqrt(vcov(without)[name, name])
refit <- sapply(pick, function(i) coef(update(fit, data = d[-i, ]))[[name]])      # the exact answer for these rows
top <- data.frame(row = use[pick], refit, leverage = hatvalues(fit)[pick], cook = cooks.distance(fit)[pick])
)---", vars = qv(vars), y = y$code, r = r, fam = if (y$bin) "binomial" else "gaussian", k = as.integer(p$k)); e <- run_code(code, df); nm <- names(stats::coef(e$fit))[e$term]; tr <- if (y$bin) exp else identity; f <- function(l, b, s) data.frame(model = l, v = tr(b), lower = tr(b - 1.96 * s), upper = tr(b + 1.96 * s)); t <- rbind(f("Everyone", e$b, e$se), f(sprintf("Without the %d most influential", length(e$pick)), e$b2, e$se2)); names(t)[2] <- if (y$bin) "odds ratio" else "difference"
    top <- data.frame(row = e$top$row, a = tr(e$top$refit), leverage = e$top$leverage, `Cook's distance` = e$top$cook, check.names = FALSE); names(top)[2] <- paste(names(t)[2], "without this row"); top <- cbind(top, e$d[e$pick, vars, drop = FALSE]); flip <- (e$b * e$b2 < 0) || (abs(e$b / e$se) > 1.96) != (abs(e$b2 / e$se2) > 1.96)
    res(txt(paste(y$said, "Effect shown:", nm, ".", cc$note)), tbl(t, "Effect of the exposure"), tbl(top, "The most influential rows"), plt(ggplot2::ggplot(data.frame(i = e$use, c = e$change, hit = seq_along(e$change) %in% e$pick), ggplot2::aes(.data$i, .data$c, colour = .data$hit)) + ggplot2::geom_segment(ggplot2::aes(xend = .data$i, yend = 0), linewidth = 0.4) + ggplot2::geom_point(size = 1.4) + ggplot2::scale_colour_manual(values = c(`FALSE` = PAL[1], `TRUE` = PAL[2]), guide = "none") + ggplot2::labs(x = "Row", y = "Change in the coefficient") + theme_epi(), "What leaving out each row does"), code = code,
        review = list(missing_finding(cc), if (flip) finding("warn", "A few rows decide the result", sprintf("Without these %d rows the conclusion changes. Check them for errors, and report both results.", length(e$pick))) else finding("info", "The result does not hang on a few rows", "Leaving out the most influential ones gives the same conclusion."), finding("info", "Do not delete people because they are influential", "Remove a row only if it is a mistake or was never eligible.")),
        interpretation = sprintf("The %s is %.2f with everyone and %.2f without the %d most influential rows.", names(t)[2], t[1, 2], t[2, 2], length(e$pick)))
  })

register("reg.fracpoly", "Regress", "Curved dose-response (fractional polynomials)", group = "Nonlinear relationships",
  desc = "Finds a smooth curve for a numeric exposure from a small family of simple curves, and tests whether it fits better than a straight line.",
  validated = "Royston and Altman (1994), closed test of Royston and Sauerbrei; deviances equal those of stats::glm for each transformed model (Modern Epidemiology, ch. 20 on dose-response curves).",
  assumptions = "The curve is smooth. Fractional polynomials can bend wildly at the ends of the data.",
  params = c(.event_params(), list(p_var("x", "Exposure (a number)", kind = "numeric"), p_var("covs", "Adjust for (optional)", multiple = TRUE, required = FALSE), p_num("ref", "Reference value (empty: the median)", required = FALSE))),
  fn = function(p, df) {
    y <- .outcome01(p, df); vars <- c(p$outcome, p$x, unlist(p$covs)); if (anyDuplicated(vars)) fail("A variable cannot play two parts."); cc <- cc_note(df, vars); co <- if (length(unlist(p$covs))) paste0(" + ", rhs(p$covs)) else ""
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), ]; d$.y <- {{y}}; x <- d${{x}}
shift <- if (min(x) <= 0) min(diff(sort(unique(x)))) - min(x) else 0; scale <- 10^round(log10(diff(range(x))))      # powers need numbers above zero
pow <- function(z, p) if (p == 0) log(z) else z^p
curve <- function(v, p) { z <- (v + shift) / scale; cbind(pow(z, p[1]), if (length(p) == 2) (if (p[1] == p[2]) pow(z, p[1]) * log(z) else pow(z, p[2]))) }
powers <- c(-2, -1, -0.5, 0, 0.5, 1, 2, 3)
fit_one <- function(p) { d$.f <- curve(x, p); glm(.y ~ .f{{co}}, family = {{fam}}, data = d) }
dev <- function(m) {{dev}}
one <- lapply(powers, fit_one); two_p <- unlist(lapply(seq_along(powers), function(i) lapply(i:8, function(j) powers[c(i, j)])), recursive = FALSE); two <- lapply(two_p, fit_one)
d1 <- sapply(one, dev); d2 <- sapply(two, dev); none <- dev(glm(.y ~ 1{{co}}, family = {{fam}}, data = d)); line <- d1[powers == 1]
best1 <- powers[which.min(d1)]; best2 <- two_p[[which.min(d2)]]
# Closed test: any effect (4 df), more than a line (3 df), two terms rather than one (2 df)
tests <- data.frame(chisq = c(none, line, min(d1)) - min(d2), df = 4:2); tests$p <- pchisq(tests$chisq, tests$df, lower.tail = FALSE)
choice <- if (tests$p[1] >= 0.05 || tests$p[2] >= 0.05) 1 else if (tests$p[3] >= 0.05) best1 else best2
fit <- fit_one(choice); i <- grep("^\\.f", names(coef(fit)))
ref <- {{ref}}; at <- seq(min(x), max(x), length.out = 200)
contrast <- function(v) { L <- sweep(curve(v, choice), 2, curve(ref, choice)); b <- drop(L %*% coef(fit)[i]); s <- sqrt(rowSums((L %*% vcov(fit)[i, i]) * L)); data.frame(x = v, est = b, lower = b - 1.96 * s, upper = b + 1.96 * s) }
shape <- contrast(at)
)---", vars = qv(vars), y = y$code, x = bt(p$x), co = co, fam = if (y$bin) "binomial" else "gaussian", dev = if (y$bin) "deviance(m)" else "nobs(m) * log(deviance(m) / nobs(m))", ref = if (has(p$ref)) p$ref else "median(x)"); if (has(p$ref) && (p$ref < min(df[[p$x]], na.rm = TRUE) || p$ref > max(df[[p$x]], na.rm = TRUE))) fail("The reference value lies outside the data."); if (length(unique(stats::na.omit(df[[p$x]]))) < 5) fail("The exposure needs at least 5 different values.")
    e <- run_code(code, df); tr <- if (y$bin) exp else identity; s <- e$shape; s[2:4] <- lapply(s[2:4], tr); a <- e$contrast(unique(stats::quantile(e$x, c(0.05, 0.25, 0.5, 0.75, 0.95), names = FALSE))); a[2:4] <- lapply(a[2:4], tr); mn <- if (y$bin) "odds ratio" else "difference"; names(a) <- c(p$x, mn, "lower", "upper"); line <- length(e$choice) == 1 && e$choice == 1; sh <- function(z) paste0("(", paste(fmt_n(z), collapse = ", "), ")")
    te <- data.frame(question = c("Any relation with the exposure?", "Better than a straight line?", "Two terms better than one?"), `chi-square` = e$tests$chisq, df = e$tests$df, p = e$tests$p, check.names = FALSE); md <- data.frame(model = c("exposure left out", "straight line", paste("best one-term curve, power", sh(e$best1)), paste("best two-term curve, powers", sh(e$best2))), deviance = c(e$none, e$line, min(e$d1), min(e$d2)))
    if (y$bin) { s$lower <- pmax(s$lower, min(s$est) / 4); s$upper <- pmin(s$upper, max(s$est) * 4) }; g <- ggplot2::ggplot(s, ggplot2::aes(.data$x, .data$est)) + ggplot2::geom_hline(yintercept = if (y$bin) 1 else 0, linetype = 2, colour = "grey55") + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), fill = PAL[1], alpha = 0.18) + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::geom_rug(data = data.frame(x = unique(stats::quantile(e$x, seq(0, 1, 0.01), names = FALSE))), ggplot2::aes(.data$x), inherit.aes = FALSE, alpha = 0.25) + ggplot2::labs(x = p$x, y = sprintf("%s against %s", if (y$bin) "Odds ratio" else "Difference", fmt_n(e$ref))) + theme_epi(); if (y$bin) g <- g + ggplot2::scale_y_log10()
    res(txt(paste(y$said, cc$note)), tbl(te, "Tests, in order", "Stop at the first p value of 0.05 or more and keep the simpler model."), tbl(a, sprintf("Chosen model: %s", if (line) "straight line" else paste("power", sh(e$choice)))), plt(g, "Dose and response"), tbl(md, "Fit of each model", "Lower is better. Each extra power counts as one more parameter."), code = code,
        review = list(missing_finding(cc), if (e$tests$p[1] >= 0.05 && stats::pchisq(e$none - e$line, 1, lower.tail = FALSE) < 0.05) finding("info", "A straight line alone gives a clearer answer", "The first test allows for four extra parameters, which costs power. If you had planned a straight line beforehand, use that test."), finding("info", "The ends of the curve", "Few people have extreme values, and the curve can swing there. Trust the middle."), if (e$shift > 0) finding("info", "Zeros", "The exposure was shifted so that all values are above zero. If many people have zero exposure, treat them as a separate group instead.")),
        interpretation = if (e$tests$p[1] >= 0.05) sprintf("The full test shows no clear relation with the exposure (p %s).", sub("^([0-9])", "= \\1", fmt_p(e$tests$p[1]))) else if (line) "A curve does not fit better than a straight line." else sprintf("A curve fits better than a straight line (p %s).", sub("^([0-9])", "= \\1", fmt_p(e$tests$p[2]))))
  })

register("reg.wcr", "Regress", "Within-cluster resampling", group = "Clustered and longitudinal", stochastic = TRUE,
  desc = "For clusters whose size is itself related to the outcome, such as teeth in a mouth or pregnancies in a woman. Takes one member of each cluster at random, many times, and averages the results.",
  validated = "Hoffman, Sen and Weinberg (2001): mean of the estimates, with variance = mean variance less the variance between resamples (Modern Epidemiology, ch. 21). Agrees with ordinary regression when every cluster has one member.",
  assumptions = "There are many clusters. The answer describes a typical member of a typical cluster.",
  params = c(.event_params(), list(p_var("cluster", "Cluster"), p_var("preds", "Predictors", multiple = TRUE), p_num("B", "Number of resamples", 1000, min = 100, max = 20000))),
  fn = function(p, df) {
    y <- .outcome01(p, df); vars <- c(p$outcome, p$cluster, unlist(p$preds)); if (anyDuplicated(vars)) fail("A variable cannot play two parts."); cc <- cc_note(df, vars)
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), ]; d$.y <- {{y}}; d <- droplevels(d)
rows <- split(seq_len(nrow(d)), d${{cl}}); X <- model.matrix(~ {{r}}, d); size <- lengths(rows)
draws <- lapply(seq_len({{B}}), function(i) { k <- vapply(rows, function(r) r[sample.int(length(r), 1)], 1L)
  m <- suppressWarnings(glm.fit(X[k, , drop = FALSE], d$.y[k], family = {{fam}}())); if (!m$converged || m$rank < ncol(X)) return(NULL)
  s <- sum(m$weights * m$residuals^2) / m$df.residual; list(b = m$coefficients, v = diag(chol2inv(m$qr$qr[seq_len(m$rank), seq_len(m$rank), drop = FALSE])) * {{disp}}) })
draws <- Filter(function(m) !is.null(m) && max(abs(m$b)) < 15, draws); B <- length(draws)
b <- sapply(draws, function(m) m$b); v <- sapply(draws, function(m) m$v); if (is.null(dim(b))) { b <- t(b); v <- t(v) }
est <- rowMeans(b); between <- apply(b, 1, var); var_ <- rowMeans(v) - (B - 1) / B * between
all <- glm(.y ~ {{r}}, family = {{fam}}, data = d); robust <- sqrt(diag(sandwich::vcovCL(all, cluster = d${{cl}})))
)---", vars = qv(vars), y = y$code, cl = bt(p$cluster), r = rhs(p$preds), B = as.integer(p$B), fam = if (y$bin) "binomial" else "gaussian", disp = if (y$bin) "1" else "s"); e <- run_code(code, df); if (e$B < 0.5 * p$B) fail("Most resamples could not be fitted. There are too few clusters, or a predictor is too rare."); tr <- if (y$bin) exp else identity; i <- which(colnames(e$X) != "(Intercept)"); s <- sqrt(pmax(e$var_, 0)); mk <- function(b, s) data.frame(term = colnames(e$X)[i], v = tr(b[i]), lower = tr(b[i] - 1.96 * s[i]), upper = tr(b[i] + 1.96 * s[i]), p = 2 * stats::pnorm(-abs(b[i] / s[i]))); t <- mk(e$est, s); t2 <- mk(stats::coef(e$all), e$robust); names(t)[2] <- names(t2)[2] <- if (y$bin) "odds ratio" else "difference"
    my <- tapply(e$d$.y, e$d[[p$cluster]], mean); ct <- suppressWarnings(stats::cor.test(e$size, my[names(e$size)], method = "spearman", exact = FALSE)); bad <- any(e$var_[i] <= 0); if (bad) t[e$var_[i] <= 0, 3:5] <- NA
    res(txt(paste(y$said, sprintf("%d clusters with %d to %d members; %d of %d resamples used.", length(e$size), min(e$size), max(e$size), e$B, p$B), cc$note)), tbl(t, "One member of each cluster at a time"), tbl(t2, "For comparison: every member counts the same, errors by cluster"), tbl(data.frame(measure = "Correlation between cluster size and the outcome", estimate = unname(ct$estimate), p = ct$p.value), "Does cluster size matter?"), code = code,
        review = list(missing_finding(cc), if (bad) finding("issue", "The variance came out negative", "This happens with few clusters. Use more resamples, or a mixed model."), if (length(e$size) < 40) finding("warn", "Few clusters", "The method needs many clusters, roughly 40 or more."), if (isTRUE(ct$p.value < 0.05)) finding("info", "Cluster size is related to the outcome", "The two analyses then answer different questions: about the typical cluster, and about the typical member. Say which one you want.") else finding("info", "No sign that cluster size matters", "A mixed model or errors by cluster would use the data better.")),
        interpretation = sprintf("%s: %s %.2f (95%% CI %.2f to %.2f) for a typical cluster.", t$term[1], names(t)[2], t[1, 2], t$lower[1], t$upper[1]))
  })

register("reg.twophase", "Regress", "Two-phase study", group = "Core models", pkgs = "survey",
  desc = "Cheap information on everyone, and a costly measurement on a chosen part of them. Weights the second phase back to everyone, so the choice of who was measured does not bias the result.",
  validated = "survey::twophase and svyglm (Modern Epidemiology, ch. 15 on two-stage studies). Checked against the full data in a simulation.",
  assumptions = "Within each stratum, the people measured in the second phase were a random sample.",
  params = c(.event_params(), list(p_var("preds", "Predictors, with the costly measurement", multiple = TRUE), p_var("costly", "The costly measurement", help = "Empty for people not measured."), c(p_var("strata", "People were chosen within groups of", multiple = TRUE, help = "One or two variables that decided who was measured."), list(overlap = TRUE)))),
  fn = function(p, df) {
    y <- .outcome01(p, df); st <- unlist(p$strata); pr <- unlist(p$preds); if (!p$costly %in% pr) pr <- c(pr, p$costly); first <- setdiff(unique(c(p$outcome, pr, st)), p$costly); if (p$costly %in% c(st, p$outcome)) fail("The costly measurement cannot define the groups or be the outcome."); if (!anyNA(df[[p$costly]])) fail("Everyone has the costly measurement, so an ordinary regression is enough.")
    code <- fill(r"---(
d <- df[complete.cases(df[, {{first}}, drop = FALSE]), ]; d$.y <- {{y}}
d$.measured <- !is.na(d${{x}}); d$.stratum <- interaction(d[{{st}}], drop = TRUE, sep = " / "); d$.id <- seq_len(nrow(d))
counts <- table(d$.stratum, factor(d$.measured, c(TRUE, FALSE)))
design <- survey::twophase(id = list(~.id, ~.id), strata = list(NULL, ~.stratum), subset = ~.measured, data = d)
fit <- survey::svyglm(.y ~ {{r}}, design = design, family = {{fam}})
naive <- glm(.y ~ {{r}}, family = {{fam2}}, data = d[d$.measured, ])
)---", first = qv(first), y = y$code, x = bt(p$costly), st = qv(st), r = rhs(pr), fam = if (y$bin) "quasibinomial()" else "gaussian()", fam2 = if (y$bin) "binomial" else "gaussian"); probe <- df[stats::complete.cases(df[, first, drop = FALSE]), ]; cn <- table(interaction(probe[st], drop = TRUE), !is.na(probe[[p$costly]])); if (ncol(cn) < 2 || any(cn[, "TRUE"] < 2)) fail("Every group needs at least two people with the costly measurement. Join small groups first.")
    e <- run_code(code, df); tr <- if (y$bin) exp else identity; mk <- function(m) { s <- summary(m)$coefficients; i <- rownames(s) != "(Intercept)"; o <- data.frame(term = rownames(s)[i], v = tr(s[i, 1]), lower = tr(s[i, 1] - 1.96 * s[i, 2]), upper = tr(s[i, 1] + 1.96 * s[i, 2]), p = s[i, 4]); names(o)[2] <- if (y$bin) "odds ratio" else "difference"; o }; t <- mk(e$fit); k <- e$counts
    res(txt(paste(y$said, sprintf("%d people in the first phase, %d measured in the second.", nrow(e$d), sum(e$d$.measured)))), tbl(t, "Weighted back to everyone"), tbl(mk(e$naive), "Only the people measured, without weights"), tbl(data.frame(group = rownames(k), people = rowSums(k), measured = k[, 1], `measured (%)` = 100 * k[, 1] / rowSums(k), check.names = FALSE), "Who was measured", digits = 1), code = code,
        review = list(if (diff(range(k[, 1] / rowSums(k))) > 0.05) finding("info", "Some groups were measured more often", "The unweighted analysis can be biased, most of all if the choice depended on the outcome."), finding("info", "People without the costly measurement were not dropped", "They count through the weights. If measurements are missing for other reasons, such as refusal, use multiple imputation instead."), if (min(k[, 1]) < 10) finding("warn", "Small groups in the second phase", "A few people carry large weights.")),
        interpretation = { i <- which(startsWith(gsub("`", "", t$term), p$costly))[1]; if (is.na(i)) i <- 1; sprintf("%s: %s %.2f (95%% CI %.2f to %.2f).", t$term[i], names(t)[2], t[i, 2], t$lower[i], t$upper[i]) })
  })

register("causal.gest", "Causal", "G-estimation (structural nested model)", group = "Exposure effect estimation",
  desc = "Looks for the effect that, once taken away from everyone's outcome, leaves the exposure unrelated to that outcome given the confounders. It relies on a model for the exposure, not for the outcome.",
  validated = "Closed-form estimating equation; a known effect is recovered in simulated data, and the estimate equals least squares when the exposure model is linear (Modern Epidemiology, ch. 21).",
  assumptions = "All confounders are measured. The exposure adds the same amount to everyone's outcome, or an amount that differs only by the variable you name.",
  params = list(p_var("outcome", "Outcome (a number)", kind = "numeric"), p_var("exposure", "Exposure (yes/no or a number)"), p_level("xl", "Exposed category (for a yes/no exposure)", of = "exposure"), p_var("covs", "Confounders", multiple = TRUE), p_var("modifier", "Let the effect differ by (optional)", required = FALSE)),
  fn = function(p, df) {
    x <- df[[p$exposure]]; two <- has(p$xl) || !is.numeric(x) || all(stats::na.omit(x) %in% 0:1); vars <- unique(c(p$outcome, p$exposure, unlist(p$covs), p$modifier)); if (any(c(p$outcome, p$exposure) %in% c(unlist(p$covs), p$modifier))) fail("The outcome or exposure cannot also be a confounder."); cc <- cc_note(df, vars); xl <- if (two) pick_level(x, p$xl)
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), ]
d$.y <- d${{y}}; d$.a <- {{a}}
exposure <- glm(.a ~ {{r}}, family = {{fam}}, data = d); L <- model.matrix(exposure); left <- d$.a - fitted(exposure)      # exposure that the confounders do not explain
S <- {{S}}                                                 # who may have a different effect
# Solve: sum of left x (outcome less effect x exposure) = 0. The outcome is first freed of what the confounders predict, for precision
base <- lm(.y ~ L - 1 + S:.a, data = d); free <- d$.y - L %*% coef(base)[seq_len(ncol(L))]
Z <- S * left; psi <- drop(solve(crossprod(Z, S * d$.a), crossprod(Z, free)))
u <- Z * drop(free - (S * d$.a) %*% psi); bread <- solve(crossprod(Z, S * d$.a)); V <- bread %*% crossprod(u) %*% t(bread); se <- sqrt(diag(V))
# Check by the definition: for each trial effect, is the outcome without it still related to the exposure?
grid <- psi[1] + seq(-4, 4, length.out = 41) * se[1]
search <- if (ncol(S) == 1) sapply(grid, function(g) { h <- drop(free - g * d$.a); s <- left * h; sum(s) / sqrt(sum(s^2)) })
crude <- coef(lm(.y ~ .a, data = d))[[".a"]]
)---", vars = qv(vars), y = bt(p$outcome), a = if (two) sprintf("as.integer(as.character(d$%s) == %s)", bt(p$exposure), q(xl)) else paste0("d$", bt(p$exposure)), r = rhs(unique(c(unlist(p$covs), p$modifier))), fam = if (two) "binomial" else "gaussian", S = if (has(p$modifier)) sprintf("model.matrix(~ %s, d)", bt(p$modifier)) else "matrix(1, nrow(d), 1)")
    e <- run_code(code, df); nm <- if (has(p$modifier)) c("Effect in the reference group", paste("Extra effect:", colnames(e$S)[-1])) else "Effect of the exposure"; t <- data.frame(measure = nm, estimate = e$psi, lower = e$psi - 1.96 * e$se, upper = e$psi + 1.96 * e$se, p = 2 * stats::pnorm(-abs(e$psi / e$se))); ps <- stats::fitted(e$exposure)
    res(txt(paste(if (two) sprintf("Exposed: %s = %s.", p$exposure, xl), cc$note)), tbl(t, "G-estimate", if (two) "Change in the mean outcome if exposed." else "Change in the mean outcome for each unit of exposure."), if (!is.null(e$search)) plt(ggplot2::ggplot(data.frame(x = e$grid, z = e$search), ggplot2::aes(.data$x, .data$z)) + ggplot2::geom_hline(yintercept = c(-1.96, 0, 1.96), linetype = c(3, 2, 3), colour = "grey55") + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::annotate("point", x = e$psi[1], y = 0, colour = PAL[2], size = 3) + ggplot2::labs(x = "Trial effect", y = "Remaining association (z)") + theme_epi(), "The search: the estimate is where nothing remains"), tbl(data.frame(measure = "Difference without any adjustment", estimate = e$crude), "For comparison"), code = code,
        review = list(missing_finding(cc), if (two && (min(ps) < 0.02 || max(ps) > 0.98)) finding("warn", "Some people were almost sure to be exposed, or not", "They tell little about the effect. Unlike weighting, g-estimation gives them little influence, but the result then describes the others."), finding("info", "It leans on the exposure model", "Include every common cause of the exposure and the outcome, and curves or interactions where needed.")),
        interpretation = sprintf("The exposure changes the mean outcome by %.2f (95%% CI %.2f to %.2f)%s.", t$estimate[1], t$lower[1], t$upper[1], if (has(p$modifier)) " in the reference group" else ""))
  })

register("pharm.casetime", "Clinical", "Case-crossover and case-time-control", group = "Pharmacoepidemiology", data = FALSE,
  desc = "Compares exposure just before the event with exposure earlier in the same person. A control group takes out the trend of a medicine that is prescribed more and more.",
  validated = "Ratio of the two matched odds ratios (Suissa 1995; Modern Epidemiology, ch. 8 and Szklo and Nieto, ch. 1 on case-crossover designs). Case-crossover part equals a matched-pair analysis.",
  assumptions = "The exposure acts briefly and starts suddenly. Exposure would have followed the same trend in cases as in controls.",
  params = list(p_num("c10", "Cases exposed only in the risk period", min = 0), p_num("c01", "Cases exposed only in the earlier period", min = 0), p_num("k10", "Controls exposed only later (optional)", min = 0, required = FALSE, help = "Exposed in the later period and not in the earlier one."), p_num("k01", "Controls exposed only earlier (optional)", min = 0, required = FALSE, help = "Exposed in the earlier period and not in the later one.")),
  fn = function(p, df) {
    ctl <- has(p$k10) && has(p$k01); whole(p$c10, p$c01, p$k10, p$k01); if (min(p$c10, p$c01) == 0 || (ctl && min(p$k10, p$k01) == 0)) fail("Every number must be at least 1.")
    code <- paste0(fill("b <- {{b}}; c <- {{c}}                       # cases exposed in only one of the two periods\ncase <- log(b / c); v <- 1 / b + 1 / c\nexact <- binom.test(b, b + c)", b = p$c10, c = p$c01), if (ctl) sprintf("\nkb <- %s; kc <- %s\ntrend <- log(kb / kc); vt <- 1 / kb + 1 / kc       # the same comparison in controls shows the trend over time\nboth <- case - trend; vb <- v + vt", p$k10, p$k01)); e <- run_code(code); f <- function(l, b, v) data.frame(analysis = l, `odds ratio` = exp(b), lower = exp(b - 1.96 * sqrt(v)), upper = exp(b + 1.96 * sqrt(v)), p = 2 * stats::pnorm(-abs(b / sqrt(v))), check.names = FALSE); t <- rbind(f("Case-crossover (cases only)", e$case, e$v), if (ctl) f("Trend in exposure (controls)", e$trend, e$vt), if (ctl) f("Case-time-control", e$both, e$vb)); m <- nrow(t)
    res(tbl(t, "Within the same people", sprintf("Exact p for the case-crossover part: %s.", fmt_p(e$exact$p.value))), code = code, review = list(if (!ctl) finding("warn", "A trend in exposure looks like an effect", "If the exposure became more common over the study, this odds ratio is too high even without any effect. Add controls to take the trend out."), if (ctl && abs(e$trend) > 0.2) finding("info", "Exposure changed over time", sprintf("Among controls the later period had %.2f times the odds of exposure.", exp(e$trend))), if (ctl) finding("info", "New confounding is possible", "Cases and controls may differ in why their exposure changed, for example because illness was getting worse."), if (p$c10 + p$c01 < 20) finding("warn", "Few informative cases", "Only people exposed in one period and not the other count.")), interpretation = sprintf("The odds ratio is %.2f (95%% CI %.2f to %.2f)%s.", t[m, 2], t[m, 3], t[m, 4], if (ctl) " after taking out the trend in exposure" else ""))
  })

register("meta.extract", "Synthesis", "Get estimates and standard errors from published results", group = "Meta-analysis", data = FALSE,
  desc = "Turns published ratios or differences, with limits or a p value, into the estimate and standard error a meta-analysis needs, on the same scale and per the same unit of exposure.",
  validated = "Modern Epidemiology, ch. 33: standard error from limits and from a p value (test-based); slope per unit from two exposure groups (ln 0.77 over 6 = -0.044).",
  params = list(p_choice("kind", "Results are", c("ratios (OR, RR, HR)", "differences")), p_table("rows", "Studies", "name, estimate, lower limit, upper limit, p value (only if there are no limits), units of exposure between the two groups (optional)"), p_num("level", "Confidence level of the limits (%)", 95, min = 50, max = 99.9), p_num("per", "Units of exposure for the result", 1, help = "The ratio is given per this many units. Used only where units are typed.")),
  fn = function(p, df) {
    x <- typed(p$rows, c("est", "lower", "upper", "p", "units"), "study", optional = 4, what = "table of studies"); d <- x$d; ra <- startsWith(p$kind, "ratio"); lim <- !is.na(d$lower) & !is.na(d$upper); if (any(!lim & is.na(d$p))) fail(sprintf("%s has neither limits nor a p value.", d$study[!lim & is.na(d$p)][1])); if (ra && any(d$est <= 0 | (lim & d$lower <= 0))) fail("Ratios and their limits must be above zero."); if (any(lim & (d$lower >= d$est | d$upper <= d$est))) fail("Every estimate must lie between its limits."); if (any(!lim & (d$p <= 0 | d$p >= 1))) fail("p values must be between 0 and 1."); if (any(d$units == 0, na.rm = TRUE)) fail("Units between the groups cannot be zero.")
    code <- paste0(x$code, fill(r"---(

to <- {{to}}; z <- qnorm(1 - (1 - {{lv}} / 100) / 2)
d$y <- to(d$est)
d$se <- ifelse(!is.na(d$lower), (to(d$upper) - to(d$lower)) / (2 * z), abs(d$y) / qnorm(1 - d$p / 2))          # from the limits, or from the p value
d$skew <- (to(d$upper) + to(d$lower)) / 2 - d$y                                   # limits should be centred on the estimate
u <- ifelse(is.na(d$units), 1, d$units / {{per}}); d$y <- d$y / u; d$se <- d$se / abs(u)
)---", to = if (ra) "log" else "identity", lv = p$level, per = p$per)); e <- run_code(code); d <- e$d; b <- if (ra) exp else identity; off <- which(abs(d$skew) > 0.15 * d$se * abs(ifelse(is.na(d$units), 1, d$units / p$per)) + if (ra) 0.01 else 0)
    t <- data.frame(study = d$study, y = d$y, se = d$se, est = b(d$y), lower = b(d$y - 1.96 * d$se), upper = b(d$y + 1.96 * d$se), from = ifelse(lim, "limits", "p value")); names(t) <- c("study", if (ra) "log ratio" else "estimate", "standard error", if (ra) "ratio" else "difference", "lower", "upper", "standard error from"); if (!ra) t <- t[, -4]
    res(tbl(t, "Ready for a meta-analysis", if (!all(is.na(d$units))) sprintf("Per %s units of exposure where units were given.", fmt_n(p$per)), digits = 4), plt(forest_plot(data.frame(label = d$study, est = b(d$y), lower = b(d$y - 1.96 * d$se), upper = b(d$y + 1.96 * d$se)), null = if (ra) 1 else 0, log = ra, xlab = if (ra) "Ratio" else "Difference"), "The studies", h = max(2.4, 1.2 + 0.3 * nrow(d))), code = code,
      review = list(if (length(off)) finding("warn", "Limits are not centred on the estimate", sprintf("Check %s for a typing or printing error, or exact limits. The standard error is then only rough.", paste(d$study[off], collapse = ", "))), if (any(!lim)) finding("warn", "Standard error from a p value", "This only works when the p value is exact. A value given as \"less than 0.05\" gives a standard error that is too large."), if (!all(is.na(d$units)) && anyNA(d$units)) finding("warn", "Mixed units", "Some studies have no units, so their results are not per unit of exposure. Do not pool them with the others.")),
      interpretation = sprintf("%d %s ready to pool. Copy the table into a dataset and use Meta-analysis with estimate and standard error.", nrow(d), if (nrow(d) == 1) "study is" else "studies are"))
  })

register("meta.dose", "Synthesis", "Dose-response from published categories", group = "Meta-analysis", data = FALSE, pkgs = "metafor",
  desc = "Published studies report a ratio for each dose category against the same reference group, so the ratios are related to each other. Allows for that, gives one slope per study, and pools the slopes.",
  validated = "Greenland and Longnecker (1992), Modern Epidemiology, ch. 33. With unadjusted counts the slope and its error agree with a grouped logistic or Poisson model.",
  assumptions = "Risk rises or falls in a straight line on the log scale. The dose given for each category represents its members.",
  params = list(p_choice("kind", "Design", c("case-control (total = cases + controls)", "cohort, people (total = everyone)", "cohort, person-time (total = person-time)")), p_table("rows", "Categories", "The first line of each study is its reference group. study, dose, cases, total, ratio (1 for the reference), lower limit, upper limit (leave the limits empty for the reference)"), p_num("per", "Give the slope per this many units of dose", 1, min = 1e-6)),
  fn = function(p, df) {
    x <- typed(p$rows, c("dose", "cases", "total", "ratio", "lower", "upper"), "study", optional = 2, min_rows = 3, what = "table of categories"); d <- x$d; ks <- split(d, factor(d$study, unique(d$study))); pt <- grepl("person-time", p$kind); if (any(d$cases <= 0 | d$total <= 0 | d$ratio <= 0)) fail("Cases, totals and ratios must be above zero."); if (!pt && any(d$cases >= d$total)) fail("The total must be larger than the number of cases.")
    for (k in ks) { if (nrow(k) < 3) fail(sprintf("%s needs a reference group and at least two other categories.", k$study[1])); if (k$ratio[1] != 1) fail(sprintf("The first line of %s must be the reference group, with a ratio of 1.", k$study[1])); if (anyNA(k$lower[-1]) || anyNA(k$upper[-1]) || any(k$lower[-1] >= k$ratio[-1] | k$upper[-1] <= k$ratio[-1] | k$lower[-1] <= 0)) fail(sprintf("In %s every ratio needs limits on both sides of it.", k$study[1])) }
    code <- paste0(x$code, fill(r"---(

slope <- function(k) {
  n <- nrow(k); L <- log(k$ratio[-1]); v <- ((log(k$upper[-1]) - log(k$lower[-1])) / (2 * qnorm(0.975)))^2; M <- sum(k$cases); N <- k$total
  # Counts that fit the published (adjusted) ratios and keep the totals: Newton steps on the cases in the other categories
  A <- k$cases[-1]; for (i in 1:200) { A0 <- M - sum(A); {{B}}
    gap <- L - (log(A) - log(A0) - log({{base}}) + log({{base0}})); H <- diag(1 / A + {{hb}}, n - 1) + 1 / A0 + {{h0}}; step <- solve(H, gap); f <- 1; while (any(A + f * step <= 0) || sum(A + f * step) >= M{{lim}}) f <- f / 2; A <- A + f * step; if (max(abs(step)) < 1e-10) break }
  A0 <- M - sum(A); {{B}}; s0 <- 1 / A0 + {{h0}}; s <- s0 + 1 / A + {{hb}}
  R <- outer(s, s, function(a, b) s0 / sqrt(a * b)); diag(R) <- 1; C <- R * sqrt(outer(v, v))       # covariance of the ratios, through the shared reference
  x <- (k$dose[-1] - k$dose[1]) / {{per}}; W <- solve(C); vb <- 1 / drop(t(x) %*% W %*% x); b <- vb * drop(t(x) %*% W %*% L)
  data.frame(study = k$study[1], b = b, se = sqrt(vb), fit = drop(t(L - b * x) %*% W %*% (L - b * x)), df = n - 2)
}
out <- do.call(rbind, lapply(split(d, factor(d$study, unique(d$study))), slope))
)---", per = p$per, B = if (pt) "B <- Inf; B0 <- Inf" else "B <- N[-1] - A; B0 <- N[1] - A0", base = if (startsWith(p$kind, "case-control")) "B" else "N[-1]", base0 = if (startsWith(p$kind, "case-control")) "B0" else "N[1]",
      hb = if (startsWith(p$kind, "case-control")) "1 / B" else if (pt) "0" else "-1 / N[-1]", h0 = if (startsWith(p$kind, "case-control")) "1 / B0" else if (pt) "0" else "-1 / N[1]", lim = if (pt) "" else " || any(A + f * step >= N[-1]) || M - sum(A + f * step) >= N[1]"), if (length(ks) > 1) "\npooled <- metafor::rma(yi = b, sei = se, data = out, method = \"REML\")")
    e <- run_code(code); o <- e$out; f <- function(l, b, s) data.frame(study = l, `ratio per unit` = exp(b), lower = exp(b - 1.96 * s), upper = exp(b + 1.96 * s), slope = b, `standard error` = s, check.names = FALSE); t <- f(o$study, o$b, o$se); names(t)[2] <- sprintf("ratio per %s", if (p$per == 1) "unit of dose" else paste(fmt_n(p$per), "units of dose")); pq <- stats::pchisq(o$fit, o$df, lower.tail = FALSE); po <- if (!is.null(e$pooled)) { z <- f("Pooled (random effects)", c(e$pooled$b), e$pooled$se); names(z) <- names(t); z }; all <- rbind(t, po); fp <- data.frame(label = all$study, est = all[[2]], lower = all$lower, upper = all$upper)
    cur <- do.call(rbind, lapply(ks, function(k) data.frame(study = k$study, dose = k$dose, est = k$ratio, lower = k$lower, upper = k$upper)))
    res(tbl(all, "Slope of the dose-response", digits = 4), if (!is.null(po)) plt(forest_plot(fp, xlab = names(t)[2], highlight = "Pooled (random effects)"), "Slopes", h = max(2.6, 1.3 + 0.3 * nrow(fp))), tbl(data.frame(study = o$study, `chi-square` = o$fit, df = o$df, p = pq, check.names = FALSE), "Does a straight line fit?"), if (!is.null(po)) tbl(data.frame(measure = c("Differences between studies, I squared (%)", "p for differences between studies"), value = c(fmt_n(e$pooled$I2, 1), fmt_p(e$pooled$QEp))), "Do the studies agree?"),
        plt(ggplot2::ggplot(cur, ggplot2::aes(.data$dose, .data$est, colour = .data$study)) + ggplot2::geom_hline(yintercept = 1, linetype = 2, colour = "grey55") + ggplot2::geom_errorbar(data = cur[!is.na(cur$lower), ], ggplot2::aes(ymin = .data$lower, ymax = .data$upper), width = 0) + ggplot2::geom_line(linewidth = 0.8) + ggplot2::geom_point(size = 2.2) + ggplot2::scale_y_log10() + ggplot2::scale_colour_manual(values = rep(PAL, 6), name = NULL) + ggplot2::labs(x = "Dose", y = "Ratio against the reference") + theme_epi(), "Published categories"), code = code,
        review = list(if (any(pq < 0.1)) finding("warn", "A straight line does not fit everywhere", sprintf("Look at the shape in %s. The slope then only sums up a curve.", paste(o$study[pq < 0.1], collapse = ", "))), finding("info", "Open-ended top category", "The dose given to a category such as \"more than 5\" is a guess and carries much weight. Try another value."), if (!is.null(po) && e$pooled$I2 > 50) finding("warn", "The studies disagree", "Slopes differ by more than chance. Look for reasons before you quote the pooled one.")),
        interpretation = { l <- all[nrow(all), ]; sprintf("%s: the ratio is multiplied by %.3f (95%% CI %.3f to %.3f) for every %s of dose.", l$study, l[[2]], l$lower, l$upper, if (p$per == 1) "unit" else paste(fmt_n(p$per), "units")) })
  })
