# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Clinical epidemiology, surveillance, time series, evidence synthesis, burden, psychometrics, prediction, genetics, spatial.

register("clin.tests", "Clinical", "Diagnostic test accuracy", group = "Diagnostic accuracy", pkgs = "epiR",
  desc = "Sensitivity, specificity, predictive values and likelihood ratios of a test against a reference standard.",
  validated = "epiR::epi.tests with exact confidence intervals; checked against the worked example in Altman and Bland (1994).",
  formula = "Se = TP/(TP+FN);  Sp = TN/(TN+FP);  PPV = TP/(TP+FP);  NPV = TN/(TN+FN);  LR+ = Se/(1-Sp);  LR- = (1-Se)/Sp",
  assumptions = "Predictive values depend on prevalence in this sample and do not transfer to populations with a different prevalence.",
  params = list(p_var("test", "Test result"), p_level("tpos", "Category meaning test positive", of = "test"), p_var("ref", "Reference standard"), p_level("rpos", "Category meaning disease present", of = "ref")),
  fn = function(p, df) {
    tl <- pick_level(df[[p$test]], p$tpos); rl <- pick_level(df[[p$ref]], p$rpos)
    code <- sprintf("tab <- table(test = factor(as.character(df$%s) == %s, c(TRUE, FALSE), c(\"positive\", \"negative\")), disease = factor(as.character(df$%s) == %s, c(TRUE, FALSE), c(\"present\", \"absent\")))\nacc <- epi.tests(tab, method = \"exact\", conf.level = 0.95)", bt(p$test), q(tl), bt(p$ref), q(rl))
    e <- run_code(code, df); d <- e$acc$detail
    lab <- c(ap = "Apparent prevalence (test positive)", tp = "True prevalence", se = "Sensitivity", sp = "Specificity", diag.ac = "Accuracy", diag.or = "Diagnostic odds ratio", nndx = "Number needed to diagnose", youden = "Youden index",
             pv.pos = "Positive predictive value", pv.neg = "Negative predictive value", lr.pos = "Positive likelihood ratio", lr.neg = "Negative likelihood ratio")
    d <- d[d$statistic %in% names(lab), ]; d$statistic <- lab[d$statistic]
    res(txt(sprintf("Test positive: %s = %s. Disease present: %s = %s.", p$test, tl, p$ref, rl)), tbl(cbind(` ` = rownames(e$tab), as.data.frame.matrix(e$tab)), "Test against reference"), tbl(stats::setNames(d, c("statistic", "estimate", "lower", "upper")), "Accuracy", "Exact 95% confidence intervals."), code = code)
  })

register("clin.roc", "Clinical", "ROC curve and cut-off", group = "Diagnostic accuracy", pkgs = "pROC", stochastic = TRUE,
  desc = "Area under the ROC curve with confidence interval, the cut-off that maximises Youden's index, and an optional comparison of two markers.",
  validated = "pROC (Robin et al.); DeLong confidence intervals and test.",
  params = list(p_var("ref", "Disease status"), p_level("rpos", "Category meaning disease present", of = "ref"), p_var("marker", "Marker or score", kind = "numeric"), p_var("marker2", "Second marker to compare (optional)", kind = "numeric", required = FALSE)),
  fn = function(p, df) {
    rl <- pick_level(df[[p$ref]], p$rpos)
    code <- sprintf("d <- df[complete.cases(df[, %s]), ]\nstatus <- as.integer(as.character(d$%s) == %s)\nr1 <- roc(status, d$%s, quiet = TRUE)\nauc_ci <- ci.auc(r1)\nbest <- coords(r1, \"best\", best.method = \"youden\", ret = c(\"threshold\", \"sensitivity\", \"specificity\"))%s",
                    qv(c(p$ref, p$marker, p$marker2)), bt(p$ref), q(rl), bt(p$marker), if (has(p$marker2)) sprintf("\nr2 <- roc(status, d$%s, quiet = TRUE)\ncmp <- roc.test(r1, r2, method = \"delong\")", bt(p$marker2)) else "")
    e <- run_code(code, df)
    t <- data.frame(marker = p$marker, AUC = as.numeric(e$auc_ci[2]), lower = e$auc_ci[1], upper = e$auc_ci[3], direction = if (e$r1$direction == "<") "higher values indicate disease" else "lower values indicate disease")
    cv <- data.frame(marker = p$marker, fpr = 1 - e$r1$specificities, tpr = e$r1$sensitivities)
    if (!is.null(e$r2)) { c2 <- pROC::ci.auc(e$r2); t <- rbind(t, data.frame(marker = p$marker2, AUC = as.numeric(c2[2]), lower = c2[1], upper = c2[3], direction = if (e$r2$direction == "<") "higher values indicate disease" else "lower values indicate disease"))
      cv <- rbind(cv, data.frame(marker = p$marker2, fpr = 1 - e$r2$specificities, tpr = e$r2$sensitivities)) }
    cv <- cv[order(cv$marker, cv$tpr, cv$fpr), ]
    res(tbl(t, "Area under the curve", "DeLong 95% confidence intervals."), tbl(as.data.frame(e$best), sprintf("Cut-off maximising Youden's index (%s)", p$marker), "Chosen in these data, so its accuracy is optimistic; confirm in new data."),
        if (!is.null(e$cmp)) tbl(data.frame(test = "DeLong test for a difference in AUC", statistic = unname(e$cmp$statistic), p = e$cmp$p.value), "Comparison"),
        plt(ggplot2::ggplot(cv, ggplot2::aes(fpr, tpr, colour = marker)) + ggplot2::geom_abline(linetype = 2, colour = "grey60") + ggplot2::geom_path(linewidth = 1) + ggplot2::scale_colour_manual(values = PAL) + ggplot2::coord_equal() + ggplot2::labs(x = "1 - specificity", y = "Sensitivity", colour = NULL) + theme_epi(), "ROC curve", w = 5.5, h = 5.5), code = code)
  })

register("clin.agreement", "Clinical", "Agreement: kappa, ICC and Bland-Altman", group = "Agreement", pkgs = c("irr", "psych"),
  desc = "Agreement between two raters or methods. Kappa for categories; intraclass correlation and Bland-Altman limits for measurements.",
  validated = "irr::kappa2, psych::cohen.kappa (interval) and irr::icc; Bland-Altman limits as in Bland and Altman (1986).",
  params = list(p_var("a", "Rater or method 1"), p_var("b", "Rater or method 2"), p_choice("type", "Data type", c("categories", "measurements")), p_choice("weight", "Kappa weights (ordered categories)", c("unweighted", "equal", "squared"))),
  fn = function(p, df) {
    if (p$type == "categories") {
      code <- sprintf("d <- df[complete.cases(df[, %1$s]), %1$s]
# both raters on the same categories, in their own order
merge_levels <- function(a, b) { if (length(b) > length(a)) { z <- a; a <- b; b <- z }   # a category one rater lacks goes after the one before it
  for (x in setdiff(b, a)) { i <- match(x, b); a <- append(a, x, if (i > 1) match(b[i - 1], a) else 0) }; a }
lev <- if (is.factor(d[[1]]) && is.factor(d[[2]])) merge_levels(levels(d[[1]]), levels(d[[2]])) else sort(unique(unlist(lapply(d, function(x) if (is.factor(x)) as.character(x) else x))))
lev <- lev[lev %%in%% as.character(d[[1]]) | lev %%in%% as.character(d[[2]])]
tab <- table(factor(d[[1]], lev), factor(d[[2]], lev))
k <- kappa2(data.frame(lapply(d, function(x) as.integer(factor(x, lev)))), weight = %2$s)  # kappa and its p value
# standard error for the interval: Fleiss, Cohen and Everitt (1969). The one behind the p value assumes no agreement.
apart <- abs(outer(seq_along(lev), seq_along(lev), \"-\")) / (length(lev) - 1)
se <- sqrt(psych::cohen.kappa(unclass(tab), w = %3$s)$var.weighted)", qv(c(p$a, p$b)), q(p$weight), switch(p$weight, equal = "1 - apart", squared = "1 - apart^2", "1 * (apart == 0)"))
      e <- run_code(code, df); se <- e$se
      res(tbl(cbind(` ` = rownames(e$tab), as.data.frame.matrix(e$tab)), sprintf("%s (rows) against %s (columns)", p$a, p$b)),
          tbl(data.frame(statistic = c("Observed agreement", "Cohen's kappa", "lower", "upper", "p"), value = c(fmt_n(sum(diag(e$tab)) / sum(e$tab)), fmt_n(e$k$value), fmt_n(e$k$value - 1.96 * se), fmt_n(e$k$value + 1.96 * se), fmt_p(e$k$p.value))), "Agreement beyond chance"), code = code,
          review = list(finding("info", "Kappa and prevalence", "Kappa falls when one category is rare even if raw agreement is high. Report observed agreement alongside it.")))
    } else {
      code <- sprintf("d <- df[complete.cases(df[, %s]), %s]\nic <- icc(d, model = \"twoway\", type = \"agreement\", unit = \"single\")\ndiff <- d[[1]] - d[[2]]; avg <- (d[[1]] + d[[2]]) / 2\nbias <- mean(diff); loa <- bias + c(-1.96, 1.96) * sd(diff)", qv(c(p$a, p$b)), qv(c(p$a, p$b)))
      e <- run_code(code, df); n <- length(e$diff); seb <- stats::sd(e$diff) / sqrt(n)
      res(tbl(data.frame(statistic = c("Intraclass correlation (two-way, absolute agreement, single measure)", "lower", "upper", "Mean difference (bias)", "bias lower", "bias upper", "Lower limit of agreement", "Upper limit of agreement"),
                         value = c(e$ic$value, e$ic$lbound, e$ic$ubound, e$bias, e$bias - stats::qt(.975, n - 1) * seb, e$bias + stats::qt(.975, n - 1) * seb, e$loa)), "Agreement"),
          plt(ggplot2::ggplot(data.frame(avg = e$avg, diff = e$diff), ggplot2::aes(avg, diff)) + ggplot2::geom_point(colour = PAL[1], alpha = .7) + ggplot2::geom_hline(yintercept = c(e$bias, e$loa), linetype = c(1, 2, 2), colour = c("black", PAL[2], PAL[2])) +
                ggplot2::labs(x = "Mean of the two methods", y = sprintf("%s minus %s", p$a, p$b)) + theme_epi(), "Bland-Altman plot"), code = code)
    }
  })

register("surveil.detect", "Surveillance", "Aberration detection", group = "Outbreak detection", pkgs = "surveillance",
  desc = "Flags periods where counts exceed what the series' own history predicts. Methods: EARS C1 to C3, CUSUM, and Farrington flexible.",
  validated = "surveillance (Höhle; Salmon, Schumacher, Höhle 2016): earsC, cusum, farringtonFlexible.",
  assumptions = "The past is a fair guide to the expected baseline. Reporting delays and changes in case definition produce false signals.",
  params = list(p_var("count", "Count per period", kind = "numeric"), p_var("date", "Period start date"), p_choice("freq", "Periods per year", c("52", "12", "365")),
                p_choice("method", "Method", c("EARS C1", "EARS C2", "EARS C3", "CUSUM", "Farrington flexible")), p_num("last", "Monitor the last ... periods", 26, min = 1)),
  fn = function(p, df) {
    alg <- switch(p$method, "EARS C1" = "earsC(sts, control = list(range = rng, method = \"C1\"))", "EARS C2" = "earsC(sts, control = list(range = rng, method = \"C2\"))", "EARS C3" = "earsC(sts, control = list(range = rng, method = \"C3\"))",
                  "CUSUM" = "cusum(sts, control = list(range = rng, k = 1.04, h = 2.26, m = NULL, trans = \"standard\"))", "Farrington flexible" = "farringtonFlexible(sts, control = list(range = rng, b = min(3, floor((nrow(d) - max(length(rng))) / freq) - 1), w = 3, weightsThreshold = 2.58, pastWeeksNotIncluded = 26 * (freq == 52) + 3 * (freq != 52), thresholdMethod = \"delta\"))")
    code <- sprintf("d <- df[order(df$%s), ]\nfreq <- %s\nsts <- sts(observed = d$%s, start = c(as.integer(format(as.Date(as.character(d$%s[1])), \"%%Y\")), 1), frequency = freq)\nrng <- (nrow(d) - %d + 1):nrow(d)\nmon <- %s\nout <- data.frame(date = d$%s[rng], observed = as.vector(observed(mon)), threshold = as.vector(upperbound(mon)), alarm = as.vector(alarms(mon)))",
                    bt(p$date), p$freq, bt(p$count), bt(p$date), as.integer(min(p$last, nrow(df) - 8)), alg, bt(p$date))
    e <- run_code(code, df); o <- e$out; o$date <- as.Date(as.character(o$date))
    al <- o[o$alarm %in% TRUE, ]
    res(txt(sprintf("%d of the %d monitored periods raised an alarm.", nrow(al), nrow(o))),
        plt(ggplot2::ggplot(o, ggplot2::aes(date, observed)) + ggplot2::geom_col(fill = "#b9d3dc") + ggplot2::geom_step(ggplot2::aes(y = threshold), colour = PAL[2], direction = "mid") + ggplot2::geom_point(data = al, colour = PAL[2], size = 2.5, shape = 17) +
              ggplot2::labs(x = NULL, y = "Count") + theme_epi(), "Observed counts, alarm threshold (red) and alarms (triangles)", w = 8),
        if (nrow(al)) tbl(transform(al, date = as.character(date))[, 1:3], "Alarms"), code = code,
        review = list(finding("info", "Signals are prompts, not conclusions", "An alarm says the count is statistically unusual. Verify with line lists and local knowledge before acting.")))
  })

register("surveil.channel", "Surveillance", "Endemic channel", group = "Outbreak detection",
  desc = "Compares the current year with the range seen in the same period of earlier years (median and quartiles).",
  validated = "Quantiles by period over historical years (Bortman 1999), computed with stats::quantile.",
  params = list(p_var("count", "Count per period", kind = "numeric"), p_var("date", "Period start date"), p_choice("by", "Period", c("month", "week"))),
  fn = function(p, df) {
    code <- sprintf("dt <- as.Date(as.character(df$%s))\nyear <- as.integer(format(dt, \"%%Y\")); period <- as.integer(format(dt, %s))\ncur <- max(year)\nhist <- aggregate(df$%s[year < cur], list(period = period[year < cur]), function(x) quantile(x, c(.25, .5, .75), na.rm = TRUE))\nchannel <- data.frame(period = hist$period, success = hist$x[, 1], security = hist$x[, 2], alert = hist$x[, 3])\ncurrent <- data.frame(period = period[year == cur], observed = df$%s[year == cur])\nchannel <- merge(channel, current, all.x = TRUE)", bt(p$date), q(if (p$by == "month") "%m" else "%V"), bt(p$count), bt(p$count))
    e <- run_code(code, df); ch <- e$channel
    ch$zone <- ifelse(is.na(ch$observed), "", ifelse(ch$observed > ch$alert, "epidemic", ifelse(ch$observed > ch$security, "alert", ifelse(ch$observed > ch$success, "security", "success"))))
    res(plt(ggplot2::ggplot(ch, ggplot2::aes(period)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = 0, ymax = success), fill = "#cfe8cf") + ggplot2::geom_ribbon(ggplot2::aes(ymin = success, ymax = security), fill = "#fff2c2") + ggplot2::geom_ribbon(ggplot2::aes(ymin = security, ymax = alert), fill = "#f9d2b0") +
              ggplot2::geom_line(ggplot2::aes(y = observed), linewidth = 1, colour = "black", na.rm = TRUE) + ggplot2::geom_point(ggplot2::aes(y = observed), na.rm = TRUE) + ggplot2::labs(x = p$by, y = "Count") + theme_epi(), sprintf("Endemic channel; black line is %d", e$cur), w = 8),
        tbl(ch, "Channel", "success: below the first quartile of earlier years; security: up to the median; alert: up to the third quartile; epidemic: above it."), code = code)
  })

register("ts.forecast", "Forecast", "Time series forecast (ARIMA, ETS)", group = "Forecasting", pkgs = "forecast",
  desc = "Fits a seasonal ARIMA or exponential smoothing model chosen by information criteria, checks residuals, validates on held-back data and forecasts ahead.",
  validated = "forecast (Hyndman and Khandakar): auto.arima and ets.",
  assumptions = "The patterns in the past continue. Prediction intervals assume the model is right and are usually too narrow.",
  params = list(p_var("y", "Series (one value per period)", kind = "numeric"), p_var("date", "Period start date"), p_choice("freq", "Periods per year", c("12", "52", "4", "1", "365")),
                p_choice("model", "Model", c("ARIMA (automatic)", "ETS (exponential smoothing)")), p_num("h", "Periods to forecast", 12, min = 1), p_num("holdout", "Periods held back for validation", 12, min = 0)),
  fn = function(p, df) {
    fn <- if (grepl("ARIMA", p$model)) "auto.arima" else "ets"
    code <- sprintf("d <- df[order(df$%s), ]\ny <- ts(d$%s, frequency = %s, start = c(as.integer(format(as.Date(as.character(d$%s[1])), \"%%Y\")), 1))\nfit <- %s(y)\nfc <- forecast(fit, h = %d)\nlb <- Box.test(residuals(fit), lag = min(2 * %s, length(y) %%/%% 5), type = \"Ljung-Box\")%s",
                    bt(p$date), bt(p$y), p$freq, bt(p$date), fn, as.integer(p$h), p$freq,
                    if (p$holdout > 0) sprintf("\ntrain <- head(y, length(y) - %d); test <- tail(y, %d)\nacc <- accuracy(forecast(%s(train), h = %d), test)", as.integer(p$holdout), as.integer(p$holdout), fn, as.integer(p$holdout)) else "")
    e <- run_code(code, df); f <- as.data.frame(e$fc)
    rev <- if (e$lb$p.value < 0.05) list(finding("warn", "Residual autocorrelation", sprintf("Ljung-Box p = %s: structure remains in the residuals, so the model misses part of the pattern and intervals are unreliable.", fmt_p(e$lb$p.value)))) else list()
    res(txt(paste("Model chosen:", if (fn == "auto.arima") as.character(e$fc$method) else e$fit$method)),
        plt(forecast::autoplot(e$fc) + ggplot2::labs(x = NULL, y = p$y, title = NULL) + theme_epi(), "Series and forecast with 80% and 95% prediction intervals", w = 8),
        tbl(data.frame(period = rownames(f), forecast = f[, 1], `lower 95%` = f[, 4], `upper 95%` = f[, 5], check.names = FALSE), "Forecast"),
        if (!is.null(e$acc)) tbl(data.frame(set = c("Fitting data", "Held-back data"), RMSE = e$acc[, "RMSE"], MAE = e$acc[, "MAE"], `MAPE (%)` = e$acc[, "MAPE"], MASE = e$acc[, "MASE"], check.names = FALSE), "Forecast accuracy", sprintf("The model was refitted without the last %d periods and scored on them. MASE below 1 beats a seasonal naive forecast.", as.integer(p$holdout))),
        code = code, review = rev)
  })

register("ts.decompose", "Forecast", "Seasonal decomposition", group = "Describing series",
  desc = "Splits a series into trend, seasonal pattern and remainder (STL).",
  validated = "stats::stl (Cleveland et al. 1990).",
  params = list(p_var("y", "Series", kind = "numeric"), p_var("date", "Period start date"), p_choice("freq", "Periods per year", c("12", "52", "4", "365"))),
  fn = function(p, df) {
    code <- sprintf("d <- df[order(df$%s), ]\ny <- ts(d$%s, frequency = %s)\ndec <- stl(y, s.window = \"periodic\", robust = TRUE)\nstrength_season <- max(0, 1 - var(dec$time.series[, \"remainder\"]) / var(dec$time.series[, \"seasonal\"] + dec$time.series[, \"remainder\"]))\nstrength_trend <- max(0, 1 - var(dec$time.series[, \"remainder\"]) / var(dec$time.series[, \"trend\"] + dec$time.series[, \"remainder\"]))", bt(p$date), bt(p$y), p$freq)
    e <- run_code(code, df)
    res(plt(plot(e$dec, col = PAL[1]), "Decomposition", h = 6), tbl(data.frame(quantity = c("Strength of seasonality (0 to 1)", "Strength of trend (0 to 1)"), value = c(e$strength_season, e$strength_trend)), "Summary"), code = code)
  })

register("meta.analysis", "Synthesis", "Meta-analysis", group = "Pairwise", pkgs = "metafor",
  desc = "Pools study results with fixed and random effects models; forest and funnel plots; heterogeneity; small-study effects, trim and fill; each study left out in turn; optional moderator (meta-regression).",
  validated = "metafor (Viechtbauer). Reproduces the published BCG vaccine analysis (pooled log RR -0.71, REML).",
  assumptions = "Studies estimate comparable effects. Funnel asymmetry tests have little power with fewer than 10 studies.",
  params = list(p_choice("input", "Data", c("events and totals in two groups", "effect estimate and standard error")), p_var("study", "Study label"),
                p_var("e1", "Events, group 1 (or the effect estimate)", kind = "numeric"), p_var("n1", "Total, group 1 (or the standard error)", kind = "numeric"),
                p_var("e2", "Events, group 2", kind = "numeric", required = FALSE), p_var("n2", "Total, group 2", kind = "numeric", required = FALSE),
                p_choice("measure", "Effect measure (events input)", c("RR", "OR", "RD")), p_choice("method", "Between-study variance", c("REML", "DL", "PM")),
                p_bool("exp", "Estimates are on the log scale (show ratios)", TRUE), p_var("mod", "Moderator for meta-regression (optional)", required = FALSE)),
  fn = function(p, df) {
    ev <- grepl("events", p$input); if (ev && !(has(p$e2) && has(p$n2))) fail("Choose the events and totals of group 2.")
    dat <- if (ev) sprintf("dat <- escalc(measure = %s, ai = %s, n1i = %s, ci = %s, n2i = %s, data = df, slab = df$%s)", q(p$measure), bt(p$e1), bt(p$n1), bt(p$e2), bt(p$n2), bt(p$study))
           else sprintf("dat <- data.frame(df, yi = df$%s, vi = df$%s^2)", bt(p$e1), bt(p$n1))
    code <- sprintf("%s\nre <- rma(yi, vi, data = dat, method = %s, test = \"knha\"%s)\nfe <- rma(yi, vi, data = dat, method = \"EE\")\negger <- tryCatch(regtest(re, model = \"lm\"), error = function(e) NULL)\nbegg <- tryCatch(suppressWarnings(ranktest(re)), error = function(e) NULL); filled <- tryCatch(trimfill(re), error = function(e) NULL)\nwithout <- if (re$k > 2) leave1out(re)%s", dat, q(p$method), if (ev) "" else sprintf(", slab = dat$%s", bt(p$study)),
                    if (has(p$mod)) sprintf("\nmr <- rma(yi, vi, mods = ~ %s, data = dat, method = %s, test = \"knha\")", bt(p$mod), q(p$method)) else "")
    e <- run_code(code, df); ratio <- (ev && p$measure != "RD") || (!ev && p$exp); tr <- if (ratio) exp else identity
    pr <- stats::predict(e$re)
    t <- data.frame(model = c("Random effects", "Common (fixed) effect"), estimate = tr(c(e$re$beta, e$fe$beta)), lower = tr(c(e$re$ci.lb, e$fe$ci.lb)), upper = tr(c(e$re$ci.ub, e$fe$ci.ub)), p = c(e$re$pval, e$fe$pval))
    het <- data.frame(statistic = c("Studies", "Tau squared (between-study variance)", "I squared (%)", "Q", "p for heterogeneity", "95% prediction interval, lower", "95% prediction interval, upper"),
                      value = c(fmt_n(e$re$k), fmt_n(e$re$tau2, 4), fmt_n(e$re$I2, 1), fmt_n(e$re$QE, 2), fmt_p(e$re$QEp), fmt_n(tr(pr$pi.lb)), fmt_n(tr(pr$pi.ub))))
    rev <- list(); if (e$re$I2 > 50) rev[[1]] <- finding("warn", "Heterogeneity", sprintf("I squared is %.0f%%: the studies disagree more than chance explains. A single pooled number may mislead; look for reasons and report the prediction interval.", e$re$I2))
    if (e$re$k < 10) rev[[length(rev) + 1]] <- finding("info", "Few studies", "With fewer than 10 studies, between-study variance and funnel asymmetry are poorly estimated.")
    if (!is.null(e$egger) && e$egger$pval < 0.1) rev[[length(rev) + 1]] <- finding("warn", "Small-study effects", sprintf("Egger's test p = %s: smaller studies show different effects, which can reflect publication bias.", fmt_p(e$egger$pval)))
    res(tbl(t, sprintf("Pooled %s", if (ev) c(RR = "risk ratio", OR = "odds ratio", RD = "risk difference")[[p$measure]] else "estimate"), "Random effects intervals use the Knapp-Hartung adjustment."), tbl(het, "Heterogeneity"),
        if (!is.null(e$egger)) tbl(data.frame(test = c("Egger regression test for funnel asymmetry", if (!is.null(e$begg)) "Begg rank correlation test"), statistic = c(e$egger$zval, if (!is.null(e$begg)) unname(e$begg$tau)), p = c(e$egger$pval, if (!is.null(e$begg)) e$begg$pval)), "Small-study effects"),
        if (!is.null(e$filled)) tbl(data.frame(pooled = c("As found", "After trim and fill"), `studies added` = c(0L, as.integer(e$filled$k0)), estimate = tr(c(e$re$beta, e$filled$beta)), lower = tr(c(e$re$ci.lb, e$filled$ci.lb)), upper = tr(c(e$re$ci.ub, e$filled$ci.ub)), check.names = FALSE), "If the funnel were made symmetric", "Trim and fill adds mirror images of extreme small studies. It is a what-if, not a correction."),
        if (!is.null(e$without)) tbl(data.frame(`left out` = as.character(e$re$slab), estimate = tr(e$without$estimate), lower = tr(e$without$ci.lb), upper = tr(e$without$ci.ub), p = e$without$pval, `I squared (%)` = e$without$I2, check.names = FALSE), "Pooled result without each study", "If leaving out one study changes the answer, say so."),
        if (!is.null(e$mr)) tbl(data.frame(term = sub("^intrcpt$", "Intercept", rownames(e$mr$beta)), coefficient = as.vector(e$mr$beta), lower = e$mr$ci.lb, upper = e$mr$ci.ub, p = e$mr$pval), "Meta-regression (model scale)", sprintf("The moderator explains %.0f%% of between-study variance.", e$mr$R2 %||% 0)),
        plt(metafor::forest(e$re, atransf = if (ratio) exp else NULL, header = TRUE, mlab = "Random effects model", cex = .8), "Forest plot", w = 8, h = 2.2 + .28 * e$re$k),
        plt(metafor::funnel(e$re, atransf = if (ratio) exp else NULL), "Funnel plot", w = 6, h = 4.5), code = code, review = rev)
  })

register("burden.daly", "Burden", "Disability-adjusted life years", group = "Burden of disease", data = TRUE,
  desc = "Years of life lost, years lived with disability and DALYs, from one row per age group (or cause).",
  validated = "WHO Global Health Estimates method (prevalence-based YLD, no age weighting or discounting); arithmetic checked against the WHO worked example.",
  formula = "YLL = deaths x remaining life expectancy at age of death;  YLD = prevalent cases x disability weight;  DALY = YLL + YLD",
  params = list(p_var("group", "Age group or cause"), p_var("deaths", "Deaths", kind = "numeric"), p_var("le", "Standard remaining life expectancy at that age", kind = "numeric"),
                p_var("cases", "Prevalent cases", kind = "numeric"), p_var("dw", "Disability weight", kind = "numeric"), p_var("pop", "Population (optional, for rates)", kind = "numeric", required = FALSE)),
  fn = function(p, df) {
    code <- sprintf("b <- data.frame(group = df$%s, YLL = df$%s * df$%s, YLD = df$%s * df$%s)\nb$DALY <- b$YLL + b$YLD%s\ntotal <- colSums(b[, c(\"YLL\", \"YLD\", \"DALY\")])", bt(p$group), bt(p$deaths), bt(p$le), bt(p$cases), bt(p$dw), if (has(p$pop)) sprintf("\nb$DALY_per_100000 <- 1e5 * b$DALY / df$%s", bt(p$pop)) else "")
    e <- run_code(code, df); b <- e$b
    long <- rbind(data.frame(group = b$group, part = "YLL", v = b$YLL), data.frame(group = b$group, part = "YLD", v = b$YLD)); long$group <- factor(long$group, unique(b$group))
    res(tbl(rbind(b, data.frame(group = "Total", t(e$total), DALY_per_100000 = if (has(p$pop)) 1e5 * e$total[["DALY"]] / sum(df[[p$pop]]) else NULL)[, names(b)]), "Burden", digits = 1),
        plt(ggplot2::ggplot(long, ggplot2::aes(group, v, fill = part)) + ggplot2::geom_col() + ggplot2::scale_fill_manual(values = PAL[c(2, 1)], name = NULL) + ggplot2::labs(x = NULL, y = "DALYs") + theme_epi(), "DALYs by group"), code = code)
  })

register("burden.paf", "Burden", "Population attributable fraction", group = "Burden of disease", data = FALSE,
  desc = "Share of cases that would not occur if the exposure were removed, for an exposure with up to five levels, with a simulation interval.",
  validated = "Levin's formula for multiple exposure levels; checked against the single-exposure formula and epiR.",
  formula = "PAF = sum(p_i (RR_i - 1)) / (1 + sum(p_i (RR_i - 1)))",
  assumptions = "The risk ratios are causal and unconfounded, and apply to this population. With adjusted risk ratios, Miettinen's formula with exposure prevalence among cases is preferable.",
  params = list(p_text("prev", "Prevalence of each exposed level, comma separated", "0.2, 0.1", required = TRUE), p_text("rr", "Risk ratio of each level against the unexposed", "1.5, 2.5", required = TRUE),
                p_text("lower", "Lower 95% limits of the risk ratios (optional)"), p_text("upper", "Upper 95% limits (optional)"), p_num("cases", "Total cases in the population (optional)", required = FALSE)), stochastic = TRUE,
  fn = function(p, df) {
    ci <- has(p$lower) && has(p$upper)
    code <- sprintf("prev <- c(%s); rr <- c(%s)\npaf <- sum(prev * (rr - 1)) / (1 + sum(prev * (rr - 1)))%s", p$prev, p$rr,
                    if (ci) sprintf("\nse <- (log(c(%s)) - log(c(%s))) / (2 * 1.96)\ndraws <- replicate(10000, { r <- exp(rnorm(length(rr), log(rr), se)); sum(prev * (r - 1)) / (1 + sum(prev * (r - 1))) })\ninterval <- quantile(draws, c(.025, .975))", p$upper, p$lower) else "")
    e <- run_code(code)
    t <- data.frame(quantity = "Population attributable fraction (%)", estimate = 100 * e$paf, lower = if (ci) 100 * e$interval[1] else NA, upper = if (ci) 100 * e$interval[2] else NA)
    if (has(p$cases)) t <- rbind(t, data.frame(quantity = "Attributable cases", estimate = p$cases * e$paf, lower = if (ci) p$cases * e$interval[1] else NA, upper = if (ci) p$cases * e$interval[2] else NA))
    res(tbl(t, "Attributable burden", if (ci) "Interval from 10,000 draws of the risk ratios; exposure prevalence is taken as known." else NULL, digits = 1), code = code)
  })

register("psy.reliability", "Measure", "Scale reliability", group = "Psychometrics", pkgs = "psych",
  desc = "Cronbach's alpha, McDonald's omega, and item statistics for a multi-item scale.",
  validated = "psych (Revelle): alpha and omega.",
  params = list(p_var("items", "Items", kind = "numeric", multiple = TRUE), p_bool("check", "Reverse items that correlate negatively with the total", FALSE)),
  fn = function(p, df) {
    code <- sprintf("items <- df[, %s]\na <- alpha(items, check.keys = %s)\nom <- tryCatch(omega(items, nfactors = 1, plot = FALSE), error = function(e) NULL)", qv(p$items), p$check)
    e <- run_code(code, df); it <- e$a$item.stats; dr <- e$a$alpha.drop
    rev <- list(); neg <- rownames(it)[it$r.drop < 0]; if (length(neg)) rev[[1]] <- finding("warn", "Items against the scale", paste0("These items correlate negatively with the rest: ", paste(neg, collapse = ", "), ". They may need reverse coding."))
    res(tbl(data.frame(statistic = c("Cronbach's alpha", "lower", "upper", "McDonald's omega total", "Average inter-item correlation", "Items", "Complete responses"),
                       value = c(e$a$total$raw_alpha, e$a$feldt$lower.ci[[1]], e$a$feldt$upper.ci[[1]], if (!is.null(e$om)) e$om$omega.tot else NA, e$a$total$average_r, length(p$items), sum(stats::complete.cases(e$items)))), "Reliability", "Feldt 95% confidence interval for alpha."),
        tbl(data.frame(item = rownames(it), n = it$n, mean = it$mean, sd = it$sd, `item-rest correlation` = it$r.drop, `alpha if item dropped` = dr$raw_alpha, check.names = FALSE), "Item statistics"), code = code, review = rev)
  })

register("psy.efa", "Measure", "Exploratory factor analysis", group = "Psychometrics", pkgs = "psych", stochastic = TRUE,
  desc = "Finds the factor structure behind a set of items, with parallel analysis to suggest the number of factors.",
  validated = "psych: fa and fa.parallel.",
  params = list(p_var("items", "Items", kind = "numeric", multiple = TRUE), p_num("nf", "Number of factors (0: use parallel analysis)", 0, min = 0, max = 20), p_choice("rotate", "Rotation", c("oblimin", "varimax", "promax", "none"))),
  fn = function(p, df) {
    code <- sprintf("items <- na.omit(df[, %s])\noptions(mc.cores = 1)  # one core, so that the seed gives the same answer each time\npa <- fa.parallel(items, fa = \"fa\", plot = FALSE)\nnf <- %s\nfit <- fa(items, nfactors = nf, rotate = %s, fm = \"minres\")\nkmo <- KMO(items)", qv(p$items), if (p$nf > 0) as.integer(p$nf) else "max(1, pa$nfact)", q(p$rotate))
    e <- run_code(code, df); L <- unclass(e$fit$loadings); ld <- data.frame(item = rownames(L), round(L, 3), communality = e$fit$communality, check.names = FALSE)
    res(tbl(data.frame(statistic = c("Factors suggested by parallel analysis", "Factors extracted", "Kaiser-Meyer-Olkin sampling adequacy", "RMSEA", "Tucker-Lewis index", "Variance explained (%)"),
                       value = c(e$pa$nfact, e$nf, e$kmo$MSA, e$fit$RMSEA[[1]] %||% NA, e$fit$TLI %||% NA, 100 * sum(e$fit$Vaccounted["Proportion Var", ]))), "Summary"),
        tbl(ld, "Factor loadings", "Loadings above about 0.4 in absolute value are usually treated as salient."),
        plt(ggplot2::ggplot(data.frame(k = seq_along(e$pa$fa.values), observed = e$pa$fa.values, random = e$pa$fa.sim), ggplot2::aes(k)) + ggplot2::geom_line(ggplot2::aes(y = observed), colour = PAL[1]) + ggplot2::geom_point(ggplot2::aes(y = observed), colour = PAL[1]) +
              ggplot2::geom_line(ggplot2::aes(y = random), colour = PAL[2], linetype = 2) + ggplot2::labs(x = "Factor", y = "Eigenvalue") + theme_epi(), "Scree plot with parallel analysis (red dashed: random data)"), code = code)
  })

register("psy.cfa", "Measure", "Confirmatory factor analysis and SEM", group = "Psychometrics", pkgs = "lavaan",
  desc = "Tests a measurement or structural model written in lavaan syntax, for example: depression =~ item1 + item2 + item3.",
  validated = "lavaan (Rosseel).",
  params = list(p_text("model", "Model (lavaan syntax)", required = TRUE, long = TRUE, help = "factor =~ item1 + item2; outcome ~ factor + age"), p_choice("estimator", "Estimator", c("MLR", "ML", "WLSMV")),
                p_var("group", "Group for measurement invariance (optional)", required = FALSE)),
  fn = function(p, df) {
    code <- sprintf("model <- %s\nfit <- sem(model, data = df, estimator = %s, std.lv = TRUE%s)\nfm <- fitMeasures(fit)\npe <- standardizedSolution(fit)", q(p$model), q(p$estimator), if (has(p$group)) sprintf(", group = %s", q(p$group)) else "")
    if (has(p$group)) code <- paste0(code, sprintf("\nmetric <- sem(model, data = df, estimator = %s, std.lv = TRUE, group = %s, group.equal = \"loadings\")\nscalar <- sem(model, data = df, estimator = %s, std.lv = TRUE, group = %s, group.equal = c(\"loadings\", \"intercepts\"))\ninv <- lavTestLRT(fit, metric, scalar)", q(p$estimator), q(p$group), q(p$estimator), q(p$group)))
    e <- run_code(code, df); fm <- e$fm; g <- function(n) { v <- fm[paste0(n, c(".robust", ".scaled", ""))]; v <- v[!is.na(v)]; if (length(v)) unname(v[1]) else NA }
    pe <- e$pe[e$pe$op %in% c("=~", "~", "~~") & !(e$pe$op == "~~" & e$pe$lhs == e$pe$rhs), ]
    rev <- list(); if (isTRUE(g("cfi") < 0.9) || isTRUE(g("rmsea") > 0.08)) rev[[1]] <- finding("warn", "Model fit", sprintf("CFI %.3f and RMSEA %.3f. Conventional targets are CFI above 0.95 (0.90 acceptable) and RMSEA below 0.06 (0.08 acceptable).", g("cfi"), g("rmsea")))
    res(tbl(data.frame(statistic = c("Observations", "Chi-square", "Degrees of freedom", "p", "CFI", "TLI", "RMSEA", "SRMR"), value = c(fmt_n(lavaan::lavInspect(e$fit, "ntotal")), fmt_n(g("chisq")), fmt_n(g("df")), fmt_p(g("pvalue")), fmt_n(g("cfi")), fmt_n(g("tli")), fmt_n(g("rmsea")), fmt_n(fm[["srmr"]]))), "Model fit"),
        tbl(data.frame(relation = paste(pe$lhs, c(`=~` = "measured by", `~` = "regressed on", `~~` = "covaries with")[pe$op], pe$rhs), group = if (has(p$group)) pe$group else "", `standardised estimate` = pe$est.std, lower = pe$ci.lower, upper = pe$ci.upper, p = pe$pvalue, check.names = FALSE), "Standardised estimates"),
        if (!is.null(e$inv)) { iv <- as.data.frame(e$inv); tbl(data.frame(model = c("Configural", "Metric (equal loadings)", "Scalar (equal loadings and intercepts)"), iv, check.names = FALSE), "Measurement invariance", "A significant worsening of fit at a step argues against that level of invariance.") },
        code = code, review = rev)
  })

register("psy.irt", "Measure", "Item response theory", group = "Psychometrics", pkgs = "mirt",
  desc = "Graded response model (ordered items) or two-parameter logistic model (binary items): item discrimination and difficulty, test information.",
  validated = "mirt (Chalmers).",
  params = list(p_var("items", "Items", kind = "numeric", multiple = TRUE), p_choice("model", "Model", c("graded", "2PL", "Rasch"))),
  fn = function(p, df) {
    code <- sprintf("items <- df[, %s]\nfit <- mirt(items, 1, itemtype = %s, verbose = FALSE)\npar <- coef(fit, IRTpars = TRUE, simplify = TRUE)$items\nm2 <- tryCatch(M2(fit, na.rm = TRUE), error = function(e) NULL)\ntheta <- seq(-4, 4, .1); info <- testinfo(fit, theta)", qv(p$items), q(p$model))
    e <- run_code(code, df)
    res(tbl(data.frame(item = rownames(e$par), round(e$par, 3), check.names = FALSE), "Item parameters", "a: discrimination. b: difficulty (location on the trait) of each threshold."),
        if (!is.null(e$m2)) tbl(data.frame(statistic = c("M2", "df", "p", "RMSEA", "CFI"), value = c(fmt_n(e$m2$M2), fmt_n(e$m2$df), fmt_p(e$m2$p), fmt_n(e$m2$RMSEA), fmt_n(e$m2$CFI %||% NA))), "Model fit"),
        plt(ggplot2::ggplot(data.frame(theta = e$theta, info = e$info), ggplot2::aes(theta, info)) + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::labs(x = "Latent trait (SD units)", y = "Test information") + theme_epi(), "Where on the trait the scale measures precisely"), code = code)
  })

register("pred.model", "Predict", "Clinical prediction model with internal validation", group = "Risk prediction", pkgs = "rms", stochastic = TRUE,
  desc = "Logistic prediction model with bootstrap optimism correction of discrimination and calibration, a calibration curve and shrinkage factor.",
  validated = "rms (Harrell): lrm, validate, calibrate.",
  assumptions = "Predictors were chosen before looking at the outcome. Apparent performance overstates how the model will do in new patients.",
  params = list(p_var("outcome", "Outcome (0/1)", kind = "numeric"), p_var("preds", "Predictors", multiple = TRUE), p_num("B", "Bootstrap repetitions", 200, min = 50, max = 2000)),
  fn = function(p, df) {
    vars <- c(p$outcome, p$preds); cc <- cc_note(df, vars)
    code <- sprintf("d <- df[complete.cases(df[, %s]), ]\nfit <- lrm(%s ~ %s, data = d, x = TRUE, y = TRUE)\nval <- validate(fit, B = %d)\ncal <- calibrate(fit, B = %d)", qv(vars), bt(p$outcome), rhs(p$preds), as.integer(p$B), as.integer(p$B))
    e <- run_code(code, df); v <- unclass(e$val)
    cidx <- function(d) 0.5 + d / 2
    t <- data.frame(measure = c("C statistic (area under the ROC curve)", "Calibration slope", "Calibration intercept", "Brier score", "Nagelkerke R squared"),
                    apparent = c(cidx(v["Dxy", "index.orig"]), 1, 0, v["B", "index.orig"], v["R2", "index.orig"]), optimism = c(v["Dxy", "optimism"] / 2, v["Slope", "optimism"], v["Intercept", "optimism"], v["B", "optimism"], v["R2", "optimism"]),
                    `corrected for optimism` = c(cidx(v["Dxy", "index.corrected"]), v["Slope", "index.corrected"], v["Intercept", "index.corrected"], v["B", "index.corrected"], v["R2", "index.corrected"]), check.names = FALSE)
    co <- stats::coef(e$fit); se <- sqrt(diag(stats::vcov(e$fit)))
    ev <- min(table(e$d[[p$outcome]])); k <- length(co) - 1
    rev <- list(missing_finding(cc)); if (ev / k < 10) rev <- c(list(finding("warn", "Sample size for prediction", sprintf("%d events for %d parameters (%.1f each). Riley et al. recommend formal sample size calculation; below 10 per parameter overfitting is likely.", ev, k, ev / k))), rev)
    if (v["Slope", "index.corrected"] < 0.9) rev <- c(list(finding("warn", "Overfitting", sprintf("The corrected calibration slope is %.2f. Predictions are too extreme; multiply the coefficients by this shrinkage factor or use penalised estimation.", v["Slope", "index.corrected"]))), rev)
    res(txt(cc$note), tbl(t, sprintf("Performance (%d bootstrap repetitions)", as.integer(p$B))), tbl(data.frame(term = names(co), coefficient = co, `odds ratio` = exp(co), lower = exp(co - 1.96 * se), upper = exp(co + 1.96 * se), check.names = FALSE), "Model"),
        plt(plot(e$cal, subtitles = FALSE), "Calibration curve (apparent and bias-corrected)", w = 6, h = 5), code = code, review = rev)
  })

register("pred.forest", "Predict", "Random forest", group = "Machine learning", pkgs = "ranger", stochastic = TRUE,
  desc = "Random forest for a binary or numeric outcome, with out-of-bag performance, permutation importance, and SHAP values that show how each predictor moves the prediction of individual people.",
  formula = "SHAP: prediction for one person = average prediction + sum of the contributions of each predictor",
  assumptions = "Performance comes from rows each tree did not see. Validate in new data before use. Explanations describe the model, not causes.",
  validated = "ranger (Wright and Ziegler).",
  params = list(p_var("outcome", "Outcome"), p_var("preds", "Predictors", multiple = TRUE), p_num("trees", "Trees", 500, min = 50, max = 5000), p_bool("shap", "Explain predictions with SHAP values", TRUE)),
  fn = function(p, df) {
    vars <- c(p$outcome, p$preds); cc <- cc_note(df, vars); y <- df[[p$outcome]]; cls <- length(unique(stats::na.omit(y))) == 2
    code <- sprintf("d <- df[complete.cases(df[, %s]), %s]\n%sfit <- ranger(%s ~ ., data = d, num.trees = %d, importance = \"permutation\"%s)\nimp <- sort(importance(fit), decreasing = TRUE)", qv(vars), qv(vars), if (cls) sprintf("d$%s <- factor(d$%s)\n", bt(p$outcome), bt(p$outcome)) else "", bt(p$outcome), as.integer(p$trees), if (cls) ", probability = TRUE" else "")
    if (isTRUE(p$shap)) code <- paste0(code, sprintf("\nX <- d[, %s, drop = FALSE]\nrows <- sample(nrow(X), min(100, nrow(X))); bg <- sample(nrow(X), min(60, nrow(X)))\npr <- function(m, z) %s\nset.seed(1)\nsh <- kernelshap::kernelshap(fit, X[rows, , drop = FALSE], bg_X = X[bg, , drop = FALSE], pred_fun = pr, verbose = FALSE)",
      qv(p$preds), if (cls) "predict(m, z)$predictions[, 2]" else "predict(m, z)$predictions"))
    e <- run_code(code, df); shap <- NULL
    if (isTRUE(p$shap)) { S <- as.matrix(e$sh$S); colnames(S) <- unlist(p$preds); m <- sort(colMeans(abs(S)), decreasing = TRUE); X <- e$sh$X
      sd <- do.call(rbind, lapply(names(m), function(v) { x <- X[[v]]; r <- if (is.numeric(x)) rank(x, ties.method = "average") else as.integer(factor(x)); data.frame(predictor = v, shap = S[, v], level = if (diff(range(r)) > 0) (r - min(r)) / diff(range(r)) else 0.5) }))
      sd$predictor <- factor(sd$predictor, rev(names(m)))
      shap <- list(tbl(data.frame(predictor = names(m), `average absolute contribution` = unname(m), check.names = FALSE), "SHAP contributions", sprintf("Average size of each predictor's push on the prediction, in %s units, over %d people drawn at random. The average prediction is %s.", if (cls) "probability" else "outcome", nrow(S), fmt_n(as.numeric(e$sh$baseline))), digits = 4),
        plt(ggplot2::ggplot(sd, ggplot2::aes(shap, predictor, colour = level)) + ggplot2::geom_vline(xintercept = 0, colour = "grey60") + ggplot2::geom_point(position = ggplot2::position_jitter(height = 0.18, width = 0, seed = 1), size = 1.6) +
          ggplot2::scale_colour_gradient(low = "#b8d4f5", high = "#0c3f85", breaks = c(0, 1), labels = c("low", "high"), name = "Value of the predictor") + ggplot2::labs(x = if (cls) "Contribution to the predicted probability" else "Contribution to the prediction", y = NULL) + theme_epi(), "How each predictor moves the prediction, one dot per person", h = max(3, 1.4 + 0.45 * length(m)))) }
    perf <- if (cls) { auc <- as.numeric(pROC::roc(e$d[[p$outcome]], e$fit$predictions[, 2], quiet = TRUE)$auc); data.frame(measure = c("Out-of-bag area under the ROC curve", "Out-of-bag Brier score"), value = c(auc, e$fit$prediction.error)) }
            else data.frame(measure = c("Out-of-bag R squared", "Out-of-bag mean squared error"), value = c(e$fit$r.squared, e$fit$prediction.error))
    im <- data.frame(predictor = names(e$imp), importance = unname(e$imp))
    res(txt(cc$note), tbl(perf, "Performance on data not used to grow each tree"), tbl(im, "Permutation importance", digits = 4),
        plt(ggplot2::ggplot(im, ggplot2::aes(stats::reorder(predictor, importance), importance)) + ggplot2::geom_col(fill = PAL[1]) + ggplot2::coord_flip() + ggplot2::labs(x = NULL, y = "Permutation importance") + theme_epi(), "Variable importance"), shap, code = code,
        review = list(missing_finding(cc), finding("info", "Importance is not causation", "A predictor can rank high because it is a consequence or a proxy of the outcome. Importance describes the prediction, not the mechanism.")))
  })

register("gen.hwe", "Genetic", "Hardy-Weinberg equilibrium", group = "Genetic association", pkgs = "HardyWeinberg", data = FALSE,
  desc = "Tests whether genotype counts fit Hardy-Weinberg proportions (chi-square and exact).",
  validated = "HardyWeinberg (Graffelman): HWChisq and HWExact.",
  formula = "Expected: p^2, 2pq, q^2 with p = (2 AA + AB) / 2n",
  params = list(p_num("AA", "Count AA", min = 0), p_num("AB", "Count AB", min = 0), p_num("BB", "Count BB", min = 0)),
  fn = function(p, df) {
    code <- sprintf("x <- c(AA = %s, AB = %s, BB = %s)\nchi <- HWChisq(x, cc = 0, verbose = FALSE)\nex <- HWExact(x, verbose = FALSE)\npA <- (2 * x[[\"AA\"]] + x[[\"AB\"]]) / (2 * sum(x))\nexpected <- sum(x) * c(pA^2, 2 * pA * (1 - pA), (1 - pA)^2)", p$AA, p$AB, p$BB)
    e <- run_code(code)
    res(tbl(data.frame(genotype = c("AA", "AB", "BB"), observed = unname(e$x), expected = e$expected), "Genotype counts", digits = 1),
        tbl(data.frame(statistic = c("Frequency of allele A", "Chi-square", "Chi-square p", "Exact p", "Inbreeding coefficient"), value = c(fmt_n(e$pA), fmt_n(e$chi$chisq), fmt_p(e$chi$pval), fmt_p(e$ex$pval), fmt_n(e$chi$f))), "Test"), code = code,
        review = if (e$ex$pval < 0.001) list(finding("warn", "Departure from equilibrium", "In controls this often points to genotyping error or population stratification.")) else list())
  })

register("gen.mr", "Genetic", "Mendelian randomisation (summary data)", group = "Genetic association", pkgs = "MendelianRandomization",
  desc = "Uses genetic variants as instruments, from per-variant associations with the exposure and the outcome: inverse-variance weighted, MR-Egger, weighted median.",
  validated = "MendelianRandomization (Yavorska and Burgess).",
  assumptions = "Each variant is associated with the exposure, shares no cause with the outcome, and affects the outcome only through the exposure (no horizontal pleiotropy).",
  params = list(p_var("bx", "Variant association with exposure", kind = "numeric"), p_var("bxse", "Its standard error", kind = "numeric"), p_var("by", "Variant association with outcome", kind = "numeric"), p_var("byse", "Its standard error", kind = "numeric")),
  fn = function(p, df) {
    code <- sprintf("inp <- mr_input(bx = df$%s, bxse = df$%s, by = df$%s, byse = df$%s)\nall <- mr_allmethods(inp, method = \"main\")\negger <- mr_egger(inp)", bt(p$bx), bt(p$bxse), bt(p$by), bt(p$byse))
    e <- run_code(code, df); v <- e$all@Values; names(v) <- c("method", "estimate", "SE", "lower", "upper", "p")
    rev <- if (e$egger@Pvalue.Int < 0.05) list(finding("warn", "Directional pleiotropy", sprintf("The MR-Egger intercept differs from zero (p = %s). The inverse-variance weighted estimate is likely biased.", fmt_p(e$egger@Pvalue.Int)))) else list()
    res(tbl(v, "Causal estimates (per unit of exposure, outcome scale)"), tbl(data.frame(statistic = c("Variants", "Heterogeneity (Cochran Q) p", "MR-Egger intercept p", "I squared of exposure associations (%)"), value = c(fmt_n(length(df[[p$bx]])), fmt_p(e$egger@Heter.Stat[2]), fmt_p(e$egger@Pvalue.Int), fmt_n(100 * e$egger@I.sq, 1))), "Diagnostics"),
        plt(ggplot2::ggplot(data.frame(bx = df[[p$bx]], by = df[[p$by]], se = df[[p$byse]]), ggplot2::aes(bx, by)) + ggplot2::geom_hline(yintercept = 0, colour = "grey70") + ggplot2::geom_linerange(ggplot2::aes(ymin = by - 1.96 * se, ymax = by + 1.96 * se), colour = "grey60") + ggplot2::geom_point(colour = PAL[1]) +
              ggplot2::geom_abline(slope = v$estimate[v$method == "IVW"][1], intercept = 0, colour = PAL[2]) + ggplot2::labs(x = "Association with exposure", y = "Association with outcome") + theme_epi(), "Variant associations; the red line is the IVW estimate"), code = code, review = rev)
  })

register("spatial.moran", "Spatial", "Spatial autocorrelation and hot spots (points)", group = "Clustering", pkgs = "spdep",
  desc = "Global Moran's I and local hot-spot statistics for a value measured at locations with coordinates, using nearest-neighbour weights.",
  validated = "spdep (Bivand): moran.test, localmoran, localG.",
  assumptions = "The neighbour definition is a modelling choice; results can change with it. Rates from small populations are unstable and should be smoothed first.",
  params = list(p_var("x", "Longitude or x coordinate", kind = "numeric"), p_var("y", "Latitude or y coordinate", kind = "numeric"), p_var("value", "Value (for example a rate)", kind = "numeric"),
                p_num("k", "Neighbours per location", 5, min = 1, max = 50), p_bool("lonlat", "Coordinates are longitude and latitude", TRUE)),
  fn = function(p, df) {
    vars <- c(p$x, p$y, p$value)
    code <- sprintf("d <- df[complete.cases(df[, %s]), ]\ncoords <- as.matrix(d[, %s])\nnb <- knn2nb(knearneigh(coords, k = %d, longlat = %s))\nlw <- nb2listw(nb, style = \"W\")\nglobal <- moran.test(d$%s, lw)\nlocal <- localmoran(d$%s, lw)\ngi <- as.numeric(localG(d$%s, lw))", qv(vars), qv(c(p$x, p$y)), as.integer(p$k), p$lonlat, bt(p$value), bt(p$value), bt(p$value))
    e <- run_code(code, df); g <- e$global
    d <- data.frame(x = e$coords[, 1], y = e$coords[, 2], value = e$d[[p$value]], gi = e$gi)
    d$cluster <- factor(ifelse(d$gi > 1.96, "hot spot", ifelse(d$gi < -1.96, "cold spot", "not significant")), c("hot spot", "cold spot", "not significant"))
    res(tbl(data.frame(statistic = c("Moran's I", "Expected under no autocorrelation", "Standard deviate", "p (one-sided, clustering)", "Locations", "Hot spots (Getis-Ord Gi* above 1.96)", "Cold spots"),
                       value = c(fmt_n(g$estimate[[1]]), fmt_n(g$estimate[[2]], 4), fmt_n(g$statistic[[1]]), fmt_p(g$p.value), fmt_n(nrow(d)), fmt_n(sum(d$gi > 1.96)), fmt_n(sum(d$gi < -1.96)))), "Global spatial autocorrelation"),
        plt(ggplot2::ggplot(d, ggplot2::aes(x, y, colour = cluster, size = value)) + ggplot2::geom_point(alpha = .8) + ggplot2::scale_colour_manual(values = c(`hot spot` = PAL[2], `cold spot` = PAL[1], `not significant` = "grey70"), drop = FALSE, name = NULL) +
              ggplot2::scale_size(range = c(1, 5), name = p$value) + ggplot2::coord_equal() + ggplot2::labs(x = p$x, y = p$y) + theme_epi(), "Local clusters", w = 7, h = 6), code = code,
        review = list(finding("info", "Multiple testing", "Local statistics test every location; some will be significant by chance. Treat hot spots as places to look, not confirmed clusters.")))
  })
