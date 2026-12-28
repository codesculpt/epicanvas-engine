# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Studio 5: survival and event history. Estimation by survival, flexsurv, cmprsk, coxme, icenReg.

surv_lhs <- function(p, df, d = "d") {
  ev <- df[[p$event]]
  evx <- if (is.numeric(ev) && all(stats::na.omit(ev) %in% 0:1) && !has(p$event_level)) sprintf("%s$%s", d, bt(p$event)) else
    sprintf("as.integer(as.character(%s$%s) == %s)", d, bt(p$event), q(pick_level(ev, p$event_level)))
  if (has(p$start)) sprintf("Surv(%s$%s, %s$%s, %s)", d, bt(p$start), d, bt(p$time), evx) else sprintf("Surv(%s$%s, %s)", d, bt(p$time), evx)
}
surv_params <- list(p_var("time", "Follow-up time (or stop time)", kind = "numeric"), p_var("event", "Event indicator"),
                    p_level("event_level", "Category that counts as the event", of = "event"))
km_plot <- function(fit, title = NULL, fun = "surv", ylab = "Survival probability") {
  s <- summary(fit, censored = TRUE)
  d <- data.frame(time = s$time, est = s$surv, lower = s$lower, upper = s$upper, strata = if (is.null(s$strata)) "all" else sub("^[^=]*=", "", as.character(s$strata)))
  d0 <- data.frame(time = 0, est = 1, lower = 1, upper = 1, strata = unique(d$strata)); d <- rbind(d0, d)
  if (fun == "cumhaz") { d$est <- -log(d$est); l <- -log(d$upper); d$upper <- -log(d$lower); d$lower <- l }
  d <- d[order(d$strata, d$time), ]
  g <- ggplot2::ggplot(d, ggplot2::aes(time, est, colour = strata, fill = strata)) + pammtools_ribbon(d) +
    ggplot2::geom_step(linewidth = .8) + ggplot2::scale_colour_manual(values = PAL) + ggplot2::scale_fill_manual(values = PAL) +
    ggplot2::labs(x = "Time", y = ylab, colour = NULL, fill = NULL) + theme_epi()
  if (fun == "surv") g <- g + ggplot2::ylim(0, 1)
  if (length(unique(d$strata)) == 1) g <- g + ggplot2::guides(colour = "none", fill = "none")
  g
}
# Step-shaped confidence band.
pammtools_ribbon <- function(d) {
  r <- do.call(rbind, lapply(split(d, d$strata), function(x) { n <- nrow(x); if (n < 2) return(NULL)
    data.frame(strata = x$strata[1], time = c(rbind(x$time[-n], x$time[-1])), lower = rep(x$lower[-n], each = 2), upper = rep(x$upper[-n], each = 2)) }))
  ggplot2::geom_ribbon(data = r, ggplot2::aes(x = time, ymin = lower, ymax = upper, fill = strata), alpha = .15, inherit.aes = FALSE)
}

# States which value was counted as the event, so a coding slip is easy to notice.
event_said <- function(p, df) { ev <- df[[p$event]]; lv <- if (is.numeric(ev) && all(stats::na.omit(ev) %in% 0:1) && !has(p$event_level)) "1" else pick_level(ev, p$event_level); k <- sum(as.character(ev) == lv, na.rm = TRUE)
  sprintf("Event: %s = %s (%d %s). Every other value counts as censored.", p$event, lv, k, if (k == 1) "row" else "rows") }
at_risk_table <- function(fit) {
  top <- max(fit$time); tt <- pretty(c(0, top), 5); tt <- tt[tt <= top]; s <- summary(fit, times = tt, extend = TRUE)
  g <- if (is.null(s$strata)) rep("all", length(s$time)) else sub("^[^=]*=", "", as.character(s$strata))
  m <- do.call(rbind, lapply(unique(g), function(k) as.data.frame(as.list(stats::setNames(c(k, fmt_n(s$n.risk[g == k])), c("group", paste("time", fmt_n(tt))))), check.names = FALSE)))
  tbl(m, "Number at risk", "People still under follow-up and event-free at the start of each time.")
}
register("surv.km", "Survival", "Kaplan-Meier and log-rank test", group = "Non-parametric", pkgs = "survival",
  desc = "Survival curves with confidence intervals, median survival, restricted mean survival time, survival at chosen times, and the log-rank test.",
  validated = "survival::survfit and survdiff. Checked against the published NCCTG lung results (median 270 days in men, 426 in women).",
  formula = "S(t) = product over event times up to t of (1 - d_i / n_i)",
  assumptions = "Censoring is unrelated to the risk of the event (non-informative censoring).",
  params = c(surv_params, list(p_var("group", "Compare groups (optional)", kind = "categorical", required = FALSE),
             p_text("times", "Report survival at these times (optional, comma separated)"), p_num("tau", "Restricted mean up to time (optional)", required = FALSE))),
  fn = function(p, df) {
    vars <- c(p$time, p$event, p$group); cc <- cc_note(df, vars)
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nfit <- survfit(%s ~ %s, data = d, conf.type = \"log-log\")%s\nna <- survfit(%s ~ %s, data = d, stype = 2, ctype = 1)",
                    qv(vars), surv_lhs(p, df), if (has(p$group)) bt(p$group) else "1",
                    if (has(p$group)) sprintf("\nlr <- survdiff(%s ~ %s, data = d)", surv_lhs(p, df), bt(p$group)) else "", surv_lhs(p, df), if (has(p$group)) bt(p$group) else "1")
    e <- run_code(code, df)
    tb <- summary(e$fit, rmean = if (has(p$tau)) p$tau else "common")$table
    if (is.null(dim(tb))) tb <- t(as.matrix(tb))
    lab <- if (has(p$group)) sub("^[^=]*=", "", rownames(tb)) else "all"
    t1 <- data.frame(group = lab, n = tb[, "records"], events = tb[, "events"], `median survival` = tb[, "median"], lower = tb[, "0.95LCL"], upper = tb[, "0.95UCL"],
                     `restricted mean` = tb[, grep("rmean$", colnames(tb))[1]], `SE` = tb[, grep("se\\(rmean\\)", colnames(tb))[1]], check.names = FALSE)
    out <- list(txt(paste(event_said(p, df), cc$note)), tbl(t1, "Summary", "Median with log-log 95% confidence interval. Restricted mean is the area under the curve up to the largest common time or the time you set."))
    if (has(p$times)) { tt <- num(strsplit(p$times, ",")[[1]]); s <- summary(e$fit, times = tt, extend = TRUE)
      out[[3]] <- tbl(data.frame(group = if (is.null(s$strata)) "all" else sub("^[^=]*=", "", as.character(s$strata)), time = s$time, `at risk` = s$n.risk, survival = s$surv, lower = s$lower, upper = s$upper, check.names = FALSE), "Survival at the chosen times")
      # Compare every group with the first at the same time: risk difference on its own scale, risk ratio on the log scale (Greenwood errors)
      if (!is.null(s$strata) && !anyNA(s$std.err)) { g <- sub("^[^=]*=", "", as.character(s$strata)); lv <- unique(g); k <- do.call(rbind, lapply(lv[-1], function(x) { i <- g == x; j <- g == lv[1]; r1 <- 1 - s$surv[i]; r0 <- 1 - s$surv[j]; v1 <- s$std.err[i]^2; v0 <- s$std.err[j]^2; rd <- r1 - r0; h <- 1.96 * sqrt(v1 + v0); rr <- r1 / r0; hr <- 1.96 * sqrt(v1 / r1^2 + v0 / r0^2)
          data.frame(comparison = paste(x, "against", lv[1]), time = s$time[i], `risk difference` = rd, lower = rd - h, upper = rd + h, `risk ratio` = ifelse(r0 > 0, rr, NA), `ratio, lower` = ifelse(r0 > 0 & r1 > 0, rr * exp(-hr), NA), `ratio, upper` = ifelse(r0 > 0 & r1 > 0, rr * exp(hr), NA), check.names = FALSE) }))
        out[[length(out) + 1]] <- tbl(k, "Risk by the chosen times, compared", "Risk is one minus survival. Unlike a hazard ratio, these need no proportional hazards.") } }
    if (!is.null(e$lr)) out[[length(out) + 1]] <- tbl(data.frame(test = "Log-rank", `chi-square` = e$lr$chisq, df = length(e$lr$n) - 1, p = stats::pchisq(e$lr$chisq, length(e$lr$n) - 1, lower.tail = FALSE), check.names = FALSE), "Comparison of groups")
    res(out, plt(km_plot(e$fit), "Kaplan-Meier survival"), at_risk_table(e$fit), plt(km_plot(e$na, fun = "cumhaz", ylab = "Cumulative hazard"), "Nelson-Aalen cumulative hazard"), code = code, review = list(missing_finding(cc)))
  })

register("surv.cox", "Survival", "Cox proportional hazards regression", group = "Regression", pkgs = "survival",
  desc = "Hazard ratios with a test and plot of the proportional hazards assumption. Supports delayed entry and time-varying covariates in start-stop format, strata, clustering and shared frailty.",
  validated = "survival::coxph and cox.zph. Checked against the reference lung fit in the survival package.",
  assumptions = "Hazards are proportional over time; censoring is non-informative; numeric predictors act linearly on the log hazard.",
  params = c(surv_params, list(p_var("preds", "Predictors", multiple = TRUE),
             p_var("start", "Entry time (delayed entry or start-stop data, optional)", kind = "numeric", required = FALSE),
             p_var("strata", "Stratify baseline hazard by (optional)", required = FALSE),
             p_var("cluster", "Person identifier for robust errors or recurrent events (optional)", required = FALSE),
             p_var("frailty", "Shared frailty group (optional)", required = FALSE), p_choice("ties", "Ties", c("efron", "breslow", "exact")), mi_param())),
  fn = function(p, df) {
    vars <- unique(c(p$time, p$event, p$preds, p$start, p$strata, p$cluster, p$frailty)); cc <- cc_note(df, vars)
    r <- rhs(p$preds)
    if (has(p$strata)) r <- paste0(r, sprintf(" + strata(%s)", bt(p$strata)))
    if (has(p$frailty)) r <- paste0(r, sprintf(" + frailty(%s)", bt(p$frailty)))
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nfit <- coxph(%s ~ %s, data = d, ties = %s%s)\ns <- summary(fit)\nph <- %s",
                    qv(vars), surv_lhs(p, df), r, q(p$ties), if (has(p$cluster)) sprintf(", cluster = %s", bt(p$cluster)) else "", if (has(p$frailty)) "NULL" else "cox.zph(fit)")
    e <- run_code(code, df); s <- e$s
    ci <- s$conf.int; co <- s$coefficients; keep <- rownames(co) %in% rownames(ci) | TRUE
    nm <- intersect(rownames(ci), rownames(co))
    t1 <- data.frame(term = nm, `hazard ratio` = ci[nm, 1], lower = ci[nm, 3], upper = ci[nm, 4], p = co[nm, ncol(co)], check.names = FALSE)
    fitst <- data.frame(statistic = c("Observations", "Events", "Concordance (C index)", "Likelihood ratio test p", "AIC"),
                        value = c(fmt_n(c(s$n, s$nevent, s$concordance[1])), fmt_p(s$logtest[3]), fmt_n(stats::AIC(e$fit))))
    rev <- list(missing_finding(cc)); out <- list()
    if (!is.null(e$ph)) { z <- as.data.frame(e$ph$table); z <- data.frame(term = rownames(z), z, check.names = FALSE); names(z)[ncol(z)] <- "p"
      out[[1]] <- tbl(z, "Test of proportional hazards (Schoenfeld residuals)", "A small p value is evidence that the hazard ratio changes over time.")
      bad <- z$term[z$p < 0.05 & z$term != "GLOBAL"]
      if (length(bad)) rev[[length(rev) + 1]] <- finding("warn", "Proportional hazards", paste0("The assumption is doubtful for: ", paste(bad, collapse = ", "), ". The hazard ratio is then an average over follow-up. Consider stratifying, a time interaction, or restricted mean survival time."))
      out[[2]] <- plt({ n <- nrow(e$ph$table) - 1; op <- graphics::par(mfrow = c(ceiling(n / 2), min(n, 2)), mar = c(4, 4, 1, 1)); plot(e$ph, col = PAL[1]); graphics::par(op) }, "Scaled Schoenfeld residuals over time", h = 3.2 * ceiling((nrow(e$ph$table) - 1) / 2)) }
    k <- nrow(t1); if (s$nevent / k < 10) rev[[length(rev) + 1]] <- finding("warn", "Events per variable", sprintf("%d events for %d parameters (%.1f per parameter).", s$nevent, k, s$nevent / k))
    # The imputation model holds the event and the cumulative hazard, as White and Royston (2009) recommend for survival outcomes.
    im <- if (has(p$start) || has(p$frailty)) { if (has(p$mi) && p$mi > 0) fail("Multiple imputation here is for one row per person, without entry times or frailty. Set the number of completed datasets to 0.") } else {
      ev <- sub("^Surv\\((.*)\\)$", "\\1", surv_lhs(p, df, "v")); ev <- sub("^[^,]*, ", "", ev)
      mi_pool(p, df, vars, sprintf("d$.ev <- d$.event\n%s", sprintf("fit <- coxph(Surv(%s, .ev) ~ %s, data = d, ties = %s%s)", bt(p$time), r, q(p$ties), if (has(p$cluster)) sprintf(", cluster = %s", bt(p$cluster)) else "")), "coef(fit)", "vcov(fit)", TRUE, "hazard ratio",
        prep = sprintf("v$.event <- %s\nv$.time <- v$%s\nv$.cumhaz <- mice::nelsonaalen(v[complete.cases(v[, c(\".time\", \".event\")]), ], .time, .event)[match(seq_len(nrow(v)), which(complete.cases(v[, c(\".time\", \".event\")])))]\nv$.time <- NULL", ev, bt(p$time)), cluster = p$cluster) }
    if (!is.null(im$code)) code <- paste(code, im$code, sep = "\n\n"); rev <- c(rev, im$review)
    res(txt(paste(event_said(p, df), cc$note)), tbl(t1, "Hazard ratios", paste0("95% confidence intervals", if (has(p$cluster)) " from robust standard errors." else ".")), im$blocks, tbl(fitst, "Model fit"), out,
        plt(coef_plot(list(model = stats::setNames(t1, c("term", "est", "lower", "upper", "p"))), TRUE, "hazard ratio"), "Hazard ratios"), code = code, review = rev)
  })

register("surv.parametric", "Survival", "Parametric and flexible parametric survival models", group = "Regression", pkgs = "flexsurv",
  desc = "Accelerated failure time and proportional hazards models with a chosen distribution, or a Royston-Parmar spline model.",
  validated = "flexsurv::flexsurvreg and flexsurvspline.",
  params = c(surv_params, list(p_var("preds", "Predictors", multiple = TRUE, required = FALSE),
             p_choice("dist", "Distribution", c("weibull", "exponential", "lognormal", "llogis", "gompertz", "gengamma", "spline (Royston-Parmar)")), p_num("knots", "Internal knots (spline only)", 2, min = 0, max = 6))),
  fn = function(p, df) {
    vars <- c(p$time, p$event, p$preds); cc <- cc_note(df, vars)
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nfit <- %s\nkm <- survfit(%s ~ 1, data = d)", qv(vars),
                    if (grepl("spline", p$dist)) sprintf("flexsurvspline(%s ~ %s, data = d, k = %d, scale = \"hazard\")", surv_lhs(p, df), rhs(p$preds), as.integer(p$knots))
                    else sprintf("flexsurvreg(%s ~ %s, data = d, dist = %s)", surv_lhs(p, df), rhs(p$preds), q(p$dist)), surv_lhs(p, df))
    e <- run_code(code, df); r <- as.data.frame(e$fit$res)
    t1 <- data.frame(parameter = rownames(r), estimate = r$est, lower = r$`L95%`, upper = r$`U95%`, SE = r$se)
    cv <- e$fit$covpars; out <- list()
    if (length(cv)) { rt <- e$fit$res.t[cv, , drop = FALSE]
      lab <- if (p$dist %in% c("weibull", "lognormal", "llogis", "gengamma", "exponential") && p$dist != "exponential") "time ratio" else "hazard ratio"
      if (p$dist == "exponential") lab <- "hazard ratio"
      out[[1]] <- tbl(data.frame(term = rownames(rt), est = exp(rt[, "est"]), lower = exp(rt[, "L95%"]), upper = exp(rt[, "U95%"])) |> stats::setNames(c("term", lab, "lower", "upper")), "Covariate effects",
                      if (lab == "time ratio") "Accelerated failure time scale: a ratio above 1 means longer survival." else NULL) }
    sm <- summary(e$fit, type = "survival", newdata = if (length(cv)) NULL else NULL, ci = FALSE, tidy = TRUE)
    # With categorical covariates there is one curve for each combination of their values, so each needs its own line.
    by <- setdiff(names(sm), c("time", "est", "lcl", "ucl")); by <- by[vapply(sm[by], function(x) length(unique(x)) > 1, NA)]
    sm$curve <- if (length(by)) interaction(lapply(by, function(k) paste0(k, ": ", sm[[k]])), sep = ", ", drop = TRUE, lex.order = TRUE) else factor("fitted"); many <- nlevels(sm$curve); named <- many > 1 && many <= 6
    kd <- data.frame(time = e$km$time, surv = e$km$surv)
    res(txt(cc$note), out, tbl(t1, "Distribution parameters (natural scale)"),
        tbl(data.frame(statistic = c("Observations", "Events", "Log likelihood", "AIC"), value = c(e$fit$N, e$fit$events, e$fit$loglik, e$fit$AIC)), "Model fit", "Compare AIC across distributions; lower is better."),
        plt(ggplot2::ggplot() + ggplot2::geom_step(data = kd, ggplot2::aes(time, surv), colour = "grey40") + (if (named) ggplot2::geom_line(data = sm, ggplot2::aes(time, est, colour = curve), linewidth = 1) else ggplot2::geom_line(data = sm, ggplot2::aes(time, est, group = curve), colour = PAL[2], linewidth = if (many > 1) .4 else 1)) +
              (if (named) ggplot2::scale_colour_manual(values = PAL, name = NULL)) +
              ggplot2::ylim(0, 1) + ggplot2::labs(x = "Time", y = "Survival probability") + theme_epi(), if (many > 1) "Fitted survival for each group (colour) over Kaplan-Meier for everyone (grey)" else "Fitted survival (colour) over Kaplan-Meier (grey), covariates at their means"), code = code, review = list(missing_finding(cc)))
  })

register("surv.competing", "Survival", "Competing risks", group = "Competing and multiple events", pkgs = c("survival", "cmprsk"),
  desc = "Cumulative incidence of each event type allowing for competing events, Gray's test, and Fine-Gray regression for the event of interest.",
  validated = "cmprsk::cuminc and crr (Gray; Fine and Gray).",
  assumptions = "One minus Kaplan-Meier overstates incidence when competing events exist. Fine-Gray gives subdistribution hazard ratios, which describe incidence, not aetiology.",
  params = list(p_var("time", "Follow-up time", kind = "numeric"), p_var("status", "Status (censored, event of interest, competing events)"),
                p_level("censor", "Category meaning censored", of = "status", required = TRUE), p_level("interest", "Event of interest", of = "status", required = TRUE),
                p_var("group", "Compare groups (optional)", kind = "categorical", required = FALSE), p_var("preds", "Predictors for Fine-Gray regression (optional)", multiple = TRUE, required = FALSE)),
  fn = function(p, df) {
    vars <- c(p$time, p$status, p$group, p$preds); cc <- cc_note(df, vars)
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nstatus <- as.character(d$%s)\nci <- cuminc(d$%s, status, %scencode = %s)", qv(vars), bt(p$status), bt(p$time), if (has(p$group)) sprintf("group = d$%s, ", bt(p$group)) else "", q(p$censor))
    if (has(p$preds)) code <- paste0(code, sprintf("\nX <- model.matrix(~ %s, d)[, -1, drop = FALSE]\nfg <- crr(d$%s, status, X, failcode = %s, cencode = %s)\nfgs <- summary(fg)", rhs(p$preds), bt(p$time), q(p$interest), q(p$censor)))
    e <- run_code(code, df)
    cur <- e$ci[names(e$ci) != "Tests"]
    d <- do.call(rbind, lapply(names(cur), function(n) data.frame(curve = n, time = cur[[n]]$time, est = cur[[n]]$est)))
    out <- list(txt(cc$note))
    if (!is.null(e$ci$Tests)) { tt <- as.data.frame(e$ci$Tests); out[[2]] <- tbl(data.frame(event = rownames(tt), statistic = tt$stat, df = tt$df, p = tt$pv), "Gray's test for equality of cumulative incidence across groups") }
    tp <- stats::quantile(d$time, c(.25, .5, .75, 1)); tp <- unique(signif(tp, 3))
    pts <- cmprsk::timepoints(cur, tp)$est
    out[[length(out) + 1]] <- tbl(data.frame(curve = rownames(pts), pts, check.names = FALSE), "Cumulative incidence at selected times")
    if (!is.null(e$fgs)) { ci <- e$fgs$conf.int; co <- e$fgs$coef
      out[[length(out) + 1]] <- tbl(data.frame(term = rownames(ci), `subdistribution hazard ratio` = ci[, 1], lower = ci[, 3], upper = ci[, 4], p = co[, 5], check.names = FALSE), sprintf("Fine-Gray regression for %s", p$interest)) }
    res(out, plt(ggplot2::ggplot(d, ggplot2::aes(time, est, colour = curve)) + ggplot2::geom_step(linewidth = .8) + ggplot2::scale_colour_manual(values = PAL) + ggplot2::labs(x = "Time", y = "Cumulative incidence", colour = NULL) + theme_epi(), "Cumulative incidence functions"),
        code = code, review = list(missing_finding(cc)))
  })

register("surv.interval", "Survival", "Interval-censored survival", group = "Regression", pkgs = "icenReg",
  desc = "For events known only to lie between two visits. Semi-parametric proportional hazards model.",
  validated = "icenReg::ic_sp with bootstrap standard errors.", stochastic = TRUE,
  params = list(p_var("left", "Last time known event-free", kind = "numeric"), p_var("right", "First time known to have had the event (missing or Inf if never seen)", kind = "numeric"),
                p_var("preds", "Predictors", multiple = TRUE)),
  fn = function(p, df) {
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nd$.r <- ifelse(is.na(d$%s), Inf, d$%s)\nfit <- ic_sp(cbind(%s, .r) ~ %s, data = d, model = \"ph\", bs_samples = 200)\ns <- summary(fit)", qv(c(p$left, p$preds)), bt(p$right), bt(p$right), bt(p$left), rhs(p$preds))
    e <- run_code(code, df); m <- e$s$summaryParameters
    res(tbl(data.frame(term = rownames(m), `hazard ratio` = m[, 2], lower = exp(m[, 1] - 1.96 * m[, 3]), upper = exp(m[, 1] + 1.96 * m[, 3]), p = m[, 5], check.names = FALSE), "Hazard ratios", "Bootstrap standard errors (200 samples)."), code = code)
  })

register("surv.rmst", "Survival", "Restricted mean survival time difference", group = "Non-parametric", pkgs = "survival",
  desc = "Compares two groups by the average event-free time up to a chosen horizon. Valid without proportional hazards.",
  validated = "survival::survfit restricted mean with its standard error; difference by the normal approximation.",
  params = c(surv_params, list(p_var("group", "Two groups", kind = "categorical"), p_num("tau", "Time horizon"))),
  fn = function(p, df) {
    vars <- c(p$time, p$event, p$group)
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nfit <- survfit(%s ~ %s, data = d)\ntab <- summary(fit, rmean = %s)$table\ndiff <- tab[2, \"rmean\"] - tab[1, \"rmean\"]\nse <- sqrt(sum(tab[, \"se(rmean)\"]^2))", qv(vars), surv_lhs(p, df), bt(p$group), p$tau)
    e <- run_code(code, df); if (nrow(e$tab) != 2) fail("This method compares exactly two groups.")
    lab <- sub("^[^=]*=", "", rownames(e$tab))
    res(tbl(data.frame(group = lab, `restricted mean` = e$tab[, "rmean"], SE = e$tab[, "se(rmean)"], check.names = FALSE), sprintf("Mean event-free time up to %s", p$tau)),
        tbl(data.frame(contrast = paste(lab[2], "minus", lab[1]), difference = e$diff, lower = e$diff - 1.96 * e$se, upper = e$diff + 1.96 * e$se, p = 2 * stats::pnorm(-abs(e$diff / e$se))), "Difference"), code = code)
  })
