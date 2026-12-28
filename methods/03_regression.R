# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Studio 4: regression. Fitting is done by stats, MASS, sandwich, lme4, geepack, mgcv and others.

REG_TYPES <- c("linear", "logistic (odds ratios)", "modified Poisson (risk ratios)", "log-binomial (risk ratios)",
               "Poisson (rate ratios)", "negative binomial (rate ratios)", "probit")
reg_info <- function(type) switch(type,
  "linear" = list(binary = FALSE, exp = FALSE, est = "coefficient", fit = "lm(%s, data = d)"),
  "logistic (odds ratios)" = list(binary = TRUE, exp = TRUE, est = "odds ratio", fit = "glm(%s, family = binomial, data = d)"),
  "modified Poisson (risk ratios)" = list(binary = TRUE, exp = TRUE, est = "risk ratio", fit = "glm(%s, family = poisson, data = d)", robust = TRUE),
  "log-binomial (risk ratios)" = list(binary = TRUE, exp = TRUE, est = "risk ratio", fit = "glm(%1$s, family = binomial(link = \"log\"), data = d, start = c(log(mean(model.response(model.frame(%1$s, d)))), rep(0, ncol(model.matrix(%1$s, d)) - 1)))"),
  "Poisson (rate ratios)" = list(binary = FALSE, exp = TRUE, est = "rate ratio", fit = "glm(%s, family = poisson, data = d)", count = TRUE),
  "negative binomial (rate ratios)" = list(binary = FALSE, exp = TRUE, est = "rate ratio", fit = "MASS::glm.nb(%s, data = d)", count = TRUE),
  "probit" = list(binary = TRUE, exp = FALSE, est = "probit coefficient", fit = "glm(%s, family = binomial(link = \"probit\"), data = d)"))

# Builds the code that prepares `d` (complete cases, coded outcome) and the model formula.
reg_setup <- function(p, df, vars, info) {
  yname <- p$outcome
  pre <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), , drop = FALSE])", qv(vars))
  ev <- NULL
  if (info$binary) {
    y <- df[[p$outcome]]
    if (!(is.numeric(y) && all(stats::na.omit(y) %in% 0:1)) || has(p$event)) {
      ev <- pick_level(y, p$event); yname <- paste0(make.names(p$outcome), "_event"); while (yname %in% names(df)) yname <- paste0(yname, "_")
      pre <- paste0(pre, sprintf("\nd$%s <- as.integer(as.character(d$%s) == %s)", yname, bt(p$outcome), q(ev)))
    }
  }
  list(pre = pre, y = yname, event = ev)
}
reg_rhs <- function(p, preds) {
  r <- rhs(preds)
  if (has(p$interactions)) r <- paste(r, "+", gsub(",", " + ", p$interactions))
  if (has(p$offset)) r <- paste0(r, sprintf(" + offset(log(%s))", bt(p$offset)))
  r
}
coef_tab <- function(fit, V, exp, name, df_resid = NULL) {
  b <- stats::coef(fit); se <- sqrt(diag(V))[names(b)]
  z <- b / se
  crit <- if (!is.null(df_resid)) stats::qt(.975, df_resid) else stats::qnorm(.975)
  pv <- if (!is.null(df_resid)) 2 * stats::pt(-abs(z), df_resid) else 2 * stats::pnorm(-abs(z))
  tr <- if (exp) base::exp else identity
  out <- data.frame(term = names(b), est = tr(b), lower = tr(b - crit * se), upper = tr(b + crit * se), se = se, p = pv, check.names = FALSE)
  names(out)[2] <- name; names(out)[5] <- "SE (model scale)"
  out[!is.na(b), ]
}
coef_plot <- function(tabs, exp, name) {
  d <- do.call(rbind, lapply(names(tabs), function(m) { t <- tabs[[m]]; data.frame(model = m, term = t$term, est = t[[2]], lower = t$lower, upper = t$upper) }))
  d <- d[d$term != "(Intercept)" & is.finite(d$est), ]; if (!is.null(.E$labels_for)) d$term <- term_labels(d$term, .E$labels_for)$terms
  d$term <- factor(d$term, rev(unique(d$term))); d$model <- factor(d$model, names(tabs))
  g <- ggplot2::ggplot(d, ggplot2::aes(term, est, colour = model)) + ggplot2::geom_hline(yintercept = if (exp) 1 else 0, linetype = 2, colour = "grey50") +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = lower, ymax = upper), position = ggplot2::position_dodge(width = .6), size = .35) +
    ggplot2::coord_flip() + ggplot2::scale_colour_manual(values = PAL) + ggplot2::labs(x = NULL, y = paste0(toupper(substring(name, 1, 1)), substring(name, 2), " (95% CI)"), colour = NULL) + theme_epi()
  if (exp) g <- g + ggplot2::scale_y_log10()
  if (length(tabs) == 1) g <- g + ggplot2::guides(colour = "none")
  g
}
# 1 - deviance / null deviance equals McFadden's measure for a 0/1 outcome only.
pseudo_r2 <- function(type) if (isTRUE(reg_info(type)$count)) "Share of deviance explained" else "McFadden pseudo R squared"
fit_stats <- function(fit, type) {
  # Modified Poisson borrows the Poisson likelihood for a yes/no outcome, so nothing based on that likelihood means anything.
  if (grepl("^modified", type)) return(data.frame(statistic = "Observations", value = stats::nobs(fit)))
  s <- data.frame(statistic = c("Observations", "Log likelihood", "AIC", "BIC"),
                  value = c(stats::nobs(fit), as.numeric(stats::logLik(fit)), stats::AIC(fit), stats::BIC(fit)))
  if (type == "linear") { sm <- summary(fit); s <- rbind(s, data.frame(statistic = c("R squared", "Adjusted R squared", "Residual SD"), value = c(sm$r.squared, sm$adj.r.squared, sm$sigma))) }
  else s <- rbind(s, data.frame(statistic = c("Residual deviance", pseudo_r2(type)), value = c(stats::deviance(fit), 1 - fit$deviance / fit$null.deviance)))
  s
}
# Variables named in the typed interactions. They are part of the model, so their gaps cost rows too.
typed_vars <- function(p, df) {
  if (!has(p$interactions)) return(NULL)
  v <- tryCatch(all.vars(stats::as.formula(paste("~", gsub(",", "+", p$interactions)))), error = function(e) fail("The interactions could not be read. Write them as variable:variable, for example age:smoke, with commas between them. A name that holds spaces goes between backticks."))
  no <- setdiff(v, names(df)); if (length(no)) fail("The interactions name ", paste(no, collapse = ", "), ", which is not a variable in this dataset.")
  v
}
# With few clusters, robust standard errors rest on few independent units.
few_clusters <- function(n, instead = "a small-sample correction such as the wild cluster bootstrap, or a mixed model") if (n < 40) finding("warn", "Few clusters", sprintf("Only %d clusters. Sandwich standard errors tend to be too small with fewer than about 40; consider %s.", n, instead))
logbin_failed <- function(why, code) res(txt(paste0("The log-binomial model could not be fitted (", why, "). This is a known weakness of the model: fitted risks can exceed 1. Use modified Poisson regression, which estimates the same risk ratio.")), code = code,
  review = list(finding("issue", "Convergence", "The log-binomial model failed. No estimates are shown.")))
# Rule based methods review for a fitted regression.
reg_review <- function(fit, info, type, d, y, preds, warns) {
  rev <- list(); add <- function(...) rev[[length(rev) + 1]] <<- finding(...)
  if (!is.null(fit$converged) && !fit$converged) add("issue", "Convergence", "The fitting algorithm did not converge. The estimates are not reliable.")
  if (any(grepl("fitted probabilities numerically 0 or 1", warns))) add("issue", "Separation",
    "Some combination of predictors predicts the outcome perfectly. Odds ratios and their intervals are unstable; consider Firth's penalised logistic regression.")
  if (any(is.na(stats::coef(fit)))) add("issue", "Collinear predictors", paste("These terms could not be estimated because they are determined by others:", paste(names(stats::coef(fit))[is.na(stats::coef(fit))], collapse = ", ")))
  k <- length(stats::coef(fit)) - 1
  if (info$binary) {
    ev <- min(sum(d[[y]] == 1), sum(d[[y]] == 0))
    if (k > 0 && ev / k < 10) add("warn", "Events per variable", sprintf("%d events (or non-events) for %d parameters: %.1f per parameter. Below about 10, estimates can be biased and intervals too narrow.", ev, k, ev / k))
    if (grepl("logistic", type) && mean(d[[y]]) > 0.1) add("info", "Odds ratios and common outcomes",
      sprintf("The outcome occurs in %.0f%% of rows. Odds ratios then overstate risk ratios; use modified Poisson regression if a risk ratio is the target.", 100 * mean(d[[y]])))
  }
  if (isTRUE(info$count) && grepl("^Poisson", type)) {
    disp <- sum(stats::residuals(fit, "pearson")^2) / fit$df.residual
    if (disp > 1.5) add("warn", "Overdispersion", sprintf("Pearson dispersion is %.2f (1 is expected). Standard errors are too small; use negative binomial regression or robust standard errors.", disp))
  }
  if (length(preds) >= 2 && !any(grepl(":", attr(stats::terms(fit), "term.labels"), fixed = TRUE))) {
    v <- tryCatch(car::vif(fit), error = function(e) NULL)
    if (!is.null(v)) { g <- if (is.matrix(v)) v[, 3]^2 else v
      if (any(g > 5)) add(if (any(g > 10)) "warn" else "info", "Multicollinearity", paste0("High variance inflation: ", paste(sprintf("%s (%.1f)", names(g)[g > 5], g[g > 5]), collapse = ", "), ". Estimates for these predictors are imprecise and sensitive to small changes.")) }
  }
  if (type == "linear" && length(unique(stats::na.omit(d[[y]]))) == 2) add("warn", "Linear model on a yes/no outcome", "The outcome has two values. A linear model then estimates a risk difference and can predict risks below 0 or above 1; its usual standard errors are wrong, so use robust standard errors. For odds ratios choose logistic regression; for risk ratios choose modified Poisson.")
  if (type == "linear") {
    bp <- tryCatch(lmtest::bptest(fit), error = function(e) NULL)
    if (!is.null(bp) && bp$p.value < 0.05) add("warn", "Heteroscedasticity", sprintf("Breusch-Pagan test p = %s: residual spread changes with the predictors. Use robust standard errors.", fmt_p(bp$p.value)))
    cd <- stats::cooks.distance(fit)
    if (any(cd > 4 / length(cd), na.rm = TRUE)) add("info", "Influential observations", sprintf("%d %s Cook's distance above 4/n; the largest is %.3f. Check whether the conclusions hold without them.", sum(cd > 4 / length(cd), na.rm = TRUE), if (sum(cd > 4 / length(cd), na.rm = TRUE) == 1) "observation has" else "observations have", max(cd, na.rm = TRUE)))
  }
  rev
}
diag_plots <- function(fit, type) {
  if (type == "linear") plt({ op <- graphics::par(mfrow = c(1, 2), mar = c(4, 4, 2, 1)); plot(fit, which = 1:2, sub.caption = "", caption = c("Residuals against fitted", "Normal Q-Q")); graphics::par(op) }, "Residual diagnostics", w = 8, h = 4)
  # For modified Poisson the outcome is still 0 or 1, so it is simulated from the fitted risks and not as a Poisson count.
  else if (grepl("^modified", type)) plt({ mu <- unname(stats::fitted(fit)); plot(DHARMa::createDHARMa(matrix(stats::rbinom(250 * length(mu), 1, pmin(mu, 1)), length(mu)), unname(fit$y), mu, integerResponse = TRUE)) }, "Simulated residual diagnostics (DHARMa)", w = 8, h = 4.4)
  else plt(plot(DHARMa::simulateResiduals(fit, n = 250, plot = FALSE)), "Simulated residual diagnostics (DHARMa)", w = 8, h = 4.4)
}

register("reg.glm", "Regress", "Regression (generalised linear models)", group = "Core models", pkgs = c("sandwich", "MASS"), stochastic = TRUE,
  desc = "Linear, logistic, modified Poisson, log-binomial, Poisson, negative binomial and probit regression with diagnostics and a methods review.",
  validated = "stats::glm, MASS::glm.nb, sandwich. Logistic checked against Hosmer and Lemeshow's low birth weight model; modified Poisson against Zou (2004).",
  assumptions = "Independent observations unless a cluster is given; correct functional form for numeric predictors; no unmeasured confounding for a causal reading.",
  params = list(p_choice("type", "Model", REG_TYPES), p_var("outcome", "Outcome"),
                p_level("event", "Event category (binary outcomes)", of = "outcome"),
                p_var("preds", "Predictors", multiple = TRUE),
                p_text("interactions", "Interactions (optional, for example age:smoke)"),
                only_if(p_var("offset", "Person-time offset (rate models)", kind = "numeric", required = FALSE), "type", grep("Poisson|negative", REG_TYPES, value = TRUE)),
                p_var("cluster", "Cluster for robust standard errors (optional)", required = FALSE),
                p_bool("robust", "Robust (sandwich) standard errors", FALSE),
                p_bool("force", "Show estimates even if the model did not converge", FALSE), mi_param()),
  fn = function(p, df) {
    info <- reg_info(p$type); if (!grepl("Poisson|negative", p$type)) p$offset <- NULL
    if (has(p$offset) && any(num(df[[p$offset]]) <= 0, na.rm = TRUE)) fail("Person-time in ", p$offset, " must be above 0 in every row.")
    vars <- unique(c(p$outcome, p$preds, typed_vars(p, df), p$offset, p$cluster))
    if (has(p$interactions) && has(p$mi) && p$mi > 0) fail("Multiple imputation is not available together with an interaction. The values would be filled in as if the interaction did not exist, and its estimate would be pulled towards no effect. Set the number of completed datasets to 0, or remove the interaction.")
    su <- reg_setup(p, df, vars, info)
    f <- sprintf("%s ~ %s", bt(su$y), reg_rhs(p, p$preds))
    robust <- isTRUE(info$robust) || p$robust || has(p$cluster)
    vc <- if (has(p$cluster)) sprintf("sandwich::vcovCL(fit, cluster = d$%s)", bt(p$cluster)) else if (robust) sprintf("sandwich::vcovHC(fit, type = \"%s\")", if (p$type == "linear") "HC3" else "HC0") else "vcov(fit)"
    dof <- if (has(p$cluster)) sprintf("length(unique(d$%s)) - 1", bt(p$cluster)) else if (p$type == "linear" && robust) "fit$df.residual"
    code <- paste0(su$pre, "\nfit <- ", sprintf(info$fit, f), "\nV <- ", vc, if (length(dof)) paste0("\ndof <- ", dof, "   # degrees of freedom of the t distribution for limits and p values"), "\nsummary(fit)")
    e <- tryCatch(run_code(code, df), error = function(err) err)
    if (inherits(e, "error")) {
      if (grepl("log-binomial", p$type)) return(logbin_failed(conditionMessage(e), code))
      stop(e)
    }
    fit <- e$fit
    cc <- cc_note(df, vars); groups <- if (has(p$cluster)) length(unique(e$d[[p$cluster]]))
    rev <- c(reg_review(fit, info, p$type, e$d, su$y, p$preds, e$.warnings), list(if (has(p$cluster)) few_clusters(groups), missing_finding(cc)))
    if (!is.null(fit$converged) && !fit$converged && !p$force)
      return(res(txt("The model did not converge, so the estimates are withheld. For a log-binomial model, switch to modified Poisson regression, which targets the same risk ratio. Tick 'Show estimates even if the model did not converge' to see them anyway."), code = code, review = rev))
    ct <- coef_tab(fit, e$V, info$exp, info$est, e$dof %||% if (p$type == "linear") fit$df.residual)
    extra <- list()
    if (info$binary && p$type != "modified Poisson (risk ratios)") {
      roc <- pROC::roc(e$d[[su$y]], stats::fitted(fit), quiet = TRUE)
      extra[[1]] <- tbl(data.frame(statistic = c("Area under the ROC curve", "Brier score"), value = c(as.numeric(roc$auc), mean((stats::fitted(fit) - e$d[[su$y]])^2))), "Discrimination and calibration in the fitting data", "Apparent performance; it is optimistic for prediction in new data.")
    }
    v <- if (length(p$preds) >= 2 && !any(grepl(":", attr(stats::terms(fit), "term.labels"), fixed = TRUE))) tryCatch(car::vif(fit), error = function(e) NULL)
    if (!is.null(v)) extra[[length(extra) + 1]] <- tbl(if (is.matrix(v)) data.frame(term = rownames(v), GVIF = v[, 1], df = v[, 2], `GVIF^(1/(2df))` = v[, 3], check.names = FALSE) else data.frame(term = names(v), VIF = v), "Variance inflation factors")
    mi <- mi_pool(p, df, vars, paste0(sub("^[^\n]*\n?", "", su$pre), "\nfit <- ", sprintf(info$fit, f), "\nV <- ", vc), "coef(fit)", "V", info$exp, info$est, cluster = p$cluster, dfcom = if (has(p$cluster)) sprintf("length(unique(d$%s)) - 1", bt(p$cluster)))
    if (!is.null(mi)) { code <- paste(c(code, mi$code), collapse = "\n\n"); mi_rev <- mi$review } else mi_rev <- NULL
    note <- sprintf("%s %s 95%% confidence intervals%s.", cc$note, if (p$type == "linear" || has(p$cluster)) "t based" else "Wald",
                    if (has(p$cluster)) sprintf(" from cluster robust standard errors (%s), with %d degrees of freedom, one fewer than the clusters", p$cluster, groups - 1L) else if (robust) paste0(" from robust (sandwich) standard errors", if (p$type == "linear") ", HC3" else "") else "")
    res(if (!is.null(su$event)) txt(sprintf("Event: %s = %s.", p$outcome, su$event)),
        tbl(ct, "Estimates", note), mi$blocks, tbl(fit_stats(fit, p$type), "Model fit", if (grepl("^modified", p$type)) "Log likelihood, AIC and the like are left out: this model borrows the Poisson likelihood for a yes/no outcome, so they have no meaning here."), extra,
        plt(coef_plot(list(model = ct), info$exp, info$est), "Estimates"), diag_plots(fit, p$type), code = code, review = c(rev, mi_rev))
  })

register("reg.sequential", "Regress", "Sequential model builder", group = "Core models", pkgs = c("sandwich", "MASS"),
  desc = "Fits a series of nested models, adding blocks of variables, and compares estimates, fit and analytic samples side by side.",
  validated = "Each model is fitted by the same routines as the regression method; likelihood ratio tests by stats::anova.",
  params = list(p_choice("type", "Model", REG_TYPES), p_var("outcome", "Outcome"), p_level("event", "Event category (binary outcomes)", of = "outcome"),
                p_var("base", "In every model (exposure first)", multiple = TRUE),
                p_var("b2", "Added in Model 2", multiple = TRUE, required = FALSE), p_var("b3", "Added in Model 3", multiple = TRUE, required = FALSE),
                p_var("b4", "Added in Model 4", multiple = TRUE, required = FALSE), p_var("b5", "Added in Model 5", multiple = TRUE, required = FALSE),
                p_bool("same", "Fit every model on the same rows (complete on all variables)", TRUE)),
  fn = function(p, df) {
    info <- reg_info(p$type)
    blocks <- Filter(has, list(p$base, p$b2, p$b3, p$b4, p$b5)); sets <- Reduce(function(a, b) unique(c(a, b)), blocks, accumulate = TRUE)
    allv <- unique(c(p$outcome, unlist(sets)))
    su <- reg_setup(p, df, if (p$same) allv else p$outcome, info)
    code <- su$pre; robust <- isTRUE(info$robust)
    for (i in seq_along(sets)) code <- paste0(code, sprintf("\nm%d <- %s", i, sprintf(info$fit, sprintf("%s ~ %s", bt(su$y), rhs(sets[[i]])))))
    code <- paste0(code, sprintf("\nmodels <- list(%s)", paste0("m", seq_along(sets), collapse = ", ")))
    if (p$same && !robust && length(sets) > 1) code <- paste0(code, sprintf("\nlr <- anova(%s, test = %s)", paste0("m", seq_along(sets), collapse = ", "), if (p$type == "linear") "\"F\"" else "\"Chisq\""))
    e <- if (grepl("log-binomial", p$type)) tryCatch(run_code(code, df), error = function(err) err) else run_code(code, df); if (inherits(e, "error")) return(logbin_failed(conditionMessage(e), code))
    lost <- which(vapply(e$models, function(m) isFALSE(m$converged), TRUE))
    if (length(lost)) return(res(txt(sprintf("%s did not converge, so the estimates are withheld.%s", paste("Model", lost, collapse = " and "), if (grepl("log-binomial", p$type)) " Switch to modified Poisson regression, which targets the same risk ratio." else " Use fewer variables, or join small categories.")), code = code,
      review = list(finding("issue", "Convergence", "The fitting algorithm did not converge. No estimates are shown."))))
    tabs <- lapply(e$models, function(m) coef_tab(m, if (robust) sandwich::vcovHC(m, type = "HC0") else stats::vcov(m), info$exp, info$est, if (p$type == "linear") m$df.residual))
    names(tabs) <- paste("Model", seq_along(tabs))
    terms <- unique(unlist(lapply(tabs, function(t) t$term)))
    wide <- data.frame(term = terms)
    for (m in names(tabs)) { t <- tabs[[m]]; i <- match(terms, t$term)
      wide[[m]] <- ifelse(is.na(i), "", sprintf("%s (%s, %s)", fmt_n(t[[2]][i], 2), fmt_n(t$lower[i], 2), fmt_n(t$upper[i], 2))) }
    n <- vapply(e$models, stats::nobs, 1)
    fs <- data.frame(statistic = c("Observations", "AIC", "BIC", if (p$type == "linear") "Adjusted R squared" else pseudo_r2(p$type)))
    for (i in seq_along(tabs)) { m <- e$models[[i]]
      fs[[names(tabs)[i]]] <- c(fmt_n(n[i]), fmt_n(stats::AIC(m), 1), fmt_n(stats::BIC(m), 1), fmt_n(if (p$type == "linear") summary(m)$adj.r.squared else 1 - m$deviance / m$null.deviance, 3)) }
    if (robust) fs <- fs[1, , drop = FALSE]   # modified Poisson has no likelihood of its own
    expo <- tabs[[1]]$term[2]; expo_name <- term_labels(expo, e$d)$terms; first <- e$d[[unlist(p$base)[1]]]; more <- !is.numeric(first) && length(unique(first)) > 2
    tr <- data.frame(model = names(tabs), estimate = vapply(tabs, function(t) t[[2]][match(expo, t$term)], 1))
    b1 <- if (info$exp) log(tr$estimate[1]) else tr$estimate[1]
    tr$`change from Model 1 (%)` <- 100 * ((if (info$exp) log(tr$estimate) else tr$estimate) - b1) / b1
    rev <- list()
    if (length(unique(n)) > 1) rev[[1]] <- finding("issue", "Analytic sample changed", sprintf("The models use different rows (%s). Differences between models mix the effect of the added variables with the effect of losing rows. Fit all models on the same rows.", paste(n, collapse = ", ")))
    dropped <- nrow(df) - max(n)
    if (dropped > 0) rev[[length(rev) + 1]] <- finding(if (dropped / nrow(df) > .1) "warn" else "info", "Missing data", sprintf("%d of %d rows are excluded because of missing values.", dropped, nrow(df)))
    if (length(sets) > 1) rev[[length(rev) + 1]] <- finding("info", "Interpretation of added variables",
      sprintf("If a variable added after Model 1 lies on the pathway from %s to the outcome (a mediator), the %s coefficient in later models is no longer a total effect. Decide this from subject knowledge or a causal diagram, not from the change in the coefficient.", unlist(p$base)[1], unlist(p$base)[1]))
    lr <- NULL
    if (!is.null(e$lr)) { l <- as.data.frame(e$lr); lr <- data.frame(comparison = c("", paste(names(tabs)[-1], "against", names(tabs)[-length(tabs)])), l, check.names = FALSE)[-1, ]
      names(lr)[ncol(lr)] <- "p" }
    res(if (!is.null(su$event)) txt(sprintf("Event: %s = %s.", p$outcome, su$event)),
        tbl(wide, sprintf("%s (95%% CI) by model", paste0(toupper(substring(info$est, 1, 1)), substring(info$est, 2))),
            if (robust) "Robust standard errors." else if (p$type == "linear") "t based confidence intervals." else NULL),
        tbl(fs, "Fit and sample"), tbl(tr, sprintf("How the estimate for %s changes", expo_name), trimws(paste(if (info$exp) "Percent change is on the log scale." else "", if (more) "Only the first category is followed here; the others are in the table of estimates." else ""))),
        if (!is.null(lr)) tbl(lr, if (p$type == "linear") "F tests between successive models" else "Likelihood ratio tests between successive models"),
        plt(coef_plot(tabs, info$exp, info$est), "Estimates across models", h = max(4, 1 + .45 * length(terms))), code = code, review = rev)
  })

# Text has no order of its own: sorted, it runs by the alphabet. TRUE where that is also the right order (numbers and dates of equal length).
sorts_well <- function(v) { if (!is.character(v)) return(TRUE); u <- sort(unique(v)); n <- num(u); if (!anyNA(n)) !is.unsorted(n) else all(grepl("^[12][0-9]{3}", u)) && length(unique(nchar(u))) == 1 }
# `rows` in what `build` returns names the variables that decide which rows enter `d`; without it, all variables do.
simple_fit <- function(id, title, group, pkgs, desc, params, build, validated = NULL, stochastic = FALSE, assumptions = NULL, formula = NULL, mi = NULL)
  register(id, "Regress", title, group = group, pkgs = pkgs, desc = desc, formula = formula, params = if (is.null(mi)) params else c(params, list(mi_param())), validated = validated, stochastic = stochastic, assumptions = assumptions,
    fn = function(p, df) {
      b <- build(p, df)
      vars <- unique(unlist(b$vars)); cc <- cc_note(df, vars)
      code <- paste0(sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), , drop = FALSE])\n", qv(unique(unlist(b$rows %||% b$vars)))), b$code)
      e <- run_code(code, df)
      out <- b$out(e)
      im <- if (!is.null(mi)) { s <- mi(p); mi_pool(p, df, vars, b$code, s$coef, s$vcov, isTRUE(s$exp), s$name, cluster = s$cluster, dfcom = s$dfcom) }
      if (!is.null(im$code)) code <- paste(code, im$code, sep = "\n\n")
      do.call(res, c(list(txt(cc$note)), out$blocks[1], im$blocks, out$blocks[-1], list(code = code, review = c(out$review, im$review, list(missing_finding(cc))))))
    })

# The spline term of reg.spline: the knots are written out as numbers where rms does not place them itself.
.spline_part <- function(p, df, part) {
  shape <- p$shape %||% "restricted cubic"; if (startsWith(shape, "restricted")) return(if (part == 1) "" else sprintf("rcs(%s, %d)", bt(p$x), as.integer(p$knots)))
  x <- df[[p$x]][stats::complete.cases(df[, c(p$outcome, p$x, unlist(p$adj)), drop = FALSE])]; k <- unique(signif(rms::rcs(x, as.integer(p$knots)) |> attr("parms"), 6)); if (length(k) < 2) fail("The predictor has too few different values for these knots.")
  if (startsWith(shape, "straight")) return(if (part == 1) "" else sprintf("lsp(%s, c(%s))", bt(p$x), paste(k, collapse = ", ")))
  if (part == 1) sprintf("\nknots <- c(%s)\nbend <- eval(bquote(function(x) { k <- .(knots); up <- function(u) pmax(u, 0)^2; m <- cbind(x, sapply(k[-length(k)], function(a) (up(x - a) - up(x - k[length(k)])) / diff(range(k)))); dimnames(m) <- list(NULL, c(\"linear\", paste0(\"nonlinear\", seq_len(length(k) - 1)))); attr(m, \"nonlinear\") <- c(FALSE, rep(TRUE, length(k) - 1)); m })); assign(\"bend\", bend, envir = globalenv())", paste(k, collapse = ", ")) else sprintf("gTrans(%s, bend)", bt(p$x))
}

register_more_regression <- function() {
  simple_fit("reg.multinom", "Multinomial logistic regression", "Categorical outcomes", "nnet",
    "For an outcome with three or more unordered categories. Gives relative risk ratios against the reference category.",
    list(p_var("outcome", "Outcome", kind = "categorical"), p_var("preds", "Predictors", multiple = TRUE)), validated = "nnet::multinom; standard errors from its information matrix, rescaled so that the units of the predictors do not matter.",
    build = function(p, df) list(vars = c(p$outcome, p$preds),
      code = sprintf("d$%s <- factor(d$%s)\nfit <- multinom(%s ~ %s, data = d, trace = FALSE, Hess = TRUE, maxit = 1000)\nb <- coef(fit)\n# standard errors: the information matrix is rescaled before it is inverted, so that a predictor with large units does no harm\nk <- 1 / sqrt(diag(fit$Hessian))\nV <- solve(fit$Hessian * outer(k, k)) * outer(k, k)\nse <- matrix(sqrt(diag(V)), nrow = length(fit$lev) - 1, byrow = TRUE)", bt(p$outcome), bt(p$outcome), bt(p$outcome), rhs(p$preds)),
      out = function(e) { b <- e$b; se <- e$se; if (is.null(dim(b))) b <- matrix(b, 1, dimnames = list(e$fit$lev[2], names(b)))
        t <- do.call(rbind, lapply(seq_len(nrow(b)), function(i) data.frame(outcome = rownames(b)[i], term = colnames(b), `relative risk ratio` = exp(b[i, ]), lower = exp(b[i, ] - 1.96 * se[i, ]), upper = exp(b[i, ] + 1.96 * se[i, ]), p = 2 * stats::pnorm(-abs(b[i, ] / se[i, ])), check.names = FALSE)))
        list(blocks = list(tbl(t, sprintf("Estimates (reference outcome: %s)", e$fit$lev[1]), "Wald 95% confidence intervals."),
                           tbl(data.frame(statistic = c("Observations", "AIC", "Residual deviance"), value = c(nrow(e$d), e$fit$AIC, e$fit$deviance)), "Model fit")),
             review = if (e$fit$convergence != 0) list(finding("issue", "Convergence", "The fitting algorithm did not converge. The estimates are not reliable.")) else list()) }))
  simple_fit("reg.ordinal", "Ordinal logistic regression", "Categorical outcomes", "ordinal",
    "Proportional odds model for an ordered outcome, with a test of the proportional odds assumption.",
    list(p_var("outcome", "Outcome (ordered)"), p_var("preds", "Predictors", multiple = TRUE), p_text("order", "Order of the outcome categories, lowest first (needed when the outcome is text)", help = "Separate them with commas, for example: none, mild, severe.")), validated = "ordinal::clm. Proportional odds by a likelihood ratio test for each predictor, the same test as ordinal::nominal_test.", mi = function(p) list(coef = "fit$beta", vcov = "vcov(fit)[names(fit$beta), names(fit$beta), drop = FALSE]", exp = TRUE, name = "odds ratio"),
    assumptions = "Proportional odds: each predictor has the same odds ratio at every cut of the outcome.",
    build = function(p, df) { y <- df[[p$outcome]]; has_lv <- if (is.factor(y)) levels(droplevels(y)) else as.character(sort(unique(stats::na.omit(y))))
      lv <- if (has(p$order)) trimws(strsplit(p$order, ",")[[1]]); by_name <- length(has_lv) > 2 && anyNA(num(has_lv)) && identical(has_lv, sort(has_lv))
      if (length(lv) && !(setequal(lv, has_lv) && !anyDuplicated(lv))) fail("The order must name every category of ", p$outcome, " once: ", paste(has_lv, collapse = ", "), ".")
      if (!length(lv) && is.character(y) && length(has_lv) > 2 && !sorts_well(as.character(stats::na.omit(y)))) fail(p$outcome, " is text, so its categories have no order that Epicanvas can know. Write them from lowest to highest under \"Order of the outcome categories\": ", paste(has_lv, collapse = ", "), ".")
      list(vars = c(p$outcome, p$preds),
      code = sprintf("d$%1$s <- factor(d$%1$s, %4$sordered = TRUE)\nfit <- clm(%1$s ~ %2$s, data = d)\n# Test of proportional odds: let one predictor at a time have its own odds ratio at every cut\npo <- do.call(rbind, lapply(%3$s, function(v) {\n  others <- setdiff(%3$s, v)\n  term <- function(x) paste0(\"`\", x, \"`\")\n  free <- tryCatch(clm(reformulate(if (length(others)) term(others) else \"1\", quote(%1$s)), nominal = reformulate(term(v)), data = d), error = function(e) NULL)\n  if (is.null(free)) return(data.frame(term = v, df = NA, chisq = NA, p = NA, stable = FALSE))\n  lr <- as.numeric(2 * (logLik(free) - logLik(fit))); k <- attr(logLik(free), \"df\") - attr(logLik(fit), \"df\")\n  data.frame(term = v, df = k, chisq = lr, p = pchisq(lr, k, lower.tail = FALSE), stable = free$convergence$code == 0)\n}))", bt(p$outcome), rhs(p$preds), sprintf("c(%s)", paste(vapply(unlist(p$preds), q, ""), collapse = ", ")), if (length(lv)) sprintf("levels = %s, ", qv(lv)) else ""),
      out = function(e) { b <- e$fit$beta; se <- sqrt(diag(stats::vcov(e$fit)))[names(b)]
        t <- data.frame(term = names(b), `odds ratio` = exp(b), lower = exp(b - 1.96 * se), upper = exp(b + 1.96 * se), p = 2 * stats::pnorm(-abs(b / se)), check.names = FALSE)
        po <- e$po; po[!po$stable, c("chisq", "p")] <- NA; po <- stats::setNames(po[, 1:4], c("term", "df", "likelihood ratio chi-square", "p"))
        bad <- po$term[!is.na(po$p) & po$p < 0.05]
        list(blocks = list(tbl(t, sprintf("Odds ratios for a higher category (levels: %s)", paste(levels(e$d[[p$outcome]]), collapse = " < ")), "Wald 95% confidence intervals."),
                           tbl(po, "Test of proportional odds", "A small p value means the odds ratio differs across cut points. Empty where the freer model could not be fitted.")),
             review = list(if (!length(lv) && by_name) finding("warn", "Order of the outcome", sprintf("The categories were taken in this order, which is also the order of the alphabet: %s. If it is wrong, every odds ratio is wrong: write the right order in the form.", paste(has_lv, collapse = " < "))),
               if (length(bad)) finding("warn", "Proportional odds", sprintf("The assumption is doubtful for %s. Consider a partial proportional odds model or a multinomial model.", paste(bad, collapse = ", "))))) }) })
  simple_fit("reg.zeroinfl", "Zero-inflated and hurdle count models", "Count outcomes", "pscl",
    "For counts with more zeros than a Poisson or negative binomial model expects.",
    list(p_var("outcome", "Count outcome", kind = "numeric"), p_var("preds", "Predictors of the count", multiple = TRUE),
         p_var("zpreds", "Predictors of excess zeros (blank: intercept only)", multiple = TRUE, required = FALSE),
         p_choice("kind", "Model", c("zero-inflated", "hurdle")), p_choice("dist", "Count distribution", c("negative binomial", "Poisson"))),
    validated = "pscl::zeroinfl and pscl::hurdle.",
    build = function(p, df) list(vars = c(p$outcome, p$preds, p$zpreds),
      code = sprintf("fit <- %s(%s ~ %s | %s, data = d, dist = %s)\ns <- summary(fit)", if (p$kind == "hurdle") "hurdle" else "zeroinfl", bt(p$outcome), rhs(p$preds), rhs(p$zpreds), q(if (p$dist == "Poisson") "poisson" else "negbin")),
      out = function(e) { mk <- function(m, nm) { m <- m[rownames(m) != "Log(theta)", , drop = FALSE]
          data.frame(term = rownames(m), est = exp(m[, 1]), lower = exp(m[, 1] - 1.96 * m[, 2]), upper = exp(m[, 1] + 1.96 * m[, 2]), p = m[, 4]) |> stats::setNames(c("term", nm, "lower", "upper", "p")) }
        list(blocks = list(tbl(mk(e$s$coefficients$count, "rate ratio"), "Count part"),
                           tbl(mk(e$s$coefficients$zero, "odds ratio"), if (p$kind == "hurdle") "Zero hurdle part (odds of a non-zero count)" else "Zero inflation part (odds of an excess zero)"),
                           tbl(data.frame(statistic = c("Observations", "Observed zeros", "Log likelihood", "AIC"), value = c(e$fit$n, sum(e$d[[p$outcome]] == 0), as.numeric(stats::logLik(e$fit)), stats::AIC(e$fit))), "Model fit"))) }))
  simple_fit("reg.gee", "Generalised estimating equations", "Clustered and longitudinal", "geepack",
    "Population-averaged effects for repeated or clustered measurements, with robust standard errors.",
    list(p_var("outcome", "Outcome", kind = "numeric"), p_var("preds", "Predictors", multiple = TRUE), p_var("id", "Cluster or person identifier"),
         p_choice("family", "Family", c("gaussian", "binomial", "poisson")), p_choice("corstr", "Working correlation", c("exchangeable", "independence", "ar1", "unstructured")),
         only_if(p_var("visit", "Visit or time, for the order within a cluster", required = FALSE, help = "With ar1 or unstructured, the correlation depends on which measurement came first. Without this field the order of the rows in the file is used."), "corstr", "ar1", "unstructured")),
    validated = "geepack::geeglm.", mi = function(p) list(coef = "coef(fit)", vcov = "{ V <- vcov(fit); dimnames(V) <- list(names(coef(fit)), names(coef(fit))); V }", exp = p$family != "gaussian", name = c(gaussian = "coefficient", binomial = "odds ratio", poisson = "rate ratio")[[p$family]], cluster = p$id, dfcom = "length(unique(d$.id)) - 1"), assumptions = "With ar1 or unstructured correlation, the visits are given or the rows are in order of time; missing data are missing completely at random.",
    build = function(p, df) { ordered <- p$corstr %in% c("ar1", "unstructured"); vis <- if (ordered && has(p$visit)) p$visit
      if (length(vis)) { if (!sorts_well(as.character(stats::na.omit(df[[vis]]))) && is.character(df[[vis]])) fail(vis, " is text, so its order in time cannot be known. Recode it as numbers in Data."); need_date(df[[vis]], vis)
        k <- df[stats::complete.cases(df[, c(p$outcome, unlist(p$preds), p$id, vis)]), c(p$id, vis)]; if (anyDuplicated(k)) fail("Some clusters have two or more rows for the same value of ", vis, ". Each visit must appear once in a cluster.") }
      list(vars = c(p$outcome, p$preds, p$id, vis),
      code = sprintf("d <- d[order(d$%s%s), ]\nd$.id <- as.integer(factor(d$%s))%s\nfit <- geeglm(%s ~ %s, id = .id, data = d, family = %s, corstr = %s%s)\ns <- summary(fit)", bt(p$id), if (length(vis)) sprintf(", d$%s", bt(vis)) else "", bt(p$id), if (length(vis)) sprintf("\nd$.visit <- as.integer(factor(d$%s))   # the place of each visit, so that a missed one leaves a gap", bt(vis)) else "", bt(p$outcome), rhs(p$preds), p$family, q(p$corstr), if (length(vis)) ", waves = .visit" else ""),
      out = function(e) { m <- e$s$coefficients; ex <- p$family != "gaussian"; tr <- if (ex) exp else identity
        t <- data.frame(term = rownames(m), est = tr(m[, 1]), lower = tr(m[, 1] - 1.96 * m[, 2]), upper = tr(m[, 1] + 1.96 * m[, 2]), p = m[, 4])
        names(t)[2] <- c(gaussian = "coefficient", binomial = "odds ratio", poisson = "rate ratio")[[p$family]]
        a <- e$s$corr; w <- if (nrow(a)) stats::setNames(a[, 1], if (nrow(a) == 1) "Working correlation parameter" else paste("Working correlation, visits", sub(":", " and ", sub("^alpha\\.", "", rownames(a))))) else c("Working correlation parameter" = NA)
        if (length(w) > 15) w <- c("Working correlation, smallest" = min(w), "Working correlation, largest" = max(w))
        list(blocks = list(tbl(t, "Population-averaged estimates", "Robust (sandwich) 95% confidence intervals."),
                           tbl(data.frame(statistic = c("Observations", "Clusters", "Largest cluster", names(w)), value = c(nrow(e$d), length(unique(e$d$.id)), max(table(e$d$.id)), w)), "Structure")),
             review = list(few_clusters(length(unique(e$d$.id))), if (ordered && !length(vis)) finding("warn", "Order of the visits", "This working correlation depends on the order of the measurements within a cluster. The order of the rows in the file was used, and a row left out moves the later ones up. Choose the variable that holds the visit or time."))) }) })
  simple_fit("reg.mixed", "Mixed effects (multilevel) models", "Clustered and longitudinal", c("lme4", "lmerTest"),
    "Random intercept, and optionally random slope, models for clustered or repeated data.",
    list(p_var("outcome", "Outcome", kind = "numeric"), p_var("preds", "Fixed effects", multiple = TRUE), p_var("group", "Grouping variable (random intercept)"),
         p_var("slope", "Random slope for (optional)", required = FALSE), p_var("group2", "Second grouping variable (crossed, optional)", required = FALSE),
         p_choice("family", "Family", c("gaussian", "binomial", "poisson"))),
    mi = function(p) list(coef = "lme4::fixef(fit)", vcov = "vcov(fit)", exp = p$family != "gaussian", name = c(gaussian = "coefficient", binomial = "odds ratio", poisson = "rate ratio")[[p$family]], cluster = p$group, dfcom = if (p$family == "gaussian") "summary(fit)$coefficients[, \"df\"]"),
    validated = "lme4::lmer and glmer; Satterthwaite degrees of freedom by lmerTest. Checked against the sleepstudy reference fit.",
    build = function(p, df) { re <- sprintf("(%s | %s)", if (has(p$slope)) paste("1 +", bt(p$slope)) else "1", bt(p$group))
      if (has(p$group2)) re <- paste(re, sprintf("+ (1 | %s)", bt(p$group2)))
      f <- sprintf("%s ~ %s + %s", bt(p$outcome), rhs(p$preds), re)
      list(vars = c(p$outcome, p$preds, p$group, p$slope, p$group2),
        code = if (p$family == "gaussian") sprintf("fit <- lmerTest::lmer(%s, data = d, REML = TRUE)\ns <- summary(fit)", f) else sprintf("fit <- glmer(%s, data = d, family = %s)\ns <- summary(fit)", f, p$family),
        out = function(e) { m <- e$s$coefficients; ex <- p$family != "gaussian"; tr <- if (ex) exp else identity
          k <- if (ex) 1.96 else stats::qt(.975, m[, "df"])
          t <- data.frame(term = rownames(m), est = tr(m[, 1]), lower = tr(m[, 1] - k * m[, 2]), upper = tr(m[, 1] + k * m[, 2]), p = m[, ncol(m)])
          names(t)[2] <- c(gaussian = "coefficient", binomial = "odds ratio", poisson = "rate ratio")[[p$family]]
          vcd <- as.data.frame(lme4::VarCorr(e$fit)); vcd <- data.frame(group = vcd$grp, term = ifelse(is.na(vcd$var2), vcd$var1, paste(vcd$var1, vcd$var2, sep = " with ")), variance = ifelse(is.na(vcd$var2), vcd$vcov, NA), SD = ifelse(is.na(vcd$var2), vcd$sdcor, NA), correlation = ifelse(is.na(vcd$var2), NA, vcd$sdcor))
          icc <- tryCatch(performance::icc(e$fit), error = function(x) NULL)
          sing <- lme4::isSingular(e$fit); said <- grep("singular", e$fit@optinfo$conv$lme4$messages, invert = TRUE, value = TRUE); ng <- lme4::ngrps(e$fit)
          rev <- list(); if (sing) rev[[1]] <- finding("warn", "Singular fit", "A random effect variance is estimated at zero or a correlation at plus or minus one. The random structure is too complex for the data; simplify it.")
          if (length(said)) rev[[length(rev) + 1]] <- finding("issue", "Convergence", paste("The calculation may not have settled on an answer, so do not rely on these numbers as they are. Technical detail:", paste(said, collapse = "; ")))
          list(blocks = list(tbl(t, "Fixed effects", if (ex) "Wald 95% confidence intervals; conditional (cluster-specific) effects." else "95% confidence intervals and p values from the t distribution with Satterthwaite degrees of freedom."),
                             tbl(vcd, "Random effects"),
                             tbl(data.frame(statistic = c("Observations", if (length(ng) > 1) paste("Groups in", names(ng)) else "Groups", "Intraclass correlation (adjusted)", "AIC"), value = c(stats::nobs(e$fit), ng, if (!is.null(icc) && !all(is.na(icc))) icc$ICC_adjusted else NA, stats::AIC(e$fit))), "Model fit")), review = rev) }) })
  simple_fit("reg.gam", "Generalised additive model (smooth terms)", "Nonlinear relationships", "mgcv",
    "Lets chosen numeric predictors have a smooth, data-driven shape instead of a straight line.",
    list(p_var("outcome", "Outcome", kind = "numeric"), p_var("smooth", "Smooth terms", kind = "numeric", multiple = TRUE), p_var("linear", "Other predictors", multiple = TRUE, required = FALSE),
         p_choice("family", "Family", c("gaussian", "binomial", "poisson"))), validated = "mgcv::gam with REML smoothness selection.",
    build = function(p, df) list(vars = c(p$outcome, p$smooth, p$linear),
      code = sprintf("fit <- gam(%s ~ %s%s, data = d, family = %s, method = \"REML\")\ns <- summary(fit)", bt(p$outcome), paste0("s(", bt(p$smooth), ")", collapse = " + "), if (has(p$linear)) paste(" +", rhs(p$linear)) else "", p$family),
      out = function(e) { pt <- as.data.frame(e$s$p.table); pt <- data.frame(term = rownames(pt), pt, check.names = FALSE); names(pt)[ncol(pt)] <- "p"
        st <- as.data.frame(e$s$s.table); st <- data.frame(term = rownames(st), st, check.names = FALSE); names(st)[ncol(st)] <- "p"
        list(blocks = list(tbl(pt, "Parametric terms (model scale)"), tbl(st, "Smooth terms", "edf near 1 means the relationship is close to a straight line."),
                           tbl(data.frame(statistic = c("Observations", "Deviance explained (%)", "Adjusted R squared", "AIC"), value = c(e$s$n, 100 * e$s$dev.expl, e$s$r.sq, stats::AIC(e$fit))), "Model fit"),
                           plt(plot(e$fit, pages = 1, shade = TRUE, seWithMean = TRUE), "Estimated smooth relationships (model scale)", h = 3.6 * ceiling(length(p$smooth) / 2)))) }))
  simple_fit("reg.spline", "Spline regression (restricted cubic and others)", "Nonlinear relationships", "rms",
    "Models one numeric predictor with a restricted cubic spline inside a linear or logistic model and tests for nonlinearity. Straight segments and parabolas that are straight at both ends are available too.",
    list(p_var("outcome", "Outcome", kind = "numeric"), p_var("x", "Predictor to model flexibly", kind = "numeric"), p_num("knots", "Knots", 4, min = 3, max = 7),
         p_var("adj", "Adjust for", multiple = TRUE, required = FALSE), p_choice("family", "Model", c("linear", "logistic")), p_choice("shape", "Shape of the curve", c("restricted cubic", "straight segments", "parabolas, straight at the ends"), help = "Straight segments bend only at the knots and are easy to describe. The other two are smooth.")), validated = "rms::ols, rms::lrm, rms::rcs and rms::lsp (Harrell). Parabolas straight at both ends: Modern Epidemiology, ch. 20.",
    build = function(p, df) { two <- sort(unique(df[[p$outcome]])); if (p$family == "logistic" && length(two) != 2) fail("The logistic model needs an outcome with two values; ", p$outcome, " has ", length(two), ". Choose the linear model, or recode the outcome.")
      list(vars = c(p$outcome, p$x, p$adj),
      code = sprintf("assign(\"dd\", datadist(d[, %s, drop = FALSE]), envir = globalenv()); options(datadist = \"dd\")%s\nfit <- %s(%s ~ %s%s, data = d)\nan <- anova(fit)\npred <- as.data.frame(Predict(fit, %s%s))", qv(c(p$outcome, p$x, unlist(p$adj))), .spline_part(p, df, 1), if (p$family == "linear") "ols" else "lrm", bt(p$outcome), .spline_part(p, df, 2), if (has(p$adj)) paste(" +", rhs(p$adj)) else "", bt(p$x), if (p$family == "logistic") ", fun = plogis" else ""),
      out = function(e) { an <- as.data.frame(unclass(e$an)); an <- data.frame(term = trimws(rownames(e$an)), an, check.names = FALSE); names(an)[ncol(an)] <- "p"
        pr <- e$pred; names(pr)[1] <- "x"
        list(blocks = list(tbl(an, "Wald tests", "The 'Nonlinear' row tests whether the spline improves on a straight line."),
          plt(ggplot2::ggplot(pr, ggplot2::aes(x, yhat)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = "#cfe3ea") + ggplot2::geom_line(colour = PAL[1], linewidth = 1) +
                ggplot2::labs(x = p$x, y = if (p$family == "logistic") (if (identical(as.numeric(two), c(0, 1))) "Predicted probability" else sprintf("Predicted probability that %s is %s", p$outcome, two[2])) else paste("Predicted", p$outcome)) + theme_epi(), "Fitted relationship"))) }) })
  simple_fit("reg.quantile", "Quantile regression", "Robust methods", "quantreg",
    "Models the median or other quantiles of the outcome rather than the mean.",
    list(p_var("outcome", "Outcome", kind = "numeric"), p_var("preds", "Predictors", multiple = TRUE), p_text("taus", "Quantiles, comma separated", "0.25, 0.5, 0.75", required = TRUE)),
    validated = "quantreg::rq.", stochastic = TRUE,
    build = function(p, df) { tau <- num(strsplit(p$taus, "[,;]")[[1]]); if (!length(tau) || anyNA(tau) || any(tau <= 0 | tau >= 1)) fail("Write the quantiles as shares between 0 and 1, separated by commas: 0.25 for the 25th percentile, 0.5 for the median.")
      list(vars = c(p$outcome, p$preds),
      code = sprintf("fit <- rq(%s ~ %s, tau = c(%s), data = d)\ns <- summary(fit, se = \"boot\", R = 500)", bt(p$outcome), rhs(p$preds), paste(unique(tau), collapse = ", ")),
      out = function(e) { ss <- if (inherits(e$s, "summary.rq")) list(e$s) else e$s
        t <- do.call(rbind, lapply(ss, function(x) { m <- x$coefficients; k <- stats::qt(.975, x$rdf); data.frame(quantile = x$tau, term = rownames(m), coefficient = m[, 1], lower = m[, 1] - k * m[, 2], upper = m[, 1] + k * m[, 2], p = m[, 4]) }))
        list(blocks = list(tbl(t, "Estimates by quantile", "Bootstrap standard errors (500 replicates); 95% confidence intervals from the t distribution."))) }) })
  simple_fit("reg.robust", "Robust linear regression", "Robust methods", "robustbase",
    "MM-estimation that limits the influence of outlying observations.",
    list(p_var("outcome", "Outcome", kind = "numeric"), p_var("preds", "Predictors", multiple = TRUE)), validated = "robustbase::lmrob.", stochastic = TRUE, mi = function(p) list(coef = "coef(fit)", vcov = "vcov(fit)", exp = FALSE, name = "robust coefficient"),
    build = function(p, df) list(vars = c(p$outcome, p$preds),
      code = sprintf("# more steps than the package's default, which models with many categories need to settle\nfit <- lmrob(%s ~ %s, data = d, control = lmrob.control(k.max = 5000, max.it = 500, maxit.scale = 2000))\nif (!fit$converged) stop(\"the robust fit did not converge\")\ns <- summary(fit)\nols <- lm(%s ~ %s, data = d)", bt(p$outcome), rhs(p$preds), bt(p$outcome), rhs(p$preds)),
      out = function(e) { m <- e$s$coefficients; k <- stats::qt(.975, e$fit$df.residual)
        t <- data.frame(term = rownames(m), `robust coefficient` = m[, 1], lower = m[, 1] - k * m[, 2], upper = m[, 1] + k * m[, 2], p = m[, 4], `least squares coefficient` = stats::coef(e$ols)[rownames(m)], check.names = FALSE)
        list(blocks = list(tbl(t, "Estimates", "95% confidence intervals from the t distribution."), tbl(data.frame(statistic = c("Observations", "Observations given weight below 0.5", "Robust residual scale"), value = c(nrow(e$d), sum(e$fit$rweights < .5), e$fit$scale)), "Fit"))) }))
  simple_fit("reg.penalized", "Penalised regression (LASSO, ridge, elastic net)", "Penalised and Bayesian", "glmnet",
    "Shrinks coefficients to stabilise models with many or correlated predictors; the penalty is chosen by cross-validation.",
    list(p_var("outcome", "Outcome", kind = "numeric"), p_var("preds", "Predictors", multiple = TRUE), p_choice("family", "Family", c("gaussian", "binomial", "poisson")),
         p_choice("penalty", "Penalty", c("LASSO", "ridge", "elastic net (0.5)"))), validated = "glmnet::cv.glmnet, 10-fold.", stochastic = TRUE,
    build = function(p, df) list(vars = c(p$outcome, p$preds),
      code = sprintf("x <- model.matrix(~ %s, d)[, -1, drop = FALSE]\ncv <- cv.glmnet(x, d$%s, family = %s, alpha = %s, nfolds = 10)\ncoefs <- cbind(as.matrix(coef(cv, s = \"lambda.min\")), as.matrix(coef(cv, s = \"lambda.1se\")))", rhs(p$preds), bt(p$outcome), q(p$family), c(LASSO = 1, ridge = 0, `elastic net (0.5)` = .5)[[p$penalty]]),
      out = function(e) { t <- data.frame(term = rownames(e$coefs), `at minimum CV error` = e$coefs[, 1], `at one SE rule` = e$coefs[, 2], check.names = FALSE)
        list(blocks = list(tbl(t, "Penalised coefficients (model scale)", sprintf("lambda.min = %.4g; lambda.1se = %.4g. Zero means the predictor was dropped.", e$cv$lambda.min, e$cv$lambda.1se)),
                           plt(plot(e$cv), "Cross-validated error against the penalty")),
             review = list(finding("info", "Inference after selection", "Penalised coefficients are biased towards zero and have no ordinary confidence intervals. Do not refit the selected variables and report the usual p values as if no selection happened."))) }))
  simple_fit("reg.firth", "Firth penalised logistic regression", "Penalised and Bayesian", "logistf",
    "Logistic regression that stays finite under separation and reduces small-sample bias.",
    list(p_var("outcome", "Outcome (0/1)", kind = "numeric"), p_var("preds", "Predictors", multiple = TRUE)), validated = "logistf::logistf; profile penalised likelihood intervals.", mi = function(p) list(coef = "coef(fit)", vcov = "{ V <- vcov(fit); dimnames(V) <- list(names(coef(fit)), names(coef(fit))); V }", exp = TRUE, name = "odds ratio"),
    build = function(p, df) { if (!all(stats::na.omit(df[[p$outcome]]) %in% 0:1)) fail(p$outcome, " must be 0 for no event and 1 for the event. Recode it in Data first.")
      list(vars = c(p$outcome, p$preds),
      code = sprintf("fit <- logistf(%s ~ %s, data = d)", bt(p$outcome), rhs(p$preds)),
      out = function(e) list(blocks = list(tbl(data.frame(term = names(e$fit$coefficients), `odds ratio` = exp(e$fit$coefficients), lower = exp(e$fit$ci.lower), upper = exp(e$fit$ci.upper), p = e$fit$prob, check.names = FALSE), "Estimates", "Profile penalised likelihood 95% confidence intervals.")))) })
  simple_fit("reg.bayes", "Bayesian regression", "Penalised and Bayesian", "rstanarm",
    "Bayesian generalised linear model with weakly informative default priors, fitted by Hamiltonian Monte Carlo. Takes longer than other models.",
    list(p_var("outcome", "Outcome", kind = "numeric"), p_var("preds", "Predictors", multiple = TRUE), p_choice("family", "Family", c("gaussian", "binomial", "poisson")),
         p_num("iter", "Iterations per chain", 2000, min = 500, max = 20000)), validated = "rstanarm::stan_glm (Stan).", stochastic = TRUE,
    build = function(p, df) list(vars = c(p$outcome, p$preds),
      code = sprintf("fit <- stan_glm(%s ~ %s, data = d, family = %s, chains = 4, iter = %d, refresh = 0, seed = 20261226)\ndraws <- as.matrix(fit)\ns <- as.data.frame(summary(fit, probs = c(.025, .5, .975)))", bt(p$outcome), rhs(p$preds), p$family, as.integer(p$iter)),
      out = function(e) { s <- e$s[!rownames(e$s) %in% c("mean_PPD", "log-posterior"), ]; ex <- p$family != "gaussian"; tr <- if (ex) exp else identity
        co <- rownames(s) != "sigma"
        t <- data.frame(term = rownames(s), median = ifelse(co, tr(s$`50%`), s$`50%`), lower = ifelse(co, tr(s$`2.5%`), s$`2.5%`), upper = ifelse(co, tr(s$`97.5%`), s$`97.5%`), Rhat = s$Rhat, `effective draws` = s$n_eff, check.names = FALSE)
        names(t)[2] <- paste("posterior median", c(gaussian = "(coefficient)", binomial = "(odds ratio)", poisson = "(rate ratio)")[[p$family]])
        rev <- if (any(s$Rhat > 1.01)) list(finding("issue", "Chains have not mixed", "Rhat above 1.01 for at least one parameter. Run more iterations before using these results.")) else list()
        list(blocks = list(tbl(t, "Posterior summaries", "95% credible intervals. Rhat should be below 1.01."),
                           tbl({ ps <- rstanarm::prior_summary(e$fit); data.frame(prior = c("Intercept", "Coefficients"), distribution = c(ps$prior_intercept$dist, ps$prior$dist), location = c(signif(ps$prior_intercept$location, 3), paste(signif(ps$prior$location, 3), collapse = ", ")), scale = c(signif(ps$prior_intercept$adjusted_scale %||% ps$prior_intercept$scale, 3), paste(signif(ps$prior$adjusted_scale %||% ps$prior$scale, 3), collapse = ", "))) }, "Priors used")), review = rev) }))
  simple_fit("reg.survey", "Complex survey regression and estimates", "Complex surveys", "survey",
    "Accounts for sampling weights, strata and clusters in means, proportions and regression.",
    list(p_var("outcome", "Outcome", kind = "numeric"), p_var("preds", "Predictors (blank: estimate the mean or proportion only)", multiple = TRUE, required = FALSE),
         p_var("weights", "Sampling weight", kind = "numeric"), p_var("strata", "Strata (optional)", required = FALSE), p_var("psu", "Cluster or primary sampling unit (optional)", required = FALSE),
         p_var("fpc", "Finite population size (optional)", kind = "numeric", required = FALSE), p_choice("family", "Family", c("gaussian", "quasibinomial", "quasipoisson"))),
    validated = "survey::svydesign, svymean and svyglm (Lumley); checked against the api reference results.",
    build = function(p, df) { design <- c(p$weights, p$strata, p$psu, p$fpc); model <- c(p$outcome, unlist(p$preds)); f <- function(v) if (has(v)) paste0("~", bt(v)) else "NULL"
      d <- df[stats::complete.cases(df[, design, drop = FALSE]), ]; used <- d[stats::complete.cases(d[, model, drop = FALSE]), ]; y <- used[[p$outcome]]
      if (any(d[[p$weights]] < 0)) fail("Sampling weights cannot be negative.")
      if (has(p$strata) && !has(p$fpc)) { one <- tapply(if (has(p$psu)) as.character(d[[p$psu]]) else seq_len(nrow(d)), as.character(d[[p$strata]]), function(v) length(unique(v))); one <- names(one)[one < 2]
        if (length(one)) fail(sprintf("%s %s has only one %s, so the spread within it cannot be estimated. Join it with a similar stratum in Data first.", p$strata, paste(utils::head(one, 5), collapse = ", "), if (has(p$psu)) "cluster" else "row")) }
      yes_no <- all(y %in% 0:1) && length(unique(y)) == 2
      list(vars = c(model, design), rows = design,
      code = paste0(sprintf("des <- svydesign(ids = %s, strata = %s, weights = %s, fpc = %s, data = d%s)", if (has(p$psu)) f(p$psu) else "~1", f(p$strata), f(p$weights), f(p$fpc), if (has(p$strata) && has(p$psu)) ", nest = TRUE" else ""),
        if (nrow(used) < nrow(d)) sprintf("\n# rows with a gap leave after the design is set up, so that it still knows every stratum and cluster\ndes <- subset(des, complete.cases(d[, %s, drop = FALSE])); des$variables <- droplevels(des$variables)", qv(model)),
        sprintf("\nm <- svymean(~%s, des, deff = \"replace\")\n", bt(p$outcome)),
        if (yes_no) sprintf("ci <- rbind(attr(svyciprop(~%s, des, method = \"logit\", df = degf(des)), \"ci\"))", bt(p$outcome)) else "ci <- confint(m, df = degf(des))",
        if (has(p$preds)) sprintf("\nfit <- svyglm(%s ~ %s, design = des, family = %s)\ns <- summary(fit)", bt(p$outcome), rhs(p$preds), p$family) else ""),
      out = function(e) { b <- list(tbl(data.frame(estimate = if (yes_no) "Weighted proportion" else "Weighted mean", value = as.numeric(stats::coef(e$m)), SE = as.numeric(survey::SE(e$m)), lower = e$ci[1, 1], upper = e$ci[1, 2], `design effect` = as.numeric(survey::deff(e$m)), unweighted = mean(e$des$variables[[p$outcome]]), check.names = FALSE), sprintf("Design-based estimate of %s", p$outcome),
          sprintf("95%% confidence interval %s, with %d degrees of freedom from the design. The design effect compares the variance with that of a simple random sample of the same size.", if (yes_no) "on the log odds scale, so that it stays between 0 and 1" else "from the t distribution", as.integer(survey::degf(e$des)))))
        if (!is.null(e$fit)) { m <- e$s$coefficients; ex <- p$family != "gaussian"; tr <- if (ex) exp else identity; ci <- stats::confint(e$fit)
          t <- data.frame(term = rownames(m), est = tr(m[, 1]), lower = tr(ci[, 1]), upper = tr(ci[, 2]), p = m[, 4]); names(t)[2] <- c(gaussian = "coefficient", quasibinomial = "odds ratio", quasipoisson = "rate ratio")[[p$family]]
          b[[2]] <- tbl(t, "Design-based regression", "Confidence intervals use the design degrees of freedom.") }
        list(blocks = b) }) })
}
register_more_regression()
