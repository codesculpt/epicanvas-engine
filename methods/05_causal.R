# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Studio 6: causal inference. dagitty, MatchIt, WeightIt, cobalt, tmle, ivreg, fixest, mediation.

# The code of some methods adds columns to the data. A variable of the user with the same name would be overwritten.
name_free <- function(vars, taken) { bad <- intersect(unlist(vars), taken); if (length(bad)) fail("This method uses the name ", bad[1], " for a column of its own. Rename your variable ", bad[1], " first, or copy it under another name with Compute a variable.") }
zero_one <- function(v, name) if (!all(stats::na.omit(num(v)) %in% 0:1)) fail(name, " must be coded 0 and 1 for this model, with 1 for having it. Recode it first: Data, Recode a variable.")

dag_analyse <- function(dagcode, exposure, outcome, effect = "total") {
  drawn <- tryCatch(dagitty::dagitty(dagcode), error = function(e) fail("The diagram could not be read. Write it as: dag { A -> X; A -> Y; X -> Y }."))
  lost <- setdiff(c(exposure, outcome), names(drawn)); if (length(lost)) fail(lost[1], " is not in the diagram. Variables in it: ", paste(names(drawn), collapse = ", "), ".")
  if (exposure == outcome) fail("The exposure and the outcome must be two different variables.")
  if (!dagitty::isAcyclic(drawn)) fail("The diagram has a cycle: following the arrows from some variable leads back to it. Nothing can be its own cause, so remove or turn an arrow. If two things affect each other over time, draw them once for each time point.")
  code <- sprintf("g <- dagitty(%s)\nexposures(g) <- %s; outcomes(g) <- %s\nselected <- adjustedNodes(g)   # selection: only people with certain values of these are in the data\ng_all <- g; adjustedNodes(g_all) <- character()\nsets_all <- adjustmentSets(g_all, type = \"minimal\", effect = %s)\nsets <- adjustmentSets(g, type = \"minimal\", effect = %s)\npth <- paths(g, %s, %s, Z = character(), limit = 1000)\npth_selected <- paths(g, %s, %s, Z = selected, limit = 1000)\nimplied <- impliedConditionalIndependencies(g)\ninstruments <- tryCatch(instrumentalVariables(g), error = function(e) list())",
                  q(dagcode), q(exposure), q(outcome), q(effect), q(effect), q(exposure), q(outcome), q(exposure), q(outcome))
  e <- run_code(code)
  # Without any path dagitty gives empty lists instead of text.
  for (n in c("pth", "pth_selected")) e[[n]] <- list(paths = as.character(e[[n]]$paths), open = as.logical(unlist(e[[n]]$open)))
  g <- e$g; nodes <- names(g)
  anc_x <- setdiff(dagitty::ancestors(g, exposure), exposure); anc_y <- setdiff(dagitty::ancestors(g, outcome), outcome)
  desc_x <- setdiff(dagitty::descendants(g, exposure), exposure)
  # A confounder reaches the outcome by a way that does not pass through the exposure.
  ed <- dagitty::edges(g); ed <- ed[ed$e == "->" & ed$v != exposure, ]; direct <- outcome
  repeat { more <- union(direct, ed$v[ed$w %in% direct]); if (length(more) == length(direct)) break; direct <- more }
  # A collider has arrows into it from both sides on a path between exposure and outcome.
  collider <- unique(unlist(lapply(strsplit(e$pth$paths, " ", fixed = TRUE), function(w) { i <- seq_along(w)[seq_along(w) %% 2 == 1]; i <- i[i > 1 & i < length(w)]; w[i[w[i - 1] %in% c("->", "<->") & w[i + 1] %in% c("<-", "<->")]] })))
  iv <- vapply(e$instruments, function(x) x$I, "")
  role <- vapply(nodes, function(n) {
    if (n == exposure) "exposure" else if (n == outcome) "outcome"
    else if (n %in% desc_x && n %in% anc_y) "mediator (on a causal path)"
    else if (n %in% anc_x && n %in% direct) "confounder (common cause)"
    else if (n %in% desc_x && n %in% dagitty::descendants(g, outcome)) "collider or descendant of the outcome"
    else if (n %in% collider) "collider (adjusting for it opens a path)"
    else if (n %in% desc_x) "descendant of the exposure"
    else if (n %in% direct) "cause of the outcome only (precision variable)"
    else if (n %in% anc_x) paste0("cause of the exposure only", if (n %in% iv) " (possible instrument)")
    else "unrelated to the effect"
  }, "")
  lat <- dagitty::latents(g); role[names(role) %in% lat] <- paste(role[names(role) %in% lat], "[unobserved]")
  role[names(role) %in% e$selected] <- "selection (decides who is in the data)"
  list(e = e, code = code, role = role)
}

register("causal.dag", "Causal", "Causal diagram analysis", group = "Diagram", pkgs = "dagitty", data = FALSE,
  desc = "From a directed acyclic graph: which variables to adjust for, which paths are open, what each variable is, and which independencies the diagram implies.",
  validated = "dagitty (Textor et al.); checked against DAGitty's published example diagrams.",
  assumptions = "The diagram encodes your assumptions. The software works out their logical consequences; it cannot tell you whether the diagram is right.",
  params = list(p_text("dag", "Diagram (dagitty syntax)", required = TRUE, long = TRUE, help = "Use the diagram editor, or write: dag { A -> X; A -> Y; X -> Y }. Mark a selection variable with S [adjusted]."),
                p_text("exposure", "Exposure", required = TRUE), p_text("outcome", "Outcome", required = TRUE), p_choice("effect", "Effect of interest", c("total", "direct"))),
  fn = function(p, df) {
    a <- dag_analyse(p$dag, p$exposure, p$outcome, p$effect); e <- a$e
    sets <- e$sets
    st <- if (!length(sets)) data.frame(`adjustment set` = "None exists: the effect cannot be identified by covariate adjustment with the observed variables.", check.names = FALSE)
          else data.frame(`adjustment set` = vapply(sets, function(s) if (length(s)) paste(s, collapse = ", ") else "(no adjustment needed)", ""), check.names = FALSE)
    pt <- data.frame(path = e$pth$paths, `open with no adjustment` = ifelse(e$pth$open, "open", "closed"), type = ifelse(!grepl("<-", e$pth$paths), "causal", "not causal"), check.names = FALSE)
    rev <- list(); S <- e$selected
    if (length(S)) {
      g <- e$g; ops <- e$pth_selected$open & !e$pth$open & grepl("<-", e$pth$paths)
      pt$`open in the selected data` <- ifelse(e$pth_selected$open, "open", "closed")
      sep <- function(a, given) { given <- setdiff(given, a); all(vapply(setdiff(S, given), function(s) dagitty::dseparated(g, a, s, given), TRUE)) }
      # A set must remove confounding, and selection must be independent of the outcome (all measures) or of the exposure (odds ratio) given it.
      cand <- unique(lapply(if (p$effect == "total") c(e$sets_all, sets) else sets, function(s) sort(setdiff(as.character(s), S))))
      if (p$effect == "total") cand <- Filter(function(z) dagitty::isAdjustmentSet(e$g_all, z, exposure = p$exposure, outcome = p$outcome), cand)
      y_free <- vapply(cand, function(z) sep(p$outcome, c(p$exposure, z)), TRUE); x_free <- vapply(cand, function(z) sep(p$exposure, c(p$outcome, z)), TRUE)
      said <- paste(S, collapse = " and "); sets <- cand[y_free | x_free]
      if (length(sets)) { y_free <- y_free[y_free | x_free]
        st <- data.frame(`adjustment set` = vapply(sets, function(s) if (length(s)) paste(s, collapse = ", ") else "(no adjustment needed)", ""), check.names = FALSE)
        st$`what the selected data can give` <- ifelse(y_free, "Risks, risk ratios, risk differences and odds ratios within levels of the set", "Odds ratios only, as in a case-control study")
        rev[[1]] <- if (!any(y_free)) finding("warn", "Selection on the outcome", paste0("Being in the data (", said, ") depends on the outcome. With the right adjustment set odds ratios can still be estimated, but risks and risk ratios cannot."))
          else finding("info", "Selection", paste0("With the right adjustment set, being in the data (", said, ") does not bias the comparison."))
      } else { st <- data.frame(`adjustment set` = "None: no set of observed variables removes both confounding and selection bias.", check.names = FALSE)
        rev[[1]] <- finding("issue", "Selection bias", paste0("While the data are restricted by ", said, ", no set of observed variables gives an unbiased comparison. Weighting by the inverse probability of being selected, or a bias analysis for selection, are the usual ways forward.")) }
      if (any(ops)) rev[[length(rev) + 1]] <- finding("warn", "Paths opened by selection", paste0("Looking only at selected people opens: ", paste(arrows(e$pth$paths[ops]), collapse = "; "), "."))
    }
    if (!nrow(pt)) rev[[length(rev) + 1]] <- finding("warn", "Nothing connects the two", paste0("No path links ", p$exposure, " and ", p$outcome, ", so this diagram says that they are unrelated. If ", p$exposure, " may affect ", p$outcome, ", draw an arrow between them."))
    med <- names(a$role)[grepl("mediator", a$role)]; col <- names(a$role)[grepl("collider", a$role)]
    if (length(med) && p$effect == "total") rev[[length(rev) + 1]] <- finding("warn", "Mediators", paste0("Do not adjust for ", paste(med, collapse = ", "), " when estimating the total effect: that removes part of the effect you want."))
    if (length(col)) rev[[length(rev) + 1]] <- finding("warn", "Colliders", paste0("Adjusting for, or selecting on, ", paste(col, collapse = ", "), " can open a non-causal path and create bias."))
    if (!length(sets) && !length(S)) rev[[length(rev) + 1]] <- if (p$outcome %in% dagitty::ancestors(e$g, p$exposure)) finding("issue", "The outcome causes the exposure", paste0("In this diagram ", p$outcome, " comes before ", p$exposure, ", so ", p$exposure, " has no effect on it to estimate. Check the direction of the arrows.")) else finding("issue", "Not identifiable by adjustment", "Unobserved confounding blocks every valid adjustment set. Consider an instrumental variable, a front-door strategy, or a sensitivity analysis.")
    ic <- e$implied; ict <- if (length(ic)) data.frame(`implied independence` = vapply(ic, function(x) paste0(x$X, " is independent of ", x$Y, if (length(x$Z)) paste0(" given ", paste(x$Z, collapse = ", ")) else ""), ""), check.names = FALSE) else NULL
    iv <- Filter(function(x) !any(x$I %in% S), e$instruments)
    r <- res(tbl(st, sprintf("Minimal sufficient adjustment sets for the %s effect of %s on %s", p$effect, p$exposure, p$outcome), if (length(S)) "Any one of these sets is enough, if the diagram is correct. An odds ratio survives selection when the exposure is independent of selection given the outcome and the set (Didelez, Kreiner and Keiding 2010)." else "Any one of these sets is enough, if the diagram is correct."),
        tbl(data.frame(variable = names(a$role), role = unname(a$role)), "Role of each variable"), if (nrow(pt)) tbl(within(pt, path <- arrows(path)), "Paths between exposure and outcome", if (nrow(pt) >= 1000) "Only the first 1,000 paths are listed. The adjustment sets take all of them into account."),
        if (!is.null(ict)) tbl(utils::head(ict, 40), "Testable implications", paste0("If the data clearly contradict one of these, the diagram is wrong somewhere.", if (nrow(ict) > 40) sprintf(" The first 40 of %d are shown.", nrow(ict)))),
        if (length(iv)) tbl(data.frame(instrument = vapply(iv, function(x) x$I, ""), `conditional on` = vapply(iv, function(x) paste(x$Z, collapse = ", "), ""), check.names = FALSE), "Candidate instrumental variables"),
        code = a$code, review = rev)
    r$adjustment_sets <- unname(lapply(sets, function(s) as.list(as.character(s))))
    r
  })

ps_formula <- function(p) sprintf("%s ~ %s", "treat", rhs(p$covs))
causal_prep <- function(p, df, own = NULL) {
  vars <- unique(c(p$treat, p$outcome, p$covs)); tl <- pick_level(df[[p$treat]], p$treated); name_free(setdiff(vars, if (p$treat == "treat") "treat"), c("treat", own))
  use <- df[stats::complete.cases(df[, vars, drop = FALSE]), ]; x <- as.character(use[[p$treat]]); rest <- sort(setdiff(unique(x), tl)); cc <- cc_note(df, vars)
  if (nrow(use) && (!tl %in% x || !length(rest))) fail("Both groups are needed: in the rows that can be used, ", p$treat, " is ", if (length(rest)) paste("never", tl) else paste("always", tl), ".")
  bin <- identical(p$ytype, "binary"); if (bin) zero_one(use[[p$outcome]], p$outcome)
  many <- length(rest) > 1; others <- paste0(paste(utils::head(rest, 5), collapse = ", "), if (length(rest) > 5) sprintf(" and %d more", length(rest) - 5))
  list(vars = vars, cc = cc, tl = tl,
       one_sided = bin && any(tapply(num(use[[p$outcome]]), x == tl, function(v) length(unique(v))) == 1),   # everybody or nobody in a group has the outcome
       note = paste0("Exposed: ", p$treat, " = ", tl, ". Compared with: ", others, if (many) " together", ". ", cc$note),
       pooled = if (many) finding("warn", "More than two groups", sprintf("%s has more than two categories. People with %s are compared with everybody else (%s) as if they were one group. To compare two groups only, leave the others out first: Data, Apply eligibility criteria.", p$treat, tl, others)),
       code = sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nd$treat <- as.integer(as.character(d$%s) == %s)", qv(vars), bt(p$treat), q(tl)))
}
causal_params <- function(...) c(list(p_var("treat", "Exposure or treatment (two groups)"), p_level("treated", "Exposed category", of = "treat"),
  p_var("outcome", "Outcome", kind = "numeric"), p_var("covs", "Confounders to adjust for", multiple = TRUE)), list(...))
causal_assume <- "Exchangeability (no unmeasured confounding given the covariates), positivity (every covariate pattern can receive either exposure), consistency, and a correctly specified model."
one_sided_text <- "In one of the groups everybody or nobody had the outcome"
balance_blocks <- function(obj, title = "Covariate balance") {
  b <- cobalt::bal.tab(obj, un = TRUE, stats = "mean.diffs", binary = "std", abs = FALSE)$Balance
  t <- data.frame(covariate = rownames(b), `standardised difference before` = b$Diff.Un, `after` = b$Diff.Adj, check.names = FALSE)
  if (!is.null(.E$labels_for)) t$covariate <- term_labels(t$covariate, .E$labels_for)$terms
  bad <- t$covariate[abs(t$after) > 0.1 & t$covariate != "distance" & t$covariate != "prop.score"]
  list(block = tbl(t, title, "Standardised mean differences. After adjustment, absolute values below 0.1 are the usual target."),
       plot = plt(cobalt::love.plot(obj, binary = "std", abs = TRUE, thresholds = c(m = .1), colors = PAL[2:1]) + theme_epi(), "Balance before and after"),
       review = if (length(bad)) list(finding("warn", "Residual imbalance", paste0("Standardised differences above 0.1 remain for: ", paste(bad, collapse = ", "), ". Refine the propensity model or adjust for these in the outcome model."))) else list())
}
positivity_finding <- function(ps, treat) {
  ex <- mean(ps < 0.05 | ps > 0.95)
  if (ex > 0.02) finding("warn", "Positivity", sprintf("%.1f%% of people have a propensity score below 0.05 or above 0.95. Some people were almost certain to be exposed or unexposed, so the comparison leans on extrapolation. Ask whether everyone in the target population could really receive either exposure.", 100 * ex))
  else finding("info", "Positivity", "Propensity scores overlap between the groups. Whether everyone could really receive either exposure is still a subject-matter question.")
}

register("causal.match", "Causal", "Propensity score matching", group = "Exposure effect estimation", stochastic = TRUE, pkgs = c("MatchIt", "optmatch", "cobalt", "sandwich", "lmtest"),
  desc = "Matches exposed and unexposed people on the propensity score, checks balance, then estimates the effect in the matched sample.",
  validated = "MatchIt (Ho, Imai, King, Stuart) and cobalt.",
  assumptions = causal_assume,
  params = causal_params(p_choice("method", "Matching", c("nearest", "full", "optimal")), p_num("ratio", "Controls per exposed (nearest, optimal)", 1, min = 1, max = 10),
                         p_num("caliper", "Caliper in SD of the propensity score (optional)", required = FALSE), p_choice("ytype", "Outcome type", c("continuous", "binary"))),
  fn = function(p, df) {
    if (p$method == "optimal" && has(p$caliper)) fail("Optimal matching cannot use a caliper. Choose nearest or full matching, or leave the caliper empty."); if (has(p$caliper) && p$caliper <= 0) fail("The caliper must be above 0.")
    pr <- causal_prep(p, df, c("weights", "subclass", "distance")); if (pr$one_sided) fail(one_sided_text, ", so an odds ratio cannot be estimated. Compare the risks themselves, with Exposure and outcome (2 by 2 table).")
    code <- paste0(pr$code, sprintf("\nm <- matchit(%s, data = d, method = %s%s%s, estimand = \"ATT\")\nmd <- match.data(m)\nfit <- glm(%s ~ treat, data = md, weights = weights, family = %s)\nV <- sandwich::vcovCL(fit, cluster = ~subclass)\nest <- lmtest::coeftest(fit, vcov. = V)",
      ps_formula(p), q(p$method), if (p$method != "full") sprintf(", ratio = %d", as.integer(p$ratio)) else "", if (has(p$caliper)) sprintf(", caliper = %s", p$caliper) else "", bt(p$outcome), if (p$ytype == "binary") "quasibinomial" else "gaussian"))
    e <- run_code(code, df); b <- balance_blocks(e$m)
    r <- e$est["treat", ]; ex <- p$ytype == "binary"; tr <- if (ex) exp else identity
    n <- summary(e$m)$nn; lost <- sum(e$d$treat == 1 & e$m$weights == 0); kept <- sum(e$d$treat == 1) - lost
    short <- p$method != "full" && p$ratio > 1 && any(table(e$md$subclass[e$md$treat == 0]) < p$ratio)
    res(txt(paste(pr$note, if (lost) sprintf("Estimand: average effect in the %d exposed people who could be matched, not in all %d.", kept, kept + lost) else "Estimand: average effect in the exposed (ATT).")),
        tbl(data.frame(` ` = rownames(n), n, check.names = FALSE), "Sample sizes"),
        tbl(data.frame(estimate = if (ex) "Odds ratio" else "Mean difference", value = tr(r[1]), lower = tr(r[1] - 1.96 * r[2]), upper = tr(r[1] + 1.96 * r[2]), p = r[4]), "Effect in the matched sample", "Cluster-robust standard errors on matched sets."),
        b$block, b$plot, code = code, review = c(list(pr$pooled, if (lost) finding("warn", "Exposed people left out", sprintf("%d of %d exposed people found no match and are not in the result. It describes the %d who did, who may differ from the others.", lost, kept + lost, kept)),
          if (short) finding("info", "Fewer controls than asked for", sprintf("Some exposed people got fewer than %d controls, because there were not enough. The weights allow for this.", as.integer(p$ratio)))), b$review, list(positivity_finding(e$m$distance, e$d$treat), missing_finding(pr$cc))))
  })

register("causal.ipw", "Causal", "Inverse probability weighting", group = "Exposure effect estimation", stochastic = TRUE, pkgs = c("WeightIt", "cobalt"),
  desc = "Weights people by the inverse of their probability of the exposure they received, creating a pseudo-population without measured confounding. Fits a marginal structural model.",
  validated = "WeightIt (Greifer). The estimate and its standard error are checked against the formulas of Lunceford and Davidian (2004) worked out by hand.",
  assumptions = causal_assume,
  params = causal_params(p_choice("estimand", "Estimand", c("ATE", "ATT")), p_choice("ytype", "Outcome type", c("continuous", "binary")), p_bool("stabilize", "Stabilised weights", TRUE)),
  fn = function(p, df) {
    pr <- causal_prep(p, df); if (pr$one_sided) fail(one_sided_text, ", so a risk ratio cannot be estimated. Standardisation (g-computation) still gives the risks and their difference.")
    code <- paste0(pr$code, sprintf("\nw <- weightit(%s, data = d, method = \"glm\", estimand = %s, stabilize = %s)\nfit <- glm_weightit(%s ~ treat, data = d, weightit = w, family = %s)   # its standard errors allow for estimated weights\nci <- confint(fit)",
      ps_formula(p), q(p$estimand), if (p$stabilize && p$estimand == "ATE") "TRUE" else "FALSE", bt(p$outcome), if (p$ytype == "binary") "quasibinomial(link = \"log\")" else "gaussian"))
    e <- run_code(code, df); b <- balance_blocks(e$w); ex <- p$ytype == "binary"; tr <- if (ex) exp else identity
    co <- summary(e$fit)$coefficients["treat", ]; w <- e$w$weights
    rev <- c(list(pr$pooled), b$review, list(positivity_finding(e$w$ps, e$d$treat), missing_finding(pr$cc)))
    if (max(w) / mean(w) > 10) rev <- c(list(finding("warn", "Extreme weights", sprintf("The largest weight is %.1f times the average. A few people dominate the estimate; consider truncating weights or another estimand.", max(w) / mean(w)))), rev)
    res(txt(pr$note),
        tbl(data.frame(estimate = if (ex) "Risk ratio" else "Mean difference", value = tr(co[1]), lower = tr(e$ci["treat", 1]), upper = tr(e$ci["treat", 2]), p = co[4]), sprintf("Marginal effect (%s)", p$estimand), "Robust standard errors that allow for the weights being estimated from the data (M-estimation)."),
        tbl(data.frame(statistic = c("Minimum weight", "Mean weight", "Maximum weight", "Effective sample size, exposed", "Effective sample size, unexposed"),
                       value = c(min(w), mean(w), max(w), sum(w[e$d$treat == 1])^2 / sum(w[e$d$treat == 1]^2), sum(w[e$d$treat == 0])^2 / sum(w[e$d$treat == 0]^2))), "Weights"),
        b$block, b$plot, code = code, review = rev)
  })

register("causal.gcomp", "Causal", "G-computation (standardisation)", group = "Exposure effect estimation", pkgs = "marginaleffects",
  desc = "Fits an outcome model, predicts everyone's outcome under exposure and under no exposure, and averages. Gives marginal risks, risk difference and risk ratio.",
  validated = "marginaleffects::avg_predictions and avg_comparisons (delta method).",
  assumptions = causal_assume,
  params = causal_params(p_choice("ytype", "Outcome type", c("binary", "continuous")), p_bool("interact", "Let the exposure effect vary with every confounder", TRUE)),
  fn = function(p, df) {
    pr <- causal_prep(p, df); bin <- p$ytype == "binary"
    f <- if (p$interact) sprintf("%s ~ treat * (%s)", bt(p$outcome), rhs(p$covs)) else sprintf("%s ~ treat + %s", bt(p$outcome), rhs(p$covs))
    code <- paste0(pr$code, sprintf("\nfit <- glm(%s, data = d, family = %s)\nrisks <- avg_predictions(fit, variables = \"treat\", vcov = \"HC3\")\nrd <- avg_comparisons(fit, variables = \"treat\", vcov = \"HC3\")%s", f, if (bin) "binomial" else "gaussian",
                                 if (bin) "\nrr <- avg_comparisons(fit, variables = \"treat\", comparison = \"lnratioavg\", transform = \"exp\", vcov = \"HC3\")" else ""))
    if (bin) code <- paste0(code, "\nrisks$conf.low <- pmax(risks$conf.low, 0); risks$conf.high <- pmin(risks$conf.high, 1)   # a risk lies between 0 and 1")
    e <- run_code(code, df)
    t1 <- data.frame(scenario = c("Everyone unexposed", "Everyone exposed"), `mean outcome` = e$risks$estimate, lower = e$risks$conf.low, upper = e$risks$conf.high, check.names = FALSE)
    t2 <- data.frame(measure = if (bin) "Risk difference" else "Mean difference", estimate = e$rd$estimate, lower = e$rd$conf.low, upper = e$rd$conf.high, p = e$rd$p.value)
    if (bin) t2 <- rbind(t2, data.frame(measure = "Risk ratio", estimate = e$rr$estimate, lower = e$rr$conf.low, upper = e$rr$conf.high, p = e$rr$p.value))
    if (pr$one_sided) { t2[2, 2:5] <- NA; sure <- t1[[2]] < 1e-6 | t1[[2]] > 1 - 1e-6; t1[sure, 3:4] <- NA; t1[sure, 2] <- round(t1[sure, 2]) }
    res(txt(pr$note), tbl(t1, "Standardised outcomes"), tbl(t2, "Marginal effect (average treatment effect)", "Delta method with robust (HC3) standard errors."),
        code = code, review = list(pr$pooled, if (pr$one_sided) finding("warn", "No ratio can be estimated", paste0(one_sided_text, ", so ratios are left blank. The difference is shown, but its interval is too narrow, because it takes the risk in that group as known.")), missing_finding(pr$cc), finding("info", "Model dependence", "G-computation relies on the outcome model being right. Compare with inverse probability weighting or a doubly robust estimate; agreement is reassuring.")))
  })

register("causal.tmle", "Causal", "Doubly robust estimation (TMLE)", group = "Exposure effect estimation", pkgs = "tmle", stochastic = TRUE,
  desc = "Targeted maximum likelihood: combines an outcome model and a propensity model, and is consistent if either is right.",
  validated = "tmle (Gruber and van der Laan) with generalised linear model learners.",
  assumptions = causal_assume,
  params = causal_params(p_choice("ytype", "Outcome type", c("binary", "continuous"))),
  fn = function(p, df) {
    pr <- causal_prep(p, df); bin <- p$ytype == "binary"
    code <- paste0(pr$code, sprintf("\nW <- as.data.frame(model.matrix(~ %s, d)[, -1, drop = FALSE])\nnames(W) <- make.names(names(W))\nfit <- tmle(Y = d$%s, A = d$treat, W = W, family = %s, Q.SL.library = \"SL.glm\", g.SL.library = \"SL.glm\")", rhs(p$covs), bt(p$outcome), q(if (bin) "binomial" else "gaussian")))
    e <- run_code(code, df); es <- e$fit$estimates
    t <- data.frame(measure = if (bin) "Risk difference" else "Mean difference", estimate = es$ATE$psi, lower = es$ATE$CI[1], upper = es$ATE$CI[2], p = es$ATE$pvalue)
    if (bin) t <- rbind(t, data.frame(measure = "Risk ratio", estimate = es$RR$psi, lower = es$RR$CI[1], upper = es$RR$CI[2], p = es$RR$pvalue),
                        data.frame(measure = "Marginal odds ratio", estimate = es$OR$psi, lower = es$OR$CI[1], upper = es$OR$CI[2], p = es$OR$pvalue))
    if (pr$one_sided) t[2:3, 2:5] <- NA
    res(txt(pr$note), tbl(t, "Average treatment effect", "Influence-curve based 95% confidence intervals."),
        code = code, review = list(pr$pooled, if (pr$one_sided) finding("warn", "No ratio can be estimated", paste0(one_sided_text, ", so ratios are left blank. The difference is shown, but its interval is too narrow, because it takes the risk in that group as known.")), positivity_finding(e$fit$g$g1W, e$d$treat), missing_finding(pr$cc)))
  })

register("causal.iv", "Causal", "Instrumental variables (two-stage least squares)", group = "Quasi-experimental designs", pkgs = "ivreg",
  desc = "Uses a variable that affects the exposure but not the outcome except through the exposure, to estimate an effect despite unmeasured confounding.",
  validated = "ivreg (Fox, Kleiber, Zeileis) with weak instrument and Wu-Hausman diagnostics.",
  assumptions = "The instrument is associated with the exposure (relevance), shares no causes with the outcome (independence), and affects the outcome only through the exposure (exclusion). Only relevance can be tested.",
  params = list(p_var("outcome", "Outcome", kind = "numeric"), p_var("exposure", "Exposure", kind = "numeric"), p_var("instruments", "Instruments", multiple = TRUE),
                p_var("covs", "Covariates (optional)", multiple = TRUE, required = FALSE)),
  fn = function(p, df) {
    vars <- c(p$outcome, p$exposure, p$instruments, p$covs); cc <- cc_note(df, vars); cv <- if (has(p$covs)) paste(" +", rhs(p$covs)) else ""
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nfit <- ivreg(%s ~ %s%s | %s%s, data = d)\ns <- summary(fit, diagnostics = TRUE)\nols <- lm(%s ~ %s%s, data = d)", qv(vars), bt(p$outcome), bt(p$exposure), cv, rhs(p$instruments), cv, bt(p$outcome), bt(p$exposure), cv)
    e <- run_code(code, df); m <- e$s$coefficients; ci <- stats::confint(e$fit); dg <- as.data.frame(e$s$diagnostics)
    wk <- dg[grep("Weak", rownames(dg)), "statistic"]
    rev <- list(missing_finding(cc)); if (any(wk < 10)) rev <- c(list(finding("warn", "Weak instrument", sprintf("First-stage F is %.1f. Below about 10 the estimate is biased towards the confounded result and intervals are unreliable.", min(wk)))), rev)
    res(txt(cc$note), tbl(data.frame(term = rownames(m), `IV estimate` = m[, 1], lower = ci[, 1], upper = ci[, 2], p = m[, 4], `ordinary least squares` = stats::coef(e$ols)[rownames(m)], check.names = FALSE), "Two-stage least squares"),
        tbl(data.frame(test = rownames(dg), statistic = dg$statistic, p = dg$`p-value`), "Diagnostics", "Weak instruments: first-stage F. Wu-Hausman: whether the IV and least squares estimates differ. Sargan: overidentification (needs more instruments than exposures)."), code = code, review = rev)
  })

register("causal.did", "Causal", "Difference in differences", group = "Quasi-experimental designs", pkgs = "fixest",
  desc = "Compares the change over time in a group that received an intervention with the change in a group that did not. Two-way fixed effects with clustered errors and an event-study plot.",
  validated = "fixest::feols (Bergé).",
  assumptions = "Parallel trends: without the intervention, both groups would have changed alike. With staggered adoption and varying effects, two-way fixed effects can mislead.",
  params = list(p_var("outcome", "Outcome", kind = "numeric"), p_var("unit", "Unit identifier"), p_var("time", "Time period", kind = "numeric"),
                p_var("treated", "Ever-treated indicator (0/1)", kind = "numeric"), p_num("start", "First period with the intervention"), p_var("covs", "Time-varying covariates (optional)", multiple = TRUE, required = FALSE)),
  fn = function(p, df) {
    vars <- c(p$outcome, p$unit, p$time, p$treated, p$covs); name_free(vars, c("post", "rel"))
    use <- df[stats::complete.cases(df[, vars, drop = FALSE]), ]; if (length(unique(use[[p$treated]])) != 2) fail(p$treated, " must have two values: 1 for units that ever got the intervention and 0 for the others.")
    before <- use[[p$time]][use[[p$time]] < p$start]; if (!length(before) || length(before) == nrow(use)) fail("The data need periods before and after the start. ", p$time, " runs from ", min(use[[p$time]]), " to ", max(use[[p$time]]), ".")
    ref <- max(before) - p$start; cc <- cc_note(df, vars); cv <- if (has(p$covs)) paste(" +", rhs(p$covs)) else ""
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nd$post <- as.integer(d$%s >= %s)\nd$rel <- d$%s - %s\nfit <- feols(%s ~ %s:post%s | %s + %s, data = d, cluster = ~%s)\nes <- feols(%s ~ i(rel, %s, ref = %s)%s | %s + %s, data = d, cluster = ~%s)",
                    qv(vars), bt(p$time), p$start, bt(p$time), p$start, bt(p$outcome), bt(p$treated), cv, bt(p$unit), bt(p$time), bt(p$unit), bt(p$outcome), bt(p$treated), ref, cv, bt(p$unit), bt(p$time), bt(p$unit))
    if (length(unique(before)) > 1) code <- paste0(code, "\npre <- wald(es, keep = \"^rel::-\", print = FALSE)   # all earlier periods tested together")
    e <- run_code(code, df); ct <- fixest::coeftable(e$fit); ci <- stats::confint(e$fit)
    et <- fixest::coeftable(e$es); eci <- stats::confint(e$es); k <- grepl("^rel::", rownames(et))
    ed <- data.frame(period = as.numeric(sub("^rel::(-?[0-9.]+):.*", "\\1", rownames(et)[k])), est = et[k, 1], lower = eci[k, 1], upper = eci[k, 2])
    rev <- list(missing_finding(cc))
    if (is.list(e$pre) && isTRUE(e$pre$p < 0.05)) rev <- c(list(finding("warn", "Parallel trends", sprintf("Taken together, the periods before the intervention differ from the reference period (p %s). The groups may have been diverging already, which would undermine the design. Look at the event study plot.", sub("^([0-9])", "= \\1", fmt_p(e$pre$p))))), rev)
    else if (is.list(e$pre)) rev <- c(rev, list(finding("info", "Parallel trends", sprintf("One test of all periods before the intervention together gives p %s. That does not prove that the trends were parallel: a small study can miss a difference.", sub("^([0-9])", "= \\1", fmt_p(e$pre$p))))))
    res(txt(cc$note), tbl(data.frame(term = rownames(ct), estimate = ct[, 1], lower = ci[, 1], upper = ci[, 2], p = ct[, 4]), "Difference-in-differences estimate", sprintf("Unit and period fixed effects; standard errors clustered by %s.", p$unit)),
        plt(ggplot2::ggplot(rbind(ed, data.frame(period = ref, est = 0, lower = 0, upper = 0)), ggplot2::aes(period, est)) + ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_vline(xintercept = ref / 2, colour = "grey60") +
              ggplot2::geom_pointrange(ggplot2::aes(ymin = lower, ymax = upper), colour = PAL[1]) + ggplot2::labs(x = "Periods relative to the intervention", y = "Difference from the last period before") + theme_epi(), "Event study"),
        code = code, review = rev)
  })

# Reads the time variable of a series, counts the periods, and gives the code that does the same.
its_time <- function(v, name, start) {
  start <- trimws(as.character(start)); x <- "d$%s"
  if (inherits(v, "POSIXt")) { x <- "as.Date(format(d$%s, \"%%Y-%%m-%%d\"))"; tt <- as.Date(format(v, "%Y-%m-%d")) }
  else if (inherits(v, "Date")) tt <- v
  else if (is_text(v)) { s <- trimws(as.character(v))
    if (!anyNA(num(s))) { x <- "as.numeric(as.character(d$%s))"; tt <- num(s) }
    else { short <- all(grepl("^[12][0-9]{3}[-/][0-9]{1,2}$", s)); x <- if (short) "as.Date(paste0(gsub(\"/\", \"-\", d$%s), \"-01\"))" else "as.Date(gsub(\"/\", \"-\", d$%s))"
      tt <- tryCatch(as.Date(gsub("/", "-", if (short) paste0(s, "-01") else s), format = "%Y-%m-%d"), error = function(e) NA); if (anyNA(tt)) fail(name, " holds neither dates nor numbers in every row. Turn it into a date first: Data, Change variable type.") } }
  else tt <- num(v)
  isd <- inherits(tt, "Date"); ym <- !isd && all(tt >= 190001 & tt <= 210012 & tt == round(tt) & tt %% 100 %in% 1:12)   # 201701 for January 2017
  if (isd) { s <- gsub("/", "-", start); s <- paste0(s, if (grepl("^[12][0-9]{3}$", s)) "-01-01" else if (grepl("^[12][0-9]{3}-[0-9]{1,2}$", s)) "-01")
    from <- if (grepl("^[12][0-9]{3}-[0-9]{1,2}-[0-9]{1,2}$", s)) as.Date(s, format = "%Y-%m-%d") else NA; if (is.na(from)) fail("Write the start of the intervention as year, month and day, for example ", format(stats::median(tt)), ".")
  } else { from <- num(start); if (is.na(from)) fail("The start of the intervention must be a number, because ", name, " holds numbers.") }
  if (anyDuplicated(tt)) fail("Some periods appear more than once in ", name, ". This method needs one row per period: add up the rows of a period before you import the data, or keep one group with Data, Apply eligibility criteria.")
  o <- sort(tt); days <- diff(as.numeric(o)); m <- 12 * as.numeric(format(as.Date(if (isd) o else "2000-01-01"), "%Y")) + as.numeric(format(as.Date(if (isd) o else "2000-01-01"), "%m"))
  months <- isd && length(days) && stats::median(days) >= 28 && length(unique(days)) > 1 && any(days %% 7 != 0) && !anyDuplicated(m)     # calendar months, quarters or years
  unit <- if (months) "12 * as.numeric(format(tt, \"%Y\")) + as.numeric(format(tt, \"%m\"))" else if (ym) "12 * (tt %/% 100) + tt %% 100" else "as.numeric(tt)"
  u <- eval(parse(text = unit), list(tt = o)); gap <- diff(u); step <- if (all(gap %% min(gap) == 0)) min(gap) else stats::median(gap)
  if (any(abs(gap / step - round(gap / step)) > 0.25) || any(round(gap / step) < 1)) fail("The periods in ", name, " are not evenly spaced, so a trend per period has no meaning. Use one row per day, week, month, quarter or year.")
  absent <- sum(round(gap / step) - 1); pre <- sum(tt < from); post <- sum(tt >= from)
  if (pre < 3 || post < 3) fail("At least 3 periods before the start and 3 from it on are needed; there are ", pre, " and ", post, ". ", name, " runs from ", format(o[1]), " to ", format(o[length(o)]), ".")
  list(code = sprintf("tt <- %s\nd <- d[order(tt), ]; tt <- sort(tt)\ngap <- diff(%s)\nstep <- if (all(gap %%%% min(gap) == 0)) min(gap) else median(gap)\nd$t <- 1 + cumsum(c(0, round(gap / step)))          # period number, counted from the time variable\nd$level <- as.integer(tt >= %s)\nd$trend <- d$level * (d$t - min(d$t[d$level == 1]))  # 0 in the first period of the intervention\n",
         sprintf(x, bt(name)), unit, if (isd) sprintf("as.Date(%s)", q(format(from))) else start),
       month = if (isd) "format(tt, \"%m\")" else if (ym) "tt %% 100", months = if (isd) length(unique(format(tt, "%m"))) else if (ym) length(unique(tt %% 100)) else 0, absent = absent, pre = pre, post = post, after = tt >= from)
}

register("causal.its", "Causal", "Interrupted time series (segmented regression)", group = "Quasi-experimental designs", pkgs = "nlme",
  desc = "Estimates the change in level and in trend of a series after an intervention, allowing for correlation between neighbouring periods.",
  validated = "nlme::gls: restricted maximum likelihood with first-order autocorrelation and Satterthwaite degrees of freedom, the approach that did best for short series in Turner and others (2021). In simulated series of 24 to 100 periods without any effect, and with a correlation between neighbouring periods of 0 to 0.6, 3% to 9% gave p below 0.05.",
  assumptions = "The pre-intervention trend would have continued unchanged; no other event at the same time; correct handling of seasonality.",
  params = list(p_var("outcome", "Outcome (one value per period)", kind = "numeric"), p_var("time", "Time (date or period number)"), p_text("start", "Intervention starts at (date or period)", required = TRUE),
                p_choice("family", "Model", c("linear", "Poisson (counts)")), p_var("offset", "Population offset (optional, Poisson only)", kind = "numeric", required = FALSE), p_bool("season", "Adjust for month of year", FALSE)),
  fn = function(p, df) {
    pois <- p$family != "linear"; vars <- c(p$outcome, p$time, if (has(p$offset)) p$offset); cc <- cc_note(df, vars); d <- df[stats::complete.cases(df[, vars, drop = FALSE]), ]
    name_free(c(p$outcome, p$offset), c("t", "level", "trend", "month", "z", "v", "off", "fitted", "counterfactual")); if (nrow(d) < 6) fail("Too few periods have a value: ", nrow(d), ".")
    if (has(p$offset) && !pois) fail("A population offset only works in the Poisson model. For the linear model, compute the rate per person first and use that as the outcome.")
    if (has(p$offset) && any(d[[p$offset]] <= 0)) fail("The population must be above 0 in every period."); if (pois && any(d[[p$outcome]] < 0)) fail("Counts cannot be negative. Use the linear model.")
    if (length(unique(d[[p$outcome]])) < 2) fail(p$outcome, " has the same value in every period.")
    w <- its_time(d[[p$time]], p$time, p$start); if (p$season && w$months < 2) fail("Adjusting for month of year needs dates in more than one calendar month.")
    np <- 4 + if (p$season) w$months - 1 else 0; if (nrow(d) < np + 4) fail("There are too few periods (", nrow(d), ") for a model with ", np, " terms.")
    y <- bt(p$outcome); f <- sprintf("%s ~ t + level + trend%s", if (pois) "z" else y, if (p$season) " + month" else "")
    code <- paste0(sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\n", qv(vars)), w$code, if (p$season) sprintf("d$month <- factor(%s)\n", w$month),
      sprintf("# Regression with correlation r between neighbouring periods (AR1); r is chosen by restricted maximum likelihood\nat <- function(r) gls(%s, data = d, correlation = corAR1(r, form = ~ t, fixed = TRUE), method = \"REML\"%s)\nbest <- function() optimize(function(r) as.numeric(logLik(at(r))), c(-0.9, 0.98), maximum = TRUE, tol = 1e-5)$maximum\n", f, if (pois) ", weights = varFixed(~ v)" else ""),
      if (pois) sprintf("d$off <- %s\neta <- predict(glm(%s ~ t + level + trend%s + offset(off), data = d, family = quasipoisson))\nfor (i in 1:100) {                                  # log-linear model: repeat with updated weights until nothing changes\n  mu <- exp(eta); d$z <- eta - d$off + (d$%s - mu) / mu; d$v <- 1 / mu\n  if (i <= 30) rho <- best()\n  fit <- at(rho); old <- eta; eta <- as.numeric(fitted(fit)) + d$off\n  if (settled <- max(abs(eta - old)) < 1e-6) break\n  if (i > 5) eta <- (eta + old) / 2                  # half steps, if it swings to and fro\n}\n", if (has(p$offset)) sprintf("log(d$%s)", bt(p$offset)) else "0", y, if (p$season) " + month" else "", y)
      else "rho <- best(); fit <- at(rho)\n",
      "# Satterthwaite degrees of freedom: they allow for the correlation being estimated\nh <- 0.01; side <- lapply(rho + c(-h, 0, h), at); ll <- sapply(side, logLik)\ninfo <- max(-(ll[1] - 2 * ll[2] + ll[3]) / h^2, 1e-6)\nslope <- (log(diag(vcov(side[[3]]))) - log(diag(vcov(side[[1]])))) / (2 * h)\nfree <- pmax(1, 2 / (2 / (nrow(d) - length(coef(fit))) + slope^2 / info))\nest <- data.frame(b = coef(fit), se = sqrt(diag(vcov(fit))), df = free)\nest$lower <- est$b - qt(0.975, free) * est$se; est$upper <- est$b + qt(0.975, free) * est$se; est$p <- 2 * pt(-abs(est$b / est$se), free)\n",
      "cf <- d; cf$level <- 0; cf$trend <- 0\n", if (pois) "d$fitted <- exp(eta); d$counterfactual <- exp(as.numeric(predict(fit, cf)) + d$off)" else "d$fitted <- as.numeric(fitted(fit)); d$counterfactual <- as.numeric(predict(fit, cf))")
    if (pois && any(tapply(d[[p$outcome]], w$after, sum) == 0)) fail("There are no events at all on one side of the start, so a rate ratio cannot be estimated.")
    e <- run_code(code, df); m <- e$est[c("t", "level", "trend"), ]; tr <- if (pois) exp else identity
    if (pois && !e$settled) fail("The model did not settle on an answer. This happens when most counts are zero. Try longer periods.")
    t1 <- data.frame(term = c("Trend before the intervention (per period)", "Immediate change in level", "Change in trend (per period)"), est = tr(m$b), lower = tr(m$lower), upper = tr(m$upper), p = m$p)
    names(t1)[2] <- if (pois) "rate ratio" else "coefficient"
    d <- e$d; d$x <- e$tt; post <- d$level == 1
    rev <- list(missing_finding(cc)); if (w$pre < 12 || w$post < 12) rev <- c(list(finding("warn", "Few time points", sprintf("%d periods before and %d after. With fewer than about 12 on either side trends are poorly estimated, and only a large change can be found.", w$pre, w$post))), rev)
    if (w$absent) rev <- c(rev, list(finding("warn", "Periods are absent", sprintf("%d %s between the first and the last %s no value. Time is counted correctly across the gap, but a total over the series leaves %s out. Check that they are truly missing and not zero.", w$absent, if (w$absent == 1) "period" else "periods", if (w$absent == 1) "has" else "have", if (w$absent == 1) "it" else "them"))))
    if (e$rho > 0.8) rev <- c(rev, list(finding("warn", "Strong correlation between periods", "Neighbouring periods are so alike that a slow drift and a change after the intervention are hard to tell apart. Limits may still be somewhat too narrow.")))
    res(txt(cc$note), tbl(t1, "Segmented regression", sprintf("The change in level is the gap in the first period of the intervention. Correlation between neighbouring periods: %.2f (estimated; the limits allow for it). Limits use Satterthwaite degrees of freedom.", e$rho)),
        tbl(data.frame(statistic = c("Observed total after the intervention", "Expected without the intervention", "Difference"), value = c(sum(d[[p$outcome]][post]), sum(d$counterfactual[post]), sum(d[[p$outcome]][post]) - sum(d$counterfactual[post]))), "Estimated impact"),
        plt(ggplot2::ggplot(d, ggplot2::aes(x)) + ggplot2::geom_point(ggplot2::aes(y = .data[[p$outcome]]), colour = "grey45", size = 1.2) + ggplot2::geom_line(ggplot2::aes(y = fitted), colour = PAL[1], linewidth = .9) +
              ggplot2::geom_line(data = d[post, ], ggplot2::aes(y = counterfactual), colour = PAL[2], linetype = 2, linewidth = .9) + ggplot2::geom_vline(xintercept = min(d$x[post]), colour = "grey60") +
              ggplot2::labs(x = p$time, y = p$outcome) + theme_epi(), "Observed, fitted (blue) and expected without the intervention (red dashed)", w = 8), code = code, review = rev)
  })

register("causal.mediation", "Causal", "Mediation analysis", group = "Mechanisms", pkgs = "mediation", stochastic = TRUE,
  desc = "Splits a total effect into the part that passes through a mediator (indirect) and the rest (direct).",
  validated = "mediation (Tingley, Yamamoto, Hirose, Keele, Imai); quasi-Bayesian intervals, 1000 simulations.",
  assumptions = "No unmeasured confounding of exposure-outcome, exposure-mediator and mediator-outcome relations, and no mediator-outcome confounder affected by the exposure. These are strong and untestable.",
  params = list(p_var("treat", "Exposure (0/1 or numeric)", kind = "numeric"), p_var("mediator", "Mediator", kind = "numeric"), p_var("outcome", "Outcome", kind = "numeric"),
                p_var("covs", "Confounders", multiple = TRUE, required = FALSE), p_choice("mtype", "Mediator model", c("linear", "logistic")), p_choice("ytype", "Outcome model", c("linear", "logistic")),
                p_bool("interaction", "Allow exposure-mediator interaction", FALSE)),
  fn = function(p, df) {
    vars <- c(p$treat, p$mediator, p$outcome, p$covs); cc <- cc_note(df, vars); x <- df[[p$treat]][stats::complete.cases(df[, vars, drop = FALSE])]; if (length(unique(x)) < 2) fail(p$treat, " has the same value in every row that can be used.")
    if (p$mtype == "logistic") zero_one(df[[p$mediator]], p$mediator); if (p$ytype == "logistic") zero_one(df[[p$outcome]], p$outcome)
    two <- length(unique(x)) == 2; cv <- if (has(p$covs)) paste(" +", rhs(p$covs)) else ""
    fam <- function(x) if (x == "logistic") "binomial" else "gaussian"
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nmed <- glm(%s ~ %s%s, data = d, family = %s)\nout <- glm(%s ~ %s %s %s%s, data = d, family = %s)\nlow <- %s(d$%s); high <- %s   # the two levels of the exposure that are compared\nfit <- mediate(med, out, treat = %s, mediator = %s, control.value = low, treat.value = high, sims = 1000)\ns <- summary(fit)",
                    qv(vars), bt(p$mediator), bt(p$treat), cv, fam(p$mtype), bt(p$outcome), bt(p$treat), if (p$interaction) "*" else "+", bt(p$mediator), cv, fam(p$ytype), if (two) "min" else "mean", bt(p$treat), if (two) sprintf("max(d$%s)", bt(p$treat)) else "low + 1", q(p$treat), q(p$mediator))
    e <- run_code(code, df); s <- e$s
    t <- data.frame(effect = c("Indirect effect (through the mediator)", "Direct effect", "Total effect", "Proportion mediated"),
                    estimate = c(s$d.avg, s$z.avg, s$tau.coef, s$n.avg), lower = c(s$d.avg.ci[1], s$z.avg.ci[1], s$tau.ci[1], s$n.avg.ci[1]), upper = c(s$d.avg.ci[2], s$z.avg.ci[2], s$tau.ci[2], s$n.avg.ci[2]),
                    p = c(s$d.avg.p, s$z.avg.p, s$tau.p, s$n.avg.p))
    res(txt(cc$note), tbl(t, "Effect decomposition", paste0(sprintf("Effects compare %s = %s with %s = %s", p$treat, fmt_n(e$high), p$treat, fmt_n(e$low)), if (!two) " (one unit above the average with the average)", ".", if (p$ytype == "logistic") " They are differences in the probability of the outcome.")), code = code,
        review = list(missing_finding(cc), finding("warn", "Mediator-outcome confounding", "Randomising or adjusting for confounders of the exposure does not protect the mediator-outcome relation. List the common causes of the mediator and the outcome and check that they are in the model.")))
  })

register("causal.evalue", "Causal", "E-value for unmeasured confounding", group = "Sensitivity", pkgs = "epiR", data = FALSE,
  desc = "How strong an unmeasured confounder would have to be, with both exposure and outcome, to fully explain away an observed association.",
  validated = "epiR::epi.evalue; VanderWeele and Ding (2017). Checked against their worked example (RR 3.9 gives 7.26).",
  formula = "E = RR + sqrt(RR x (RR - 1)), for RR above 1 (take 1/RR first if below 1)",
  params = list(p_num("est", "Estimate"), p_num("lower", "Lower confidence limit"), p_num("upper", "Upper confidence limit"),
                p_choice("measure", "Measure", c("risk ratio or rate ratio", "odds ratio (common outcome)", "hazard ratio (common outcome)"))),
  fn = function(p, df) {
    if (any(c(p$est, p$lower, p$upper) <= 0)) fail("Ratios must be above 0. If you have the logarithm of a ratio, turn it back into the ratio first."); if (p$lower > p$est || p$est > p$upper) fail("The estimate must lie between the lower and the upper confidence limit.")
    conv <- switch(p$measure, "risk ratio or rate ratio" = "c(%s, %s, %s)", "odds ratio (common outcome)" = "sqrt(c(%s, %s, %s))", "hazard ratio (common outcome)" = "(1 - 0.5^sqrt(c(%s, %s, %s))) / (1 - 0.5^sqrt(1 / c(%s, %s, %s)))")
    rr <- if (grepl("hazard", p$measure)) sprintf(conv, p$est, p$lower, p$upper, p$est, p$lower, p$upper) else sprintf(conv, p$est, p$lower, p$upper)
    code <- sprintf("rr <- %s\nev <- function(r) { r <- ifelse(r < 1, 1 / r, r); r + sqrt(r * (r - 1)) }\nevalue_estimate <- ev(rr[1])\nlimit <- if (rr[1] >= 1) rr[2] else rr[3]\nevalue_limit <- if ((rr[1] >= 1 && limit <= 1) || (rr[1] < 1 && limit >= 1)) 1 else ev(limit)", rr)
    e <- run_code(code)
    res(tbl(data.frame(` ` = c("Point estimate", "Confidence limit closest to the null"), `risk ratio scale` = c(e$rr[1], e$limit), `E-value` = c(e$evalue_estimate, e$evalue_limit), check.names = FALSE), "E-values",
            if (p$measure != "risk ratio or rate ratio") "The estimate was first converted to an approximate risk ratio (VanderWeele and Ding)." else NULL),
        txt(sprintf("An unmeasured confounder associated with both the exposure and the outcome by a risk ratio of %.2f each, beyond the measured covariates, could explain away the estimate; a weaker one could not. To move the confidence interval to include the null it would need %.2f.", e$evalue_estimate, e$evalue_limit)),
        code = code, review = list(finding("info", "Reading an E-value", "A large E-value does not prove the absence of confounding. Judge it against the strength of known confounders in your field.")))
  })
