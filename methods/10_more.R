# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Further methods, second batch: sampling designs within cohorts, multistate and relative survival,
# synthetic control, staggered difference in differences, self-controlled case series, joinpoint trends,
# networks, maps and cluster detection, population structure, nutrient adjustment, metapopulation models,
# model calibration, stepped wedge analysis, principal components.

# The category that has a set meaning, when the user did not name it. It is never guessed from the order of the categories.
known_level <- function(v, chosen, pattern, what) {
  if (has(chosen)) return(as.character(chosen)); u <- unique(as.character(stats::na.omit(v))); hit <- u[grepl(pattern, trimws(u), ignore.case = TRUE)]
  if (length(hit) != 1) fail("Choose the category that means ", what, ". It cannot be told from the values, which are ", paste(utils::head(u, 6), collapse = ", "), "."); hit
}

# ---------- designs within a cohort ----------
register("surv.casecohort", "Survival", "Case-cohort analysis", group = "Sampling within a cohort", pkgs = "survival",
  desc = "Cox regression when covariates were measured only on a random subcohort plus all cases. Give the full cohort size so the sampling is accounted for.",
  validated = "survival::cch (Therneau, Lumley), Prentice, Self-Prentice and Lin-Ying estimators.",
  assumptions = "The subcohort is a simple random sample of the full cohort, and every case is included.",
  params = c(surv_params, list(p_var("preds", "Predictors", multiple = TRUE), p_var("subcohort", "In the subcohort (yes/no)"), p_level("sub_level", "Category that means in the subcohort", of = "subcohort"),
             p_var("id", "Person identifier"), p_num("size", "Size of the full cohort", min = 1), p_choice("method", "Estimator", c("LinYing", "Prentice", "SelfPrentice")))),
  fn = function(p, df) {
    vars <- c(p$time, p$event, unlist(p$preds), p$subcohort, p$id); sl <- pick_level(df[[p$subcohort]], p$sub_level)
    ev <- as.character(df[[p$event]]) == (if (is.numeric(df[[p$event]]) && all(stats::na.omit(df[[p$event]]) %in% 0:1) && !has(p$event_level)) "1" else pick_level(df[[p$event]], p$event_level))
    out <- !is.na(ev) & !ev & !is.na(df[[p$subcohort]]) & as.character(df[[p$subcohort]]) != sl   # not in the design: neither a case nor in the subcohort
    cc <- cc_note(df[!out, , drop = FALSE], vars); blank <- sum(!stats::complete.cases(df[out, vars, drop = FALSE]))
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nd$.sub <- as.character(d$%s) == %s\nd$.ev <- %s\nd <- d[d$.sub | d$.ev == 1, ]\nfit <- cch(Surv(%s, .ev) ~ %s, data = d, subcoh = ~.sub, id = ~%s, cohort.size = %d, method = %s)\ns <- summary(fit)",
                    qv(vars), bt(p$subcohort), q(sl), sub("^Surv\\([^,]*, ", "", sub("\\)$", "", surv_lhs(p, df))), bt(p$time), rhs(p$preds), bt(p$id), as.integer(p$size), q(p$method))
    e <- run_code(code, df); co <- e$s$coefficients; if (is.null(dim(co))) co <- t(co)
    t <- data.frame(term = names(e$fit$coefficients) %||% rownames(co) %||% unlist(p$preds)[seq_len(nrow(co))], `hazard ratio` = exp(co[, 1]), lower = exp(co[, 1] - 1.96 * co[, 2]), upper = exp(co[, 1] + 1.96 * co[, 2]), p = co[, 4], check.names = FALSE)
    res(txt(c(cc$note, if (any(out)) sprintf("%d other rows are people outside the subcohort without the event. The design does not use them.", sum(out)))), tbl(t, "Hazard ratios"), tbl(data.frame(statistic = c("Full cohort", "Subcohort members analysed", "Cases analysed", "Cases outside the subcohort"),
        value = c(as.integer(p$size), sum(e$d$.sub), sum(e$d$.ev), sum(e$d$.ev == 1 & !e$d$.sub))), "Design"), code = code,
        review = list(missing_finding(cc), if (blank) finding("info", "Missing by design", sprintf("%d people outside the subcohort without the event have empty values. That is how a case-cohort study works, and nothing needs to be filled in.", blank))))
  })

register("surv.ncc", "Survival", "Nested case-control study", group = "Sampling within a cohort", pkgs = c("Epi", "survival"), stochastic = TRUE,
  desc = "Draws controls for each case from the people still at risk when the case occurred, then analyses the matched sets with conditional logistic regression. Compares the result with the full cohort.",
  validated = "Epi::ccwc (Carstensen and others) for incidence density sampling; conditional logistic regression (survival::coxph, exact method, as survival::clogit does) for the analysis.",
  assumptions = "Controls are sampled at random from the risk set of each case; a person can be a control for several cases and later become a case.",
  params = c(surv_params, list(p_var("preds", "Exposures and covariates", multiple = TRUE), p_num("controls", "Controls per case", 2, min = 1, max = 20), p_var("match", "Match on (optional)", kind = "categorical", multiple = TRUE, required = FALSE))),
  fn = function(p, df) {
    vars <- c(p$time, p$event, unlist(p$preds), unlist(p$match)); cc <- cc_note(df, vars)
    mt <- unlist(p$match); mcode <- if (length(mt)) paste0(sprintf("\nd$.m%d <- as.integer(factor(d$%s))", seq_along(mt), bt(mt)), collapse = "") else ""
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nd$.ev <- %s%s\nsets <- ccwc(exit = %s, fail = .ev, controls = %d, match = %s, data = d, silent = TRUE)\nsets <- cbind(sets, d[sets$Map, %s, drop = FALSE])\n# conditional logistic regression, written as the stratified Cox model that survival::clogit fits\nsets$.one <- 1\nfit <- coxph(Surv(.one, Fail) ~ %s + strata(Set), data = sets, method = \"exact\")\nfull <- coxph(Surv(%s, .ev) ~ %s%s, data = d)",
                    qv(vars), sub("^Surv\\([^,]*, ", "", sub("\\)$", "", surv_lhs(p, df))), mcode, bt(p$time), as.integer(p$controls),
                    if (length(mt)) sprintf("list(%s)", paste0(".m", seq_along(mt), collapse = ", ")) else "list()", qv(unlist(p$preds)),
                    rhs(p$preds), bt(p$time), rhs(p$preds), if (length(mt)) sprintf(" + strata(%s)", paste(bt(mt), collapse = ", ")) else "")
    e <- run_code(code, df)
    one <- function(f, lab) { s <- summary(f)$coefficients; data.frame(analysis = lab, term = rownames(s), `hazard ratio` = exp(s[, 1]), lower = exp(s[, 1] - 1.96 * s[, 3]), upper = exp(s[, 1] + 1.96 * s[, 3]), p = s[, 5], check.names = FALSE) }
    res(txt(cc$note), tbl(rbind(one(e$fit, "Nested case-control"), one(e$full, "Full cohort")), "Hazard ratios", "The nested study estimates the same hazard ratio as the full cohort, with wider intervals."),
        tbl(data.frame(statistic = c("People in the cohort", "Cases", "Matched sets", "Rows in the nested study", "Distinct people in the nested study"), value = c(nrow(e$d), sum(e$d$.ev), length(unique(e$sets$Set)), nrow(e$sets), length(unique(e$sets$Map)))), "Design"),
        code = code, review = list(missing_finding(cc), finding("info", "Efficiency", sprintf("With %d controls per case the nested study has about %d%% of the full cohort's precision for a rare exposure effect near no effect.", as.integer(p$controls), round(100 * p$controls / (p$controls + 1))))))
  })

# ---------- multistate and relative survival ----------
register("surv.multistate", "Survival", "Multistate model (probability in each state)", group = "Several event types", pkgs = "survival",
  desc = "For people who can move between states, such as well, ill and dead, estimates the probability of being in each state over time (Aalen-Johansen) and the average time spent in each.",
  validated = "survival::survfit with a multi-level event (Therneau), the Aalen-Johansen estimator.",
  assumptions = "Censoring is unrelated to the next transition. With one row per person this is the competing risks setting; give start and stop times and an identifier for people who pass through several states.",
  params = list(p_var("time", "Time (or stop time)", kind = "numeric"), p_var("state", "State entered at that time (the censoring category first)"), p_level("censor", "Category that means censored", of = "state"),
                p_var("start", "Start time (optional, for several rows per person)", kind = "numeric", required = FALSE), p_var("id", "Person identifier (needed with start times)", required = FALSE),
                p_var("group", "Compare groups (optional)", kind = "categorical", required = FALSE), p_text("times", "Report at these times (comma separated)")),
  fn = function(p, df) {
    vars <- c(p$time, p$state, p$start, p$id, p$group); cc <- cc_note(df, vars); cz <- known_level(df[[p$state]], p$censor, "^(cens.*|0|none|no event)$", "censored")
    if (has(p$start) && !has(p$id)) fail("Give the person identifier when rows have start times.")
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nd$.state <- relevel(factor(d$%s), ref = %s)\nfit <- survfit(Surv(%s%s, .state) ~ %s, data = d%s)",
                    qv(vars), bt(p$state), q(cz), if (has(p$start)) paste0(bt(p$start), ", ") else "", bt(p$time), if (has(p$group)) bt(p$group) else "1", if (has(p$id)) sprintf(", id = %s", bt(p$id)) else "")
    e <- run_code(code, df); f <- e$fit; st <- f$states; st[st == "(s0)"] <- "initial state"
    tt <- if (has(p$times)) sort(unique(typed_nums(p$times, "Times"))) else stats::quantile(f$time, c(.25, .5, .75), names = FALSE)
    s <- summary(f, times = tt, extend = TRUE); gl <- if (is.null(s$strata)) rep("all", length(s$time)) else sub("^[^=]*=", "", as.character(s$strata))
    pr <- do.call(rbind, lapply(seq_along(st), function(j) data.frame(group = gl, time = s$time, state = st[j], probability = s$pstate[, j], lower = s$lower[, j], upper = s$upper[, j], se = s$std.err[, j])))
    flat <- pr$se == 0; pr$lower[flat] <- pr$upper[flat] <- NA; pr$se <- NULL   # survfit gives 0 to 0 there
    end <- if (has(p$group)) tapply(e$d[[p$time]], as.character(e$d[[p$group]]), max) else c(all = max(e$d[[p$time]])); late <- pr$time > end[trimws(pr$group)]
    if (all(late)) fail("None of the requested times falls within the follow-up, which ends at ", fmt_n(max(end)), ".")
    past <- unique(pr[late, c("group", "time")]); pr <- pr[!late, ]
    sj <- summary(f)$table; soj <- data.frame(group_state = sub("(s0)", "initial state", rownames(sj), fixed = TRUE), `mean time in state` = sj[, grep("rmean", colnames(sj))[1]], check.names = FALSE)
    gs <- if (is.null(f$strata)) rep("all", length(f$time)) else sub("^[^=]*=", "", rep(names(f$strata), f$strata))
    pd <- do.call(rbind, lapply(seq_along(st), function(j) data.frame(time = f$time, p = f$pstate[, j], state = st[j], group = gs)))
    res(txt(c(cc$note, sprintf("Censored: %s = %s.", p$state, cz))), tbl(pr[order(pr$group, pr$time), ], "Probability of being in each state",
          c(if (any(flat[!late])) "No limits are given where the estimate is exactly 0 or 1, because the method has no standard error there.",
            if (nrow(past)) sprintf("Left out, because nobody was followed that long: %s.", paste(sprintf("%s%s", if (has(p$group)) paste0(past$group, " at ") else "", fmt_n(past$time)), collapse = ", ")))),
        tbl(soj, "Mean time spent in each state", sprintf("Up to time %s, the longest follow-up.", fmt_n(max(end)))),
        plt(ggplot2::ggplot(pd, ggplot2::aes(time, p, colour = state, linetype = group)) + ggplot2::geom_step(linewidth = 0.8) + ggplot2::scale_colour_manual(values = PAL) + ggplot2::labs(x = "Time", y = "Probability in state", colour = "State", linetype = "Group") + theme_epi(), "State occupation probabilities", w = 8),
        code = code, review = list(missing_finding(cc)))
  })

register("surv.relative", "Survival", "Relative and net survival", group = "Population comparison", pkgs = c("relsurv", "survival"),
  desc = "Survival of patients compared with what people of the same age, sex and calendar year would be expected to have in the general population. Net survival is survival if the disease were the only cause of death.",
  validated = "relsurv::rs.surv (Pohar Perme, Stare, Estève 2012; Ederer II for comparison). Life tables: survival::survexp.us (United States) and relsurv::slopop (Slovenia).",
  assumptions = "The life table describes the mortality these patients would have had without the disease. Use a life table from the patients' own country and period; the two built-in ones are for teaching unless your patients are from those populations.",
  params = list(p_var("time", "Follow-up time in days", kind = "numeric"), p_var("event", "Death from any cause"), p_level("event_level", "Category that means died", of = "event"), p_var("age", "Age at diagnosis in years", kind = "numeric"),
                p_var("sex", "Sex"), p_level("male", "Category that means male", of = "sex"), p_var("date", "Date of diagnosis"), p_choice("table", "Population life table", c("Slovenia (relsurv::slopop)", "United States (survival::survexp.us)")),
                p_text("years", "Report at these years since diagnosis", "1, 5, 10")),
  fn = function(p, df) {
    vars <- c(p$time, p$event, p$age, p$sex, p$date); cc <- cc_note(df, vars); ml <- known_level(df[[p$sex]], p$male, "^(m|male|males|man|men|boy|boys)$", "male"); us <- grepl("United", p$table)
    if (length(unique(stats::na.omit(as.character(df[[p$sex]])))) > 2) fail(p$sex, " has more than two categories. The life tables hold only men and women, so leave the other rows out first.")
    old <- sum(df[[p$age]] > 120 | df[[p$age]] < 0, na.rm = TRUE); if (old) fail(old, " ages are below 0 or above 120. Give age at diagnosis in years, not in days or months.")
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nd$.sex <- ifelse(as.character(d$%s) == %s, %s)\nd$.dx <- as.Date(as.character(d$%s))\nd$.ev <- %s\nnet <- rs.surv(Surv(%s, .ev) ~ 1, data = d, ratetable = %s, rmap = list(age = %s * 365.241, sex = .sex, year = .dx), method = \"pohar-perme\")\nrel <- rs.surv(Surv(%s, .ev) ~ 1, data = d, ratetable = %s, rmap = list(age = %s * 365.241, sex = .sex, year = .dx), method = \"ederer2\")\nobs <- survfit(Surv(%s, .ev) ~ 1, data = d)",
                    qv(vars), bt(p$sex), q(ml), if (us) "\"male\", \"female\"" else "1, 2", bt(p$date), sub("^Surv\\([^,]*, ", "", sub("\\)$", "", surv_lhs(p, df))), bt(p$time), if (us) "survival::survexp.us" else "relsurv::slopop", bt(p$age),
                    bt(p$time), if (us) "survival::survexp.us" else "relsurv::slopop", bt(p$age), bt(p$time))
    e <- run_code(code, df); asked <- sort(unique(typed_nums(p$years, "Years"))); end <- max(e$d[[p$time]]) / 365.241; yrs <- asked[asked <= end]
    if (!length(yrs)) fail("None of the requested years falls within the follow-up, which ends after ", fmt_n(end, 1), " years.")
    at <- function(f) summary(f, times = yrs * 365.241, extend = TRUE)
    n <- at(e$net); r <- at(e$rel); o <- at(e$obs)
    t <- data.frame(years = yrs, `observed survival` = o$surv, `net survival (Pohar Perme)` = n$surv, lower = n$lower, upper = n$upper, `relative survival (Ederer II)` = r$surv, check.names = FALSE)
    pd <- rbind(data.frame(years = e$net$time / 365.241, s = e$net$surv, what = "Net survival"), data.frame(years = e$obs$time / 365.241, s = e$obs$surv, what = "Observed survival"))
    res(txt(c(cc$note, sprintf("Male: %s = %s.", p$sex, ml))), tbl(t, "Survival since diagnosis", if (length(yrs) < length(asked)) sprintf("Follow-up ends after %s years, so nothing is shown for %s.", fmt_n(end, 1), paste(setdiff(asked, yrs), collapse = ", "))),
        plt(ggplot2::ggplot(pd, ggplot2::aes(years, s, colour = what)) + ggplot2::geom_step(linewidth = 0.8) + ggplot2::scale_colour_manual(values = PAL[1:2]) + ggplot2::labs(x = "Years since diagnosis", y = "Survival", colour = NULL) + ggplot2::coord_cartesian(ylim = c(0, NA)) + theme_epi(), "Observed and net survival"),
        code = code, review = list(missing_finding(cc), finding("info", "Choice of life table", "The result is only as good as the match between the life table and your patients. A table from another country or period can bias net survival in either direction.")))
  })

# ---------- quasi-experiments ----------
register("causal.synth", "Causal", "Synthetic control", group = "Quasi-experimental designs", pkgs = "Synth",
  desc = "When one unit, such as a region, received an intervention, builds a weighted mix of untreated units that tracked it beforehand, and reads the effect as the gap between the two afterwards.",
  validated = "Synth (Abadie, Diamond, Hainmueller 2011).",
  assumptions = "The untreated units were not affected by the intervention, and a weighted mix of them can reproduce the treated unit before the intervention. A poor fit beforehand makes the gap afterwards meaningless.",
  params = list(p_var("outcome", "Outcome", kind = "numeric"), p_var("unit", "Unit (for example region)"), p_level("treated", "Treated unit", of = "unit"), p_var("time", "Time period", kind = "numeric"), p_num("start", "First period of the intervention"),
                p_var("preds", "Predictors of the outcome (averaged over the period before)", kind = "numeric", multiple = TRUE, required = FALSE), p_text("exclude", "Units to leave out of the comparison pool (comma separated)")),
  fn = function(p, df) {
    tr <- pick_level(df[[p$unit]], p$treated); ex <- if (has(p$exclude)) trimws(strsplit(p$exclude, ",")[[1]]) else character()
    code <- sprintf("d <- df[!is.na(df$%s) & !(as.character(df$%s) %%in%% %s), ]\nd$.name <- as.character(d$%s); d$.id <- as.numeric(factor(d$.name))\npre <- sort(unique(d$%s[d$%s < %s])); all_t <- sort(unique(d$%s))\ntreated_id <- d$.id[d$.name == %s][1]\ninvisible(capture.output(prep <- dataprep(foo = as.data.frame(d), predictors = %s, predictors.op = \"mean\", special.predictors = lapply(pre[unique(round(seq(1, length(pre), length.out = min(3, length(pre)))))], function(t) list(%s, t, \"mean\")), dependent = %s, unit.variable = \".id\", unit.names.variable = \".name\", time.variable = %s, treatment.identifier = treated_id, controls.identifier = setdiff(unique(d$.id), treated_id), time.predictors.prior = pre, time.optimize.ssr = pre, time.plot = all_t)))\ninvisible(capture.output(fit <- synth(prep, verbose = FALSE)))\nsynthetic <- as.numeric(prep$Y0plot %%*%% fit$solution.w)",
                    bt(p$outcome), bt(p$unit), qv(ex), bt(p$unit), bt(p$time), bt(p$time), p$start, bt(p$time), q(tr), if (length(p$preds)) qv(unlist(p$preds)) else "NULL", q(p$outcome), q(p$outcome), q(p$time))
    e <- run_code(code, df); w <- data.frame(unit = e$prep$names.and.numbers$unit.names[match(as.numeric(rownames(e$fit$solution.w)), e$prep$names.and.numbers$unit.numbers)], weight = as.numeric(e$fit$solution.w))
    w <- w[order(-w$weight), ]; path <- data.frame(time = e$all_t, treated = as.numeric(e$prep$Y1plot), synthetic = e$synthetic); path$gap <- path$treated - path$synthetic; post <- path$time >= p$start
    rmspe_pre <- sqrt(mean(path$gap[!post]^2)); rmspe_post <- sqrt(mean(path$gap[post]^2))
    pd <- rbind(data.frame(time = path$time, value = path$treated, series = tr), data.frame(time = path$time, value = path$synthetic, series = "Synthetic control"))
    res(tbl(data.frame(quantity = c("Mean gap after the intervention (treated minus synthetic)", "Fit before: root mean squared error", "After: root mean squared error", "Ratio after to before"), value = c(mean(path$gap[post]), rmspe_pre, rmspe_post, rmspe_post / rmspe_pre)), "Effect"),
        tbl(w[w$weight > 0.001, ], "Units making up the synthetic control"),
        plt(ggplot2::ggplot(pd, ggplot2::aes(time, value, colour = series)) + ggplot2::geom_line(linewidth = 0.8) + ggplot2::geom_vline(xintercept = p$start, linetype = 2) + ggplot2::scale_colour_manual(values = PAL[1:2]) + ggplot2::labs(x = p$time, y = p$outcome, colour = NULL) + theme_epi(), "Treated unit and its synthetic control", w = 8),
        tbl(path[post, ], "Gap in each period after the intervention"), code = code,
        review = list(if (rmspe_pre > 0.1 * abs(mean(path$treated[!post]))) finding("warn", "Poor fit before the intervention", "The synthetic control does not track the treated unit closely beforehand, so the gap afterwards is not a credible effect."),
                      finding("info", "Uncertainty", "There is no standard error. The usual check is a placebo study: repeat the analysis pretending each untreated unit was treated, and see whether the real gap stands out.")))
  })

register("causal.did_staggered", "Causal", "Difference in differences with staggered adoption", group = "Quasi-experimental designs", pkgs = "did", stochastic = TRUE,
  desc = "When groups start treatment at different times, the usual two-way fixed effects model can mislead. This estimates the effect for each starting group and period, then averages them properly.",
  validated = "did::att_gt and aggte (Callaway and Sant'Anna 2021), doubly robust estimator.",
  assumptions = "Parallel trends between each treated group and the comparison group, conditional on covariates; no anticipation; treatment is not reversed once started.",
  params = list(p_var("outcome", "Outcome", kind = "numeric"), p_var("unit", "Unit identifier", kind = "numeric"), p_var("time", "Time period", kind = "numeric"), p_var("first", "Period when the unit was first treated (0 if never)", kind = "numeric", help = "Write 0 for units that were never treated. A unit with an empty value here is left out, not taken as never treated."),
                p_var("covs", "Covariates (optional)", multiple = TRUE, required = FALSE), p_choice("control", "Comparison group", c("nevertreated", "notyettreated"))),
  fn = function(p, df) {
    code <- sprintf("fit <- att_gt(yname = %s, tname = %s, idname = %s, gname = %s, xformla = %s, data = as.data.frame(df), control_group = %s, bstrap = TRUE, biters = 1000)\noverall <- aggte(fit, type = \"simple\")\nevent <- aggte(fit, type = \"dynamic\")\nby_group <- aggte(fit, type = \"group\")\nunits <- c(total = length(unique(df$%s)), used = fit$n)",
                    q(p$outcome), q(p$time), q(p$unit), q(p$first), if (length(p$covs)) paste("~", rhs(p$covs)) else "~1", q(p$control), bt(p$unit))
    e <- run_code(code, df); o <- e$overall; ev <- e$event; g <- e$by_group
    first <- df[[p$first]]; tm <- range(df[[p$time]], na.rm = TRUE); blank <- length(unique(df[[p$unit]][is.na(first)])); gaps <- length(unique(df[[p$unit]][!stats::complete.cases(df[, c(p$outcome, p$unit, p$time, p$first, unlist(p$covs))])]))
    never <- any(first == 0 | first > tm[2], na.rm = TRUE); gone <- setdiff(sort(unique(first[!is.na(first) & first > 0 & first <= tm[2]])), g$egt)
    evd <- data.frame(`periods since treatment` = ev$egt, effect = ev$att.egt, lower = ev$att.egt - ev$crit.val.egt * ev$se.egt, upper = ev$att.egt + ev$crit.val.egt * ev$se.egt, check.names = FALSE)
    pre <- evd[evd[[1]] < 0, ]; names(evd)[1] <- "k"
    res(tbl(data.frame(estimate = "Average effect on the treated", effect = o$overall.att, SE = o$overall.se, lower = o$overall.att - 1.96 * o$overall.se, upper = o$overall.att + 1.96 * o$overall.se), "Overall effect", sprintf("%d of %d units were used.", e$units[["used"]], e$units[["total"]])),
        tbl(data.frame(`first treated in` = g$egt, effect = g$att.egt, SE = g$se.egt, check.names = FALSE), "Effect by starting group", if (length(gone)) sprintf("No effect could be estimated for units first treated in %s: they were treated from the first period on, or no comparison group was left.", paste(gone, collapse = ", "))),
        plt(ggplot2::ggplot(evd, ggplot2::aes(k, effect)) + ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_vline(xintercept = -0.5, colour = "#9aa3ad") + ggplot2::geom_errorbar(ggplot2::aes(ymin = lower, ymax = upper), width = 0.15, colour = PAL[1]) + ggplot2::geom_point(colour = PAL[1], size = 2.5) +
              ggplot2::labs(x = "Periods since treatment started", y = "Effect") + theme_epi(), "Event study (simultaneous 95% bands)"),
        tbl(data.frame(statistic = "Pre-test of parallel trends, p", value = fmt_p(e$fit$Wpval)), "Check"), code = code,
        review = list(if (gaps) finding(if (gaps > 0.1 * e$units[["total"]]) "warn" else "info", "Units lost to missing values", sprintf("%d of %d units miss a value in at least one period. The method needs every period of a unit, so it leaves out the whole unit and not only the empty row.%s", gaps, e$units[["total"]], if (blank) sprintf(" For %d of them the period of first treatment is empty. If they were never treated, write 0 there.", blank) else "")),
                      if (p$control == "nevertreated" && !never) finding("warn", "There is no never treated group", "You chose units that were never treated as the comparison, but there are none. The group treated last stood in for them, and the periods after it started were left out. Check that never treated units have 0, or choose the units not yet treated."),
                      if (!is.null(e$fit$Wpval) && !is.na(e$fit$Wpval) && e$fit$Wpval < 0.05) finding("warn", "Trends differed before treatment", "The pre-test rejects parallel trends before treatment, which undermines the design."),
                      if (nrow(pre) && any(pre$lower > 0 | pre$upper < 0)) finding("warn", "Effects before treatment", "Some estimates before treatment started exclude zero. That suggests anticipation or diverging trends.")))
  })

# ---------- pharmacoepidemiology ----------
register("pharm.sccs", "Clinical", "Self-controlled case series", group = "Pharmacoepidemiology", pkgs = "SCCS",
  desc = "Uses only people who had the event, and compares how often it happened in a risk window after an exposure, such as a vaccine, with the rest of their own observation time. Fixed characteristics of a person cancel out.",
  validated = "SCCS::standardsccs (Farrington, Whitaker, Ghebremichael Weldeselassie).",
  assumptions = "The event does not change later exposure or end observation; events are rare or independent recurrences. Age is adjusted for only if you give age groups. When both the exposure and the event depend on age, as with childhood vaccines, leave age out only with good reason.",
  params = list(p_var("id", "Person identifier"), p_var("start", "Start of observation (age in days)", kind = "numeric"), p_var("end", "End of observation (age in days)", kind = "numeric"), p_var("event", "Age at event (days)", kind = "numeric"),
                p_var("exposure", "Age at exposure (days)", kind = "numeric"), p_text("windows", "Risk windows: days after exposure when each starts (comma separated)", "0, 15", required = TRUE), p_num("last", "Last day of the final risk window", 42, min = 0),
                p_text("agecuts", "Age group cut points in days (optional)", help = "For example 427, 488, 549 for groups that change at 14, 16 and 18 months. Leave empty for no adjustment for age.")),
  fn = function(p, df) {
    ws <- typed_nums(p$windows, "Risk windows"); if (is.unsorted(ws, strictly = TRUE)) fail("Risk window starts must be increasing numbers.")
    if (p$last < max(ws)) fail("The last day of the final risk window (", p$last, ") comes before that window starts (", max(ws), ").")
    ag <- if (has(p$agecuts)) typed_nums(p$agecuts, "Age group cut points"); if (length(ag) && is.unsorted(ag, strictly = TRUE)) fail("Age group cut points must be increasing numbers.")
    code <- sprintf("d <- as.data.frame(df)\nfit <- standardsccs(event ~ %s%s, indiv = %s, astart = %s, aend = %s, aevent = %s, adrug = %s, aedrug = %s + %s, expogrp = c(%s)%s, data = d)",
                    bt(p$exposure), if (length(ag)) " + age" else "", bt(p$id), bt(p$start), bt(p$end), bt(p$event), bt(p$exposure), bt(p$exposure), p$last, paste(ws, collapse = ", "), if (length(ag)) sprintf(", agegrp = c(%s)", paste(ag, collapse = ", ")) else "")
    e <- run_code(code, df); ci <- e$fit$conf.int; co <- e$fit$coefficients; k <- seq_along(ws); ends <- c(ws[-1] - 1, p$last)
    use <- e$d[stats::complete.cases(e$d[, c(p$id, p$start, p$end, p$event)]), ]; seen <- !is.na(use[[p$exposure]])   # a person who was never exposed still informs the age groups
    t <- data.frame(`risk window (days after exposure)` = sprintf("%s to %s", ws, ends), `relative incidence` = ci[k, 1], lower = ci[k, 3], upper = ci[k, 4], p = co[k, 5], check.names = FALSE)
    res(tbl(t, "Relative incidence in each risk window", c("Compared with the same people's time outside the risk windows.", if (length(ag)) sprintf("Adjusted for age in groups that change at %s days.", paste(ag, collapse = ", ")) else "Not adjusted for age.")),
        tbl(data.frame(statistic = c("People with the event", "Of them with an exposure date", "Events"), value = c(length(unique(use[[p$id]])), length(unique(use[[p$id]][seen])), e$fit$nevent)), "Data"), code = code,
        review = list(missing_finding(cc_note(df, c(p$id, p$start, p$end, p$event))), if (any(!seen)) finding("info", "Missing exposure dates", sprintf("%d rows have no age at exposure. These people are taken as never exposed: they inform the age groups, but not the relative incidence directly.", sum(!seen))),
                      if (!length(ag)) finding("warn", "Age is not adjusted for", "If both the exposure and the event become more or less common with age, the relative incidence is biased. Give age groups unless the observation time is short."), finding("info", "Check the key assumption", "If having the event makes later exposure less likely, as when a vaccine is postponed after an illness, the method is biased. A pre-exposure window is the usual check.")))
  })

# ---------- trends ----------
register("cancer.joinpoint", "Burden", "Joinpoint trend analysis", group = "Cancer epidemiology", stochastic = TRUE, pkgs = "segmented",
  desc = "Finds the years where the trend in a rate changes, and gives the annual percent change in each stretch.",
  validated = "segmented (Muggeo 2003) applied to a log-linear Poisson model. This is the same idea as the National Cancer Institute's Joinpoint program but not the same algorithm, so change points can differ slightly.",
  assumptions = "Within each stretch the rate changes by a constant percentage per year. The number of change points is chosen by you; compare the fit with fewer or more.",
  params = list(p_var("year", "Year", kind = "numeric"), p_var("cases", "Cases", kind = "numeric"), p_var("pop", "Population or person-years", kind = "numeric"), p_num("joins", "Number of change points", 1, min = 0, max = 4), p_num("per", "Rates per", 100000, min = 1)),
  fn = function(p, df) {
    k <- as.integer(p$joins)
    code <- sprintf("d <- df[complete.cases(df[, %s]), ]\nd <- aggregate(cbind(cases = d$%s, pop = d$%s) ~ year, data = data.frame(year = d$%s), FUN = sum)\nbase <- glm(cases ~ year + offset(log(pop)), family = quasipoisson(), data = d)%s",
                    qv(c(p$year, p$cases, p$pop)), bt(p$cases), bt(p$pop), bt(p$year), if (k > 0) sprintf("\nfit <- segmented(base, seg.Z = ~year, npsi = %d)\nsl <- slope(fit)$year\nbreaks <- confint(fit)", k) else "\nfit <- base")
    e <- run_code(code, df); d <- e$d; d$rate <- p$per * d$cases / d$pop; d$fitted <- p$per * stats::fitted(e$fit) / d$pop
    if (k > 0 && !inherits(e$fit, "segmented")) return(res(txt("No change point could be estimated, so nothing is reported. Try fewer change points."), code = code, review = list(finding("issue", "Convergence", "The change-point search failed."))))
    if (k > 0) { sl <- e$sl; br <- e$breaks; edges <- c(min(d$year), br[, 1], max(d$year))
      t <- data.frame(period = sprintf("%s to %s", fmt_n(edges[-length(edges)], 1), fmt_n(edges[-1], 1)), `annual percent change` = 100 * (exp(sl[, 1]) - 1), lower = 100 * (exp(sl[, 4]) - 1), upper = 100 * (exp(sl[, 5]) - 1), check.names = FALSE)
      bt_ <- data.frame(`change point (year)` = br[, 1], lower = br[, 2], upper = br[, 3], check.names = FALSE)
    } else { ci <- suppressMessages(stats::confint.default(e$fit))["year", ]; t <- data.frame(period = sprintf("%s to %s", min(d$year), max(d$year)), `annual percent change` = 100 * (exp(stats::coef(e$fit)["year"]) - 1), lower = 100 * (exp(ci[1]) - 1), upper = 100 * (exp(ci[2]) - 1), check.names = FALSE); bt_ <- NULL }
    res(tbl(t, "Annual percent change"), if (!is.null(bt_)) tbl(bt_, "Change points"),
        plt(ggplot2::ggplot(d, ggplot2::aes(year)) + ggplot2::geom_point(ggplot2::aes(y = rate), colour = "#5b6672") + ggplot2::geom_line(ggplot2::aes(y = fitted), colour = PAL[1], linewidth = 0.8) + ggplot2::scale_y_log10() + ggplot2::labs(x = "Year", y = sprintf("Rate per %s (log scale)", format(p$per, big.mark = ",", scientific = FALSE))) + theme_epi(), "Observed rates and fitted trend", w = 8),
        code = code, review = list(if (nrow(d) < 4 * (k + 1)) finding("warn", "Few years per stretch", "There are too few years to place this many change points reliably.")))
  })

# ---------- networks ----------
register("net.describe", "Simulate", "Social network analysis", group = "Networks", pkgs = "igraph", stochastic = TRUE,
  desc = "From a list of links between people or places, describes the network: how connected it is, who is most central, and which groups it falls into.",
  validated = "igraph (Csárdi, Nepusz): degree, betweenness, harmonic centrality, transitivity, Louvain communities.",
  assumptions = "The links recorded are the links that matter for transmission. Missing links make the network look more fragmented than it is.",
  params = list(p_var("from", "Link from"), p_var("to", "Link to"), p_bool("directed", "Links have a direction", FALSE), p_num("top", "List this many most central members", 10, min = 1, max = 1000, whole = TRUE, why = "A longer table cannot be read on the screen.")),
  fn = function(p, df) {
    code <- sprintf("links <- df[complete.cases(df[, %s]), %s]\ng <- simplify(graph_from_data_frame(links, directed = %s))\ndeg <- degree(g); btw <- betweenness(g); clo <- harmonic_centrality(g, normalized = TRUE)\ncomp <- components(g)\ncomm <- cluster_louvain(as_undirected(g))\nlay <- layout_with_fr(g)", qv(c(p$from, p$to)), qv(c(p$from, p$to)), if (isTRUE(p$directed)) "TRUE" else "FALSE")
    e <- run_code(code, df); g <- e$g; n <- igraph::vcount(g)
    s <- data.frame(statistic = c("Members", "Links", "Density (share of possible links present)", "Mean number of links per member", "Largest number of links", "Connected groups", "Members in the largest connected group", "Clustering (share of connected triples that close)", "Communities found", "Modularity", "Rows read", "Rows left out (repeated links and links to oneself)"),
                    value = c(n, igraph::ecount(g), igraph::edge_density(g), mean(e$deg), max(e$deg), e$comp$no, max(e$comp$csize), igraph::transitivity(g), length(unique(igraph::membership(e$comm))), igraph::modularity(e$comm), nrow(e$links), nrow(e$links) - igraph::ecount(g)))
    cen <- data.frame(member = igraph::V(g)$name, links = as.numeric(e$deg), betweenness = as.numeric(e$btw), closeness = as.numeric(e$clo), community = as.integer(igraph::membership(e$comm)))
    cen <- cen[order(-cen$betweenness, -cen$links), ]
    el <- igraph::as_edgelist(g, names = FALSE); nd <- data.frame(x = e$lay[, 1], y = e$lay[, 2], links = as.numeric(e$deg), community = factor(as.integer(igraph::membership(e$comm)) %% 8 + 1))
    ed <- data.frame(x = nd$x[el[, 1]], y = nd$y[el[, 1]], xend = nd$x[el[, 2]], yend = nd$y[el[, 2]])
    dd <- as.data.frame(table(links = e$deg)); dd$links <- as.numeric(as.character(dd$links))
    res(tbl(s, "Network"), tbl(utils::head(cen, as.integer(p$top)), "Most central members", c("Betweenness: the number of shortest paths between two others that pass through this member. High values mark bridges between groups.", "Closeness: the average of 1 / distance to every other member, from 0 to 1, where a member who cannot be reached counts as 0 (harmonic centrality).")),
        plt(ggplot2::ggplot() + ggplot2::geom_segment(data = ed, ggplot2::aes(x, y, xend = xend, yend = yend), colour = "#b9c0c8", linewidth = 0.3) + ggplot2::geom_point(data = nd, ggplot2::aes(x, y, size = links, colour = community)) + ggplot2::scale_colour_manual(values = rep(PAL, 2), guide = "none") +
              ggplot2::scale_size_area(max_size = 6, guide = "none") + ggplot2::theme_void(), "Network (size = number of links, colour = community)", w = 7, h = 6),
        plt(ggplot2::ggplot(dd, ggplot2::aes(links, Freq)) + ggplot2::geom_col(fill = PAL[1], width = 0.8) + ggplot2::labs(x = "Number of links", y = "Members") + theme_epi(), "Distribution of links per member"), code = code,
        review = list(if (max(e$deg) > 5 * mean(e$deg)) finding("info", "Highly connected members", "A few members have many more links than average. In transmission terms these drive spread, and are the efficient targets for control.")))
  })

# ---------- spatial ----------
register("spatial.map", "Spatial", "Disease map (choropleth)", group = "Maps", pkgs = "sf",
  desc = "Colours each area by a value, such as a rate. Needs a dataset imported from a shapefile or GeoJSON file, which keeps the area outlines in a geometry column.",
  validated = "sf (Pebesma) for geometry; classes by quantiles so each colour holds about the same number of areas.",
  assumptions = "Rates in areas with small populations jump around by chance; smoothed rates (empirical Bayes in this studio) are steadier.",
  params = list(p_var("value", "Value to map", kind = "numeric"), p_var("geometry", "Geometry column"), p_var("denom", "Divide by (optional, for example population)", kind = "numeric", required = FALSE), p_num("per", "Multiply the rate by", 1000, min = 1), p_num("classes", "Number of colour classes", 5, min = 2, max = 7)),
  fn = function(p, df) {
    code <- sprintf("d <- df[!is.na(df$%s), ]\nd$.v <- %s\nshape <- st_sf(d[, setdiff(names(d), %s), drop = FALSE], geometry = st_as_sfc(as.character(d$%s)))\nbreaks <- unique(quantile(d$.v, seq(0, 1, length.out = %d + 1), na.rm = TRUE))\nshape$.class <- cut(d$.v, breaks, include.lowest = TRUE, dig.lab = 4)",
                    bt(p$geometry), if (has(p$denom)) sprintf("ifelse(d$%3$s > 0, %1$s * d$%2$s / d$%3$s, NA)", p$per, bt(p$value), bt(p$denom)) else sprintf("d$%s", bt(p$value)), q(p$geometry), bt(p$geometry), as.integer(p$classes))
    e <- run_code(code, df); v <- e$d$.v; nk <- nlevels(e$shape$.class)
    ramp <- grDevices::colorRampPalette(c("#e8f1fa", PAL[1], "#0b2f57"))(nk)
    res(tbl(data.frame(statistic = c("Areas", if (anyNA(v)) "Areas without a value (grey)", "Lowest", "Median", "Highest"), value = c(length(v), if (anyNA(v)) sum(is.na(v)), min(v, na.rm = TRUE), stats::median(v, na.rm = TRUE), max(v, na.rm = TRUE))), "Values mapped", if (has(p$denom) && any(e$d[[p$denom]] <= 0, na.rm = TRUE)) sprintf("Areas where %s is 0 have no rate: %d.", p$denom, sum(e$d[[p$denom]] <= 0, na.rm = TRUE))),
        plt(ggplot2::ggplot(e$shape) + ggplot2::geom_sf(ggplot2::aes(fill = .class), colour = "white", linewidth = 0.2) + ggplot2::scale_fill_manual(values = ramp, na.value = "#d9dde2", drop = FALSE) + ggplot2::labs(fill = if (has(p$denom)) sprintf("%s per %s %s", p$value, format(p$per, big.mark = ",", scientific = FALSE), p$denom) else p$value) + ggplot2::coord_sf(datum = NA) + ggplot2::theme_void() + ggplot2::theme(legend.position = "bottom"),
            "Map", w = 9, h = 5.5), code = code,
        review = list(if (has(p$denom) && min(e$d[[p$denom]], na.rm = TRUE) < 1000) finding("info", "Small populations", "Some areas have small denominators, so their rates are unstable. Extreme colours may be chance.")))
  })

register("spatial.scan", "Spatial", "Spatial scan statistic (cluster detection)", group = "Clusters", pkgs = "SpatialEpi", stochastic = TRUE,
  desc = "Searches circular windows of every size and place for the group of areas with the most excess cases, and tests it against chance by simulation.",
  validated = "SpatialEpi::kulldorff (Kim, Wakefield), Kulldorff's Poisson scan statistic.",
  assumptions = "Without covariates, expected cases are the overall rate times each area's population, so a cluster can reflect an older population. Coordinates should be projected (in km or m), not raw longitude and latitude, for distances to be right.",
  params = list(p_var("cases", "Cases in each area", kind = "numeric"), p_var("pop", "Population of each area", kind = "numeric"), p_var("x", "x coordinate of the area centre", kind = "numeric"), p_var("y", "y coordinate of the area centre", kind = "numeric"),
                p_var("expected", "Expected cases (optional, for example age-standardised)", kind = "numeric", required = FALSE), p_num("maxpop", "Largest share of the population a cluster may hold", 0.15, min = 0.01, max = 0.5), p_num("nsim", "Simulations", 999, min = 99, max = 9999)),
  fn = function(p, df) {
    vars <- c(p$cases, p$pop, p$x, p$y, p$expected)
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nE <- d$%s; E <- E * sum(d$%s) / sum(E) * (1 + 1e-9)   # expected cases, made to add up to the cases found; a hair more, because kulldorff() cuts the total down to a whole number\nscan <- kulldorff(geo = as.matrix(d[, %s]), cases = d$%s, population = d$%s, expected.cases = E, pop.upper.bound = %s, n.simulations = %d, alpha.level = 0.05, plot = FALSE)\nrisk <- function(cl) { a <- cl$number.of.cases; b <- cl$expected.cases; (a / b) / ((sum(d$%s) - a) / (sum(E) - b)) }   # inside against outside",
                    qv(vars), bt(if (has(p$expected)) p$expected else p$pop), bt(p$cases), qv(c(p$x, p$y)), bt(p$cases), bt(p$pop), p$maxpop, as.integer(p$nsim), bt(p$cases))
    e <- run_code(code, df); d <- e$d; mc <- e$scan$most.likely.cluster
    row <- function(cl, lab) data.frame(cluster = lab, areas = length(cl$location.IDs.included), population = cl$population, cases = cl$number.of.cases, expected = cl$expected.cases, `observed / expected` = cl$SMR, `relative risk` = e$risk(cl), `log likelihood ratio` = cl$log.likelihood.ratio, p = cl$p.value, check.names = FALSE)
    sec <- e$scan$secondary.clusters; t <- row(mc, "Most likely"); if (length(sec)) t <- rbind(t, do.call(rbind, lapply(seq_along(sec), function(i) row(sec[[i]], paste("Secondary", i)))))
    d$.where <- "Other areas"; if (length(sec)) for (s in sec) d$.where[s$location.IDs.included] <- "Secondary cluster"; d$.where[mc$location.IDs.included] <- "Most likely cluster"
    res(tbl(t, "Clusters", c("Relative risk compares the areas inside the cluster with all areas outside it.", "Secondary clusters are listed only when significant at 5% and not overlapping the most likely one.",
          if (has(p$expected) && abs(sum(d[[p$expected]]) / sum(d[[p$cases]]) - 1) > 0.01) sprintf("Your expected cases add up to %s and the cases found to %s. They were scaled to the same total, as the method requires.", fmt_n(sum(d[[p$expected]]), 1), fmt_n(sum(d[[p$cases]]))))),
        plt(ggplot2::ggplot(d, ggplot2::aes(.data[[p$x]], .data[[p$y]], colour = .where)) + ggplot2::geom_point(size = 1.6) + ggplot2::scale_colour_manual(values = c("Most likely cluster" = PAL[2], "Secondary cluster" = PAL[3], "Other areas" = "#b9c0c8")) + ggplot2::coord_equal() + ggplot2::labs(x = p$x, y = p$y, colour = NULL) + theme_epi(), "Area centres", w = 7, h = 6),
        code = code, review = list(if (mc$p.value >= 0.05) finding("info", "No significant cluster", "The most likely cluster is compatible with chance.") else finding("info", "A cluster is a starting point", "A significant cluster says cases are not spread as population alone predicts. It does not say why: check age structure, case finding and reporting before looking for a cause.")))
  })

# ---------- genetic ----------
register("gen.structure", "Genetic", "Population structure (principal components)", group = "Association", data = TRUE,
  desc = "Summarises many genetic variants into a few components that capture ancestry differences between people. The components are then used as covariates in association analysis.",
  validated = "stats::prcomp on genotypes standardised by allele frequency (Patterson, Price, Reich 2006).",
  assumptions = "Variants are coded as 0, 1 or 2 copies, are not in strong linkage with each other, and people are unrelated.",
  params = list(p_var("snps", "Genotype columns (0, 1 or 2)", kind = "numeric", multiple = TRUE), p_var("label", "Colour by (optional, for example reported ancestry)", kind = "categorical", required = FALSE), p_num("k", "Components to report", 4, min = 2, max = 20)),
  fn = function(p, df) {
    sn <- unlist(p$snps); if (length(sn) < 3) fail("Choose at least three genotype columns.")
    odd <- setdiff(unique(unlist(lapply(df[, sn], unique))), c(0, 1, 2, NA)); if (length(odd)) fail("Genotypes must be 0, 1 or 2 copies. Also found: ", paste(utils::head(odd, 5), collapse = ", "), ". If that is a code for a missing genotype, set it to missing first.")
    code <- sprintf("G <- as.matrix(df[, %s])\nkeep <- complete.cases(G); G <- G[keep, ]\nfreq <- colMeans(G) / 2\nG <- G[, freq > 0 & freq < 1, drop = FALSE]; freq <- colMeans(G) / 2\nZ <- sweep(sweep(G, 2, 2 * freq), 2, sqrt(2 * freq * (1 - freq)), \"/\")\npca <- prcomp(Z, center = FALSE)", qv(sn))
    e <- run_code(code, df); k <- min(as.integer(p$k), ncol(e$pca$x)); ve <- e$pca$sdev^2 / sum(e$pca$sdev^2)
    sc <- data.frame(PC1 = e$pca$x[, 1], PC2 = e$pca$x[, 2]); if (has(p$label)) sc$label <- as.factor(df[[p$label]][e$keep])
    g <- ggplot2::ggplot(sc, ggplot2::aes(PC1, PC2)) + ggplot2::labs(x = sprintf("Component 1 (%.1f%%)", 100 * ve[1]), y = sprintf("Component 2 (%.1f%%)", 100 * ve[2])) + theme_epi()
    g <- if (has(p$label)) g + ggplot2::geom_point(ggplot2::aes(colour = label), alpha = 0.7) + ggplot2::scale_colour_manual(values = rep(PAL, 3)) + ggplot2::labs(colour = p$label) else g + ggplot2::geom_point(colour = PAL[1], alpha = 0.7)
    out <- list(tbl(data.frame(component = seq_len(k), `variance explained (%)` = 100 * ve[seq_len(k)], `cumulative (%)` = 100 * cumsum(ve)[seq_len(k)], check.names = FALSE), "Components"),
                tbl(data.frame(statistic = c("People", "Variants used", "Variants dropped (no variation)"), value = c(nrow(e$G), ncol(e$G), length(sn) - ncol(e$G))), "Data"), plt(g, "First two components"))
    if (has(p$label)) { a <- stats::anova(stats::lm(sc$PC1 ~ sc$label)); out[[length(out) + 1]] <- tbl(data.frame(statistic = c("Share of component 1 explained by the label (%)", "p"), value = c(fmt_n(100 * a[1, 2] / sum(a[, 2]), 1), fmt_p(a[1, 5]))), "Does component 1 separate the labelled groups?") }
    res(out, code = code, review = list(finding("info", "Using the components", "Add the first few components as covariates in the association model. How many to use is usually judged from where the variance explained levels off.")))
  })

# ---------- nutritional ----------
register("nutri.energy", "Regress", "Energy-adjusted nutrient intake", group = "Nutritional epidemiology", data = TRUE,
  desc = "People who eat more take in more of every nutrient. The residual method removes the part of a nutrient explained by total energy, then relates the adjusted nutrient to an outcome.",
  validated = "Residual method of Willett and Stampfer (1986), fitted with stats::lm and stats::glm. The standard and density models are those of Modern Epidemiology, ch. 29.",
  assumptions = "The nutrient rises linearly with energy (take logs first if it does not). The outcome model includes total energy as well, so the nutrient coefficient is the effect of substituting it for other energy sources.",
  params = list(p_var("nutrient", "Nutrient intake", kind = "numeric"), p_var("energy", "Total energy intake", kind = "numeric"), p_var("outcome", "Outcome (optional)", required = FALSE), p_level("event", "Category that counts as the event, for a yes/no outcome", of = "outcome"),
                p_var("covs", "Other covariates", multiple = TRUE, required = FALSE)),
  fn = function(p, df) {
    vars <- c(p$nutrient, p$energy, p$outcome, unlist(p$covs)); cc <- cc_note(df, vars)
    bin <- has(p$outcome) && var_kind(df[[p$outcome]]) %in% c("binary", "categorical"); ev <- if (bin) pick_level(df[[p$outcome]], p$event)
    ycode <- if (!has(p$outcome)) "" else sprintf("\nd$.y <- %s\nfit <- glm(.y ~ adjusted + %s%s, family = %s, data = d)\ncrude <- glm(.y ~ %s%s, family = %s, data = d)\nstandard <- update(crude, . ~ . + %s)\nd$density <- %s                      # share of energy, on the scale of the nutrient\ndensity <- update(fit, . ~ . - adjusted + density, data = d)", if (bin) sprintf("as.integer(as.character(d$%s) == %s)", bt(p$outcome), q(ev)) else sprintf("d$%s", bt(p$outcome)),
                                                    bt(p$energy), if (length(p$covs)) paste0(" + ", rhs(p$covs)) else "", if (bin) "binomial()" else "gaussian()", bt(p$nutrient), if (length(p$covs)) paste0(" + ", rhs(p$covs)) else "", if (bin) "binomial()" else "gaussian()", bt(p$energy), sprintf("mean(d$%2$s) * d$%1$s / d$%2$s", bt(p$nutrient), bt(p$energy)))
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nm <- lm(%s ~ %s, data = d)\nd$adjusted <- resid(m) + predict(m, data.frame(%s = mean(d$%s)))%s", qv(vars), bt(p$nutrient), bt(p$energy), bt(p$energy), bt(p$energy), ycode)
    e <- run_code(code, df); d <- e$d
    t1 <- data.frame(quantity = c("Correlation of the nutrient with energy, before", "after adjustment", "Mean of the nutrient", "SD before", "SD after adjustment"), value = c(stats::cor(d[[p$nutrient]], d[[p$energy]]), stats::cor(d$adjusted, d[[p$energy]]), mean(d[[p$nutrient]]), stats::sd(d[[p$nutrient]]), stats::sd(d$adjusted)))
    out <- list(txt(cc$note), tbl(t1, "Adjustment"))
    if (has(p$outcome)) { one <- function(f, term, lab) { s <- summary(f)$coefficients[term, ]; tr <- if (bin) exp else identity; k <- if (bin) 1.96 else stats::qt(.975, stats::df.residual(f)); data.frame(model = lab, estimate = tr(s[1]), lower = tr(s[1] - k * s[2]), upper = tr(s[1] + k * s[2]), p = s[4]) }
      out[[3]] <- tbl(rbind(one(e$crude, 2, "Nutrient, not adjusted for energy"), one(e$fit, "adjusted", "Energy-adjusted nutrient, with energy in the model"), one(e$standard, 2, "Nutrient, with energy in the model (standard)"), one(e$density, "density", "Nutrient density, with energy in the model")), sprintf("%s per unit of nutrient", if (bin) "Odds ratio" else "Difference in outcome")) }
    res(out, code = code, review = list(missing_finding(cc)))
  })

register("psy.pca", "Measure", "Principal components (for example dietary patterns)", group = "Scales", pkgs = "psych",
  desc = "Reduces many correlated variables, such as food groups, to a few patterns. Shows how many patterns are supported and which variables load on each.",
  validated = "psych::principal (Revelle) with varimax rotation; number of components by parallel analysis (psych::fa.parallel).",
  assumptions = "Patterns describe correlations in this sample; they need not exist in another population. Naming a pattern is interpretation, not a result.",
  params = list(p_var("vars", "Variables", kind = "numeric", multiple = TRUE), p_num("k", "Number of components (empty = suggested by parallel analysis)", required = FALSE, min = 1, max = 20), p_choice("rotate", "Rotation", c("varimax", "none", "oblimin"))),
  fn = function(p, df) {
    v <- unlist(p$vars); if (length(v) < 3) fail("Choose at least three variables."); cc <- cc_note(df, v)
    code <- sprintf("X <- df[complete.cases(df[, %s]), %s]\npa <- fa.parallel(X, fa = \"pc\", plot = FALSE)\nk <- %s\nfit <- principal(X, nfactors = k, rotate = %s)", qv(v), qv(v), if (has(p$k)) as.integer(p$k) else "max(1, pa$ncomp)", q(p$rotate))
    e <- run_code(code, df); L <- unclass(e$fit$loadings); ld <- data.frame(variable = rownames(L), round(L, 3), communality = e$fit$communality, check.names = FALSE)
    va <- e$fit$Vaccounted; vt <- data.frame(component = colnames(va), `variance explained (%)` = 100 * va["Proportion Var", ], check.names = FALSE)
    sc <- data.frame(component = seq_along(e$pa$pc.values), observed = e$pa$pc.values, random = e$pa$pc.sim)
    res(txt(c(cc$note, sprintf("Parallel analysis supports %d component(s); %d reported.", e$pa$ncomp, e$k))), tbl(vt, "Variance explained"), tbl(ld, "Loadings", "Loadings above about 0.3 in size are usually taken to define a pattern."),
        plt(ggplot2::ggplot(sc, ggplot2::aes(component)) + ggplot2::geom_line(ggplot2::aes(y = observed), colour = PAL[1], linewidth = 0.8) + ggplot2::geom_point(ggplot2::aes(y = observed), colour = PAL[1]) + ggplot2::geom_line(ggplot2::aes(y = random), linetype = 2) + ggplot2::labs(x = "Component", y = "Eigenvalue") + theme_epi(), "Scree plot (dashed = random data)"),
        code = code, review = list(missing_finding(cc), if (nrow(e$X) < 10 * length(v)) finding("info", "Sample size", "Fewer than ten observations per variable; loadings may not be stable.")))
  })

# ---------- simulation ----------
register("sim.metapop", "Simulate", "Metapopulation epidemic (linked places)", group = "Infectious disease", pkgs = "deSolve", data = FALSE,
  desc = "An SEIR epidemic in several places linked by travel. Shows how an outbreak seeded in one place spreads to the others and how much later they peak.",
  validated = "Solved with deSolve::ode (lsoda). With one place, or no travel, it reduces to the ordinary SEIR model.",
  assumptions = "Within each place people mix evenly. A fixed share m of each person's contacts are made in a common pool of people from all the places, their own included, in proportion to the populations.",
  formula = "force of infection in place i = beta [ (1 - m) I_i / N_i + m sum_j I_j / sum_j N_j ]",
  params = list(p_text("pops", "Population of each place (comma separated)", "500000, 200000, 100000, 50000", required = TRUE), p_text("seed", "Initially infectious in each place", "10, 0, 0, 0", required = TRUE), p_num("R0", "Basic reproduction number", 2.5, above = 0),
                p_num("latent", "Latent period (days)", 3, above = 0), p_num("infectious", "Infectious period (days)", 5, above = 0), p_num("mix", "Share of contacts made in the common pool of all places", 0.02, min = 0, max = 1), p_num("days", "Days to simulate", 300, above = 0, max = 36500, why = "Nobody is born in this model and immunity does not end, so the epidemic is over long before 100 years.")),
  fn = function(p, df) {
    N <- num(strsplit(p$pops, ",")[[1]]); I0 <- num(strsplit(p$seed, ",")[[1]]); if (length(N) != length(I0) || any(is.na(c(N, I0)))) fail("Give one initial number for each place.")
    if (any(N <= 0)) fail("Every population must be above 0."); if (any(I0 < 0 | I0 > N)) fail("The number initially infectious must lie between 0 and the population of the place.")
    times <- if (p$days < 10) sprintf("seq(0, %s, length.out = 101)", p$days) else if (p$days > floor(p$days)) sprintf("c(0:%d, %s)", as.integer(p$days), p$days) else sprintf("0:%d", as.integer(p$days))   # a point for each day, more for a short run
    code <- sprintf("N <- c(%s); I0 <- c(%s); k <- length(N); times <- %s\nbeta <- %s / %s; sigma <- 1 / %s; gamma <- 1 / %s; m <- %s\nrhs <- function(t, y, parms) {\n  S <- y[1:k]; E <- y[k + 1:k]; I <- y[2 * k + 1:k]\n  lambda <- beta * ((1 - m) * I / N + m * sum(I) / sum(N))\n  list(c(-lambda * S, lambda * S - sigma * E, sigma * E - gamma * I, gamma * I))\n}\nout <- as.data.frame(ode(c(N - I0, rep(0, k), I0, rep(0, k)), times, rhs, NULL))",
                    paste(N, collapse = ", "), paste(I0, collapse = ", "), times, p$R0, p$infectious, p$latent, p$infectious, p$mix)
    e <- run_code(code); k <- length(N); o <- e$out; I <- as.matrix(o[, 1 + 2 * k + 1:k, drop = FALSE]); S <- as.matrix(o[, 1 + 1:k, drop = FALSE]); end <- nrow(o); rising <- I[end, ] > I[end - 1, ] & apply(I, 2, which.max) == end
    t <- data.frame(place = seq_len(k), population = N, `peak day` = ifelse(rising, "", fmt_n(o$time[apply(I, 2, which.max)])), `peak infectious` = ifelse(rising, "", fmt_n(apply(I, 2, max))), `ever infected (%)` = 100 * (1 - S[end, ] / N), check.names = FALSE)
    pd <- do.call(rbind, lapply(seq_len(k), function(j) data.frame(day = o$time, infectious = 1000 * I[, j] / N[j], place = factor(paste("Place", j)))))
    res(tbl(t, "Epidemic in each place", c(sprintf("Ever infected: everyone infected by day %s, whether or not they have recovered.", format(p$days)), if (any(rising)) sprintf("No peak is given for place %s: the number infectious is still rising on the last day. Simulate more days.", paste(which(rising), collapse = ", ")))), plt(ggplot2::ggplot(pd, ggplot2::aes(day, infectious, colour = place)) + ggplot2::geom_line(linewidth = 0.8) + ggplot2::scale_colour_manual(values = rep(PAL, 3)) + ggplot2::labs(x = "Day", y = "Infectious per 1,000", colour = NULL) + theme_epi(), "Infectious over time", w = 8),
        code = code, review = list(finding("info", "What travel changes", "Travel mainly changes when each place peaks, not how many are finally infected: once seeded, each place follows its own epidemic.")))
  })

register("sim.calibrate", "Simulate", "Fit an epidemic model to observed cases", group = "Infectious disease", pkgs = "deSolve",
  desc = "Finds the transmission rate, and the share of infections reported, that make an SEIR or SIR model match a series of observed case counts. Shows the fit and the uncertainty.",
  validated = "Maximum likelihood with stats::optim on a model solved by deSolve::ode; negative binomial or Poisson counts. Intervals from the curvature of the likelihood.",
  assumptions = "A closed, evenly mixing population; a constant transmission rate over the period fitted; the latent and infectious periods are known and fixed at the values you give.",
  params = list(p_var("cases", "New cases per time step", kind = "numeric"), p_var("time", "Time (optional, for ordering)", required = FALSE), p_num("N", "Population", 10000, min = 1), p_choice("model", "Model", c("SIR", "SEIR")),
                p_num("latent", "Latent period (time steps, SEIR only)", 2, above = 0), p_num("infectious", "Infectious period (time steps)", 3, above = 0), p_num("I0", "Infectious at the start", 1, above = 0),
                p_choice("dist", "Variation of counts", c("negative binomial", "Poisson")), p_bool("force", "Show estimates even if the fit did not converge", FALSE)),
  fn = function(p, df) {
    seir <- p$model == "SEIR"; nb <- p$dist != "Poisson"
    if (has(p$time)) { tm <- df[[p$time]]; if (is_text(tm)) tm <- tryCatch(as.Date(as.character(tm)), error = function(e) num(as.character(tm)))
      if (anyNA(tm)) fail(p$time, " could not be read as a time in ", sum(is.na(tm)), " rows. Every row needs its time.")
      gap <- diff(sort(as.numeric(tm))); if (any(gap == 0)) fail(p$time, " has several rows for the same time. The model needs one count for each time step, so add them up first.")
      if (any(round(gap / stats::median(gap)) != 1)) fail("The steps of ", p$time, " are not even: some time steps are absent. The model needs one row for each step. Add the absent rows, with 0 if there were no cases, or with an empty count if it is not known.") }
    code <- sprintf("d <- df%s\ny <- d$%s; known <- !is.na(y); n <- length(y); N <- %s; gamma <- 1 / %s; sigma <- %s\nincidence <- function(R0) {\n  rhs <- function(t, s, parms) { new <- R0 * gamma * s[1] * s[3] / N; onset <- if (is.na(sigma)) new else sigma * s[2]\n    list(c(-new, if (is.na(sigma)) 0 else new - onset, onset - gamma * s[3], onset)) }\n  out <- ode(c(N - %s, 0, %s, 0), 0:n, rhs, NULL)\n  pmax(diff(out[, 5]), 1e-9)\n}\nnll <- function(par) { mu <- (plogis(par[2]) * incidence(exp(par[1])))[known]   # steps without a count keep their place in time\n  -sum(%s) }\nopt <- optim(c(log(2), qlogis(0.5)%s), nll, method = \"Nelder-Mead\", hessian = TRUE, control = list(maxit = 2000))\nfitted_cases <- plogis(opt$par[2]) * incidence(exp(opt$par[1]))",
                    if (has(p$time)) sprintf("[order(%s), , drop = FALSE]", if (is_text(df[[p$time]])) sprintf(if (inherits(tm, "Date")) "as.Date(as.character(df$%s))" else "as.numeric(as.character(df$%s))", bt(p$time)) else sprintf("df$%s", bt(p$time))) else "", bt(p$cases), p$N, p$infectious, if (seir) sprintf("1 / %s", p$latent) else "NA", p$I0, p$I0,
                    if (nb) "dnbinom(y[known], mu = mu, size = exp(par[3]), log = TRUE)" else "dpois(y[known], mu, log = TRUE)", if (nb) ", log(10)" else "")
    e <- run_code(code, df); o <- e$opt; V <- tryCatch(solve(o$hessian), error = function(x) NULL); ok <- o$convergence == 0 && !is.null(V) && all(diag(V) > 0)
    # Counts that vary no more than Poisson counts have no extra variation to estimate. The negative binomial then is the Poisson.
    if (!ok && nb && exp(o$par[3]) > 1000) { p$dist <- "Poisson"; r <- .E$methods[["sim.calibrate"]]$fn(p, df)
      r$review <- c(list(finding("info", "Poisson counts were used", "The counts vary no more than chance explains, so the extra variation of the negative binomial could not be estimated. The model was fitted again with Poisson counts, which is the same model without extra variation.")), r$review); return(r) }
    if (!ok && !isTRUE(p$force)) return(res(txt(c("The fit did not converge, so the estimates are withheld.", "Check the population size, the periods and the starting number infectious, or fit a shorter stretch of the epidemic.")), code = code, review = list(finding("issue", "Convergence", "The optimiser did not reach a well-defined maximum of the likelihood."))))
    se <- if (is.null(V)) rep(NA, length(o$par)) else sqrt(pmax(diag(V), 0))
    t <- data.frame(parameter = c("Basic reproduction number", "Share of infections reported"), estimate = c(exp(o$par[1]), stats::plogis(o$par[2])), lower = c(exp(o$par[1] - 1.96 * se[1]), stats::plogis(o$par[2] - 1.96 * se[2])), upper = c(exp(o$par[1] + 1.96 * se[1]), stats::plogis(o$par[2] + 1.96 * se[2])))
    pd <- data.frame(step = seq_along(e$y), observed = e$y, fitted = e$fitted_cases)
    res(tbl(t, "Estimates"), tbl(data.frame(statistic = c("Time steps with a count", "Log likelihood", "Converged"), value = c(sum(e$known), fmt_n(-o$value, 2), if (ok) "yes" else "no")), "Fit"),
        plt(ggplot2::ggplot(pd, ggplot2::aes(step)) + ggplot2::geom_col(ggplot2::aes(y = observed), fill = "#c9d0d8", width = 0.8, na.rm = TRUE) + ggplot2::geom_line(ggplot2::aes(y = fitted), colour = PAL[1], linewidth = 0.9) + ggplot2::labs(x = "Time step", y = "Cases") + theme_epi(), "Observed cases (bars) and fitted model (line)", w = 8),
        code = code, review = list(if (!ok) finding("issue", "Convergence", "The fit did not converge. The estimates are shown because you asked, but they are not reliable."),
                                    finding("info", "Reporting and transmission trade off", "Early in an epidemic a high reproduction number with low reporting can fit as well as the reverse. Wide or lopsided intervals are a sign of this; fixing the reporting share from other evidence helps.")))
  })

# ---------- stepped wedge ----------
register("design.sw_analysis", "Design", "Stepped wedge trial analysis", group = "Cluster trials", pkgs = c("lme4", "lmerTest"),
  desc = "Analyses a trial where clusters switch from control to intervention at different, randomised times. The model compares intervention with control within periods and allows clusters to differ.",
  validated = "Mixed model of Hussey and Hughes (2007): fixed effects for period and intervention, random effect for cluster, fitted with lme4.",
  assumptions = "The effect appears at once and stays constant; the time trend is shared by all clusters. With few clusters the standard error is too small unless corrected.",
  params = list(p_var("outcome", "Outcome"), p_level("event", "Category that counts as the event, for a yes/no outcome", of = "outcome"), p_var("cluster", "Cluster"), p_var("period", "Period"), p_var("treat", "Intervention in place (0/1)", kind = "numeric"),
                p_var("covs", "Covariates (optional)", multiple = TRUE, required = FALSE)),
  fn = function(p, df) {
    vars <- c(p$outcome, p$cluster, p$period, p$treat, unlist(p$covs)); cc <- cc_note(df, vars); bin <- var_kind(df[[p$outcome]]) %in% c("binary", "categorical"); ev <- if (bin) pick_level(df[[p$outcome]], p$event)
    adj <- if (length(p$covs)) paste0(" + ", rhs(p$covs)) else ""
    full <- df[stats::complete.cases(df[, vars]), ]; x <- full[[p$treat]]; if (!all(x %in% 0:1)) fail(p$treat, " must be 1 where the intervention was in place and 0 where it was not. It also holds ", paste(utils::head(setdiff(unique(x), 0:1), 3), collapse = ", "), ". Recode it first.")
    if (length(unique(x)) < 2) fail(p$treat, " has a single value in the rows that can be used, so there is nothing to compare.")
    if (all(tapply(x, as.character(full[[p$period]]), function(k) length(unique(k))) == 1)) fail("In every period all clusters had the same condition, so the effect of the intervention cannot be told apart from change over time. In a stepped wedge trial some clusters switch before others.")
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nd$.y <- %s\nfit <- %s(.y ~ %s + factor(%s)%s + (1 | %s), data = d%s)\ns <- summary(fit)", qv(vars), if (bin) sprintf("as.integer(as.character(d$%s) == %s)", bt(p$outcome), q(ev)) else sprintf("d$%s", bt(p$outcome)),
                    if (bin) "glmer" else "lmerTest::lmer", bt(p$treat), bt(p$period), adj, bt(p$cluster), if (bin) ", family = binomial()" else "")
    e <- run_code(code, df); co <- e$s$coefficients; r <- co[bt(p$treat), ]; tr <- if (bin) exp else identity; k <- if (bin) 1.96 else stats::qt(.975, r[["df"]]); vc <- as.data.frame(lme4::VarCorr(e$fit)); nc <- length(unique(e$d[[p$cluster]]))
    sing <- lme4::isSingular(e$fit); icc <- if (bin) vc$vcov[1] / (vc$vcov[1] + pi^2 / 3) else vc$vcov[1] / sum(vc$vcov)
    res(txt(cc$note), tbl(data.frame(effect = if (bin) "Odds ratio, intervention against control" else "Mean difference, intervention minus control", estimate = tr(r[1]), lower = tr(r[1] - k * r[2]), upper = tr(r[1] + k * r[2]), p = r[length(r)]), "Intervention effect"),
        tbl(data.frame(statistic = c("Clusters", "Periods", "Observations", "Intracluster correlation"), value = c(nc, length(unique(e$d[[p$period]])), nrow(e$d), fmt_n(icc, 4))), "Design"), code = code,
        review = list(missing_finding(cc), if (nc < 30) finding("warn", "Few clusters", sprintf("With %d clusters the model's standard errors are optimistic. Report a small-sample correction or a permutation test alongside.", nc)),
                      if (sing) finding("warn", "No between-cluster variation estimated", "The cluster variance was estimated as zero, which usually means too few clusters to estimate it."),
                      finding("info", "Time trend", "Because every cluster ends up treated, intervention is tied up with calendar time. The period terms are what separate them, so never drop them.")))
  })
