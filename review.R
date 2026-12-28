# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# The rule-based reviewer. Methods add their own findings; the checks here run for every method on top of them.

NO_VALUE_CODES <- c(-9, -99, -999, 77, 88, 99, 777, 888, 999, 7777, 8888, 9999)
looks_like_code <- function(x) {
  if (!is.numeric(x)) return(NULL); x <- x[!is.na(x)]; u <- unique(x); if (length(u) < 4) return(NULL)
  hit <- Filter(function(k) { rest <- x[!x %in% NO_VALUE_CODES]; if (length(rest) < 3 || !k %in% x) return(FALSE); w <- diff(range(rest)); (k > max(rest) + 0.5 * w) || (k < 0 && min(rest) >= 0) }, intersect(NO_VALUE_CODES, u))
  if (length(hit)) hit else NULL
}
used_vars <- function(spec, p, df) intersect(unique(unlist(lapply(spec$params, function(ps) if (ps$type %in% c("variable", "variables")) p[[ps$name]]))), names(df))
general_review <- function(spec, p, df, found) {
  if (is.null(df) || !isTRUE(spec$data)) return(NULL)
  v <- used_vars(spec, p, df); if (!length(v)) return(NULL); d <- df[, v, drop = FALSE]; out <- list(); said <- paste(vapply(found, function(f) f$finding, ""), collapse = " | ")
  codes <- Filter(length, lapply(d, looks_like_code))
  if (length(codes)) out[[1]] <- finding("issue", "Possible missing value codes", paste0(paste(sprintf("%s contains %s", names(codes), vapply(codes, paste, "", collapse = " and ")), collapse = "; "), ", far from its other values. If that is a code for no answer, set it to missing under Recode a variable and run again: as it stands it is counted as a real measurement."))
  if (isTRUE(spec$transform)) return(out)
  # Methods whose empty cells carry meaning, such as a date of death, are left out.
  if (!grepl("issing", said) && !spec$studio %in% c("Data", "Learn", "Synthesis") && !spec$id %in% c("surv.interval", "surv.timeline", "surv.lexis", "bias.measurement", "reg.twophase")) { k <- sum(!stats::complete.cases(d))
    if (k > 0) out[[length(out) + 1]] <- finding(if (k > 0.1 * nrow(d)) "warn" else "info", "Missing values", sprintf("%d of %d rows (%.1f%%) miss at least one of the variables used here. The result describes the rows that could be used. Say so when you report it.", k, nrow(d), 100 * k / nrow(d))) }
  rare <- unlist(lapply(names(d), function(n) { x <- d[[n]]; if (is.numeric(x) || inherits(x, c("Date", "POSIXct"))) return(NULL); t <- table(as.character(x)); if (length(t) < 2 || length(t) > 15) return(NULL); t <- t[t < 5]; if (length(t)) sprintf("%s = %s (%d)", n, names(t), as.integer(t)) }))
  if (length(rare) && nrow(d) >= 30 && spec$studio %in% c("Describe", "Regress", "Survival", "Causal", "Predict", "Clinical")) out[[length(out) + 1]] <- finding("warn", "Very small categories", paste0("Fewer than 5 rows: ", paste(utils::head(rare, 6), collapse = ", "), if (length(rare) > 6) " and others", ". Estimates for them are unreliable, and small counts can identify people. Consider joining categories that belong together."))
  if (spec$studio %in% c("Describe", "Regress", "Survival", "Causal", "Predict", "Clinical")) {
    own <- vapply(spec$params, function(ps) ps$name, ""); grouped <- any(vapply(intersect(own, c("id", "cluster", "group", "unit", "group2", "strata", "psu")), function(k) has(p[[k]]), TRUE)) && !spec$id %in% c("surv.km", "surv.rmst", "desc.rates", "desc.proportion")
    id <- grep("^(id|pid|subject|subj|patient|patient_?id|person|person_?id|participant|participant_?id|study_?id|record_?id)$", names(df), ignore.case = TRUE, value = TRUE)
    id <- Filter(function(k) { x <- df[[k]]; n <- length(unique(x)); n < 0.9 * nrow(df) && n > 5 }, id)
    if (length(id) && !grouped && !grepl("epeat|luster", said)) out[[length(out) + 1]] <- finding("warn", "The same person may appear more than once", sprintf("%s has %d different values in %d rows. This method treats rows as separate people, which makes intervals too narrow. Use a method for repeated or clustered data, or keep one row per person.", id[1], length(unique(df[[id[1]]])), nrow(df))) }
  if (spec$studio %in% c("Regress", "Survival")) {
    s <- vapply(intersect(unlist(p[c("preds", "covs", "adj", "exposure")]), names(d)), function(n) if (is.numeric(d[[n]])) stats::sd(d[[n]], na.rm = TRUE) else NA_real_, 1); s <- s[!is.na(s) & s > 0]
    unit <- function(v, size, how) if (length(v)) finding("info", "Units that hide the effect", sprintf("%s: one unit is very %s compared with how much the values vary, so the estimate per unit is hard to read. Make a new variable in a handier unit with Data, Compute a variable, such as %s.", paste(v, collapse = ", "), size, how))
    out <- c(out, Filter(Negate(is.null), list(unit(names(s)[s > 1000], "small", "income / 10000"), unit(names(s)[s < 0.005], "large", "concentration * 1000"))))
  }
  if (nrow(d) < 30 && spec$studio %in% c("Describe", "Regress", "Survival", "Causal", "Predict") && !spec$id %in% c("desc.direct", "desc.smr", "desc.sar", "desc.pyramid", "causal.synth", "causal.its")) out[[length(out) + 1]] <- finding("info", "Few rows", sprintf("%d rows. Methods that rely on large samples may be off, and a single person can change the result.", nrow(d)))
  out
}

pct <- function(x) sprintf("%.0f%%", 100 * x)
least_cell <- function(p) min(vapply(p[c("a", "b", "c", "d")], as.numeric, 0))
size_review <- function(p, alpha = p$alpha) list(
  if (has(p$power) && p$power < 0.8) finding("warn", "Low power", sprintf("With %s power, a real effect of this size would be missed in about %s of studies like this. 80%% or 90%% is usual.", pct(p$power), pct(1 - p$power))),
  if (!is.null(p$attrition) && isTRUE(p$attrition == 0)) finding("warn", "No allowance for loss", "Nobody is assumed to drop out or refuse. Set the expected share under attrition, or say why none is expected."),
  if (!is.null(p$deff) && isTRUE(p$deff == 1)) finding("info", "Independent people assumed", "If people are recruited in clinics, schools or households, set a design effect above 1."),
  finding("info", "The answer depends on the inputs", "Vary the least certain input over its believable range and report the largest sample that follows."))
.rules <- list(
  desc.interactioncalc = function(p, df) list(if (identical(p$kind, "relative risks only")) finding("info", "No interval without counts", "Published ratios give the size of the interaction but not its uncertainty. Type the counts if the paper gives them.") else finding("info", "Crude counts", "These ratios are not adjusted for anything. With data on individuals, use Interaction between two exposures."), if (identical(p$kind, "cases and controls")) finding("info", "Odds ratios stand in for risk ratios", "RERI from a case-control study is right only if the disease is rare or controls were sampled from everyone at risk.")),
  design.match = function(p, df) list(finding("info", "Keep the matching in the analysis", if (startsWith(p$way %||% "each", "each")) "Analyse the sets with Matched pairs and sets. An ordinary analysis that ignores them is biased." else "Adjust for the matching variables in the analysis, since the groups were made alike on them."), if (length(unlist(p$exact)) > 3) finding("warn", "Many matching variables", "Cases with an unusual combination may find no control. Match on a few strong confounders and adjust for the rest.")),
  learn.casecontrol = function(p, df) list(finding("info", "Expected counts", "Chance is left out, so any difference you see comes from how the controls were chosen.")),
  learn.matching = function(p, df) list(if (isTRUE(p$p1 == p$p0)) finding("info", "The confounder is unrelated to exposure", "With equal exposure in both groups there is no confounding, and matching changes nothing.") else finding("info", "Expected counts", "Chance is left out, so the distance between the crude and the true ratio is bias.")),
  learn.causes = function(p, df) list(finding("info", "Shares of cause overlap", "A case that needed both A and B could have been prevented by removing either one, so it is counted for both.")),
  learn.collapsibility = function(p, df) list(if (isTRUE(p$r1 == p$r0)) finding("info", "The groups have the same risk", "Then the odds ratio over everyone equals the one within the groups. Make the risks differ to see the effect.") else finding("info", "There is no confounding here", "Exposure is as common in both groups. The change in the odds ratio comes from averaging risks.")),
  learn.ecologic = function(p, df) list(finding("info", "The regions differ in more than exposure", "Set the change in background risk to 1 and the slope between regions agrees with the effect in people.")),
  learn.screening = function(p, df) list(finding("info", "Nobody lives longer in this simulation", "Any gain in survival comes from finding the disease earlier and from finding the slow cases.")),
  learn.immortal = function(p, df) list(if (isTRUE(p$true == 1)) finding("info", "The treatment does nothing here", "Any benefit in the table comes from time that people had to survive before they could be treated.") else finding("info", "Compare with the rate ratio you set", "The analysis that counts waiting time as untreated should come close to it.")),
  data.duplicates = function(p, df) { k <- sum(duplicated(df[, unlist(p$keys), drop = FALSE])); if (k) list(finding("warn", "Repeated keys", sprintf("%d rows repeat a key seen in an earlier row. Decide, for each group, whether it is an error or a real second record before you remove any.", k))) else list(finding("info", "Exact matches only", "Records of the same person with a spelling difference are not found here. Use Probabilistic record linkage for those.")) },
  data.outliers = function(p, df) list(finding("info", "Flagged does not mean wrong", "Check each value against its source. If you leave any out, say which, why, and what the result is with them.")),
  data.dictionary = function(p, df) { one <- names(df)[vapply(df, function(x) length(unique(stats::na.omit(x))) < 2, TRUE)]; em <- names(df)[colMeans(is.na(df)) > 0.5]
    list(if (length(one)) finding("warn", "Variables with one value", paste0(paste(one, collapse = ", "), " cannot be used in an analysis: everyone has the same value.")), if (length(em)) finding("warn", "Mostly missing", paste0("More than half the values are missing in: ", paste(em, collapse = ", "), "."))) },
  data.recode = function(p, df) list(finding("info", "Check the counts", "Cross tabulate the old and the new variable, so that you know every category went where you meant it to.")),
  data.compute = function(p, df) list(finding("info", "Check the units", "Work out one row by hand. A formula that runs can still mix units.")),
  data.categorise = function(p, df) list(finding("info", "Categories lose information", "Keep the original variable for models. People just either side of a cut are treated as different, and people within a group as the same.")),
  data.filter = function(p, df) { k <- tryCatch(sum(eval(parse(text = p$cond), df), na.rm = TRUE), error = function(e) NA); if (!is.na(k) && k < 0.5 * nrow(df)) list(finding("warn", "More than half the rows were removed", sprintf("%d of %d rows are kept. Report this in a flow chart, and ask who the result now applies to.", k, nrow(df)))) else list(finding("info", "Report the exclusions", "Give the number removed by each criterion.")) },
  data.reshape_long = function(p, df) list(finding("info", "Rows are no longer people", "Each person now has several rows. Use methods for repeated measurements, such as mixed models or GEE.")),
  data.reshape_wide = function(p, df) list(finding("info", "Empty cells are missing visits", "Check that they were missed and not lost in the data.")),
  desc.2by2calc = function(p, df) list(if (least_cell(p) < 5) finding("warn", "Small cells", "A count below 5 makes the large-sample intervals unreliable. Report an exact interval or test as well."), if (least_cell(p) == 0) finding("issue", "A zero cell", "At least one ratio is zero or cannot be estimated."),
    if (isTRUE((p$a + p$c) / (p$a + p$b + p$c + p$d) > 0.1) && !identical(p$design, "case control")) finding("info", "The outcome is common", "The odds ratio lies further from 1 than the risk ratio. Report the risk ratio.")),
  desc.rates = function(p, df) list(if (sum(as.numeric(df[[p$event]]), na.rm = TRUE) < 10) finding("warn", "Few events", "With fewer than 10 events a rate is unstable, whatever the person-time."), finding("info", "One rate for the whole period", "A single rate hides change over follow-up. If risk changes with time, look at survival curves too.")),
  desc.proportion = function(p, df) list(finding("info", "Who does this describe?", "The interval covers chance in a simple random sample. It does not cover people who refused or were never asked.")),
  desc.explore = function(p, df) { x <- df[[p$var]]; if (is.numeric(x) && length(x) > 10) { m <- mean(x, na.rm = TRUE); s <- stats::sd(x, na.rm = TRUE); k <- mean(((x - m) / s)^3, na.rm = TRUE); if (is.finite(k) && abs(k) > 1) list(finding("info", "Skewed", sprintf("%s has a long tail (skewness %.1f). Describe it with the median and quartiles.", p$var, k))) } },
  desc.direct = function(p, df) { e <- as.numeric(df[[p$events]]); if (any(e < 5, na.rm = TRUE)) list(finding("warn", "Strata with few events", sprintf("%d strata have fewer than 5 events. Their rates jump about and can weigh heavily. Consider wider age groups.", sum(e < 5, na.rm = TRUE)))) else list(finding("info", "One number for many strata", "Look at the stratum rates too. If the ratio between populations changes with age, the adjusted rate hides it.")) },
  desc.smr = function(p, df) list(finding("info", "Do not compare SMRs with each other", "Each uses its own population as weights. To compare two populations use direct standardisation or a Poisson model.")),
  desc.epicurve = function(p, df) list(finding("info", "Recent days may be incomplete", "Cases that began lately may not be reported yet, so a fall at the end can be false.")),
  desc.attack = function(p, df) list(finding("info", "Several exposures tested", sprintf("%d exposures were compared, so about %.1f would have p < 0.05 by chance alone. Look for a high attack rate in the exposed, a low one in the unexposed, and most cases exposed.", length(unlist(p$items)), 0.05 * length(unlist(p$items))))),
  desc.pyramid = function(p, df) list(finding("info", "Check the age groups", "Groups of unequal width make some bars look too long or too short.")),
  surv.interval = function(p, df) list(finding("info", "Visits must not depend on illness", "The method assumes that people did not come in early because they felt ill. If they did, the time of infection is biased.")),
  surv.rmst = function(p, df) list(finding("info", "The horizon is part of the question", "The difference is up to the chosen time and would be another number at another horizon. State it, and why you chose it.")),
  design.ss_cohort = function(p, df) c(size_review(p), list(if (abs(p$p1 - p$p0) < 0.02) finding("info", "A small difference", "A difference below 2 percentage points needs a very large study. Check that it would change practice."))),
  design.ss_cc = function(p, df) c(size_review(p), list(if (has(p$ratio) && p$ratio > 4) finding("info", "More than 4 controls per case", "Each further control adds very little power."))),
  design.ss_means = function(p, df) size_review(p),
  design.ss_precision = function(p, df) c(size_review(p), list(if (p$d >= p$p || p$d >= 1 - p$p) finding("issue", "The margin is wider than the prevalence", "The interval would reach 0% or 100%. Choose a smaller margin."), if (p$d < p$p && p$d > 0.5 * p$p) finding("warn", "A wide margin", "The margin is more than half the prevalence you expect."))),
  design.ss_survival = function(p, df) c(size_review(p), list(finding("info", "Events decide the power", "If events come more slowly than expected, follow people longer. Plan for that now."))),
  design.power = function(p, df) list(finding("info", "Do not use this after the study", "Power worked out from the effect you found says nothing that the p value did not. Use the confidence interval.")),
  design.power_sim = function(p, df) list(if (p$sims < 1000) finding("info", "Simulation error", sprintf("With %d simulations, power is known to within about %.0f points either way. Use 1,000 or more for the final figure.", as.integer(p$sims), 196 * sqrt(0.25 / p$sims))), finding("info", "Only as real as its world", "The simulated data have one confounder and no missing values. Real studies lose power to both.")),
  design.sample = function(p, df) list(finding("info", "Keep the weights", "The column .sampling_weight is needed in every analysis of this sample. Use Complex survey regression and estimates.")),
  design.plan = function(p, df) list(finding("info", "Written by rules", "The plan follows from the choices above and knows nothing else about your study. Discuss it with someone who knows the subject.")),
  design.ss_diag = function(p, df) list(if (p$prev < 0.05) finding("warn", "Rare disease", "Most of those tested will not have the disease. A two-stage design may be cheaper."), finding("info", "Two sample sizes", "Work out sensitivity and specificity separately and take the larger number of people.")),
  sim.markov = function(p, df) list(if (isTRUE(p$disc == 0) && p$cycles > 1) finding("info", "No discounting", "Costs and health in later years count as much as today's. Most guidelines ask for 3% or 3.5%."), finding("info", "No memory", "The risk of moving does not change with time in a state. If it does in reality, use the semi-Markov model.")),
  sim.abm = function(p, df) list(if (p$sims < 20) finding("info", "Few runs", sprintf("%d runs show the size of chance only roughly. Use 100 or more before you compare scenarios.", as.integer(p$sims))), finding("info", "Assumed contacts", "The network decides much of the result. Try another type and see whether your conclusion holds.")),
  learn.confounding = function(p, df) list(finding("info", "The truth is known here", "In real data you never see it. That is why the diagram and the choice of confounders must come before the analysis.")),
  learn.collider = function(p, df) list(finding("info", "Selection you did not make", "Hospital patients, volunteers and people still in follow-up are all selected groups. Ask what decided who is in the data.")),
  learn.sampling = function(p, df) list(finding("info", "One study is one draw", "Your own study is one of these dots, and nothing in it tells you which.")),
  clin.tests = function(p, df) list(finding("info", "Predictive values belong to this prevalence", "They will be different in a clinic where the disease is rarer or more common. Sensitivity and specificity travel better, but they too depend on who is tested.")),
  clin.roc = function(p, df) list(finding("warn", "The cut-off was chosen on these data", "Its sensitivity and specificity are too good here. Check it in other people before use."), finding("info", "Area is not usefulness", "Two markers with the same area can serve different purposes. Look at the part of the curve you would use.")),
  surveil.channel = function(p, df) { y <- length(unique(format(as.Date(as.character(df[[p$date]])), "%Y"))) - 1; if (y < 5) list(finding("warn", "Few earlier years", sprintf("The range is built from %d earlier years. Quartiles need at least 5 to mean much.", y))) else list(finding("info", "Epidemic years widen the range", "If an earlier year had an outbreak, build the range without it.")) },
  ts.decompose = function(p, df) list(finding("info", "A fixed season is assumed", "The pattern is made equal in every year. If the timing moved, some of that shows up in the remainder.")),
  burden.daly = function(p, df) { w <- as.numeric(df[[p$dw]]); list(if (any(w < 0 | w > 1, na.rm = TRUE)) finding("issue", "Disability weights outside 0 to 1", "A weight is 0 for full health and 1 for a state equal to death."), finding("info", "State the choices", "Name the source of the life expectancy and of the weights, and say that no age weights or discounting are used.")) },
  burden.paf = function(p, df) list(finding("warn", "Causal by definition", "The fraction means what it says only if the exposure causes the disease and the relative risk is free of confounding. With an adjusted relative risk, this formula is an approximation.")),
  psy.efa = function(p, df) { n <- sum(stats::complete.cases(df[, unlist(p$items)])); k <- length(unlist(p$items)); list(if (n < 5 * k) finding("warn", "Few people per item", sprintf("%d people for %d items. At least 5 to 10 per item is usual.", n, k)), finding("info", "Exploration only", "Confirm the structure in other people, with confirmatory factor analysis.")) },
  psy.irt = function(p, df) { n <- nrow(df); list(if (n < 200) finding("warn", "Few people", sprintf("%d people. Item parameters are usually unstable below a few hundred.", n)), finding("info", "One dimension is assumed", "Check it first with a factor analysis.")) },
  bias.selection = function(p, df) list(finding("info", "The chances are your assumption", "Nothing in the data tells you the selection probabilities. Try several believable sets and show them all."), if (abs(log(p$s_a * p$s_d / (p$s_b * p$s_c))) < 0.01) finding("info", "No bias in the odds ratio", "With these chances selection cancels out of the odds ratio.")),
  surveil.ewma = function(p, df) list(if (p$baseline < 20) finding("warn", "Short baseline", "The limits rest on fewer than 20 periods."), finding("info", "Season is not removed", "A seasonal rise will cross the limits. For seasonal series use the Farrington method.")),
  repro.fertility = function(p, df) list(finding("info", "A measure of one period", "It joins this year's rates at every age. No real group of women has lived through them.")))
review_all <- function(spec, p, df, r) {
  own <- r$review; rule <- .rules[[spec$id]]
  extra <- if (!is.null(rule)) tryCatch(rule(p, df), error = function(e) NULL)
  more <- tryCatch(general_review(spec, p, df, own), error = function(e) NULL)
  out <- c(own, extra, more); out <- out[!vapply(out, is.null, TRUE)]
  if (length(out)) out[order(match(vapply(out, function(f) f$level, ""), c("issue", "warn", "info")))] else out
}

# ---------- what each method is for, in words ----------
read_guide <- function(f = file.path(.dir, "guide.txt")) {
  if (!file.exists(f)) return(list())
  l <- readLines(f, encoding = "UTF-8", warn = FALSE); at <- grep("^# ", l); ends <- c(at[-1] - 1, length(l))
  g <- Map(function(a, b) { x <- l[a:b]; get <- function(k) { y <- grep(paste0("^", k, ": "), x, value = TRUE); if (length(y)) sub("^.: ", "", y[1]) }; many <- function(k) { y <- get(k); if (!is.null(y)) as.list(trimws(strsplit(y, " | ", fixed = TRUE)[[1]])) }
    list(when = get("w"), formula = get("f"), assume = many("a"), read = get("r"), mistakes = many("m")) }, at, ends)
  stats::setNames(g, sub("^# ", "", l[at]))
}
