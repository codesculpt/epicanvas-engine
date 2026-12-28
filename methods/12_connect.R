# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Fourth batch: checking and linking data, follow-up time from dates, Bayesian multilevel models.
# Imports from other systems (REDCap, databases, DHIS2, cloud storage, the web) are in engine/connect.R.

new_dataset <- function(name, d, label) {
  nm <- make.names(if (has(name)) name else "imported"); if (!is.null(.E$data[[nm]])) nm <- make.unique(c(names(.E$data), nm))[length(.E$data) + 1]
  d <- tidy_df(as.data.frame(d, check.names = FALSE)); if (!nrow(d)) fail("The source returned no rows."); set_data(nm, d, source = list(label = label))
  list(tbl(data.frame(quantity = c("Dataset created", "Rows", "Columns"), value = c(nm, nrow(d), ncol(d))), "Imported"),
       tbl(data.frame(variable = names(d), type = vapply(d, function(v) class(v)[1], ""), missing = vapply(d, function(v) sum(is.na(v)), 0L)), "Variables"))
}
# ---------- checking ----------
register("data.validate", "Data", "Data validation rules", group = "Quality", pkgs = "validate",
  desc = "Checks the dataset against rules you write, one per line, such as age >= 0 or a date coming after another. Shows how many rows pass and fail each rule and lists the rows that fail.",
  validated = "validate (van der Loo, de Jonge).",
  assumptions = "A rule that cannot be evaluated because a value is missing is counted separately, not as a failure.",
  params = list(p_text("rules", "Rules, one per line", "age >= 0\nage <= 120\nbwt > 0", required = TRUE, long = TRUE, help = "Use variable names and R comparisons: >=, <=, ==, !=, %in%, is.na(), & and |. Example: discharge_date >= admission_date"), p_num("show", "List up to this many failing rows", 50, min = 0, max = 1000)),
  fn = function(p, df) {
    rl <- trimws(strsplit(p$rules, "\n")[[1]]); rl <- rl[nzchar(rl)]; if (!length(rl)) fail("Write at least one rule.")
    for (r in rl) { ex <- tryCatch(parse(text = r), error = function(e) fail("This rule is not valid: ", r)); bad <- setdiff(all.vars(ex), names(df)); if (length(bad)) fail("Rule uses a variable that is not in the dataset: ", paste(bad, collapse = ", "))
      if (any(c("system", "eval", "parse", "file", "unlink", "source", "library", "assign", "<-", "<<-", "::", ":::") %in% all.names(ex))) fail("This rule uses something that is not allowed: ", r)
      # The validate package drops what it does not take for a rule, and the results would then stand beside the wrong rules.
      if (!length(suppressWarnings(validate::validator(.data = data.frame(name = "r", rule = r))))) fail("This is not a rule, because it does not compare anything: ", r, ". Write a comparison, such as age >= 18.")
      no <- setdiff(all.names(ex, functions = TRUE), c(all.vars(ex), names(df))); no <- no[!vapply(no, exists, TRUE, envir = asNamespace("validate"), mode = "function")]; if (length(no)) fail("This rule uses a function that R does not know, ", no[1], "(): ", r) }
    code <- sprintf("rules <- validator(.data = data.frame(name = %s, rule = %s))\nchecked <- confront(df, rules)\nsummary_table <- summary(checked)\noutcome <- values(checked)", qv(paste0("rule", seq_along(rl))), qv(rl))
    e <- run_code(code, df); s <- e$summary_table
    t <- data.frame(rule = rl, rows = s$items, pass = s$passes, fail = s$fails, `cannot tell (missing)` = s$nNA, `fail (% of rows checked)` = ifelse(s$passes + s$fails > 0, 100 * s$fails / (s$passes + s$fails), NA), check.names = FALSE)
    out <- list(tbl(t, "Rules", digits = 1)); judged <- s$passes + s$fails > 0; o <- e$outcome
    if (is.matrix(o) && nrow(o) == nrow(df) && p$show > 0) { bad <- which(rowSums(!o, na.rm = TRUE) > 0); if (length(bad)) { k <- utils::head(bad, as.integer(p$show)); used <- unique(unlist(lapply(rl, function(r) all.vars(parse(text = r)))))
      out[[2]] <- tbl(cbind(row = k, `rules failed` = apply(!o[k, , drop = FALSE], 1, function(z) paste(which(z %in% TRUE), collapse = ", ")), df[k, used, drop = FALSE]), sprintf("Rows that fail a rule (%d in all)", length(bad))) } }
    res(out, code = code, review = list(if (any(!judged)) finding("issue", "A rule could not be checked", sprintf("%s: this could not be judged for any row. Its variables may be empty, or be text or categories where the rule expects numbers.", paste(rl[!judged], collapse = "; "))),
                                         if (any(judged & s$nNA > 0)) finding("warn", "Rows that could not be judged", sprintf("Number of rows by rule: %s. A value that the rule needs is missing there, so these rows neither pass nor fail.", paste(sprintf("%s (%d)", rl[judged & s$nNA > 0], as.integer(s$nNA[judged & s$nNA > 0])), collapse = "; "))),
                                         if (any(s$fails > 0)) finding("warn", "Some rows break a rule", "Check failing rows against the source records before analysis. If a value is impossible, set it to missing with a recorded step; do not delete the row silently.")
                                         else if (all(judged)) finding("info", "No row breaks a rule", "No row that could be checked breaks any rule. That shows the data are consistent with these rules, not that they are correct.")))
  })

register("data.linkage", "Data", "Probabilistic record linkage", group = "Quality", pkgs = "reclin2",
  desc = "Finds records in two datasets that belong to the same person when there is no shared identifier, by comparing names, dates and other fields and allowing for typing errors. Creates a linked dataset.",
  validated = "reclin2 (van der Laan): Fellegi-Sunter model fitted by EM, Jaro-Winkler comparison of text, one-to-one selection.",
  assumptions = "Fields agree more often for true matches than for chance pairs, and independently of each other given match status. Linkage errors bias later analyses; report the threshold and an estimate of false matches.",
  params = list(p_dataset("other", "Link the active dataset with"), p_text("fields", "Fields to compare (present in both, comma separated)", required = TRUE), p_text("block", "Only compare pairs that agree exactly on (optional)"),
                p_num("threshold", "Accept pairs with a match probability of at least", 0.9, min = 0.5, max = 0.9999), p_text("name", "Name for the linked dataset", "linked")),
  fn = function(p, df) {
    if (is.null(.E$data[[p$other]])) fail("Choose the second dataset."); y <- .E$data[[p$other]]$df; fl <- trimws(strsplit(p$fields, ",")[[1]]); bl <- if (has(p$block)) trimws(strsplit(p$block, ",")[[1]]) else NULL
    miss <- c(setdiff(c(fl, bl), names(df)), setdiff(c(fl, bl), names(y))); if (length(miss)) fail("Not present in both datasets: ", paste(unique(miss), collapse = ", "))
    code <- sprintf("a <- as.data.frame(df); b <- as.data.frame(other)\nfor (v in %s) { a[[v]] <- as.character(a[[v]]); b[[v]] <- as.character(b[[v]]) }\npairs <- %s\npairs <- compare_pairs(pairs, on = %s, default_comparator = cmp_jarowinkler(0.9), inplace = TRUE)\nmodel <- problink_em(reformulate(%s), data = pairs)\npairs <- predict(model, pairs = pairs, add = TRUE, type = \"all\")\npairs <- select_n_to_m(pairs, \"weight\", variable = \"selected\", threshold = 0)\npairs$accepted <- (pairs$selected & pairs$mpost >= %s) %%in%% TRUE   # a pair with a missing field has no probability and is not accepted\nlinked <- link(pairs, selection = \"accepted\")",
                    qv(fl), if (length(bl)) sprintf("pair_blocking(a, b, on = %s)", qv(bl)) else "pair(a, b)", qv(fl), qv(fl), p$threshold)
    e <- run_code(code, df, extra = list(other = y)); pr <- as.data.frame(e$pairs); acc <- pr[pr$accepted, ]; gap <- c(sum(!stats::complete.cases(e$a[, fl, drop = FALSE])), sum(!stats::complete.cases(e$b[, fl, drop = FALSE])))
    r <- new_dataset(p$name, as.data.frame(e$linked), sprintf("Linked with %s", p$other))
    t <- data.frame(quantity = c("Records in the active dataset", "Records in the second dataset", "Pairs compared", "Pairs accepted as the same person", "Expected false matches among them", "Lowest match probability accepted"),
                    value = c(nrow(df), nrow(y), nrow(pr), nrow(acc), if (nrow(acc)) sum(1 - acc$mpost) else 0, if (nrow(acc)) min(acc$mpost) else NA))
    res(tbl(t, "Linkage", digits = 3), r, plt(ggplot2::ggplot(pr, ggplot2::aes(weight)) + ggplot2::geom_histogram(bins = 40, fill = PAL[1], colour = "white") + ggplot2::scale_y_continuous(trans = "log1p") + ggplot2::labs(x = "Match weight", y = "Pairs (log scale)") + theme_epi(), "Match weights: true matches form the right-hand group"),
        code = code, review = list(if (any(gap > 0)) finding("warn", "Records with an empty field", sprintf("Records without a value in at least one of the fields that are compared: %d in this dataset and %d in %s. They were not linked with anyone, so true matches may be lost. Compare on fields that are complete, or fill the gaps first.", gap[1], gap[2], p$other)),
                                    finding("info", "Check a sample by hand", "Review a sample of accepted pairs near the threshold and of rejected pairs just below it. Report the estimated share of false matches."),
                                    if (!length(bl) && nrow(pr) > 2e6) finding("warn", "Many pairs", "Every record was compared with every other. Blocking on a reliable field, such as year of birth, is faster and usually more accurate.")))
  })

# ---------- follow-up time from dates ----------
register("surv.timeline", "Survival", "Set up follow-up time from dates", group = "Prepare", transform = TRUE,
  desc = "Turns dates into the two variables every survival method needs: time from the start of follow-up to the event or to last contact, and whether the event happened. Draws each person's follow-up so you can see that it is right.",
  validated = "Date arithmetic in base R. The picture shows the first people in the dataset exactly as computed.",
  assumptions = "The start date is when a person becomes at risk and under observation. Starting the clock earlier than that gives them time in which they could not have been counted as an event (immortal time).",
  params = list(p_var("origin", "Start of follow-up (date)"), p_var("event_date", "Date of the event (empty if it did not happen)"), p_var("last", "Date last known to be event-free (end of study, loss to follow-up or death from another cause)"),
                p_choice("unit", "Measure time in", c("days", "months", "years")), p_text("time_name", "Name for the time variable", "time", required = TRUE), p_text("status_name", "Name for the event variable", "status", required = TRUE)),
  fn = function(p, df) {
    per <- c(days = 1, months = 30.4375, years = 365.25)[[p$unit]]
    code <- sprintf("start <- as.Date(as.character(df$%s)); event <- as.Date(as.character(df$%s)); last <- as.Date(as.character(df$%s))\ndf$%s <- as.integer(!is.na(event) & (is.na(last) | event <= last))\ndf$%s <- as.numeric(ifelse(df$%s == 1, event, last) - as.numeric(start)) / %s",
                    bt(p$origin), bt(p$event_date), bt(p$last), bt(p$status_name), bt(p$time_name), bt(p$status_name), per)
    r <- xform(code, df, sprintf("Follow-up time (%s) and event from dates", p$unit), c(p$time_name, p$status_name)); d <- r$df; tm <- d[[p$time_name]]; st <- d[[p$status_name]]
    k <- utils::head(which(!is.na(tm)), 40); pd <- data.frame(person = factor(seq_along(k), rev(seq_along(k))), time = tm[k], what = ifelse(st[k] == 1, "Event", "Censored"))
    chk <- data.frame(check = c("People", "Events", "Censored", sprintf("Total follow-up (%s)", p$unit), "Time could not be computed (a date is missing)", "Negative time (end before start)", "Zero time", "Event dated after last contact (treated as censored)"),
                      value = c(nrow(d), sum(st == 1 & !is.na(tm)), sum(st == 0 & !is.na(tm)), sum(tm, na.rm = TRUE), sum(is.na(tm)), sum(tm < 0, na.rm = TRUE), sum(tm == 0, na.rm = TRUE), sum(!is.na(as.Date(as.character(df[[p$event_date]]))) & st == 0)))
    r$blocks <- c(list(tbl(chk, "Follow-up", digits = 1), plt(ggplot2::ggplot(pd, ggplot2::aes(time, person)) + ggplot2::geom_segment(ggplot2::aes(x = 0, xend = time, yend = person), colour = "#9aa3ad", linewidth = 0.6) + ggplot2::geom_point(ggplot2::aes(shape = what, colour = what), size = 2.4) + ggplot2::scale_shape_manual(values = c(Event = 16, Censored = 1)) + ggplot2::scale_colour_manual(values = c(Event = PAL[2], Censored = "#5b6672")) +
                        ggplot2::labs(x = sprintf("Time since start (%s)", p$unit), y = "Person (first 40)", shape = NULL, colour = NULL) + theme_epi() + ggplot2::theme(axis.text.y = ggplot2::element_blank()), "Each line is one person's follow-up", h = 6)), r$blocks)
    r$review <- c(r$review, list(if (any(tm < 0, na.rm = TRUE)) finding("issue", "Negative follow-up times", "Some people end before they start. Check those dates before any survival analysis."),
                                 if (any(tm == 0, na.rm = TRUE)) finding("warn", "Zero follow-up times", "Some people have no follow-up. Most survival methods drop them or misbehave; decide whether they belong in the analysis.")))
    r
  })

# ---------- Bayesian multilevel ----------
register("reg.bayes_hier", "Regress", "Bayesian multilevel (hierarchical) model", group = "Penalised and Bayesian", pkgs = "rstanarm", stochastic = TRUE,
  desc = "A regression for grouped data, such as patients within hospitals, fitted by Bayesian sampling. Gives the effects with credible intervals, how much groups differ, and an estimate for each group that borrows strength from the others.",
  validated = "rstanarm::stan_glmer (Stan Development Team), weakly informative default priors, four chains.",
  assumptions = "Group effects come from a normal distribution. Results are trustworthy only when the chains agree (R-hat below 1.01) and the effective sample size is adequate; both are checked.",
  params = list(p_var("outcome", "Outcome"), p_level("event", "Category that counts as the event, for a yes/no outcome", of = "outcome"), p_var("preds", "Predictors", multiple = TRUE, required = FALSE), p_var("group", "Grouping variable"),
                p_choice("family", "Type of outcome", c("continuous", "yes/no", "count")), p_num("iter", "Iterations per chain", 4000, min = 500, max = 20000), p_bool("force", "Show estimates even if the chains have not converged", FALSE)),
  fn = function(p, df) {
    vars <- c(p$outcome, unlist(p$preds), p$group); cc <- cc_note(df, vars); bin <- p$family == "yes/no"; ev <- if (bin) pick_level(df[[p$outcome]], p$event)
    fam <- c(continuous = "gaussian()", `yes/no` = "binomial()", count = "poisson()")[[p$family]]
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nd$.y <- %s\nfit <- stan_glmer(.y ~ %s + (1 | %s), data = d, family = %s, chains = 4, iter = %d, refresh = 0)\ndraws <- as.matrix(fit)\ndiag <- summary(fit)[, c(\"Rhat\", \"n_eff\")]",
                    qv(vars), if (bin) sprintf("as.integer(as.character(d$%s) == %s)", bt(p$outcome), q(ev)) else sprintf("d$%s", bt(p$outcome)), if (length(p$preds)) rhs(p$preds) else "1", bt(p$group), fam, as.integer(p$iter))
    e <- run_code(code, df); dg <- e$diag; rh <- max(dg[, "Rhat"], na.rm = TRUE); ne <- min(dg[, "n_eff"], na.rm = TRUE); ok <- rh < 1.01 && ne > 400
    if (!ok && !isTRUE(p$force)) return(res(txt(c("The chains have not converged, so the estimates are withheld.", sprintf("Largest R-hat %.3f (should be below 1.01); smallest effective sample size %.0f (should be above 400).", rh, ne), "Increase the iterations or simplify the model.")), code = code, review = list(finding("issue", "Convergence", "The sampler has not settled on one answer."))))
    dr <- e$draws; fx <- setdiff(colnames(dr)[!grepl("^b\\[|^Sigma|^sigma$", colnames(dr))], "(Intercept)"); tr <- if (p$family == "continuous") identity else exp
    sm <- function(v) c(stats::median(v), stats::quantile(v, c(.025, .975)))
    t <- if (length(fx)) data.frame(term = fx, t(vapply(fx, function(k) tr(sm(dr[, k])), c(0, 0, 0))), `probability effect is above none` = vapply(fx, function(k) mean(dr[, k] > 0), 0), check.names = FALSE) else NULL
    if (!is.null(t)) names(t)[2:4] <- c(if (p$family == "continuous") "estimate" else if (bin) "odds ratio" else "rate ratio", "lower", "upper")
    sg <- sqrt(dr[, grep("^Sigma", colnames(dr))[1]]); gcol <- grep("^b\\[", colnames(dr), value = TRUE)
    gt <- data.frame(group = sub("^b\\[\\(Intercept\\) [^:]*:(.*)\\]$", "\\1", gcol), t(vapply(gcol, function(k) sm(dr[, k]), c(0, 0, 0)))); names(gt)[2:4] <- c("difference from average", "lower", "upper"); gt <- gt[order(gt[[2]]), ]
    res(txt(c(cc$note, if (bin) sprintf("Event: %s = %s.", p$outcome, ev))), if (!is.null(t)) tbl(t, "Effects (posterior median and 95% credible interval)"),
        tbl(data.frame(quantity = c("Standard deviation between groups", "lower", "upper", "Groups", "Observations", "Largest R-hat", "Smallest effective sample size"), value = c(sm(sg), length(gcol), nrow(e$d), rh, ne)), "Variation between groups and sampling checks"),
        plt(ggplot2::ggplot(transform(gt, g = stats::reorder(group, gt[[2]]), est = gt[[2]]), ggplot2::aes(est, g)) + ggplot2::geom_vline(xintercept = 0, linetype = 2) + ggplot2::geom_linerange(ggplot2::aes(xmin = lower, xmax = upper), colour = PAL[1]) + ggplot2::geom_point(colour = PAL[1], size = 2) + ggplot2::labs(x = if (p$family == "continuous") "Difference from the average group" else "Difference from the average group (log scale)", y = NULL) + theme_epi(), "Group effects", h = max(3.5, 0.22 * nrow(gt) + 1.5)),
        code = code, review = list(missing_finding(cc), if (!ok) finding("issue", "Convergence", "The chains have not converged. Estimates are shown because you asked, but they are not reliable."), if (length(gcol) < 5) finding("warn", "Few groups", "With fewer than five groups the between-group variation is mostly determined by the prior.")))
  })

# ---------- drug utilisation ----------
register("pharm.adherence", "Clinical", "Medication adherence from dispensing records", group = "Pharmacoepidemiology", pkgs = "AdhereR",
  desc = "From pharmacy dispensing records, one row per supply, works out for each patient the share of days covered by medication, and how many patients reach a chosen level.",
  validated = "AdhereR (Dima, Dediu 2017): CMA1 (medication possession ratio between first and last supply) and CMA7 (proportion of days covered in the observation window, carrying over oversupply).",
  assumptions = "A supply dispensed is a supply taken. Hospital stays and switches between drugs are not accounted for unless coded in the data.",
  params = list(p_var("id", "Patient identifier"), p_var("date", "Date of dispensing"), p_var("duration", "Days of supply", kind = "numeric"), p_choice("measure", "Measure", c("Proportion of days covered (CMA7)", "Medication possession ratio (CMA1)")),
                p_num("window", "Observation window from the first dispensing (days)", 365, min = 30, max = 3650), p_num("level", "Adherent if at least (%)", 80, min = 1, max = 100)),
  fn = function(p, df) {
    cma <- if (grepl("CMA7", p$measure)) "CMA7" else "CMA1"
    code <- sprintf("d <- df[complete.cases(df[, %s]), %s]\nd$.date <- as.Date(as.character(d$%s))\nfit <- %s(data = d, ID.colname = %s, event.date.colname = \".date\", event.duration.colname = %s, followup.window.start = 0, observation.window.start = 0, observation.window.duration = %d, date.format = \"%%Y-%%m-%%d\")\nadherence <- getCMA(fit)",
                    qv(c(p$id, p$date, p$duration)), qv(c(p$id, p$date, p$duration)), bt(p$date), cma, q(p$id), q(p$duration), as.integer(p$window))
    e <- run_code(code, df); a <- e$adherence; v <- 100 * a$CMA; ok <- !is.na(v)
    t <- data.frame(measure = c("Patients", "Could not be computed (for example a single supply)", "Mean (%)", "Median (%)", "Lower quartile", "Upper quartile", sprintf("At least %s%% (share of patients, %%)", p$level)),
                    value = c(nrow(a), sum(!ok), mean(v[ok]), stats::median(v[ok]), stats::quantile(v[ok], .25), stats::quantile(v[ok], .75), 100 * mean(v[ok] >= p$level)))
    res(tbl(t, "Adherence", digits = 1), plt(ggplot2::ggplot(data.frame(v = pmin(v[ok], 150)), ggplot2::aes(v)) + ggplot2::geom_histogram(bins = 30, fill = PAL[1], colour = "white") + ggplot2::geom_vline(xintercept = p$level, linetype = 2) + ggplot2::labs(x = "Adherence (%)", y = "Patients") + theme_epi(), "Distribution of adherence"),
        code = code, review = list(if (cma == "CMA1" && any(v[ok] > 100)) finding("info", "Values above 100%", "The possession ratio exceeds 100% when patients collect early. The proportion of days covered caps this by carrying oversupply forward."),
                                    finding("info", "The 80% line", "Eighty percent is a convention, not a clinical threshold for every drug. Justify the level for the medicine in question.")))
  })
