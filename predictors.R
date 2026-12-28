# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Looks at the predictors before a model is fitted. Packages disagree about predictors that repeat each other: some leave
# a coefficient out, some stop, and some return numbers that mean nothing. Here the repeats are taken out first, in the same
# way for every method, and the result says so in plain words. Leaving out a variable whose content is entirely held by
# the others changes no fitted value and no other estimate.

# Which fields hold the predictors. Each group below is one equation: overlap is looked for within a group only.
#   sets    the fields, most important first
#   main    the variable the study is about. It is never left out; if the others settle its value, the method cannot answer
#   levels  FALSE where single categories must stay as they are
#   later   TRUE where only repeats of earlier variables may go, because the order has a meaning
.predictor_plan <- local({
  one <- function(..., main = NULL, levels = TRUE, later = FALSE) list(sets = list(c(...)), main = main, levels = levels, later = later)
  pr <- one("preds"); ad <- function(main, ...) one(..., main = main)
  list(reg.glm = pr, reg.multinom = pr, reg.ordinal = pr, reg.gee = pr, reg.mixed = pr, reg.quantile = pr, reg.robust = pr, reg.firth = pr, reg.survey = pr,
    reg.zeroinfl = list(sets = list("preds", "zpreds"), levels = TRUE, later = FALSE),
    reg.sequential = one("base", "b2", "b3", "b4", "b5", levels = FALSE, later = TRUE), reg.gam = one("linear"), reg.spline = ad("x", "adj"), reg.growth = pr, reg.wcr = pr, reg.twophase = pr,
    reg.influence = ad("exposure", "covs"), reg.fracpoly = ad("x", "covs"), reg.additive = ad("x", "adj"), reg.ordinalsteps = one("x"), reg.bootstrap = one("x"), reg.joint = one("test", "adj"),
    reg.within = ad("x", "adj"), reg.average = ad("x", "always", "maybe"),
    surv.cox = pr, surv.parametric = pr, surv.competing = pr, surv.interval = pr, surv.casecohort = pr, surv.ncc = pr, surv.recurrent = pr,
    causal.match = one("covs", main = "treat", levels = FALSE), causal.ipw = ad("treat", "covs"), causal.gcomp = ad("treat", "covs"), causal.tmle = ad("treat", "covs"), causal.iv = ad("exposure", "covs"),
    causal.mediation = ad("treat", "covs"), causal.gest = ad("exposure", "covs"), causal.scores = ad("x", "covs"), causal.did = one("covs"), causal.did_staggered = one("covs"),
    causal.msm = list(sets = list("l1", "l2", "l3", "l4"), levels = TRUE, later = FALSE), causal.tte = list(sets = list("covs", "swcovs"), levels = TRUE, later = FALSE),
    pred.model = pr, ts.dlnm = ad("exposure", "adj"), env.casecrossover = ad("exposure", "adj"), gen.assoc = ad("snp", "covs"), spatial.reg = pr, spatial.bym = one("covs"),
    nutri.energy = ad("nutrient", "covs"), design.sw_analysis = one("covs"), equity.decomp = pr, env.mixture = one("covs"), bias.mnar = pr,
    desc.matched = ad("exposure", "covs"), desc.interaction = one("covs", main = c("x", "z")), desc.outcomes = ad("exposure", "covs"), desc.ecologic = ad("exposure", "covs"), bias.measurement = one("covs", main = c("w", "x")), repro.ttp = ad("group", "covariates"))
})
# Methods made for many or overlapping predictors: nothing is left out except a variable with a single value.
.predictor_shrink <- list(reg.penalized = "preds", reg.bayes = "preds", reg.bayes_hier = "preds", pred.forest = "preds", reg.hier = c("x", "adj"), equity.maihda = c("dims", "covs"), bias.speccurve = "controls")
# Methods whose empty cells carry meaning, or that drop rows by their own rule: only the predictors decide which rows count.
.predictor_rows <- c("surv.interval", "reg.twophase", "bias.mnar", "surv.casecohort", "bias.measurement", "repro.ttp", "causal.tte", "causal.msm", "causal.did_staggered")

is_cat <- function(x) is.factor(x) || is.character(x)
# One column per category except the first, or the numbers themselves; centred and scaled so that units do not matter.
.columns <- function(x) {
  m <- if (is_cat(x)) { f <- droplevels(as.factor(x)); l <- levels(f); m <- vapply(l[-1], function(k) as.numeric(f == k), numeric(length(f))); m <- matrix(m, length(f)); colnames(m) <- l[-1]; m } else matrix(as.numeric(x), ncol = 1, dimnames = list(NULL, ""))
  m <- sweep(m, 2, colMeans(m)); sweep(m, 2, sqrt(colSums(m^2)), "/")
}
.width <- function(x) if (is_cat(x)) length(unique(as.character(x))) - 1L else 1L
# Is every column of `a` settled by the columns of `b`? The same tolerance as lm().
.settled <- function(a, b) if (!ncol(b)) rep(FALSE, ncol(a)) else sqrt(colSums(qr.resid(qr(b, tol = 1e-7), a)^2)) < 1e-7 * sqrt(colSums(a^2))
.and <- function(x, n = 5) { x <- if (length(x) > n) c(x[seq_len(n)], sprintf("%d others", length(x) - n)) else x; if (length(x) < 2) x else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)]) }

# Overlap among the predictors `v` of the complete rows `d`, with the main variables `main` always kept.
# `try` is the order in which they are considered for leaving out.
# Returns the variables to leave out, the categories to fold into the comparison category, and what repeats what.
find_overlap <- function(d, v, main = character(), levels = TRUE, later = FALSE, try = rev(v)) {
  out <- list(drop = character(), like = list(), fold = list(), same = list(), rank = NA_integer_, settled = NULL)
  all <- c(main, v); if (!length(all)) return(out)
  part <- lapply(d[all], .columns); X <- do.call(cbind, part); own <- rep(all, vapply(part, ncol, 1L)); lev <- unlist(lapply(part, colnames), use.names = FALSE)
  k <- qr(X, tol = 1e-7); out$rank <- k$rank; if (k$rank == ncol(X)) return(out)
  # The triangular factor holds the same relations between columns as the data, in far fewer rows.
  if (nrow(X) > ncol(X)) X <- qr.R(k)[, order(k$pivot), drop = FALSE]
  of <- function(x) X[, own %in% x, drop = FALSE]
  if (length(main) && length(v)) for (m in main) if (all(.settled(of(m), of(v)))) { alone <- v[vapply(v, function(u) all(.settled(of(m), of(u))), TRUE)]; out$settled <- list(main = m, by = if (length(alone)) alone[1] else v, alone = length(alone) > 0); return(out) }
  left <- v
  for (u in if (later) rev(v) else try) { rest <- c(main, if (later) v[seq_len(match(u, v) - 1L)] else setdiff(left, u)); if (!length(rest) || !all(.settled(of(u), of(rest)))) next
    left <- setdiff(left, u); one <- rest[vapply(rest, function(w) all(.settled(of(u), of(w))), TRUE)]
    out$drop <- c(out$drop, u); out$like[[u]] <- if (length(one)) one[1] else rest }
  # A variable that was named as the reason may itself have been left out afterwards: name one that stayed.
  for (u in out$drop) { stay <- c(main, left); one <- stay[vapply(stay, function(w) all(.settled(of(u), of(w))), TRUE)]; out$like[[u]] <- if (length(one)) one[1] else { need <- stay; for (w in rev(stay)) if (length(need) > 1 && all(.settled(of(u), of(setdiff(need, w))))) need <- setdiff(need, w); need } }
  if (!levels) return(out)
  keep <- own %in% c(main, left); idx <- which(keep); k <- qr(X[, idx, drop = FALSE], tol = 1e-7); if (k$rank == length(idx)) return(out)
  for (j in idx[k$pivot[(k$rank + 1L):length(idx)]]) { u <- own[j]; if (u %in% main) next; out$fold[[u]] <- c(out$fold[[u]], lev[j])
    inside <- as.character(d[[u]]) == lev[j]
    for (w in setdiff(c(main, left), u)) if (is_cat(d[[w]])) { l <- unique(as.character(d[[w]][inside])); if (length(l) == 1 && sum(as.character(d[[w]]) == l) == sum(inside)) { out$same[[u]] <- c(out$same[[u]], stats::setNames(sprintf("%s: %s", w, l), lev[j])); break } } }
  out
}

# Runs before the method. Returns the parameters and data to use, lines for the shown code, and notes for the review.
prepare_predictors <- function(spec, p, df) {
  same <- list(p = p, df = df, pre = character(), notes = list()); plan <- .predictor_plan[[spec$id]]; shrink <- .predictor_shrink[[spec$id]]; if (is.null(plan) && is.null(shrink)) return(same)
  sets <- if (is.null(plan)) list(shrink) else plan$sets; slots <- unlist(sets); main <- unique(unlist(p[plan$main])); pre <- character(); notes <- list(); note <- function(...) notes[[length(notes) + 1L]] <<- finding(...)
  # Variables named in typed terms stay as they are, because the typed text needs them.
  typed <- if (has(p$interactions)) all.vars(tryCatch(str2lang(gsub(",", "+", p$interactions)), error = function(e) quote(x)))
  chosen <- unique(unlist(p[slots])); if (!length(chosen)) return(same)
  twice <- intersect(main, chosen); if (length(twice)) fail(sprintf("%s is already the variable under study, so it cannot also be among the variables to adjust for. Take it out of that list and run again.", twice[1]))
  used <- if (spec$id %in% .predictor_rows) unique(c(main, chosen)) else used_vars(spec, p, df)
  empty <- used[vapply(df[used], function(x) all(is.na(x)), TRUE)]
  if (length(empty)) fail(sprintf("%s %s no values at all, so no row can be used. Leave %s out.", .and(empty), if (length(empty) == 1) "has" else "have", if (length(empty) == 1) "it" else "them"))
  row <- stats::complete.cases(df[, used, drop = FALSE]); n <- sum(row)
  if (!n) { gaps <- sort(colSums(is.na(df[used])), decreasing = TRUE); fail(sprintf("No row has a value for every variable you chose, so nothing is left to analyse. Most values are missing in %s. Leave out the variables with the most missing values, or fill the gaps in Data.", .and(sprintf("%s (%d of %d rows)", names(gaps)[gaps > 0], gaps[gaps > 0], nrow(df)), 3))) }
  d <- df[row, unique(c(used, chosen)), drop = FALSE]; many <- function(x) length(unique(x)) > 1
  y <- p$outcome; if (length(y) == 1 && y %in% names(d) && !many(d[[y]])) fail(sprintf("%s has the same value in all %d rows that can be used, so there is nothing to explain.%s", y, n, if (n < nrow(df)) sprintf(" The other %d rows miss a value in at least one of the variables you chose.", nrow(df) - n) else ""))
  for (m in main) if (!many(d[[m]])) fail(sprintf("%s has the same value in all %d rows that can be used, so its effect cannot be estimated.%s", m, n, if (n < nrow(df)) sprintf(" The other %d rows miss a value in at least one of the variables you chose.", nrow(df) - n) else ""))
  # What was left out no longer costs rows. If that brings rows back, look again at the larger set.
  again <- function() { if (sum(stats::complete.cases(df[, if (spec$id %in% .predictor_rows) unique(c(main, unlist(p[slots]))) else used_vars(spec, p, df), drop = FALSE])) == n || !length(unlist(p[slots]))) return(NULL)
    r <- prepare_predictors(spec, p, df); r$pre <- c(pre, r$pre); r$notes <- c(notes, r$notes); r }
  take <- function(v) for (s in slots) if (has(p[[s]])) p[[s]] <<- if (length(k <- setdiff(unlist(p[[s]]), v))) k
  const <- setdiff(chosen[!vapply(d[chosen], many, TRUE)], typed)
  if (length(const)) { take(const); pre <- c(pre, sprintf("# Left out, the same value in every row used: %s", paste(const, collapse = ", ")))
    note("warn", "Predictors with a single value", sprintf("%s %s the same value in all %d rows used, so there is nothing to compare. %s left out.", .and(const), if (length(const) == 1) "has" else "have", n, if (length(const) == 1) "It was" else "They were")); if (!is.null(r <- again())) return(r) }
  if (!is.null(plan)) for (s in sets) {
    s <- s[vapply(s, function(k) has(p[[k]]), TRUE)]; v <- unique(unlist(p[s])); if (!length(v)) next
    if (anyDuplicated(unlist(p[s]))) { seen <- character(); for (k in s) { x <- setdiff(unique(unlist(p[[k]])), seen); seen <- c(seen, x); p[[k]] <- if (length(x)) x } }
    w <- vapply(d[c(main, v)], .width, 1L); total <- sum(w)
    big <- names(w)[which.max(w)]; tight <- function(k) fail(sprintf("These predictors need %d coefficients, but only %d rows can be used%s. A model needs far more rows than coefficients. %sLeave out predictors, or join small categories.", k, n, if (n < nrow(df)) sprintf(" (%d more miss a value)", nrow(df) - n) else "", if (max(w) > 10) sprintf("%s alone has %d different categories. ", big, max(w) + 1L) else ""))
    if (total > 2000 && total >= n - 1) tight(total + 1L); if (as.numeric(total) * n > 6e7) next   # too large to check here: the method decides
    o <- find_overlap(d, v, main, plan$levels && !length(typed), plan$later, try = rev(v)[order(-colSums(is.na(df[rev(v)])))])   # of two copies, the one with more gaps goes
    # Counted data may use every row for a coefficient, as in a full cross table.
    counted <- has(p$weight) || grepl("^Poisson", p$type %||% ""); if (!counted && !is.na(o$rank) && o$rank >= n - 1) tight(o$rank + 1L)
    if (!is.null(o$settled)) fail(if (o$settled$alone) sprintf("%s carries the same information as %s, so the effect of %s cannot be separated from it. Take %s out of the list and run again.", o$settled$by, o$settled$main, o$settled$main, o$settled$by)
      else sprintf("The value of %s follows exactly from the other variables you chose (%s), so its effect cannot be separated from theirs. Take one or more of them out and run again.", o$settled$main, .and(o$settled$by)))
    drop <- setdiff(o$drop, typed)
    if (length(drop)) { take(drop); pre <- c(pre, sprintf("# Left out, carries the same information as %s: %s", vapply(o$like[drop], paste, "", collapse = " + "), drop))
      note("warn", "Predictors that carry the same information", paste0(paste(vapply(drop, function(u) { l <- o$like[[u]]
        if (length(l) == 1) sprintf("%s adds nothing to %s: knowing %s already tells you %s. %s was left out.", u, l, l, u, u) else sprintf("%s follows exactly from %s together. %s was left out.", u, .and(l), u) }, ""), collapse = " "), " This does not change what the model can say. If you would rather keep the one left out, untick the other and run again.")); if (!is.null(r <- again())) return(r) }
    for (u in names(o$fold)) { l <- o$fold[[u]]; x <- droplevels(as.factor(d[[u]])); base <- levels(x)[1]; pre_one <- sprintf("df$%s[df$%s %%in%% %s] <- %s  # cannot be told apart from other predictors", bt(u), bt(u), qv(l), q(base)); if (is.factor(df[[u]])) pre_one <- c(pre_one, sprintf("df$%s <- droplevels(df$%s)", bt(u), bt(u)))
      df <- run_code(paste(pre_one, collapse = "\n"), df)$df; pre <- c(pre, pre_one); s1 <- o$same[[u]]
      note("warn", "Categories that cannot be told apart", sprintf("%s: %s %s. No separate estimate exists, so %s counted with the comparison category (%s). The other estimates are not affected. To avoid this, leave out one of the overlapping predictors or join their categories in Data.", u, .and(l),
        if (length(s1) == length(l)) sprintf("%s exactly the same people as %s", if (length(l) == 1) "holds" else "hold", .and(unname(s1))) else sprintf("%s settled by the other predictors", if (length(l) == 1) "is" else "are"), if (length(l) == 1) "it is" else "they are", base)) }
    # How much data there is for each coefficient. Methods that count events themselves say so in their own words.
    if (spec$studio %in% c("Regress", "Survival") && o$rank >= 2 && identical(s, sets[[1]][sets[[1]] %in% s])) { small <- if (length(y) == 1 && y %in% names(d)) (if (length(unique(d[[y]])) == 2) min(table(as.character(d[[y]]))) else if (counted && is.numeric(d[[y]])) sum(d[[y]]) else n) else if (has(p$event) && has(p$time) && p$event %in% names(d) && many(d[[p$event]])) sum(as.character(d[[p$event]]) == pick_level(d[[p$event]], p$event_level)) else n; each <- small / o$rank
      if (each < 10) note("warn", "Too many predictors for the data", sprintf("The predictors need %d coefficients and there are %d %s, about %s for each. At least 10 to 20 is the usual advice. With fewer, estimates swing by chance and the model may not hold in other people. Use fewer predictors, chosen from subject knowledge, or join small categories.", o$rank, small, if (small == n) "rows" else if (counted || (has(p$event) && !has(y))) "events" else "rows in the smaller outcome group", if (each < 2) formatC(each, format = "f", digits = 1) else formatC(floor(each), format = "d"))) }
  }
  # These methods share one effect among variables that repeat each other. That is by design, but the separate numbers then mean little.
  if (is.null(plan) && !spec$id %in% c("equity.maihda", "bias.speccurve")) { v <- unique(unlist(p[slots])); if (length(v) > 1 && as.numeric(sum(vapply(d[v], .width, 1L))) * n < 6e7 && sum(vapply(d[v], .width, 1L)) < 2000) { o <- find_overlap(d, v, levels = FALSE)
    if (length(o$drop) && !is.na(o$rank) && o$rank < n - 1) note("warn", "Predictors that carry the same information", sprintf("%s. This method splits one effect between such predictors, so their separate numbers mean little. Leave out the repeats to read them.", paste(vapply(o$drop, function(u) sprintf("%s adds nothing to %s", u, .and(o$like[[u]])), ""), collapse = "; "))) } }
  for (ps in spec$params) if (ps$name %in% slots && isTRUE(ps$required) && !has(p[[ps$name]])) fail(sprintf("Nothing is left under \"%s\". %s", ps$label, paste(vapply(notes, function(f) f$assessment, ""), collapse = " ")))
  list(p = p, df = df, pre = pre, notes = notes)
}
