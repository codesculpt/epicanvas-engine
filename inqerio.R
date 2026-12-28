# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Exchange with Inqerio, the research-writing app. This file collects what a package needs from the open
# project and keeps the record of what was sent and received. The package itself is written and read by
# the desktop app, which is a separate program.

INQ_PLUMBING <- c("jsonlite", "svglite", "scales", "patchwork", "ragg", "withr")  # not part of the statistics, so not cited

# ---------- references for the packages used, from each package's own citation ----------
inq_citation <- function(pkg) tryCatch({
  cts <- suppressWarnings(utils::citation(pkg))
  plain <- function(x) { x <- paste(as.character(x), collapse = " "); trimws(gsub("[[:space:]]+", " ", gsub("\\\\(emph|pkg|code|proglang)|[{}]", "", x))) }
  unname(lapply(seq_along(cts), function(i) {
    b <- unclass(cts[i])[[1]]; f <- function(n) if (is.null(b[[n]])) NULL else plain(b[[n]])
    people <- unname(lapply(unclass(b$author), function(p) if (length(p$given)) list(family = plain(p$family), given = plain(p$given)) else list(literal = plain(c(p$family, p$given)))))
    list(id = paste0("epicanvas-", if (pkg == "base") "R" else pkg, if (i > 1) paste0("-", i) else ""), package = if (pkg == "base") "R" else pkg, bibtype = tolower(attr(b, "bibtype") %||% "manual"),
         title = f("title"), authors = people, year = f("year"), journal = f("journal"), booktitle = f("booktitle"), volume = f("volume"), number = f("number"), pages = f("pages"),
         publisher = f("publisher") %||% f("organization"), address = f("address"), doi = f("doi"), url = sub("[, ].*$", "", f("url") %||% ""), note = f("note"))
  }))
}, error = function(e) list())

# ---------- estimates as numbers ----------
# The saved result holds formatted tables. Inqerio links single estimates into sentences, so it needs the
# numbers themselves. They come from running the analysis's own recorded code once more on the same data.
INQ_MODEL_CALLS <- "\\b(lm|glm|glm\\.nb|coxph|lmer|glmer|geeglm|logistf|rma|t\\.test|wilcox\\.test|chisq\\.test|fisher\\.test|cor\\.test|kruskal\\.test|mcnemar\\.test|oneway\\.test|friedman\\.test)\\("
inq_num <- function(x) { x <- suppressWarnings(as.numeric(x)); if (length(x) != 1 || !is.finite(x)) NA_real_ else x }

inq_coefs <- function(b, se, df = NULL, p = NULL, lo = NULL, hi = NULL) {
  crit <- if (is.null(df)) stats::qnorm(.975) else stats::qt(.975, df); z <- b / se
  if (is.null(p)) p <- if (is.null(df)) 2 * stats::pnorm(-abs(z)) else 2 * stats::pt(-abs(z), df)
  lo <- lo %||% (b - crit * se); hi <- hi %||% (b + crit * se)
  unname(lapply(which(!is.na(b)), function(i) list(term = names(b)[i], estimate = inq_num(b[i]), se = inq_num(se[i]), p = inq_num(p[i]), lo = inq_num(lo[i]), hi = inq_num(hi[i]))))
}
inq_response_kind <- function(y) { u <- unique(stats::na.omit(as.numeric(y))); if (length(u) <= 2) "binary" else if (all(u >= 0 & u == round(u))) "count" else "continuous" }

inq_fitted <- function(o, name, V = NULL) {
  out <- list(engine = "r", name = name, cls = class(o)[1])
  if (inherits(o, "htest")) {
    est <- o$estimate; stat <- o$statistic
    return(c(out, list(htest = TRUE, method = as.character(o$method)[1], dataName = as.character(o$data.name)[1], statistic = inq_num(stat[1]), statName = names(stat)[1] %||% "",
      parameter = as.list(unname(as.numeric(o$parameter))), p = inq_num(o$p.value), estimates = unname(lapply(seq_along(est), function(i) list(name = names(est)[i] %||% "estimate", value = inq_num(est[i])))),
      lo = inq_num(o$conf.int[1]), hi = inq_num(o$conf.int[2]), nullValue = inq_num(o$null.value[1]), n = if (is.matrix(o$observed)) sum(o$observed) else NULL, minDim = if (is.matrix(o$observed)) min(dim(o$observed)) else NULL)))
  }
  if (inherits(o, "rma")) {
    b <- as.numeric(o$beta); nm <- rownames(o$beta); pr <- tryCatch(stats::predict(o), error = function(e) NULL)
    items <- lapply(seq_along(b), function(i) list(label = nm[i], est = inq_num(b[i]), se = inq_num(o$se[i]), lo = inq_num(o$ci.lb[i]), hi = inq_num(o$ci.ub[i]), p = inq_num(o$pval[i]), note = if (i == 1 && isTRUE(o$int.only)) "pooled effect" else "moderator"))
    test <- if (identical(o$test, "knha")) "Knapp-Hartung" else as.character(o$test)
    return(c(out, list(response = "yi", terms = list(), nobs = inq_num(o$k), coefs = lapply(items, function(i) list(term = i$label, estimate = i$est, se = i$se, p = i$p, lo = i$lo, hi = i$hi)),
      method = list(id = "meta", label = "Meta-analysis", cls = class(o)[1],
        stats = list(k = inq_num(o$k), est = inq_num(b[1]), se = inq_num(o$se[1]), lo = inq_num(o$ci.lb[1]), hi = inq_num(o$ci.ub[1]), p = inq_num(o$pval[1]), tau2 = inq_num(o$tau2), I2 = inq_num(o$I2), H2 = inq_num(o$H2),
                     Q = inq_num(o$QE), Qp = inq_num(o$QEp), piLo = if (length(pr$pi.lb) == 1) inq_num(pr$pi.lb) else NA_real_, piHi = if (length(pr$pi.ub) == 1) inq_num(pr$pi.ub) else NA_real_),
        facts = list(list(label = "Studies", value = as.character(o$k)), list(label = "Heterogeneity estimator", value = as.character(o$method)), list(label = "Test for the pooled effect", value = test)), items = items))))
  }
  tm <- function(x) as.list(attr(stats::terms(x), "term.labels")); fo <- function(x) paste(deparse(stats::formula(x), width.cutoff = 500L), collapse = " "); lhs <- function(x) paste(deparse(stats::formula(x)[[2]], width.cutoff = 500L), collapse = " ")
  base <- c(out, list(response = lhs(o), terms = tm(o), formula = fo(o), nobs = inq_num(tryCatch(stats::nobs(o), error = function(e) if (!is.null(o$n)) o$n[1] else length(stats::residuals(o))))))
  if (inherits(o, "coxph")) {
    s <- summary(o); b <- stats::coef(o); se <- sqrt(diag(as.matrix(o$var)))[seq_along(b)]; if (is.null(b)) return(NULL)
    base$nobs <- inq_num(o$n[1])
    return(c(base, list(robust = !is.null(o$naive.var), coefs = inq_coefs(b, se), fit = list(events = inq_num(s$nevent), aic = inq_num(tryCatch(stats::AIC(o), error = function(e) NA)), loglik = inq_num(utils::tail(o$loglik, 1)), concordance = inq_num(s$concordance[1])))))
  }
  if (inherits(o, "logistf")) {
    b <- stats::coef(o); base$nobs <- inq_num(o$n)
    return(c(base, list(family = "binomial", link = "logit", penalised = TRUE, responseKind = "binary", coefs = inq_coefs(b, sqrt(diag(stats::vcov(o))), p = o$prob, lo = o$ci.lower, hi = o$ci.upper))))
  }
  if (inherits(o, "merMod")) {
    ct <- stats::coef(summary(o)); fam <- tryCatch(stats::family(o), error = function(e) NULL)
    return(c(base, list(kind = "mixed", family = fam$family %||% "gaussian", link = fam$link %||% "identity", responseKind = inq_response_kind(stats::model.response(stats::model.frame(o))), coefs = inq_coefs(stats::setNames(ct[, 1], rownames(ct)), ct[, 2], df = if ("df" %in% colnames(ct)) ct[, "df"], p = if (any(grepl("^Pr\\(", colnames(ct)))) ct[, ncol(ct)]),
      fit = list(aic = inq_num(stats::AIC(o)), loglik = inq_num(as.numeric(stats::logLik(o)))))))
  }
  if (inherits(o, "lm") && !inherits(o, c("aov", "mlm"))) {
    b <- stats::coef(o); k <- names(b)[!is.na(b)]
    # Terms are matched by name: an aliased term can keep an empty row in the matrix.
    pick <- function(m) { m <- as.matrix(m); if (!is.null(rownames(m)) && all(k %in% rownames(m))) m[k, k, drop = FALSE] else if (nrow(m) == length(k)) m }
    own <- pick(if (inherits(o, "geeglm")) o$geese$vbeta else stats::vcov(o)); given <- if (is.matrix(V)) pick(V); used <- given %||% own; if (is.null(used)) return(NULL)
    robust <- inherits(o, "geeglm") || (!is.null(given) && !isTRUE(all.equal(unname(given), unname(own), tolerance = 1e-8)))
    fam <- if (inherits(o, "glm")) stats::family(o) else NULL; linear <- is.null(fam) || identical(fam$family, "gaussian"); s <- if (!inherits(o, "glm")) summary(o)
    return(c(base, list(family = if (is.null(fam)) "gaussian" else fam$family, link = if (is.null(fam)) "identity" else fam$link, robust = robust, responseKind = inq_response_kind(stats::model.response(stats::model.frame(o))),
      coefs = inq_coefs(b[k], unname(sqrt(diag(used))), df = if (linear && !robust) o$df.residual),
      levels = unname(lapply(names(o$xlevels), function(n) list(term = n, levels = as.list(o$xlevels[[n]])))),
      fit = list(aic = inq_num(tryCatch(stats::AIC(o), error = function(e) NA)), loglik = inq_num(tryCatch(as.numeric(stats::logLik(o)), error = function(e) NA)), df = inq_num(o$df.residual), r2 = if (!is.null(s)) inq_num(s$r.squared) else NULL, adjR2 = if (!is.null(s)) inq_num(s$adj.r.squared) else NULL))))
  }
  NULL
}

inq_models <- function(a, limit = 60) {
  code <- a$result$code %||% ""; no <- function(why) list(models = list(), reason = why)
  if (identical(a$engine, "Python") || !grepl(INQ_MODEL_CALLS, code)) return(no(NULL))
  if (is_stale(a)) return(no("The data changed after this analysis ran."))
  if (!is.null(corrected_since(a))) return(no("This method was corrected after this analysis ran. Run it again first."))
  if (!is.null(a$dataset) && isTRUE(.E$data[[a$dataset]]$absent)) return(no("The data for this analysis are not in the project."))
  moved <- Filter(function(k) !identical(k$version, tryCatch(as.character(utils::packageVersion(k$name)), error = function(e) NULL)), a$result$packages)
  if (length(moved)) return(no("Packages were updated after this analysis ran."))
  on.exit(setTimeLimit()); setTimeLimit(elapsed = limit, transient = TRUE)
  e <- tryCatch({ fresh_search(.E$methods[[a$method]]); suppressPackageStartupMessages(run_code(code, if (!is.null(a$dataset)) .E$data[[a$dataset]]$df)) }, error = function(e) e)
  setTimeLimit()
  if (inherits(e, "error")) return(no("The recorded code did not run again."))
  V <- tryCatch(e$V, error = function(x) NULL); models <- list(); objs <- setdiff(ls(e), c("df", "d"))
  for (n in objs) { o <- e[[n]]; m <- tryCatch(inq_fitted(o, paste0(n, "_", a$id), if (n == "fit") V), error = function(x) NULL); if (!is.null(m)) { m$object <- n; if (n == "fit" && isTRUE(m$robust) && is.matrix(V) && !inherits(o, "geeglm")) m$covariance <- "V"; models[[length(models) + 1]] <- m } }
  list(models = models, reason = NULL)
}

# ---------- code that runs outside Epicanvas ----------
# File paths on this computer never leave it: only the file name is kept.
inq_paths <- function(code) gsub("([\"'])(?:[A-Za-z]:[\\\\/]|/|\\\\\\\\)[^\"'\n]*[\\\\/]([^\"'\\\\/\n]+)\\1", "\\1\\2\\1", code, perl = TRUE)
inq_standalone <- function(a) {
  code <- a$result$code %||% ""; spec <- .E$methods[[a$method]]
  if (!nzchar(code)) return("It has no code of its own.")
  if (grepl("EPI_KERNEL", code, fixed = TRUE)) return("It runs in Epicanvas's own simulation engine.")
  if (any(vapply(spec$params, function(p) p$type %in% c("secret", "dataset"), TRUE))) return("It needs another data source.")
  if (identical(a$studio, "Data") && isTRUE(spec$transform)) return("It is a data preparation step.")
  NULL
}

# ---------- what a package is made from ----------
inq_person_level <- function(a, b, nrow_data) {
  n <- length(b$rows)
  identical(b$type, "table") && ((n >= 20 && !is.null(nrow_data) && n >= 0.5 * nrow_data) || (n > 0 && a$method %in% c("data.outliers", "data.duplicates", "data.linkage", "data.validate", "design.randomise", "design.sample")) ||
    (n > 0 && (grepl("^first rows", b$title %||% "", ignore.case = TRUE) || grepl("^(row|id|person|patient|participant|subject|record|name)$", unlist(b$columns)[1] %||% "", ignore.case = TRUE))))
}
inq_list <- function() lapply(unname(.E$analyses), function(a) {
  if (is.null(a$objects)) { a <- track_objects(a); .E$analyses[[a$id]] <<- a }
  nd <- if (!is.null(a$dataset) && !is.null(.E$data[[a$dataset]]) && !isTRUE(.E$data[[a$dataset]]$absent)) nrow(.E$data[[a$dataset]]$df)
  k <- c(table = 0L, plot = 0L); objs <- list()
  for (b in a$result$blocks) if (b$type %in% names(k)) { k[b$type] <- k[b$type] + 1L; oid <- sprintf("%s-%s-%d", a$id, if (b$type == "plot") "figure" else "table", k[[b$type]]); o <- a$objects[[oid]]
    objs[[length(objs) + 1]] <- list(id = oid, kind = if (b$type == "plot") "figure" else "table", title = b$title %||% "", rows = length(b$rows), version = o$version, person_level = inq_person_level(a, b, nd)) }
  list(id = a$id, title = a$title, studio = a$studio, dataset = a$dataset, time = a$time, stale = is_stale(a), corrected = !is.null(corrected_since(a)), objects = objs, interpretation = a$interpretation %||% "", approved = isTRUE(a$approved))
})
inq_source <- function(ids, include = NULL, models = TRUE) {
  ids <- intersect(unlist(ids), names(.E$analyses)); if (!length(ids)) fail("Choose at least one analysis.")
  pk <- character(); rows <- list(); sets <- character()
  for (id in ids) {
    a <- track_objects(.E$analyses[[id]]); .E$analyses[[id]] <- a; m <- .E$methods[[a$method]]; r <- a$result
    lab <- function(n) { for (ps in m$params) if (identical(ps$name, n)) return(ps$label); n }
    secret <- vapply(Filter(function(ps) identical(ps$type, "secret"), m$params), function(ps) ps$name, "")
    shown <- setdiff(names(Filter(function(v) has(v) && !identical(v, FALSE), a$params)), secret)
    settings <- lapply(shown, function(n) list(name = n, label = lab(n), value = as.list(inq_paths(as.character(unlist(a$params[[n]]))))))
    k <- c(table = 0L, plot = 0L); blocks <- list()
    for (b in r$blocks) { if (b$type %in% names(k)) { k[b$type] <- k[b$type] + 1L; b$id <- sprintf("%s-%s-%d", id, if (b$type == "plot") "figure" else "table", k[[b$type]]); o <- a$objects[[b$id]]; b$version <- o$version; b$hash <- o$hash }
      if (identical(b$type, "table") && length(b$rows) && !is.null(table_style())) { b$title <- table_title(a, k[["table"]], b); b$styled <- ts_inqerio(if (has(b$title)) b else c(b[setdiff(names(b), "title")], title = a$title), table_style(), a) }
      b$exact <- NULL; b$notes <- as.list(unlist(b$notes)); blocks[[length(blocks) + 1]] <- b }
    if (!identical(a$engine, "Python")) pk <- c(pk, vapply(r$packages, function(x) x$name, ""))
    if (!is.null(a$dataset)) sets <- c(sets, a$dataset)
    fm <- if (isTRUE(models)) inq_models(a) else list(models = list(), reason = NULL)
    rows[[length(rows) + 1]] <- list(id = id, title = a$title, method = a$method, studio = a$studio, engine = a$engine %||% "R", description = m$desc, assumptions = m$assumptions, validated = r$validated,
      dataset = a$dataset, simulated = on_simulated(a), data_version = a$data_version, settings = settings, seed = if (isTRUE(m$stochastic) || is.null(m)) a$seed, time = a$time, stale = is_stale(a), corrected = trimws(corrected_line(a)), packages = r$packages, review = r$review, warnings = r$warnings,
      interpretation = if (isTRUE(a$approved)) a$interpretation, blocks = blocks, code = inq_paths(r$code %||% ""), not_standalone = if (!identical(a$engine, "Python")) inq_standalone(a), models = fm$models, models_reason = fm$reason)
  }
  sets <- unique(sets)
  datasets <- lapply(sets, function(n) { d <- .E$data[[n]]; gone <- is.null(d) || isTRUE(d$absent)
    list(name = n, available = !gone, version = d$version, rows = if (!gone) nrow(d$df), variables = if (!is.null(d)) frame_schema(d$df) else list(), source = basename(as.character(d$source$label %||% "")), steps = lapply(d$steps, function(s) list(label = s$label, code = inq_paths(s$code)))) })
  pk <- setdiff(unique(pk), INQ_PLUMBING)
  used_r <- any(vapply(rows, function(x) !identical(x$engine, "Python"), TRUE))
  list(r_version = as.character(getRversion()), analyses = rows, datasets = datasets, citations = if (used_r) unlist(lapply(c("base", pk), inq_citation), recursive = FALSE) else list())
}
# The prepared data of one dataset, written only when the user chose to include it.
inq_data <- function(name, path) { d <- .E$data[[name]]; if (is.null(d) || isTRUE(d$absent)) fail("The data for ", name, " are not in this project."); list(columns = frame_write(d$df, path), rows = nrow(d$df)) }

# ---------- the record of packages sent and received, kept in the project ----------
inq_state <- function() {
  s <- .E$inqerio
  sent <- lapply(s$sent, function(p) { p$objects <- lapply(p$objects, function(o) { a <- .E$analyses[[o$analysis]]; now <- a$objects[[o$id]]
      o$state <- if (is.null(a) || is.null(now)) "removed" else if (!identical(now$hash, o$hash)) "changed" else if (is_stale(a) || !is.null(corrected_since(a))) "out_of_date" else "same"; o }); p })
  list(project_id = s$project_id, title = s$title, author = s$author, sent = unname(sent), received = unname(lapply(s$received, function(x) { x$body <- NULL; x })))
}
inq_record <- function(p) { s <- .E$inqerio %||% list(); s$project_id <- p$project_id; s$title <- p$title; s$author <- p$author; s$sent <- utils::tail(c(s$sent, list(p$package)), 50); .E$inqerio <- s; inq_state() }
inq_receive <- function(item) { s <- .E$inqerio %||% list(); s$received <- c(Filter(function(x) !identical(x$id, item$id), s$received), list(item)); .E$inqerio <- s; inq_state() }
inq_received <- function(id) { for (x in .E$inqerio$received) if (identical(x$id, id)) return(x); fail("That package is no longer in the project.") }
inq_forget <- function(id) { .E$inqerio$received <- Filter(function(x) !identical(x$id, id), .E$inqerio$received); inq_state() }
inq_handle <- function(method, p) switch(method,
  "inqerio.list" = inq_list(), "inqerio.source" = inq_source(p$ids, models = !identical(p$models, FALSE)), "inqerio.data" = inq_data(p$name, p$path), "inqerio.state" = inq_state(),
  "inqerio.record" = inq_record(p), "inqerio.receive" = inq_receive(p$item), "inqerio.received" = inq_received(p$id), "inqerio.forget" = inq_forget(p$id), fail("Unknown request: ", method))
