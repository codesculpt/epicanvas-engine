# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Life tables from intervals, and follow-up split by age, calendar time and time since exposure.

.lifetable_code <- r"---(
life <- function(n1, died, lost, length) {
  n <- length(died); at <- numeric(n); at[1] <- n1; if (n > 1) for (i in 2:n) at[i] <- at[i - 1] - died[i - 1] - lost[i - 1]
  eff <- at - lost / 2                                             # people lost count for half the interval
  q <- ifelse(eff > 0, died / eff, NA); S <- cumprod(1 - q)
  se <- S * sqrt(cumsum(q / (eff * (1 - q))))                      # Greenwood
  data.frame(at, died, lost, eff, q, S, se, hazard = 2 * q / (length * (2 - q)))
}
)---"
.life_ci <- function(S, se, z = 1.96) { v <- se / (S * abs(log(S))); data.frame(lower = S^exp(z * v), upper = S^exp(-z * v)) }

register("surv.lifetable", "Survival", "Actuarial life table", group = "Non-parametric", pkgs = "survival",
  desc = "Survival by fixed intervals of time. Useful when you know only the interval in which people died or left, or when you want one row for each year of follow-up.",
  validated = "Szklo and Nieto, ch. 2 (first-year risk 2/8.5 with ten people). Gordis, ch. 6: formulas and the AIDS example.",
  assumptions = "Leaving the study has nothing to do with the risk of the event, and people leave evenly through each interval.",
  params = c(surv_params, list(p_var("group", "Compare groups (optional)", kind = "categorical", required = FALSE), p_num("width", "Length of each interval", 1, min = 0.000001), p_num("upto", "Stop at time (optional)", min = 0, required = FALSE))),
  fn = function(p, df) {
    vars <- c(p$time, p$event, p$group); cc <- cc_note(df, vars); top <- max(df[[p$time]], na.rm = TRUE); if (min(df[[p$time]], na.rm = TRUE) < 0) fail("Follow-up time cannot be negative."); end <- if (has(p$upto)) min(p$upto, top) else top; k <- ceiling(end / p$width + 1e-9); if (k > 200) fail("These intervals would give more than 200 rows. Choose longer ones.")
    code <- paste0(fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), ]
y <- {{y}}; d <- data.frame(time = y[, 1], event = y[, 2], group = {{g}})
breaks <- {{w}} * 0:{{k}}
)---", vars = qv(vars), y = surv_lhs(p, df), g = if (has(p$group)) sprintf("factor(d$%s)", bt(p$group)) else "factor(rep(\"all\", nrow(d)))", w = p$width, k = k), "\n", .lifetable_code, r"---(
tables <- lapply(split(d, d$group), function(x) {
  i <- cut(x$time, breaks, right = FALSE, include.lowest = TRUE)       # an interval holds its start, not its end
  cbind(from = head(breaks, -1), to = breaks[-1], life(nrow(x), as.vector(table(i[x$event == 1])), as.vector(table(i[x$event == 0])), diff(breaks)))
})
)---")
    e <- run_code(code, df); o <- do.call(rbind, lapply(names(e$tables), function(n) { t <- e$tables[[n]]; t <- t[t$at > 0, ]; cbind(group = n, t, .life_ci(t$S, t$se)) }))
    show <- data.frame(group = o$group, interval = paste(fmt_n(o$from), "to", fmt_n(o$to)), `at risk` = o$at, events = o$died, `left early` = o$lost, `effective number` = o$eff, `risk in the interval` = o$q, `survival to its end` = o$S, lower = o$lower, upper = o$upper, hazard = o$hazard, check.names = FALSE); if (!has(p$group)) show$group <- NULL
    pd <- rbind(data.frame(group = names(e$tables), to = 0, S = 1), o[, c("group", "to", "S")]); g <- ggplot2::ggplot(pd, ggplot2::aes(.data$to, .data$S, colour = .data$group)) + ggplot2::geom_line(linewidth = 0.9) + ggplot2::geom_point(size = 2) + ggplot2::scale_colour_manual(values = rep(PAL, 5), name = NULL) + ggplot2::ylim(0, 1) + ggplot2::labs(x = p$time, y = "Survival") + theme_epi(); if (!has(p$group)) g <- g + ggplot2::theme(legend.position = "none")
    last <- o[!duplicated(o$group, fromLast = TRUE), ]
    res(txt(paste(event_said(p, df), cc$note)), tbl(show, "Life table", "Effective number = at risk, less half of those who left. 95% intervals for survival on the log-log scale."), plt(g, "Survival at the end of each interval"), code = code,
        review = list(missing_finding(cc), if (any(o$lost > 0.2 * o$at & o$at > 5)) finding("warn", "Many people leave within an interval", "Counting them for half of it is a rough guess. Shorter intervals or Kaplan-Meier, which uses the exact times, are safer."), finding("info", "Exact times give more", "If you have exact times, Kaplan-Meier needs no assumption about when in the interval people left.")),
        interpretation = paste(sprintf("%sSurvival to time %s is %.1f%%.", if (has(p$group)) paste0(last$group, ": ") else "", fmt_n(last$to), 100 * last$S), collapse = " "))
  })

register("surv.lifetablecalc", "Survival", "Life table calculator (from counts)", group = "Non-parametric", data = FALSE,
  desc = "A life table from a published table: how many started, died and left in each interval. Also gives the rate and the exponential estimate for comparison.",
  validated = "Gordis, ch. 6: AIDS life table (survival 0.591, 0.317, 0.006). Szklo and Nieto, ch. 2: average population 5.5, 1.09 per person for two years.",
  assumptions = "Leaving the study has nothing to do with the risk of the event, and people leave evenly through each interval.",
  params = list(p_num("n", "People at the start", min = 1), p_table("rows", "Intervals, in order", "name, died (or had the event), left alive, length of the interval (optional, default 1)")),
  fn = function(p, df) {
    x <- typed(p$rows, c("died", "lost", "length"), "interval", optional = 1, what = "table of intervals"); x$d$length[is.na(x$d$length)] <- 1; whole(p$n, x$d$died, x$d$lost); if (any(x$d$length <= 0)) fail("Interval lengths must be above zero."); if (sum(x$d$died + x$d$lost) > p$n) fail("More people die or leave than there are at the start.")
    if (nrow(x$d) > 1 && any(utils::head(p$n - cumsum(x$d$died + x$d$lost), -1) <= 0)) fail("Nobody is left at the start of a later interval. Remove the empty intervals.")
    code <- paste0(x$code, if (grepl("NA", x$code)) "\nd$length[is.na(d$length)] <- 1", "\n", .lifetable_code, sprintf("out <- life(%s, d$died, d$lost, d$length)\nout$persontime <- d$length * (out$at - (out$died + out$lost) / 2)     # events and losses half way on average\nout$rate <- out$died / out$persontime\nout$exponential <- exp(-cumsum(out$rate * d$length))", p$n))
    e <- run_code(code); o <- e$out; ci <- .life_ci(o$S, o$se)
    res(tbl(data.frame(interval = x$d$interval, `at risk` = o$at, events = o$died, `left early` = o$lost, `effective number` = o$eff, `risk in the interval` = o$q, `survival in the interval` = 1 - o$q, `survival to its end` = o$S, SE = o$se, lower = ci$lower, upper = ci$upper, check.names = FALSE), "Life table", "Effective number = at risk, less half of those who left."), tbl(data.frame(interval = x$d$interval, `person-time` = o$persontime, rate = o$rate, `exponential survival` = o$exponential, check.names = FALSE), "The same follow-up as rates", "Person-time counts events and losses as half of the interval."), code = code,
      review = list(if (any(o$lost > 0.2 * o$at)) finding("warn", "Many people leave within an interval", "The result leans on the guess that they left half way through on average."), if (any(o$eff < 10)) finding("warn", "Few people left at the end", "The last rows rest on fewer than 10 people. Their survival is very uncertain.")), interpretation = sprintf("Survival to the end of %s is %.1f%% (95%% CI %.1f%% to %.1f%%).", utils::tail(x$d$interval, 1), 100 * utils::tail(o$S, 1), 100 * utils::tail(ci$lower, 1), 100 * utils::tail(ci$upper, 1)))
  })

register("surv.lexis", "Survival", "Rates by age, calendar time and exposure (person-years split)", group = "Prepare", pkgs = "Epi",
  desc = "Splits each person's follow-up over age and calendar bands, and into time before and after they became exposed. Gives rates in each cell and a rate ratio adjusted for age and period.",
  validated = "Epi::Lexis and splitLexis; person-years checked by hand. Immortal time as in Modern Epidemiology, ch. 33 (2.7 with the time in the wrong place, 2.4 when it is counted).",
  assumptions = "The rate is constant within each cell.",
  params = list(p_var("birth", "Date of birth", kind = "date"), p_var("entry", "Date follow-up starts", kind = "date"), p_var("exit", "Date follow-up ends", kind = "date"), p_var("event", "Event at the end of follow-up"), p_level("event_level", "Category that counts as the event", of = "event"),
                p_var("exposed", "Date the exposure began (optional)", kind = "date", required = FALSE, help = "Leave the cell empty for people who were never exposed."), p_num("lag", "Years before exposure can have an effect", 0, min = 0, help = "Time soon after the start of exposure then counts as unexposed."), p_num("age", "Width of the age bands (years)", 10, min = 1), p_num("period", "Width of the calendar bands (years)", 5, min = 1), p_num("units", "Report rates per", 1000, min = 1)),
  fn = function(p, df) {
    need <- c(p$birth, p$entry, p$exit, p$event); cc <- cc_note(df, need); ev <- pick_level(df[[p$event]], p$event_level); dt <- function(v) sprintf("as.Date(as.character(d$%s))", bt(v))
    code <- fill(r"---(
d <- df[complete.cases(df[, {{need}}, drop = FALSE]), ]
year <- function(x) 1970 + as.numeric(x) / 365.25                 # dates as decimal years
d <- data.frame(id = seq_len(nrow(d)), birth = year({{birth}}), entry = year({{entry}}), exit = year({{exit}}), event = as.integer(as.character(d${{event}}) == {{ev}}), start = {{start}})
bad <- sum(d$exit <= d$entry | d$birth > d$entry); d <- d[d$exit > d$entry & d$birth <= d$entry, ]
d$start[is.na(d$start)] <- Inf
# Follow-up before the exposure counts as unexposed, follow-up after it as exposed
before <- transform(d, exit = pmin(exit, start), event = event * (exit <= start), exposure = "unexposed")
after <- transform(d, entry = pmax(entry, start), exposure = "exposed")
parts <- rbind(before, after); parts <- parts[parts$exit > parts$entry, ]
L <- Epi::Lexis(entry = list(period = entry, age = entry - birth), exit = list(period = exit), exit.status = event, id = seq_len(nrow(parts)), data = parts)
ages <- {{aw}} * floor(min(L$age) / {{aw}}):ceiling(max(L$age + L$lex.dur) / {{aw}})
periods <- {{pw}} * floor(min(L$period) / {{pw}}):ceiling(max(L$period + L$lex.dur) / {{pw}})
s <- Epi::splitLexis(Epi::splitLexis(L, ages, time.scale = "age"), periods, time.scale = "period")
s <- data.frame(age = factor(floor(s$age / {{aw}} + 1e-9) * {{aw}}), period = factor(floor(s$period / {{pw}} + 1e-9) * {{pw}}), exposure = factor(s$exposure, c("unexposed", "exposed")), years = s$lex.dur, event = as.integer(s$lex.Xst == 1))
cells <- aggregate(cbind(event, years) ~ age + period + exposure, s, sum)
)---", need = qv(need), birth = dt(p$birth), entry = dt(p$entry), exit = dt(p$exit), event = bt(p$event), ev = q(ev), start = if (has(p$exposed)) sprintf("year(%s) + %s", dt(p$exposed), p$lag) else "NA_real_", aw = p$age, pw = p$period)
    if (has(p$exposed)) code <- paste0(code, r"---(
total <- aggregate(cbind(event, years) ~ exposure, s, sum)
fit <- glm(event ~ exposure + age + period + offset(log(years)), family = poisson, data = cells, subset = years > 0)
# The mistake to avoid: all follow-up of anyone who was ever exposed counted as exposed
ever <- d$start < d$exit; naive <- c(sum(d$event[ever]) / sum((d$exit - d$entry)[ever]), sum(d$event[!ever]) / sum((d$exit - d$entry)[!ever]))
immortal <- sum(pmax(pmin(d$start, d$exit) - d$entry, 0)[ever]))---")
    e <- run_code(code, df); if (!nrow(e$s)) fail("No follow-up is left. Check the order of the dates."); U <- p$units; cell <- function(by) { a <- stats::aggregate(e$s[, c("event", "years")], e$s[, by, drop = FALSE], sum); a$rate <- U * a$event / a$years; a }
    band <- function(f, w) { v <- as.numeric(as.character(f)); if (w == 1) as.character(v) else paste(v, "to", v + w - 1) }; tidy <- function(a) { if (!is.null(a$age)) a$age <- band(a$age, p$age); if (!is.null(a$period)) a$period <- band(a$period, p$period); names(a) <- sub("^event$", "events", sub("^years$", "person-years", sub("^rate$", paste("rate per", fmt_n(U)), names(a)))); a }
    a1 <- cell(c("age", "period")); a1 <- a1[order(a1$age, a1$period), ]; expo <- has(p$exposed); ex <- NULL; rr <- NULL
    if (expo) { if (nrow(e$total) < 2 || any(e$total$event == 0)) fail("Both exposed and unexposed time need at least one event."); t <- e$total; r <- t$event / t$years; b <- summary(e$fit)$coefficients["exposureexposed", 1:2]; f <- function(l, k) exp(l + c(0, -1.96, 1.96) * k)
      m <- rbind(f(log(r[2] / r[1]), sqrt(sum(1 / t$event))), f(b[1], b[2]), c(e$naive[1] / e$naive[2], NA, NA)); rr <- data.frame(analysis = c("Exposure as it changes over time", "The same, adjusted for age and period", "Wrong: ever exposed counts as exposed from the start"), `rate ratio` = m[, 1], lower = m[, 2], upper = m[, 3], check.names = FALSE); ex <- tidy(cell("exposure")) }
    res(txt(paste(sprintf("%s people, %s person-years, %d events.", nrow(e$d), format(round(sum(e$s$years)), big.mark = ","), sum(e$s$event)), cc$note)), if (expo) list(tbl(ex, "Before and after exposure"), tbl(rr, "Rate ratio, exposed against unexposed time")), tbl(tidy(cell("age")), "By age"), plt({ v <- cell(if (expo) c("age", "exposure") else "age"); v$x <- as.numeric(as.character(v$age)) + p$age / 2; if (!expo) v$exposure <- "all"; v <- v[v$event > 0, ]; g <- ggplot2::ggplot(v, ggplot2::aes(.data$x, .data$rate, colour = .data$exposure)) + ggplot2::geom_line(linewidth = 0.9) + ggplot2::geom_point(size = 2.2) + ggplot2::scale_y_log10() + ggplot2::scale_colour_manual(values = PAL, name = NULL) + ggplot2::labs(x = "Age", y = paste("Rate per", fmt_n(U))) + theme_epi(); if (expo) g else g + ggplot2::theme(legend.position = "none") }, "Rate by age"), tbl(tidy(a1), "By age and calendar period"), code = code,
        review = list(missing_finding(cc), if (e$bad > 0) finding("warn", "Dates in the wrong order", sprintf("%d people were left out because follow-up ends before it starts, or starts before birth.", e$bad)), if (expo && e$immortal > 0) finding("info", "Immortal time was put in the right place", sprintf("People who were later exposed had %s person-years before that. They had to survive that time to become exposed, so it counts as unexposed.", format(round(e$immortal, 1), big.mark = ","))), if (any(e$cells$event == 0)) finding("info", "Empty cells", "Some cells have no events. Wider bands give steadier rates.")),
        interpretation = if (expo) sprintf("Adjusted for age and period, the rate during exposed time is %.2f times the rate during unexposed time (95%% CI %.2f to %.2f).", rr[2, 2], rr[2, 3], rr[2, 4]) else sprintf("The overall rate is %.2f per %s person-years.", U * sum(e$s$event) / sum(e$s$years), fmt_n(U)))
  })
