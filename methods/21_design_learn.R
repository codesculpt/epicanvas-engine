# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Choosing controls, response rates, looking at a trial early, risk assessment, clusters near a source, and demonstrations of ideas.

register("design.ratio", "Design", "How many controls for each case?", group = "Sample size and power", data = FALSE,
  desc = "What each extra control per case adds, and the ratio that gives the most information for the money.",
  validated = "Efficiency r/(r + 1) (Szklo and Nieto, ch. 1, Gordis, ch. 7, Modern Epidemiology, ch. 11: four controls per case give 80%); cheapest ratio is the square root of the cost ratio (Modern Epidemiology, ch. 11). Power confirmed by simulation.",
  params = list(p_num("or", "Odds ratio to detect", 2, min = 0.01), p_num("p0", "Exposure among controls (%)", 20, min = 0.1, max = 99.9), p_num("power", "Power (%)", 80, min = 50, max = 99.9), p_num("alpha", "Two-sided significance level", 0.05, min = 0.0001, max = 0.5), p_num("c1", "Cost of one case", 1, min = 0.0001), p_num("c0", "Cost of one control", 1, min = 0.0001), p_num("cases", "Cases available (optional)", min = 1, required = FALSE)),
  fn = function(p, df) {
    if (p$or == 1) fail("An odds ratio of 1 cannot be detected with any size.")
    code <- fill(r"---(
r <- c(1, 2, 3, 4, 5, 6, 10); p0 <- {{p0}} / 100; or <- {{or}}; p1 <- or * p0 / (1 + p0 * (or - 1))
za <- qnorm(1 - {{a}} / 2); zb <- qnorm({{pw}} / 100)
size <- function(r) { m <- (p1 + r * p0) / (1 + r); (za * sqrt((1 + 1 / r) * m * (1 - m)) + zb * sqrt(p1 * (1 - p1) + p0 * (1 - p0) / r))^2 / (p1 - p0)^2 }
out <- data.frame(r, efficiency = r / (r + 1), cases = ceiling(size(r)), controls = ceiling(r * size(r)))       # efficiency: against unlimited controls
out$cost <- out$cases * {{c1}} + out$controls * {{c0}}
best <- sqrt({{c1}} / {{c0}})                                # controls per case that give the most for the money
{{av}}
)---", p0 = p$p0, or = p$or, a = p$alpha, pw = p$power, c1 = p$c1, c0 = p$c0, av = if (has(p$cases)) sprintf("power <- function(r) { m <- (p1 + r * p0) / (1 + r); pnorm((abs(p1 - p0) * sqrt(%s) - za * sqrt((1 + 1 / r) * m * (1 - m))) / sqrt(p1 * (1 - p1) + p0 * (1 - p0) / r)) }\nout$power <- power(r)", p$cases) else ""); e <- run_code(code); o <- e$out
    t <- data.frame(`controls per case` = o$r, `precision (%)` = 100 * o$efficiency, `cases needed` = o$cases, `controls needed` = o$controls, `total cost` = o$cost, check.names = FALSE); if (has(p$cases)) t[[sprintf("power with %s cases (%%)", fmt_n(p$cases))]] <- 100 * o$power; cv <- data.frame(r = seq(0.5, 10, 0.1)); cv$y <- 100 * cv$r / (cv$r + 1)
    res(tbl(t, "What more controls give", "Precision is compared with an unlimited number of controls.", digits = 1), plt(ggplot2::ggplot(cv, ggplot2::aes(.data$r, .data$y)) + ggplot2::geom_vline(xintercept = e$best, linetype = 2, colour = PAL[2]) + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::ylim(0, 100) + ggplot2::labs(x = "Controls per case", y = "Precision (%)") + theme_epi(), "Little is gained beyond four"), tbl(data.frame(measure = "Controls per case with the most information for the money", value = e$best), "At these costs"), code = code,
      review = list(finding("info", "Beyond four controls per case the gain is small", "Going from four to unlimited controls can only add a fifth to the precision, near an odds ratio of 1. With a strong effect or a rare exposure, more controls can still help."), if (min(o$cases * e$p0) < 5) finding("warn", "Few exposed people expected", "The formula is rough when fewer than 5 exposed people are expected.")),
      interpretation = sprintf("At these costs the best ratio is about %s %s per case. With four controls per case you need %d cases and %d controls.", fmt_n(e$best, 1), if (abs(e$best - 1) < 0.05) "control" else "controls", as.integer(o$cases[4]), as.integer(o$controls[4])))
  })

register("design.match", "Design", "Select matched controls", group = "Allocation and sampling", stochastic = TRUE, transform = TRUE,
  desc = "Picks controls for a case-control study, or unexposed people for a cohort, that match on the variables you choose. Matches each case to its own controls, or matches the groups as a whole.",
  validated = "Every match is checked against the rule in the tests (Szklo and Nieto, ch. 1, Gordis, ch. 7, Modern Epidemiology, ch. 11 on individual and frequency matching).",
  assumptions = "The matching variables are known for everyone before selection.",
  params = list(p_var("status", "Case or control (or exposed or not)"), p_level("case", "Category of the cases (or the exposed)", of = "status"), p_level("other", "Category of the controls (needed with more than two categories)", of = "status"), p_choice("way", "Match", c("each case with its own controls", "the groups as a whole (frequency matching)")), p_var("exact", "Same category of", multiple = TRUE, required = FALSE), only_if(p_var("near", "Close in value of (optional)", kind = "numeric", required = FALSE), "way", "each case with its own controls"), only_if(p_num("within", "Within this distance", min = 0, required = FALSE), "way", "each case with its own controls"), p_num("ratio", "Controls per case", 1, min = 1, max = 20)),
  fn = function(p, df) {
    ex <- unlist(p$exact); if (!length(ex) && !has(p$near)) fail("Choose at least one variable to match on."); if (has(p$near) && !has(p$within)) fail("Give the largest distance allowed."); cs <- pick_level(df[[p$status]], p$case); one <- startsWith(p$way, "each"); if (!one && !length(ex)) fail("Frequency matching needs categories. Cut a number into groups first.")
    rest <- setdiff(unique(as.character(stats::na.omit(df[[p$status]]))), cs); if (!length(rest)) fail("There is nobody to choose controls from: ", p$status, " is always ", cs, "."); if (length(rest) > 1 && !has(p$other)) fail(p$status, " has more than two categories. Choose the category of the controls."); ct <- if (has(p$other)) as.character(p$other) else rest; if (!ct %in% rest) fail("The controls must be another category than the cases.")
    whole(p$ratio, .what = "Controls per case")
    code <- paste0(fill("ok <- complete.cases(df[, {{v}}, drop = FALSE]); case <- ok & as.character(df${{s}}) == {{c}}; pool <- ok & as.character(df${{s}}) == {{ct}}\ngroup <- {{g}}", v = qv(unique(c(p$status, ex, if (one) p$near))), s = bt(p$status), c = q(cs), ct = q(ct), g = if (length(ex)) sprintf("as.character(interaction(df[%s], drop = TRUE, sep = \" / \"))", qv(ex)) else "rep(\"all\", nrow(df))"), "\n", if (one) fill(r"---(
set <- rep(NA_integer_, nrow(df)); order_ <- which(case)[sample.int(sum(case))]; value <- {{near}}
for (k in seq_along(order_)) { i <- order_[k]
  free <- which(pool & is.na(set) & group == group[i] & abs(value - value[i]) <= {{w}})
  if (!length(free)) next
  free <- free[sample.int(length(free))]; free <- free[order(abs(value[free] - value[i]))]            # nearest first, ties at random
  set[c(i, head(free, {{r}}))] <- k }
df$.matched_set <- set; df <- df[!is.na(set), , drop = FALSE]; df <- df[order(df$.matched_set), , drop = FALSE]
)---", near = if (has(p$near)) paste0("df$", bt(p$near)) else "rep(0, nrow(df))", w = if (has(p$near)) p$within else 0, r = as.integer(p$ratio)) else fill(r"---(
want <- {{r}} * table(group[case]); take <- unlist(lapply(names(want), function(g) { i <- which(pool & group == g); i[sample.int(length(i), min(length(i), want[[g]]))] }))
df$.matching_group <- group; df <- df[sort(c(which(case), take)), , drop = FALSE]
)---", r = as.integer(p$ratio)))
    r <- xform(code, df, paste("Select", if (one) "matched" else "frequency matched", "controls"), if (one) ".matched_set" else ".matching_group"); k <- as.integer(p$ratio)
    is <- function(d, v) as.character(d[[p$status]]) %in% v; whole_row <- stats::complete.cases(df[, unique(c(p$status, ex, if (one) p$near)), drop = FALSE]); all <- sum(is(df, cs)); known <- sum(is(df, cs) & whole_row)
    if (one) { held <- table(r$df$.matched_set[is(r$df, ct)]); matched <- length(held) } else { make_up <- table(r$df$.matching_group[is(r$df, cs) & !is.na(r$df$.matching_group)]); want <- k * make_up; held <- table(factor(r$df$.matching_group[is(r$df, ct)], names(want))); matched <- known }
    if (!sum(held)) fail("No case found a control. Match on fewer variables, or allow a larger distance.")
    t <- if (one) data.frame(result = c("Cases in the data", "Left out: a matching variable is missing", "Left out: no control fits", "Cases kept, with at least one control", if (k > 1) sprintf("Of these, with fewer than %d controls", k), "Controls selected"), number = c(all, all - known, known - matched, matched, if (k > 1) sum(held < k), sum(held)))
      else data.frame(group = names(want), cases = as.numeric(make_up), `controls wanted` = as.numeric(want), `controls found` = as.numeric(held), check.names = FALSE)
    gone <- all - matched; few <- if (one) sum(held < k) else sum(held < want)
    r$blocks <- c(list(tbl(t, "How the matching went")), r$blocks)
    r$review <- c(if (gone) list(finding("warn", "Cases left out", sprintf("%d of %d cases are not in the matched data. The study then describes only the cases that remain.", gone, all))), if (few) list(finding("warn", "Fewer controls than asked for", if (one) sprintf("%d %s fewer than %d controls. They still count in a matched analysis.", few, if (few == 1) "case has" else "cases have", k) else sprintf("In %d of the matching groups there were not enough controls, so cases and controls are not alike in make-up. Adjust for the matching variables in the analysis.", few))))
    r
  })

register("design.response", "Design", "Response rates and room for non-response bias", group = "Planning", data = FALSE,
  desc = "Response, cooperation, contact and refusal rates from the final status of everyone you approached, and how far the result could be off if the missing people differ.",
  validated = "Rate definitions of the American Association for Public Opinion Research (RR1 to RR3); bounds checked by hand (Modern Epidemiology, ch. 24).",
  params = list(p_num("I", "Complete interviews", min = 1), p_num("P", "Partial interviews", 0, min = 0), p_num("R", "Eligible, refused", 0, min = 0), p_num("NC", "Eligible, never reached", 0, min = 0), p_num("O", "Eligible, could not take part", 0, min = 0, help = "For example because of illness or language."), p_num("U", "Not known if eligible", 0, min = 0), p_num("N", "Not eligible", 0, min = 0), p_num("prev", "Prevalence in those who took part (%)", min = 0, max = 100, required = FALSE, help = "Optional.")),
  fn = function(p, df) {
    whole(p$I, p$P, p$R, p$NC, p$O, p$U, p$N)
    code <- fill(r"---(
I <- {{I}}; P <- {{P}}; R <- {{R}}; NC <- {{NC}}; O <- {{O}}; U <- {{U}}; N <- {{N}}
known <- I + P + R + NC + O; e <- known / (known + N)                        # share eligible, among those whose status is known
rates <- c(`Response rate, strictest (RR1)` = I / (known + U), `Response rate, counting partial interviews (RR2)` = (I + P) / (known + U),
  `Response rate, with eligibility estimated (RR3)` = I / (known + e * U), `Cooperation rate (of those reached who could take part)` = (I + P) / (I + P + R), `Refusal rate` = R / (known + U), `Contact rate` = (I + P + R + O) / (known + U))
rr <- rates[[3]]
)---", I = p$I, P = p$P, R = p$R, NC = p$NC, O = p$O, U = p$U, N = p$N); if (has(p$prev)) code <- paste0(code, sprintf("\nfound <- %s / 100; ratio <- c(0.5, 0.75, 1, 1.5, 2)                         # prevalence in the missing, against those who took part\nif_missing <- rr * found + (1 - rr) * pmin(1, ratio * found); bounds <- rr * found + (1 - rr) * c(0, 1)", p$prev)); e <- run_code(code)
    res(tbl(data.frame(measure = names(e$rates), `value (%)` = 100 * unname(e$rates), check.names = FALSE), "Rates", digits = 1), if (has(p$prev)) list(tbl(data.frame(`prevalence in the missing` = paste(e$ratio, "times"), `true prevalence (%)` = 100 * e$if_missing, check.names = FALSE), "If the people missing are different", "Prevalence in people who are missing, compared with those who took part.", digits = 1), tbl(data.frame(measure = c("Nobody missing has it", "Everybody missing has it"), `prevalence (%)` = 100 * e$bounds, check.names = FALSE), "The furthest it could be", digits = 1)), code = code,
      review = list(if (e$rr < 0.6) finding("warn", "Low response", "Compare what you know of the people who did not take part, such as age, sex and area, with those who did."), finding("info", "A high response rate does not prove a good sample, nor a low one a bad sample", "What matters is whether taking part goes with what you measure."), finding("info", "Say which rate you report", "The definitions differ by many points when eligibility is often unknown.")),
      interpretation = sprintf("The response rate is %.0f%% by the strictest definition and %.0f%% with eligibility estimated.", 100 * e$rates[[1]], 100 * e$rr))
  })

register("design.interim", "Design", "Interim looks: when to stop a trial", group = "Sample size and power", data = FALSE, pkgs = "mvtnorm",
  desc = "Each look at the data is another chance to be fooled. Gives the limits to use at every look so that the overall error stays where you set it, and how much larger the trial must be.",
  validated = "Lan and DeMets (1983) spending functions; the five-look O'Brien-Fleming type boundary starts at 4.88 and ends at 2.03, and the Pocock type starts at 2.44. Gordis, ch. 11 on stopping rules.",
  assumptions = "Looks are planned by the amount of information (events or people), not by what the data show.",
  params = list(p_choice("rule", "Rule", c("O'Brien-Fleming type (strict early)", "Pocock type (similar at every look)")), p_num("k", "Number of looks, with the last", 3, min = 2, max = 10), p_text("times", "Times of the looks (%) (optional)", help = "For example 40, 70, 100. Empty: evenly spaced."), p_num("alpha", "Overall two-sided significance level", 0.05, min = 0.0001, max = 0.5), p_num("power", "Power (%)", 80, min = 50, max = 99.9), p_num("n", "Size without interim looks (optional)", min = 1, required = FALSE)),
  fn = function(p, df) {
    tt <- num(strsplit(p$times %||% "", ",")[[1]]); tt <- tt[!is.na(tt)]; if (!length(tt)) tt <- 100 * seq_len(p$k) / p$k; if (length(tt) != p$k || is.unsorted(tt, strictly = TRUE) || tt[1] <= 0 || abs(utils::tail(tt, 1) - 100) > 1e-6) fail(sprintf("Give %d rising percentages that end with 100.", as.integer(p$k)))
    code <- fill(r"---(
t <- {{t}} / 100; k <- length(t); alpha <- {{a}} / 2                                    # each side
spend <- function(t) {{s}}
R <- outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))                          # correlation of the test statistics
exact <- mvtnorm::Miwa(steps = 256)
inside <- function(b, drift = 0) { m <- seq_along(b); if (length(b) == 1) pnorm(b - drift * sqrt(t[1])) - pnorm(-b - drift * sqrt(t[1])) else
  mvtnorm::pmvnorm(-b, b, mean = drift * sqrt(t[m]), corr = R[m, m], algorithm = if (length(b) <= 6) exact else mvtnorm::GenzBretz(abseps = 1e-7, maxpts = 2e5))[1] }
set.seed(1); b <- c()
b[1] <- -qnorm(spend(t[1])); for (j in 2:k) b[j] <- uniroot(function(x) (1 - inside(c(b, x))) - 2 * spend(t[j]), c(0.1, 12), tol = 1e-6)$root   # spend a little of the error at each look
nominal <- 2 * pnorm(-b)
# Drift (true effect over its error at the end) that gives the wanted power, against a trial with one look
drift <- uniroot(function(d) 1 - inside(b, d) - {{pw}} / 100, c(0.5, 8), tol = 1e-5)$root; plain <- qnorm(1 - alpha) + qnorm({{pw}} / 100); inflation <- (drift / plain)^2
stop_h1 <- sapply(1:k, function(j) 1 - inside(b[1:j], drift)); each <- diff(c(0, stop_h1)); expected <- inflation * (sum(t * each) + (1 - stop_h1[k]))
naive <- 1 - inside(rep(qnorm(1 - alpha), k))                                            # error if the usual limit were used every time
)---", t = lit(tt), a = p$alpha, pw = p$power, s = if (startsWith(p$rule, "O'B")) "2 * pnorm(-qnorm(1 - alpha / 2) / sqrt(t))" else "alpha * log(1 + (exp(1) - 1) * t)"); e <- run_code(code)
    o <- data.frame(look = seq_len(e$k), `information (%)` = 100 * e$t, `stop if z is beyond` = e$b, `stop if p is below` = format(signif(e$nominal, 3), scientific = FALSE, trim = TRUE), `error spent so far` = 2 * e$spend(e$t), `chance to have stopped (%)` = 100 * e$stop_h1, check.names = FALSE); o[[4]] <- vapply(e$nominal, function(v) if (v < 1e-7) formatC(v, format = "e", digits = 1) else formatC(v, format = "f", digits = if (v < 0.001) 7 else 4), ""); s <- data.frame(measure = c("Largest size, against a trial with one look (times)", "Average size if the effect is real (times)", "Error if you used the usual limit at every look (%)"), value = c(e$inflation, e$expected, 100 * e$naive)); if (has(p$n)) s <- rbind(s, data.frame(measure = c("Largest size", "Average size if the effect is real"), value = ceiling(p$n * c(e$inflation, e$expected))))
    res(tbl(o, "Limits at each look", "The chance to have stopped is for a real effect of the size planned for."), plt(ggplot2::ggplot(data.frame(x = 100 * e$t, b = e$b), ggplot2::aes(.data$x, .data$b)) + ggplot2::geom_hline(yintercept = c(-1, 1) * stats::qnorm(1 - p$alpha / 2), linetype = 2, colour = "grey55") + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::geom_point(colour = PAL[1], size = 2.6) + ggplot2::geom_line(ggplot2::aes(y = -.data$b), colour = PAL[1], linewidth = 1) + ggplot2::geom_point(ggplot2::aes(y = -.data$b), colour = PAL[1], size = 2.6) + ggplot2::labs(x = "Information (%)", y = "Test statistic (z)") + theme_epi(), "Stop outside the lines"), tbl(s, "What the looks cost"), code = code,
      review = list(finding("info", "Trials stopped early exaggerate", "An effect that crosses the limit early is on average too large. Report it with that warning."), finding("info", "Fix the plan before the first look", "Write down the rule, the timing and who sees the data. An independent committee should look, not the investigators."), if (!startsWith(p$rule, "O'B")) finding("info", "The last look pays for the early ones", sprintf("At the end p must be below %.4f, so a final p of 0.04 would not count.", utils::tail(e$nominal, 1)))),
      interpretation = sprintf("%s At the end, p must be below %.4f. Using 0.05 at every look would give a %.0f%% chance of a false alarm.", if (e$nominal[1] < 1e-7) "At the first look the limit is so strict that the trial would in practice never stop." else sprintf("Stop at the first look only if p is below %s.", o[[4]][1]), utils::tail(e$nominal, 1), 100 * { if (abs(p$alpha - 0.05) < 1e-9) e$naive else 1 - e$inside(rep(stats::qnorm(0.975), e$k)) }))
  })

register("env.risk", "Burden", "Environmental risk assessment", group = "Burden of disease", data = FALSE,
  desc = "From concentrations in water, food, soil or air to daily dose, hazard quotient and lifetime cancer risk, one row for each substance or route, added up.",
  validated = "Dose and risk equations of the United States Environmental Protection Agency (Risk Assessment Guidance for Superfund); arithmetic checked by hand. Modern Epidemiology, ch. 30.",
  assumptions = "Risks of different substances add up. Below the reference dose no harm is expected; for cancer, risk is in proportion to dose at low doses.",
  params = list(p_table("rows", "Substances or routes", "name, concentration (mg per litre, kg or cubic metre), daily intake (litres, kg or cubic metres), reference dose (mg/kg/day; 0 if none), cancer slope factor (per mg/kg/day; 0 if none)"), p_num("days", "Days exposed in a year", 350, min = 1, max = 366), p_num("years", "Years exposed", 26, min = 0.01), p_num("weight", "Body weight (kg)", 80, min = 0.5), p_num("life", "Lifetime, for cancer (years)", 70, min = 1), p_num("pop", "People exposed (optional)", min = 1, required = FALSE)),
  fn = function(p, df) {
    x <- typed(p$rows, c("conc", "intake", "rfd", "slope"), "source", optional = 1, what = "table of substances", blank = "rfd"); d <- x$d; d$rfd[is.na(d$rfd)] <- 0; if (any(d[-1] < 0, na.rm = TRUE)) fail("Values cannot be negative."); if (all(d$rfd == 0) && all(is.na(d$slope) | d$slope == 0)) fail("Give a reference dose or a slope factor for at least one row.")
    code <- paste0(x$code, fill(r"---(

d$slope[is.na(d$slope)] <- 0; d$rfd[is.na(d$rfd)] <- 0; days <- {{d}}; years <- {{y}}; weight <- {{w}}; life <- {{l}}
d$dose <- d$conc * d$intake * days * years / (weight * years * 365)            # average daily dose while exposed, mg/kg/day
d$lifetime <- d$conc * d$intake * days * years / (weight * life * 365)         # the same, spread over a lifetime
d$quotient <- ifelse(d$rfd > 0, d$dose / d$rfd, NA)
d$risk <- ifelse(d$slope > 0, 1 - exp(-d$lifetime * d$slope), NA)
)---", d = p$days, y = p$years, w = p$weight, l = p$life)); e <- run_code(code); d <- e$d; HI <- sum(d$quotient, na.rm = TRUE); R <- sum(d$risk, na.rm = TRUE); g <- function(v) ifelse(is.na(v), "", trimws(formatC(v, format = "g", digits = 3))); hh <- any(d$rfd > 0); cr <- any(d$slope > 0)
    res(tbl(data.frame(source = d$source, `daily dose (mg/kg)` = g(d$dose), `hazard quotient` = g(d$quotient), `lifetime cancer risk` = g(d$risk), `cancers per million people` = ifelse(is.na(d$risk), "", fmt_n(1e6 * d$risk, 1)), check.names = FALSE), "Each source"), tbl(data.frame(measure = c(if (hh) "Hazard index (sum of the quotients)", if (cr) "Lifetime cancer risk, all sources", if (cr) "Cancers per million people", if (cr && has(p$pop)) "Extra cancers in the people exposed, over a lifetime"), value = c(if (hh) g(HI), if (cr) g(R), if (cr) fmt_n(1e6 * R, 1), if (cr && has(p$pop)) fmt_n(R * p$pop, 2))), "All together"), code = code,
      review = list(if (hh && HI > 1) finding("warn", "Hazard index above 1", "The dose is above the level thought to be safe. This is not a probability of harm; the higher the number, the less margin is left. If the sources act on different organs, look at them one by one."), if (cr && R > 1e-4) finding("warn", "Cancer risk above 1 in 10,000", "Regulators usually act above this level."), if (cr && R <= 1e-4 && R > 1e-6) finding("info", "Between 1 in a million and 1 in 10,000", "This is the range in which regulators weigh costs and benefits."), finding("info", "Meant to be cautious", "Slope factors are upper limits, often from animals at high doses. The true risk is probably lower and may be zero."), if (cr && p$years < 1) finding("warn", "Short exposure", "Slope factors were made for exposure over many years.")),
      interpretation = paste(c(if (hh) sprintf("The hazard index is %s, %s 1.", g(HI), if (HI > 1) "above" else "below"), if (cr) sprintf("The lifetime cancer risk is about %s in a million.", fmt_n(1e6 * R, if (1e6 * R < 10) 1 else 0))), collapse = " "))
  })

register("spatial.focus", "Spatial", "Excess of disease near a source", group = "Clusters", stochastic = TRUE,
  desc = "Is disease more common close to a plant, mast or road? Tests whether the rate falls with distance, without choosing a radius after seeing the data.",
  validated = "Stone's (1988) maximum ratio test with Monte Carlo p, and the score test of Waller and Lawson; error rate checked by simulation (Modern Epidemiology, ch. 30 on clusters).",
  assumptions = "Expected counts already allow for age and other known risks. The source was suspected before anyone looked at the map.",
  params = list(p_var("cases", "Observed cases in the area", kind = "numeric"), p_var("expected", "Expected cases, or population", kind = "numeric"), p_var("distance", "Distance from the source", kind = "numeric"), p_num("sims", "Simulated maps", 4999, min = 99, max = 99999)),
  fn = function(p, df) {
    vars <- c(p$cases, p$expected, p$distance); cc <- cc_note(df, vars); if (anyDuplicated(vars)) fail("Choose three different variables."); if (any(df[[p$expected]] <= 0, na.rm = TRUE)) fail("Expected counts must be above zero."); if (any(df[[p$distance]] < 0, na.rm = TRUE)) fail("Distances cannot be negative."); whole(df[[p$cases]]); if (cc$used < 5) fail("At least five areas are needed."); use <- df[stats::complete.cases(df[, vars, drop = FALSE]), ]
    if (sum(use[[p$cases]]) == 0) fail("There are no cases in these areas."); if (length(unique(use[[p$distance]])) < 3) fail("At least three different distances are needed to see whether disease falls with distance.")
    code <- fill(r"---(
d <- df[complete.cases(df[, {{vars}}, drop = FALSE]), ]; d <- data.frame(obs = d${{o}}, exp = d${{e}}, dist = d${{x}}); d <- d[order(d$dist), ]
d$exp <- d$exp * sum(d$obs) / sum(d$exp)                                   # compare areas with each other, not with an outside rate
last <- !duplicated(d$dist, fromLast = TRUE)                               # areas at the same distance enter together
stone <- function(o) max((cumsum(o) / cumsum(d$exp))[last])                # highest ratio in any circle around the source
middle <- if (median(d$dist) > 0) median(d$dist) else mean(d$dist); near <- 1 / (d$dist + middle / 10); score <- function(o) sum(near * (o - d$exp))
sims <- rmultinom({{n}}, sum(d$obs), d$exp)                                # the same number of cases, spread by chance alone
T1 <- stone(d$obs); T2 <- score(d$obs)
p_stone <- (1 + sum(apply(sims, 2, stone) >= T1 - 1e-12)) / ({{n}} + 1); p_score <- (1 + sum(colSums(near * (sims - d$exp)) >= T2 - 1e-12)) / ({{n}} + 1)
ratio <- cumsum(d$obs) / cumsum(d$exp); at <- which(last)[which.max(ratio[last])]
ring <- cut(d$dist, unique(quantile(d$dist, 0:5 / 5)), include.lowest = TRUE); rings <- aggregate(cbind(obs, exp) ~ ring, cbind(d, ring), sum)
fit <- glm(obs ~ dist + offset(log(exp)), family = poisson, data = d)
)---", vars = qv(vars), o = bt(p$cases), e = bt(p$expected), x = bt(p$distance), n = as.integer(p$sims)); e <- run_code(code, df); r <- e$rings; b <- summary(e$fit)$coefficients["dist", 1:2]; ci <- t(vapply(seq_len(nrow(r)), function(i) stats::poisson.test(r$obs[i], r$exp[i])$conf.int[1:2], numeric(2))); pd <- data.frame(x = e$d$dist[e$last], y = e$ratio[e$last])
    res(txt(cc$note), tbl(data.frame(test = c("Stone's test (highest ratio in any circle)", "Score test (more cases where distance is small)"), statistic = c(e$T1, e$T2), p = c(e$p_stone, e$p_score)), "Is there an excess near the source?"), tbl(data.frame(distance = as.character(r$ring), observed = r$obs, expected = r$exp, ratio = r$obs / r$exp, lower = ci[, 1], upper = ci[, 2]), "By distance", "Expected counts are scaled so that they add up to the observed cases. A ratio above 1 means more than in the other areas, not more than elsewhere."), plt(ggplot2::ggplot(pd, ggplot2::aes(.data$x, .data$y)) + ggplot2::geom_hline(yintercept = 1, linetype = 2, colour = "grey55") + ggplot2::geom_step(colour = PAL[1], linewidth = 1) + ggplot2::labs(x = "Distance from the source", y = "Observed / expected within that distance") + theme_epi(), "Circles around the source"), tbl(data.frame(measure = c("Radius of the circle with the highest ratio", "Ratio inside it", "Rate ratio for one more unit of distance"), estimate = c(e$d$dist[e$at], e$T1, exp(b[1])), lower = c(NA, NA, exp(b[1] - 1.96 * b[2])), upper = c(NA, NA, exp(b[1] + 1.96 * b[2]))), "Size"), code = code,
        review = list(missing_finding(cc), finding("warn", "Was the source chosen before the map?", "If someone saw a group of cases first and then looked for a source nearby, the p values mean little."), finding("info", "Distance is a poor stand-in for exposure", "Wind, water and time spent at home matter. Measure exposure if you can."), if (sum(e$d$obs) < 20) finding("warn", "Few cases", "With fewer than 20 cases only a very strong excess can be found.")),
        interpretation = sprintf("The highest ratio is %.2f, within a distance of %s (p %s).", e$T1, fmt_n(e$d$dist[e$at]), sub("^([0-9])", "= \\1", fmt_p(e$p_stone))))
  })

# ---------- demonstrations ----------
register("learn.casecontrol", "Learn", "What a case-control odds ratio estimates", group = "Statistical ideas", data = FALSE,
  desc = "Take one cohort and choose controls in three ways. The same formula then gives the odds ratio, the risk ratio or the rate ratio of the full cohort.",
  validated = "Exact expected counts; Modern Epidemiology, ch. 8 and Szklo and Nieto, ch. 3 on control sampling.",
  params = list(p_num("n1", "Exposed people", 1000, min = 10), p_num("n0", "Unexposed people", 1000, min = 10), p_num("r1", "Rate in the exposed (per 100 person-years)", 12, min = 0.01), p_num("r0", "Rate in the unexposed (per 100 person-years)", 4, min = 0.01), p_num("years", "Years of follow-up", 5, min = 0.1)),
  fn = function(p, df) {
    code <- fill(r"---(
N <- c({{n1}}, {{n0}}); rate <- c({{r1}}, {{r0}}) / 100; T <- {{y}}            # exposed, unexposed
risk <- 1 - exp(-rate * T); cases <- N * risk; time <- cases / rate        # expected cases and person-time
truth <- c(OR = (risk[1] / (1 - risk[1])) / (risk[2] / (1 - risk[2])), RR = risk[1] / risk[2], IRR = rate[1] / rate[2])
controls <- list(cumulative = N - cases, base = N, density = time)         # who can be a control, up to a sampling fraction
or <- sapply(controls, function(k) (cases[1] / cases[2]) / (k[1] / k[2]))
)---", n1 = p$n1, n0 = p$n0, r1 = p$r1, r0 = p$r0, y = p$years); e <- run_code(code)
    res(tbl(data.frame(`controls are chosen from` = c("people still healthy at the end", "everyone at the start (case-cohort)", "people at risk at the moment each case arises"), `case-control odds ratio` = e$or, `it equals the cohort's` = c("odds ratio", "risk ratio", "rate ratio"), check.names = FALSE), "One cohort, three ways to choose controls"), tbl(data.frame(measure = c("Odds ratio", "Risk ratio", "Rate ratio"), `in the full cohort` = unname(e$truth), check.names = FALSE), "The truth"), tbl(data.frame(group = c("exposed", "unexposed"), people = e$N, `expected cases` = e$cases, `risk (%)` = 100 * e$risk, `person-years` = e$time, check.names = FALSE), "The cohort", digits = 1),
      txt("The cases are the same each time. Only the source of the controls changes. No rare disease is needed for the last two: sampling from everyone at the start gives the risk ratio, and sampling while cases arise gives the rate ratio. Make the disease rare (lower both rates) and the three numbers come together."), code = code)
  })

register("learn.matching", "Learn", "Why a matched case-control study needs a matched analysis", group = "Bias simulations", data = FALSE,
  desc = "Matching in a cohort removes confounding. Matching in a case-control study does not: it makes controls look like cases, and an analysis that ignores the matching is biased.",
  validated = "Modern Epidemiology, ch. 11: the example with a true risk ratio of 10 and a crude matched odds ratio of 5; expected counts computed exactly.",
  params = list(p_num("rr", "True risk ratio of the exposure", 10, min = 0.1, max = 50), p_num("ry", "Risk ratio of the confounder", 5, min = 0.1, max = 50), p_num("p1", "Exposed, among people with the confounder (%)", 90, min = 1, max = 99), p_num("p0", "Exposed, among people without it (%)", 10, min = 1, max = 99), p_num("pc", "People with the confounder (%)", 50, min = 1, max = 99)),
  fn = function(p, df) {
    code <- fill(r"---(
pc <- c({{pc}}, 100 - {{pc}}) / 100; px <- c({{p1}}, {{p0}}) / 100; rr <- {{rr}}; ry <- c({{ry}}, 1)      # with, without the confounder
base <- 1e-4                                                              # a rare disease, so odds ratios stand for risk ratios
a <- pc * px * base * rr * ry; b <- pc * (1 - px) * base * ry             # exposed and unexposed cases in each stratum
or <- function(a, b, c, d) sum(a) * sum(d) / (sum(b) * sum(c)); mh <- function(a, b, c, d) { n <- a + b + c + d; sum(a * d / n) / sum(b * c / n) }
random <- list(c = pc * px, d = pc * (1 - px)); scale <- sum(a + b); random <- lapply(random, `*`, scale)     # controls taken at random
matched <- list(c = (a + b) * px, d = (a + b) * (1 - px))                 # as many controls as cases in each stratum
cohort_crude <- (sum(a) / sum(pc * px)) / (sum(b) / sum(pc * (1 - px)))
exposed <- pc * px; cohort_matched <- sum(exposed * rr * ry) / sum(exposed * ry)                              # unexposed people chosen to match the exposed
out <- c(cohort_crude, cohort_matched, or(a, b, random$c, random$d), mh(a, b, random$c, random$d), or(a, b, matched$c, matched$d), mh(a, b, matched$c, matched$d))
)---", pc = p$pc, p1 = p$p1, p0 = p$p0, rr = p$rr, ry = p$ry); e <- run_code(code); f <- function(i, j) c(i, j)
    res(tbl(data.frame(design = c("Cohort", "Cohort, unexposed matched to exposed", "Case-control, random controls", "Case-control, random controls", "Case-control, matched controls", "Case-control, matched controls"), analysis = c("crude", "crude", "crude", "stratified", "ignoring the matching", "stratified"), estimate = e$out, truth = p$rr), "The same population, studied in different ways"),
      txt(sprintf("The true ratio is %s. Matching the cohort removes the confounding, so even a crude analysis is right. Matching the controls gives %.2f when the matching is ignored. Controls were made similar to cases on something linked to the exposure, so their exposure was pushed towards that of the cases. Stratify, or use conditional logistic regression, and the truth comes back.", fmt_n(p$rr), e$out[5])), code = code)
  })

register("learn.causes", "Learn", "Component causes, interaction and shares that add up to more than 100%", group = "Statistical ideas", data = FALSE,
  desc = "Disease arises when any complete set of component causes comes together. See how the strength of a cause depends on its partners, and why shares of disease due to different causes can add up to more than 100%.",
  validated = "Exact probabilities for the sufficient cause model (Modern Epidemiology, ch. 2 and 5).",
  params = list(p_num("both", "Partners for \"A and B together\" (%)", 20, min = 0, max = 100, help = "The chance that the unknown causes needed to complete each set are present."), p_num("a", "Partners for \"A without B\" (%)", 5, min = 0, max = 100), p_num("b", "Partners for \"B without A\" (%)", 5, min = 0, max = 100), p_num("none", "Partners for a set with neither A nor B (%)", 2, min = 0.01, max = 100), p_num("pa", "People with A (%)", 40, min = 0, max = 100), p_num("pb", "People with B (%)", 40, min = 0, max = 100)),
  fn = function(p, df) {
    code <- fill(r"---(
u <- c(both = {{ab}}, a = {{a}}, b = {{b}}, none = {{n}}) / 100; pa <- {{pa}} / 100; pb <- {{pb}} / 100
risk <- function(A, B) 1 - (1 - u[["none"]]) * (1 - A * u[["a"]]) * (1 - B * u[["b"]]) * (1 - A * B * u[["both"]])        # at least one set is complete
r <- c(R11 = risk(1, 1), R10 = risk(1, 0), R01 = risk(0, 1), R00 = risk(0, 0)); ic <- r[[1]] - r[[2]] - r[[3]] + r[[4]]
total <- function(pa, pb) pa * pb * r[[1]] + pa * (1 - pb) * r[[2]] + (1 - pa) * pb * r[[3]] + (1 - pa) * (1 - pb) * r[[4]]
now <- total(pa, pb); share <- 1 - c(A = total(0, pb), B = total(pa, 0), both = total(0, 0)) / now
partner <- c(0, 0.1, 0.25, 0.5, 0.75, 1); strength <- sapply(partner, function(q) (q * r[[1]] + (1 - q) * r[[2]]) / (q * r[[3]] + (1 - q) * r[[4]]))
)---", ab = p$both, a = p$a, b = p$b, n = p$none, pa = p$pa, pb = p$pb); e <- run_code(code); r <- e$r
    res(tbl(data.frame(group = c("A and B", "A only", "B only", "neither"), `risk (%)` = 100 * unname(r), `risk ratio` = unname(r / r[[4]]), check.names = FALSE), "Risk in each group"), tbl(data.frame(measure = c("Extra risk when both are present, beyond the sum (points)", "Joint risk ratio if the effects multiplied", "Joint risk ratio here"), value = c(100 * e$ic, r[[2]] * r[[3]] / r[[4]]^2, r[[1]] / r[[4]])), "Interaction"), tbl(data.frame(`people with B (%)` = 100 * e$partner, `risk ratio of A` = e$strength, check.names = FALSE), "The strength of A depends on how common B is"), tbl(data.frame(remove = c("A alone", "B alone", "sum of the two", "A and B together"), `disease prevented (%)` = 100 * c(e$share[["A"]], e$share[["B"]], e$share[["A"]] + e$share[["B"]], e$share[["both"]]), check.names = FALSE), "Shares of disease", digits = 1),
      txt("Nothing about the biology of A changes in the third table, yet its risk ratio does. Strength is not a fixed property of a cause. The shares for A and B can add up to more than 100% because cases that needed both can be prevented by removing either one."), code = code)
  })

register("learn.collapsibility", "Learn", "Odds ratios change without confounding", group = "Statistical ideas", data = FALSE,
  desc = "In a perfect trial with no confounding, the odds ratio over everyone differs from the odds ratio within each group. The risk ratio and risk difference do not do this.",
  validated = "Exact probabilities (Modern Epidemiology, ch. 4 and 15 on collapsibility).",
  params = list(p_num("or", "Odds ratio within each group", 5, min = 0.05, max = 100), p_num("r1", "Risk without exposure, high-risk group (%)", 60, min = 0.1, max = 99.9), p_num("r0", "Risk without exposure, low-risk group (%)", 10, min = 0.1, max = 99.9), p_num("pz", "People in the high-risk group (%)", 50, min = 1, max = 99)),
  fn = function(p, df) {
    code <- fill(r"---(
or <- {{or}}; base <- c(high = {{r1}}, low = {{r0}}) / 100; w <- c({{z}}, 100 - {{z}}) / 100       # the same share in exposed and unexposed: no confounding
exposed <- or * base / (1 + base * (or - 1)); all1 <- sum(w * exposed); all0 <- sum(w * base)
OR <- function(a, b) a / (1 - a) / (b / (1 - b))
out <- data.frame(group = c("high risk", "low risk", "everyone"), p1 = c(exposed, all1), p0 = c(base, all0)); out$OR <- OR(out$p1, out$p0); out$RR <- out$p1 / out$p0; out$RD <- out$p1 - out$p0
rr_std <- all1 / all0; rd_std <- sum(w * (exposed - base))
)---", or = p$or, r1 = p$r1, r0 = p$r0, z = p$pz); e <- run_code(code); o <- e$out
    res(tbl(data.frame(group = o$group, `risk if exposed (%)` = 100 * o$p1, `risk if not (%)` = 100 * o$p0, `odds ratio` = o$OR, `risk ratio` = o$RR, `risk difference (points)` = 100 * o$RD, check.names = FALSE), "Nobody is confounded here"), txt(sprintf("The odds ratio is %s in both groups and %.2f over everyone, although the groups are equally common among exposed and unexposed. This is not bias. It is how odds behave when an outcome is common. The risk ratio and difference over everyone lie between those of the groups. So a change in the odds ratio after adding a variable to a model does not prove confounding. Make the outcome rare in both groups and the gap closes.", fmt_n(p$or), o$OR[3])), code = code)
  })

register("learn.ecologic", "Learn", "See ecologic bias happen", group = "Bias simulations", data = FALSE,
  desc = "Every person's risk follows the same rule in all regions, yet a comparison of regions gives a different answer, because the background risk differs between regions.",
  validated = "Exact expected rates; least-squares line by stats::lm (Modern Epidemiology, ch. 25, Szklo and Nieto, ch. 1).",
  params = list(p_num("rr", "True risk ratio for a person", 2, min = 0.1, max = 20), p_num("link", "Change in background risk (times)", 0.5, min = 0.05, max = 20, help = "From the least to the most exposed region."), p_num("lo", "Exposed in the least exposed region (%)", 10, min = 0, max = 99), p_num("hi", "Exposed in the most exposed region (%)", 60, min = 1, max = 100)),
  fn = function(p, df) {
    if (p$hi <= p$lo) fail("The most exposed region must have more exposed people than the least exposed one.")
    code <- fill(r"---(
x <- seq({{lo}}, {{hi}}, length.out = 8) / 100                                    # share exposed in 8 regions
background <- 10 * {{link}}^((x - min(x)) / (max(x) - min(x)))                    # rate per 1,000 in unexposed people
rate <- background * (1 + x * ({{rr}} - 1)); within <- rep({{rr}}, 8)              # the rate of a region mixes exposed and unexposed people
fit <- lm(rate ~ x); b <- coef(fit); ecologic <- unname((b[1] + b[2]) / b[1])     # everyone exposed against no one
)---", lo = p$lo, hi = p$hi, link = p$link, rr = p$rr); e <- run_code(code)
    res(tbl(data.frame(analysis = c("People within any region", "Comparison of regions (line through the rates)"), `risk ratio` = c(p$rr, if (e$ecologic > 0) e$ecologic else NA), check.names = FALSE), "Two answers from one population", if (e$ecologic <= 0) "The line gives a rate below zero at one end, so it has no ratio."), plt(ggplot2::ggplot(data.frame(x = 100 * e$x, all = e$rate, un = e$background, ex = e$background * p$rr), ggplot2::aes(.data$x)) + ggplot2::geom_line(ggplot2::aes(y = .data$un, colour = "unexposed people"), linewidth = 0.8) + ggplot2::geom_line(ggplot2::aes(y = .data$ex, colour = "exposed people"), linewidth = 0.8) + ggplot2::geom_point(ggplot2::aes(y = .data$all, colour = "whole region"), size = 2.8) + ggplot2::scale_colour_manual(values = c("unexposed people" = PAL[1], "exposed people" = PAL[2], "whole region" = "grey25"), name = NULL) + ggplot2::labs(x = "Exposed in the region (%)", y = "Rate per 1,000") + theme_epi(), "Eight regions"),
      tbl(data.frame(region = 1:8, `exposed (%)` = 100 * e$x, `rate, unexposed` = e$background, `rate, whole region` = e$rate, check.names = FALSE), "The regions", digits = 1), txt("In every region exposed people have the same risk ratio. The regions also differ in background risk, for reasons that have nothing to do with the exposure, and the line through the region rates mixes the two. Set the change in background risk to 1 and the bias goes away. Data on regions alone cannot tell you which case you are in."), code = code)
  })

register("learn.screening", "Learn", "Lead time and length bias in screening", group = "Bias simulations", data = FALSE, stochastic = TRUE,
  desc = "A screening test that does not delay a single death can still seem to lengthen survival. Simulates people with a slowly or quickly growing disease and compares those found by screening with those found by symptoms.",
  validated = "Average lead time and durations agree with theory for exponential durations (Szklo and Nieto, ch. 4 and Gordis, ch. 18 on screening).",
  params = list(p_num("n", "People with the disease", 20000, min = 500, max = 500000), p_num("pre", "Years detectable without symptoms", 3, min = 0.1, help = "The average."), p_num("surv", "Average survival after symptoms (years)", 4, min = 0.1), p_num("gap", "Years between screens", 2, min = 0.1), p_num("se", "Sensitivity of one screen (%)", 85, min = 1, max = 100), p_num("tie", "Link of slow growth and long survival", 0.6, min = 0, max = 0.95, help = "From 0 to 0.95.")),
  fn = function(p, df) {
    code <- fill(r"---(
n <- {{n}}; z <- rnorm(n); r <- {{tie}}
pre <- qexp(pnorm(z), 1 / {{pre}}); after <- qexp(pnorm(r * z + sqrt(1 - r^2) * rnorm(n)), 1 / {{surv}})       # slow disease: long before and long after symptoms
first <- runif(n, 0, {{gap}})                                       # time to the first screen after the disease can be found
tries <- rgeom(n, {{se}} / 100); found_at <- first + tries * {{gap}}; screened <- found_at < pre
lead <- pre[screened] - found_at[screened]                          # how much earlier the diagnosis came; death does not move
five <- function(t) 100 * mean(t > 5)
out <- data.frame(group = c("found by symptoms", "found by screening, from the diagnosis", "found by screening, from when symptoms would have come", "everyone, if there were no screening"),
  n = c(sum(!screened), sum(screened), sum(screened), n), mean = c(mean(after[!screened]), mean(lead + after[screened]), mean(after[screened]), mean(after)), five = c(five(after[!screened]), five(lead + after[screened]), five(after[screened]), five(after)))
)---", n = format(p$n, scientific = FALSE), pre = p$pre, surv = p$surv, gap = p$gap, se = p$se, tie = p$tie); e <- run_code(code); o <- e$out; if (sum(e$screened) < 10) fail("Screening found almost nobody. Shorten the gap between screens."); g <- o$mean
    res(tbl(data.frame(group = o$group, people = o$n, `average survival (years)` = o$mean, `alive after 5 years (%)` = o$five, check.names = FALSE), "Survival by how the disease was found", digits = 1), tbl(data.frame(part = c("Lead time: the clock starts earlier", "Length: screening finds slow disease", "Real benefit"), years = c(g[2] - g[3], g[3] - g[1], 0)), "Where the difference comes from", digits = 1), txt(sprintf("No death was delayed, yet people found by screening seem to live %.1f years longer. Part of this is lead time: they are told earlier, and the clock starts earlier. The rest is length bias: a slow disease can be found for longer, so screening picks it up more often. Only a comparison of deaths in all people invited with all people not invited avoids both.", g[2] - g[1])), code = code)
  })

register("learn.immortal", "Learn", "See immortal time bias happen", group = "Bias simulations", data = FALSE, stochastic = TRUE,
  desc = "A treatment with no effect looks protective when the time people had to survive before getting it is counted as treated time.",
  validated = "Rates agree with the values set; the correct analysis returns a ratio of 1 (Modern Epidemiology, ch. 7 and 33).",
  params = list(p_num("n", "People", 10000, min = 200, max = 500000), p_num("rate", "Death rate (per 100 person-years)", 10, min = 0.1, max = 200), p_num("start", "Average time until treatment starts (years)", 3, min = 0.05), p_num("years", "Years of follow-up", 5, min = 0.5), p_num("true", "True rate ratio of the treatment", 1, min = 0.05, max = 20)),
  fn = function(p, df) {
    code <- fill(r"---(
n <- {{n}}; h <- {{h}} / 100; rr <- {{rr}}; end <- {{y}}
start <- rexp(n, 1 / {{s}}); first <- rexp(n, h); treated <- start < pmin(first, end)
death <- ifelse(treated, start + rexp(n, h * rr), first); time <- pmin(death, end); died <- death < end
rates <- function(d1, t1, d0, t0) (d1 / t1) / (d0 / t0)
wrong <- rates(sum(died[treated]), sum(time[treated]), sum(died[!treated]), sum(time[!treated]))              # treated from day one
dropped <- rates(sum(died[treated]), sum((time - start)[treated]), sum(died[!treated]), sum(time[!treated]))  # waiting time thrown away
right <- rates(sum(died[treated]), sum((time - start)[treated]), sum(died[!treated]), sum(time[!treated]) + sum(start[treated]))      # waiting time counted as untreated
waiting <- sum(start[treated])
)---", n = format(p$n, scientific = FALSE), h = p$rate, rr = p$true, y = p$years, s = p$start); e <- run_code(code); if (sum(e$died & e$treated) == 0 || sum(e$died & !e$treated) == 0) fail("Too few deaths to compare. Raise the death rate or the number of people.")
    res(tbl(data.frame(analysis = c("Wrong: treated people count as treated from the start", "Also wrong: the waiting time is left out", "Right: the waiting time counts as untreated"), `rate ratio` = c(e$wrong, e$dropped, e$right), truth = p$true, check.names = FALSE), "The same people, counted in three ways"), txt(sprintf("The treated had to stay alive for %s person-years before they were treated. Nobody could die as a treated person in that time. Counting it as treated time makes any treatment look good. Leaving it out is no cure: it takes healthy time away from the untreated side. In your own data, use Rates by age, calendar time and exposure, or a Cox model with a treatment that changes over time.", format(round(e$waiting), big.mark = ","))), code = code)
  })
