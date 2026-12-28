# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.
# Inequality between people and places, reproduction, diet and genes.
# Books cited in `validated`: Szklo and Nieto, Epidemiology: Beyond the Basics, 4th ed.; Celentano and Szklo, Gordis Epidemiology, 6th ed.;
# Rothman, Greenland and Lash, Modern Epidemiology, 3rd ed.

# ---------- inequality ----------
register("equity.inequality", "Burden", "Inequality of income or health", group = "Health equity", stochastic = TRUE,
  desc = "How unequally something is shared out between people or areas: Lorenz curve, Gini, Robin Hood, Theil and Atkinson indexes.",
  validated = "Modern Epidemiology, ch. 29 (area measures of inequality). Checked against closed forms: two equal groups, one with nothing, give a Gini of 0.5.",
  formula = "Gini = 1 - 2 x area under the Lorenz curve;  Robin Hood = half the sum of |share of total - share of people|",
  assumptions = "Values are not negative. Each row is a person, or an area with its number of people.",
  params = list(p_var("x", "Amount (income, visits, years lived)", kind = "numeric"), p_var("w", "People in each row (optional)", kind = "numeric", required = FALSE), p_var("by", "Compare between (optional)", required = FALSE), p_num("eps", "Atkinson: aversion to inequality", 1, min = 0.01, max = 10, help = "Higher values give more weight to the people with least. Common choices are 0.5, 1 and 2.")),
  fn = function(p, df) {
    vars <- c(p$x, p$w, p$by); cc <- cc_note(df, vars); d0 <- df[stats::complete.cases(df[vars]), , drop = FALSE]; if (any(d0[[p$x]] < 0)) fail("The amount cannot be negative."); if (has(p$w) && any(d0[[p$w]] <= 0)) fail("Every row needs at least one person."); g0 <- if (has(p$by)) factor(d0[[p$by]]) else factor(rep("all", nrow(d0))); if (nlevels(g0) > 12) fail("Compare at most 12 groups."); if (any(table(g0) < 3)) fail("Every group needs at least 3 rows."); if (any(tapply(d0[[p$x]], g0, sum) == 0)) fail("In one group nobody has any of it.")
    code <- fill(r"---(
d <- df[complete.cases(df[{{v}}]), , drop = FALSE]; x <- d${{x}}; w <- {{w}}; g <- {{g}}; eps <- {{e}}
indexes <- function(x, w) {
  o <- order(x); x <- x[o]; w <- w[o]; mu <- weighted.mean(x, w); s <- w / sum(w); r <- x / mu; L <- c(0, cumsum(s * r)); P <- c(0, cumsum(s))
  positive <- x > 0; atk <- if (eps == 1) if (all(positive)) 1 - exp(sum(s * log(x))) / mu else 1 else if (eps > 1 && !all(positive)) 1 else 1 - sum(s * r^(1 - eps))^(1 / (1 - eps))
  top <- function(q) approx(P, L, q, ties = "ordered")$y
  c(Gini = 1 - sum(diff(P) * (head(L, -1) + L[-1])), robin_hood = sum(s * abs(r - 1)) / 2, theil = sum((s * r * log(r))[positive]), atkinson = atk, bottom40 = top(0.4), top20 = 1 - top(0.8), median_share = top(0.5))
}
lorenz <- function(x, w) { o <- order(x); data.frame(people = c(0, cumsum(w[o]) / sum(w)), share = c(0, cumsum(w[o] * x[o]) / sum(w * x))) }
set.seed(20261228)
est <- sapply(split(seq_along(x), g), function(i) indexes(x[i], w[i]))
boot <- lapply(split(seq_along(x), g), function(i) replicate(400, { k <- i[sample.int(length(i), replace = TRUE)]; if (sum(x[k]) > 0) indexes(x[k], w[k])[1:4] else rep(NA, 4) }))
curves <- lapply(split(seq_along(x), g), function(i) lorenz(x[i], w[i]))
)---", v = qv(vars), x = bt(p$x), w = if (has(p$w)) sprintf("d$%s", bt(p$w)) else "rep(1, length(x))", g = if (has(p$by)) sprintf("factor(d$%s)", bt(p$by)) else "factor(rep(\"all\", length(x)))", e = p$eps)
    e <- run_code(code, df); nm <- c("Gini", "Robin Hood", "Theil", sprintf("Atkinson (%s)", format(p$eps))); gs <- colnames(e$est)
    t <- do.call(rbind, lapply(gs, function(k) { b <- apply(e$boot[[k]], 1, stats::quantile, c(0.025, 0.975), na.rm = TRUE); data.frame(group = k, index = nm, estimate = e$est[1:4, k], lower = b[1, ], upper = b[2, ]) })); if (!has(p$by)) t$group <- NULL
    L <- do.call(rbind, lapply(gs, function(k) cbind(e$curves[[k]], g = k)))
    res(txt(cc$note), tbl(t, "Inequality", "0 means everybody has the same. Intervals from resampling the rows."), plt(ggplot2::ggplot(L, ggplot2::aes(100 * people, 100 * share, colour = g)) + ggplot2::geom_abline(linetype = 2, colour = "grey50") + ggplot2::geom_line(linewidth = 1, show.legend = has(p$by)) + ggplot2::scale_colour_manual(values = rep(PAL, 2), name = p$by) + ggplot2::coord_equal() + ggplot2::labs(x = "People, from least to most (%)", y = "Share of the total (%)") + theme_epi(), "Lorenz curve", h = 5),
      tbl(data.frame(group = gs, `lowest 40% have (%)` = 100 * e$est[5, ], `lowest half has (%)` = 100 * e$est[7, ], `top 20% have (%)` = 100 * e$est[6, ], check.names = FALSE), "Who has how much", digits = 1), code = code,
      review = list(missing_finding(cc), finding("info", "The index depends on the units", "Areas are more alike than the people in them. Compare indexes only between places that were measured in the same kind of rows."), if (any(d0[[p$x]] == 0) && p$eps >= 1) finding("warn", "Some have nothing", "With an aversion of 1 or more the Atkinson index is then 1, whatever the rest looks like. Choose a value below 1."), finding("info", "Same Gini, different shape", "Two crossing Lorenz curves can give the same Gini. Look at the shares as well.")),
      interpretation = sprintf("Gini %s.", paste(paste0(if (has(p$by)) paste0(gs, " "), sprintf("%.2f", e$est[1, ])), collapse = ", ")))
  })

# ---------- segregation ----------
register("equity.segregation", "Burden", "Residential segregation", group = "Health equity",
  desc = "From the number of people of one group in each neighbourhood: how unevenly the group is spread, how likely its members are to meet each other or others, and how concentrated they live.",
  validated = "Modern Epidemiology, ch. 29 (evenness, exposure, concentration). Complete separation gives 1 and an even spread 0.",
  formula = "dissimilarity = sum t|p - P| / (2TP(1 - P));  isolation = sum (x/X)(x/t);  interaction = sum (x/X)(y/t);  delta = half the sum of |x/X - a/A|",
  assumptions = "Each row is one neighbourhood with its total population. The result depends on how the neighbourhoods were drawn.",
  params = list(p_var("x", "People of the group", kind = "numeric"), p_var("total", "All people in the neighbourhood", kind = "numeric"), p_var("area", "Land area (optional)", kind = "numeric", required = FALSE, help = "Needed for the index of concentration."), p_var("city", "City or region (optional)", required = FALSE, help = "Gives the indexes for each one.")),
  fn = function(p, df) {
    vars <- c(p$x, p$total, p$area, p$city); if (anyDuplicated(vars)) fail("Choose a different variable for each question."); cc <- cc_note(df, vars); d0 <- df[stats::complete.cases(df[vars]), , drop = FALSE]; x <- d0[[p$x]]; t <- d0[[p$total]]; if (any(x < 0 | x > t)) fail("The group cannot be larger than the neighbourhood."); g0 <- if (has(p$city)) factor(d0[[p$city]]) else factor(rep("all", nrow(d0))); if (any(table(g0) < 2)) fail("Every city needs at least two neighbourhoods."); if (nlevels(g0) > 40) fail("Compare at most 40 cities."); s <- tapply(x, g0, sum) / tapply(t, g0, sum); if (any(is.na(s) | s <= 0 | s >= 1)) fail("In one city nobody, or everybody, belongs to the group.")
    code <- fill(r"---(
d <- df[complete.cases(df[, {{v}}]), ]; d <- d[d${{t}} > 0, ]
g <- {{g}}
index <- function(x, t, a) {
  y <- t - x; X <- sum(x); Y <- sum(y); T <- sum(t); P <- X / T; p <- x / t; o <- order(p); cx <- c(0, cumsum(x[o]) / X); cy <- c(0, cumsum(y[o]) / Y)
  ent <- function(p) ifelse(p %in% c(0, 1), 0, -p * log(p) - (1 - p) * log(1 - p))
  c(share = P, dissimilarity = sum(t * abs(p - P)) / (2 * T * P * (1 - P)), gini = 1 - sum(diff(cy) * (cx[-1] + head(cx, -1))), entropy = 1 - sum(t * ent(p)) / (T * ent(P)),
    atkinson = 1 - P / (1 - P) * abs(sum(sqrt((1 - p) * p) * t) / (P * T))^2, isolation = sum(x / X * p), interaction = sum(x / X * (1 - p)), correlation = (sum(x / X * p) - P) / (1 - P), delta = if (is.null(a)) NA else sum(abs(x / X - a / sum(a))) / 2)
}
out <- sapply(split(seq_len(nrow(d)), g), function(i) index(d${{x}}[i], d${{t}}[i], {{a}}))
)---", v = qv(vars), x = bt(p$x), t = bt(p$total), g = if (has(p$city)) sprintf("factor(d$%s)", bt(p$city)) else "factor(rep(\"all\", nrow(d)))", a = if (has(p$area)) sprintf("d$%s[i]", bt(p$area)) else "NULL")
    e <- run_code(code, df); o <- e$out; lab <- c("Share of the group in the population", "Dissimilarity (evenness)", "Gini (evenness)", "Entropy, Theil (evenness)", "Atkinson, 0.5 (evenness)", "Isolation: meeting their own", "Interaction: meeting others", "Isolation, corrected for size", "Delta (concentration)"); if (!has(p$area)) { o <- o[-9, , drop = FALSE]; lab <- lab[-9] }
    many <- ncol(o) > 6; t <- if (many) data.frame(city = colnames(o), round(t(o), 3)) else data.frame(index = lab, o, check.names = FALSE); if (many) names(t) <- c("city", "share", "dissimilarity", "Gini", "entropy", "Atkinson", "isolation", "interaction", "corrected isolation", if (has(p$area)) "delta") else if (ncol(o) == 1) names(t)[2] <- "value"
    d <- e$d; cv <- do.call(rbind, lapply(split(seq_len(nrow(d)), e$g), function(i) { x <- d[[p$x]][i]; y <- d[[p$total]][i] - x; k <- order(x / (x + y)); data.frame(a = c(0, cumsum(y[k]) / sum(y)), b = c(0, cumsum(x[k]) / sum(x)), g = as.character(e$g[i][1])) })); one <- ncol(o) == 1 || ncol(o) > 8
    res(txt(cc$note), tbl(t, "Segregation indexes"), plt((if (one) ggplot2::ggplot(cv, ggplot2::aes(100 * a, 100 * b, group = g)) + ggplot2::geom_line(colour = PAL[1], linewidth = 0.9) else ggplot2::ggplot(cv, ggplot2::aes(100 * a, 100 * b, colour = g)) + ggplot2::geom_line(linewidth = 0.9) + ggplot2::scale_colour_manual(values = rep(PAL, 2), name = p$city)) + ggplot2::geom_abline(linetype = 2, colour = "grey50") + ggplot2::coord_equal() + ggplot2::labs(x = "Everybody else, cumulative (%)", y = "The group, cumulative (%)") + theme_epi(), "Segregation curve", h = 5), code = code,
      review = list(missing_finding(cc), finding("info", "What the numbers mean", "Dissimilarity is the share of the group that would have to move for an even spread. Isolation also rises when the group is simply large; the corrected version takes that out."), finding("info", "Smaller neighbourhoods give higher values", "Compare cities only with neighbourhoods of similar size."), if (any(s < 0.02)) finding("warn", "A very small group", "With few members the indexes come out high by chance alone.")),
      interpretation = if (ncol(o) == 1) sprintf("%.0f%% of the group would have to move to be spread evenly. The average member lives in a neighbourhood where %.0f%% belong to the same group.", 100 * o[2, 1], 100 * o[6, 1]) else sprintf("Dissimilarity runs from %.2f to %.2f between places.", min(o[2, ]), max(o[2, ])))
  })

# ---------- deprivation ----------
register("equity.deprivation", "Burden", "Area deprivation score", group = "Health equity",
  desc = "Combines census indicators, such as unemployment or crowded housing, into one deprivation score per area and divides the areas into fifths. Same recipe as the Townsend and Carstairs scores.",
  validated = "Modern Epidemiology, ch. 29 (composite area measures). The score is a sum of z scores, checked by hand.",
  formula = "score = sum of (indicator - mean) / SD, after ln(indicator + 1) if chosen",
  assumptions = "Every indicator points the same way: higher means more deprived. Each one counts equally.",
  params = list(p_var("vars", "Indicators (higher is worse)", kind = "numeric", multiple = TRUE), p_var("good", "Indicators where higher is better", kind = "numeric", multiple = TRUE, required = FALSE, help = "These are turned round first."), p_bool("log", "Take logs first, for skewed percentages", FALSE), p_var("pop", "Population (optional)", kind = "numeric", required = FALSE, help = "Weights the mean and SD, and makes fifths of people instead of areas."), p_var("name", "Name of the area (optional)", required = FALSE), p_var("rate", "Health measure to compare (optional)", kind = "numeric", required = FALSE)),
  fn = function(p, df) {
    ind <- c(p$vars, p$good); if (length(ind) < 2) fail("Choose at least two indicators."); if (anyDuplicated(ind)) fail("An indicator can be used once, either as worse or as better."); vars <- c(ind, p$pop, p$rate); cc <- cc_note(df, vars); d0 <- df[stats::complete.cases(df[vars]), , drop = FALSE]; if (nrow(d0) < 10) fail("At least 10 areas with complete values are needed."); if (any(vapply(ind, function(v) stats::sd(d0[[v]]) == 0, TRUE))) fail("One indicator has the same value everywhere."); if (isTRUE(p$log) && any(d0[ind] < 0)) fail("Logs need values of 0 or more.")
    code <- fill(r"---(
d <- df[complete.cases(df[, {{v}}]), ]; w <- {{w}}; w <- w / sum(w)
z <- sapply(d[, {{i}}], function(x) { {{l}}m <- sum(w * x); (x - m) / sqrt(sum(w * (x - m)^2)) })
z <- sweep(z, 2, {{s}}, "*"); score <- rowSums(z)
o <- order(score); fifth <- integer(length(o)); fifth[o] <- pmin(5, 1 + floor(5 * (cumsum(w[o]) - w[o] / 2))); fifth <- factor(fifth, 1:5)
alpha <- ncol(z) / (ncol(z) - 1) * (1 - sum(apply(z, 2, var)) / var(score)); item <- sapply(seq_len(ncol(z)), function(j) cor(z[, j], score - z[, j]))
)---", v = qv(vars), i = qv(ind), w = if (has(p$pop)) sprintf("d$%s", bt(p$pop)) else "rep(1, nrow(d))", l = if (isTRUE(p$log)) "x <- log(x + 1); " else "", s = lit(c(rep(1, length(p$vars)), rep(-1, length(p$good)))))
    e <- run_code(code, df); d <- e$d; nm <- if (has(p$name)) as.character(d[[p$name]]) else sprintf("row %s", rownames(d)); o <- order(-e$score); f <- function(x) as.vector(tapply(x, e$fifth, mean)); t <- data.frame(fifth = c("1, least deprived", "2", "3", "4", "5, most deprived"), areas = as.vector(table(e$fifth)), `mean score` = f(e$score), check.names = FALSE); if (has(p$rate)) t[[p$rate]] <- as.vector(tapply(seq_len(nrow(d)), e$fifth, function(i) stats::weighted.mean(d[[p$rate]][i], e$w[i])))
    res(txt(cc$note), tbl(t, "Fifths of deprivation", if (has(p$pop)) "Each fifth holds about a fifth of the people."), plt(if (has(p$rate)) ggplot2::ggplot(data.frame(x = e$score, y = d[[p$rate]]), ggplot2::aes(x, y)) + ggplot2::geom_point(colour = PAL[1], alpha = 0.6) + ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = PAL[2]) + ggplot2::labs(x = "Deprivation score", y = p$rate) + theme_epi() else ggplot2::ggplot(data.frame(x = e$score), ggplot2::aes(x)) + ggplot2::geom_histogram(bins = 25, fill = PAL[1], colour = "white") + ggplot2::labs(x = "Deprivation score", y = "Areas") + theme_epi(), if (has(p$rate)) sprintf("Deprivation and %s", p$rate) else "Spread of the scores"),
      tbl(data.frame(area = nm, score = e$score, fifth = as.character(e$fifth))[o, ][seq_len(min(20, length(o))), ], "Most deprived areas"), tbl(data.frame(indicator = ind, `fits with the others (r)` = e$item, check.names = FALSE), "Do the indicators belong together?", sprintf("Cronbach's alpha %.2f.", e$alpha), digits = 2), code = code,
      review = list(missing_finding(cc), if (any(e$item < 0.2)) finding("warn", "An indicator that does not fit", sprintf("%s hardly follows the others, or runs the other way. Check its direction.", paste(ind[e$item < 0.2], collapse = ", "))), finding("info", "Areas are not people", "Many deprived people live outside the most deprived areas, and the reverse. A gradient between areas can differ from the one between people."), finding("info", "Only comparable within this file", "The score measures distance from the average of these areas. It cannot be compared with scores from another place or census.")),
      interpretation = if (has(p$rate)) sprintf("%s is %s in the least and %s in the most deprived fifth.", p$rate, fmt_n(t[[4]][1]), fmt_n(t[[4]][5])) else sprintf("Scores run from %s to %s.", fmt_n(min(e$score), 1), fmt_n(max(e$score), 1)))
  })

# ---------- time to pregnancy ----------
register("repro.ttp", "Burden", "Time to pregnancy", group = "Reproductive epidemiology",
  desc = "How likely couples are to conceive in each cycle or month of trying, and how much an exposure changes that chance (fecundability ratio). Couples who gave up, or joined late, are counted for the cycles they were followed.",
  validated = "Modern Epidemiology, ch. 31 (conception rate by cycle, fecundability ratio, fecundability odds ratio). The estimates agree with the first-principles likelihood.",
  formula = "ln(chance in cycle t) = cycle effect + ln(ratio) x exposure, one record per couple and cycle",
  assumptions = "The ratio is the same in every cycle. Couples who stop trying are like those who go on. Couples who never plan, or never conceive, must have had a chance to be in the study.",
  params = list(p_var("cycles", "Cycles until pregnancy, or until the end", kind = "numeric"), p_var("pregnant", "Became pregnant?"), p_level("event", "Value that means pregnant", "pregnant"), p_var("group", "Exposure", required = FALSE), p_var("covariates", "Adjust for", multiple = TRUE, required = FALSE), p_var("entry", "Cycles already tried before joining", kind = "numeric", required = FALSE), p_num("max", "Stop counting after cycle", 12, min = 2, max = 60), p_choice("scale", "Effect measure", c("fecundability ratio", "fecundability odds ratio")), conf_param()),
  fn = function(p, df) {
    vars <- unique(c(p$cycles, p$pregnant, p$group, p$covariates, p$entry)); cc <- cc_note(df, vars); d0 <- df[stats::complete.cases(df[vars]), , drop = FALSE]; cy <- d0[[p$cycles]]; if (any(cy < 1 | cy %% 1 != 0)) fail("Cycles must be whole numbers, 1 or more."); if (has(p$entry) && any(d0[[p$entry]] < 0 | d0[[p$entry]] >= cy)) fail("Cycles before joining must be fewer than the cycles in total."); ev <- pick_level(d0[[p$pregnant]], p$event); if (length(unique(d0[[p$pregnant]])) > 2) fail("The pregnancy variable must have two values."); terms <- unique(c(p$group, p$covariates)); if (any(c(p$cycles, p$pregnant) %in% terms)) fail("The cycles and the pregnancy cannot also be an exposure.")
    code <- fill(r"---(
d <- df[complete.cases(df[, {{v}}]), , drop = FALSE]; d$.got <- as.integer(as.character(d${{p}}) == {{ev}}); first <- {{en}}; last <- pmin(d${{c}}, {{mx}})
keep <- first <= last; d <- d[keep, , drop = FALSE]; first <- first[keep]; last <- last[keep]
row <- rep(seq_len(nrow(d)), last - first + 1); long <- d[row, , drop = FALSE]; long$.cycle <- unlist(Map(seq, first, last))
long$.y <- as.integer(long$.got == 1 & long$.cycle == long${{c}})
by_cycle <- data.frame(cycle = sort(unique(long$.cycle)), trying = as.vector(table(long$.cycle)), pregnant = as.vector(tapply(long$.y, long$.cycle, sum)))
late <- max(3, min(by_cycle$cycle[by_cycle$pregnant < 5], {{mx}})); long$.t <- factor(pmin(long$.cycle, late))      # sparse late cycles share one rate
{{fit}}
)---", v = qv(vars), p = bt(p$pregnant), ev = q(ev), c = bt(p$cycles), en = if (has(p$entry)) sprintf("d$%s + 1", bt(p$entry)) else "rep(1, nrow(d))", mx = as.integer(p$max), fit = if (length(terms)) fill(r"---(
X <- model.matrix(~ .t + {{t}}, long); y <- long$.y; start <- c(log(mean(y)), rep(0, ncol(X) - 1))
fit <- glm.fit(X, y, family = binomial({{link}}){{st}}, control = glm.control(maxit = 200)); class(fit) <- c("glm", "lm")
V <- chol2inv(fit$qr$qr[seq_len(fit$rank), seq_len(fit$rank), drop = FALSE]); b <- coef(fit)[-seq_len(nlevels(long$.t))]; se <- sqrt(diag(V))[-seq_len(nlevels(long$.t))]
)---", t = rhs(terms), link = if (grepl("odds", p$scale)) "\"logit\"" else "\"log\"", st = if (grepl("odds", p$scale)) "" else ", start = start") else "")
    e <- tryCatch(run_code(code, df), error = function(x) if (grepl("valid set|cannot find", conditionMessage(x))) fail("The ratio model did not settle, because some chances came close to 100%. Choose the odds ratio instead.") else stop(x)); if (length(terms) && !isTRUE(e$fit$converged)) fail("The model did not settle. Choose the odds ratio, or fewer variables to adjust for.")
    b <- e$by_cycle; r <- b$pregnant / b$trying; b$rate <- 100 * r; b$cum <- 100 * (1 - cumprod(1 - r)); names(b) <- c("cycle", "still trying", "pregnant", "chance in this cycle (%)", "pregnant by then (%)"); z <- ci_pct(p); zz <- stats::qnorm(1 - (1 - z) / 2)
    g <- if (has(p$group) && var_kind(d0[[p$group]]) != "numeric" || (has(p$group) && length(unique(d0[[p$group]])) <= 5)) as.character(e$long[[p$group]]) else rep("all", nrow(e$long)); cu <- do.call(rbind, lapply(sort(unique(g)), function(k) { l <- e$long[g == k, ]; h <- tapply(l$.y, l$.cycle, mean); data.frame(c = c(0, as.numeric(names(h))), v = 100 * c(0, 1 - cumprod(1 - h)), g = k) }))
    ft <- if (length(terms)) { t <- data.frame(term = sub("^`|`$", "", names(e$b)), est = exp(e$b), lower = exp(e$b - zz * e$se), upper = exp(e$b + zz * e$se), p = 2 * stats::pnorm(-abs(e$b / e$se))); names(t) <- c("term", if (grepl("odds", p$scale)) "odds ratio" else "ratio", ci_names(p), "p"); t }
    res(txt(cc$note), if (!is.null(ft)) tbl(ft, if (grepl("odds", p$scale)) "Fecundability odds ratio" else "Fecundability ratio", "Below 1 means a lower chance in each cycle, so a longer time to pregnancy."), plt(ggplot2::ggplot(cu, ggplot2::aes(c, v, colour = g)) + ggplot2::geom_step(linewidth = 1, show.legend = length(unique(g)) > 1) + ggplot2::scale_colour_manual(values = rep(PAL, 3), name = p$group) + ggplot2::coord_cartesian(ylim = c(0, 100)) + ggplot2::labs(x = "Cycles of trying", y = "Pregnant (%)") + theme_epi(), "Pregnant after each cycle"), tbl(b, "Cycle by cycle", digits = 1), code = code,
      review = list(missing_finding(cc), finding("info", "The chance falls over the cycles", "The most fertile couples conceive first. That is expected and does not mean that fertility declines with trying."), if (grepl("odds", p$scale)) finding("info", "An odds ratio exaggerates", "It lies further from 1 than the ratio of the chances, most of all in the first cycles."), if (!has(p$entry)) finding("info", "When did follow-up begin?", "If couples joined after some months of trying, enter those months. Leaving them out makes fertility look lower."), finding("warn", "Who is missing?", "A study of pregnant women only has no couples who never conceived, and unplanned pregnancies have no time to pregnancy.")),
      interpretation = paste0(sprintf("%.0f%% conceived in the first cycle observed.", b[1, 4]), if (!is.null(ft)) sprintf(" %s: %s %s (%s%% CI %s to %s).", term_labels(ft$term, df)$terms[1], names(ft)[2], fmt_n(ft[1, 2]), format(p$conf %||% 95), fmt_n(ft[1, 3]), fmt_n(ft[1, 4]))))
  })

# ---------- stillbirth by week ----------
register("repro.gestation", "Burden", "Stillbirth risk by week of pregnancy", group = "Reproductive epidemiology", data = FALSE,
  desc = "The same deaths divided in two ways: by the births of that week, or by all fetuses still in the womb. The first falls towards term and the second rises, and only the second is a risk.",
  validated = "Modern Epidemiology, ch. 31 (fetuses at risk). Gordis, ch. 4 (perinatal mortality).",
  formula = "per births = stillbirths / births in the week;  risk = stillbirths / fetuses still in the womb at the start of the week",
  assumptions = "Every birth has a week of pregnancy. A pregnancy counts as at risk until birth.",
  params = list(p_table("rows", "Weeks of pregnancy", "week, stillbirths, live births, early neonatal deaths (optional)"), p_num("units", "Report per", 1000, min = 1)),
  fn = function(p, df) {
    x <- typed(p$rows, c("still", "live", "neonatal"), "week", optional = 1, min_rows = 2, what = "table of weeks"); d <- x$d; whole(d$still, d$live); if (sum(d$still) == 0) fail("There are no stillbirths."); neo <- "neonatal" %in% names(d) && any(!is.na(d$neonatal)); if (neo) { if (any(is.na(d$neonatal))) fail("Give the neonatal deaths for every week, or for none."); if (any(d$neonatal > d$live)) fail("Neonatal deaths cannot exceed live births.") }; wk <- suppressWarnings(as.numeric(sub("[^0-9.].*", "", d$week))); if (!any(is.na(wk)) && is.unsorted(wk)) fail("Write the weeks in order, earliest first.")
    code <- paste0(x$code, "\n", fill(r"---(
births <- d$still + d$live; in_womb <- rev(cumsum(rev(births))); unit <- {{u}}
limits <- function(x, n) if (n > 0) binom.test(x, n)$conf.int * unit else c(NA, NA)
per_birth <- unit * d$still / births; at_risk <- unit * d$still / in_womb
ci_birth <- t(mapply(limits, d$still, births)); ci_risk <- t(mapply(limits, d$still, in_womb)); {{n}}
)---", u = format(p$units, scientific = FALSE), n = if (neo) "delivered_risk <- unit * d$neonatal / d$live; perinatal <- unit * (d$still + d$neonatal) / births" else "")); e <- run_code(code); un <- sprintf("per %s", fmt_n(p$units)); lv <- factor(d$week, d$week)
    t <- data.frame(week = d$week, births = e$births, `fetuses at risk` = e$in_womb, stillbirths = d$still, a = e$per_birth, b = e$at_risk, lower = e$ci_risk[, 1], upper = e$ci_risk[, 2], check.names = FALSE); names(t)[5:6] <- c(paste("rate", un, "births"), paste("risk", un, "fetuses"))
    L <- data.frame(w = rep(lv, 2), v = c(e$per_birth, e$at_risk), k = rep(c("divided by births that week", "divided by fetuses at risk"), each = nrow(d)))
    res(tbl(t, "Stillbirths by week, divided two ways", "Limits belong to the last rate, the risk.", digits = 2), plt(ggplot2::ggplot(L[is.finite(L$v), ], ggplot2::aes(w, v, group = 1)) + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::geom_point(colour = PAL[1], size = 2) + ggplot2::facet_wrap(~k, scales = "free_y") + ggplot2::expand_limits(y = 0) + ggplot2::scale_x_discrete(guide = ggplot2::guide_axis(check.overlap = FALSE, n.dodge = if (length(lv) > 6) 2 else 1)) + ggplot2::labs(x = "Week of pregnancy", y = paste("Stillbirths", un)) + theme_epi(), "One falls, the other rises", h = 3.6),
      if (neo) tbl(stats::setNames(data.frame(d$week, e$delivered_risk, e$at_risk, e$perinatal), c("week", "neonatal deaths, if born now", "stillbirth risk this week", "perinatal deaths, all births")), sprintf("Deaths before and after birth, %s", un), "First column: per live birth that week. Second: per fetus still in the womb.", digits = 2), code = code,
      review = list(finding("info", "Which denominator?", "A fetus that is still in the womb can die this week, whether or not it will be born this week. Use fetuses at risk for causes and for the timing of delivery."), finding("warn", "Early births are not a random sample", "Babies are born early because something is wrong. The rate per births mixes that with the effect of being born early."), if (any(e$births == 0)) finding("info", "A week without births", "It has no rate per births, but the risk still counts.")),
      interpretation = sprintf("Over the whole period %s stillbirths %s pregnancies.", fmt_n(p$units * sum(d$still) / sum(e$births), 1), un))
  })

# ---------- birth weight ----------
register("repro.birthweight", "Burden", "Birth weight and infant death", group = "Reproductive epidemiology",
  desc = "Compares birth weight and mortality between groups the way it avoids the birth-weight paradox: the main bell curve, the small surplus of tiny babies, and mortality at each weight relative to the group's own curve.",
  validated = "Modern Epidemiology, ch. 31 (predominant and residual distribution, relative weight). Recovers known values from simulated births.",
  formula = "normal curve fitted to weights above the cut-off;  residual = share below it beyond what the curve predicts;  z = (weight - mean) / SD of the curve",
  assumptions = "Term births follow a normal curve. Large files are needed: mortality at each weight rests on few deaths.",
  params = list(p_var("weight", "Birth weight (grams)", kind = "numeric"), p_var("group", "Groups (optional)", required = FALSE), p_var("died", "Infant death (optional)", required = FALSE), only_if(p_level("event", "Value that means died", "died"), "died"), p_num("cut", "Lower end of the main curve (grams)", 2500, min = 500, max = 4000), p_num("width", "Width of the weight classes (grams)", 500, min = 50, max = 1000)),
  fn = function(p, df) {
    vars <- c(p$weight, p$group, p$died); if (anyDuplicated(vars)) fail("Choose a different variable for each question."); cc <- cc_note(df, vars); d0 <- df[stats::complete.cases(df[vars]), , drop = FALSE]; w <- d0[[p$weight]]; if (stats::median(w) < 100) fail("The weights look like kilograms. This method needs grams."); if (any(w <= 0)) fail("Weights must be above 0."); g0 <- if (has(p$group)) factor(d0[[p$group]]) else factor(rep("all", nrow(d0))); if (nlevels(g0) > 6) fail("Compare at most 6 groups."); if (any(tapply(w > p$cut, g0, sum) < 30)) fail("Every group needs at least 30 births above the cut-off."); ev <- if (has(p$died)) pick_level(d0[[p$died]], p$event)
    code <- fill(r"---(
d <- df[complete.cases(df[, {{v}}, drop = FALSE]), , drop = FALSE]; w <- d${{w}}; g <- {{g}}; cut <- {{c}}
main_curve <- function(w) { x <- w[w > cut]; f <- function(b) -sum(dnorm(x, b[1], exp(b[2]), log = TRUE)) + length(x) * pnorm(cut, b[1], exp(b[2]), lower.tail = FALSE, log.p = TRUE)
  b <- optim(c(median(w), log(mad(w))), f, control = list(parscale = c(100, 0.1), maxit = 2000))$par; m <- b[1]; s <- exp(b[2]); inside <- length(x) / pnorm(cut, m, s, lower.tail = FALSE)
  c(mean = m, sd = s, residual = max(0, 1 - inside / length(w))) }
curve <- sapply(split(w, g), main_curve)
z <- (w - curve["mean", as.character(g)]) / curve["sd", as.character(g)]
{{m}}
)---", v = qv(vars), w = bt(p$weight), g = if (has(p$group)) sprintf("factor(d$%s)", bt(p$group)) else "factor(rep(\"all\", nrow(d)))", c = p$cut, m = if (has(p$died)) fill(r"---(
dead <- as.integer(as.character(d${{d}}) == {{ev}})
breaks <- seq(floor(min(w) / {{wd}}) * {{wd}}, max(w) + {{wd}}, {{wd}}); class <- cut(w, breaks, right = FALSE, labels = head(breaks, -1), dig.lab = 6); zclass <- cut(z, c(-Inf, -4:3, Inf), labels = c("below -4", "-4 to -3", "-3 to -2", "-2 to -1", "-1 to 0", "0 to 1", "1 to 2", "2 to 3", "above 3"), right = FALSE)
rate <- function(k) { n <- table(k, g); x <- tapply(dead, list(k, g), sum); x[is.na(x)] <- 0; list(n = n, deaths = x, rate = 1000 * x / ifelse(n > 0, n, NA)) }
by_weight <- rate(class); by_z <- rate(zclass); total <- 1000 * tapply(dead, g, mean)
standard <- function(r) { ref <- r$rate[, 1]; ref[is.na(ref)] <- 0; apply(r$n, 2, function(n) sum(n * ref) / sum(n)) }      # each group with the mortality of the first group
expected <- rbind(standard(by_weight), standard(by_z))
)---", d = bt(p$died), ev = q(ev), wd = p$width) else "")
    e <- run_code(code, df); gs <- colnames(e$curve); n <- as.vector(table(e$g)); t <- data.frame(group = gs, births = n, mean = as.vector(tapply(e$w, e$g, mean)), below = 100 * as.vector(tapply(e$w < 2500, e$g, mean)), cm = e$curve[1, ], cs = e$curve[2, ], res = 100 * e$curve[3, ]); names(t) <- c("group", "births", "mean, all births", "below 2,500 g (%)", "main curve, mean", "main curve, SD", "surplus of small babies (%)"); cl <- function(r, k) { o <- data.frame(rownames(r$rate), stringsAsFactors = FALSE); for (j in seq_along(gs)) { o[[paste(gs[j], "births")]] <- as.vector(r$n[, j]); o[[paste(gs[j], "per 1,000")]] <- r$rate[, j] }; names(o)[1] <- k; o }
    x <- seq(min(e$w), max(e$w), length.out = 200); cu <- do.call(rbind, lapply(seq_along(gs), function(j) data.frame(x = x, y = (1 - e$curve[3, j]) * stats::dnorm(x, e$curve[1, j], e$curve[2, j]), g = gs[j]))); H <- data.frame(x = e$w, g = as.character(e$g)); mk <- function(r) { o <- data.frame(k = rep(rownames(r$rate), length(gs)), v = as.vector(r$rate), n = as.vector(r$n), g = rep(gs, each = nrow(r$rate))); o$k <- factor(o$k, rownames(r$rate)); o[o$n >= 10 & o$v > 0, ] }
    mp <- function(r, xl) ggplot2::ggplot(mk(r), ggplot2::aes(k, v, colour = g, group = g)) + ggplot2::geom_line(linewidth = 0.9) + ggplot2::geom_point(size = 2) + ggplot2::scale_y_log10() + ggplot2::scale_colour_manual(values = PAL, name = p$group) + ggplot2::labs(x = xl, y = "Deaths per 1,000 (log)") + theme_epi() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)); ok <- has(p$died) && nrow(mk(e$by_weight)) > 1
    res(txt(cc$note), tbl(t, "Birth weight in each group", digits = 1), plt(ggplot2::ggplot(H, ggplot2::aes(x)) + ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 45, fill = "#b9d3dc") + ggplot2::geom_line(data = cu, ggplot2::aes(x, y), colour = PAL[2], linewidth = 1) + ggplot2::facet_wrap(~g) + ggplot2::labs(x = "Birth weight (grams)", y = "Density") + theme_epi(), "Weights and the main curve", h = 3.8),
      if (has(p$died)) tbl(cl(e$by_weight, "from (grams)"), "Mortality by birth weight", digits = 1), if (ok) plt(mp(e$by_weight, "Birth weight, from (grams)"), "Mortality by weight in grams", h = 3.8), if (has(p$died)) tbl(cl(e$by_z, "SDs from own mean"), "Mortality by weight relative to the own curve", digits = 1), if (ok) plt(mp(e$by_z, "Standard deviations from the group's own mean"), "Mortality by relative weight", h = 3.8),
      if (has(p$died) && length(gs) > 1) tbl(data.frame(group = gs, `deaths per 1,000` = as.vector(e$total), `expected, by grams` = e$expected[1, ], `expected, by relative weight` = e$expected[2, ], check.names = FALSE), sprintf("With the weight-specific mortality of %s", gs[1]), digits = 1), code = code,
      review = list(missing_finding(cc), if (length(gs) > 1) finding("warn", "Do not adjust for birth weight in grams", "At the same low weight, babies from the lighter group often die less. That crossing is an artefact: the same weight means something else in each group. Compare relative weight, or total mortality."), if (has(p$died) && sum(e$dead) < 50) finding("warn", "Few deaths", sprintf("There are only %d deaths. Mortality by weight class is very uncertain.", sum(e$dead))), finding("info", "The surplus matters most", "The small group of tiny babies outside the main curve carries most of the deaths. A shift of the whole curve need not change mortality at all.")),
      interpretation = sprintf("The main curve has a mean of %s grams; %s%% of babies are small beyond what the curve predicts.", paste(sprintf("%s (%s)", fmt_n(t[[5]], 0), gs), collapse = ", "), paste(fmt_n(t[[7]], 1), collapse = ", ")))
  })

# ---------- diet ----------
register("nutri.intake", "Regress", "Nutrient intake from a food list", group = "Nutritional epidemiology",
  desc = "Turns a food-frequency questionnaire into the daily intake of a nutrient for each person, and shows which foods the nutrient comes from.",
  validated = "Modern Epidemiology, ch. 29 on nutritional epidemiology and Gordis, ch. 11 (measuring exposure). The sums are checked by hand.",
  formula = "intake a day = sum of (times a day x portion in grams x nutrient per 100 g / 100)",
  assumptions = "The composition table fits the foods people ate, and everybody has the portion given. The unit of frequency is the same for all foods.",
  params = list(p_table("rows", "Foods", "food variable, portion (g), nutrient per 100 g"), p_choice("per", "Questionnaire asks for times", c("a day", "a week", "a month")), p_var("by", "Compare between (optional)", required = FALSE), p_var("energy", "Energy intake (optional)", kind = "numeric", required = FALSE, help = "Adds the intake per 1,000 units of energy, the nutrient density."), p_num("low", "Low intake: below (optional)", required = FALSE, min = 0)),
  fn = function(p, df) {
    x <- typed(p$rows, c("portion", "per100"), "food", what = "table of foods", name = "foods"); f <- x$d; bad <- setdiff(f$food, names(df)); if (length(bad)) fail(sprintf("The data have no variable called %s.", paste(bad, collapse = ", "))); if (anyDuplicated(f$food)) fail("A food is listed twice."); if (any(f$portion < 0 | f$per100 < 0)) fail("Portions and nutrients cannot be negative."); if (any(!vapply(f$food, function(v) is.numeric(df[[v]]), TRUE))) fail("Every food variable must be a number of times."); if (any(vapply(f$food, function(v) any(df[[v]] < 0, na.rm = TRUE), TRUE))) fail("A food has negative frequencies."); if (sum(f$portion * f$per100) == 0) fail("No food contains the nutrient."); vars <- c(f$food, p$by, p$energy); cc <- cc_note(df, vars); if (cc$n < 2) fail("There are too few complete rows."); if (has(p$energy) && any(df[[p$energy]] <= 0, na.rm = TRUE)) fail("Energy must be above 0.")
    code <- paste0(x$code, "\n", fill(r"---(
d <- df[complete.cases(df[, {{v}}, drop = FALSE]), , drop = FALSE]
parts <- sweep(as.matrix(d[, foods$food, drop = FALSE]) / {{k}}, 2, foods$portion * foods$per100 / 100, "*")
intake <- rowSums(parts); source <- 100 * colSums(parts) / sum(parts)
between <- if (var(intake) > 0) 100 * apply(parts, 2, function(a) cov(a, intake)) / var(intake) else NA * source      # which foods make people differ
summary_of <- function(z) c(n = length(z), mean = mean(z), sd = sd(z), quantile(z, c(0.05, 0.25, 0.5, 0.75, 0.95)))
{{g}}
)---", v = qv(vars), k = c("a day" = "1", "a week" = "7", "a month" = "30.4")[[p$per]], g = paste(c(if (has(p$by)) sprintf("groups <- do.call(rbind, tapply(intake, factor(d$%s), summary_of))", bt(p$by)), if (has(p$energy)) sprintf("density <- 1000 * intake / d$%s", bt(p$energy))), collapse = "\n")))
    e <- run_code(code, df); sm <- function(m, l) { m <- rbind(m); o <- data.frame(l, m); names(o) <- c("who", "people", "mean", "SD", "5th", "25th", "median", "75th", "95th"); if (has(p$low)) o$low <- NULL; o }; tot <- sm(rbind(e$summary_of(e$intake), if (has(p$energy)) e$summary_of(e$density), if (has(p$by)) e$groups), c("everyone", if (has(p$energy)) "everyone, per 1,000 of energy", if (has(p$by)) rownames(e$groups))); o <- order(-e$source); top <- o[seq_len(min(15, length(o)))]
    res(txt(cc$note), tbl(tot, "Intake a day", "In the unit of the composition table.", digits = 2), plt(ggplot2::ggplot(data.frame(x = e$intake), ggplot2::aes(x)) + ggplot2::geom_histogram(bins = 30, fill = PAL[1], colour = "white") + (if (has(p$low)) ggplot2::geom_vline(xintercept = p$low, linetype = 2) else NULL) + ggplot2::labs(x = "Intake a day", y = "People") + theme_epi(), "Spread of the intake", h = 3.4),
      tbl(data.frame(food = f$food, `share of all intake (%)` = e$source, cumulative = NA, `share of differences (%)` = e$between, check.names = FALSE)[o, ] |> transform(cumulative = cumsum(e$source[o])) |> stats::setNames(c("food", "share of all intake (%)", "cumulative (%)", "share of the differences (%)")), "Which foods it comes from", "Last column: how much each food explains of the differences between people.", digits = 1), plt(ggplot2::ggplot(data.frame(f = factor(f$food[top], rev(f$food[top])), v = e$source[top]), ggplot2::aes(v, f)) + ggplot2::geom_col(fill = PAL[1], width = 0.7) + ggplot2::labs(x = "Share of all intake (%)", y = NULL) + theme_epi(), "Main sources", h = max(2.2, 1 + 0.27 * length(top))),
      if (has(p$low)) tbl(data.frame(quantity = "People below the limit", value = sum(e$intake < p$low), `%` = 100 * mean(e$intake < p$low), check.names = FALSE), sprintf("Intake below %s", format(p$low)), digits = 1), code = code,
      review = list(missing_finding(cc), finding("info", "Better for ranking than for amounts", "Food lists place people in the right order fairly well, but the amounts are often off. Check the instrument against food records or a biomarker."), if (!has(p$energy)) finding("info", "Big eaters eat more of everything", "Intake follows body size and activity. Add the energy intake, and use the energy adjustment method for associations with disease."), if (has(p$low)) finding("warn", "The share below the limit is too high", "One questionnaire mixes differences between people with error and daily variation, which widens the spread.")),
      interpretation = sprintf("Mean intake %s a day; %s is the main source with %.0f%%.", fmt_n(mean(e$intake)), f$food[o[1]], e$source[o[1]]))
  })

register("nutri.validity", "Regress", "Validity of a questionnaire against repeated records", group = "Nutritional epidemiology", stochastic = TRUE,
  desc = "Compares a questionnaire with several days of food records, or repeated blood tests, and removes the day-to-day variation that hides part of the correlation. Also says how many days of records are needed.",
  validated = "Beyond the Basics, ch. 8 (validity and reliability studies), Modern Epidemiology, ch. 29. The correction is checked on simulated data with a known correlation.",
  formula = "corrected r = observed r x sqrt(1 + (within / between variance) / days);  days needed = r^2 / (1 - r^2) x within / between",
  assumptions = "Errors of the records are independent from day to day and of the errors in the questionnaire. If both rely on memory, the correlation comes out too high.",
  params = list(p_var("x", "Questionnaire", kind = "numeric"), p_var("ref", "Reference, one variable for each day", kind = "numeric", multiple = TRUE), p_bool("log", "Take logs first", FALSE), p_num("target", "Wanted correlation with the usual value", 0.9, min = 0.1, max = 0.99), p_num("groups", "Compare by equal groups", 5, min = 2, max = 10)),
  fn = function(p, df) {
    if (length(p$ref) < 2) fail("Choose at least two days of the reference."); if (p$x %in% p$ref) fail("The questionnaire cannot also be a reference."); vars <- c(p$x, p$ref); cc <- cc_note(df, vars); d0 <- df[stats::complete.cases(df[vars]), vars]; if (nrow(d0) < 15) fail("At least 15 complete people are needed."); if (isTRUE(p$log) && any(d0 <= 0)) fail("Logs need values above 0."); if (length(unique(d0[[1]])) < p$groups) fail("The questionnaire has fewer values than the groups asked for.")
    code <- fill(r"---(
d <- as.matrix(df[complete.cases(df[, {{v}}]), {{v}}]); {{l}}x <- d[, 1]; R <- d[, -1]; k <- ncol(R)
valid <- function(x, R) { m <- rowMeans(R); within <- sum((R - m)^2) / (nrow(R) * (k - 1)); between <- var(m) - within / k; r <- cor(x, m)
  c(r = r, within = within, between = between, ratio = if (between > 0) within / between else NA, corrected = if (between > 0) r * sqrt(1 + within / between / k) else NA) }
est <- valid(x, R); set.seed(20261228)
boot <- replicate(1000, { i <- sample.int(length(x), replace = TRUE); valid(x[i], R[i, ])[c("r", "corrected")] })
days <- {{t}}^2 / (1 - {{t}}^2) * est["ratio"]; slope <- cov(x, rowMeans(R)) / var(x)
part <- function(z) ceiling(rank(z, ties.method = "average") / length(z) * {{g}}); a <- part(x); b <- part(rowMeans(R))
)---", v = qv(vars), l = if (isTRUE(p$log)) "d <- log(d); " else "", t = p$target, g = as.integer(p$groups)); e <- run_code(code, df); s <- e$est; if (is.na(s["corrected"])) fail("The reference varies as much within people as between them, so it cannot tell people apart. More days are needed."); ci <- apply(e$boot, 1, stats::quantile, c(0.025, 0.975), na.rm = TRUE); g <- as.integer(p$groups); D <- 1:max(14, ceiling(min(e$days, 60)))
    res(txt(cc$note), tbl(data.frame(correlation = c("as observed", "corrected for daily variation"), r = c(s["r"], min(1, s["corrected"])), lower = ci[1, ], upper = pmin(1, ci[2, ])), "Questionnaire against the reference", "Intervals from resampling people.", digits = 2), plt(ggplot2::ggplot(data.frame(x = e$x, y = rowMeans(e$R)), ggplot2::aes(x, y)) + ggplot2::geom_point(colour = PAL[1], alpha = 0.6) + ggplot2::geom_smooth(method = "lm", formula = y ~ x, colour = PAL[2]) + ggplot2::labs(x = p$x, y = "Mean of the reference days") + theme_epi(), "Questionnaire and mean of the reference"),
      tbl(data.frame(quantity = c("Variance within people", "Variance between people", "Within / between", sprintf("Days needed for r = %s", format(p$target)), "Slope of reference on questionnaire"), value = c(s["within"], s["between"], s["ratio"], ceiling(e$days), e$slope)), "Daily variation"), plt(ggplot2::ggplot(data.frame(d = D, r = sqrt(1 / (1 + s[["ratio"]] / D))), ggplot2::aes(d, r)) + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::geom_hline(yintercept = p$target, linetype = 2) + ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::labs(x = "Days of records", y = "Correlation with usual value") + theme_epi(), "How many days are enough", h = 3.4),
      tbl(data.frame(placed = c("in the same group", "in the same or the next group", "in opposite end groups"), `people (%)` = 100 * c(mean(e$a == e$b), mean(abs(e$a - e$b) <= 1), mean(abs(e$a - e$b) == g - 1)), check.names = FALSE), sprintf("Placed in one of %d groups by both", g), digits = 1), code = code,
      review = list(missing_finding(cc), if (length(p$ref) == 2) finding("info", "Two days are the minimum", "The correction then rests on a rough estimate of the daily variation."), finding("info", "The slope corrects associations", "Dividing a regression coefficient for the questionnaire by this slope corrects it for error. The regression calibration method does so with a proper interval."), if (s["corrected"] > 1) finding("warn", "Corrected above 1", "Small numbers can push it past 1. It is shown as 1.")),
      interpretation = sprintf("Correlation %.2f as observed and %.2f after removing daily variation; about %d days of records are needed for a correlation of %s with the usual value.", s["r"], min(1, s["corrected"]), as.integer(ceiling(e$days)), format(p$target)))
  })

# ---------- genetics ----------
register("gen.trios", "Genetic", "Case-parent trios, log-linear model", group = "Genetic association", data = FALSE,
  desc = "From sick children and both parents, the relative risk with one and with two copies of an allele, and whether the mother's own genes matter during pregnancy. Parents act as controls, so differences between populations cannot confound.",
  validated = "Modern Epidemiology, ch. 28 and 31 (case-parent triads). Fitted by Poisson regression and checked against direct maximisation of the likelihood.",
  formula = "ln(expected trios) = mating type + ln(R1) if one copy + ln(R2) if two copies + ln(2) for three heterozygotes",
  assumptions = "Among couples with the same pair of genotypes, it does not matter which parent has which. Transmission follows Mendel in the population.",
  params = list(p_table("rows", "Trios by number of copies of the allele", "mother (0-2), father (0-2), child (0-2), trios"), p_bool("maternal", "Also estimate the mother's genotype", TRUE), conf_param()),
  fn = function(p, df) {
    x <- typed(p$rows, c("m", "f", "c", "n"), NULL, min_rows = 3, what = "table of trios"); d <- x$d; whole(d$n); if (any(!unlist(d[1:3]) %in% 0:2)) fail("Copies must be 0, 1 or 2."); ok <- d$c >= (d$m == 2) + (d$f == 2) & d$c <= (d$m > 0) + (d$f > 0); if (any(!ok & d$n > 0)) fail(sprintf("A child with %d copies cannot come from parents with %d and %d.", d$c[!ok & d$n > 0][1], d$m[!ok & d$n > 0][1], d$f[!ok & d$n > 0][1])); if (anyDuplicated(d[1:3])) fail("A combination is listed twice."); if (sum(d$n) < 10) fail("There are too few trios.")
    code <- paste0(x$code, "\n", fill(r"---(
cells <- expand.grid(m = 0:2, f = 0:2, c = 0:2); cells <- cells[cells$c >= (cells$m == 2) + (cells$f == 2) & cells$c <= (cells$m > 0) + (cells$f > 0), ]
cells <- merge(cells, d, all.x = TRUE); cells$n[is.na(cells$n)] <- 0      # the 15 possible trios
cells$mating <- factor(paste(pmin(cells$m, cells$f), pmax(cells$m, cells$f))); cells$twice <- ifelse(cells$m == 1 & cells$f == 1 & cells$c == 1, log(2), 0)
cells$C1 <- +(cells$c == 1); cells$C2 <- +(cells$c == 2); cells$M1 <- +(cells$m == 1); cells$M2 <- +(cells$m == 2)
fit0 <- glm(n ~ mating + offset(twice), poisson, cells); fit1 <- update(fit0, . ~ . + C1 + C2)
fit <- {{f}}
test_child <- anova(fit0, fit1, test = "LRT"); test_mother <- anova(fit1, update(fit1, . ~ . + M1 + M2), test = "LRT")
one <- with(cells, c == 1 & m != f); from_mother <- sum(cells$n[one & cells$m > cells$f]); from_father <- sum(cells$n[one & cells$m < cells$f])
)---", f = if (isTRUE(p$maternal)) "update(fit1, . ~ . + M1 + M2)" else "fit1")); e <- run_code(code); s <- summary(e$fit)$coefficients; k <- intersect(c("C1", "C2", "M1", "M2"), rownames(s)); if (!all(c("C1", "C2") %in% k)) fail("These trios do not contain enough different combinations to estimate the effects."); z <- stats::qnorm(1 - (1 - ci_pct(p)) / 2); ok <- s[k, 2] < 20; lb <- c(C1 = "child, one copy", C2 = "child, two copies", M1 = "mother, one copy", M2 = "mother, two copies")[k]
    r <- data.frame(who = lb, est = exp(s[k, 1]), lower = exp(s[k, 1] - z * s[k, 2]), upper = exp(s[k, 1] + z * s[k, 2]), p = s[k, 4]); r[!ok, 2:5] <- NA; t <- r; names(t) <- c("genotype", "relative risk", ci_names(p), "p"); n1 <- e$from_mother + e$from_father; po <- if (n1 > 0) stats::binom.test(e$from_mother, n1); ce <- e$cells; ex <- stats::fitted(e$fit)
    res(tbl(t, "Relative risk by genotype", "Compared with no copy. Empty where the trios cannot tell."), if (any(ok)) plt(forest_plot(data.frame(label = lb[ok], est = r$est[ok], lower = r$lower[ok], upper = r$upper[ok]), xlab = "Relative risk"), "Relative risks", h = 2.6),
      tbl(data.frame(test = c("Child's genotype", "Mother's genotype, given the child's"), `chi-square` = c(e$test_child$Deviance[2], e$test_mother$Deviance[2]), df = c(e$test_child$Df[2], e$test_mother$Df[2]), p = c(e$test_child[2, 5], e$test_mother[2, 5]), check.names = FALSE), "Likelihood ratio tests"), tbl(data.frame(`copy came from` = c("mother", "father"), children = c(e$from_mother, e$from_father), check.names = FALSE), "Children with one copy whose origin is clear", if (n1 > 0) sprintf("Exact test that both parents pass it on equally often: p %s.", sub("^([0-9])", "= \\1", fmt_p(po$p.value)))),
      tbl(data.frame(mother = ce$m, father = ce$f, child = ce$c, seen = ce$n, expected = ex), "The 15 kinds of trio", digits = 1), code = code,
      review = list(if (sum(d$n) < 100) finding("warn", "Few trios", "Families where both parents have the same two alleles tell nothing. With under about 100 trios the intervals are wide."), finding("info", "No main effect of an exposure", "Trios show whether a gene works differently in exposed children, but not the effect of the exposure itself."), if (n1 > 0 && po$p.value < 0.05) finding("info", "Origin of the allele", "The allele comes more often from one parent. That can mean parent-of-origin effects, or an effect of the mother's own genes.")),
      interpretation = sprintf("One copy: relative risk %s; two copies: %s; test of the child's genotype p %s.", fmt_n(r$est[1]), fmt_n(r$est[2]), sub("^([0-9])", "= \\1", fmt_p(e$test_child[2, 5]))))
  })

register("gen.fprp", "Genetic", "Is a significant finding real? (FPRP)", group = "Genetic association", data = FALSE,
  desc = "The chance that a statistically significant association is false, given how likely it was before the study and the power to find it. Meant for genetic variants, and useful for any search through many candidates.",
  validated = "Modern Epidemiology, ch. 28 (false positive report probability). The formula is written out and checked by hand.",
  formula = "FPRP = p(1 - prior) / (p(1 - prior) + power x prior)",
  assumptions = "The estimate is normal on the log scale. The prior is a judgement made before seeing the result.",
  params = list(p_table("rows", "Findings", "name, odds ratio, lower limit, upper limit"), p_text("priors", "Prior probabilities", "0.25, 0.1, 0.01, 0.001, 0.0001"), p_num("target", "Odds ratio you would expect if real", 1.5, min = 1.01, max = 20), p_num("cut", "Noteworthy if below", 0.2, min = 0.01, max = 0.9)),
  fn = function(p, df) {
    x <- typed(p$rows, c("or", "lower", "upper"), "name", what = "table of findings"); d <- x$d; if (any(d$lower <= 0 | d$lower >= d$upper | d$or < d$lower | d$or > d$upper)) fail("Every odds ratio must lie between its limits, and all must be above 0."); pr <- nums(p$priors); if (!length(pr) || any(pr <= 0 | pr >= 1)) fail("Prior probabilities lie between 0 and 1, such as 0.1, 0.01."); if (length(pr) > 8) fail("Give at most 8 prior probabilities.")
    code <- paste0(x$code, "\n", fill(r"---(
b <- log(d$or); se <- (log(d$upper) - log(d$lower)) / (2 * qnorm(0.975)); p <- 2 * pnorm(-abs(b / se))
size <- log({{t}}); power <- pnorm(-abs(b / se) + size / se) + pnorm(-abs(b / se) - size / se)      # chance of a result this strong if the effect is real
prior <- {{p}}; fprp <- sapply(prior, function(q) p * (1 - q) / (p * (1 - q) + power * q)); fprp <- matrix(fprp, nrow(d))
prior_needed <- p * (1 - {{c}}) / (p * (1 - {{c}}) + {{c}} * power)
)---", t = p$target, p = lit(pr), c = p$cut)); e <- run_code(code); f <- data.frame(d$name, e$fprp); names(f) <- c("finding", paste("prior", format(pr, trim = TRUE, scientific = FALSE, drop0trailing = TRUE))); g <- 10^seq(-5, -0.05, length.out = 80); L <- do.call(rbind, lapply(seq_len(min(5, nrow(d))), function(i) data.frame(g = g, v = e$p[i] * (1 - g) / (e$p[i] * (1 - g) + e$power[i] * g), k = d$name[i])))
    res(tbl(f, "Chance that the finding is false", sprintf("Values below %s count as noteworthy.", format(p$cut))), plt(ggplot2::ggplot(L, ggplot2::aes(g, v, colour = k)) + ggplot2::geom_hline(yintercept = p$cut, linetype = 2) + ggplot2::geom_line(linewidth = 1, show.legend = nrow(d) > 1) + ggplot2::scale_x_log10() + ggplot2::scale_colour_manual(values = PAL, name = NULL) + ggplot2::labs(x = "Prior probability (log scale)", y = "Chance of being false") + theme_epi(), "How much the prior matters", h = 3.6), tbl(data.frame(finding = d$name, `odds ratio` = d$or, p = e$p, `power at this p` = e$power, `prior needed` = e$prior_needed, check.names = FALSE), "What went into it", digits = 4), code = code,
      review = list(finding("info", "Choose the prior first", "For a random variant 1 in 10,000 or less is usual; for a strong candidate with laboratory support 1 in 10. Choosing it after seeing the result defeats the purpose."), finding("info", "Not a measure of bias", "A biased study can have a low value and still be wrong.")),
      interpretation = paste(sprintf("%s: noteworthy if the prior was at least %s.", d$name[seq_len(min(3, nrow(d)))], format(signif(e$prior_needed[seq_len(min(3, nrow(d)))], 2), scientific = FALSE, trim = TRUE)), collapse = " "))
  })

register("gen.kin", "Genetic", "Kin-cohort: risk in carriers from their relatives", group = "Genetic association", stochastic = TRUE, pkgs = "survival",
  desc = "Test volunteers for a rare variant and ask about disease in their parents, brothers, sisters and children. Relatives of carriers are carriers half of the time, so the two groups of relatives together give the risk by age for carriers and non-carriers.",
  validated = "Modern Epidemiology, ch. 28 (kin-cohort design). Recovers known risks from simulated families.",
  formula = "relatives of carriers = (1 + q)/2 x carriers + (1 - q)/2 x non-carriers;  relatives of non-carriers = q x carriers + (1 - q) x non-carriers",
  assumptions = "One copy of the variant is enough, first-degree relatives only, Mendelian inheritance. People did not volunteer because of disease in the family.",
  params = list(p_var("family", "Family (volunteer)"), p_var("carrier", "Volunteer is a carrier?"), p_level("yes", "Value that means carrier", "carrier"), p_var("age", "Relative's age at disease or last known", kind = "numeric"), p_var("event", "Relative had the disease?"), p_level("ill", "Value that means disease", "event"), p_num("q", "Allele frequency in the population", 0.01, min = 0, max = 0.5), p_text("ages", "Report risk up to ages", "50, 60, 70, 80"), p_num("B", "Resampled families", 300, min = 100, max = 5000)),
  fn = function(p, df) {
    vars <- c(p$family, p$carrier, p$age, p$event); if (anyDuplicated(vars)) fail("Choose a different variable for each question."); cc <- cc_note(df, vars); d0 <- df[stats::complete.cases(df[vars]), vars]; .need_two(d0[[2]], "carrier variable"); .need_two(d0[[4]], "disease variable"); y1 <- pick_level(d0[[2]], p$yes); y2 <- pick_level(d0[[4]], p$ill); if (any(tapply(as.character(d0[[2]]), as.character(d0[[1]]), function(v) length(unique(v))) > 1)) fail("In some families the volunteer is both a carrier and not. Each family needs one value."); a <- sort(nums(p$ages)); if (!length(a) || any(a <= 0)) fail("Give the ages as numbers, such as 50, 70."); if (length(unique(d0[[1]][as.character(d0[[2]]) == y1])) < 5) fail("At least 5 carrier families are needed.")
    code <- fill(r"---(
d <- df[complete.cases(df[, {{v}}]), {{v}}]; names(d) <- c("family", "carrier", "age", "ill"); d$family <- as.character(d$family)
d$carrier <- as.character(d$carrier) == {{y1}}; d$ill <- as.integer(as.character(d$ill) == {{y2}}); q <- {{q}}; ages <- {{a}}; grid <- sort(unique(c(0, ages, seq(0, max(d$age), length.out = 60))))
risk <- function(d) {                                    # disease risk by age among all relatives
  f <- survival::survfit(survival::Surv(age, ill) ~ 1, data = d); 1 - summary(f, times = grid, extend = TRUE)$surv
}
split_risk <- function(d) { a <- risk(d[d$carrier, ]); b <- risk(d[!d$carrier, ]); w1 <- (1 + q) / 2; w0 <- q
  carriers <- ((1 - w0) * a - (1 - w1) * b) / (w1 - w0); others <- (w1 * b - w0 * a) / (w1 - w0)
  cbind(carriers = cummax(pmin(1, pmax(0, carriers))), others = cummax(pmin(1, pmax(0, others)))) }      # risks can only rise
est <- split_risk(d); set.seed(20261228)
fam <- split(seq_len(nrow(d)), d$family); type <- sapply(fam, function(i) d$carrier[i[1]])
boot <- replicate({{B}}, { pick <- c(sample(which(type), replace = TRUE), sample(which(!type), replace = TRUE)); split_risk(d[unlist(fam[pick]), ]) })
)---", v = qv(vars), y1 = q(y1), y2 = q(y2), q = p$q, a = lit(a), B = as.integer(p$B)); e <- run_code(code, df); i <- match(a, e$grid); ci <- function(j) apply(e$boot[i, j, , drop = FALSE], 1, stats::quantile, c(0.025, 0.975)); c1 <- ci(1); c0 <- ci(2); band <- function(j, k) { b <- apply(e$boot[, j, ], 1, stats::quantile, c(0.025, 0.975)); data.frame(x = e$grid, v = 100 * e$est[, j], lo = 100 * b[1, ], hi = 100 * b[2, ], k = k) }; L <- rbind(band(1, "carriers"), band(2, "non-carriers")); nf <- tapply(e$d$family, e$d$carrier, function(v) length(unique(v)))
    res(txt(cc$note), tbl(data.frame(`up to age` = a, carriers = 100 * e$est[i, 1], lower = 100 * c1[1, ], upper = 100 * c1[2, ], others = 100 * e$est[i, 2], `lower ` = 100 * c0[1, ], `upper ` = 100 * c0[2, ], check.names = FALSE) |> stats::setNames(c("up to age", "carriers (%)", "carriers, lower", "carriers, upper", "non-carriers (%)", "non-carriers, lower", "non-carriers, upper")), "Risk of the disease by age", "95% limits from resampling whole families.", digits = 1), plt(ggplot2::ggplot(L, ggplot2::aes(x, v, colour = k, fill = k)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) + ggplot2::geom_step(linewidth = 1) + ggplot2::scale_colour_manual(values = PAL, name = NULL, aesthetics = c("colour", "fill")) + ggplot2::labs(x = "Age", y = "Ever had the disease (%)") + theme_epi(), "Risk by age"),
      tbl(data.frame(`relatives of` = c("carriers", "non-carriers"), families = as.vector(nf[c("TRUE", "FALSE")]), relatives = c(sum(e$d$carrier), sum(!e$d$carrier)), `with the disease` = c(sum(e$d$ill[e$d$carrier]), sum(e$d$ill[!e$d$carrier])), check.names = FALSE), "What the data hold"), code = code,
      review = list(missing_finding(cc), finding("warn", "Why did they volunteer?", "If people with ill relatives volunteer more often, the risk comes out too high for everyone, carriers and others."), if (max(e$d$age) < max(a)) finding("warn", "Beyond the data", "No relative reached the highest age asked for. The risk there repeats the last one known.")),
      interpretation = sprintf("Up to age %s the risk is %.0f%% in carriers (95%% CI %.0f to %.0f) and %.0f%% in others.", a[length(a)], 100 * e$est[i, 1][length(a)], 100 * c1[1, length(a)], 100 * c1[2, length(a)], 100 * e$est[i, 2][length(a)]))
  })

register("gen.combos", "Genetic", "Many variants together", group = "Genetic association", data = FALSE,
  desc = "Several common variants, each with a small effect: how many people carry how many of them, how the risk grows with the number, and how thinly a study spreads over the combinations.",
  validated = "Modern Epidemiology, ch. 28 (ten genotypes held by half the people each: 1 in 1,024 has all ten).",
  formula = "share with a combination = product of the single shares;  combinations = 2^variants;  risk = product of the single ratios",
  assumptions = "Variants are inherited independently, and their ratios multiply.",
  params = list(p_table("rows", "Variants", "name, people with the risk genotype (%), odds ratio"), p_num("n", "Controls in the study", 1000, min = 1), p_num("top", "Cases with all of them (optional)", required = FALSE, min = 0, help = "With the number of cases, gives an upper bound for the share of disease due to the full combination."), p_num("cases", "Cases in all (optional)", required = FALSE, min = 1)),
  fn = function(p, df) {
    x <- typed(p$rows, c("share", "or"), "variant", min_rows = 2, what = "table of variants"); d <- x$d; if (any(d$share <= 0 | d$share >= 100)) fail("Shares lie between 0 and 100 percent."); if (any(d$or <= 0)) fail("Odds ratios must be above 0."); if (nrow(d) > 200) fail("Enter at most 200 variants."); if (has(p$top) && !has(p$cases) || has(p$top) && p$top > p$cases) fail("Give the number of cases in all, at least as many as have every variant.")
    code <- paste0(x$code, "\n", fill(r"---(
f <- d$share / 100; k <- length(f); all_of_them <- prod(f); none <- prod(1 - f); combinations <- 2^k
people <- 1; cases <- 1                                                            # number of risk genotypes, one variant at a time
for (j in seq_len(k)) { people <- c(people * (1 - f[j]), 0) + c(0, people * f[j]); r <- d$or[j]; cases <- c(cases * (1 - f[j]), 0) + c(0, cases * f[j] * r) }
risk <- cases / people; relative <- risk / risk[1]; cases <- cases / sum(cases)
typical <- sum(people * relative); auc <- sum(outer(cases, people) * (outer(0:k, 0:k, ">") + 0.5 * outer(0:k, 0:k, "==")))
)---")); e <- run_code(code); n <- 0:e$k; big <- e$people > 0.0005 | e$cases > 0.0005; t <- data.frame(number = n, `people (%)` = 100 * e$people, `cases (%)` = 100 * e$cases, `odds against none` = e$relative, `odds against average` = e$relative / e$typical, check.names = FALSE)[big, ]
    res(tbl(t, "By number of risk genotypes", "Counts held by fewer than 1 in 2,000 are left out.", digits = 2), plt(ggplot2::ggplot(data.frame(n = rep(n, 2), v = 100 * c(e$people, e$cases), k = rep(c("people", "cases"), each = length(n)))[rep(big, 2), ], ggplot2::aes(n, v, colour = k)) + ggplot2::geom_line(linewidth = 1) + ggplot2::geom_point(size = 2) + ggplot2::scale_colour_manual(values = PAL, name = NULL) + ggplot2::labs(x = "Number of risk genotypes", y = "%") + theme_epi(), "People and cases overlap", h = 3.6),
      tbl(data.frame(quantity = c("Possible combinations", "People with all of them, 1 in", "Controls expected with all of them", "Controls per combination, on average", "Chance that a case has more than a control (AUC)", if (has(p$top)) "Share of cases with all of them (%), upper bound"), value = c(e$combinations, 1 / e$all_of_them, p$n * e$all_of_them, p$n / e$combinations, e$auc, if (has(p$top)) 100 * p$top / p$cases)), "How thin it gets"), code = code,
      review = list(if (p$n * e$all_of_them < 5) finding("warn", "No controls will have them all", "The full combination cannot be studied against controls. Compare numbers of risk genotypes, or look among cases only."), finding("info", "Small effects add up slowly", "Even many variants with ratios near 1.2 hardly separate cases from others. An AUC of 0.5 is a coin toss.")),
      interpretation = sprintf("One person in %s carries all %d. The number of risk genotypes separates cases from others with an AUC of %.2f.", fmt_n(1 / e$all_of_them, 0), e$k, e$auc))
  })

register("gen.mdr", "Genetic", "Search for gene combinations (MDR)", group = "Genetic association", stochastic = TRUE,
  desc = "Looks for the pair or triple of variants whose combination best separates cases from controls, sorting each combination into high or low risk. Every candidate is judged on people who were not used to build it, and against shuffled data.",
  validated = "Modern Epidemiology, ch. 28 (multifactor dimensionality reduction). Finds a purely joint effect in simulated genotypes and nothing when there is none.",
  formula = "a combination is high risk if cases / controls in it exceed cases / controls overall;  score = mean of sensitivity and specificity in left-out people",
  assumptions = "Unrelated people from one population. The search finds candidates and must be repeated in other people.",
  params = c(.event_params(), list(p_var("snps", "Variants or factors", multiple = TRUE), p_num("order", "Largest combination", 2, min = 1, max = 3), p_num("folds", "Parts for cross-validation", 10, min = 3, max = 20), p_num("B", "Shuffles for the p value", 100, min = 20, max = 2000))),
  fn = function(p, df) {
    y <- .outcome01(p, df); if (!y$bin) fail("The outcome must have two values: cases and controls."); if (length(p$snps) < 2) fail("Choose at least two variants."); if (p$outcome %in% p$snps) fail("The outcome cannot also be a variant."); K <- min(as.integer(p$order), length(p$snps)); if (choose(length(p$snps), K) > 5000) fail("There are too many combinations. Choose fewer variants or a smaller combination."); if (any(vapply(p$snps, function(v) length(unique(df[[v]])) > 6, TRUE))) fail("A variant has more than 6 values. Use genotypes, not measurements."); vars <- c(p$outcome, p$snps); cc <- cc_note(df, vars); if (cc$n < 40) fail("At least 40 complete people are needed.")
    code <- fill(r"---(
d <- df[complete.cases(df[, {{v}}]), ]; y <- {{y}}; G <- sapply(d[, {{s}}], function(x) as.integer(factor(x)) - 1L); set.seed(20261228)
fold <- integer(length(y)); for (v in 0:1) fold[y == v] <- sample(rep_len(seq_len({{f}}), sum(y == v)))
cell <- function(k) as.vector(G[, k, drop = FALSE] %*% 6^(seq_along(k) - 1)) + 1
balanced <- function(z, y) { n <- 6^3 + 1; out <- 0; tr <- 0      # accuracy within the parts used, and in the part left out
  for (i in seq_len({{f}})) { a <- fold != i; ca <- tabulate(z[a & y == 1], n); co <- tabulate(z[a & y == 0], n); high <- ca * sum(a & y == 0) > co * sum(a & y == 1); h <- high[z]
    out <- out + (mean(h[!a & y == 1]) + mean(!h[!a & y == 0])) / 2; tr <- tr + (mean(h[a & y == 1]) + mean(!h[a & y == 0])) / 2 }
  c(tr, out) / {{f}} }
search <- function(y, k) { S <- combn(ncol(G), k); s <- apply(S, 2, function(j) balanced(Z[[k]][[paste(j, collapse = " ")]], y)); s <- matrix(s, 2); i <- which.max(s[1, ]); list(S = S, s = s, best = S[, i], score = s[2, i]) }
Z <- lapply(seq_len({{K}}), function(k) { S <- combn(ncol(G), k); setNames(lapply(seq_len(ncol(S)), function(j) cell(S[, j])), apply(S, 2, paste, collapse = " ")) })
found <- lapply(seq_len({{K}}), function(k) search(y, k))
null <- replicate({{B}}, { s <- sample(y); sapply(seq_len({{K}}), function(k) search(s, k)$score) }); null <- matrix(null, {{K}})
p <- sapply(seq_len({{K}}), function(k) (1 + sum(null[k, ] >= found[[k]]$score)) / ({{B}} + 1)); top <- which.max(sapply(found, `[[`, "score"))
)---", v = qv(vars), y = y$code, s = qv(p$snps), f = as.integer(p$folds), K = K, B = as.integer(p$B)); if (min(table(eval(parse(text = y$code), list(d = df[stats::complete.cases(df[vars]), ])))) < 2 * p$folds) fail("There are too few cases or controls for that many parts.")
    e <- run_code(code, df); nm <- function(j) paste(p$snps[j], collapse = " + "); t <- do.call(rbind, lapply(seq_len(K), function(k) { f <- e$found[[k]]; data.frame(size = k, combination = nm(f$best), a = f$s[1, which.max(f$s[1, ])], b = f$score, p = e$p[k]) })); names(t)[3:4] <- c("score, people used", "score, people left out"); f <- e$found[[e$top]]; o <- order(-f$s[1, ])[seq_len(min(10, ncol(f$s)))]
    b <- f$best; g <- interaction(lapply(b, function(j) paste0(p$snps[j], "=", e$d[[p$snps[j]]])), sep = ", ", drop = TRUE); ca <- tapply(e$y, g, sum); n <- as.vector(table(g)); hi <- ca / (n - ca) > sum(e$y) / sum(1 - e$y); ct <- data.frame(combination = names(ca), cases = as.vector(ca), controls = n - as.vector(ca), group = ifelse(hi, "high risk", "low risk")); ct <- ct[order(-ct$cases / (ct$controls + 0.5)), ]; h <- hi[as.character(g)]; two <- c(sum(h & e$y == 1), sum(!h & e$y == 1), sum(h & e$y == 0), sum(!h & e$y == 0))
    res(txt(paste(y$said, cc$note)), tbl(t, "Best combination of each size", "0.5 is guessing and 1 is perfect. The p value compares the last score with shuffled data."), plt(ggplot2::ggplot(utils::head(transform(ct, l = factor(combination, rev(combination)), s = 100 * cases / (cases + controls)), 27), ggplot2::aes(s, l, fill = group)) + ggplot2::geom_col(width = 0.7) + ggplot2::geom_vline(xintercept = 100 * mean(e$y), linetype = 2) + ggplot2::scale_fill_manual(values = c(`high risk` = PAL[2], `low risk` = PAL[1]), name = NULL) + ggplot2::labs(x = "Cases among people with it (%)", y = NULL) + theme_epi(), sprintf("Risk by combination of %s", nm(b)), h = max(2.8, 1.2 + 0.27 * min(27, nrow(ct)))), tbl(ct[seq_len(min(27, nrow(ct))), ], "Cases and controls in each combination"), tbl(data.frame(combination = apply(f$S[, o, drop = FALSE], 2, nm), a = f$s[1, o], b = f$s[2, o]) |> stats::setNames(c("combination", "score, people used", "score, people left out")), "Runners-up"), code = code,
      review = list(missing_finding(cc), if (min(e$p) > 0.05) finding("info", "Nothing beyond chance", "The best combination does no better than the best one in shuffled data."), if (any(n < 10)) finding("warn", "Thin combinations", "Some combinations hold fewer than 10 people, and their high or low label is close to a guess."), finding("info", "Next step", "Test the combination found in new people, or with an interaction term in logistic regression.")),
      interpretation = sprintf("Best: %s, score %.2f in people left out (p %s).", nm(b), f$score, sub("^([0-9])", "= \\1", fmt_p(e$p[e$top]))))
  })
