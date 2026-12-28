# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Studio 1: study design and planning. epiR, pwr, powerSurvEpi, sampling, stats.

deff_txt <- "Design effect = 1 + (cluster size - 1) x ICC. Use 1 for individually sampled or randomised studies."
ss_common <- list(p_num("power", "Power", 0.8, min = 0.5, max = 0.999), p_num("alpha", "Two-sided significance level", 0.05, min = 0.0001, max = 0.5),
                  p_num("ratio", "Ratio of group sizes (group 2 : group 1)", 1, min = 0.05, max = 50), p_num("deff", "Design effect", 1, min = 1, help = deff_txt),
                  p_num("attrition", "Expected loss to follow-up or nonresponse (%)", 0, min = 0, max = 95))
inflate <- function(n, attr) ceiling(n / (1 - attr / 100))
ss_table <- function(rows, attr) { d <- data.frame(group = names(rows), `needed for analysis` = unlist(rows), check.names = FALSE)
  if (attr > 0) { up <- inflate(d[[2]], attr); if ("Total" %in% names(rows)) up[d$group == "Total"] <- sum(up[d$group != "Total"]); d[[sprintf("to recruit (allowing %s%% loss)", attr)]] <- up }; d }

register("design.ss_cohort", "Design", "Sample size: two proportions (cohort, trial, cross-sectional)", group = "Sample size and power", data = FALSE,
  desc = "People needed to detect a difference in risk or prevalence between two groups, also when some of them will not keep to their group.",
  validated = "The usual two-proportion formula (Fleiss, without continuity correction), written out here so that both groups are whole numbers at every ratio. Checked against stats::power.prop.test and epiR::epi.sscohortc.",
  formula = "n per group = (z_a/2 sqrt(2 p(1-p)) + z_b sqrt(p1(1-p1) + p0(1-p0)))^2 / (p1 - p0)^2, for equal groups. With r people in the comparison group for each exposed person: (z_a/2 sqrt((1 + 1/r) p(1-p)) + z_b sqrt(p1(1-p1) + p0(1-p0)/r))^2 / (p1 - p0)^2 exposed",
  params = c(list(p_num("p1", "Expected risk in the exposed or intervention group", min = 0, max = 1), p_num("p0", "Expected risk in the comparison group", min = 0, max = 1)), ss_common, list(p_num("drop_out", "Will stop the intervention (%)", 0, min = 0, max = 95, help = "They are counted in their group but take on the risk of the other one."), p_num("drop_in", "Comparison group who will take it anyway (%)", 0, min = 0, max = 95))),
  fn = function(p, df) {
    out <- (p$drop_out %||% 0) / 100; into <- (p$drop_in %||% 0) / 100; mixed <- out + into > 0; if (out + into >= 1) fail("With so many changing groups no difference is left."); if (p$p1 == p$p0) fail("The two risks are the same, so there is no difference to detect.")
    code <- paste0(if (mixed) sprintf("true1 <- %s; true0 <- %s; out <- %s; into <- %s\np1 <- (1 - out) * true1 + out * true0; p0 <- (1 - into) * true0 + into * true1      # risks after some people change groups\n", p$p1, p$p0, out, into) else sprintf("p1 <- %s; p0 <- %s\n", p$p1, p$p0), fill(r"---(
r <- {{r}}; p <- (p1 + r * p0) / (1 + r)                          # comparison people per exposed person; risk in both groups together
exposed <- ceiling(round({{deff}} * (qnorm(1 - {{alpha}} / 2) * sqrt(p * (1 - p) * (1 + 1 / r)) + qnorm({{power}}) * sqrt(p1 * (1 - p1) + p0 * (1 - p0) / r))^2 / (p1 - p0)^2, 6))
ss <- list(n.exp1 = exposed, n.exp0 = ceiling(round(exposed * r, 6))); ss$n.total <- ss$n.exp1 + ss$n.exp0
)---", r = p$ratio, deff = p$deff, alpha = p$alpha, power = p$power))
    e <- run_code(code); s <- e$ss
    res(tbl(ss_table(list(`Exposed or intervention` = s$n.exp1, Comparison = s$n.exp0, Total = s$n.total), p$attrition), "Sample size"), if (mixed) tbl(data.frame(risk = c("Exposed or intervention", "Comparison", "Difference"), `if all kept to it` = c(p$p1, p$p0, p$p1 - p$p0), `as the study will see it` = c(e$p1, e$p0, e$p1 - e$p0), check.names = FALSE), "Risks when some people change groups", sprintf("The study must be about %s times as large.", fmt_n(1 / (1 - out - into)^2, 2))),
        tbl(data.frame(quantity = c("Risk ratio to detect", "Risk difference to detect"), value = c(if (p$p0 > 0) p$p1 / p$p0 else NA, p$p1 - p$p0)), "Target effect"), code = code)
  })

register("design.ss_cc", "Design", "Sample size: case-control study", group = "Sample size and power", pkgs = "epiR", data = FALSE,
  desc = "Cases and controls needed to detect an odds ratio, given exposure prevalence among controls. Unmatched studies, or controls matched to each case.",
  validated = "The usual two-proportion formula (Fleiss, without continuity correction), with the power confirmed by simulation at 1 to 4 controls per case. It is written out here because epiR::epi.sscc gives the wrong split when the groups differ in size. Matched studies use the method of Dupont (1988) in epiR.",
  params = c(list(p_num("or", "Odds ratio to detect", min = 0.01), p_num("p0", "Exposure prevalence among controls", min = 0.001, max = 0.999), p_choice("design", "Controls", c("not matched", "matched to each case")), only_if(p_num("phi", "Correlation of exposure within a matched set", 0.2, min = 0, max = 0.99), "design", "matched to each case")), ss_common[1:3], ss_common[5]),
  fn = function(p, df) {
    m <- startsWith(p$design %||% "not", "matched"); if (m && abs(p$ratio - round(p$ratio)) > 1e-9) fail("A matched study needs a whole number of controls for each case.")
    code <- if (m) sprintf("ss <- epi.sscc(OR = %s, p0 = %s, n = NA, power = %s, r = %s, sided.test = 2, conf.level = %s, method = \"matched\", phi.coef = %s, fleiss = FALSE)", p$or, p$p0, p$power, p$ratio, 1 - p$alpha, p$phi)
            else fill(r"---(
p0 <- {{p0}}; p1 <- {{or}} * p0 / (1 + ({{or}} - 1) * p0)          # exposure among controls and among cases
r <- {{r}}; p <- (p1 + r * p0) / (1 + r)                          # controls per case; exposure in both groups together
cases <- ceiling((qnorm(1 - {{alpha}} / 2) * sqrt(p * (1 - p) * (1 + 1 / r)) + qnorm({{power}}) * sqrt(p1 * (1 - p1) + p0 * (1 - p0) / r))^2 / (p1 - p0)^2)
ss <- list(n.case = cases, n.control = ceiling(cases * r)); ss$n.total <- ss$n.case + ss$n.control
)---", or = p$or, p0 = p$p0, power = p$power, r = p$ratio, alpha = p$alpha)
    if (p$or == 1) fail("The odds ratio to detect cannot be 1.")
    e <- run_code(code); s <- e$ss
    res(tbl(ss_table(list(Cases = s$n.case, Controls = s$n.control, Total = s$n.total), p$attrition), "Sample size", "Ratio is controls per case."), code = code, review = list(if (m) finding("info", "The correlation matters", "Matching on something that goes with the exposure makes sets alike and raises the size. If you have no estimate, try 0.1 to 0.3. The formula takes sets to be equally alike; if some sets are far more alike than others, the power can be 5 to 10 points lower.")))
  })

register("design.ss_means", "Design", "Sample size: two means", group = "Sample size and power", pkgs = "epiR", data = FALSE,
  desc = "People needed to detect a difference between two group means.",
  validated = "epiR::epi.sscompc; checked against stats::power.t.test.",
  params = c(list(p_num("m1", "Expected mean, group 1"), p_num("m0", "Expected mean, group 2"), p_num("sd", "Standard deviation", min = 0)), ss_common),
  fn = function(p, df) {
    if (p$sd <= 0) fail("The standard deviation must be above 0."); if (p$m1 == p$m0) fail("The two means are the same, so there is no difference to detect.")
    code <- sprintf("ss <- epi.sscompc(treat = %s, control = %s, sigma = %s, n = NA, power = %s, r = %s, design = %s, sided.test = 2, conf.level = %s)\ncheck <- power.t.test(delta = abs(%s - %s), sd = %s, power = %s, sig.level = %s)", p$m1, p$m0, p$sd, p$power, 1 / p$ratio, p$deff, 1 - p$alpha, p$m1, p$m0, p$sd, p$power, p$alpha)
    code <- paste0(code, sprintf("\nn1 <- ceiling(round(ss$n.treat, 6)); n2 <- ceiling(round(max(ss$n.control, n1 * %s), 6))   # whole people", p$ratio))
    e <- run_code(code)
    res(tbl(ss_table(list(`Group 1` = e$n1, `Group 2` = e$n2, Total = e$n1 + e$n2), p$attrition), "Sample size", sprintf("Normal approximation. The exact t-test calculation for equal groups without clustering gives %d per group.%s", ceiling(e$check$n), if (e$n1 < 15 || e$n2 < 15) " Groups this small need one or two people more in each than the table says." else "")),
        tbl(data.frame(quantity = "Standardised difference (Cohen's d)", value = abs(p$m1 - p$m0) / p$sd), "Target effect"), code = code)
  })

register("design.ss_precision", "Design", "Sample size: estimating a prevalence", group = "Sample size and power", data = FALSE,
  desc = "People needed to estimate a proportion to a chosen precision, with finite population and cluster sampling corrections.",
  validated = "The usual formula with the finite population correction (Cochran), applied after the design effect so that the sample never exceeds the population. Checked against epiR::epi.sssimpleestb, and against OpenEpi Proportion for a simple random sample.",
  formula = "n = z^2 p(1-p) / d^2, then x design effect, then finite population correction",
  params = list(p_num("p", "Expected prevalence", min = 0.0001, max = 0.9999), p_num("d", "Margin of error (absolute, for example 0.05)", 0.05, min = 0.0001, max = 0.5),
                p_num("N", "Population size (blank if large)", required = FALSE), p_num("conf", "Confidence level", 0.95, min = 0.5, max = 0.999), ss_common[[4]], ss_common[[5]]),
  fn = function(p, df) {
    if (has(p$N) && (p$N < 1 || p$N != round(p$N))) fail("The population size must be a whole number of 1 or more. Leave it blank if the population is large.")
    code <- sprintf("need <- qnorm(1 - (1 - %s) / 2)^2 * %s * (1 - %s) / %s^2          # in a very large population\nN <- %s\nfinite <- function(n) if (is.finite(N)) n / (1 + (n - 1) / N) else n   # finite population correction\nn <- ceiling(round(finite(need), 6)); n_design <- ceiling(round(finite(need * %s), 6))", p$conf, p$p, p$p, p$d, if (has(p$N)) format(p$N, scientific = FALSE) else "Inf", p$deff)
    e <- run_code(code); t <- ss_table(list(`Simple random sample` = e$n, `With design effect` = e$n_design), p$attrition); over <- has(p$N) && p$attrition > 0 && any(t[[3]] > p$N)
    if (over) t[[3]] <- pmin(t[[3]], p$N)
    res(tbl(t, "Sample size"), code = code, review = list(if (over) finding("warn", "The population is too small for this loss", sprintf("Even if you approach all %s people, fewer than needed will take part. The precision will be lower than asked for.", fmt_n(p$N)))))
  })

register("design.ss_survival", "Design", "Sample size: survival comparison", group = "Sample size and power", pkgs = "powerSurvEpi", data = FALSE,
  desc = "People needed in a two-group study with a time-to-event outcome.",
  validated = "powerSurvEpi::ssizeCT.default (Freedman 1982). The events are those expected in a study of this size.",
  formula = "events = ((k HR + 1) / (HR - 1))^2 (z_a/2 + z_b)^2 / k, with k the size of the intervention group divided by that of the comparison group (Freedman); people = events / average chance of an event",
  params = list(p_num("hr", "Hazard ratio to detect", min = 0.01), p_num("pE", "Probability of the event during the study, intervention group", min = 0, max = 1),
                p_num("pC", "Probability of the event during the study, comparison group", min = 0, max = 1), ss_common[[1]], ss_common[[2]], ss_common[[3]], ss_common[[5]]),
  fn = function(p, df) {
    if (p$hr == 1) fail("A hazard ratio of 1 means no difference, so no study size can detect it."); if (p$pE <= 0 || p$pC <= 0) fail("Both probabilities of the event must be above 0.")
    code <- sprintf("ss <- ssizeCT.default(power = %s, k = %s, pE = %s, pC = %s, RR = %s, alpha = %s)   # intervention, comparison\nevents <- ss[[1]] * %s + ss[[2]] * %s                          # events expected in a study of this size", p$power, 1 / p$ratio, p$pE, p$pC, p$hr, p$alpha, p$pE, p$pC)
    e <- run_code(code); fits <- 1 - (1 - p$pC)^p$hr
    res(tbl(ss_table(list(Intervention = unname(e$ss[1]), Comparison = unname(e$ss[2]), Total = sum(e$ss)), p$attrition), "Sample size"),
        tbl(data.frame(quantity = "Events needed in total", value = ceiling(round(e$events, 6))), "Events", "The number of events expected among the people needed for analysis (Freedman's formula)."), code = code,
        review = list(if (p$ratio < 0.5 || p$ratio > 2) finding("warn", "Very unequal groups", "The formula is approximate when one group is more than twice as large as the other. With a strong effect the true power can be 10 points below or above the one you asked for."),
          if (abs(p$pE - fits) > 0.2 * fits) finding("warn", "The risks and the hazard ratio do not agree", sprintf("With a risk of %s in the comparison group and a hazard ratio of %s, the risk in the intervention group would be about %s, not %s. Check the numbers.", fmt_n(p$pC), fmt_n(p$hr), fmt_n(fits), fmt_n(p$pE)))))
  })

register("design.power", "Design", "Power and minimum detectable effect", group = "Sample size and power", pkgs = "pwr", data = FALSE,
  desc = "For a fixed sample size: the power to detect a given effect, the smallest effect detectable, and a power curve.",
  validated = "pwr (Champely; Cohen 1988) and stats::power.prop.test.",
  params = list(p_choice("test", "Comparison", c("two proportions", "two means", "correlation")), p_num("n", "Sample size per group (total for correlation)", min = 3),
                p_num("a", "Proportion in group 1, or mean difference, or correlation"), p_num("b", "Proportion in group 2, or standard deviation (blank for correlation)", required = FALSE),
                p_num("alpha", "Two-sided significance level", 0.05, min = 0.0001, max = 0.5), p_num("deff", "Design effect", 1, min = 1, help = deff_txt)),
  fn = function(p, df) {
    kind <- p$test; least <- if (kind == "correlation") 4 else 2
    if (kind != "correlation" && !has(p$b)) fail(if (kind == "two means") "Give the standard deviation in the second box." else "Give the proportion in group 2 in the second box.")
    if (kind == "two proportions" && any(c(p$a, p$b) < 0 | c(p$a, p$b) > 1)) fail("Write proportions between 0 and 1, for example 0.4 for 40%."); if (kind == "two means" && p$b <= 0) fail("The standard deviation must be above 0."); if (kind == "correlation" && abs(p$a) >= 1) fail("A correlation lies between -1 and 1.")
    if (p$n / p$deff < least) fail("After the design effect fewer than ", least, " people are left", if (kind != "correlation") " per group", ", which is too few to work out the power.")
    es <- switch(p$test, "two proportions" = sprintf("ES.h(%s, %s)", p$a, p$b), "two means" = sprintf("%s / %s", p$a, p$b), "correlation" = as.character(p$a))
    fn <- switch(p$test, "two proportions" = "pwr.2p.test(h = %s, n = n_eff, sig.level = %s%s)", "two means" = "pwr.t.test(d = %s, n = n_eff, sig.level = %s%s)", "correlation" = "pwr.r.test(r = %s, n = n_eff, sig.level = %s%s)")
    code <- sprintf("n_eff <- %s / %s\nes <- %s\npw <- %s\nmde <- %s\nsizes <- seq(0.2, 3, by = 0.1) * n_eff; sizes <- sizes[sizes >= %s]\ncurve <- sapply(sizes, function(n_eff) %s$power)", p$n, p$deff, es, sprintf(fn, "es", p$alpha, ""), sprintf(fn, "NULL", p$alpha, ", power = 0.8"), least, sprintf(fn, "es", p$alpha, ""))
    e <- run_code(code)
    mde <- e$mde[[switch(kind, "two proportions" = "h", "two means" = "d", "r")]]; lab <- switch(p$test, "two proportions" = "Cohen's h", "two means" = "standardised difference d", "correlation" = "correlation r")
    cv <- data.frame(n = e$sizes * p$deff, power = e$curve)
    res(tbl(data.frame(quantity = c("Power for the stated effect", sprintf("Smallest effect detectable with 80%% power (%s)", lab), if (kind == "correlation") "Effective sample size after the design effect" else "Effective sample size per group after the design effect"), value = c(e$pw$power, mde, e$n_eff)), "Power"),
        plt(ggplot2::ggplot(cv, ggplot2::aes(n, power)) + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::geom_hline(yintercept = .8, linetype = 2) + ggplot2::geom_vline(xintercept = p$n, colour = PAL[2]) +
              ggplot2::ylim(0, 1) + ggplot2::labs(x = if (kind == "correlation") "Sample size" else "Sample size per group", y = "Power") + theme_epi(), "Power curve"), code = code)
  })

register("design.power_sim", "Design", "Simulation-based power (regression)", group = "Sample size and power", data = FALSE, stochastic = TRUE,
  desc = "Simulates studies under your assumptions and counts how often a logistic regression detects the exposure effect, with a confounder and optional clustering.",
  validated = "Each simulated study is analysed with stats::glm; with no confounder or clustering the result agrees with the closed-form calculation.",
  params = list(p_num("n", "Sample size", min = 20), p_num("pexp", "Exposure prevalence", 0.3, min = 0.01, max = 0.99), p_num("p0", "Outcome risk in the unexposed (in an average cluster)", 0.1, min = 0.001, max = 0.999),
                p_num("or", "True odds ratio for exposure", 2, min = 0.01, help = "With clusters or a confounder this is the odds ratio among people who are alike in both."), p_num("conf_or", "Confounder: odds ratio with exposure and with outcome", 1, min = 0.05),
                p_num("clusters", "Number of clusters (0 for none)", 0, min = 0), p_num("icc", "Intracluster correlation (latent scale)", 0.05, min = 0, max = 0.9),
                p_num("sims", "Simulated studies", 500, min = 100, max = 5000), p_num("alpha", "Significance level", 0.05, min = 0.0001, max = 0.5)),
  fn = function(p, df) {
    cl <- p$clusters > 0
    code <- sprintf("one <- function() {\n  z <- rbinom(%1$d, 1, 0.5)\n  x <- rbinom(%1$d, 1, plogis(qlogis(%2$s) + log(%5$s) * (z - 0.5)))\n  u <- %6$s\n  y <- rbinom(%1$d, 1, plogis(qlogis(%3$s) + log(%4$s) * x + log(%5$s) * (z - 0.5) + u))\n  %7$s\n}\nres <- replicate(%8$d, one())\npower <- mean(res[2, ] < %9$s)\nmean_or <- exp(mean(res[1, ]))",
      as.integer(p$n), p$pexp, p$p0, p$or, p$conf_or,
      if (cl) sprintf("{ g <- sample(rep_len(seq_len(%d), %d)); rnorm(%d, 0, sqrt(%s * (pi^2 / 3) / (1 - %s)))[g] }", as.integer(p$clusters), as.integer(p$n), as.integer(p$clusters), p$icc, p$icc) else "0",
      if (cl) "f <- glm(y ~ x + z, family = binomial); V <- sandwich::vcovCL(f, cluster = g); c(coef(f)[2], 2 * pnorm(-abs(coef(f)[2] / sqrt(V[2, 2]))))" else "s <- summary(glm(y ~ x + z, family = binomial))$coefficients; c(s[2, 1], s[2, 4])",
      as.integer(p$sims), p$alpha)
    e <- run_code(code); se <- sqrt(e$power * (1 - e$power) / p$sims)
    res(tbl(data.frame(quantity = c("Estimated power", "Monte Carlo 95% interval, lower", "Monte Carlo 95% interval, upper", "Average estimated odds ratio"), value = c(e$power, e$power - 1.96 * se, e$power + 1.96 * se, e$mean_or)), sprintf("Power from %d simulated studies", as.integer(p$sims))),
        plt(ggplot2::ggplot(data.frame(or = exp(e$res[1, ])), ggplot2::aes(or)) + ggplot2::geom_histogram(bins = 40, fill = PAL[1], colour = "white") + ggplot2::geom_vline(xintercept = p$or, colour = PAL[2]) + ggplot2::scale_x_log10() + ggplot2::labs(x = "Estimated odds ratio (log scale)", y = "Simulated studies") + theme_epi(), "Sampling distribution of the estimate; the odds ratio you set is the red line"), code = code,
        review = list(if (cl && p$icc > 0) finding("info", "Risk and odds ratio refer to an average cluster", "The logistic regression averages over clusters. With a high intracluster correlation the overall risk lies closer to 50% than the one you typed, and the average estimate lies a little closer to 1 than the odds ratio you set. That is how odds ratios behave and not a fault of the study.")))
  })

register("design.cluster", "Design", "Design effect and cluster trials", group = "Sample size and power", data = FALSE,
  desc = "Design effect, effective sample size and clusters needed for a cluster randomised or cluster sampled study, including unequal cluster sizes and stepped wedge designs.",
  validated = "Standard formulas: Donner and Klar; Eldridge (2006) for unequal clusters; Woertman (2013) for stepped wedge. Checked against published worked examples.",
  formula = "DE = 1 + ((cv^2 + 1) m - 1) ICC;  stepped wedge DE = (1 + ICC(k t m + b m - 1)) / (1 + ICC(k t m / 2 + b m - 1)) x 3(1 - ICC) / (2 t (k - 1/k))",
  params = list(p_num("n_ind", "Sample size needed under individual randomisation (total)", min = 2), p_num("m", "Average cluster size", min = 1, help = "For a stepped wedge: people measured in one cluster in one measurement period."), p_num("icc", "Intracluster correlation", 0.05, min = 0, max = 1),
                p_num("cv", "Coefficient of variation of cluster size", 0, min = 0), p_num("steps", "Stepped wedge: number of steps (0 for a parallel design)", 0, min = 0, help = "2 or more. At each step the same number of clusters starts the intervention."),
                p_num("t", "Stepped wedge: measurement periods per step", 1, min = 1), p_num("b", "Stepped wedge: baseline measurement periods", 1, min = 0)),
  fn = function(p, df) {
    sw <- p$steps > 0; if (sw && (p$steps < 2 || p$steps != round(p$steps))) fail("A stepped wedge needs a whole number of 2 or more steps. Use 0 for a parallel design.")
    if (sw && (p$t != round(p$t) || p$b != round(p$b))) fail("The numbers of measurement periods must be whole.")
    code <- sprintf("de <- 1 + ((%s^2 + 1) * %s - 1) * %s\nn_total <- ceiling(round(%s * de, 6))\nclusters <- ceiling(n_total / %s)", p$cv, p$m, p$icc, p$n_ind, p$m)
    if (p$steps > 0) code <- paste0(code, sprintf("\nk <- %s; t <- %s; b <- %s; m <- %s; rho <- %s\nde_sw <- (1 + rho * (k * t * m + b * m - 1)) / (1 + rho * (k * t * m / 2 + b * m - 1)) * 3 * (1 - rho) / (2 * t * (k - 1 / k))\nclusters_sw <- k * max(1, ceiling(round(%s * de_sw / m / k, 6)))      # the same number of clusters starts at each step\nn_sw <- clusters_sw * m * (k * t + b)                        # every cluster is measured in every period", p$steps, p$t, p$b, p$m, p$icc, p$n_ind))
    e <- run_code(code)
    t <- data.frame(quantity = c("Design effect (parallel cluster design)", "Total sample size", "Clusters needed in total"), value = c(e$de, e$n_total, e$clusters))
    if (p$steps > 0) t <- rbind(t, data.frame(quantity = c("Design effect (stepped wedge)", "Total measurements (stepped wedge)", "Clusters needed (stepped wedge)"), value = c(e$de_sw, e$n_sw, e$clusters_sw)))
    cl <- if (sw) e$clusters_sw else e$clusters
    res(tbl(t, "Cluster design", if (sw) sprintf("Each cluster is measured in all %s periods, with %s new people each time.%s", fmt_n(p$steps * p$t + p$b), fmt_n(p$m), if (p$cv > 0) " The stepped wedge figures assume clusters of equal size." else "")), code = code, review = if (cl < 20) list(finding("warn", "Few clusters", sprintf("%s clusters in total. With fewer than about 20 (10 per arm) inference is unreliable whatever the total sample size, unless the analysis uses a small-sample correction.", fmt_n(cl)))) else list())
  })

register("design.randomise", "Design", "Randomisation list", group = "Allocation and sampling", data = FALSE, stochastic = TRUE,
  desc = "Permuted block randomisation, optionally stratified. Keep the seed with the trial master file.",
  validated = "Permuted blocks drawn with base R sample(); balance is verified in the output.",
  params = list(p_num("n", "Participants per stratum", min = 2), p_text("arms", "Arms, comma separated", "Intervention, Control", required = TRUE),
                p_text("blocks", "Block sizes, comma separated (multiples of the number of arms)", "4, 6", required = TRUE), p_text("strata", "Strata, comma separated (optional)")),
  fn = function(p, df) {
    arms <- trimws(strsplit(p$arms, ",")[[1]]); st <- if (has(p$strata)) trimws(strsplit(p$strata, ",")[[1]]) else "all"
    if (length(arms) < 2 || !all(nzchar(arms)) || anyDuplicated(arms)) fail("Give at least two arms with different names, separated by commas."); if (!all(nzchar(st)) || anyDuplicated(st)) fail("Every stratum needs its own name. Separate them by commas."); whole(p$n, .what = "Participants")
    bs <- num(trimws(strsplit(p$blocks, ",")[[1]])); if (!length(bs) || anyNA(bs) || any(bs < 1 | bs %% length(arms) != 0)) fail("Block sizes must be whole numbers above 0, separated by commas, and each a multiple of the number of arms (", length(arms), ").")
    code <- sprintf("arms <- %s; sizes <- c(%s)\none <- function(stratum) { out <- character(); block <- integer()\n  while (length(out) < %d) { b <- if (length(sizes) > 1) sample(sizes, 1) else sizes; out <- c(out, sample(rep(arms, b / length(arms)))); block <- c(block, rep(length(unique(block)) + 1, b)) }\n  data.frame(stratum = stratum, sequence = seq_along(out), block = block, arm = out)[seq_len(%d), ] }\nlist_ <- do.call(rbind, lapply(%s, one))", qv(arms), paste(bs, collapse = ", "), as.integer(p$n), as.integer(p$n), qv(st))
    e <- run_code(code); l <- e$list_
    res(tbl(as.data.frame.matrix(table(l$stratum, l$arm)) |> (\(x) cbind(stratum = rownames(x), x))(), "Allocation counts"), tbl(l, "Randomisation list"), code = code,
        review = list(finding("info", "Allocation concealment", "The list must be hidden from those who recruit. Small fixed blocks can be guessed; random block sizes help.")))
  })

register("design.sample", "Design", "Draw a sample from a sampling frame", group = "Allocation and sampling", pkgs = "sampling", stochastic = TRUE, transform = TRUE,
  desc = "Simple random, stratified, or probability-proportional-to-size sampling from the open dataset. Adds the selection probability and weight.",
  validated = "sampling (Tillé and Matei): srswor, strata, UPsystematic.",
  params = list(p_choice("method", "Method", c("simple random", "stratified (proportional)", "probability proportional to size")), p_num("n", "Sample size", min = 1),
                p_var("strata", "Strata (stratified only)", required = FALSE), p_var("size", "Size measure (PPS only)", kind = "numeric", required = FALSE)),
  fn = function(p, df) {
    kind <- sub(" .*", "", p$method); if (p$n < 1 || p$n != round(p$n) || p$n > nrow(df)) fail("The sample size must be a whole number and lie between 1 and ", nrow(df), ", the number of rows in the list.")
    if (kind == "stratified") { if (!has(p$strata)) fail("Choose the variable that holds the strata."); if (anyNA(df[[p$strata]])) fail(p$strata, " is missing in ", sum(is.na(df[[p$strata]])), " rows. Fill these in or remove them first, because they belong to no stratum.") }
    if (kind == "probability") { if (!has(p$size)) fail("Choose the variable that holds the size measure."); z <- df[[p$size]]; if (anyNA(z) || any(z < 0) || all(z == 0)) fail(p$size, " must be known and zero or more in every row."); if (sum(z > 0) < p$n) fail("Only ", sum(z > 0), " rows have a size above 0.") }
    code <- switch(p$method,
      "simple random" = sprintf("pik <- rep(%s / nrow(df), nrow(df))\nsel <- srswor(%s, nrow(df)) == 1", p$n, p$n),
      "stratified (proportional)" = sprintf("df <- df[order(df$%1$s), ]\ngroup <- as.character(df$%1$s); Nh <- table(factor(group, unique(group)))      # people in each stratum, in the order of the list\nnh <- pmax(1, round(%2$s * Nh / nrow(df)))\ns <- strata(df, %3$s, size = as.vector(nh), method = \"srswor\")\nsel <- seq_len(nrow(df)) %%in%% s$ID_unit\npik <- rep(NA, nrow(df)); pik[s$ID_unit] <- s$Prob", bt(p$strata), p$n, q(p$strata)),
      "probability proportional to size" = sprintf("pik <- inclusionprobabilities(df$%s, %s)\nsel <- UPsystematic(pik) == 1", bt(p$size), p$n))
    code <- paste0(code, "\ndf$.selection_probability <- pik\ndf$.sampling_weight <- 1 / pik\ndf <- df[sel, , drop = FALSE]")
    r <- xform(code, df, paste("Draw", p$method, "sample"), c(".selection_probability", ".sampling_weight")); got <- nrow(r$df)
    if (got != p$n) r$review <- list(finding("info", "The sample differs a little from the size asked for", sprintf("You asked for %d and %d were drawn, because sizes are rounded within strata and every stratum gets at least one.", as.integer(p$n), got))); r
  })

register("design.plan", "Design", "Analysis plan builder", group = "Planning", data = FALSE,
  desc = "Turns your research question into a structured plan: what you are estimating, the measures your design allows, the methods to use, the biases to consider and the sensitivity analyses. Fixed rules write it, and every choice stays yours.",
  params = list(p_text("question", "Research question", required = TRUE, long = TRUE), p_text("population", "Target population", required = TRUE), p_text("exposure", "Exposure, intervention, test or predictors", required = TRUE), p_text("outcome", "Outcome or condition", required = TRUE),
                p_choice("aim", "Aim", c("causal (effect of exposure)", "descriptive (how much, in whom)", "predictive (who will have the outcome)")),
                p_choice("design", "Study design", c("cross-sectional", "cohort", "case-control", "randomised trial", "cluster randomised trial", "ecological", "diagnostic accuracy", "interrupted time series", "surveillance", "comparison of areas before and after a policy", "systematic review")),
                p_choice("otype", "Outcome type", c("binary", "continuous", "count or rate", "time to event", "ordinal")),
                p_bool("clustered", "Clustered or repeated measurements", FALSE), p_bool("survey", "Complex survey sample", FALSE), p_bool("missing", "Missing data expected", TRUE),
                p_bool("varying", "Exposure changes during follow-up", FALSE), p_bool("competing", "Other events can prevent the outcome", FALSE), p_bool("rare", "Few outcome events expected", FALSE)),
  fn = function(p, df) {
    # Typed as a line of its own, read inside a sentence: "Smoking" becomes "smoking", while "BMI" stays as it is.
    for (k in c("population", "exposure", "outcome")) if (grepl("^[A-Z][a-z]+( |$)", p[[k]])) substr(p[[k]], 1, 1) <- tolower(substr(p[[k]], 1, 1))
    A <- sub(" .*", "", p$aim); D <- p$design; O <- if (D == "case-control") "binary" else p$otype;   # cases and controls: a yes or no outcome, whatever was measured
     rows <- list(); nxt <- list(); n <- 0
    trial <- D %in% c("randomised trial", "cluster randomised trial"); clus <- p$clustered || D == "cluster randomised trial"
    observ <- D %in% c("cross-sectional", "cohort", "case-control"); individual <- observ || trial
    # Each step names its methods, and the same list becomes the buttons under the plan.
    add <- function(step, rec, ...) { m <- c(...); m <- m[names(m) %in% names(.E$methods)]; n <<- n + 1
      for (id in names(m)) if (!id %in% vapply(nxt, `[[`, "", "id")) nxt[[length(nxt) + 1]] <<- list(id = id, title = .E$methods[[id]]$title, why = m[[id]])
      rows[[n]] <<- data.frame(step = paste0(n, ". ", step), recommendation = rec, methods = paste(vapply(names(m), function(i) .E$methods[[i]]$title, ""), collapse = "; "), check.names = FALSE) }

    add("What you are estimating", if (D == "diagnostic accuracy") sprintf("How well %s tells apart people in %s with and without %s.", p$exposure, p$population, p$outcome)
      else if (D == "systematic review") sprintf("The pooled result across studies of %s and %s in %s, and how much the studies differ.", p$exposure, p$outcome, p$population)
      else switch(A, causal = sprintf("The average effect of %s on %s in %s: the outcome had everyone been exposed, compared with the outcome had no one been.", p$exposure, p$outcome, p$population),
        descriptive = sprintf("How often %s occurs, or its level, in %s, overall and in each group. Adjusting for confounders is not the aim here. Standardise when you compare populations of different ages.", p$outcome, p$population),
        sprintf("The risk of %s for one person in %s, given %s. The coefficients are not causes.", p$outcome, p$population, p$exposure)))

    if (A == "causal" && !D %in% c("diagnostic accuracy", "systematic review")) add("Causal diagram", if (trial) "Randomisation handles confounding at the start. Draw the diagram anyway if you will study mediators or people who leave the trial." else "Draw what causes what before you look at results, and take the variables to adjust for from the drawing. Leave out mediators and colliders.",
      causal.dag = "Work out what to adjust for")

    ss <- switch(D, "case-control" = c(design.ss_cc = "How many cases and controls you need"), "diagnostic accuracy" = c(design.ss_diag = "How many people to test"), "cluster randomised trial" = c(design.cluster = "Clusters and people per cluster"),
      "ecological" = , "surveillance" = , "interrupted time series" = , "comparison of areas before and after a policy" = , "systematic review" = character(),
      if (A == "descriptive" && O == "binary") c(design.ss_precision = "How many people for a precise prevalence")
      else switch(O, binary = c(design.ss_cohort = "How many people you need"), continuous = c(design.ss_means = "How many people you need"), "time to event" = c(design.ss_survival = "How many events and people you need"), c(design.power_sim = "Power by simulating your study")))
    if (length(ss)) add("Sample size", paste0("Justify the size for the main question, and allow for people you will lose.", if (clus && D != "cluster randomised trial") " Your observations are clustered, so multiply by the design effect." else ""),
      c(ss, if (clus && D != "cluster randomised trial") c(design.cluster = "Allow for clustering"), if (trial) c(design.randomise = "Make the allocation list")))

    if (individual) add("Describe the study population", if (trial) "Report the characteristics of each arm. Do not test them for differences: any difference is chance." else if (D == "case-control") "Report the characteristics of cases and controls." else "Report the characteristics by exposure group, with the numbers missing.",
      desc.table1 = "Table 1", if (O == "time to event") c(surv.timeline = "Turn dates into follow-up time"))

    add("Measure", switch(D, "cross-sectional" = "Prevalence and prevalence ratio. You cannot tell which came first, so a causal reading is weak.",
      "cohort" = switch(O, "time to event" = "Survival curves, hazard ratio and difference in risk at a stated time.", "count or rate" = "Rate, rate ratio and rate difference.", "continuous" = "Mean difference.", "ordinal" = "Odds ratio for a higher category.", "Risk, risk ratio and risk difference."),
      "case-control" = if (A == "descriptive") "This design does not suit a descriptive aim. The study fixes the numbers of cases and controls, so it cannot show how common the outcome is. Use a cross-sectional study, a cohort or surveillance data." else "Odds ratio only. The study fixes the numbers of cases and controls, so it cannot give risks.",
      "randomised trial" = "Intention to treat: compare people in the arm they were given. Report an absolute and a relative effect.", "cluster randomised trial" = "Intention to treat, with an analysis that allows for clusters. Report the intracluster correlation.",
      "ecological" = "Association between groups. It may not hold for the people in them (ecological fallacy).", "diagnostic accuracy" = "Sensitivity, specificity, predictive values, likelihood ratios and the ROC area.",
      "interrupted time series" = "Change in level and change in trend after the intervention.", "surveillance" = "Rates over time, and the threshold that raises an alarm.",
      "comparison of areas before and after a policy" = "Difference in the change over time between areas with and without the policy.", "systematic review" = "Pooled estimate with its prediction interval."),
      if (individual) switch(O, binary = if (A == "descriptive" && D != "case-control") c(desc.proportion = "Prevalence or risk with its interval") else c(desc.2by2 = "The crude association first"), "count or rate" = c(desc.rates = "Rates and their ratio"), "time to event" = c(surv.km = "Survival curves"), c(desc.explore = "Look at the outcome first")),
      if (A == "descriptive" && individual && D != "case-control") c(desc.direct = "Compare populations of different ages"), if (D == "ecological") c(spatial.map = "Map the rates"))

    model <- if (D == "diagnostic accuracy") list("Compare the test with the reference standard in the same people.", c(clin.tests = "Accuracy of a yes or no test", clin.roc = "Accuracy of a score, and its cut-off", clin.agreement = "Do two readers agree?"))
      else if (D == "interrupted time series") list("Segmented regression that allows for correlation between neighbouring periods.", c(causal.its = "Change in level and trend"))
      else if (D == "surveillance") list("Compare each period with what is expected for the season.", c(surveil.channel = "Endemic channel", surveil.detect = "Flag unusual counts", ts.forecast = "Forecast the coming periods"))
      else if (D == "ecological") list("Regression of area rates that allows for neighbouring areas being alike.", c(spatial.moran = "Are neighbours alike?", spatial.reg = "Regression for areas", spatial.bym = "Smoothed risk for small areas"))
      else if (D == "comparison of areas before and after a policy") list("Difference in differences. Its key assumption is that both groups would have moved in parallel without the policy.", c(causal.did = "One start date", causal.did_staggered = "Areas that started at different times", causal.synth = "One treated area"))
      else if (D == "systematic review") list("Random effects meta-analysis. Look into why studies differ before you rely on the average.", c(meta.analysis = "Pool the studies", meta.network = "Compare several treatments at once", meta.dta = "Pool studies of a test"))
      else if (D == "case-control" && A == "descriptive") list("Describe the exposure among cases and among controls, side by side. Nothing about the size of the problem in the population follows from it.", c(desc.crosstab = "Compare cases and controls"))
      else if (A == "predictive") list("Name the predictors in advance. Check discrimination and calibration, and correct both for optimism.", if (O == "binary") c(pred.model = "Fit it and validate internally", pred.external = "Test it in other people", pred.forest = "A flexible alternative") else if (O == "time to event") c(surv.cox = "Fit the model", reg.penalized = "Shrink a long list of predictors") else c(reg.glm = "Fit the model", reg.penalized = "Shrink a long list of predictors"))
      else if (A == "descriptive") list("Estimates by group with intervals. A regression model is needed only if you want to smooth or standardise.", if (O == "ordinal" || O == "binary") c(desc.crosstab = "Compare groups") else NULL)
      else switch(O, "binary" = if (D == "case-control") list("Logistic regression, which gives odds ratios.", c(reg.glm = "Choose the logistic model")) else list("Modified Poisson regression, which gives risk ratios. Logistic regression gives odds ratios, which exaggerate the risk ratio when the outcome is common.", c(reg.glm = "Choose the modified Poisson model")),
        "continuous" = list("Linear regression. Look at the residuals.", c(reg.glm = "Choose the linear model", reg.robust = "If outliers pull on the fit")), "count or rate" = list("Poisson regression with person-time as the offset. Use negative binomial if the counts vary more than Poisson allows.", c(reg.glm = "Choose a rate model", reg.zeroinfl = "If zeros are very common")),
        "time to event" = list("Cox regression. Check that the hazard ratio stays constant over time, and report a difference in survival time as well.", c(surv.cox = "Hazard ratios", surv.rmst = "Difference in average survival time")), "ordinal" = list("Ordinal logistic regression. Check proportional odds.", c(reg.ordinal = "Odds of a higher category")))
    extra <- c(if (clus && individual) c(reg.mixed = "Allow for clusters or repeated measures", reg.gee = "Average effect across the population"), if (p$survey) c(reg.survey = "Use the weights, strata and clusters"), if (p$competing && O == "time to event") c(surv.competing = "Other events prevent the outcome"), if (p$rare && O == "binary" && individual) c(reg.firth = "Steadier estimates with few events"))
    note <- c(model[[1]], if (clus && individual) "Your observations are clustered, so use a mixed model, GEE or cluster-robust standard errors.", if (p$survey) "Your sample is complex, so the estimates need its weights, strata and clusters.",
      if (p$competing && O == "time to event") "Other events can prevent the outcome. Report cumulative incidence, because Kaplan-Meier would overstate the risk.", if (p$rare && O == "binary" && individual) "Few events: keep the number of variables small, and use Firth's method if the estimates look extreme.")
    add("Main analysis", paste(note, collapse = " "), c(model[[2]], extra))

    if (A == "causal" && observ) add("Control of confounding", if (p$varying) "The exposure changes during follow-up, so ordinary adjustment can add bias. Weight each visit, or emulate the trial you would have run." else "Compare at least two approaches, for example regression and weighting. Check that the groups are balanced, and that every kind of person could have been exposed or not.",
      if (p$varying) c(causal.msm = "Weight each visit", causal.tte = "Emulate the trial you would have run") else c(causal.gcomp = "Standardise over the population", causal.ipw = "Weight the groups to be alike", causal.match = "Match exposed to unexposed"))

    bias <- switch(D, "case-control" = "Choice of controls. Cases may remember exposures better than controls.", "cohort" = "Loss to follow-up. Immortal time, if exposure is defined after follow-up starts. Confounding by indication, if the exposure is a treatment.",
      "cross-sectional" = "Reverse causation. Long-lasting cases are over-represented. People who did not respond may differ.", "randomised trial" = , "cluster randomised trial" = "People who do not take the treatment or leave the trial. Outcome assessors who know the arm.",
      "diagnostic accuracy" = "Testing mostly clear-cut cases (spectrum bias). Giving the reference test only to some people (verification bias).", "systematic review" = "Studies with weak results that were never published. Bias within the studies themselves.",
      "interrupted time series" = "Something else that changed at the same time. A change in how cases are counted.", "surveillance" = "Changes in testing, reporting or case definition that look like changes in disease.", "comparison of areas before and after a policy" = "Trends that already differed. Other policies that started at the same time.", "Confounding between areas. Migration.")
    add("Biases to consider", paste(bias, "Error in measuring the exposure or the outcome."), if (observ && A == "causal") c(causal.evalue = "How strong would hidden confounding have to be?", bias.misclass = "Effect of measurement error", bias.selection = "Effect of who took part"))
    if (p$missing && D != "systematic review") add("Missing data", "Show how much is missing and in what pattern. If more than a few per cent of rows are incomplete, use multiple imputation with the outcome in the model, and show the complete case result beside it.", data.missing = "How much, and in what pattern", if (individual) c(data.impute = "Multiple imputation", bias.mnar = "If data are not missing at random"))
    if (D != "systematic review") add("Sensitivity analyses", paste(c("Other definitions of the exposure and outcome.", if (A != "descriptive") "Curves for numeric variables in place of straight lines.", "The result without the most influential observations."), collapse = " "), if (individual && A != "descriptive") c(bias.speccurve = "Every reasonable version at once", reg.spline = "Curves for numeric variables"))
    add("Reporting", sprintf("Follow %s. Share the reproducibility package with the paper.", switch(D, "randomised trial" = "CONSORT", "cluster randomised trial" = "CONSORT and its extension for cluster trials", "diagnostic accuracy" = "STARD", "systematic review" = "PRISMA", if (A == "predictive") "TRIPOD" else "STROBE")))
    r <- res(txt(p$question, "Research question"), tbl(do.call(rbind, rows), "Draft analysis plan", "A first draft written by fixed rules. Go through it with your supervisor, and register it before you analyse the data."), code = "# The plan is written by rules, not from data.")
    r$nxt <- nxt; r
  })
