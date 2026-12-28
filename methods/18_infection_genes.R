# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Vaccines and population immunity, counting cases that sources miss, and family and gene studies.

register("surveil.vaccine", "Surveillance", "Vaccine effectiveness", group = "Transmission", data = FALSE,
  desc = "Effectiveness from a cohort or trial, from person-time, from a case-control or test-negative study, or from the share of cases who were vaccinated (screening method).",
  validated = "Effectiveness = 1 - ratio (Gordis, ch. 10). Exact and large-sample limits checked against desc.2by2calc and stats::poisson.test; screening method checked against Farrington (1993).",
  assumptions = "Vaccinated and unvaccinated people had the same chance of exposure. In a test-negative study, the vaccine does not affect the other illnesses.",
  params = list(p_choice("kind", "Data", c("people followed (cohort, trial, outbreak)", "cases and person-time", "case-control or test-negative", "share of cases vaccinated (screening method)")),
                p_num("a1", "Vaccinated cases", min = 0), p_num("a0", "Unvaccinated cases", min = 0),
                only_if(p_num("n1", "All vaccinated people", min = 1), "kind", "people followed (cohort, trial, outbreak)"), only_if(p_num("n0", "All unvaccinated people", min = 1), "kind", "people followed (cohort, trial, outbreak)"),
                only_if(p_num("t1", "Person-time, vaccinated", min = 0), "kind", "cases and person-time"), only_if(p_num("t0", "Person-time, unvaccinated", min = 0), "kind", "cases and person-time"),
                only_if(p_num("b1", "Vaccinated controls (or test-negative)", min = 0), "kind", "case-control or test-negative"), only_if(p_num("b0", "Unvaccinated controls (or test-negative)", min = 0), "kind", "case-control or test-negative"),
                only_if(p_num("cover", "Vaccine coverage in the population (%)", min = 0.01, max = 99.99, help = "In the population the cases came from."), "kind", "share of cases vaccinated (screening method)")),
  fn = function(p, df) {
    whole(p$a1, p$a0, p$n1, p$n0, p$b1, p$b0); if (p$a0 == 0) fail("With no unvaccinated cases, effectiveness cannot be estimated."); k <- p$kind; coh <- startsWith(k, "people"); pt <- startsWith(k, "cases and"); cc <- startsWith(k, "case-control")
    if (coh && (p$a1 > p$n1 || p$a0 > p$n0)) fail("There cannot be more cases than people."); if (pt && min(p$t1, p$t0) <= 0) fail("Person-time must be more than zero."); if (cc && min(p$b1, p$b0) == 0) fail("Both groups of controls must have people in them.")
    code <- paste0(sprintf("a1 <- %s; a0 <- %s     # vaccinated and unvaccinated cases\n", p$a1, p$a0),
      if (coh) fill("n1 <- {{n1}}; n0 <- {{n0}}\nratio <- (a1 / n1) / (a0 / n0); se <- sqrt(1 / a1 - 1 / n1 + 1 / a0 - 1 / n0)\nlimits <- if (a1 > 0) ratio * exp(c(-1, 1) * 1.96 * se) else c(0, uniroot(function(r) (1 - min(1, r * a0 / n0))^n1 - 0.025, c(0, n0 / a0))$root)\nspared <- a0 / n0 - a1 / n1                       # risk difference", n1 = p$n1, n0 = p$n0)
      else if (pt) fill("t1 <- {{t1}}; t0 <- {{t0}}\nexact <- poisson.test(c(a1, a0), c(t1, t0)); ratio <- unname(exact$estimate); limits <- exact$conf.int", t1 = p$t1, t0 = p$t0)
      else if (cc) fill("b1 <- {{b1}}; b0 <- {{b0}}\nratio <- a1 * b0 / (a0 * b1)\nlimits <- if (a1 > 0) ratio * exp(c(-1, 1) * 1.96 * sqrt(1 / a1 + 1 / a0 + 1 / b1 + 1 / b0)) else as.numeric(fisher.test(matrix(c(a1, a0, b1, b0), 2))$conf.int)", b1 = p$b1, b0 = p$b0)
      else fill("coverage <- {{c}} / 100\nshare <- binom.test(a1, a1 + a0)                   # share of cases who were vaccinated, with exact limits\nratio <- (a1 / a0) * (1 - coverage) / coverage\nlimits <- as.numeric(share$conf.int / (1 - share$conf.int)) * (1 - coverage) / coverage\ncurve <- data.frame(coverage = seq(0.05, 0.98, 0.01)); curve$ve <- 1 - (a1 / a0) * (1 - curve$coverage) / curve$coverage", c = p$cover), "\nve <- 1 - c(ratio, rev(limits))")
    e <- run_code(code); scr <- startsWith(k, "share"); mn <- if (coh) "Risk ratio" else if (pt) "Rate ratio" else if (cc) "Odds ratio" else "Odds of vaccination, cases against population"
    g <- if (coh) data.frame(group = c("vaccinated", "unvaccinated"), cases = c(p$a1, p$a0), people = c(p$n1, p$n0), `risk (%)` = 100 * c(p$a1 / p$n1, p$a0 / p$n0), check.names = FALSE) else if (scr) data.frame(measure = c("Cases who were vaccinated (%)", "Population vaccinated (%)"), value = c(100 * p$a1 / (p$a1 + p$a0), p$cover))
    res(tbl(data.frame(measure = c(mn, "Vaccine effectiveness (%)"), estimate = c(e$ratio, 100 * e$ve[1]), lower = c(e$limits[1], 100 * e$ve[2]), upper = c(e$limits[2], 100 * e$ve[3])), "Effectiveness"), if (!is.null(g)) tbl(g, if (scr) "Shares vaccinated" else "Groups"), if (coh && e$spared > 0) tbl(data.frame(measure = "People to vaccinate for one fewer case", value = 1 / e$spared), "In the setting of the study"),
      if (scr) plt(ggplot2::ggplot(e$curve[e$curve$ve > -1, ], ggplot2::aes(100 * .data$coverage, 100 * .data$ve)) + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::annotate("point", x = p$cover, y = 100 * e$ve[1], colour = PAL[2], size = 3.2) + ggplot2::labs(x = "Coverage in the population (%)", y = "Vaccine effectiveness (%)") + theme_epi(), "How much it depends on coverage"), code = code,
      review = list(if (p$a1 > p$a0) finding("info", "Most cases were vaccinated, and that proves nothing", "When nearly everyone is vaccinated, most cases will be too, even with a good vaccine. Compare risks, not counts of cases."), if (scr) finding("warn", "Everything rests on the coverage figure", "It must describe the same ages, places and dates as the cases. A few points of error at high coverage change the result a great deal."), if (cc) finding("info", "The odds ratio stands in for the risk or rate ratio", "That works when controls were sampled while cases arose, or when the disease is rare."), finding("info", "This is the direct effect", "It compares people within one population. Where many are vaccinated, unvaccinated people are protected as well, and this number does not show that benefit."), if (p$a1 + p$a0 < 20) finding("warn", "Few cases", "The interval is wide. Take the limits as seriously as the estimate.")),
      interpretation = sprintf("Vaccine effectiveness is %.0f%% (95%% CI %.0f%% to %.0f%%).", 100 * e$ve[1], 100 * e$ve[2], 100 * e$ve[3]))
  })

register("surveil.herd", "Surveillance", "Herd immunity threshold and vaccination coverage", group = "Transmission", data = FALSE,
  desc = "From the basic reproduction number, or from what lets you work it out, finds the share of people who must be immune to stop spread, and the coverage a vaccine needs.",
  validated = "Threshold 1 - 1/R0 and critical coverage (Gordis, ch. 2, Modern Epidemiology, ch. 27). Final size checked against a simulated SIR epidemic.",
  assumptions = "People mix at random and are equally susceptible and infectious. Immunity lasts.",
  params = list(p_choice("kind", "Work from", c("the basic reproduction number", "share infected in a finished outbreak", "average age at infection", "early growth of an epidemic")),
                only_if(p_num("R0", "Basic reproduction number", min = 1.0001), "kind", "the basic reproduction number"), only_if(p_num("ar", "Share of all people infected by the end (%)", min = 0.01, max = 99.99), "kind", "share infected in a finished outbreak"), only_if(p_num("imm", "Share immune at the start (%)", 0, min = 0, max = 99), "kind", "share infected in a finished outbreak"),
                only_if(p_num("A", "Average age at infection (years)", min = 0.01), "kind", "average age at infection"), only_if(p_num("L", "Life expectancy (years)", min = 1), "kind", "average age at infection"),
                only_if(p_num("double", "Days for cases to double", min = 0.1), "kind", "early growth of an epidemic"), only_if(p_num("lat", "Days from infection to being infectious", min = 0), "kind", "early growth of an epidemic"), only_if(p_num("inf", "Days infectious", min = 0.1), "kind", "early growth of an epidemic"),
                p_num("ve", "Vaccine effectiveness (%)", 90, min = 1, max = 100, help = "Against infection and passing it on."), p_num("cov", "Coverage now or planned (%) (optional)", min = 0, max = 100, required = FALSE)),
  fn = function(p, df) {
    if (startsWith(p$kind, "share") && p$ar >= 100 - p$imm) fail("More people were infected than were susceptible at the start.")
    code <- paste0(switch(p$kind, "the basic reproduction number" = sprintf("R0 <- %s", p$R0), "share infected in a finished outbreak" = sprintf("z <- %s / 100; s0 <- 1 - %s / 100         # share infected; share susceptible at the start\nR0 <- log(s0 / (s0 - z)) / z", p$ar, p$imm),
      "average age at infection" = sprintf("A <- %s; L <- %s\nR0 <- 1 + L / A                              # deaths at a constant rate; L / A if everyone lives to age L", p$A, p$L), sprintf("r <- log(2) / %s                              # growth rate per day\nR0 <- (1 + r * %s) * (1 + r * %s)", p$double, p$lat, p$inf)),
      "\n", fill("threshold <- 1 - 1 / R0; ve <- {{ve}} / 100\ncoverage <- threshold / ve                    # above 1 means that this vaccine alone cannot stop spread\ncurve <- data.frame(R = seq(1, max(10, 1.3 * R0), length.out = 200)); curve$h <- 1 - 1 / curve$R", ve = p$ve), if (has(p$cov)) sprintf("\nRv <- R0 * (1 - ve * %s / 100)                 # reproduction number at that coverage", p$cov))
    e <- run_code(code); if (e$R0 <= 1) fail("The reproduction number works out at 1 or less, so the infection does not spread by itself."); vs <- sort(unique(c(p$ve, 50, 70, 80, 90, 95, 100)))
    res(tbl(data.frame(measure = c("Basic reproduction number", "Share who must be immune (%)", sprintf("Coverage needed with %s%% effectiveness (%%)", fmt_n(p$ve)), if (has(p$cov)) sprintf("Reproduction number at %s%% coverage", fmt_n(p$cov))), value = c(fmt_n(e$R0, 2), fmt_n(100 * e$threshold, 1), if (e$coverage > 1) "not possible" else fmt_n(100 * e$coverage, 1), if (has(p$cov)) fmt_n(e$Rv, 2))), "Threshold"), plt(ggplot2::ggplot(e$curve, ggplot2::aes(.data$R, 100 * .data$h)) + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::annotate("point", x = e$R0, y = 100 * e$threshold, colour = PAL[2], size = 3.2) + ggplot2::labs(x = "Basic reproduction number", y = "Must be immune (%)") + theme_epi(), "Threshold for herd immunity"), tbl(data.frame(`vaccine effectiveness (%)` = vs, `coverage needed (%)` = ifelse(100 * e$threshold / vs > 1, "not possible", fmt_n(1e4 * e$threshold / vs, 1)), check.names = FALSE), "Coverage for other vaccines"), code = code,
      review = list(finding("warn", "People do not mix at random", "Pockets with low coverage can have outbreaks even when the average is above the threshold. Look at coverage by place and group."), if (e$coverage > 1) finding("issue", "This vaccine alone cannot stop spread", "Even with everyone vaccinated the reproduction number stays above 1. Other measures are needed too."), if (has(p$cov) && e$Rv > 1) finding("warn", "Coverage is below what is needed", sprintf("Each case would still infect %.1f others on average.", e$Rv)), finding("info", "The threshold is for stopping growth", "In a running epidemic, infections continue for some time after the threshold is passed.")),
      interpretation = sprintf("With a basic reproduction number of %.1f, %.0f%% of people must be immune.%s", e$R0, 100 * e$threshold, if (e$coverage <= 1) sprintf(" A vaccine that is %s%% effective must reach %.0f%% of people.", fmt_n(p$ve), 100 * e$coverage) else " This vaccine cannot reach that by itself."))
  })

register("surveil.recapture", "Surveillance", "Capture-recapture: cases missed by every source", group = "Outbreak detection", data = FALSE,
  desc = "Estimates how many cases there really are when two or three incomplete lists overlap, and how complete each list is.",
  validated = "Chapman's estimator and the log-linear models of Fienberg (1972); two-source results checked by hand, three-source results against stats::glm (Modern Epidemiology, ch. 22 on surveillance).",
  assumptions = "The population did not change, cases were matched correctly between lists, and every case had some chance of being on each list. With two lists, being on one does not change the chance of being on the other.",
  params = list(p_choice("k", "Number of lists", c("two", "three")), only_if(p_num("n11", "On both lists", min = 0), "k", "two"), only_if(p_num("n10", "Only on the first", min = 0), "k", "two"), only_if(p_num("n01", "Only on the second", min = 0), "k", "two"),
                only_if(p_num("c111", "On all three", min = 0), "k", "three"), only_if(p_num("c110", "On lists 1 and 2 only", min = 0), "k", "three"), only_if(p_num("c101", "On lists 1 and 3 only", min = 0), "k", "three"), only_if(p_num("c011", "On lists 2 and 3 only", min = 0), "k", "three"), only_if(p_num("c100", "Only on list 1", min = 0), "k", "three"), only_if(p_num("c010", "Only on list 2", min = 0), "k", "three"), only_if(p_num("c001", "Only on list 3", min = 0), "k", "three")),
  fn = function(p, df) {
    if (p$k == "two") {
      whole(p$n11, p$n10, p$n01); if (p$n11 == 0) fail("The lists do not overlap, so the total cannot be estimated.")
      code <- fill(r"---(
both <- {{a}}; first <- {{a}} + {{b}}; second <- {{a}} + {{c}}; seen <- {{a}} + {{b}} + {{c}}
N <- (first + 1) * (second + 1) / (both + 1) - 1                 # Chapman, nearly unbiased
v <- (first + 1) * (second + 1) * (first - both) * (second - both) / ((both + 1)^2 * (both + 2))
simple <- first * second / both                                  # Lincoln-Petersen
missed <- N - seen
k <- if (missed > 0) exp(1.96 * sqrt(log(1 + v / missed^2))) else 1    # limits that never go below the cases already seen
limits <- seen + c(missed / k, missed * k)
)---", a = p$n11, b = p$n10, c = p$n01); e <- run_code(code)
      return(res(tbl(data.frame(measure = c("Cases on at least one list", "Estimated total", "Estimated cases on neither list"), estimate = c(e$seen, e$N, e$missed), lower = c(NA, e$limits[1], e$limits[1] - e$seen), upper = c(NA, e$limits[2], e$limits[2] - e$seen)), "Total", sprintf("Chapman's estimator. The simple ratio (Lincoln-Petersen) gives %.0f.", e$simple), digits = 0), tbl(data.frame(list = c("first", "second", "both together"), cases = c(e$first, e$second, e$seen), `completeness (%)` = 100 * c(e$first, e$second, e$seen) / e$N, check.names = FALSE), "How complete is each list?", digits = 1), code = code,
        review = list(finding("warn", "The two lists must be independent, and this cannot be checked", "If cases on one list are more likely to be on the other, for example by referral, the true total is higher than this. A third list lets you test it."), if (p$n11 < 7) finding("warn", "Small overlap", "The estimate rests on a handful of matched cases.")), interpretation = sprintf("There are about %.0f cases (95%% CI %.0f to %.0f), of which the lists found %.0f%%.", e$N, e$limits[1], e$limits[2], 100 * e$seen / e$N)))
    }
    v <- c(p$c111, p$c110, p$c101, p$c011, p$c100, p$c010, p$c001); whole(v); if (sum(v[1:4]) == 0) fail("The lists do not overlap, so the total cannot be estimated.")
    code <- fill(r"---(
d <- data.frame(l1 = c(1, 1, 1, 0, 1, 0, 0), l2 = c(1, 1, 0, 1, 0, 1, 0), l3 = c(1, 0, 1, 1, 0, 0, 1), n = {{v}})
models <- list(`lists independent` = n ~ l1 + l2 + l3, `1 and 2 related` = n ~ l1 * l2 + l3, `1 and 3 related` = n ~ l1 * l3 + l2, `2 and 3 related` = n ~ l2 * l3 + l1,
  `1 with 2 and 3` = n ~ l1 * l2 + l1 * l3, `2 with 1 and 3` = n ~ l1 * l2 + l2 * l3, `3 with 1 and 2` = n ~ l1 * l3 + l2 * l3, `every pair related` = n ~ (l1 + l2 + l3)^2)
fits <- lapply(models, glm, family = poisson, data = d); seen <- sum(d$n)
# The case on no list has 0 for every term, so its expected count is exp(intercept)
out <- do.call(rbind, lapply(names(fits), function(m) { f <- fits[[m]]; b <- summary(f)$coefficients[1, 1:2]; data.frame(model = m, AIC = AIC(f), G2 = deviance(f), df = df.residual(f), missed = exp(b[1]), lower = exp(b[1] - 1.96 * b[2]), upper = exp(b[1] + 1.96 * b[2]), usable = b[2] < 20) }))
out[!out$usable, c("missed", "lower", "upper")] <- NA          # an empty cell can leave a model without an estimate
best <- which(out$usable)[which.min(out$AIC[out$usable])]; fit <- fits[[best]]
w <- ifelse(out$usable, exp(-(out$AIC - out$AIC[best]) / 2), 0); averaged <- seen + sum(w / sum(w) * out$missed, na.rm = TRUE)
)---", v = lit(v)); e <- run_code(code); o <- e$out; b <- o[e$best, ]; N <- e$seen + b$missed; tot <- c(sum(v[c(1, 2, 3, 5)]), sum(v[c(1, 2, 4, 6)]), sum(v[c(1, 3, 4, 7)]), e$seen)
    lim <- function(x) ifelse(x > 100 * e$seen, NA, x)
    res(tbl(data.frame(measure = c("Cases on at least one list", paste0("Estimated total (", b$model, ")"), "Estimated total, average of the models by AIC"), estimate = c(e$seen, N, e$averaged), lower = c(NA, e$seen + b$lower, NA), upper = c(NA, e$seen + b$upper, NA)), "Total", digits = 0), tbl(data.frame(model = o$model, AIC = o$AIC, `lack of fit` = pmax(0, o$G2), df = o$df, total = lim(e$seen + o$missed), lower = lim(e$seen + o$lower), upper = lim(e$seen + o$upper), check.names = FALSE), "How the lists may depend on each other", "The lowest AIC fits best for its size. An empty cell means that the model gives no usable limit.", digits = 1), tbl(data.frame(list = c("list 1", "list 2", "list 3", "all together"), cases = tot, `completeness (%)` = 100 * tot / N, check.names = FALSE), "How complete is each list?", digits = 1), code = code,
      review = list(finding("warn", "The answer depends on the model", { near <- e$seen + o$missed[o$usable & o$AIC < b$AIC + 4]; if (length(near) > 1) sprintf("Models within 4 AIC points of the best give totals from %.0f to %.0f. Report that range.", min(near), max(near)) else "One model fits much better than the others here. The totals under the others are in the table: show them too." }), if (any(v == 0)) finding("warn", "Empty overlaps", "A combination of lists with no cases can make some models fail. Their totals are left out or very wide."), finding("info", "Some cases may have no chance of being found", "Mild cases that no source ever sees are not in this total.")),
      interpretation = sprintf("There are about %.0f cases (95%% CI %.0f to %.0f), of which the lists found %.0f%%.", N, e$seen + b$lower, e$seen + b$upper, 100 * e$seen / N))
  })

# ---------- genes ----------
register("gen.caseonly", "Genetic", "Gene and environment interaction (case-control and case-only)", group = "Genetic association", data = FALSE,
  desc = "From one 2 by 4 table: the effect of the gene, of the exposure, and of both, interaction on both scales, and the case-only estimate, which needs no controls.",
  validated = "Modern Epidemiology, ch. 28: factor V Leiden and oral contraceptives (odds ratios 3.7, 6.9 and 34.7; interaction contrast 25.1; case-only 1.1).",
  assumptions = "The case-only estimate also needs gene and exposure to be unrelated in the population and the disease to be rare.",
  params = list(p_num("a11", "Cases: gene and exposure", min = 0), p_num("a10", "Cases: gene only", min = 0), p_num("a01", "Cases: exposure only", min = 0), p_num("a00", "Cases: neither", min = 0),
                p_num("b11", "Controls: gene and exposure", min = 0, required = FALSE), p_num("b10", "Controls: gene only", min = 0, required = FALSE), p_num("b01", "Controls: exposure only", min = 0, required = FALSE), p_num("b00", "Controls: neither", min = 0, required = FALSE)),
  fn = function(p, df) {
    A <- c(p$a11, p$a10, p$a01, p$a00); B <- c(p$b11, p$b10, p$b01, p$b00); whole(A, B); ctl <- length(B) == 4; if (length(B) && !ctl) fail("Fill in all four control numbers, or none."); if (any(A == 0)) fail("Every combination needs at least one case."); if (ctl && p$b00 * p$b10 * p$b01 * p$b11 == 0) fail("Every combination needs at least one control. Leave the controls empty for a case-only analysis.")
    code <- paste0(sprintf("cases <- %s        # both, gene only, exposure only, neither", lit(A)), "\nci <- function(l, v) exp(l + c(0, -1.96, 1.96) * sqrt(v))\ncase_only <- ci(sum(log(cases) * c(1, -1, -1, 1)), sum(1 / cases))", if (ctl) sprintf(r"---(
controls <- %s
or <- t(sapply(1:3, function(i) ci(log(cases[i] * controls[4] / (cases[4] * controls[i])), 1 / cases[i] + 1 / cases[4] + 1 / controls[i] + 1 / controls[4])))
control_only <- ci(sum(log(controls) * c(1, -1, -1, 1)), sum(1 / controls))
multiplicative <- ci(log(or[1, 1] / (or[2, 1] * or[3, 1])), sum(1 / cases) + sum(1 / controls))
# Interaction contrast (RERI) with a delta-method interval
b <- log(or[, 1]); V <- diag(1 / cases[1:3] + 1 / controls[1:3]) + 1 / cases[4] + 1 / controls[4]
g <- c(1, -1, -1) * or[, 1]; reri <- 1 + sum(g); reri <- reri + c(0, -1.96, 1.96) * sqrt(drop(g %%*%% V %%*%% g))
)---", lit(B)) else ""); e <- run_code(code); f <- function(l, x) data.frame(measure = l, estimate = x[1], lower = x[2], upper = x[3])
    t2 <- rbind(if (ctl) f("Interaction on the multiplicative scale (case-control)", e$multiplicative), f("Interaction on the multiplicative scale (cases only)", e$case_only), if (ctl) f("Gene and exposure among controls", e$control_only))
    res(tbl(data.frame(group = c("both", "gene only", "exposure only", "neither"), cases = A, controls = if (ctl) B else NA)[, if (ctl) 1:3 else 1:2], "Table"), if (ctl) tbl(rbind(f("Gene and exposure", e$or[1, ]), f("Gene only", e$or[2, ]), f("Exposure only", e$or[3, ])), "Odds ratios against neither"), if (ctl) plt(forest_plot(data.frame(label = c("Gene and exposure", "Gene only", "Exposure only"), est = e$or[, 1], lower = e$or[, 2], upper = e$or[, 3]), xlab = "Odds ratio"), "Each combination against neither", h = 2.6), tbl(t2, "Interaction as a ratio", "1 means that the two effects multiply."), if (ctl) tbl(f("Excess relative risk due to interaction", e$reri), "Interaction as a sum", "0 means that the two effects add up."), code = code,
      review = list(finding(if (ctl && (e$control_only[2] > 1 || e$control_only[3] < 1)) "warn" else "info", "Gene and exposure must be unrelated for the case-only estimate", if (ctl) sprintf("Among controls the odds ratio between them is %.2f (%.2f to %.2f). Anything other than 1 carries straight into the case-only estimate.", e$control_only[1], e$control_only[2], e$control_only[3]) else "Without controls this cannot be checked. Genes that change behaviour, such as smoking or drinking, break it."), finding("info", "Case-only data show only the ratio", "They cannot give the effect of the gene or of the exposure, or say whether the joint effect is more than the sum."), if (min(A, B) < 5) finding("warn", "Small cells", "A cell with fewer than 5 people makes these intervals rough.")),
      interpretation = if (ctl) sprintf("People with both have %.1f times the odds of disease of people with neither. The two effects together are %.1f %s than their sum, in units of the baseline.", e$or[1, 1], abs(e$reri[1]), if (e$reri[1] >= 0) "more" else "less") else sprintf("Among cases, gene and exposure go together with an odds ratio of %.2f (95%% CI %.2f to %.2f).", e$case_only[1], e$case_only[2], e$case_only[3]))
  })

register("gen.tdt", "Genetic", "Transmission disequilibrium test (parents and affected child)", group = "Genetic association", data = FALSE,
  desc = "Among parents with two different alleles, does the suspected allele go to the sick child more often than half the time? Population structure cannot distort this comparison.",
  validated = "Modern Epidemiology, ch. 28 (family-based designs); Spielman, McGinnis and Ewens (1993). Exact p from stats::binom.test.",
  assumptions = "Children were chosen because they are ill. Both parents were genotyped without regard to the result.",
  params = list(p_table("rows", "Alleles or variants", "name, times passed on by heterozygous parents, times not passed on")),
  fn = function(p, df) {
    x <- typed(p$rows, c("passed", "not_passed"), "variant", what = "table of variants"); whole(x$d$passed, x$d$not_passed); if (any(x$d$passed + x$d$not_passed == 0)) fail("Every variant needs at least one heterozygous parent.")
    code <- paste0(x$code, "\nn <- d$passed + d$not_passed\nd$chisq <- (d$passed - d$not_passed)^2 / n; d$p <- pchisq(d$chisq, 1, lower.tail = FALSE)\nexact <- lapply(seq_along(n), function(i) binom.test(d$passed[i], n[i]))\nd$exact <- sapply(exact, function(t) t$p.value)\nd$or <- d$passed / d$not_passed\nlimits <- t(sapply(exact, function(t) t$conf.int / (1 - t$conf.int)))     # exact limits for the odds ratio\nd$adjusted <- p.adjust(d$exact, \"holm\")")
    e <- run_code(code); d <- e$d; lim <- function(v) ifelse(is.finite(v), v, NA)
    res(tbl(data.frame(variant = d$variant, passed = d$passed, `not passed` = d$not_passed, `passed on (%)` = 100 * d$passed / e$n, `odds ratio` = lim(d$or), lower = e$limits[, 1], upper = lim(e$limits[, 2]), `chi-square` = d$chisq, p = d$p, `exact p` = d$exact, `corrected exact p` = d$adjusted, check.names = FALSE)[if (nrow(d) > 1) 1:10 else 1:9], "Transmission to the sick child"), if (nrow(d) > 1) plt(forest_plot(data.frame(label = d$variant, est = lim(d$or), lower = e$limits[, 1], upper = lim(e$limits[, 2])), xlab = "Odds ratio for the allele"), "By variant", h = max(2.4, 1.2 + 0.35 * nrow(d))), code = code,
      review = list(finding("info", "Only heterozygous parents count", "A parent with two copies of the same allele always passes it on and says nothing. Use the number of such parents to judge the size of the study."), finding("info", "Linked, not necessarily causal", "The variant may only travel with the one that matters."), if (any(e$n < 25)) finding("warn", "Few informative parents", "Report the exact p value.")),
      interpretation = { i <- which.min(d$exact); sprintf("%s was passed on %d of %d times (%.0f%%, exact p %s).", d$variant[i], as.integer(d$passed[i]), as.integer(e$n[i]), 100 * d$passed[i] / e$n[i], sub("^([0-9])", "= \\1", fmt_p(d$exact[i]))) })
  })

register("gen.twins", "Genetic", "Twin study: concordance and heritability", group = "Genetic association", data = FALSE,
  desc = "Compares identical and fraternal twins. For a disease: concordance, the correlation in liability, and the split into genes, shared and own environment. For a measurement: the same split from two correlations.",
  validated = "Falconer's formulas (Gordis, ch. 16 on twin studies). Liability correlations checked by simulating pairs from a bivariate normal distribution.",
  assumptions = "Identical and fraternal twins share their environment to the same degree, genes add up without interacting, and parents did not choose each other for the trait.",
  params = list(p_choice("kind", "Trait", c("a disease (yes or no)", "a measurement")),
                only_if(p_num("mc", "Identical pairs: both ill", min = 0), "kind", "a disease (yes or no)"), only_if(p_num("md", "Identical pairs: one ill", min = 0), "kind", "a disease (yes or no)"), only_if(p_num("dc", "Fraternal pairs: both ill", min = 0), "kind", "a disease (yes or no)"), only_if(p_num("dd", "Fraternal pairs: one ill", min = 0), "kind", "a disease (yes or no)"), only_if(p_num("K", "Risk of the disease in the population (%)", min = 0.0001, max = 99), "kind", "a disease (yes or no)"),
                only_if(p_num("rm", "Correlation between identical twins", min = -1, max = 1), "kind", "a measurement"), only_if(p_num("nm", "Number of identical pairs", min = 4), "kind", "a measurement"), only_if(p_num("rd", "Correlation between fraternal twins", min = -1, max = 1), "kind", "a measurement"), only_if(p_num("nd", "Number of fraternal pairs", min = 4), "kind", "a measurement")),
  fn = function(p, df) {
    dis <- startsWith(p$kind, "a disease"); if (dis) { whole(p$mc, p$md, p$dc, p$dd); if (p$mc + p$md == 0 || p$dc + p$dd == 0) fail("Both kinds of twins need at least one pair with an ill twin.") } else if (max(abs(c(p$rm, p$rd))) >= 1) fail("Correlations must be between -1 and 1.")
    code <- paste0(if (dis) fill(r"---(
pairs <- data.frame(twins = c("identical", "fraternal"), both = c({{a}}, {{c}}), one = c({{b}}, {{d}})); K <- {{K}} / 100
pairwise <- pairs$both / (pairs$both + pairs$one)                       # pairs in which both are ill
probandwise <- 2 * pairs$both / (2 * pairs$both + pairs$one)            # risk to the twin of an ill person
pw_se <- sqrt(4 * pairwise * (1 - pairwise) / (pairs$both + pairs$one)) / (1 + pairwise)^2; pw_se <- pw_se
# Correlation in liability: the value at which a normal liability above a threshold gives this risk to the co-twin
cut <- qnorm(1 - K)
both_ill <- function(r) integrate(function(x) dnorm(x) * pnorm((r * x - cut) / sqrt(1 - r^2)), cut, Inf, rel.tol = 1e-10)$value
liability <- function(risk) { target <- min(max(risk, 1e-9), 1 - 1e-9) * K; f <- function(r) both_ill(r) - target; if (f(-0.999) > 0) return(-1); if (f(0.9999) < 0) return(1); uniroot(f, c(-0.999, 0.9999), tol = 1e-9)$root }
r <- sapply(probandwise, liability)
draw <- function(i) { x <- rbinom(400, pairs$both[i] + pairs$one[i], (pairs$both[i] + 0.5) / (pairs$both[i] + pairs$one[i] + 1)); sapply(2 * x / (x + pairs$both[i] + pairs$one[i]), liability) }
set.seed(1); rm <- draw(1); rd <- draw(2)                               # uncertainty from the number of pairs
)---", a = p$mc, b = p$md, c = p$dc, d = p$dd, K = p$K) else fill("r <- c({{rm}}, {{rd}}); n <- c({{nm}}, {{nd}})\nset.seed(1); rm <- tanh(rnorm(20000, atanh(r[1]), 1 / sqrt(n[1] - 3))); rd <- tanh(rnorm(20000, atanh(r[2]), 1 / sqrt(n[2] - 3)))     # Fisher's z", rm = p$rm, rd = p$rd, nm = p$nm, nd = p$nd), r"---(
parts <- function(m, d) cbind(genes = 2 * (m - d), shared = 2 * d - m, own = 1 - m)       # Falconer
est <- parts(r[1], r[2]); limits <- apply(parts(rm, rd), 2, quantile, c(0.025, 0.975)); r_limits <- rbind(quantile(rm, c(0.025, 0.975)), quantile(rd, c(0.025, 0.975)))
)---")
    code <- sub("; pw_se <- pw_se", "", code, fixed = TRUE); e <- run_code(code)
    ct <- if (dis) data.frame(twins = e$pairs$twins, `both ill` = e$pairs$both, `one ill` = e$pairs$one, `pairwise concordance (%)` = 100 * e$pairwise, `risk to the twin (%)` = 100 * e$probandwise, lower = 100 * pmax(0, e$probandwise - 1.96 * e$pw_se), upper = 100 * pmin(1, e$probandwise + 1.96 * e$pw_se), `times the population risk` = e$probandwise / e$K, check.names = FALSE)
    pt <- data.frame(part = c("Genes (heritability)", "Environment shared by the twins", "Own environment and error"), `share of the variation (%)` = 100 * e$est[1, ], lower = 100 * e$limits[1, ], upper = 100 * e$limits[2, ], check.names = FALSE)
    res(if (dis) tbl(ct, "Concordance", "Risk to the twin: how often the twin of an ill person is ill too.", digits = 1), tbl(data.frame(twins = c("identical", "fraternal"), correlation = e$r, lower = e$r_limits[, 1], upper = e$r_limits[, 2]), if (dis) "Correlation in liability to the disease" else "Correlations"), tbl(pt, "What makes people differ", "Falconer's formulas, not forced to lie between 0 and 100. Intervals by simulation.", digits = 0), code = code,
      review = list(if (any(e$est < -0.02) || any(e$est > 1.02)) finding("warn", "A share outside 0 to 100%", "The simple model does not fit: chance, genes that do not add up, or twins treated differently. Leave out the part that is negative, or fit the model in dedicated software."), if (dis) finding("info", "Assumes that all ill twins were found", "The risk to the co-twin counts pairs with two ill twins twice. That is right when every ill twin in the population had the same chance of being found on their own."), finding("info", "Heritability belongs to a population", "It is the share of differences between people here and now. It does not say how far a trait can be changed.")),
      interpretation = sprintf("Genes account for about %.0f%% of the variation in %s (95%% interval %.0f%% to %.0f%%).", 100 * e$est[1], if (dis) "liability to the disease" else "the trait", 100 * e$limits[1, 1], 100 * e$limits[2, 1]))
  })

register("gen.linkage", "Genetic", "Linkage analysis (LOD score)", group = "Genetic association", data = FALSE,
  desc = "In families, is a disease gene close to a marker? Counts recombinations and gives the LOD score for every distance, added up over families.",
  validated = "Closed-form likelihood (Morton 1955); no recombinants in 10 known-phase meioses gives 3.01.",
  assumptions = "The pattern of inheritance is known, and every carrier status is certain. Families are independent.",
  params = list(p_table("rows", "Families", "name, recombinant children, non-recombinant children, phase known (1) or not (0; optional)")),
  fn = function(p, df) {
    x <- typed(p$rows, c("recombinant", "other", "known"), "family", optional = 1, what = "table of families"); d <- x$d; d$known[is.na(d$known)] <- 1; whole(d$recombinant, d$other); if (any(!d$known %in% 0:1)) fail("The last number must be 1 (phase known) or 0 (not known)."); if (any(d$recombinant + d$other == 0)) fail("Every family needs at least one informative child.")
    code <- paste0(x$code, r"---(
d$known[is.na(d$known)] <- 1
# Log10 of the likelihood at recombination fraction t against 0.5; with unknown phase both phases are equally likely
lod <- function(t) mapply(function(k, m, known) { a <- t^k * (1 - t)^m; if (!known) a <- (a + t^m * (1 - t)^k) / 2; log10(a / 0.5^(k + m)) }, d$recombinant, d$other, d$known)
total <- function(t) sum(lod(t))
grid <- seq(0, 0.5, 0.001); curve <- data.frame(theta = grid, lod = sapply(grid, total))
best <- optimize(total, c(0, 0.5), maximum = TRUE, tol = 1e-9); if (total(0) >= best$objective) best <- list(maximum = 0, objective = total(0))
support <- range(grid[curve$lod >= best$objective - 1])                     # one LOD unit below the top
at <- c(0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4); table <- t(sapply(at, function(t) c(lod(t), total(t))))
)---"); e <- run_code(code); t <- data.frame(e$at, e$table); names(t) <- c("recombination fraction", d$family, "all families"); if (nrow(d) == 1) t <- t[, -3]; if (nrow(d) > 12) t <- t[, c(1, ncol(t))]; for (i in 2:ncol(t)) t[[i]] <- ifelse(is.finite(t[[i]]), fmt_n(t[[i]], 2), "minus infinity"); L <- e$best$objective; cu <- e$curve[is.finite(e$curve$lod) & e$curve$lod > -5, ]
    res(tbl(data.frame(measure = c("Highest LOD score", "Recombination fraction at the top", "Support interval, lower", "Support interval, upper", "p value (one-sided)"), value = c(fmt_n(L, 2), fmt_n(e$best$maximum, 3), fmt_n(e$support[1], 3), fmt_n(e$support[2], 3), fmt_p(stats::pchisq(2 * log(10) * max(L, 0), 1, lower.tail = FALSE) / 2))), "Linkage"), tbl(t, "LOD score at set distances"), plt(ggplot2::ggplot(cu, ggplot2::aes(.data$theta, .data$lod)) + ggplot2::geom_hline(yintercept = c(3, -2), linetype = 2, colour = "grey55") + ggplot2::geom_line(colour = PAL[1], linewidth = 1) + ggplot2::annotate("point", x = e$best$maximum, y = L, colour = PAL[2], size = 3) + ggplot2::labs(x = "Recombination fraction", y = "LOD score") + theme_epi(), "LOD score by distance"), code = code,
      review = list(if (L >= 3) finding("info", "LOD of 3 or more", "This is the usual mark for linkage in a search of one marker with a known pattern of inheritance. A search of the whole genome needs about 3.3.") else finding("info", "LOD below 3", "Linkage is not established. Families can be added up later."), if (any(e$at %in% 0) && !is.finite(e$total(0))) finding("info", "A single recombinant rules out a distance of zero", "Check that it is not a wrong diagnosis, a wrong genotype or wrong paternity.")),
      interpretation = sprintf("The highest LOD score is %.2f, at a recombination fraction of %.2f (support interval %.2f to %.2f).", L, e$best$maximum, e$support[1], e$support[2]))
  })
