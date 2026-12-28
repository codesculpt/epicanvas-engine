# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Population simulation: compartmental models (deSolve), Markov cohort models, agent-based models (C++ kernel).

parse_kv <- function(s) { if (!has(s)) return(list())
  parts <- trimws(strsplit(s, "[,;\n]")[[1]]); parts <- parts[nzchar(parts)]
  out <- list(); for (x in parts) { kv <- trimws(strsplit(x, "=")[[1]]); if (length(kv) == 2) out[[kv[1]]] <- num(kv[2]) }
  out }
parse_scenarios <- function(s) { if (!has(s)) return(list())
  ln <- trimws(strsplit(s, "\n")[[1]]); ln <- ln[nzchar(ln)]
  out <- list(); for (l in ln) { i <- regexpr(":", l); if (i < 1) next; out[[trimws(substr(l, 1, i - 1))]] <- parse_kv(substring(l, i + 1)) }
  out }

RATE_FUNCTIONS <- c("+", "-", "*", "/", "^", "(", "exp", "log", "sqrt", "sin", "cos", "abs", "min", "max", "pmin", "pmax", "ifelse", ">", "<", ">=", "<=", "==", "&", "|", "!", "%%", "%/%", "floor")
# Every function an expression calls. A call by anything but a plain name comes back as its text, which no list allows.
calls_in <- function(e) if (is.expression(e)) unlist(lapply(as.list(e), calls_in)) else if (is.call(e)) c(if (is.symbol(e[[1]])) as.character(e[[1]]) else deparse1(e[[1]]), unlist(lapply(as.list(e)[-1], calls_in)))
compartment_code <- function(m, t_end, dt, scen, stochastic, nsim) {
  # Rates are arithmetic on the parts of the model. They can arrive in a file from someone else, so nothing more is accepted.
  is_name <- function(x) length(x) > 0 && all(grepl("^[A-Za-z][A-Za-z0-9_.]*$", x)); known <- c(vapply(m$compartments, function(c) as.character(c$name), ""), names(m$params))
  if (!is_name(known)) fail("Names of compartments and parameters start with a letter and hold only letters, numbers, dots and underscores.")
  if (!all(vapply(m$params, function(x) is.numeric(x) && length(x) == 1, TRUE))) fail("Every parameter needs a number.")
  for (f in m$flows) { r <- as.character(f$rate %||% ""); ex <- tryCatch(parse(text = r), error = function(e) fail("The rate \"", r, "\" is not complete or has a typing mistake.")); if (length(ex) != 1) fail("Every arrow needs one rate.")
    v <- all.vars(ex); no <- setdiff(v, c(known, "N", "t", "pi")); if (length(no)) fail("The rate \"", r, "\" uses ", paste(no, collapse = ", "), ", which is not a compartment or parameter of the model.")
    fn <- setdiff(calls_in(ex), RATE_FUNCTIONS); if (length(fn)) fail("The rate \"", r, "\" uses ", paste(fn, collapse = ", "), ", which is not allowed in a rate.") }
  comps <- vapply(m$compartments, function(c) c$name, ""); init <- vapply(m$compartments, function(c) num(c$init), 1)
  pars <- unlist(m$params)
  fl <- m$flows
  deriv <- vapply(comps, function(cn) { inn <- which(vapply(fl, function(f) identical(f$to, cn), TRUE)); out <- which(vapply(fl, function(f) identical(f$from, cn), TRUE))
    s <- paste(c(if (length(inn)) paste0("f", inn, collapse = " + "), if (length(out)) paste0("- f", out)), collapse = " "); if (!nzchar(s)) "0" else s }, "")
  fdef <- paste(sprintf("    f%d <- %s", seq_along(fl), vapply(fl, function(f) f$rate, "")), collapse = "\n")
  code <- sprintf("pars <- c(%s)\ninit <- c(%s)\ntimes <- seq(0, %s, by = %s)\nflows <- function(t, y, pars) with(as.list(c(y, pars)), {\n    N <- sum(y)\n%s\n    c(%s)\n})\nmodel <- function(t, y, pars) { f <- flows(t, y, pars)\n  list(c(%s), flow = f) }\nscenarios <- list(%s)",
    paste(sprintf("%s = %s", names(pars), pars), collapse = ", "), paste(sprintf("%s = %s", comps, init), collapse = ", "), t_end, dt, fdef,
    paste(sprintf("f%d", seq_along(fl)), collapse = ", "),
    paste(sprintf("%s = %s", comps, gsub("f([0-9]+)", "f[\\1]", deriv)), collapse = ", "),
    paste(c("Baseline = c()", vapply(names(scen), function(n) sprintf("%s = c(%s)", bt(n), paste(sprintf("%s = %s", names(scen[[n]]), unlist(scen[[n]])), collapse = ", ")), "")), collapse = ", "))
  from <- vapply(fl, function(f) match(f$from %||% NA, comps), 1L); to <- vapply(fl, function(f) match(f$to %||% NA, comps), 1L)
  if (!stochastic) paste0(code, "\nrun <- function(over) { p <- pars; p[names(over)] <- over\n  as.data.frame(deSolve::ode(init, times, model, p, method = \"lsoda\")) }\nout <- lapply(scenarios, run)")
  else paste0(code, sprintf("\n# Each flow moves one person at a time. adaptivetau simulates the events with the adaptive tau-leaping\n# algorithm of Cao, Gillespie and Petzold, choosing its own step size; results are then read off at the output times.\ntransitions <- list(%s)\nrate <- function(y, p, t) pmax(flows(t, y, p), 0)\nrun1 <- function(p) { s <- adaptivetau::ssa.adaptivetau(init, transitions, rate, p, tf = max(times))\n  cbind(time = times, sapply(names(init), function(n) approx(s[, \"time\"], s[, n], times, method = \"constant\", rule = 2)$y)) }\nrun <- function(over) { p <- pars; p[names(over)] <- over\n  sims <- replicate(%d, run1(p)); list(median = as.data.frame(apply(sims, 1:2, median)), lower = as.data.frame(apply(sims, 1:2, quantile, .025)), upper = as.data.frame(apply(sims, 1:2, quantile, .975)), final = t(sims[dim(sims)[1], -1, ])) }\nout <- lapply(scenarios, run)",
    paste(vapply(seq_along(fl), function(k) sprintf("c(%s)", paste(c(if (!is.na(from[k])) sprintf("%s = -1", comps[from[k]]), if (!is.na(to[k])) sprintf("%s = 1", comps[to[k]])), collapse = ", ")), ""), collapse = ", "), as.integer(nsim)))
}

register("sim.compartmental", "Simulate", "Compartmental model (SIR, SEIR and custom)", group = "Infectious disease", pkgs = c("deSolve", "adaptivetau"), data = FALSE, stochastic = TRUE,
  desc = "Runs a compartmental model defined by its compartments, flows and parameters, deterministically or stochastically, and compares intervention scenarios. Use the model builder to draw it.",
  validated = "deSolve::ode (lsoda) for the deterministic solution and adaptivetau::ssa.adaptivetau for the stochastic one. SIR final size checked against the Kermack-McKendrick final size equation; the stochastic median checked against the deterministic solution.",
  assumptions = "Homogeneous mixing within compartments; parameters constant unless the rate expression uses t.",
  params = list(p_text("model", "Model (JSON from the model builder)", required = TRUE, long = TRUE), p_num("t_end", "Run for (time units)", 160, min = 1), p_num("dt", "Output and step interval", 1, min = 0.001),
                p_choice("mode", "Solution", c("deterministic", "stochastic")), p_num("nsim", "Stochastic runs", 200, min = 10, max = 5000),
                p_text("scenarios", "Scenarios (one per line, name: parameter = value, ...)", long = TRUE, help = "Example: Distancing: beta = 0.2")),
  fn = function(p, df) {
    m <- tryCatch(jsonlite::fromJSON(p$model, simplifyVector = FALSE), error = function(e) fail("The model definition is not valid JSON."))
    if (!length(m$compartments) || !length(m$flows)) fail("The model needs at least one compartment and one flow.")
    scen <- parse_scenarios(p$scenarios); sto <- p$mode == "stochastic"
    bad <- setdiff(unlist(lapply(scen, names)), names(m$params)); if (length(bad)) fail("Scenario parameter not in the model: ", paste(bad, collapse = ", "))
    code <- compartment_code(m, p$t_end, p$dt, scen, sto, p$nsim)
    e <- run_code(code); comps <- vapply(m$compartments, function(c) c$name, "")
    get <- function(o) if (sto) o$median else o
    long <- do.call(rbind, lapply(names(e$out), function(s) { o <- get(e$out[[s]])
      do.call(rbind, lapply(comps, function(cn) data.frame(scenario = s, time = o$time, compartment = cn, value = o[[cn]],
        lower = if (sto) e$out[[s]]$lower[[cn]] else NA, upper = if (sto) e$out[[s]]$upper[[cn]] else NA))) }))
    long$compartment <- factor(long$compartment, comps); long$scenario <- factor(long$scenario, names(e$out))
    summ <- do.call(rbind, lapply(names(e$out), function(s) { o <- get(e$out[[s]])
      do.call(rbind, lapply(comps, function(cn) data.frame(scenario = s, compartment = cn, start = o[[cn]][1], peak = max(o[[cn]]), `time of peak` = o$time[which.max(o[[cn]])], end = utils::tail(o[[cn]], 1), check.names = FALSE))) }))
    g <- ggplot2::ggplot(long, ggplot2::aes(time, value, colour = compartment)) + ggplot2::geom_line(linewidth = .9) + ggplot2::scale_colour_manual(values = PAL) + ggplot2::labs(x = "Time", y = "People", colour = NULL) + theme_epi()
    if (sto) g <- g + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper, fill = compartment), alpha = .15, colour = NA) + ggplot2::scale_fill_manual(values = PAL, guide = "none")
    if (length(e$out) > 1) g <- g + ggplot2::facet_wrap(~scenario)
    blocks <- list(plt(g, if (sto) sprintf("Median and 95%% range of %d stochastic runs", as.integer(p$nsim)) else "Model trajectories", w = 8.5, h = if (length(e$out) > 2) 6 else 4.6), tbl(summ, "Summary by scenario and compartment"))
    if (length(e$out) > 1) { foc <- if ("I" %in% comps) "I" else comps[min(2, length(comps))]
      blocks[[3]] <- plt(ggplot2::ggplot(long[long$compartment == foc, ], ggplot2::aes(time, value, colour = scenario)) + ggplot2::geom_line(linewidth = 1) + ggplot2::scale_colour_manual(values = PAL) + ggplot2::labs(x = "Time", y = paste("People in", foc), colour = NULL) + theme_epi(), paste("Scenario comparison:", foc), w = 8) }
    if (!sto && !is.null(e$out[[1]]$flow1)) { fl <- do.call(rbind, lapply(names(e$out), function(s) { o <- e$out[[s]]; k <- grep("^flow", names(o))
        data.frame(scenario = s, flow = sprintf("%s to %s", vapply(m$flows, function(f) f$from %||% "(outside)", ""), vapply(m$flows, function(f) f$to %||% "(outside)", "")), `cumulative total` = vapply(k, function(j) sum((o[[j]][-1] + o[[j]][-nrow(o)]) / 2 * diff(o$time)), 1), check.names = FALSE) }))
      blocks[[length(blocks) + 1]] <- tbl(fl, "Cumulative movement through each flow", "For the infection flow this is cumulative incidence.") }
    do.call(res, c(blocks, list(code = code, review = list(finding("info", "Model assumptions", "Projections are conditional on the structure and parameter values you entered. State parameter sources, and explore uncertainty with scenarios and stochastic runs before drawing conclusions.")))))
  })

register("sim.markov", "Simulate", "Markov cohort model (chronic disease, cost-effectiveness)", group = "Chronic disease and health economics", pkgs = "expm", data = FALSE,
  desc = "Follows a cohort through health states with a transition matrix per cycle. Optionally compares a second strategy and reports costs, QALYs and the incremental cost-effectiveness ratio.",
  validated = "Cohort trace computed with matrix products (expm for checks); checked against direct matrix powers (expm).",
  assumptions = "Markov property: transition probabilities depend only on the current state, not on history or time, unless you model that with extra states.",
  params = list(p_text("states", "States, comma separated", "Healthy, Sick, Dead", required = TRUE),
                p_text("P", "Transition matrix, one row per line (rows sum to 1)", "0.85, 0.10, 0.05\n0, 0.80, 0.20\n0, 0, 1", required = TRUE, long = TRUE),
                p_text("P2", "Transition matrix under the alternative strategy (optional)", long = TRUE),
                p_text("start", "Starting distribution (optional; default everyone in the first state)"), p_num("cycles", "Cycles", 20, min = 1, max = 2000),
                p_text("cost", "Cost per cycle in each state (optional)"), p_text("cost2", "Cost per cycle, alternative strategy (optional)"), p_text("utility", "Utility (QALY weight) in each state (optional)"),
                p_num("disc", "Discount rate per cycle (%)", 3, min = 0, max = 50), p_num("cohort", "Cohort size", 1000, min = 1)),
  fn = function(p, df) {
    st <- trimws(strsplit(p$states, ",")[[1]]); k <- length(st)
    mat <- function(s) sprintf("matrix(c(%s), %d, byrow = TRUE, dimnames = list(states, states))", gsub("\n", ", ", trimws(s)), k)
    two <- has(p$P2)
    code <- sprintf("states <- %s\nP <- list(Base = %s%s)\nstart <- %s\ncost <- list(Base = %s%s)\nutility <- %s\ndisc <- 1 / (1 + %s / 100)^(0:%d)\ntrace <- lapply(P, function(M) { stopifnot(all(abs(rowSums(M) - 1) < 1e-8)); tr <- matrix(NA, %d + 1, length(states), dimnames = list(NULL, states)); tr[1, ] <- start\n  for (i in seq_len(%d)) tr[i + 1, ] <- tr[i, ] %%*%% M\n  tr })\nhalf <- function(x) (x[-1] + x[-length(x)]) / 2  # half-cycle correction\nalive <- seq_along(states) != length(states)\ntotals <- sapply(names(P), function(s) { tr <- trace[[s]]\n  c(life_years = sum(half(as.vector(tr %%*%% alive))), qalys = sum(half(as.vector(tr %%*%% utility) * disc)), cost = sum(half(as.vector(tr %%*%% cost[[s]]) * disc))) })",
      qv(st), mat(p$P), if (two) paste0(", Alternative = ", mat(p$P2)) else "", if (has(p$start)) sprintf("c(%s)", p$start) else sprintf("c(1, rep(0, %d))", k - 1),
      if (has(p$cost)) sprintf("c(%s)", p$cost) else sprintf("rep(0, %d)", k), if (two) paste0(", Alternative = ", if (has(p$cost2)) sprintf("c(%s)", p$cost2) else if (has(p$cost)) sprintf("c(%s)", p$cost) else sprintf("rep(0, %d)", k)) else "",
      if (has(p$utility)) sprintf("c(%s)", p$utility) else sprintf("c(rep(1, %d), 0)", k - 1), p$disc, as.integer(p$cycles), as.integer(p$cycles), as.integer(p$cycles))
    e <- tryCatch(run_code(code), error = function(err) fail(if (grepl("rowSums(M)", conditionMessage(err), fixed = TRUE)) "Each row of the transition matrix must sum to 1." else conditionMessage(err)))
    long <- do.call(rbind, lapply(names(e$trace), function(s) { tr <- e$trace[[s]]; data.frame(strategy = s, cycle = rep(0:p$cycles, k), state = rep(st, each = nrow(tr)), n = as.vector(tr) * p$cohort) }))
    long$state <- factor(long$state, st)
    tot <- as.data.frame(t(e$totals)); tt <- data.frame(strategy = rownames(tot), `life years per person (undiscounted, last state taken as death)` = tot$life_years, `QALYs per person (discounted)` = tot$qalys, `cost per person (discounted)` = tot$cost, check.names = FALSE)
    blocks <- list(plt(ggplot2::ggplot(long, ggplot2::aes(cycle, n, colour = state)) + ggplot2::geom_line(linewidth = .9) + ggplot2::scale_colour_manual(values = PAL) + ggplot2::labs(x = "Cycle", y = "People", colour = NULL) + theme_epi() + (if (two) ggplot2::facet_wrap(~strategy)), "Cohort trace", w = 8),
                   tbl(tt, "Outcomes per person", "Half-cycle correction applied."))
    if (two) { dc <- tot$cost[2] - tot$cost[1]; dq <- tot$qalys[2] - tot$qalys[1]
      blocks[[3]] <- tbl(data.frame(quantity = c("Incremental cost", "Incremental QALYs", "Incremental cost-effectiveness ratio (cost per QALY)"), value = c(dc, dq, if (abs(dq) > 1e-12) dc / dq else NA)), "Alternative against base",
                         if (dq > 0 && dc < 0) "The alternative is dominant: cheaper and more effective." else if (dq < 0 && dc > 0) "The alternative is dominated: dearer and less effective." else NULL) }
    do.call(res, c(blocks, list(code = code)))
  })

register("sim.abm", "Simulate", "Agent-based epidemic on a contact network", group = "Infectious disease", data = FALSE, stochastic = TRUE,
  desc = "Simulates individuals connected by a contact network (random, small-world, scale-free or fully mixed) through susceptible, exposed, infectious and recovered states. Runs in the compiled C++ kernel, so a million agents are practical.",
  validated = "Epicanvas C++ kernel. With full mixing the final epidemic size is checked against the SEIR final size equation.",
  assumptions = "Daily time steps; a fixed network; geometric (memoryless) latent and infectious periods; all-or-nothing vaccine protection.",
  params = list(p_num("n", "Population", 10000, min = 100, max = 5e6), p_choice("network", "Contact structure", c("random", "smallworld", "scalefree", "mixing")), p_num("contacts", "Average contacts per person", 10, min = 0.1),
                p_num("beta", "Transmission probability per contact per day", 0.03, min = 0, max = 1), p_num("latent", "Mean latent period (days)", 3, min = 0), p_num("infectious", "Mean infectious period (days)", 5, min = 0.1),
                p_num("initial", "Initially infectious", 10, min = 1), p_num("coverage", "Vaccination coverage (0 to 1)", 0, min = 0, max = 1), p_num("efficacy", "Vaccine efficacy (0 to 1)", 0.9, min = 0, max = 1),
                p_num("waning", "Mean duration of immunity in days (0 for lifelong)", 0, min = 0), p_num("days", "Days to simulate", 200, min = 1, max = 5000), p_num("sims", "Runs", 30, min = 1, max = 1000)),
  fn = function(p, df) {
    kern <- Sys.getenv("EPI_KERNEL"); if (!nzchar(kern) || !file.exists(kern)) fail("The simulation kernel was not found.")
    args <- sprintf("%s=%s", c("n", "network", "contacts", "beta", "latent", "infectious", "initial", "coverage", "efficacy", "waning", "days", "sims", "seed"),
                    c(format(p$n, scientific = FALSE), p$network, p$contacts, p$beta, p$latent, p$infectious, p$initial, p$coverage, p$efficacy, p$waning, p$days, p$sims, sample.int(1e6, 1)))
    code <- sprintf("kernel <- Sys.getenv(\"EPI_KERNEL\")  # the Epicanvas C++ simulation kernel\nraw <- system2(kernel, c(\"abm\", %s), stdout = TRUE)\nsim <- read.csv(text = raw)\nfinal <- aggregate(cbind(attack = 1 - S / %s) ~ sim, sim[sim$day == max(sim$day), ], mean)\npeak <- aggregate(I ~ sim, sim, max)",
                    paste(q(args), collapse = ", "), format(p$n * (1 - p$coverage * p$efficacy), scientific = FALSE))
    e <- run_code(code); s <- e$sim
    qs <- do.call(rbind, lapply(c("S", "E", "I", "R"), function(cn) { a <- stats::aggregate(s[[cn]], list(day = s$day), function(x) c(stats::median(x), stats::quantile(x, c(.025, .975))))
      data.frame(day = a$day, state = cn, median = a$x[, 1], lower = a$x[, 2], upper = a$x[, 3]) })); qs$state <- factor(qs$state, c("S", "E", "I", "R"))
    r0 <- p$contacts * p$beta * max(p$infectious, 1)
    res(plt(ggplot2::ggplot(qs, ggplot2::aes(day, median, colour = state, fill = state)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = .15, colour = NA) + ggplot2::geom_line(linewidth = .9) +
              ggplot2::scale_colour_manual(values = PAL) + ggplot2::scale_fill_manual(values = PAL, guide = "none") + ggplot2::labs(x = "Day", y = "People", colour = NULL) + theme_epi(), sprintf("Median and 95%% range over %d runs", as.integer(p$sims)), w = 8),
        tbl(data.frame(quantity = c("Final attack rate among those initially susceptible, median", "lowest run", "highest run", "Peak number infectious, median", "Runs in which the outbreak died out early (attack rate below 1%)", "Approximate basic reproduction number under full mixing"),
                       value = c(stats::median(e$final$attack), min(e$final$attack), max(e$final$attack), stats::median(e$peak$I), sum(e$final$attack < 0.01), r0)), "Outbreak summary"),
        plt(ggplot2::ggplot(s, ggplot2::aes(day, new_infections, group = sim)) + ggplot2::geom_line(alpha = .3, colour = PAL[2]) + ggplot2::labs(x = "Day", y = "New infections") + theme_epi(), "Daily new infections, every run", w = 8), code = code)
  })

# ---------- learning simulations ----------
register("learn.confounding", "Learn", "See confounding happen", group = "Bias simulations", data = FALSE, stochastic = TRUE,
  desc = "Generates a population where a third variable causes both exposure and outcome, then compares the crude and adjusted estimates with the truth you set.",
  params = list(p_num("n", "Population size", 5000, min = 100, max = 1e6), p_num("true_rr", "True risk ratio of exposure on outcome", 1, min = 0.1, max = 10),
                p_num("c_x", "Confounder to exposure: risk ratio", 3, min = 0.1, max = 20), p_num("c_y", "Confounder to outcome: risk ratio", 3, min = 0.1, max = 20), p_num("pc", "Confounder prevalence", 0.4, min = 0.01, max = 0.99)),
  fn = function(p, df) {
    code <- sprintf("n <- %d\nconfounder <- rbinom(n, 1, %s)\nexposure <- rbinom(n, 1, pmin(0.15 * %s^confounder, 1))\noutcome <- rbinom(n, 1, pmin(0.05 * %s^exposure * %s^confounder, 1))\ntab <- table(exposure = factor(exposure, 1:0), outcome = factor(outcome, 1:0), confounder)\nfit <- epiR::epi.2by2(tab, method = \"cohort.count\")", as.integer(p$n), p$pc, p$c_x, p$true_rr, p$c_y)
    e <- run_code(code); d <- e$fit$massoc.detail
    t <- data.frame(estimate = c("Truth you set", "Crude (ignores the confounder)", "Mantel-Haenszel adjusted", "Among confounder = 0", "Among confounder = 1"),
                    `risk ratio` = c(p$true_rr, d$RR.crude.wald$est, d$RR.mh.wald$est, d$RR.strata.wald$est), lower = c(NA, d$RR.crude.wald$lower, d$RR.mh.wald$lower, d$RR.strata.wald$lower), upper = c(NA, d$RR.crude.wald$upper, d$RR.mh.wald$upper, d$RR.strata.wald$upper), check.names = FALSE)
    res(tbl(t, "Crude against adjusted"), txt(sprintf("The crude risk ratio is %.2f although the true effect is %.2f. The gap is confounding: people with the confounder are both more often exposed and more often ill. Stratifying on the confounder recovers the truth. Set either confounder risk ratio to 1 and the bias disappears.", d$RR.crude.wald$est, p$true_rr)), code = code)
  })

register("learn.collider", "Learn", "See collider (selection) bias happen", group = "Bias simulations", data = FALSE, stochastic = TRUE,
  desc = "Exposure and outcome are truly unrelated, but both make selection into the study more likely. Analysing only those selected creates an association from nothing.",
  params = list(p_num("n", "Population size", 20000, min = 500, max = 1e6), p_num("s_x", "Extra chance of selection if exposed", 0.3, min = 0, max = 0.9), p_num("s_y", "Extra chance of selection if the outcome occurred", 0.3, min = 0, max = 0.9)),
  fn = function(p, df) {
    code <- sprintf("n <- %d\nexposure <- rbinom(n, 1, 0.3)\noutcome <- rbinom(n, 1, 0.2)  # independent of exposure\nselected <- rbinom(n, 1, pmin(0.05 + %s * exposure + %s * outcome, 1))\nor <- function(x, y) { t <- table(x, y); (t[2, 2] / t[1, 2]) / (t[2, 1] / t[1, 1]) }\nor_all <- or(exposure, outcome)\nor_selected <- or(exposure[selected == 1], outcome[selected == 1])", as.integer(p$n), p$s_x, p$s_y)
    e <- run_code(code)
    res(tbl(data.frame(population = c("Everyone (truth: no association)", "Only those selected into the study"), `odds ratio` = c(e$or_all, e$or_selected), n = c(p$n, sum(e$selected)), check.names = FALSE), "Association between exposure and outcome"),
        txt("Selection is a common effect (a collider) of exposure and outcome. Conditioning on it, by studying only the selected, links its causes. Hospital-based studies, survivor cohorts and adjusting for a consequence of both variables all do this."), code = code)
  })

register("learn.sampling", "Learn", "Sampling variation, confidence intervals and power", group = "Statistical ideas", data = FALSE, stochastic = TRUE,
  desc = "Repeats a two-group study many times to show how estimates scatter, how often the 95% confidence interval covers the truth, and how often the test is significant.",
  params = list(p_num("n", "People per group", 100, min = 5, max = 1e5), p_num("p0", "True risk in the comparison group", 0.2, min = 0.001, max = 0.999), p_num("p1", "True risk in the exposed group", 0.3, min = 0.001, max = 0.999), p_num("reps", "Repetitions", 1000, min = 100, max = 20000)),
  fn = function(p, df) {
    code <- sprintf("one <- function() { a <- rbinom(1, %1$d, %3$s); c <- rbinom(1, %1$d, %2$s)\n  rd <- a / %1$d - c / %1$d; se <- sqrt(a / %1$d * (1 - a / %1$d) / %1$d + c / %1$d * (1 - c / %1$d) / %1$d)\n  c(rd = rd, lower = rd - 1.96 * se, upper = rd + 1.96 * se) }\nsims <- as.data.frame(t(replicate(%4$d, one())))\ntruth <- %3$s - %2$s\ncoverage <- mean(sims$lower <= truth & sims$upper >= truth)\npower <- mean(sims$lower > 0 | sims$upper < 0)", as.integer(p$n), p$p0, p$p1, as.integer(p$reps))
    e <- run_code(code); s <- e$sims[1:100, ]; s$i <- 1:100; s$cover <- s$lower <= e$truth & s$upper >= e$truth
    res(tbl(data.frame(quantity = c("True risk difference", "Average estimate", "Share of 95% confidence intervals that contain the truth", "Share of studies with a significant result (power)"), value = c(e$truth, mean(e$sims$rd), e$coverage, e$power)), "Across repetitions"),
        plt(ggplot2::ggplot(s, ggplot2::aes(i, rd, colour = cover)) + ggplot2::geom_hline(yintercept = e$truth, colour = "grey30") + ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey60") + ggplot2::geom_linerange(ggplot2::aes(ymin = lower, ymax = upper)) + ggplot2::geom_point(size = .8) +
              ggplot2::scale_colour_manual(values = c(`TRUE` = PAL[1], `FALSE` = PAL[2]), labels = c(`TRUE` = "contains the truth", `FALSE` = "misses the truth"), name = NULL) + ggplot2::labs(x = "Study", y = "Estimated risk difference") + theme_epi(), "The first 100 studies", w = 8), code = code)
  })
