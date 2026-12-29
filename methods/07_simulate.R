# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Population simulation: compartmental models (deSolve), Markov cohort models, agent-based models (C++ kernel).

parse_kv <- function(s) { if (!has(s)) return(list())
  parts <- trimws(strsplit(s, "[,;\n]")[[1]]); parts <- parts[nzchar(parts)]
  out <- list(); for (x in parts) { kv <- trimws(strsplit(x, "=")[[1]]); v <- if (length(kv) == 2 && nzchar(kv[1])) num(kv[2]) else NA
    if (is.na(v)) fail("Could not read \"", x, "\". Write name = number, with commas between them and a point for decimals, such as beta = 0.2."); out[[kv[1]]] <- v }
  out }
parse_scenarios <- function(s) { if (!has(s)) return(list())
  ln <- trimws(strsplit(s, "\n")[[1]]); ln <- ln[nzchar(ln)]
  out <- list(); for (l in ln) { i <- regexpr(":", l); n <- trimws(substr(l, 1, i - 1)); if (i < 1 || !nzchar(n)) fail("Each scenario needs a name and a colon, such as Distancing: beta = 0.2. This line has none: ", l)
    if (n %in% c("Baseline", names(out))) fail("Two scenarios are called ", n, ". The model as you entered it is already called Baseline."); v <- parse_kv(substring(l, i + 1)); if (!length(v)) fail("The scenario ", n, " changes nothing. Write at least one parameter = number."); out[[n]] <- v }
  out }
# Colours for n lines. After the eighth the colours start again with another kind of line.
line_scales <- function(n) list(ggplot2::scale_colour_manual(values = rep(PAL, length.out = n)), ggplot2::scale_linetype_manual(values = rep(1:6, each = length(PAL), length.out = n)))

RATE_FUNCTIONS <- c("+", "-", "*", "/", "^", "(", "exp", "log", "sqrt", "sin", "cos", "abs", "min", "max", "pmin", "pmax", "ifelse", ">", "<", ">=", "<=", "==", "&", "|", "!", "%%", "%/%", "floor")
# Every function an expression calls. A call by anything but a plain name comes back as its text, which no list allows.
calls_in <- function(e) if (is.expression(e)) unlist(lapply(as.list(e), calls_in)) else if (is.call(e)) c(if (is.symbol(e[[1]])) as.character(e[[1]]) else deparse1(e[[1]]), unlist(lapply(as.list(e)[-1], calls_in)))
compartment_code <- function(m, t_end, dt, scen, stochastic, nsim) {
  # Rates are arithmetic on the parts of the model. They can arrive in a file from someone else, so nothing more is accepted.
  is_name <- function(x) length(x) > 0 && all(grepl("^[A-Za-z][A-Za-z0-9_.]*$", x)); known <- c(vapply(m$compartments, function(c) as.character(c$name), ""), names(m$params))
  if (!is_name(known)) fail("Names of compartments and parameters start with a letter and hold only letters, numbers, dots and underscores.")
  if (anyDuplicated(known)) fail("The name ", known[duplicated(known)][1], " is used twice. Every compartment and parameter needs its own name.")
  own <- intersect(known, c("N", "t", "y", "time", sprintf("f%d", seq_along(m$flows)), sprintf("flow%d", seq_along(m$flows)), sprintf("total%d", seq_along(m$flows)))); if (length(own)) fail("Choose another name for ", paste(own, collapse = ", "), ". The model uses that name itself: N is the sum of all compartments, t is time, and f1, f2 and so on are the flows.")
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
  times <- sprintf("seq(0, %s, by = %s)", t_end, dt); if (abs(t_end / dt - round(t_end / dt)) > 1e-6) times <- sprintf("c(%s, %s)", times, t_end)  # always ends on the last day asked for
  code <- sprintf("pars <- c(%s)\ninit <- c(%s)\ntimes <- %s\nflows <- function(t, y, pars) with(as.list(c(y, pars)), {\n    N <- sum(y)\n%s\n    c(%s)\n})\n%sscenarios <- list(%s)",
    paste(sprintf("%s = %s", names(pars), pars), collapse = ", "), paste(sprintf("%s = %s", comps, init), collapse = ", "), times, fdef,
    paste(sprintf("f%d", seq_along(fl)), collapse = ", "),
    if (stochastic) "" else sprintf("model <- function(t, y, pars) { f <- flows(t, y[names(init)], pars)\n  list(c(%s, f), flow = f) }  # the solver also adds up each flow\n", paste(sprintf("%s = %s", comps, gsub("f([0-9]+)", "f[\\1]", deriv)), collapse = ", ")),
    paste(c("Baseline = c()", vapply(names(scen), function(n) sprintf("%s = c(%s)", bt(n), paste(sprintf("%s = %s", names(scen[[n]]), unlist(scen[[n]])), collapse = ", ")), "")), collapse = ", "))
  from <- vapply(fl, function(f) match(f$from %||% NA, comps), 1L); to <- vapply(fl, function(f) match(f$to %||% NA, comps), 1L)
  if (!stochastic) paste0(code, "\nrun <- function(over) { p <- pars; p[names(over)] <- over\n  as.data.frame(deSolve::ode(c(init, setNames(numeric(", length(fl), "), paste0(\"total\", 1:", length(fl), "))), times, model, p, method = \"lsoda\")) }\nout <- lapply(scenarios, run)")
  else paste0(code, sprintf("\n# Each flow moves one person at a time. adaptivetau simulates the events with the adaptive tau-leaping\n# algorithm of Cao, Gillespie and Petzold, choosing its own step size; results are then read off at the output times.\ntransitions <- list(%s)\nrate <- function(y, p, t) pmax(flows(t, y, p), 0)\nrun1 <- function(p) { s <- adaptivetau::ssa.adaptivetau(init, transitions, rate, p, tf = max(times))\n  cbind(time = times, sapply(names(init), function(n) approx(s[, \"time\"], s[, n], times, method = \"constant\", rule = 2)$y)) }\nrun <- function(over) { p <- pars; p[names(over)] <- over\n  sims <- replicate(%d, run1(p)); list(median = as.data.frame(apply(sims, 1:2, median)), lower = as.data.frame(apply(sims, 1:2, quantile, .025)), upper = as.data.frame(apply(sims, 1:2, quantile, .975)), final = t(sims[dim(sims)[1], -1, ]),\n    peak = apply(sims[, -1, , drop = FALSE], 2:3, max), peak_time = apply(sims[, -1, , drop = FALSE], 2:3, function(x) times[which.max(x)])) }  # the peak of each run\nout <- lapply(scenarios, run)",
    paste(vapply(seq_along(fl), function(k) sprintf("c(%s)", paste(c(if (!is.na(from[k])) sprintf("%s = -1", comps[from[k]]), if (!is.na(to[k])) sprintf("%s = 1", comps[to[k]])), collapse = ", ")), ""), collapse = ", "), as.integer(nsim)))
}

# A 95% range leaves out 1 run in 40 on each side, so with fewer runs than that it is only the lowest and the highest.
few_runs <- function(n) if (n < 40) finding("warn", "Few runs", if (n == 1) "This is a single run. Chance alone can make another run look quite different, and one run cannot show by how much." else sprintf("With only %d runs the 95%% range is close to the lowest and highest run, and it depends on chance. Use 40 runs or more, better 200.", as.integer(n)))
register("sim.compartmental", "Simulate", "Compartmental model (SIR, SEIR and custom)", group = "Infectious disease", pkgs = c("deSolve", "adaptivetau"), data = FALSE, stochastic = TRUE,
  desc = "Runs a compartmental model defined by its compartments, flows and parameters, deterministically or stochastically, and compares intervention scenarios. Use the model builder to draw it.",
  validated = "deSolve::ode (lsoda) for the deterministic solution and adaptivetau::ssa.adaptivetau for the stochastic one. SIR final size checked against the Kermack-McKendrick final size equation; the stochastic median checked against the deterministic solution.",
  assumptions = "Homogeneous mixing within compartments; parameters constant unless the rate expression uses t.",
  params = list(p_text("model", "Model (JSON from the model builder)", required = TRUE, long = TRUE), p_num("t_end", "Run for (time units)", 160, above = 0), p_num("dt", "Output and step interval", 1, above = 0),
                p_choice("mode", "Solution", c("deterministic", "stochastic")), p_num("nsim", "Stochastic runs", 200, min = 1, max = 5000, whole = TRUE, why = "All runs are kept in memory, and more than this hardly changes the range."),
                p_text("scenarios", "Scenarios (one per line, name: parameter = value, ...)", long = TRUE, help = "Example: Distancing: beta = 0.2")),
  fn = function(p, df) {
    m <- tryCatch(jsonlite::fromJSON(p$model, simplifyVector = FALSE), error = function(e) fail("The model definition is not valid JSON."))
    if (!length(m$compartments) || !length(m$flows)) fail("The model needs at least one compartment and one flow.")
    scen <- parse_scenarios(p$scenarios); sto <- p$mode == "stochastic"
    bad <- setdiff(unlist(lapply(scen, names)), names(m$params)); if (length(bad)) fail("Scenario parameter not in the model: ", paste(bad, collapse = ", "))
    points <- p$t_end / p$dt; if (points > 1e6) fail(sprintf("The output interval would give %s points in time, more than a figure can show and enough to fill the memory. Choose a larger interval.", format(round(points), big.mark = ",", scientific = FALSE)))
    code <- compartment_code(m, p$t_end, p$dt, scen, sto, p$nsim)
    e <- run_code(code); comps <- vapply(m$compartments, function(c) c$name, "")
    get <- function(o) if (sto) o$median else o
    long <- do.call(rbind, lapply(names(e$out), function(s) { o <- get(e$out[[s]])
      do.call(rbind, lapply(comps, function(cn) data.frame(scenario = s, time = o$time, compartment = cn, value = o[[cn]],
        lower = if (sto) e$out[[s]]$lower[[cn]] else NA, upper = if (sto) e$out[[s]]$upper[[cn]] else NA))) }))
    long$compartment <- factor(long$compartment, comps); long$scenario <- factor(long$scenario, names(e$out))
    summ <- do.call(rbind, lapply(names(e$out), function(s) { o <- get(e$out[[s]]); x <- e$out[[s]]
      if (sto) return(do.call(rbind, lapply(comps, function(cn) data.frame(scenario = s, compartment = cn, start = o[[cn]][1], peak = stats::median(x$peak[cn, ]), `peak, lower` = stats::quantile(x$peak[cn, ], .025), `peak, upper` = stats::quantile(x$peak[cn, ], .975), `time of peak` = stats::median(x$peak_time[cn, ]), end = utils::tail(o[[cn]], 1), check.names = FALSE, row.names = NULL))))
      do.call(rbind, lapply(comps, function(cn) data.frame(scenario = s, compartment = cn, start = o[[cn]][1], peak = max(o[[cn]]), `time of peak` = o$time[which.max(o[[cn]])], end = utils::tail(o[[cn]], 1), check.names = FALSE))) }))
    g <- ggplot2::ggplot(long, ggplot2::aes(time, value, colour = compartment, linetype = compartment)) + ggplot2::geom_line(linewidth = .9) + line_scales(length(comps)) + ggplot2::labs(x = "Time", y = "People", colour = NULL, linetype = NULL) + theme_epi()
    if (sto) g <- g + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper, fill = compartment), alpha = .15, colour = NA) + ggplot2::scale_fill_manual(values = rep(PAL, length.out = length(comps)), guide = "none")
    if (length(e$out) > 1) g <- g + ggplot2::facet_wrap(~scenario)
    blocks <- list(plt(g, if (sto) if (p$nsim == 1) "One stochastic run" else sprintf("Median and 95%% range of %d stochastic runs", as.integer(p$nsim)) else "Model trajectories", w = 8.5, h = if (length(e$out) > 2) 6 else 4.6), tbl(summ, "Summary by scenario and compartment", paste0(if (sto) "Medians over the runs, with the range that holds 95% of the peaks. The peak is taken in each run. ", sprintf("The peak is read at the output times, which are %s apart. A smaller interval finds a sharper peak.", format(p$dt)))))
    if (length(e$out) > 1) { foc <- if ("I" %in% comps) "I" else comps[min(2, length(comps))]
      blocks[[3]] <- plt(ggplot2::ggplot(long[long$compartment == foc, ], ggplot2::aes(time, value, colour = scenario, linetype = scenario)) + ggplot2::geom_line(linewidth = 1) + line_scales(length(e$out)) + ggplot2::labs(x = "Time", y = paste("People in", foc), colour = NULL, linetype = NULL) + theme_epi(), paste("Scenario comparison:", foc), w = 8) }
    if (!sto && !is.null(e$out[[1]]$flow1)) { fl <- do.call(rbind, lapply(names(e$out), function(s) { o <- e$out[[s]]
        data.frame(scenario = s, flow = sprintf("%s to %s", vapply(m$flows, function(f) f$from %||% "(outside)", ""), vapply(m$flows, function(f) f$to %||% "(outside)", "")), `cumulative total` = vapply(seq_along(m$flows), function(j) utils::tail(o[[paste0("total", j)]], 1), 1), check.names = FALSE) }))
      blocks[[length(blocks) + 1]] <- tbl(fl, "Cumulative movement through each flow", "For the infection flow this is cumulative incidence.") }
    do.call(res, c(blocks, list(code = code, review = list(finding("info", "Model assumptions", "Projections are conditional on the structure and parameter values you entered. State parameter sources, and explore uncertainty with scenarios and stochastic runs before drawing conclusions."),
      if (points < 10) finding("info", "Few points in time", "The output interval is long compared with the run, so the curve is drawn from fewer than 10 steps. Choose a smaller interval for a smooth curve and a sharper peak."), if (sto) few_runs(p$nsim),
      if (sto && any(vapply(e$out, function(x) any(apply(x$peak, 1, function(v) stats::quantile(v, .025) < stats::median(v) / 2)), TRUE))) finding("warn", "The runs differ widely", "In some runs the peak is less than half of the middle one. With few infectious people at the start, an outbreak can die out by chance in some runs and take off in others. The median then describes neither kind.")))))
  })

register("sim.markov", "Simulate", "Markov cohort model (chronic disease, cost-effectiveness)", group = "Chronic disease and health economics", pkgs = "expm", data = FALSE,
  desc = "Follows a cohort through health states with a transition matrix per cycle. Optionally compares a second strategy and reports costs, QALYs and the incremental cost-effectiveness ratio.",
  validated = "Cohort trace computed with matrix products (expm for checks); checked against direct matrix powers (expm).",
  assumptions = "Markov property: transition probabilities depend only on the current state, not on history or time, unless you model that with extra states.",
  params = list(p_text("states", "States, comma separated", "Healthy, Sick, Dead", required = TRUE),
                p_text("P", "Transition matrix, one row per line (rows sum to 1)", "0.85, 0.10, 0.05\n0, 0.80, 0.20\n0, 0, 1", required = TRUE, long = TRUE),
                p_text("P2", "Transition matrix under the alternative strategy (optional)", long = TRUE),
                p_text("start", "Starting distribution (optional; default everyone in the first state)"), p_num("cycles", "Cycles", 20, min = 1, max = 100000, whole = TRUE, why = "The cohort moves in whole cycles, and beyond 100,000 of them the figure has more points than it can show. For part of a year, make the cycle shorter."), p_num("cycle_years", "Length of one cycle in years", 1, above = 0, help = "A month is 0.0833. Life years and QALYs are counted in years."),
                p_text("cost", "Cost per cycle in each state (optional)"), p_text("cost2", "Cost per cycle, alternative strategy (optional)"), p_text("utility", "Utility (QALY weight) in each state (optional)"),
                p_num("disc", "Discount rate per cycle (%)", 3, min = 0), p_num("cohort", "Cohort size", 1000, above = 0)),
  fn = function(p, df) {
    st <- trimws(strsplit(p$states, ",")[[1]]); k <- length(st)
    mat <- function(s) sprintf("matrix(c(%s), %d, byrow = TRUE, dimnames = list(states, states))", gsub("\n", ", ", trimws(s)), k)
    cells <- function(s) length(trimws(strsplit(gsub("\n", ",", trimws(s)), ",")[[1]])); two <- has(p$P2); if (has(p$cost2) && !two) fail("Enter the transition matrix of the alternative strategy as well. Repeat the first one if only the costs differ.")
    if (cells(p$P) != k^2 || (two && cells(p$P2) != k^2)) fail(sprintf("A transition matrix for %d states needs %d rows of %d numbers, with commas between the numbers.", k, k, k))
    code <- sprintf("states <- %s\nP <- list(Base = %s%s)\nstart <- %s\ncost <- list(Base = %s%s)\nutility <- %s\nstopifnot(\"The starting distribution needs one share for each state, adding up to 1.\" = length(start) == length(states) && all(start >= 0) && abs(sum(start) - 1) < 1e-6,\n  \"Transition probabilities must lie between 0 and 1.\" = all(unlist(P) >= 0 & unlist(P) <= 1),\n  \"Give one cost for each state.\" = all(lengths(cost) == length(states)),\n  \"Give one utility for each state, none above 1. Full health is 1 and death is 0.\" = length(utility) == length(states) && all(utility <= 1))\nyears <- %s  # length of a cycle\ndisc <- 1 / (1 + %s / 100)^(0:%d)\ntrace <- lapply(P, function(M) { stopifnot(all(abs(rowSums(M) - 1) < 1e-8)); tr <- matrix(NA, %d + 1, length(states), dimnames = list(NULL, states)); tr[1, ] <- start\n  for (i in seq_len(%d)) tr[i + 1, ] <- tr[i, ] %%*%% M\n  tr })\nhalf <- function(x) (x[-1] + x[-length(x)]) / 2  # half-cycle correction\nalive <- seq_along(states) != length(states)\ntotals <- sapply(names(P), function(s) { tr <- trace[[s]]\n  c(life_years = sum(half(as.vector(tr %%*%% alive))) * years, qalys = sum(half(as.vector(tr %%*%% utility) * disc)) * years, cost = sum(half(as.vector(tr %%*%% cost[[s]]) * disc))) })",
      qv(st), mat(p$P), if (two) paste0(", Alternative = ", mat(p$P2)) else "", if (has(p$start)) sprintf("c(%s)", p$start) else sprintf("c(1, rep(0, %d))", k - 1),
      if (has(p$cost)) sprintf("c(%s)", p$cost) else sprintf("rep(0, %d)", k), if (two) paste0(", Alternative = ", if (has(p$cost2)) sprintf("c(%s)", p$cost2) else if (has(p$cost)) sprintf("c(%s)", p$cost) else sprintf("rep(0, %d)", k)) else "",
      if (has(p$utility)) sprintf("c(%s)", p$utility) else sprintf("c(rep(1, %d), 0)", k - 1), p$cycle_years, p$disc, as.integer(p$cycles), as.integer(p$cycles), as.integer(p$cycles))
    e <- tryCatch(run_code(code), error = function(err) fail(if (grepl("rowSums(M)", conditionMessage(err), fixed = TRUE)) "Each row of the transition matrix must sum to 1." else conditionMessage(err)))
    long <- do.call(rbind, lapply(names(e$trace), function(s) { tr <- e$trace[[s]]; data.frame(strategy = s, cycle = rep(0:p$cycles, k), state = rep(st, each = nrow(tr)), n = as.vector(tr) * p$cohort) }))
    long$state <- factor(long$state, st)
    tot <- as.data.frame(t(e$totals)); tt <- data.frame(strategy = rownames(tot), `life years per person (undiscounted, last state taken as death)` = tot$life_years, `QALYs per person (discounted)` = tot$qalys, `cost per person (discounted)` = tot$cost, check.names = FALSE)
    blocks <- list(plt(ggplot2::ggplot(long, ggplot2::aes(cycle, n, colour = state, linetype = state)) + ggplot2::geom_line(linewidth = .9) + line_scales(k) + ggplot2::labs(x = "Cycle", y = "People", colour = NULL, linetype = NULL) + theme_epi() + (if (two) ggplot2::facet_wrap(~strategy)), "Cohort trace", w = 8),
                   tbl(tt, "Outcomes per person", "Half-cycle correction applied."))
    if (two) { dc <- tot$cost[2] - tot$cost[1]; dq <- tot$qalys[2] - tot$qalys[1]
      blocks[[3]] <- tbl(data.frame(quantity = c("Incremental cost", "Incremental QALYs", "Incremental cost-effectiveness ratio (cost per QALY)"), value = c(dc, dq, if (abs(dq) > 1e-12) dc / dq else NA)), "Alternative against base",
                         if (dq > 0 && dc < 0) "The alternative is dominant: cheaper and more effective." else if (dq < 0 && dc > 0) "The alternative is dominated: dearer and less effective." else if (dq < 0 && dc < 0) "The alternative is cheaper and less effective. The ratio is the money saved for each QALY lost, so a higher ratio speaks for the alternative." else NULL) }
    do.call(res, c(blocks, list(code = code)))
  })

register("sim.abm", "Simulate", "Agent-based epidemic on a contact network", group = "Infectious disease", data = FALSE, stochastic = TRUE,
  desc = "Simulates individuals connected by a contact network (random, small-world, scale-free or fully mixed) through susceptible, exposed, infectious and recovered states. Runs in the compiled C++ kernel, so a million agents are practical.",
  validated = "Epicanvas C++ kernel. With full mixing the final epidemic size is checked against the SEIR final size equation.",
  assumptions = "Daily time steps; a fixed network; geometric (memoryless) latent and infectious periods; all-or-nothing vaccine protection.",
  params = list(p_num("n", "Population", 10000, min = 2, max = 5e6, whole = TRUE, why = "An outbreak needs at least two people, and more than 5 million, each with their own contacts, can fill the memory of the computer."), p_choice("network", "Contact structure", c("random", "smallworld", "scalefree", "mixing")), p_num("contacts", "Average contacts per person", 10, above = 0),
                p_num("beta", "Transmission probability per contact per day", 0.03, min = 0, max = 1), p_num("latent", "Mean latent period (days)", 3, min = 0, help = "The model moves in steps of one day, so anything below 1 counts as 1 day."), p_num("infectious", "Mean infectious period (days)", 5, above = 0, help = "Anything below 1 counts as 1 day."),
                p_num("initial", "Initially infectious", 10, min = 1, whole = TRUE), p_num("coverage", "Vaccination coverage (0 to 1)", 0, min = 0, max = 1), p_num("efficacy", "Vaccine efficacy (0 to 1)", 0.9, min = 0, max = 1),
                p_num("waning", "Mean duration of immunity in days (0 for lifelong)", 0, min = 0), p_num("days", "Days to simulate", 200, min = 1, whole = TRUE, why = "This model moves in steps of one day."), p_num("sims", "Runs", 30, min = 1, max = 1000, whole = TRUE, why = "Every run is drawn in the figure.")),
  fn = function(p, df) {
    kern <- Sys.getenv("EPI_KERNEL"); if (!nzchar(kern) || !file.exists(kern)) fail("The simulation kernel was not found.")
    if (p$network != "mixing" && p$contacts > p$n / (if (p$network == "scalefree") 5 else 1.001)) fail("There are too many contacts for a network of this size. Use a larger population, fewer contacts, or full mixing.")
    if (p$initial > p$n) fail("More people are infectious at the start than there are in the population.")
    if (p$days * p$sims > 5e6) fail("The days of all runs together come to more than 5 million, which can fill the memory of the computer. Choose fewer days or fewer runs.")
    args <- sprintf("%s=%s", c("n", "network", "contacts", "beta", "latent", "infectious", "initial", "coverage", "efficacy", "waning", "days", "sims", "seed"),
                    c(format(p$n, scientific = FALSE), p$network, p$contacts, p$beta, p$latent, p$infectious, p$initial, p$coverage, p$efficacy, p$waning, format(p$days, scientific = FALSE), p$sims, sample.int(1e6, 1)))
    code <- sprintf("kernel <- Sys.getenv(\"EPI_KERNEL\")  # the Epicanvas C++ simulation kernel\nraw <- system2(kernel, c(\"abm\", %s), stdout = TRUE)\nsim <- read.csv(text = raw)\n# infections after the start, per person who could be infected on day 0\nfinal <- do.call(rbind, lapply(split(sim, sim$sim), function(s) data.frame(sim = s$sim[1], attack = sum(s$new_infections) / s$S[1], running = tail(s$E + s$I, 1) > 0)))\npeak <- aggregate(I ~ sim, sim, max)",
                    paste(q(args), collapse = ", "))
    e <- run_code(code); s <- e$sim; if (any(s$S[s$day == 0] == 0)) fail("Nobody is left to infect at the start. Lower the vaccination coverage or the number initially infectious.")
    again <- p$waning > 0; on <- if (again) 0 else sum(e$final$running)
    qs <- do.call(rbind, lapply(c("S", "E", "I", "R"), function(cn) { a <- stats::aggregate(s[[cn]], list(day = s$day), function(x) c(stats::median(x), stats::quantile(x, c(.025, .975))))
      data.frame(day = a$day, state = cn, median = a$x[, 1], lower = a$x[, 2], upper = a$x[, 3]) })); qs$state <- factor(qs$state, c("S", "E", "I", "R"))
    r0 <- p$contacts * p$beta * max(p$infectious, 1)
    res(plt(ggplot2::ggplot(qs, ggplot2::aes(day, median, colour = state, fill = state)) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = .15, colour = NA) + ggplot2::geom_line(linewidth = .9) +
              ggplot2::scale_colour_manual(values = PAL) + ggplot2::scale_fill_manual(values = PAL, guide = "none") + ggplot2::labs(x = "Day", y = "People", colour = NULL) + theme_epi(), if (p$sims == 1) "One run" else sprintf("Median and 95%% range over %d runs", as.integer(p$sims)), w = 8),
        tbl(data.frame(quantity = c(if (again) "Infections per person initially susceptible, median (immunity ends, so people can be infected again)" else if (on) "Attack rate up to the last day among those initially susceptible, median" else "Final attack rate among those initially susceptible, median", "lowest run", "highest run", "Peak number infectious, median", if (again) "Runs with fewer than 1 infection per 100 people" else "Runs in which the outbreak died out early (attack rate below 1%)", "Approximate basic reproduction number under full mixing"),
                       value = c(stats::median(e$final$attack), min(e$final$attack), max(e$final$attack), stats::median(e$peak$I), sum(e$final$attack < 0.01), r0)), "Outbreak summary", "People who are infectious on day 0 are not counted in the attack rate."),
        plt(ggplot2::ggplot(s, ggplot2::aes(day, new_infections, group = sim)) + ggplot2::geom_line(alpha = .3, colour = PAL[2]) + ggplot2::labs(x = "Day", y = "New infections") + theme_epi(), "Daily new infections, every run", w = 8), code = code,
        review = list(few_runs(p$sims), if (on) finding("warn", "The outbreak was not over", sprintf("In %d of %d runs people were still infected on the last day, so the attack rate is not the final one. Simulate more days.", on, nrow(e$final)))))
  })

# ---------- learning simulations ----------
register("learn.confounding", "Learn", "See confounding happen", group = "Bias simulations", data = FALSE, stochastic = TRUE,
  desc = "Generates a population where a third variable causes both exposure and outcome, then compares the crude and adjusted estimates with the truth you set.",
  params = list(p_num("n", "Population size", 5000, min = 100, max = 1e6), p_num("true_rr", "True risk ratio of exposure on outcome", 1, min = 0.1, max = 10),
                p_num("c_x", "Confounder to exposure: risk ratio", 3, min = 0.1, max = 20), p_num("c_y", "Confounder to outcome: risk ratio", 3, min = 0.1, max = 20), p_num("pc", "Confounder prevalence", 0.4, min = 0.01, max = 0.99)),
  fn = function(p, df) {
    if (0.15 * max(1, p$c_x) >= 1 || 0.05 * max(1, p$true_rr) * max(1, p$c_y) >= 1) fail("With these ratios the chance of exposure (15% without the confounder) or of the outcome (5% without exposure and confounder) would reach 100% in some people, and the truth would no longer be the ratio you set. Choose smaller ratios.")
    code <- sprintf("n <- %d\nconfounder <- rbinom(n, 1, %s)\nexposure <- rbinom(n, 1, pmin(0.15 * %s^confounder, 1))\noutcome <- rbinom(n, 1, pmin(0.05 * %s^exposure * %s^confounder, 1))\ntab <- table(exposure = factor(exposure, 1:0), outcome = factor(outcome, 1:0), confounder)\nfit <- epiR::epi.2by2(tab, method = \"cohort.count\")", as.integer(p$n), p$pc, p$c_x, p$true_rr, p$c_y)
    e <- run_code(code); if (min(apply(e$tab, 3, rowSums)) < 1 || min(apply(e$tab, 3, function(x) x[, 1])) < 1) fail("In this small population one of the four groups had nobody, or nobody with the outcome, so the ratios cannot be shown. Choose a larger population.")
    d <- e$fit$massoc.detail; way <- function(v) if (v > 1) "more" else "less"
    t <- data.frame(estimate = c("Truth you set", "Crude (ignores the confounder)", "Mantel-Haenszel adjusted", "Among confounder = 0", "Among confounder = 1"),
                    `risk ratio` = c(p$true_rr, d$RR.crude.wald$est, d$RR.mh.wald$est, d$RR.strata.wald$est), lower = c(NA, d$RR.crude.wald$lower, d$RR.mh.wald$lower, d$RR.strata.wald$lower), upper = c(NA, d$RR.crude.wald$upper, d$RR.mh.wald$upper, d$RR.strata.wald$upper), check.names = FALSE)
    res(tbl(t, "Crude against adjusted"), txt(if (p$c_x == 1 || p$c_y == 1) sprintf("The crude risk ratio is %.2f and the true effect is %.2f. There is no confounding here, because one of the two confounder risk ratios is 1. What gap there is comes from chance.", d$RR.crude.wald$est, p$true_rr)
        else sprintf("The crude risk ratio is %.2f although the true effect is %.2f. The gap is confounding: people with the confounder are %s often exposed and %s often ill. Stratifying on the confounder gives %.2f, close to the truth except for chance. Set either confounder risk ratio to 1 and the bias disappears.", d$RR.crude.wald$est, p$true_rr, way(p$c_x), way(p$c_y), d$RR.mh.wald$est)), code = code)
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
    res(tbl(data.frame(quantity = c("True risk difference", "Average estimate", "Share of 95% confidence intervals that contain the truth", if (p$p0 == p$p1) "Share of studies with a significant result by chance alone (type I error)" else "Share of studies with a significant result (power)"), value = c(e$truth, mean(e$sims$rd), e$coverage, e$power)), "Across repetitions"),
        plt(ggplot2::ggplot(s, ggplot2::aes(i, rd, colour = cover)) + ggplot2::geom_hline(yintercept = e$truth, colour = "grey30") + ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey60") + ggplot2::geom_linerange(ggplot2::aes(ymin = lower, ymax = upper)) + ggplot2::geom_point(size = .8) +
              ggplot2::scale_colour_manual(values = c(`TRUE` = PAL[1], `FALSE` = PAL[2]), labels = c(`TRUE` = "contains the truth", `FALSE` = "misses the truth"), name = NULL) + ggplot2::labs(x = "Study", y = "Estimated risk difference") + theme_epi(), "The first 100 studies", w = 8), code = code,
        review = list(if (p$n * min(p$p0, p$p1, 1 - p$p0, 1 - p$p1) < 5) finding("info", "Small numbers", "Fewer than 5 people with, or without, the outcome are expected in a group. The simple interval used here then often fails to hold the truth in 95 of 100 studies, and the share of significant studies is off as well.")))
  })
