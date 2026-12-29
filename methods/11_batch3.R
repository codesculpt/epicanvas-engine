# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Third batch: life tables, health economics, discrete event and individual simulation, Bayesian disease
# mapping, exposure mixtures, decomposition and intersectionality, specification curves, missing-data
# sensitivity, fertility and perinatal measures, screening evaluation, occupational cohorts.

nums <- function(s) { v <- num(trimws(strsplit(s, ",")[[1]])); if (any(is.na(v))) fail("Could not read the numbers: ", s); v }

# ---------- demography ----------
register("demo.lifetable", "Burden", "Life table and life expectancy", group = "Demography", pkgs = "MortalityLaws",
  desc = "Builds a life table from deaths and population by age group, and gives life expectancy at birth and at each age.",
  validated = "MortalityLaws::LifeTable (Pascariu). Average time lived in the first year of life by the Andreev-Kingkade rule.",
  assumptions = "A period life table: it describes a made-up cohort that lives its whole life at this year's death rates. The last age group is open-ended.",
  params = list(p_var("age", "Age at the start of each age group", kind = "numeric"), p_var("deaths", "Deaths", kind = "numeric"), p_var("pop", "Population or person-years", kind = "numeric"),
                p_choice("sex", "Sex (used for infants)", c("total", "female", "male")), p_var("group", "Separate tables by (optional)", kind = "categorical", required = FALSE)),
  fn = function(p, df) {
    vars <- c(p$age, p$deaths, p$pop, p$group); gaps <- colSums(is.na(df[, vars, drop = FALSE]))
    # A row left out would join two age groups, or start the table at a later age, so nothing is dropped here.
    if (any(gaps > 0)) fail("Every row needs an age, deaths and a population", if (has(p$group)) " and a group", ". Values are missing in ", paste(names(gaps)[gaps > 0], collapse = ", "), ". Fill the gaps, or take out every row of the group they belong to.")
    if (any(df[[p$deaths]] < 0) || any(df[[p$pop]] <= 0)) fail("Deaths cannot be negative and every age group needs a population above zero.")
    uneven <- character()
    for (g in split(df, if (has(p$group)) as.character(df[[p$group]]) else rep("All", nrow(df)))) { a <- sort(g[[p$age]]); who <- if (has(p$group)) paste0(" in ", g[[p$group]][1]) else ""
      if (a[1] != 0) fail("The first age group must start at age 0", who, ".")
      if (anyDuplicated(a)) fail("Age ", a[duplicated(a)][1], " appears more than once", who, ". Choose the variable that separates the tables, or add those rows together first.")
      if (g[[p$deaths]][which.max(g[[p$age]])] == 0) fail("Nobody died in the last age group", who, ", so life expectancy cannot be worked out. Join it to the age group before it.")
      w <- diff(a[a >= 5]); if (length(unique(w)) > 1) uneven <- c(uneven, sprintf("the group from age %s covers %s years%s", a[a >= 5][which(w != w[1])[1]], w[w != w[1]][1], who)) }
    code <- sprintf("d <- df[order(df$%s), ]\n# a rate of exactly zero stops the calculation, so an age group without deaths gets a rate too small to matter\ntables <- lapply(split(d, %s), function(g) LifeTable(x = g$%s, mx = pmax(g$%s / g$%s, 1e-8), sex = %s)$lt)",
                    bt(p$age), if (has(p$group)) sprintf("droplevels(as.factor(d$%s))", bt(p$group)) else "rep(\"All\", nrow(d))", bt(p$age), bt(p$deaths), bt(p$pop), if (p$sex == "total") "NULL" else q(p$sex))
    e <- run_code(code, df); out <- list(); sm <- NULL
    for (g in names(e$tables)) { lt <- e$tables[[g]]; none <- lt$mx <= 1e-8; lt$mx[none] <- lt$qx[none] <- lt$dx[none] <- 0
      sm <- rbind(sm, data.frame(group = g, `life expectancy at birth` = lt$ex[1], `at age 65` = if (any(lt$x == 65)) lt$ex[lt$x == 65] else NA, `probability of dying before 5 (per 1,000)` = if (any(lt$x == 5)) 1000 * (1 - lt$lx[lt$x == 5] / lt$lx[1]) else NA, check.names = FALSE))
      out[[length(out) + 1]] <- tbl(data.frame(age = lt$x, `death rate` = lt$mx, `probability of dying` = lt$qx, `survivors of 100,000` = lt$lx, `deaths` = lt$dx, `person-years` = lt$Lx, `life expectancy` = lt$ex, check.names = FALSE),
                                    if (has(p$group)) paste("Life table:", g) else "Life table", digits = 4) }
    res(tbl(sm, "Summary", digits = 2), out, code = code, review = list(if (length(uneven)) finding("warn", "Age groups of different width", paste0("From age 5 on, ", paste(uneven, collapse = "; "), ". That is right if your table was made so. If a row is missing, add it: without it the ages before the gap count for too many years.")),
      if (any(df[[p$deaths]] < 10, na.rm = TRUE)) finding("info", "Small numbers of deaths", "Some age groups have fewer than 10 deaths. Life expectancy from small populations is unstable; combine years or areas.")))
  })

# ---------- health economics ----------
tree_costs <- "Screen; 150\nNo screening; 0"   # the example costs of the form
register("econ.tree", "Simulate", "Decision tree", group = "Chronic disease and health economics", pkgs = "rdecision", data = FALSE,
  desc = "Compares strategies whose results depend on chance. Each line is one possible outcome of a strategy, with its probability, cost and health effect. Gives expected cost and effect and the incremental cost-effectiveness ratio.",
  validated = "rdecision::DecisionTree (Sims, Kemp), evaluated by rolling back the tree.",
  assumptions = "The outcomes listed for a strategy are exhaustive and exclusive, so their probabilities add to 1.",
  params = list(p_text("branches", "Outcomes: strategy; outcome; probability; cost of the outcome; effect (for example QALYs)", "Screen; cancer found early; 0.02; 12000; 9.1\nScreen; no cancer; 0.98; 0; 10\nNo screening; cancer found late; 0.02; 30000; 6.5\nNo screening; no cancer; 0.98; 0; 10", required = TRUE, long = TRUE),
                p_text("costs", "Cost of choosing each strategy: strategy; cost", tree_costs, long = TRUE), p_num("wtp", "Willingness to pay per unit of effect", 30000, min = 0)),
  fn = function(p, df) {
    rows <- lapply(strsplit(trimws(strsplit(p$branches, "\n")[[1]]), ";"), trimws); rows <- rows[vapply(rows, function(x) any(nzchar(x)), TRUE)]
    if (any(lengths(rows) != 5)) fail("Each outcome line needs five parts separated by semicolons.")
    b <- data.frame(strategy = vapply(rows, `[`, "", 1), outcome = vapply(rows, `[`, "", 2), p = num(vapply(rows, `[`, "", 3)), cost = num(vapply(rows, `[`, "", 4)), effect = num(vapply(rows, `[`, "", 5)))
    if (any(is.na(b[, 3:5]))) fail("Probabilities, costs and effects must be numbers.")
    if (any(b$p < 0 | b$p > 1)) fail("Probabilities must lie between 0 and 1.")
    if (any(b$effect < 0)) fail("Effects must be zero or more (for example QALYs or life years).")
    sums <- tapply(b$p, b$strategy, sum); if (any(abs(sums - 1) > 1e-6)) fail("Probabilities must add to 1 within each strategy. They add to ", paste(sprintf("%s: %s", names(sums), round(sums, 4)), collapse = "; "))
    sc <- if (has(p$costs)) lapply(strsplit(trimws(strsplit(p$costs, "\n")[[1]]), ";"), trimws) else list(); sc <- sc[vapply(sc, function(x) any(nzchar(x)), TRUE)]
    if (any(lengths(sc) != 2)) fail("Write the cost of each strategy as: strategy; cost"); scost <- stats::setNames(num(vapply(sc, `[`, "", 2)), vapply(sc, `[`, "", 1))
    st <- unique(b$strategy); if (length(st) < 2) fail("Give at least two strategies.")
    if (identical(p$costs, tree_costs) && !any(names(scost) %in% st)) scost <- scost[0]   # a box left empty comes back with the example costs, which belong to other strategies
    if (anyNA(scost)) fail("The cost of a strategy must be a number without commas or currency signs: check ", names(scost)[is.na(scost)][1], ".")
    if (length(bad <- setdiff(names(scost), st))) fail("A cost is given for \"", bad[1], "\", but no outcome line has a strategy of that name. Write the name the same way in both boxes.")
    if (anyDuplicated(names(scost))) fail("The cost of ", names(scost)[duplicated(names(scost))][1], " is given twice.")
    lines <- c("decision <- DecisionNode$new(\"decision\")", "nodes <- list(decision); edges <- list()")
    for (i in seq_along(st)) { bi <- b[b$strategy == st[i], ]
      lines <- c(lines, sprintf("chance_%d <- ChanceNode$new(%s)", i, q(st[i])), sprintf("nodes <- c(nodes, chance_%d)", i),
                 sprintf("edges <- c(edges, Action$new(decision, chance_%d, cost = %s, label = %s))", i, if (st[i] %in% names(scost)) scost[[st[i]]] else 0, q(st[i])))
      for (j in seq_len(nrow(bi))) lines <- c(lines, sprintf("leaf <- LeafNode$new(%s, utility = 1, interval = as.difftime(%s * 365.25, units = \"days\")); nodes <- c(nodes, leaf)", q(paste(st[i], bi$outcome[j], sep = ": ")), bi$effect[j]),
                                               sprintf("edges <- c(edges, Reaction$new(chance_%d, leaf, p = %s, cost = %s, label = %s))", i, bi$p[j], bi$cost[j], q(bi$outcome[j]))) }
    code <- paste(c(lines, "tree <- DecisionTree$new(V = nodes, E = edges)", "result <- tree$evaluate()", "t <- data.frame(strategy = result[[2]], cost = result$Cost, effect = result$QALY)", "t <- t[order(t$cost, -t$effect), ]",
      "# keep the strategies worth paying for: each must do better than every cheaper one, and each step up must cost more per unit of effect than the step before it",
      "keep <- 1", "for (i in seq_len(nrow(t))[-1]) if (t$effect[i] > max(t$effect[keep]) + 1e-9) keep <- c(keep, i)",
      "repeat { price <- diff(t$cost[keep]) / diff(t$effect[keep]); out <- which(diff(price) < 0)[1]; if (is.na(out)) break; keep <- keep[-(out + 1)] }",
      "# compare each strategy with the cheaper one before it that was kept", "before <- c(NA, vapply(seq_len(nrow(t))[-1], function(i) max(keep[keep < i]), 1))",
      "t$extra_cost <- t$cost - t$cost[before]", "t$extra_effect <- t$effect - t$effect[before]", "t$icer <- ifelse(seq_len(nrow(t)) %in% keep, t$extra_cost / t$extra_effect, NA)"), collapse = "\n")
    e <- run_code(code); o <- e$t; kept <- seq_len(nrow(o)) %in% e$keep
    t <- data.frame(strategy = o$strategy, `expected cost` = o$cost, `expected effect` = o$effect, `compared with` = o$strategy[e$before], `incremental cost` = o$extra_cost, `incremental effect` = o$extra_effect, ICER = o$icer, `net benefit` = p$wtp * o$effect - o$cost, check.names = FALSE); best <- t$strategy[which.max(t$`net benefit`)]
    t$note <- ifelse(kept, "", ifelse(o$extra_effect <= 1e-9, "dominated: costs as much or more, no better", "ruled out: a dearer strategy gives its extra effect at a lower price (extended dominance)"))
    res(tbl(t, "Expected results, cheapest strategy first", "Each strategy is compared with the next cheaper one that is still worth considering. Strategies that are dominated or ruled out have no ICER, and no other strategy is compared with them. Effects are entered in the tree as time lived at full quality, so the expected effect is in the units you gave.", digits = 2),
        txt(sprintf("At a willingness to pay of %s per unit of effect, the strategy with the highest net benefit is: %s.", format(p$wtp, big.mark = ",", scientific = FALSE), best)), code = code,
        review = list(finding("info", "Uncertainty", "These are expected values with every input fixed. Vary the inputs (probabilistic sensitivity analysis in this studio) before drawing a conclusion.")))
  })

register("econ.budget", "Simulate", "Budget impact analysis", group = "Chronic disease and health economics", data = FALSE,
  desc = "What adopting a new intervention would cost a payer each year: the eligible population, how fast uptake grows, and the cost per person with and without the intervention.",
  validated = "Follows the ISPOR budget impact good practice structure (Sullivan et al. 2014). The arithmetic is shown in full in the code.",
  formula = "impact in year t = eligible_t x uptake_t x (cost new - cost current)",
  assumptions = "No discounting, as recommended for budget impact. Costs per person are constant over the years; people who do not take up the new intervention stay on current care.",
  params = list(p_num("pop", "Population covered", 1000000, min = 1), p_num("eligible", "Share eligible each year", 0.01, min = 0, max = 1), p_num("growth", "Yearly growth of the eligible population", 0.01, min = -1, why = "At -1 nobody is left after the first year.", help = "0.01 is 1% a year."),
                p_text("uptake", "Share of eligible people on the new intervention, by year", "0.10, 0.25, 0.40, 0.50, 0.60", required = TRUE), p_num("cost_new", "Yearly cost per person, new intervention", 4000, min = 0), p_num("cost_old", "Yearly cost per person, current care", 2500, min = 0),
                p_num("offset", "Other yearly savings per person on the new intervention (for example avoided admissions)", 300, min = 0)),
  fn = function(p, df) {
    up <- nums(p$uptake); if (any(up < 0 | up > 1)) fail("Uptake must be between 0 and 1.")
    code <- sprintf("years <- seq_len(%d)\neligible <- %s * %s * (1 + %s)^(years - 1)\nuptake <- c(%s)\non_new <- eligible * uptake\ncurrent_world <- eligible * %s\nnew_world <- on_new * (%s - %s) + (eligible - on_new) * %s\nimpact <- new_world - current_world",
                    length(up), p$pop, p$eligible, p$growth, paste(up, collapse = ", "), p$cost_old, p$cost_new, p$offset, p$cost_old)
    e <- run_code(code); t <- data.frame(year = e$years, eligible = round(e$eligible), `on new intervention` = round(e$on_new), `cost without` = e$current_world, `cost with` = e$new_world, `budget impact` = e$impact, check.names = FALSE)
    res(tbl(t, "Budget impact by year", digits = 0), tbl(data.frame(quantity = c("Total impact over all years", "Average per year", "Per person covered per year"), value = c(sum(e$impact), mean(e$impact), mean(e$impact) / p$pop)), "Summary", digits = 2),
        plt(ggplot2::ggplot(t, ggplot2::aes(year, `budget impact`)) + ggplot2::geom_col(fill = PAL[1], width = 0.6) + ggplot2::geom_hline(yintercept = 0) + ggplot2::scale_y_continuous(labels = function(v) format(v, big.mark = ",", scientific = FALSE)) + ggplot2::labs(x = "Year", y = "Budget impact") + theme_epi(), "Budget impact by year"),
        code = code, review = list(finding("info", "Uptake drives the result", "The uptake curve is usually the least certain input. Show a slow and a fast scenario beside this one.")))
  })

register("econ.psa", "Simulate", "Probabilistic sensitivity analysis (Monte Carlo)", group = "Chronic disease and health economics", data = FALSE, stochastic = TRUE,
  desc = "Gives every uncertain input a distribution, draws from them many times, and shows how often the new strategy is cost-effective. Produces the cost-effectiveness plane, the acceptability curve and the value of perfect information.",
  validated = "Monte Carlo sampling with base R random number generators; net benefit framework (Briggs, Claxton, Sculpher 2006). Checked against closed-form results for normal inputs.",
  assumptions = "Inputs are independent unless you write one in terms of another. The distributions should reflect what is known about each input, not arbitrary ranges.",
  params = list(p_text("inputs", "Uncertain inputs, one per line: name ~ distribution", "p_event_old ~ beta(30, 70)\nrr ~ lognormal(log(0.7), 0.15)\ncost_event ~ gamma(100, 0.01)\ncost_drug ~ normal(1200, 100)\nqaly_loss ~ beta(20, 80)", required = TRUE, long = TRUE,
                       help = "normal(mean, sd), lognormal(meanlog, sdlog), beta(a, b), gamma(shape, rate), uniform(min, max), triangular(min, mode, max)"),
                p_text("cost_new", "Cost with the new strategy (formula)", "cost_drug + p_event_old * rr * cost_event", required = TRUE), p_text("effect_new", "Effect with the new strategy (formula)", "-p_event_old * rr * qaly_loss", required = TRUE),
                p_text("cost_old", "Cost with the current strategy (formula)", "p_event_old * cost_event", required = TRUE), p_text("effect_old", "Effect with the current strategy (formula)", "-p_event_old * qaly_loss", required = TRUE),
                p_num("wtp", "Willingness to pay per unit of effect", 30000, min = 0), p_num("n", "Draws", 10000, min = 500, max = 1000000, whole = TRUE, why = "Below 500 draws the 95% range rests on a handful of values at each end, and above 1 million there is nothing left to gain.")),
  fn = function(p, df) {
    ln <- trimws(strsplit(p$inputs, "\n")[[1]]); ln <- ln[nzchar(ln)]; parts <- strsplit(ln, "~", fixed = TRUE); if (any(lengths(parts) != 2)) fail("Each input line must read: name ~ distribution(...)")
    nm <- trimws(vapply(parts, `[`, "", 1)); ds <- trimws(vapply(parts, `[`, "", 2)); if (any(!grepl("^[A-Za-z][A-Za-z0-9_.]*$", nm))) fail("Input names must start with a letter and contain only letters, digits, _ and .")
    map <- c(normal = "rnorm(n, %s)", lognormal = "rlnorm(n, %s)", beta = "rbeta(n, %s)", gamma = "rgamma(n, %s)", uniform = "runif(n, %s)", triangular = "rtriangular(n, %s)")
    draw <- vapply(ds, function(x) { m <- regmatches(x, regexec("^([a-z]+)\\((.*)\\)$", x))[[1]]; if (length(m) != 3 || !(m[2] %in% names(map))) fail("Unknown distribution: ", x); if (grepl("[;{}`\\\\]|<-|::|system|eval|parse", m[3])) fail("Distribution arguments must be plain numbers."); sprintf(map[[m[2]]], m[3]) }, "")
    for (f in c(p$cost_new, p$effect_new, p$cost_old, p$effect_old)) { bad <- setdiff(all.vars(parse(text = f)), nm); if (length(bad)) fail("Formula uses a name that is not an input: ", paste(bad, collapse = ", "))
      fn <- setdiff(all.names(parse(text = f)), c(all.vars(parse(text = f)), "+", "-", "*", "/", "^", "(", "exp", "log", "sqrt", "pmin", "pmax", "ifelse", ">", "<", ">=", "<=")); if (length(fn)) fail("Formula uses something that is not allowed: ", paste(fn, collapse = ", ")) }
    code <- paste(c(sprintf("n <- %d", as.integer(p$n)), if (any(grepl("rtriangular", draw))) "rtriangular <- function(n, a, c, b) { u <- runif(n); u[!(a <= c & c <= b & a < b)] <- NA; ifelse(u < (c - a) / (b - a), a + sqrt(u * (b - a) * (c - a)), b - sqrt((1 - u) * (b - a) * (b - c))) }",
                    sprintf("%s <- %s", nm, draw), sprintf("d_cost <- (%s) - (%s)", p$cost_new, p$cost_old), sprintf("d_effect <- (%s) - (%s)", p$effect_new, p$effect_old),
                    sprintf("wtp <- %s", p$wtp), "nmb <- wtp * d_effect - d_cost", "grid <- seq(0, 3 * wtp, length.out = 61)", "ceac <- vapply(grid, function(k) mean(k * d_effect - d_cost > 0), 0)",
                    "evpi <- mean(pmax(nmb, 0)) - max(mean(nmb), 0)"), collapse = "\n")
    e <- run_code(code); for (i in seq_along(nm)) if (anyNA(e[[nm[i]]])) fail("No values can be drawn for ", nm[i], " ~ ", ds[i], ". Check the numbers in the brackets: standard deviations, shapes and rates must be above zero, and minimum, most likely value and maximum must be in that order.")
    dc <- e$d_cost; de <- e$d_effect; if (length(dc) == 1) fail("The formulas do not depend on any uncertain input.")
    mc <- mean(dc); me <- mean(de); wins <- mc <= 0 && me >= 0; loses <- mc >= 0 && me <= 0
    ratio <- if (wins && loses) "ICER: none, the strategies are equal on average" else if (wins) "ICER: none, the new strategy costs no more and does no worse on average (it dominates)" else if (loses) "ICER: none, the new strategy costs no less and does no better on average (it is dominated)" else if (me < 0) "ICER (ratio of the means): saving for each unit of effect given up" else "ICER (ratio of the means)"
    t <- data.frame(quantity = c("Mean incremental cost", "Mean incremental effect", ratio, sprintf("Probability cost-effective at %s", format(p$wtp, big.mark = ",", scientific = FALSE)), "Expected incremental net benefit", "Expected value of perfect information, per person"),
                    value = c(mc, me, if (wins || loses) NA else mc / me, mean(e$nmb > 0), mean(e$nmb), e$evpi), `2.5th percentile` = c(stats::quantile(dc, .025), stats::quantile(de, .025), NA, NA, stats::quantile(e$nmb, .025), NA), `97.5th percentile` = c(stats::quantile(dc, .975), stats::quantile(de, .975), NA, NA, stats::quantile(e$nmb, .975), NA), check.names = FALSE)
    k <- sample.int(length(dc), min(2000, length(dc))); pl <- data.frame(de = de[k], dc = dc[k])
    res(tbl(t, "Results", digits = 4),
        plt(ggplot2::ggplot(pl, ggplot2::aes(de, dc)) + ggplot2::geom_hline(yintercept = 0, colour = "#9aa3ad") + ggplot2::geom_vline(xintercept = 0, colour = "#9aa3ad") + ggplot2::geom_point(colour = PAL[1], alpha = 0.25, size = 0.8) + ggplot2::geom_abline(slope = p$wtp, intercept = 0, linetype = 2) + ggplot2::labs(x = "Incremental effect", y = "Incremental cost") + theme_epi(), "Cost-effectiveness plane (dashed line = willingness to pay)"),
        plt(ggplot2::ggplot(data.frame(wtp = e$grid, p = e$ceac), ggplot2::aes(wtp, p)) + ggplot2::geom_line(colour = PAL[1], linewidth = 0.8) + ggplot2::coord_cartesian(ylim = c(0, 1)) + ggplot2::labs(x = "Willingness to pay per unit of effect", y = "Probability cost-effective") + theme_epi(), "Cost-effectiveness acceptability curve"),
        code = code, review = list(if (mean(de < 0) > 0.025 && mean(de > 0) > 0.025) finding("info", "The direction of the effect is uncertain", "Draws fall on both sides of no effect, so the ICER alone is hard to read. Use the probability of being cost-effective and the net benefit.")))
  })

# ---------- simulation of services and individuals ----------
DES_START <- c("leave out the first 5% (a service already running)", "count everyone (a clinic that opens empty)")
register("sim.des", "Simulate", "Discrete event simulation: a clinic queue", group = "Health services", pkgs = "simmer", data = FALSE, stochastic = TRUE,
  desc = "Patients arrive at random, wait for a free member of staff, are seen and leave. Shows waiting times, queue length and how busy staff are, so you can test staffing levels before changing them.",
  validated = "simmer (Ucar, Smeets, Azcorra). Checked against the Erlang C queueing formula for exponential arrivals and service.",
  assumptions = "Arrivals are random at a constant rate; service times vary as chosen; first come, first served; nobody leaves the queue.",
  params = list(p_num("arrival", "Arrivals per hour", 10, above = 0), p_num("service", "Mean time with staff (minutes)", 10, above = 0), p_num("servers", "Staff on duty", 2, min = 1, max = 1e6, whole = TRUE),
                p_choice("dist", "Variation in service time", c("exponential", "lognormal (CV 0.5)", "fixed")), p_num("hours", "Hours to simulate", 2000, above = 0, help = "Any length, such as 8 for one clinic day or 0.5 for half an hour."),
                p_num("runs", "Times to repeat", 1, min = 1, max = 5000, whole = TRUE, why = "Each repeat is a full simulation, and more than this adds waiting but hardly any precision.", help = "For a short run, such as one clinic day, repeat it 200 times to see the usual day and how much days differ."),
                p_choice("start", "Start of the run", DES_START), p_num("target", "Waiting time target (minutes)", 15, min = 0)),
  fn = function(p, df) {
    R <- as.integer(p$runs); most <- 5e6; expected <- p$arrival * p$hours * R
    if (expected > most) fail(sprintf("This would simulate about %s patients. More than 5 million can fill the memory of the computer. Choose fewer hours, arrivals or repeats.", format(round(expected), big.mark = ",", scientific = FALSE)))
    sv <- switch(p$dist, exponential = sprintf("rexp(1, 1 / %s)", p$service), fixed = sprintf("%s", p$service), sprintf("rlnorm(1, log(%s) - log(1.25) / 2, sqrt(log(1.25)))", p$service))
    clinic <- sprintf("simmer(\"clinic\") %%>%% add_resource(\"staff\", %d) %%>%% add_generator(\"patient\", visit, function() rexp(1, %s / 60))", as.integer(p$servers), p$arrival)
    code <- paste0(sprintf("visit <- trajectory() %%>%% seize(\"staff\", 1) %%>%% timeout(function() %s) %%>%% release(\"staff\", 1)\n", sv),
      if (R == 1) sprintf("clinic <- %s\nclinic %%>%% simmer::run(until = %s * 60) %%>%% invisible()\n", clinic, p$hours) else sprintf("clinic <- lapply(1:%d, function(i) %s %%>%%\n  simmer::run(until = %s * 60))\n", R, clinic, p$hours),
      "arr <- get_mon_arrivals(clinic, ongoing = TRUE)\narr <- arr[arr$start_time >= 0, ]   # the next patient, who had not arrived yet, does not count\narr$wait <- arr$end_time - arr$start_time - arr$activity_time   # unknown for patients who had not left by the end\nuse <- get_mon_resources(clinic)")
    e <- run_code(code); from <- if (p$start == DES_START[1]) 0.05 * p$hours * 60 else 0; to <- p$hours * 60; came <- e$arr[e$arr$start_time > from, ]; a <- came[came$finished, ]; left <- nrow(came) - nrow(a); rho <- p$arrival * p$service / 60 / p$servers
    # staff time and queue length, weighted by how long each lasted, in every run
    who <- if (is.null(e$use$replication)) rep(1L, nrow(e$use)) else e$use$replication
    per <- vapply(split(seq_len(nrow(e$use)), factor(who, seq_len(R))), function(i) { u <- e$use[i, ]; dt <- diff(pmax(c(u$time, to), from)); c(sum(u$server * dt) / (p$servers * (to - from)), sum(u$queue * dt) / (to - from)) }, c(0, 0))
    some <- nrow(a) > 0; w <- function(x) if (some) x else NA; late <- sprintf("Share waiting longer than %s minutes (%%)", p$target)
    t <- data.frame(measure = c(if (R > 1) "Patients seen in one run, on average" else "Patients seen", "Mean wait (minutes)", "Median wait", "95th percentile of wait", late, "Share who waited at all (%)", "Mean number waiting", "Staff busy (%)", if (left) if (R > 1) "Still waiting or being seen at the end of a run, on average" else "Still waiting or being seen at the end"),
                    value = c(nrow(a) / R, w(mean(a$wait)), w(stats::median(a$wait)), w(stats::quantile(a$wait, .95)), w(100 * mean(a$wait > p$target)), w(100 * mean(a$wait > 1e-9)), mean(per[2, ]), 100 * mean(per[1, ]), if (left) left / R))
    runs <- if (R > 1) { rep_of <- factor(a$replication, seq_len(R)); each <- function(f) vapply(split(a$wait, rep_of), function(x) if (length(x)) f(x) else NA_real_, 1)
      wide <- R >= 40; m <- rbind(as.numeric(table(rep_of)), each(mean), each(function(x) 100 * mean(x > p$target)), 100 * per[1, ]); s <- t(apply(m, 1, function(x) if (all(is.na(x))) rep(NA_real_, 3) else stats::quantile(x, if (wide) c(.025, .5, .975) else c(0, .5, 1), na.rm = TRUE)))
      tbl(stats::setNames(data.frame(c("Patients seen", "Mean wait (minutes)", late, "Staff busy (%)"), s), c("measure", if (wide) c("2.5th percentile", "middle run", "97.5th percentile") else c("lowest run", "middle run", "highest run"))), sprintf("How much the %d runs differ", R), if (wide) "95 of 100 runs fall between the two percentiles." else "Repeat 40 times or more for a range that holds 95% of the runs.", digits = 2) }
    few <- nrow(a) < 200; counts <- function(l) unique(floor(pretty(l)))
    res(tbl(t, "Performance", c(if (from > 0) "The first 5% of the run is left out so the empty start does not flatter the result." else "Everyone is counted from the moment the clinic opens, with nobody waiting.", if (R > 1) "Waiting times are those of all patients in all runs together."), digits = 2), runs,
        if (some) plt(ggplot2::ggplot(a, ggplot2::aes(wait)) + ggplot2::geom_histogram(bins = if (few) 20 else 40, fill = PAL[1], colour = "white") + ggplot2::geom_vline(xintercept = p$target, linetype = 2) + (if (few) ggplot2::scale_y_continuous(breaks = counts)) + ggplot2::labs(x = "Wait (minutes)", y = "Patients") + theme_epi(), "Distribution of waiting times"), code = code,
        review = list(if (!some) finding("warn", "Nobody finished a visit", sprintf("%s, so there are no waiting times to show. Simulate more hours, or repeat the run.", if (!nrow(came)) "No patient arrived in the time counted" else if (nrow(came) == 1) "One patient arrived but had not left by the end" else sprintf("%d patients arrived but none had left by the end", nrow(came))))
                      else if (few) finding("warn", "Few patients", sprintf("These results rest on %d %s, so they depend heavily on chance. %s", nrow(a), if (nrow(a) == 1) "patient" else "patients", if (R == 1) "Another period of the same length could look quite different. Repeat the run, for example 200 times, or simulate more hours." else "Repeat the run more often, or simulate more hours.")),
                      if (some && left > 0.05 * nrow(came)) finding("warn", "Some patients had not left by the end", sprintf("%.0f%% of the patients who arrived were still waiting or being seen when the run ended. Their waits are not in the results, so the real waits are probably longer than shown.", 100 * left / nrow(came))),
                      if (from > 0 && p$hours <= 24) finding("info", "Does the clinic open empty?", "The first 5% of the run is left out, which suits a service that never closes. For one clinic day that starts with nobody waiting, set \"Start of the run\" to count everyone."),
                      if (rho >= 1) finding("issue", "Demand exceeds capacity", sprintf("Arrivals need %.0f%% of staff time. The queue grows without limit, so the averages depend only on how long you simulate.", 100 * rho))
                      else if (rho > 0.85) finding("warn", "Little spare capacity", sprintf("Staff would be busy %.0f%% of the time. Above about 85%%, small rises in demand cause long waits.", 100 * rho))))
  })

micro_code <- function(p, hetero) sprintf(paste(
  "n <- %d; horizon <- %s", "# each person's relative risk of falling ill", "%s",
  "# times, from entry, to illness and to death while well (Weibull: shape, scale)", "t_ill <- rweibull(n, %s, %s / rr^(1 / %s))", "t_die_well <- rweibull(n, %s, %s)",
  "ill <- t_ill < t_die_well & t_ill < horizon", "# time from illness to death: the clock restarts at illness (semi-Markov)", "t_die_ill <- rweibull(n, %s, %s)",
  "years_well <- pmin(t_ill, t_die_well, horizon)", "years_ill <- ifelse(ill, pmin(t_die_ill, horizon - t_ill), 0)",
  "dead <- ifelse(ill, t_ill + t_die_ill < horizon, t_die_well < horizon)", "qaly <- years_well * %s + years_ill * %s", "cost <- years_well * %s + years_ill * %s", sep = "\n"),
  as.integer(p$n), p$horizon, if (hetero) sprintf("at_risk <- rbinom(n, 1, %s) == 1   # who carries the risk factor\nrr <- ifelse(at_risk, %s, 1)", p$prev, p$hr) else "rr <- rep(1, n)",
  p$shape_ill, p$scale_ill, p$shape_ill, p$shape_die, p$scale_die, p$shape_illdie, p$scale_illdie, p$u_well, p$u_ill, p$c_well, p$c_ill)
SHAPE_WHY <- "With a smaller shape almost everyone has the event at once or practically never, so the times mean nothing."
micro_params <- list(p_num("n", "People simulated", 20000, min = 1, max = 1000000, whole = TRUE, why = "Beyond that the simulation error is already very small, and every person takes memory."), p_num("horizon", "Years followed", 30, above = 0),
  p_num("shape_ill", "Time to illness: Weibull shape", 1.5, min = 0.1, why = SHAPE_WHY), p_num("scale_ill", "Time to illness: Weibull scale (years)", 40, above = 0),
  p_num("shape_die", "Time to death while well: shape", 3, min = 0.1, why = SHAPE_WHY), p_num("scale_die", "Time to death while well: scale (years)", 45, above = 0),
  p_num("shape_illdie", "Time from illness to death: shape", 1, min = 0.1, why = SHAPE_WHY), p_num("scale_illdie", "Time from illness to death: scale (years)", 6, above = 0),
  p_num("u_well", "Quality of life weight when well", 0.9, min = 0, max = 1), p_num("u_ill", "Quality of life weight when ill", 0.6, min = 0, max = 1), p_num("c_well", "Yearly cost when well", 200, min = 0), p_num("c_ill", "Yearly cost when ill", 6000, min = 0))
micro_out <- function(e, p) {
  t <- data.frame(measure = c("Ever ill (%)", "Dead by the end (%)", "Mean years well", "Mean years ill", "Mean quality-adjusted years", "Mean cost per person"), value = c(100 * mean(e$ill), 100 * mean(e$dead), mean(e$years_well), mean(e$years_ill), mean(e$qaly), mean(e$cost)),
                  `Monte Carlo SE` = c(100 * stats::sd(e$ill), 100 * stats::sd(e$dead), stats::sd(e$years_well), stats::sd(e$years_ill), stats::sd(e$qaly), stats::sd(e$cost)) / sqrt(length(e$ill)), check.names = FALSE)
  tt <- seq(0, p$horizon, length.out = 121); occ <- do.call(rbind, lapply(tt, function(s) { w <- mean(pmin(e$t_ill, e$t_die_well) > s); i <- mean(e$ill & e$t_ill <= s & e$t_ill + e$t_die_ill > s); data.frame(year = s, state = c("Well", "Ill", "Dead"), share = c(w, i, 1 - w - i)) }))
  list(t = t, plot = plt(ggplot2::ggplot(occ, ggplot2::aes(year, share, fill = factor(state, c("Dead", "Ill", "Well")))) + ggplot2::geom_area() + ggplot2::scale_fill_manual(values = c(Well = PAL[1], Ill = PAL[2], Dead = "#c9d0d8")) + ggplot2::labs(x = "Years since entry", y = "Share of people", fill = NULL) + theme_epi(), "Share of people in each state over time", w = 8))
}
register("sim.semimarkov", "Simulate", "Semi-Markov illness-death model", group = "Chronic disease and health economics", data = FALSE, stochastic = TRUE,
  desc = "People move from well to ill to dead, or straight from well to dead. Unlike a Markov model, the risk of each move can change with the time already spent in a state, such as mortality that is highest just after diagnosis.",
  validated = "Individual event times drawn with stats::rweibull. With every shape set to 1 the model is a Markov model with constant rates, and results are checked against its closed-form solution.",
  assumptions = "Weibull times in each state; the clock restarts on becoming ill; everyone starts well; no recovery.",
  params = micro_params,
  fn = function(p, df) { code <- micro_code(p, FALSE); e <- run_code(code); o <- micro_out(e, p)
    res(tbl(o$t, "Results per person", digits = 3), o$plot, code = code, review = list(finding("info", "Simulation error", "The Monte Carlo standard error shows how much the result would move if you ran it again. Increase the number of people if it is large compared with the differences you care about.")))
  })
register("sim.microsim", "Simulate", "Individual microsimulation (people who differ)", group = "Chronic disease and health economics", data = FALSE, stochastic = TRUE,
  desc = "Simulates people one by one, where some carry a risk factor that raises their chance of illness. Shows how outcomes are spread across people, not just the average, and compares those with and without the risk factor.",
  validated = "Individual event times drawn with stats::rweibull and stats::rbinom. Without the risk factor it gives the same answer as the semi-Markov model.",
  assumptions = "The risk factor multiplies the hazard of illness by a constant and does not change with time. Other assumptions as for the semi-Markov model.",
  params = c(micro_params, list(p_num("prev", "Share of people with the risk factor", 0.3, min = 0, max = 1), p_num("hr", "Hazard ratio of illness for the risk factor", 2.5, above = 0))),
  fn = function(p, df) { code <- micro_code(p, TRUE); e <- run_code(code); o <- micro_out(e, p); ex <- e$at_risk
    g <- function(k, lab) data.frame(group = lab, people = sum(k), `ever ill (%)` = 100 * mean(e$ill[k]), `mean quality-adjusted years` = mean(e$qaly[k]), `mean cost` = mean(e$cost[k]), check.names = FALSE)
    res(tbl(o$t, "Results per person", digits = 3), tbl(rbind(g(ex, "With the risk factor"), g(!ex, "Without")), "By risk factor", digits = 2), o$plot,
        plt(ggplot2::ggplot(data.frame(cost = e$cost, group = ifelse(ex, "With the risk factor", "Without")), ggplot2::aes(cost, fill = group)) + ggplot2::geom_histogram(bins = 40, position = "identity", alpha = 0.6) + ggplot2::scale_fill_manual(values = PAL[1:2]) + ggplot2::labs(x = "Cost per person", y = "People", fill = NULL) + theme_epi(), "How costs are spread across people"),
        code = code, review = list(finding("info", "Why simulate individuals", "A cohort model gives the same averages when people are alike. Individual simulation earns its keep when history or personal characteristics change later risks.")))
  })

# ---------- Bayesian disease mapping ----------
register("spatial.bym", "Spatial", "Bayesian disease mapping (smoothed relative risks)", group = "Maps", pkgs = c("CARBayes", "spdep", "sf"), stochastic = TRUE,
  desc = "Rates in small areas jump around by chance. This borrows strength from neighbouring areas to give a steadier relative risk for each, with a probability that the risk is truly raised.",
  validated = "CARBayes::S.CARleroux (Lee 2013), a conditional autoregressive Poisson model fitted by MCMC. Neighbours from shared borders (spdep::poly2nb).",
  assumptions = "Neighbouring areas have similar risk. Expected cases reflect the population at risk; without them the overall rate is applied to each population.",
  params = list(p_var("cases", "Observed cases", kind = "numeric"), p_var("geometry", "Geometry column"), p_var("expected", "Expected cases (optional)", kind = "numeric", required = FALSE), p_var("pop", "Population (used if expected cases are not given)", kind = "numeric", required = FALSE),
                p_var("covs", "Area-level covariates (optional)", multiple = TRUE, required = FALSE), p_num("samples", "MCMC samples", 20000, min = 2000, max = 500000), p_bool("force", "Show estimates even if the chains have not converged", FALSE)),
  fn = function(p, df) {
    if (!has(p$expected) && !has(p$pop)) fail("Give expected cases or a population.")
    vars <- unique(c(p$cases, p$geometry, if (has(p$expected)) p$expected else p$pop, unlist(p$covs))); cc <- cc_note(df, vars)
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nshape <- st_sf(d[, setdiff(names(d), %s), drop = FALSE], geometry = st_as_sfc(as.character(d$%s)))\nnb <- poly2nb(shape)\nW <- nb2mat(nb, style = \"B\", zero.policy = TRUE)\nd$.E <- %s\nfit <- S.CARleroux(%s ~ %s + offset(log(.E)), family = \"poisson\", data = d, W = W, burnin = %d, n.sample = %d, thin = 10, n.chains = 3, verbose = FALSE)\nrisk <- do.call(rbind, lapply(fit$samples$fitted, as.matrix)) / matrix(d$.E, nrow = nrow(do.call(rbind, lapply(fit$samples$fitted, as.matrix))), ncol = nrow(d), byrow = TRUE)",
                    qv(vars), q(p$geometry), bt(p$geometry), if (has(p$expected)) sprintf("d$%s", bt(p$expected)) else sprintf("d$%s * sum(d$%s) / sum(d$%s)", bt(p$pop), bt(p$cases), bt(p$pop)),
                    bt(p$cases), if (length(p$covs)) rhs(p$covs) else "1", as.integer(p$samples / 4), as.integer(p$samples))
    e <- run_code(code, df); if (any(rowSums(e$W) == 0)) fail("Some areas have no neighbours (islands). Remove them or join them to the mainland before mapping.")
    sm <- e$fit$summary.results; rh <- sm[, ncol(sm)]; conv <- all(rh < 1.1, na.rm = TRUE)
    if (!conv && !isTRUE(p$force)) return(res(txt(c("The chains have not converged, so the estimates are withheld.", sprintf("Largest potential scale reduction factor: %.2f (should be below 1.1).", max(rh, na.rm = TRUE)), "Increase the number of samples.")), code = code, review = list(finding("issue", "Convergence", "The MCMC chains disagree with each other."))))
    d <- e$d; d$.raw <- d[[p$cases]] / d$.E; d$.rr <- apply(e$risk, 2, stats::median); d$.lo <- apply(e$risk, 2, stats::quantile, .025); d$.hi <- apply(e$risk, 2, stats::quantile, .975); d$.pr <- colMeans(e$risk > 1)
    lab <- setdiff(names(d)[vapply(d, function(v) is.character(v) || is.factor(v), TRUE)], p$geometry)[1]
    t <- data.frame(area = if (is.na(lab)) seq_len(nrow(d)) else as.character(d[[lab]]), observed = d[[p$cases]], expected = d$.E, `raw ratio` = d$.raw, `smoothed relative risk` = d$.rr, lower = d$.lo, upper = d$.hi, `probability risk is raised` = d$.pr, check.names = FALSE)
    e$shape$.rr <- cut(d$.rr, c(0, .5, .8, .95, 1.05, 1.25, 2, Inf), dig.lab = 3)
    div <- c("#1b5fa6", "#6ea3d6", "#c3d9ee", "#eeeeee", "#f3c5b6", "#dd7a5f", "#b03a2e"); names(div) <- levels(e$shape$.rr)
    res(tbl(as.data.frame(sm[, c(1:3, ncol(sm)), drop = FALSE]) |> (\(x) cbind(parameter = rownames(x), x))(), "Model", paste0("rho near 1 means strong similarity between neighbours. The last column should be below 1.1. ", cc$note)),
        plt(ggplot2::ggplot(e$shape) + ggplot2::geom_sf(ggplot2::aes(fill = .rr), colour = "white", linewidth = 0.2) + ggplot2::scale_fill_manual(values = div, drop = FALSE) + ggplot2::labs(fill = "Smoothed relative risk") + ggplot2::coord_sf(datum = NA) + ggplot2::theme_void() + ggplot2::theme(legend.position = "bottom"), "Smoothed relative risk", w = 9, h = 5.5),
        tbl(t[order(-t$`probability risk is raised`), ][seq_len(min(15, nrow(t))), ], "Areas most likely to have raised risk", digits = 2), code = code,
        review = list(missing_finding(cc), if (!conv) finding("issue", "Convergence", "The chains have not converged. Estimates are shown because you asked, but they are not reliable."),
                      finding("info", "Smoothing can hide real spikes", "An isolated high-risk area is pulled towards its neighbours. Look at the raw ratio beside the smoothed one before dismissing it.")))
  })

# ---------- environmental mixtures ----------
register("env.mixture", "Regress", "Exposure mixtures (quantile g-computation)", group = "Environmental epidemiology", pkgs = "qgcomp",
  desc = "Estimates the effect of raising a whole set of correlated exposures together by one quantile, and how much each exposure contributes in each direction.",
  validated = "qgcomp::qgcomp.noboot (Keil et al. 2020).",
  assumptions = "Exposures act linearly and additively on the quantile scale; no unmeasured confounding of the mixture as a whole. Weights describe contributions to the model, not separate causal effects.",
  params = list(p_var("outcome", "Outcome"), p_level("event", "Category that counts as the event, for a yes/no outcome", of = "outcome"), p_var("mix", "Exposures in the mixture", kind = "numeric", multiple = TRUE), p_var("covs", "Covariates", multiple = TRUE, required = FALSE), p_num("q", "Quantiles", 4, min = 2, max = 10)),
  fn = function(p, df) {
    mx <- unlist(p$mix); if (length(mx) < 2) fail("Choose at least two exposures."); vars <- c(p$outcome, mx, unlist(p$covs)); cc <- cc_note(df, vars)
    bin <- var_kind(df[[p$outcome]]) %in% c("binary", "categorical"); ev <- if (bin) pick_level(df[[p$outcome]], p$event)
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nd$.y <- %s\nfit <- qgcomp.noboot(.y ~ %s, expnms = %s, data = d[, c(\".y\", %s)], family = %s, q = %d)\nlimits <- fit$psi + c(-1, 1) * %s * sqrt(fit$var.psi)",
                    qv(vars), if (bin) sprintf("as.integer(as.character(d$%s) == %s)", bt(p$outcome), q(ev)) else sprintf("d$%s", bt(p$outcome)), rhs(c(mx, unlist(p$covs))), qv(mx), paste(q(c(mx, unlist(p$covs))), collapse = ", "), if (bin) "binomial()" else "gaussian()", as.integer(p$q), if (bin) "qnorm(0.975)" else "qt(0.975, fit$fit$df.residual)")
    e <- run_code(code, df); f <- e$fit; few <- vapply(mx, function(v) length(unique(cut(e$d[[v]], unique(stats::quantile(e$d[[v]], seq(0, 1, length.out = as.integer(p$q) + 1))), include.lowest = TRUE))), 1L); few <- few[few < as.integer(p$q)]; tr <- if (bin) exp else identity
    t <- data.frame(effect = sprintf("%s for raising every exposure by one quantile", if (bin) sprintf("Odds ratio of %s = %s", p$outcome, ev) else "Change in the outcome"), estimate = tr(f$psi), lower = tr(e$limits[1]), upper = tr(e$limits[2]), p = f$pval[2])
    w <- rbind(if (length(f$pos.weights)) data.frame(exposure = names(f$pos.weights), direction = "raises the outcome", weight = as.numeric(f$pos.weights)), if (length(f$neg.weights)) data.frame(exposure = names(f$neg.weights), direction = "lowers the outcome", weight = as.numeric(f$neg.weights)))
    res(txt(cc$note), tbl(t, "Effect of the mixture", if (bin) "95% confidence interval from the normal distribution." else "95% confidence interval from the t distribution, which allows for a small sample."), tbl(w, "Contribution of each exposure", "Weights add to 1 within each direction."),
        plt(ggplot2::ggplot(w, ggplot2::aes(weight * ifelse(direction == "raises the outcome", 1, -1), stats::reorder(exposure, weight * ifelse(direction == "raises the outcome", 1, -1)), fill = direction)) + ggplot2::geom_col(width = 0.7) + ggplot2::scale_fill_manual(values = c("raises the outcome" = PAL[2], "lowers the outcome" = PAL[1])) + ggplot2::labs(x = "Weight (negative = lowers the outcome)", y = NULL, fill = NULL) + theme_epi(), "Weights"),
        code = code, review = list(missing_finding(cc), if (length(few)) finding("warn", "Many equal values in an exposure", sprintf("Tied values, such as results below the detection limit, leave fewer than %d groups for: %s. One step then means something different for these exposures, so the joint effect and the weights are hard to read. Use fewer quantiles, or leave these exposures out.", as.integer(p$q), paste(sprintf("%s (%d)", names(few), few), collapse = ", ")))))
  })

# ---------- social epidemiology ----------
register("equity.decomp", "Burden", "Decomposition of a gap between two groups", group = "Health equity", pkgs = "oaxaca", stochastic = TRUE,
  desc = "Splits the difference in an outcome between two groups into the part explained by differences in their characteristics and the part that remains (Blinder-Oaxaca).",
  validated = "oaxaca (Hlavac): twofold decomposition with pooled reference coefficients, from a model with a term for the group (Jann 2008; Fortin 2008) or without one (Neumark 1988). Bootstrap standard errors.",
  assumptions = "A linear model for the outcome. The unexplained part mixes different returns to characteristics with anything not measured, so it is not a measure of discrimination by itself.",
  params = list(p_var("outcome", "Outcome", kind = "numeric"), p_var("group", "Group (two categories)"), p_level("ref", "Group with the higher expected outcome", of = "group"), p_var("preds", "Characteristics", multiple = TRUE),
                p_choice("pooled", "Effects of the characteristics taken from", c("both groups together, allowing for the group", "both groups together, ignoring the group (Neumark)"), help = "Ignoring the group lets the characteristics take credit for part of the unexplained gap, which makes the explained part too large."), p_num("R", "Bootstrap replicates", 200, min = 50, max = 2000)),
  fn = function(p, df) {
    vars <- c(p$outcome, p$group, unlist(p$preds)); cc <- cc_note(df, vars); rf <- pick_level(df[[p$group]], p$ref)
    if (length(unique(stats::na.omit(df[[p$group]]))) != 2) fail("The group variable must have exactly two categories.")
    code <- sprintf("d <- droplevels(df[complete.cases(df[, %s, drop = FALSE]), ])\nd$.b <- as.integer(as.character(d$%s) != %s)\nX <- as.data.frame(model.matrix(~ %s, d))[, -1, drop = FALSE]; names(X) <- make.names(names(X))\ndd <- cbind(.y = d$%s, .b = d$.b, X)\nfit <- oaxaca(as.formula(paste(\".y ~\", paste(names(X), collapse = \" + \"), \"| .b\")), data = dd, R = %d)",
                    qv(vars), bt(p$group), q(rf), rhs(p$preds), bt(p$outcome), as.integer(p$R))
    e <- run_code(code, df); f <- e$fit; ov <- f$twofold$overall; gw <- if (grepl("Neumark", p$pooled)) -1 else -2; r <- ov[ov[, "group.weight"] == gw, ]; gap <- f$y$y.diff; share <- function(x) if (abs(gap) < 1e-9 * max(abs(f$y$y.A), abs(f$y$y.B), 1e-300)) NA else 100 * x / gap
    t <- data.frame(part = c("Gap in the mean outcome", "Explained by the characteristics", "Unexplained"), estimate = c(gap, r["coef(explained)"], r["coef(unexplained)"]), SE = c(NA, r["se(explained)"], r["se(unexplained)"]), `share of the gap (%)` = c(share(gap), share(r["coef(explained)"]), share(r["coef(unexplained)"])), check.names = FALSE)
    v <- f$twofold$variables; v <- v[[which(vapply(v, function(m) m[1, "group.weight"] == gw, TRUE))[1]]]; vt <- data.frame(characteristic = rownames(v), explained = v[, "coef(explained)"], SE = v[, "se(explained)"]); vt <- vt[vt$characteristic != "(Intercept)", ]
    res(txt(c(cc$note, sprintf("Gap = mean in %s minus mean in the other group (%s minus %s).", rf, fmt_n(f$y$y.A), fmt_n(f$y$y.B)))), tbl(t, "Decomposition", sprintf("Effects of the characteristics come from %s.", p$pooled)), tbl(vt, "What each characteristic explains"), code = code,
        review = list(missing_finding(cc), finding("info", "Reading the unexplained part", "It is what the measured characteristics do not account for. Unmeasured characteristics end up here too.")))
  })

register("equity.maihda", "Burden", "Intersectional analysis (MAIHDA)", group = "Health equity", pkgs = "lme4",
  desc = "Looks at people grouped by every combination of social categories, such as sex by ethnicity by income. Shows how much of the variation in the outcome lies between these groups, and which groups do better or worse than their separate categories would predict.",
  validated = "Multilevel analysis of individual heterogeneity and discriminatory accuracy (Evans et al. 2018; Merlo 2018), fitted with lme4::lmer or glmer.",
  assumptions = "Intersections with few people are pulled towards the average, which protects against chance findings but can hide real ones.",
  params = list(p_var("outcome", "Outcome"), p_level("event", "Category that counts as the event, for a yes/no outcome", of = "outcome"), p_var("dims", "Social categories to combine", kind = "categorical", multiple = TRUE), p_var("covs", "Other covariates (optional)", multiple = TRUE, required = FALSE)),
  fn = function(p, df) {
    dm <- unlist(p$dims); if (length(dm) < 2) fail("Choose at least two social categories."); vars <- c(p$outcome, dm, unlist(p$covs)); cc <- cc_note(df, vars)
    bin <- var_kind(df[[p$outcome]]) %in% c("binary", "categorical"); ev <- if (bin) pick_level(df[[p$outcome]], p$event); f <- if (bin) "glmer" else "lmer"; fam <- if (bin) ", family = binomial()" else ""
    adj <- if (length(p$covs)) paste0(rhs(p$covs), " + ") else ""
    code <- sprintf("d <- df[complete.cases(df[, %s, drop = FALSE]), ]\nd$.y <- %s\nd$.stratum <- interaction(d[, %s], sep = \" / \", drop = TRUE)\nnull <- %s(.y ~ %s(1 | .stratum), data = d%s)\nmain <- %s(.y ~ %s%s + (1 | .stratum), data = d%s)",
                    qv(vars), if (bin) sprintf("as.integer(as.character(d$%s) == %s)", bt(p$outcome), q(ev)) else sprintf("d$%s", bt(p$outcome)), qv(dm), f, adj, fam, f, adj, rhs(dm), fam)
    e <- run_code(code, df); vp <- function(m) { v <- as.data.frame(lme4::VarCorr(m)); b <- v$vcov[1]; w <- if (bin) pi^2 / 3 else v$vcov[nrow(v)]; c(b, b / (b + w)) }
    v0 <- vp(e$null); v1 <- vp(e$main); re <- lme4::ranef(e$main, condVar = TRUE)$.stratum; se <- sqrt(as.numeric(attr(re, "postVar")))
    st <- data.frame(intersection = rownames(re), people = as.integer(table(e$d$.stratum)[rownames(re)]), `mean outcome` = as.numeric(tapply(e$d$.y, e$d$.stratum, mean)[rownames(re)]), `difference from what the separate categories predict` = re[, 1], lower = re[, 1] - 1.96 * se, upper = re[, 1] + 1.96 * se, check.names = FALSE)
    st <- st[order(-st[[4]]), ]
    res(txt(cc$note), tbl(data.frame(quantity = c("Intersections", "Share of variation between intersections, before (VPC, %)", "After accounting for the separate categories (%)", "Share of the between-intersection variation explained by the separate categories (%)"),
                                     value = c(nrow(re), 100 * v0[2], 100 * v1[2], 100 * (1 - v1[1] / v0[1]))), "How much lies between intersections", digits = 2),
        tbl(st, "Intersections", if (bin) sprintf("The outcome is %s = %s, so the mean is the share of people with it. Differences are on the log odds scale: above zero means more of it than the separate categories predict.", p$outcome, ev) else NULL),
        plt(ggplot2::ggplot(transform(st, .d = st[[4]]), ggplot2::aes(.d, stats::reorder(intersection, .d))) + ggplot2::geom_vline(xintercept = 0, linetype = 2) + ggplot2::geom_linerange(ggplot2::aes(xmin = lower, xmax = upper), colour = PAL[1]) + ggplot2::geom_point(colour = PAL[1], size = 2) + ggplot2::labs(x = "Difference from the additive prediction", y = NULL) + theme_epi(), "Intersectional effects", h = max(3.5, 0.25 * nrow(st) + 1.5)),
        code = code, review = list(missing_finding(cc), if (any(st$people < 10)) finding("info", "Small intersections", "Some intersections hold fewer than 10 people; their estimates are pulled strongly towards zero."),
                                    if (lme4::isSingular(e$main)) finding("info", "No intersectional variation left", "After the separate categories are accounted for, the variation left between intersections is estimated at zero: no departure from separate, additive effects was detected. In a small study a real departure can be missed.")))
  })

# ---------- robustness ----------
register("bias.speccurve", "Bias", "Specification curve", group = "Robustness", pkgs = "specr",
  desc = "Fits the model under every combination of the reasonable analysis choices you list, such as which covariates to adjust for, and shows the whole range of estimates. Guards against reporting only the specification that worked.",
  validated = "specr (Masur, Scharkow), after Simonsohn, Simmons and Nelson (2020).",
  assumptions = "Every specification included is one you would have been willing to defend beforehand. Specifications that adjust for mediators or colliders do not belong in the set.",
  params = list(p_var("outcome", "Outcome(s)", kind = "numeric", multiple = TRUE), p_var("exposure", "Exposure(s)", multiple = TRUE), p_var("controls", "Covariates that could be adjusted for", multiple = TRUE), p_var("subset", "Also run within the categories of (optional)", kind = "categorical", required = FALSE)),
  fn = function(p, df) {
    ct <- unlist(p$controls); if (length(ct) > 8) fail("With more than 8 optional covariates there are too many combinations. Choose 8 or fewer."); vars <- c(unlist(p$outcome), unlist(p$exposure), ct, p$subset)
    xs <- unlist(p$exposure); conv <- ""; dir <- character()
    for (x in xs) if (!is.numeric(df[[x]])) { lv <- levels(factor(df[[x]])); if (length(lv) != 2) fail("An exposure that is not a number must have exactly two categories: ", x)
      on <- if (setequal(trimws(lv), c("1", "2"))) lv[2] else pick_level(df[[x]]); off <- setdiff(lv, on); dir <- c(dir, sprintf("For %s, the estimate is the mean outcome in %s minus the mean in %s.", x, on, off))
      conv <- paste0(conv, sprintf("\nd$%s <- as.numeric(d$%s == %s)  # 1 = %s, 0 = %s", bt(x), bt(x), q(on), on, off)) }
    code <- sprintf("d <- as.data.frame(df[complete.cases(df[, %s, drop = FALSE]), ])%s\nspecs <- setup(data = d, y = %s, x = %s, model = \"lm\", controls = %s%s, simplify = FALSE)\nfit <- specr(specs)\nout <- as.data.frame(fit$data)",
                    qv(vars), conv, qv(unlist(p$outcome)), qv(unlist(p$exposure)), qv(ct), if (has(p$subset)) sprintf(", subsets = list(%s = unique(d$%s))", bt(p$subset), bt(p$subset)) else "")
    e <- run_code(code, df); o <- e$out; o <- o[order(o$estimate), ]; o$rank <- seq_len(nrow(o)); o$sig <- ifelse(o$conf.low > 0 | o$conf.high < 0, "interval excludes zero", "interval includes zero")
    t <- data.frame(quantity = c("Specifications", "Median estimate", "Smallest", "Largest", "Share with an interval excluding zero (%)", "Share with the same sign as the median (%)"),
                    value = c(nrow(o), stats::median(o$estimate), min(o$estimate), max(o$estimate), 100 * mean(o$sig == "interval excludes zero"), 100 * mean(sign(o$estimate) == sign(stats::median(o$estimate)))))
    show <- o[unique(round(seq(1, nrow(o), length.out = min(12, nrow(o))))), ]
    show <- data.frame(rank = show$rank, exposure = show$x, outcome = show$y, `adjusted for` = show$controls, people = if (has(p$subset)) ifelse(show$subsets == "all", "everyone", paste(p$subset, "=", show$subsets)) else "everyone", estimate = show$estimate, lower = show$conf.low, upper = show$conf.high, check.names = FALSE); if (!has(p$subset)) show$people <- NULL
    how <- paste(c(dir, if (length(dir) < length(xs)) "For an exposure measured as a number, the estimate is the change in the mean outcome for one unit more."), collapse = " "); mixed <- c(if (length(unlist(p$outcome)) > 1) "outcome", if (length(xs) > 1) "exposure")
    res(tbl(t, "Across all specifications", how),
        plt(ggplot2::ggplot(o, ggplot2::aes(rank, estimate, colour = sig)) + ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_linerange(ggplot2::aes(ymin = conf.low, ymax = conf.high), alpha = 0.5) + ggplot2::geom_point(size = 1) + ggplot2::scale_colour_manual(values = c("interval excludes zero" = PAL[1], "interval includes zero" = "#9aa3ad")) + ggplot2::labs(x = "Specifications, ordered by estimate", y = "Estimate", colour = NULL) + theme_epi(), "Specification curve", w = 8),
        tbl(show, "A spread of the specifications, lowest to highest", how), code = code,
        review = list(if (length(mixed)) finding("warn", "Different quantities in one curve", sprintf("You chose more than one %s. If they are measured in different units, or are not versions of the same thing, the median and the order of the estimates mean little. Run them one at a time.", paste(mixed, collapse = " and more than one "))),
                      if (min(o$estimate) < 0 && max(o$estimate) > 0) finding("warn", "The sign depends on the specification", "Some defensible analyses give a positive estimate and others a negative one. The conclusion is not robust to analysis choices.")))
  })

register("bias.mnar", "Bias", "Sensitivity to missing data not at random", group = "Robustness", pkgs = "mice", stochastic = TRUE,
  desc = "Multiple imputation assumes missing values resemble observed ones once other variables are accounted for. This asks what happens if the missing values are in truth higher or lower by a chosen amount, and shows how the result moves.",
  validated = "Delta adjustment with mice (van Buuren 2018, section 3.8): imputed values of one variable are shifted by delta, then models are pooled with Rubin's rules.",
  assumptions = "The shift is the same for everyone with a missing value. Choose deltas that span what you consider plausible; a result that holds across them is robust to this departure.",
  params = list(p_var("outcome", "Outcome", kind = "numeric"), p_var("preds", "Predictors", multiple = TRUE), p_var("shift", "Variable whose missing values may differ", kind = "numeric"), p_text("deltas", "Shifts to try, in the variable's units", "-10, -5, 0, 5, 10", required = TRUE), p_num("m", "Imputations", 20, min = 5, max = 100)),
  fn = function(p, df) {
    vars <- unique(c(p$outcome, unlist(p$preds), p$shift)); dl <- nums(p$deltas); if (!anyNA(df[[p$shift]])) fail("That variable has no missing values.")
    code <- sprintf("d <- df[, %s]\nd[] <- lapply(d, function(x) if (is.character(x)) factor(x) else x)   # text is left out of the imputation, categories are not\ndeltas <- c(%s)\nini <- mice(d, maxit = 0, printFlag = FALSE)\nresults <- lapply(deltas, function(delta) {\n  post <- ini$post\n  post[%s] <- paste(\"imp[[j]][, i] <- imp[[j]][, i] +\", delta)\n  imp <- mice(d, m = %d, post = post, printFlag = FALSE, seed = 1)\n  summary(pool(with(imp, lm(%s ~ %s))), conf.int = TRUE)\n})",
                    qv(vars), paste(dl, collapse = ", "), q(p$shift), as.integer(p$m), bt(p$outcome), rhs(p$preds))
    e <- run_code(code, df); t <- do.call(rbind, lapply(seq_along(dl), function(i) { s <- e$results[[i]]; s <- s[s$term != "(Intercept)", ]; data.frame(shift = dl[i], term = as.character(s$term), estimate = s$estimate, lower = s[[grep("^2.5|conf.low", names(s))[1]]], upper = s[[grep("^97.5|conf.high", names(s))[1]]], p = s$p.value) }))
    res(txt(sprintf("%d of %d values of %s are missing (%.1f%%).", sum(is.na(df[[p$shift]])), nrow(df), p$shift, 100 * mean(is.na(df[[p$shift]])))), tbl(t, "Pooled estimates under each shift", paste0(if (any(dl == 0)) "Shift 0 is ordinary multiple imputation (missing at random). ", sprintf("All %d rows are used.", nrow(df)))),
        plt(ggplot2::ggplot(t, ggplot2::aes(shift, estimate)) + ggplot2::geom_hline(yintercept = 0, linetype = 2) + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = PAL[1], alpha = 0.2) + ggplot2::geom_line(colour = PAL[1]) + ggplot2::geom_point(colour = PAL[1]) + ggplot2::facet_wrap(~term, scales = "free_y") + ggplot2::labs(x = sprintf("Shift applied to imputed %s", p$shift), y = "Estimate") + theme_epi(), "How the estimates move", w = 8),
        code = code, review = list(finding("info", "Missing values were imputed", sprintf("All %d rows are used. %d of them had at least one missing value, which was filled in %d times.", nrow(df), sum(!stats::complete.cases(df[, vars])), as.integer(p$m))), finding("info", "Tipping point", "Look for the shift at which your conclusion would change, then ask whether a departure that large is believable.")))
  })

# ---------- reproductive ----------
rate_ci <- function(x, n, per) { ci <- t(vapply(seq_along(x), function(i) stats::poisson.test(round(x[i]), n[i])$conf.int, c(0, 0))); data.frame(rate = per * x / n, lower = per * ci[, 1], upper = per * ci[, 2]) }
register("repro.fertility", "Burden", "Fertility rates", group = "Reproductive epidemiology", data = TRUE,
  desc = "Age-specific fertility rates, the total fertility rate, the general fertility rate and the mean age at childbearing, from births and women by age group.",
  validated = "Standard demographic definitions (Preston, Heuveline, Guillot 2001). Exact Poisson intervals from stats::poisson.test.",
  formula = "TFR = width of age group x sum of age-specific rates",
  assumptions = "A period measure: the total fertility rate is the number of children a woman would have if she lived through today's rates at every age.",
  params = list(p_var("age", "Age at the start of each age group", kind = "numeric"), p_var("births", "Live births to women in the age group", kind = "numeric"), p_var("women", "Women in the age group (person-years)", kind = "numeric"), p_num("width", "Width of the age groups in years", 5, min = 1, max = 10)),
  fn = function(p, df) {
    gaps <- colSums(is.na(df[, c(p$age, p$births, p$women)])); a <- sort(df[[p$age]])
    if (any(gaps > 0)) fail("The total fertility rate adds up every age, so no value may be missing. Fill the gaps in ", paste(names(gaps)[gaps > 0], collapse = ", "), ".")
    if (any(df[[p$births]] < 0) || any(df[[p$women]] <= 0)) fail("Births cannot be negative and every age group needs a number of women above zero.")
    if (sum(df[[p$births]]) == 0) fail("There are no births in the data.")
    if (anyDuplicated(a)) fail("Age ", a[duplicated(a)][1], " appears more than once. Keep the rows of one place and year, or add those rows together first.")
    if (any(abs(diff(a) - p$width) > 1e-9)) fail("The ages are not all ", p$width, " years apart. Set the width of the age groups to match the data, and add any age group that is missing.")
    code <- sprintf("d <- df[order(df$%s), ]\nasfr <- d$%s / d$%s\ntfr <- %s * sum(asfr)\ngfr <- 1000 * sum(d$%s) / sum(d$%s)\nmean_age <- sum((d$%s + %s / 2) * asfr) / sum(asfr)\n# standard error of the TFR, treating births as Poisson counts\ntfr_se <- %s * sqrt(sum(d$%s / d$%s^2))",
                    bt(p$age), bt(p$births), bt(p$women), p$width, bt(p$births), bt(p$women), bt(p$age), p$width, p$width, bt(p$births), bt(p$women))
    e <- run_code(code, df); d <- e$d; ci <- rate_ci(d[[p$births]], d[[p$women]], 1000)
    t <- data.frame(`age group from` = d[[p$age]], births = d[[p$births]], women = d[[p$women]], `births per 1,000 women` = ci$rate, lower = ci$lower, upper = ci$upper, check.names = FALSE)
    res(tbl(data.frame(measure = c("Total fertility rate (children per woman)", "95% interval, lower", "upper", "General fertility rate (births per 1,000 women in these ages)", "Mean age at childbearing"), value = c(e$tfr, max(0, e$tfr - 1.96 * e$tfr_se), e$tfr + 1.96 * e$tfr_se, e$gfr, e$mean_age)), "Summary", digits = 2), tbl(t, "Age-specific fertility rates", digits = 1),
        plt(ggplot2::ggplot(t, ggplot2::aes(`age group from` + p$width / 2, `births per 1,000 women`)) + ggplot2::geom_line(colour = PAL[1], linewidth = 0.8) + ggplot2::geom_point(colour = PAL[1]) + ggplot2::labs(x = "Age", y = "Births per 1,000 women") + theme_epi(), "Age-specific fertility"), code = code)
  })

register("repro.perinatal", "Burden", "Maternal and perinatal mortality measures", group = "Reproductive epidemiology", data = FALSE,
  desc = "Stillbirth, perinatal, neonatal and infant mortality rates and the maternal mortality ratio, each with its correct denominator and a confidence interval.",
  validated = "WHO definitions (ICD-10 volume 2). Exact Poisson intervals from stats::poisson.test.",
  assumptions = "Counts refer to the same population and period. Stillbirth and perinatal rates use total births; neonatal, infant and maternal measures use live births.",
  params = list(p_num("live", "Live births", 12000, min = 1), p_num("still", "Stillbirths", 96, min = 0), p_num("early", "Deaths in the first week of life", 60, min = 0), p_num("late", "Deaths from day 7 to day 27", 18, min = 0),
                p_num("post", "Deaths from day 28 to one year", 40, min = 0), p_num("maternal", "Maternal deaths", 3, min = 0)),
  fn = function(p, df) {
    if (p$early + p$late + p$post > p$live) fail("There are more deaths in the first year than live births. Check the counts.")
    code <- sprintf("live <- %s; still <- %s; early <- %s; late <- %s; post <- %s; maternal <- %s\ntotal <- live + still\nmeasures <- data.frame(\n  measure = c(\"Stillbirth rate per 1,000 total births\", \"Perinatal mortality rate per 1,000 total births\", \"Early neonatal mortality rate per 1,000 live births\", \"Neonatal mortality rate per 1,000 live births\", \"Post-neonatal mortality rate per 1,000 live births\", \"Infant mortality rate per 1,000 live births\", \"Maternal mortality ratio per 100,000 live births\"),\n  events = c(still, still + early, early, early + late, post, early + late + post, maternal),\n  denominator = c(total, total, live, live, live, live, live),\n  per = c(1000, 1000, 1000, 1000, 1000, 1000, 100000))",
                    p$live, p$still, p$early, p$late, p$post, p$maternal)
    e <- run_code(code); m <- e$measures; ci <- do.call(rbind, lapply(seq_len(nrow(m)), function(i) rate_ci(m$events[i], m$denominator[i], m$per[i])))
    res(tbl(cbind(m[, 1:3], ci), "Measures", digits = 2), code = code, review = list(if (p$maternal < 10) finding("info", "Few maternal deaths", "With fewer than 10 maternal deaths the ratio is very imprecise; combine several years.")))
  })

# ---------- screening ----------
register("screen.eval", "Clinical", "Screening programme evaluation", group = "Screening", pkgs = "binom", data = FALSE,
  desc = "Performance of a screening round from its counts: recall rate, detection rate, positive predictive value, interval cancer rate, and programme sensitivity by two methods.",
  validated = "European guidelines for quality assurance in cancer screening. Exact binomial intervals from binom::binom.confint.",
  formula = "sensitivity (detection method) = screen-detected / (screen-detected + interval cancers);  sensitivity (incidence method) = 1 - interval cancer rate / expected incidence without screening",
  assumptions = "Interval cancers are completely ascertained, usually by linkage to a cancer registry. The detection method overstates sensitivity because some screen-detected cancers would never have surfaced (overdiagnosis).",
  params = list(p_num("screened", "People screened", 50000, min = 1), p_num("recalled", "Recalled for assessment", 2000, min = 0), p_num("detected", "Cancers detected by screening", 300, min = 0), p_num("interval", "Interval cancers (found between screens)", 90, min = 0),
                p_num("years", "Years between screens", 2, min = 0.1), p_num("background", "Expected yearly incidence without screening, per 1,000 (optional)", required = FALSE, min = 0), p_num("cost_test", "Cost of one screening test (optional)", required = FALSE, min = 0), p_num("cost_recall", "Cost of one assessment (optional)", required = FALSE, min = 0)),
  fn = function(p, df) {
    if (p$recalled > p$screened || p$detected > p$recalled) fail("Recalled cannot exceed screened, and detected cannot exceed recalled.")
    if (has(p$background) && p$background <= 0) fail("The expected incidence without screening must be above zero. Leave it empty if you do not know it.")
    code <- sprintf("screened <- %s; recalled <- %s; detected <- %s; interval <- %s; years <- %s\nci <- function(x, n) binom.confint(x, n, methods = \"exact\")[, c(\"mean\", \"lower\", \"upper\")]\nrecall <- ci(recalled, screened)\ndetection <- ci(detected, screened)\nppv <- ci(detected, recalled)\nsens_detection <- ci(detected, detected + interval)\ninterval_rate <- 1000 * interval / ((screened - detected) * years)%s",
                    p$screened, p$recalled, p$detected, p$interval, p$years, if (has(p$background)) sprintf("\nsens_incidence <- 1 - interval_rate / %s", p$background) else "")
    e <- run_code(code); over <- has(p$background) && e$sens_incidence < 0; row <- function(lab, x, k = 100) { x[is.na(x$mean), ] <- NA; data.frame(measure = lab, value = k * x$mean, lower = k * x$lower, upper = k * x$upper) }
    t <- rbind(row("Recall rate (%)", e$recall), row("Cancer detection rate per 1,000 screened", e$detection, 1000), row("Positive predictive value of recall (%)", e$ppv), row("Programme sensitivity, detection method (%)", e$sens_detection),
               data.frame(measure = "Interval cancer rate per 1,000 person-years", value = e$interval_rate, lower = NA, upper = NA), if (has(p$background)) data.frame(measure = "Programme sensitivity, incidence method (%)", value = if (over) NA else 100 * e$sens_incidence, lower = NA, upper = NA))
    res(tbl(t, "Programme performance", digits = 2), tbl(data.frame(quantity = c("False positive recalls", "Recalls per cancer detected"), value = c(p$recalled - p$detected, p$recalled / max(p$detected, 1))), "Burden of recall", digits = 1),
        if (has(p$cost_test)) { each <- p$cost_test + (p$recalled / p$screened) * (p$cost_recall %||% 0); tbl(data.frame(quantity = c("Whole round", "Each person screened", "Each cancer found"), cost = c(each * p$screened, each, if (p$detected > 0) each * p$screened / p$detected else NA)), "Costs", "Tests and assessments only, without treatment, invitations and the time of the people screened.", digits = 2) }, code = code,
        review = list(if (over) finding("issue", "More interval cancers than expected", "The interval cancer rate is above the incidence you expect without screening, so the incidence method gives no sensitivity. Check the expected incidence and its unit: it is per 1,000 people per year."), finding("info", "Detection is not benefit", "A high detection rate does not show that screening saves lives: lead time, length bias and overdiagnosis all raise detection without changing mortality. Benefit needs a mortality comparison.")))
  })

# ---------- occupational ----------
register("occ.cohort", "Regress", "Occupational cohort: cumulative exposure and risk", group = "Occupational epidemiology", pkgs = "survival",
  desc = "From job histories, builds each worker's cumulative exposure year by year, with a lag, and relates it to the rate of disease. One row per job held, with the worker's follow-up repeated on each row.",
  validated = "Person-time split by year with survival::survSplit; rates modelled with Poisson regression (stats::glm), the standard analysis of occupational cohorts (Checkoway, Pearce, Kriebel 2004).",
  assumptions = "Exposure intensity is constant within a job. The lag discounts recent exposure that could not yet have caused disease. The healthy worker survivor effect can bias dose-response downwards.",
  params = list(p_var("id", "Worker identifier"), p_var("job_start", "Year the job started", kind = "numeric"), p_var("job_end", "Year the job ended", kind = "numeric"), p_var("intensity", "Exposure intensity in the job (per year)", kind = "numeric"),
                p_var("entry", "Year follow-up started", kind = "numeric"), p_var("exit", "Year follow-up ended", kind = "numeric"), p_var("event", "Disease at the end of follow-up (0/1)", kind = "numeric"),
                p_var("birth", "Year of birth (optional, to adjust for age)", kind = "numeric", required = FALSE), p_num("lag", "Lag (years)", 10, min = 0, max = 50), p_text("cuts", "Cut points for cumulative exposure categories", "0, 10, 50", required = TRUE)),
  fn = function(p, df) {
    ct <- nums(p$cuts); vars <- c(p$id, p$job_start, p$job_end, p$intensity, p$entry, p$exit, p$event, p$birth); ag_ <- has(p$birth); full <- df[stats::complete.cases(df[, vars]), ]
    if (!all(stats::na.omit(df[[p$event]]) %in% 0:1)) fail(p$event, " must be coded 0 and 1.")
    if (anyDuplicated(unique(df[!is.na(df[[p$id]]), c(p$id, p$entry, p$exit, p$event, p$birth)])[[p$id]])) fail("Some workers have different follow-up, disease or birth values on their rows. These describe the worker and not the job, so repeat the same values on every row of a worker.")
    if (any(full[[p$exit]] <= full[[p$entry]])) fail("Follow-up must end after it starts. Check the rows where ", p$exit, " is not greater than ", p$entry, ".")
    if (any(full[[p$job_end]] < full[[p$job_start]])) fail("A job cannot end before it starts. Check the rows where ", p$job_end, " is smaller than ", p$job_start, ".")
    part <- unique(df[[p$id]][!stats::complete.cases(df[, vars])]); if (all(df[[p$id]] %in% part)) fail("Every worker has a missing value in at least one row, so nothing is left to analyse. Fill the gaps in the job histories."); part <- length(stats::na.omit(part)); nobody <- sum(is.na(df[[p$id]]))
    code <- sprintf("# a worker with a gap in any job row is left out, since the exposure would come out too low\ngap <- !complete.cases(df[, %s])\njobs <- df[!gap & !df$%s %%in%% df$%s[gap], ]\npeople <- jobs[!duplicated(jobs$%s), c(%s)]; names(people) <- c(\"id\", \"entry\", \"exit\", \"event\"%s)\n# one row per worker per year of follow-up\npy <- survSplit(Surv(entry, exit, event) ~ id%s, data = people, cut = seq(floor(min(people$entry)), ceiling(max(people$exit))), start = \"t0\", end = \"t1\")\n# cumulative exposure accrued up to (start of the year minus the lag)\npy$cumexp <- mapply(function(i, t) { j <- jobs[jobs$%s == i, ]; sum(pmax(0, pmin(j$%s, t - %s) - j$%s) * j$%s) }, py$id, py$t0)\npy$years <- py$t1 - py$t0\npy$category <- cut(py$cumexp, c(-Inf, %s, Inf), right = TRUE)\n%sfit <- glm(event ~ category%s + offset(log(years)), family = poisson(), data = py)\ntrend <- glm(event ~ cumexp%s + offset(log(years)), family = poisson(), data = py)",
                    qv(vars), bt(p$id), bt(p$id), bt(p$id), paste(q(c(p$id, p$entry, p$exit, p$event, p$birth)), collapse = ", "), if (ag_) ", \"birth\"" else "", if (ag_) " + birth" else "", bt(p$id), bt(p$job_end), p$lag, bt(p$job_start), bt(p$intensity), paste(ct, collapse = ", "),
                    if (ag_) "py$age <- py$t0 - py$birth\n" else "", if (ag_) " + age + I(age^2)" else "", if (ag_) " + age + I(age^2)" else "")
    e <- run_code(code, df); py <- e$py; ag <- stats::aggregate(cbind(cases = py$event, years = py$years) ~ category, py, sum); co <- summary(e$fit)$coefficients; co <- co[grepl("^category|Intercept", rownames(co)), , drop = FALSE]
    ag$`rate per 1,000 person-years` <- 1000 * ag$cases / ag$years; rr <- c(1, exp(co[-1, 1])); ag$`rate ratio` <- NA; ag$lower <- NA; ag$upper <- NA; k <- match(sub("^category", "", rownames(co)[-1]), as.character(ag$category))
    ag$`rate ratio`[1] <- 1; ag$`rate ratio`[k] <- exp(co[-1, 1]); ag$lower[k] <- exp(co[-1, 1] - 1.96 * co[-1, 2]); ag$upper[k] <- exp(co[-1, 1] + 1.96 * co[-1, 2]); names(ag)[1] <- "cumulative exposure"
    tc <- summary(e$trend)$coefficients["cumexp", ]
    res(tbl(ag, sprintf("Rates by cumulative exposure, lagged %s years", p$lag), digits = 2),
        tbl(data.frame(quantity = c("Rate ratio per unit of cumulative exposure", "lower", "upper", "p for trend", "Workers", "Person-years", "Cases"), value = c(exp(tc[1]), exp(tc[1] - 1.96 * tc[2]), exp(tc[1] + 1.96 * tc[2]), tc[4], length(unique(py$id)), sum(py$years), sum(py$event))), "Trend and totals", digits = 4), code = code,
        review = list(if (part || nobody) finding(if (part > 0.1 * length(unique(df[[p$id]]))) "warn" else "info", "Workers left out for missing values", paste0(sprintf("%d of %d workers left out completely, because a value is missing in at least one of their rows. Dropping only the row would keep the worker but lose part of the exposure.", part, length(unique(stats::na.omit(df[[p$id]])))), if (nobody) sprintf(" Rows without a worker identifier, also left out: %d.", nobody))),
                      if (any(ag$cases < 5)) finding("warn", "Few cases in a category", "A category has fewer than 5 cases; its rate ratio is unstable. Use wider categories."),
                      if (!ag_) finding("warn", "Not adjusted for age", "Rates of most diseases rise steeply with age, and so does cumulative exposure. Give the year of birth so the model can adjust for age before you interpret the trend.")))
  })
