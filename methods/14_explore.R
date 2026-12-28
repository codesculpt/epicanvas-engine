# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# The report side of the case explorer. It counts one view of a line list: a period, the chosen tags, and the areas.

explore_params <- function() list(
  p_var("date", "Date of each case", kind = "date"),
  p_text("groups", "Where the tags come from", required = TRUE, long = TRUE, help = "One line per group, such as   Symptoms: fever, cough [yes]   or   Pathogen: pathogen [each value]   or   Age: age [bands 1, 5, 18, 65]   or   Complaint: complaint [list ;]"),
  p_var("area", "Area of each case (optional)", required = FALSE), p_var("id", "Case ID, if a case has several rows (optional)", required = FALSE),
  p_text("end", "Last day of the period (blank for the last day in the data)", help = "Write it as 2026-03-31."), p_num("days", "Days in the period", 28, min = 1, max = 36600),
  p_choice("step", "Count cases per", c("week", "day")),
  p_text("pick", "Chosen tags, one per line (optional)", long = TRUE, help = "Write each as   Pathogen: RSV"), p_choice("match", "Cases must have", c("all chosen tags", "any chosen tag")),
  p_text("areas", "Only these areas, one per line (optional)", long = TRUE),
  modifyList(p_dataset("map", "Map with the area outlines (optional)"), list(required = FALSE)), p_text("map_name", "Column of the map that names the areas"), p_text("map_pop", "Column of the map with the population (optional)"),
  p_var("lon", "Longitude, if there is no area column (optional)", kind = "numeric", required = FALSE), p_var("lat", "Latitude, if there is no area column (optional)", kind = "numeric", required = FALSE),
  p_choice("shade", "Shade the map by", c("cases per 100,000", "smoothed cases per 100,000", "share of all cases in the area", "number of cases"), help = "Rates need the population. Smoothing pulls rates of small areas towards the overall rate (empirical Bayes)."),
  p_choice("link", "Links between tags", c("same cases (correlation)", "same cases (overlap)", "rise and fall together")), p_num("least", "Smallest link to list", 0.25, min = 0, max = 1),
  p_num("small", "Hide counts below this number (1 shows every count)", 5, min = 1, max = 100, help = "Small counts can point to a person. Hidden counts are shown as <5, and larger counts are hidden as well where the total would give a small one away."))

# Replaces small counts. Whoever knows the total can take the shown counts from it, so further counts are hidden, the smallest
# first, until every small count could still be anything from 1 to the limit. If that cannot be reached, none of them is shown.
# With hint = TRUE another table already gives the total away, so one count is hidden even when none is small.
hide_small <- function(x, small, total = TRUE, hint = FALSE) {
  out <- fmt_n(x); if (small <= 1) return(out); h <- which(!is.na(x) & x > 0 & x < small); out[h] <- paste0("<", small); if (!total) return(out)
  rest <- order(x); rest <- rest[!is.na(x[rest]) & x[rest] >= small]; n <- length(rest); if (!length(h)) { if (hint && n) out[rest[1]] <- "hidden"; return(out) }
  others <- length(h) - 1; most <- small - 1
  # With the first k of the larger counts hidden: the small ones add up to between `from` and `to`, given what a reader knows about the hidden ones.
  safe <- function(k) { left <- sum(x[h]) + sum(x[rest[seq_len(k)]]); to <- left - small * k; from <- if (!k) left else if (k < n) left - x[rest[k + 1]] * k else -Inf; from - others * most <= 1 && to - others >= most }
  k <- 0; while (k < n && !safe(k)) k <- k + 1
  out[rest[seq_len(k)]] <- "hidden"; if (!safe(k)) out[h] <- "hidden"; out
}

register("surveil.explore", "Surveillance", "Case explorer: tags, places and time", group = "Explore",
  desc = "Shows what is going around, where and since when. Every case carries tags such as symptoms, age group and pathogen. Choose tags, a period and areas, and see how many cases match, which tags go together, where the cases are and how they rose or fell. Case explorer, beside Methods, does this on screen; here the same view is written down for the report.",
  validated = "Counting and stats::cor in R. The screen counts separately in its own code, and tests compare the two.",
  assumptions = "Each case is counted once. Testing, coding and reporting did not change over the period. A rate needs a population that matches the area the cases come from.",
  params = explore_params(),
  fn = function(p, df) {
    for (k in setdiff(vapply(explore_params(), `[[`, "", "name"), names(p))) p[[k]] <- ""   # otherwise p$area would answer with p$areas
    if (!inherits(df[[p$date]], c("Date", "POSIXct"))) fail(p$date, " is not stored as a date. Convert it with Data, Change variable type, and say how the dates are written.")
    if (all(is.na(df[[p$date]]))) fail("No case has a date in ", p$date, ".")
    shade <- if (has(p$map_pop) || startsWith(p$shade, "share")) p$shade else "number of cases"; places <- !has(p$area) && has(p$lon) && has(p$lat) && has(p$map); mapped <- has(p$map) && (has(p$area) || places); if (has(p$map) && !has(p$map_name)) fail("Choose the column of the map that names the areas.")
    end <- p$end; if (has(end)) { end <- tryCatch(as.Date(end, "%Y-%m-%d"), error = function(e) NA); if (is.na(end)) fail("Write the last day of the period as 2026-03-31.") }
    rows_of <- function(x) { x <- trimws(unlist(strsplit(paste(unlist(x), collapse = "\n"), "\n", fixed = TRUE))); x[nzchar(x)] }
    pick <- if (has(p$pick)) unique(rows_of(p$pick)) else character(); only <- if (has(p$areas)) rows_of(p$areas) else character(); any_of <- startsWith(p$match, "any"); every <- if (p$step == "day") 1L else 7L; days <- as.integer(p$days); small <- as.integer(p$small)
    link <- switch(p$link, "same cases (correlation)" = "value <- if (length(top) && length(now) > 1) suppressWarnings(cor(M)) else both * NA   # correlation between two yes/no columns (phi)", "same cases (overlap)" = "value <- both / sqrt(outer(diag(both), diag(both)))   # shared cases, over the geometric mean of the two counts",
      "rise and fall together" = sprintf("bins <- max(ceiling(days / step), %d); bins <- min(bins, floor((as.numeric(to - min(cases$date, na.rm = TRUE)) + 1) / step))   # whole steps only\nseries <- vapply(top, function(k) { a <- ago[here & cases$case %%in%% tags$case[tags$key == k]]; tabulate(a[which(a >= 0)] %%/%% step + 1, max(bins, 1)) + 0 }, numeric(max(bins, 1)))\nvalue <- if (bins >= 6 && length(top)) suppressWarnings(cor(series)) else both * NA", if (every == 1L) 14L else 12L))
    code <- paste(c(if (mapped) explore_shape(p, explore_map(p$map)), explore_cases(p, df, places),
      sprintf("to <- %s; days <- %d; step <- %d", if (has(end)) sprintf("as.Date(%s)", q(format(end))) else "max(cases$date, na.rm = TRUE)", days, every),
      "ago <- as.numeric(to - cases$date)   # days before the last day of the period",
      if (length(only)) sprintf("here <- cases$area %%in%% %s", qv(only)) else "here <- TRUE",
      "now <- cases$case[which(here & ago >= 0 & ago < days)]\nbefore <- cases$case[which(here & ago >= days & ago < 2 * days)]",
      sprintf("pick <- %s\nhas_tags <- function(ids) { hits <- table(factor(tags$case[tags$key %%in%% pick], ids)); ids[hits >= %s] }", if (length(pick)) qv(pick) else "character()", if (any_of) "1" else "length(pick)"),
      if (length(pick)) "match_now <- has_tags(now); match_before <- has_tags(before)" else "match_now <- now; match_before <- before",
      "count <- function(ids) table(factor(tags$key[tags$case %in% ids], unique(tags$key)))",
      "by_tag <- data.frame(tag = unique(tags$key), cases = as.integer(count(now)), before = as.integer(count(before)), matching = as.integer(count(match_now)))\nby_tag <- by_tag[order(-by_tag$cases, by_tag$tag), ]",
      "top <- head(by_tag$tag[by_tag$cases >= 3], 60)   # links are worked out for the 60 commonest tags\nM <- matrix(vapply(top, function(k) as.numeric(now %in% tags$case[tags$key == k]), numeric(length(now))), length(now), length(top))\nboth <- crossprod(M)", link,
      "pair <- which(upper.tri(both), arr.ind = TRUE)\nlinks <- data.frame(tag = top[pair[, 1]], `and` = top[pair[, 2]], together = both[pair], link = value[pair], check.names = FALSE)",
      "area_of <- cases$area[match(match_now, cases$case)]\nby_area <- data.frame(area = sort(unique(area_of[!is.na(area_of)])))\nby_area$cases <- as.integer(table(factor(area_of, by_area$area)))",
      if (mapped) paste0(SAME_AREA, "\nshape$cases <- as.integer(table(factor(same(area_of), unique(same(shape$area)))))[match(same(shape$area), unique(same(shape$area)))]\npop <- tapply(shape$population, same(shape$area), sum)   # outlines that share a name are one area\nshape$rate <- 1e5 * shape$cases / as.numeric(pop[same(shape$area)])", if (startsWith(p$shade, "share")) "\nshape$all <- as.integer(table(factor(same(cases$area[cases$case %in% now]), unique(same(shape$area)))))[match(same(shape$area), unique(same(shape$area)))]\nshape$share <- ifelse(shape$all > 0, 100 * shape$cases / shape$all, NA)",
        if (startsWith(p$shade, "smoothed") && has(p$map_pop)) "\n# Empirical Bayes rates (Marshall 1991): the overall rate, and how far areas truly differ from it\none <- shape[!duplicated(same(shape$area)), ]; y <- one$cases; n <- as.numeric(pop[same(one$area)]); y <- y[which(n > 0)]; n <- n[which(n > 0)]\noverall <- sum(y) / sum(n); between <- max(0, sum(n * (y / n - overall)^2) / sum(n) - overall / mean(n)); size <- as.numeric(pop[same(shape$area)])\nshape$smooth <- if (overall == 0) 0 * size else 1e5 * (overall + between / (between + overall / size) * (shape$cases / size - overall))"),
      "all_dates <- cases$date[here]\nbin <- function(d) to - step * (as.numeric(to - d) %/% step)   # last day of the step a date falls in"), collapse = "\n")
    e <- run_code(code, df, list(datasets = if (mapped) explore_sets() else list()))
    known <- unique(e$tags$key); bad <- setdiff(pick, known); if (length(bad)) fail("No case has the tag ", paste(bad, collapse = ", "), ". Tags are written as   Group: tag, and must match the setup.")
    n <- length(e$now); m <- length(e$match_now); m0 <- length(e$match_before); from <- e$to - days + 1; day_text <- function(d) sub("^0", "", format(d, "%d %B %Y")); what <- if (length(pick)) paste(sub("^[^:]*: ", "", pick), collapse = if (any_of) " or " else " and ") else "All cases"
    sm <- function(x, total = FALSE) hide_small(x, small, total); hidden <- function(x) small > 1 && any(x > 0 & x < small)
    # A match count next to the total also gives the number that does not match, so either being small hides it.
    pair_n <- function(m, n) if (hidden(n - m) && !hidden(m)) "hidden" else sm(m)
    sum_t <- data.frame(measure = c("Cases in the period", if (length(pick)) c("Cases that match", "Share that match (%)"), "Period before", if (length(pick)) "Matching cases in the period before"),
      value = c(sm(n), if (length(pick)) c(pair_n(m, n), if (n && !hidden(m) && !hidden(n - m)) fmt_n(100 * m / n, 1) else ""), sm(length(e$before)), if (length(pick)) pair_n(m0, length(e$before))))
    single <- vapply(explore_groups(p$groups, names(df)), function(g) if (g$kind %in% c("each", "bands") && length(g$cols) == 1) g$group else "", "")
    # Where every case has one value, such as an age group, the total would give away a single hidden count.
    by_group <- function(x, of) { out <- sm(x); out[(of - x) > 0 & (of - x) < small & x >= small] <- "hidden"; if (secret) out[x == m] <- pair_n(m, n); g <- sub(": .*$", "", bt_$tag); for (k in intersect(unique(g), single)) { y <- sm(x[g == k], TRUE); y[out[g == k] == "hidden"] <- "hidden"; out[g == k] <- y }; out }
    secret <- length(pick) > 0 && hidden(n - m) && !hidden(m)
    bt_ <- e$by_tag[e$by_tag$cases > 0 | e$by_tag$before > 0, ]; bt_ <- utils::head(bt_, 60); tag_t <- data.frame(tag = bt_$tag, cases = by_group(bt_$cases, n), `period before` = by_group(bt_$before, length(e$before)), check.names = FALSE); if (length(pick)) tag_t$`with the chosen tags` <- by_group(bt_$matching, m)
    same_group <- vapply(strsplit(e$links$tag, ": ", fixed = TRUE), `[`, "", 1) == vapply(strsplit(e$links$and, ": ", fixed = TRUE), `[`, "", 1)
    lk <- e$links[!is.na(e$links$link) & e$links$link >= p$least & e$links$together >= max(3, if (small > 1) small else 3) & !(same_group & sub(": .*$", "", e$links$tag) %in% single), ]
    lk <- utils::head(lk[order(-lk$link, -lk$together), ], 30); names(lk) <- c("tag", "and", "cases with both", "link")
    # places
    unmatched <- character(); area_t <- NULL; map_plot <- NULL
    if (mapped) { s <- e$shape; k <- e$same(s$area); f <- !duplicated(k); at <- data.frame(area = s$area[f], cases = s$cases[f], population = as.numeric(e$pop[k[f]]), rate = s$rate[f]); miss <- setdiff(unique(stats::na.omit(e$cases$area)), s$area); unmatched <- miss[!e$same(miss) %in% k]
      at <- at[order(-at$cases, at$area), ]; cl <- hide_small(at$cases, small, TRUE, secret); safe <- !grepl("^<|hidden", cl); area_t <- data.frame(area = at$area, cases = cl)
      if (has(p$map_pop)) { ci <- function(x, pop) paste(fmt_n(1e5 * ifelse(x == 0, 0, stats::qgamma(.025, x)) / pop, 1), "to", fmt_n(1e5 * stats::qgamma(.975, x + 1) / pop, 1)); area_t$population <- fmt_n(at$population); area_t$`rate per 100,000` <- ifelse(safe, fmt_n(at$rate, 1), ""); area_t$`95% interval` <- ifelse(safe & at$population > 0, ci(at$cases, at$population), "") }
      s$.v <- switch(shade, "cases per 100,000" = s$rate, "smoothed cases per 100,000" = s$smooth, "share of all cases in the area" = s$share, s$cases); if (!is.null(s$share)) { area_t$`share of all cases (%)` <- ifelse(safe, fmt_n(s$share[f][match(at$area, s$area[f])], 1), "") }
      area_t <- utils::head(area_t[at$cases > 0, , drop = FALSE], 60); off <- e$same(s$area) %in% e$same(at$area[!safe]); s$.v[off] <- NA; v <- s$.v[!is.na(s$.v) & s$.v > 0 & is.finite(s$.v)]
      if (length(v)) { b <- unique(signif(stats::quantile(v, seq(0, 1, .2), names = FALSE), 3)); b[1] <- 0; b[length(b)] <- max(v) * 1.0001; b <- unique(b); lab <- paste(fmt_n(b[-length(b)], 1), "to", fmt_n(signif(b[-1], 3), 1)); s$.c <- cut(s$.v, b, labels = lab); lv <- c("none", lab, if (any(off)) "not shown"); s$.c <- factor(ifelse(off, "not shown", ifelse(!is.na(s$.v) & s$.v == 0, "none", as.character(s$.c))), lv)
        ramp <- c("#f1f4f8", grDevices::colorRampPalette(c("#cfe0f5", PAL[1], "#0b2f57"))(length(lab)), if (any(off)) "#c9b79c")
        map_plot <- plt(ggplot2::ggplot(s) + ggplot2::geom_sf(ggplot2::aes(fill = .c), colour = "white", linewidth = .25, show.legend = TRUE) + ggplot2::scale_fill_manual(values = stats::setNames(ramp, lv), na.value = "#d9dde2", drop = FALSE) + ggplot2::coord_sf(datum = NA) + ggplot2::theme_void(base_size = 11) + ggplot2::theme(legend.position = "bottom") + ggplot2::labs(fill = paste0(toupper(substr(shade, 1, 1)), substring(shade, 2), if (startsWith(shade, "share")) " (%)")), sprintf("%s by area, %s to %s", what, day_text(from), day_text(e$to)), w = 9, h = 5.5) }
    } else if (has(p$area)) { at <- e$by_area[order(-e$by_area$cases), ]; if (nrow(at)) area_t <- utils::head(data.frame(area = at$area, cases = hide_small(at$cases, small, TRUE, secret)), 60) }
    # time
    ids <- if (length(pick)) c(lapply(stats::setNames(pick, sub("^[^:]*: ", "", pick)), function(k) e$tags$case[e$tags$key == k]), if (length(pick) > 1) stats::setNames(list(e$has_tags(e$cases$case)), if (any_of) "Any of them" else "All of them")) else list(`All cases` = e$cases$case)
    inside <- if (length(only)) e$cases$area %in% only else TRUE; first <- min(e$all_dates, na.rm = TRUE); grid <- rev(seq(e$to, e$bin(first), by = -every)); after <- if (max(e$all_dates, na.rm = TRUE) > e$to) seq(e$to + every, max(e$all_dates, na.rm = TRUE) + every - 1, by = every) else NULL; grid <- c(grid, after)
    ts <- do.call(rbind, lapply(names(ids), function(k) { d <- e$cases$date[inside & e$cases$case %in% ids[[k]]]; data.frame(date = grid, cases = tabulate(match(e$bin(d[!is.na(d)]), grid), length(grid)), series = k) })); ts$series <- factor(ts$series, names(ids))
    low <- small > 1 & ts$cases > 0 & ts$cases < small; ts$shown <- ifelse(low, small / 2, ts$cases)
    time_plot <- plt(ggplot2::ggplot(ts, ggplot2::aes(date, shown, colour = series)) + ggplot2::annotate("rect", xmin = from - 1, xmax = e$to, ymin = -Inf, ymax = Inf, fill = "#e9f1fc") + ggplot2::geom_line(linewidth = .8) + ggplot2::scale_colour_manual(values = c(if (length(ids) > 1 && length(pick) > 1) c(rep_len(PAL, length(pick)), "#1b1f24") else PAL[1])) + ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(c(0, .05))) + ggplot2::labs(x = sprintf("%s ending", if (every == 1L) "Day" else "Week"), y = "Cases", colour = NULL, caption = if (any(low)) sprintf("Counts from 1 to %d are drawn at %s and are not exact.", small - 1, format(small / 2))) + theme_epi() + (if (length(ids) == 1) ggplot2::theme(legend.position = "none")), sprintf("%s per %s%s", what, p$step, if (length(only)) paste(" in", paste(only, collapse = ", ")) else ""), w = 9, h = 3.6)
    note <- if (small > 1) sprintf("Counts from 1 to %d are shown as <%d.", small - 1, small); lost <- sum(is.na(e$cases$date)); last <- max(e$cases$date, na.rm = TRUE)
    res(txt(sprintf("%s to %s (%d days)%s. Chosen: %s.", day_text(from), day_text(e$to), days, if (length(only)) paste(", in", paste(only, collapse = ", ")) else "", what)),
      tbl(sum_t, "The period", note), time_plot, map_plot,
      if (!is.null(area_t) && nrow(area_t)) tbl(area_t, "Areas", c(note, if (small > 1 && any(area_t$cases == "hidden")) "Larger counts are hidden as well where the total would give a small one away.", if (has(p$map_pop)) "Exact Poisson intervals.")),
      tbl(tag_t, "Tags in the period", note), if (nrow(lk)) tbl(lk, "Tags that go together", sprintf("%s Pairs with at least %d cases in common.", switch(p$link, "same cases (correlation)" = "Correlation between having one tag and having the other, among cases in the period.", "same cases (overlap)" = "Cases with both, divided by the geometric mean of the two counts.", "rise and fall together" = sprintf("Correlation between the counts per %s.", p$step)), max(3, if (small > 1) small else 3)), digits = 2),
      code = code, review = list(
        if (n == 0) finding("warn", "No cases in this period", "Choose another period or other areas."),
        if (n > 0 && m > 0 && m < 20) finding("warn", "Few cases", "With fewer than 20 matching cases, rates and shares move a lot by chance. Read them with their intervals."),
        if (from - days < min(e$cases$date, na.rm = TRUE)) finding("info", "The period before is not fully in the data", sprintf("The data start on %s, so the count for the period before is too low to compare with.", day_text(min(e$cases$date, na.rm = TRUE)))),
        if (e$to >= last - 6) finding("info", "The last days may be incomplete", "The period runs up to the end of the data. Late reports make the latest days look lower than they will be."),
        if (small > 1) finding("info", "Hidden counts and other views", "Larger counts were hidden too, so that the small ones do not follow from the totals. Another view that differs by one area, tag or day can still give it away by subtraction, so check them together before you share more than one."),
        if (mapped && shade == "number of cases") finding("warn", "Counts, not rates", "A map of counts mostly shows where people live. Shade it by cases per 100,000 (this needs a population column in the map dataset) or by the share of all cases."),
        if (length(unmatched)) finding("warn", "Areas that are not on the map", sprintf("%s. Their cases are counted, but not drawn.", paste0(paste(utils::head(unmatched, 8), collapse = ", "), if (length(unmatched) > 8) sprintf(" and %d more", length(unmatched) - 8)))),
        if (lost) finding("info", "Cases without a date", sprintf("%d of %d cases have no date and are left out.", lost, nrow(e$cases))),
        finding("info", "A view for finding questions", "Looking through many tags, places and weeks always turns up some that stand out by chance. Check a signal with a method made for that, such as Outbreak detection or the spatial scan statistic, before acting on it.")))
  })
