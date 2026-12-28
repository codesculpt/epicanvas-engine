# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# The case explorer: turns a line list into cases, tags and areas. The screen counts them as
# people click; the method surveil.explore (methods/14_explore.R) counts the same things here for the report. Both start from
# the code text written by explore_cases(), so what is saved is what was seen.

# ---------- the setup, written so that a person can read and change it ----------
# One line per source of tags:   Group name: column, column [how]
#   [each value]            every value of the column is a tag
#   [yes]                   the column name is a tag for the rows that say yes, y, true or 1
#   [list ;]                the cell holds several tags with this sign between them
#   [bands 1, 5, 18, 65]    a number cut at these values
explore_groups <- function(text, names) {
  l <- trimws(strsplit(text %||% "", "\n", fixed = TRUE)[[1]]); l <- l[nzchar(l)]
  lapply(l, function(x) {
    m <- regmatches(x, regexec("^(.*?):\\s*(.*?)\\s*(?:\\[(.*)\\])?$", x, perl = TRUE))[[1]]
    if (!length(m) || !nzchar(trimws(m[2])) || !nzchar(m[3])) fail("This line of the tag setup could not be read: ", x, ". Write it as   Group: column, column [each value]")
    how <- trimws(if (nzchar(m[4])) m[4] else "each value"); cols <- trimws(strsplit(m[3], ",", fixed = TRUE)[[1]]); cols <- cols[nzchar(cols)]
    bad <- setdiff(cols, names); if (length(bad)) fail("Variable not in the dataset: ", paste(bad, collapse = ", "))
    kind <- sub("\\s.*$", "", how); arg <- trimws(sub("^\\S+", "", how))
    if (!kind %in% c("each", "yes", "list", "bands")) fail("The tag setup says [", how, "]. Use [each value], [yes], [list ;] or [bands 1, 5, 18, 65].")
    if (kind == "bands") { b <- num(strsplit(arg, "[,; ]+")[[1]]); if (!length(b) || anyNA(b) || is.unsorted(b, strictly = TRUE)) fail("The bands for ", cols[1], " must be numbers that go up, such as 1, 5, 18, 65."); arg <- b }
    if (kind == "list" && !nzchar(arg)) arg <- ";"
    list(group = trimws(m[2]), cols = cols, kind = kind, arg = arg)
  })
}
band_labels <- function(col, b) {
  whole <- all(b == round(b)); up <- if (whole) b[-1] - 1 else b[-1]; k <- length(b); f <- function(x) format(x, trim = TRUE, scientific = FALSE, drop0trailing = TRUE); n <- gsub("[._]+", " ", col)
  mid <- if (k > 1) { a <- vapply(b[-k], f, ""); z <- vapply(up, f, ""); if (whole) ifelse(a == z, a, paste(a, "to", z)) else paste(a, "to under", z) }
  paste(n, c(paste("under", f(b[1])), mid, paste(f(b[k]), "and over")))
}

# Code that makes `cases` (one row per case) and `tags` (one row per case and tag) from df.
explore_cases <- function(p, df, places = FALSE) {
  g <- explore_groups(p$groups, names(df)); if (!length(g)) fail("Choose at least one column to make tags from.")
  text <- function(col) sprintf("trimws(as.character(df$%s))", bt(col))
  lines <- unlist(lapply(g, function(s) vapply(s$cols, function(col) switch(s$kind,
    each = sprintf("  add(seq_len(nrow(df)), %s, %s)", q(s$group), text(col)),
    yes = sprintf("  add(which(tolower(%s) %%in%% c(\"yes\", \"y\", \"true\", \"1\")), %s, %s)", text(col), q(s$group), q(trimws(gsub("[._]+", " ", col)))),
    list = sprintf("  local({ parts <- strsplit(as.character(df$%s), %s, fixed = TRUE); add(rep(seq_along(parts), lengths(parts)), %s, trimws(unlist(parts))) })", bt(col), q(s$arg), q(s$group)),
    bands = sprintf("  add(seq_len(nrow(df)), %s, as.character(cut(as.numeric(as.character(df$%s)), c(-Inf, %s, Inf), right = FALSE, labels = %s)))", q(s$group), bt(col), paste(s$arg, collapse = ", "), qv(band_labels(col, s$arg)))), "")))
  id <- if (has(p$id)) sprintf("id <- %s\nfirst <- ifelse(is.na(id) | id == \"\", seq_len(nrow(df)), match(id, id))   # rows with the same ID are one case", text(p$id)) else "first <- seq_len(nrow(df))"
  area <- if (places) sprintf("local({ xy <- data.frame(lon = as.numeric(as.character(df$%s)), lat = as.numeric(as.character(df$%s))); ok <- which(is.finite(xy$lon) & is.finite(xy$lat) & abs(xy$lat) <= 90 & abs(xy$lon) <= 180)\n  hit <- sf::st_intersects(sf::st_as_sf(xy[ok, ], coords = c(\"lon\", \"lat\"), crs = 4326), shape); a <- rep(NA_character_, nrow(df)); a[ok] <- shape$area[vapply(hit, function(i) if (length(i)) i[1] else NA_integer_, 1L)]; a })", bt(p$lon), bt(p$lat))
    else if (has(p$area)) text(p$area) else "NA_character_"
  paste0(id, sprintf("\ncases <- data.frame(case = seq_len(nrow(df)), date = as.Date(df$%s), area = %s)\ncases$area[which(cases$area == \"\")] <- NA", bt(p$date), area),
    if (has(p$id)) "\ncases$date <- as.Date(ave(as.numeric(cases$date), first, FUN = function(d) if (all(is.na(d))) NA else min(d, na.rm = TRUE)))   # the earliest date\ncases$area <- ave(cases$area, first, FUN = function(a) a[!is.na(a)][1])\ncases <- cases[first == cases$case, ]" else "",
    "\nadd <- function(row, group, tag) if (length(row)) data.frame(case = first[row], group = group, tag = tag)\ntags <- rbind(\n", paste(lines, collapse = ",\n"), ")\nif (is.null(tags)) tags <- data.frame(case = integer(), group = character(), tag = character())\ntags <- tags[!is.na(tags$tag) & tags$tag != \"\" & tags$case %in% cases$case, ]\ntags$key <- paste0(tags$group, \": \", tags$tag)\ntags <- tags[!duplicated(tags$case + nrow(df) * match(tags$key, unique(tags$key))), ]   # a case has a tag once")
}
# Code that makes `shape`: one row per area of the map, with its outline and population.
explore_shape <- function(p, map) {
  need <- c(p$map_name, if (has(p$map_pop)) p$map_pop, "geometry");  # many maps come without a population
  bad <- setdiff(need, names(map)); if (length(bad)) fail("Variable not in the map ", p$map, ": ", paste(bad, collapse = ", "))
  sprintf("m <- datasets[[%s]]\nm <- m[!is.na(m$geometry), ]\nshape <- sf::st_sf(area = trimws(as.character(m$%s)), population = %s, geometry = sf::st_as_sfc(as.character(m$geometry), crs = 4326))", q(p$map), bt(p$map_name), if (has(p$map_pop)) sprintf("as.numeric(as.character(m$%s))", bt(p$map_pop)) else "NA_real_")
}
# Names are compared without capitals, punctuation and leading zeros, so "01234" meets 1234 and "St. Mary" meets "st mary".
SAME_AREA <- "same <- function(x) sub(\"^0+(?=.)\", \"\", tolower(trimws(gsub(\"[^[:alnum:]]+\", \" \", x))), perl = TRUE)"
explore_map <- function(name) { m <- .E$data[[name]]; if (is.null(m)) fail("The map ", name, " is not open in this project."); m <- get_df(name); if (!"geometry" %in% names(m)) fail(name, " has no area outlines. Import a shapefile or a GeoJSON file as the map."); m }
explore_sets <- function() lapply(.E$data, function(d) d$df)

# ---------- a first guess, so that a line list opens without filling in a form ----------
SIGNS <- "fever|cough|vomit|diarr|nausea|rash|headache|fatigue|pain|breath|wheez|sore|throat|chill|myalgia|cramp|jaundice|bleed|congest|runny|sneez|malaise|anosmia|seizure|stiff|swell|symptom|sign"
PLACE <- "county|zip|postcode|postal|district|region|area|city|town|province|village|ward|municipal|parish|suburb|neighbou?rhood|commune|health_?unit|lga|state"
PRIVATE <- "(^| )(name|first ?name|last ?name|full ?name|sur ?name|family ?name|given ?name|maiden ?name|patient ?name|first|last|family|given|initials|phone|tel|telephone|mobile|cell ?phone|home ?phone|fax|e ?mail|e ?mail ?address|mail|address|home ?address|street|house ?no|dob|birth|birth ?date|birth ?day|date ?of ?birth|born|mrn|nhs|ssn|passport|contact|patient|record|case ?no|(case|patient|person|national|health|record|study|client|member|visit|lab|sample|specimen)? ?(id|number)|lat|latitude|lon|lng|longitude|coordinates?|x ?coord|y ?coord)( |$)"
# "FullName", "date_of_birth" and "caseID" are read as words: "full name", "date of birth", "case id".
is_private <- function(k) { w <- gsub("([a-z0-9])([A-Z])", "\\1 \\2", k); w <- gsub("([A-Z]+)([A-Z][a-z])", "\\1 \\2", w); w <- trimws(gsub("[^[:alnum:]]+", " ", w)); grepl(PRIVATE, w, ignore.case = TRUE, perl = TRUE) & !grepl("(^| )number of( |$)", w, ignore.case = TRUE) }
yes_no <- function(v) { u <- unique(v); if (length(u) > 12) return(FALSE); u <- unique(tolower(trimws(as.character(u[!is.na(u)])))); u <- u[nzchar(u)]; length(u) > 0 && length(u) <= 2 && all(u %in% c("yes", "no", "y", "n", "true", "false", "1", "0")) }
list_sign <- function(v) { if (is.numeric(v) || inherits(v, c("Date", "POSIXct"))) return(NULL); v <- v[!is.na(v)]; if (length(v) > 5000) v <- v[seq(1, length(v), length.out = 5000)]; v <- as.character(v); v <- v[nzchar(v)]; if (length(v) < 3) return(NULL)
  for (s in c(";", "|", ",")) if (mean(grepl(s, v, fixed = TRUE)) > 0.1) { t <- trimws(unlist(strsplit(v, s, fixed = TRUE))); if (length(unique(t)) <= 0.5 * length(t)) return(s) }; NULL }
explore_guess <- function(name) {
  df <- get_df(name); n <- names(df); uniq <- vapply(df, function(v) length(unique(v[!is.na(v)])), 1L)
  is_date <- vapply(df, inherits, TRUE, c("Date", "POSIXct")); dates <- n[is_date]; pick <- function(x, rx) { h <- grep(rx, x, ignore.case = TRUE, value = TRUE); if (length(h)) h[1] else NULL }
  date <- pick(dates, "onset") %||% pick(dates, "visit|admi|present|report|specimen|test|diagnos") %||% setdiff(dates, grep("birth|dob|born", dates, ignore.case = TRUE, value = TRUE))[1]; if (is.null(date) || is.na(date)) date <- ""
  area <- pick(n[uniq > 1 & uniq < max(2, 0.8 * nrow(df)) & !is_date], paste0("(^|[._ ])(", PLACE, ")")) %||% ""
  num_cols <- n[vapply(df, is.numeric, TRUE)]; lon <- pick(num_cols, "^(lon|lng|long|longitude|x_?coord)$") %||% ""; lat <- pick(num_cols, "^(lat|latitude|y_?coord)$") %||% ""
  how <- vapply(n, function(k) { v <- df[[k]]
    if (k %in% c(area, lon, lat, "geometry") || is_date[[k]] || !uniq[[k]] || is_private(k)) return("")
    if (yes_no(v)) return("yes"); s <- list_sign(v); if (length(s)) return(paste("list", s))
    if (is.numeric(v)) return(if (grepl("(^|[._ ])age([._ ]|$)", k, ignore.case = TRUE) && uniq[[k]] > 12) "bands 1, 5, 18, 65" else if (uniq[[k]] <= 8 && all(v == round(v), na.rm = TRUE)) "each value" else "")
    if (uniq[[k]] <= 80 && uniq[[k]] <= 0.3 * nrow(df) + 5) "each value" else "" }, "")
  nice <- function(k) { k <- gsub("[._]+", " ", k); paste0(toupper(substr(k, 1, 1)), substring(k, 2)) }
  yes <- n[how == "yes"]; signs <- grepl(SIGNS, yes, ignore.case = TRUE)
  each <- n[nzchar(how) & how != "yes"]; each <- utils::head(each, 8)
  groups <- c(if (any(signs)) sprintf("Symptoms: %s [yes]", paste(yes[signs], collapse = ", ")), vapply(each, function(k) sprintf("%s: %s [%s]", nice(k), k, how[[k]]), ""), if (any(!signs)) sprintf("Yes or no: %s [yes]", paste(yes[!signs], collapse = ", ")))
  # A map is any open dataset with outlines; the best one shares the most area names with the line list.
  maps <- Filter(function(k) !isTRUE(.E$data[[k]]$absent) && "geometry" %in% names(.E$data[[k]]$df) && k != name, names(.E$data)); map <- map_name <- map_pop <- ""
  if (length(maps)) { eval(parse(text = SAME_AREA)); want <- if (nzchar(area)) unique(same(as.character(unique(df[[area]])))) else character(); best <- 0
    for (k in maps) { m <- .E$data[[k]]$df; for (cc in setdiff(names(m), "geometry")) { hit <- if (length(want)) mean(want %in% same(as.character(m[[cc]]))) else 0; if (hit > best) { best <- hit; map <- k; map_name <- cc } } }
    if (!nzchar(map) && nzchar(lon) && nzchar(lat)) { map <- maps[[1]]; m <- .E$data[[map]]$df; map_name <- c(names(m)[vapply(m, function(v) (is.character(v) || is.factor(v)) && !anyDuplicated(v), TRUE) & names(m) != "geometry"], setdiff(names(m), "geometry"))[1] }
    if (nzchar(map)) { m <- .E$data[[map]]$df; map_pop <- pick(names(m)[vapply(m, is.numeric, TRUE)], "^pop|population") %||% "" } }
  list(date = date, area = area, lon = if (nzchar(area)) "" else lon, lat = if (nzchar(area)) "" else lat, id = "", groups = paste(unname(groups), collapse = "\n"), map = map, map_name = map_name, map_pop = map_pop,
       columns = lapply(n, function(k) list(name = k, how = unname(how[[k]]), date = unname(is_date[[k]]), numeric = is.numeric(df[[k]]), unique = unname(uniq[[k]]), yes = yes_no(df[[k]]), values = as.list(utils::head(unique(substr(as.character(stats::na.omit(df[[k]][seq_len(min(nrow(df), 500L))])), 1, 40)), 4)))),
       maps = lapply(names(Filter(function(d) "geometry" %in% names(d$df), .E$data)), function(k) { m <- .E$data[[k]]$df; list(name = k, text = as.list(setdiff(names(m), "geometry")), numbers = as.list(names(m)[vapply(m, is.numeric, TRUE)])) }))
}

# ---------- what the screen needs ----------
pack_int <- function(x) gsub("\n", "", base64_enc(writeBin(as.integer(x), raw(), size = 4, endian = "little")), fixed = TRUE)
explore_prepare <- function(name, setup) {
  df <- get_df(name); p <- setup; if (!has(p$date)) fail("Choose the date column of the line list."); if (!nrow(df)) fail("This dataset has no rows.")
  gone <- setdiff(unlist(p[c("date", "area", "lon", "lat", "id")]), c(names(df), "")); if (length(gone)) fail("Variable not in the dataset: ", paste(gone, collapse = ", "))
  if (!inherits(df[[p$date]], c("Date", "POSIXct"))) fail(p$date, " is not stored as a date. Convert it with Data, Change variable type, and say how the dates are written.")
  places <- !has(p$area) && has(p$lon) && has(p$lat) && has(p$map)
  code <- paste(c(if (places) explore_shape(p, explore_map(p$map)), explore_cases(p, df, places)), collapse = "\n")
  e <- run_code(code, df, list(datasets = explore_sets())); ca <- e$cases; no_date <- sum(is.na(ca$date)); no_area <- sum(is.na(ca$area)); all_cases <- nrow(ca)
  ca <- ca[!is.na(ca$date), ]; if (!nrow(ca)) fail("No case has a date in ", p$date, ".")
  ca <- ca[order(ca$date, ca$case), ]; tg <- e$tags[e$tags$case %in% ca$case, ]
  one <- which(!duplicated(tg$key)); size <- tabulate(match(tg$key, tg$key[one]), length(one)); one <- one[order(-size, tg$key[one])]; lv <- tg$key[one]; shown <- utils::head(lv, 5000L); info <- tg[utils::head(one, 5000L), c("group", "tag")]
  if (length(lv) > 5000L) tg <- tg[tg$key %in% shown, ]; at <- match(tg$key, shown); row <- match(tg$case, ca$case); o <- order(row, at); areas <- sort(unique(stats::na.omit(ca$area)));
  used <- unique(unlist(lapply(explore_groups(p$groups, names(df)), `[[`, "group")))
  list(cases = nrow(ca), all = all_cases, no_date = no_date, no_area = no_area, first = as.character(min(ca$date)), last = as.character(max(ca$date)), future = sum(ca$date > Sys.Date()),
       day = pack_int(as.integer(ca$date - min(ca$date))), row = pack_int(ca$case), area = pack_int(ifelse(is.na(ca$area), -1L, match(ca$area, areas) - 1L)), areas = as.list(areas), groups = as.list(used),
       tags = lapply(seq_along(shown), function(i) list(g = info$group[i], t = info$tag[i])), start = pack_int(c(0L, cumsum(tabulate(row, nrow(ca))))), tag = pack_int(at[o] - 1L), left_out = length(lv) - length(shown), version = .E$data[[name]]$version)
}
# Outlines as whole steps of a fine grid. Neighbours share the grid, so their common border stays common.
pack_shapes <- function(g) {
  g <- sf::st_sfc(lapply(g, function(x) if (inherits(x, "GEOMETRYCOLLECTION")) sf::st_collection_extract(x, "POLYGON") else x), crs = 4326); g <- sf::st_zm(g)
  b <- as.numeric(sf::st_bbox(g[!sf::st_is_empty(g)])); if (anyNA(b)) fail("The map has no area outlines."); step <- max(b[3] - b[1], b[4] - b[2], 1e-6) / 20000
  one <- function(m) { m <- cbind(round((m[, 1] - b[1]) / step), round((m[, 2] - b[2]) / step)); m <- m[c(TRUE, rowSums(abs(diff(m))) > 0), , drop = FALSE]; if (nrow(m) >= 4) m }
  rings <- lapply(g, function(x) { r <- if (inherits(x, "MULTIPOLYGON")) unlist(unclass(x), recursive = FALSE) else if (inherits(x, "POLYGON")) unclass(x) else list(); Filter(Negate(is.null), lapply(r, one)) })
  flat <- unlist(rings, recursive = FALSE)
  list(box = b, step = step, rings = pack_int(lengths(rings)), n = pack_int(vapply(flat, nrow, 1L)), xy = pack_int(unlist(lapply(flat, function(m) as.vector(t(m))))))
}
explore_outline <- function(p, areas = NULL) {
  m <- explore_map(p$map); e <- run_code(paste(explore_shape(p, m), SAME_AREA, sep = "\n"), extra = list(datasets = explore_sets())); s <- e$shape; k <- e$same(s$area)
  # Several outlines with one name (islands, split districts) are one area.
  k[is.na(k)] <- paste("\r", which(is.na(k))); u <- unique(k); first <- match(u, k); g <- sf::st_geometry(s); pop <- s$population
  if (anyDuplicated(k)) { g <- sf::st_sfc(lapply(u, function(x) { i <- which(k == x); if (length(i) == 1) g[[i]] else sf::st_multipolygon(unlist(lapply(g[i], function(y) if (inherits(y, "POLYGON")) list(unclass(y)) else unclass(y)), recursive = FALSE)) }), crs = 4326); pop <- as.numeric(tapply(pop, factor(k, u), sum)) }
  c(pack_shapes(g), list(names = as.list(ifelse(is.na(s$area[first]), "", s$area[first])), pop = as.list(pop), joined = sum(duplicated(k)), match = if (length(areas)) pack_int(ifelse(is.na(i <- match(e$same(unlist(areas)), u)), -1L, i - 1L))))
}
explore_layer <- function(name) { m <- explore_map(name); c(pack_shapes(sf::st_as_sfc(as.character(m$geometry[!is.na(m$geometry)]), crs = 4326)), list(name = name)) }
# The part of the bundled background (Natural Earth, public domain) that falls inside the map.
explore_base <- function(box) {
  b <- unlist(box) * 1000; if (is.null(.E$basemap)) .E$basemap <- readRDS(file.path(.dir, "basemap.rds")); wide <- max(b[3] - b[1], b[4] - b[2]) / 1000
  want <- c("coast", "border", "lake", if (wide < 60) "region", if (wide < 25) "river", if (wide < 12) "road")
  layers <- lapply(want, function(k) { l <- .E$basemap[[k]]; i <- which(l$box[, 1] <= b[3] & l$box[, 2] >= b[1] & l$box[, 3] <= b[4] & l$box[, 4] >= b[2]); n <- l$n[i]; to <- cumsum(l$n); at <- sequence(n, to[i] - n + 1L); s <- rep(seq_along(i), n)
    run <- function(d) if (length(d)) as.integer(stats::ave(as.numeric(d), s, FUN = cumsum)) else integer(); list(kind = k, n = pack_int(n), xy = pack_int(rbind(run(l$dx[at]), run(l$dy[at])))) })
  pl <- .E$basemap$place; pl <- pl[pl$lon * 1000 >= b[1] & pl$lon * 1000 <= b[3] & pl$lat * 1000 >= b[2] & pl$lat * 1000 <= b[4], ]; pl <- utils::head(pl[order(-pl$pop), ], 80)
  list(layers = layers, places = lapply(seq_len(nrow(pl)), function(i) as.list(pl[i, ])))
}
# Rows of the line list. Columns that look like names, contact details or identifiers are left out unless asked for.
explore_columns <- function(df, all) if (isTRUE(all)) setdiff(names(df), "geometry") else Filter(function(k) k != "geometry" && !is_private(k), names(df))
explore_rows <- function(name, rows, all = FALSE) {
  df <- get_df(name); k <- explore_columns(df, all); d <- df[as.integer(unlist(rows)), k, drop = FALSE]
  cols <- lapply(d, function(v) { v <- cell(v); as.character(v) }); list(columns = as.list(k), hidden = as.list(setdiff(names(df), c(k, "geometry"))), rows = lapply(seq_len(nrow(d)), function(i) unname(lapply(cols, function(v) if (is.na(v[i])) NULL else v[i]))))
}
explore_export <- function(name, rows, path, all = FALSE) {
  df <- get_df(name); i <- as.integer(unlist(if (is.character(rows)) readBin(base64_dec(rows), "integer", nchar(rows), size = 4, endian = "little") else rows))
  utils::write.csv(df[i, explore_columns(df, all), drop = FALSE], path, row.names = FALSE, na = "", fileEncoding = "UTF-8"); list(path = path, rows = length(i))
}
