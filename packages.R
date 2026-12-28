# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Package check and installer for the R engine. Uses base R only, so it runs on a fresh R installation.
#   Rscript --vanilla packages.R probe   <engine_dir> <library_dir>
#   Rscript --vanilla packages.R install <engine_dir> <library_dir> <core|all|pkg1,pkg2,...>
#   Rscript --vanilla packages.R tested  <engine_dir> <library_dir> <pkg1,pkg2,...>
# Packages are installed from CRAN into Epicanvas's own library folder, or into <library_dir>-new, from where the app moves them. The user's R library is never changed.

CORE <- c("jsonlite", "svglite", "ggplot2")   # the engine cannot start without these
MIN_R <- "4.2.0"

scan_needs <- function(dir) {
  files <- c(list.files(dir, pattern = "\\.R$", full.names = TRUE), list.files(file.path(dir, "methods"), pattern = "\\.R$", full.names = TRUE))
  files <- files[basename(files) != "packages.R"]
  txt <- unlist(lapply(files, readLines, warn = FALSE))
  txt <- txt[!grepl("^\\s*#", txt)]
  grab <- function(pattern, x) unlist(regmatches(x, gregexpr(pattern, x, perl = TRUE)))
  ns <- sub("::$", "", grab("(?<![\\^A-Za-z0-9._])[A-Za-z][A-Za-z0-9.]*::", txt))
  lib <- sub("^library\\(([A-Za-z0-9.]+)\\).*", "\\1", grab("library\\([A-Za-z][A-Za-z0-9.]*\\)", txt))
  # Packages named only as the home of a teaching dataset: data(..., package = 'x'), pkg_data('name', 'x'), pkg = "x".
  dat <- c(sub(".*['\"]([A-Za-z][A-Za-z0-9.]*)['\"]$", "\\1", grab("package = ['\"][A-Za-z][A-Za-z0-9.]*['\"]", txt)),
           sub(".*['\"]([A-Za-z][A-Za-z0-9.]*)['\"]\\)$", "\\1", grab("pkg_data\\(['\"][A-Za-z0-9._]+['\"], ['\"][A-Za-z][A-Za-z0-9.]*['\"]\\)", txt)),
           sub(".*\"([A-Za-z][A-Za-z0-9.]*)\"$", "\\1", grab("\\bpkg = \"[A-Za-z][A-Za-z0-9.]*\"", txt)))
  decl <- grab("pkgs = (c\\([^)]*\\)|\"[^\"]+\")", txt)
  decl <- gsub("\"", "", grab("\"[A-Za-z][A-Za-z0-9.]*\"", decl))
  setdiff(sort(unique(c(ns, lib, decl, dat, CORE))), c("base", "stats", "utils", "graphics", "grDevices", "methods", "datasets", "tools", "parallel", "grid", "splines", "stats4", "pkg", "k"))
}

# What each package in a table of packages asks for, one row for each pair, with the oldest version that will do.
asked <- function(inst, fields) {
  txt <- inst[, fields, drop = FALSE]; txt[is.na(txt)] <- ""; each <- strsplit(gsub("\\s", "", do.call(paste, c(as.data.frame(txt), sep = ","))), ",")
  a <- data.frame(by = rep(rownames(inst), lengths(each)), ask = as.character(unlist(each)), stringsAsFactors = FALSE)
  a$needs <- sub("\\(.*", "", a$ask); a$least <- ifelse(grepl("\\(>", a$ask), sub(".*\\(>=?([^)]*)\\).*", "\\1", a$ask), NA_character_)
  a[nzchar(a$needs) & a$needs != "R", ]
}
# TRUE where a version is older than the one asked for. A missing value on either side is not older.
older <- function(have, least) { i <- which(!is.na(have) & !is.na(least)); out <- logical(length(have)); out[i] <- as.logical(mapply(utils::compareVersion, have[i], least[i]) < 0); out }
# Installed packages that can load: everything they depend on is there too. An installation that was interrupted can leave a
# package without its dependencies, and asking only for the package's own name would call that complete.
# The same goes for a dependency that is older than the package asks for: R refuses to load the two together.
usable <- function() {
  inst <- utils::installed.packages(); inst <- inst[!duplicated(inst[, "Package"]), , drop = FALSE]
  asks <- asked(inst, c("Depends", "Imports")); deps <- split(asks$needs, factor(asks$by, rownames(inst)))
  ok <- setdiff(rownames(inst), asks$by[older(inst[match(asks$needs, rownames(inst)), "Version"], asks$least)])
  repeat { keep <- vapply(deps[ok], function(d) all(setdiff(d, c("", "R")) %in% ok), logical(1)); if (all(keep)) return(ok); ok <- ok[keep] }
}
# Everything the wanted packages depend on that is missing or too old. Ready-made packages are built with the newest versions
# of the others, so a copy that came with R or that the user installed also counts as too old when CRAN has a newer one.
# `again` gives packages to fetch even if they are here, to mend a library whose packages do not fit together.
resolve <- function(want, lib, ap, newest = TRUE, again = character()) {
  all <- unique(c(want, unlist(tools::package_dependencies(want, ap, c("Depends", "Imports", "LinkingTo"), recursive = TRUE))))
  inst <- utils::installed.packages(); inst <- inst[!duplicated(inst[, "Package"]), , drop = FALSE]
  base <- rownames(inst)[inst[, "Priority"] %in% "base"]; all <- setdiff(intersect(all, rownames(ap)), base)
  asks <- asked(ap[all, , drop = FALSE], c("Depends", "Imports", "LinkingTo")); poor <- asks$needs[older(inst[match(asks$needs, rownames(inst)), "Version"], asks$least)]
  fine <- vapply(all, function(p) p %in% rownames(inst) && !p %in% c(poor, again) && (!newest || (!length(again) && normalizePath(inst[p, "LibPath"], "/", FALSE) %in% normalizePath(lib, "/", FALSE)) ||
    utils::compareVersion(inst[p, "Version"], ap[p, "Version"]) >= 0), logical(1))
  all[!fine]
}
# Ready-made packages (Windows and Mac): download them together, then unpack several at a time. One by one takes over twenty minutes.
install_together <- function(want, lib, type, ours, again) {
  ap <- utils::available.packages(type = type); todo <- resolve(want, ours, ap, again = again); if (!length(todo)) return(invisible())
  dir <- tempfile("get"); dir.create(dir); on.exit(unlink(dir, recursive = TRUE))
  cat(sprintf("Downloading %d packages\n", length(todo)))
  got <- utils::download.packages(todo, dir, available = ap, type = type, quiet = TRUE); cat(sprintf("Downloaded %d packages\n", nrow(got)))
  cl <- parallel::makePSOCKcluster(max(1L, min(6L, parallel::detectCores(), nrow(got)))); on.exit(parallel::stopCluster(cl), add = TRUE)
  # Windows can refuse to move a package into place while a virus scanner reads it, and says so only as a warning. So check
  # that each package arrived, and try again if it did not.
  one <- function(f, p, lib, type) {
    .libPaths(c(lib, .libPaths())); said <- ""
    for (k in 1:4) {
      withCallingHandlers(tryCatch(utils::install.packages(f, lib = lib, repos = NULL, type = type, quiet = TRUE), error = function(e) said <<- conditionMessage(e)),
        warning = function(w) { said <<- conditionMessage(w); invokeRestart("muffleWarning") })
      if (file.exists(file.path(lib, p, "Meta", "package.rds"))) return("")
      Sys.sleep(k)
    }
    if (nzchar(said)) said else "it did not arrive in the library folder"
  }
  environment(one) <- globalenv()
  for (b in split(seq_len(nrow(got)), (seq_len(nrow(got)) - 1L) %/% 12L)) {
    said <- unlist(parallel::clusterMap(cl, one, got[b, 2], got[b, 1], MoreArgs = list(lib = lib, type = type), .scheduling = "dynamic"))
    for (i in seq_along(b)) { p <- got[b[i], 1]; if (nzchar(said[i])) cat("Not installed yet: ", p, ": ", said[i], "\n", sep = "") else cat(if (p %in% want) "PACKAGE " else "Installed ", p, "\n", sep = "") }
  }
}

# The version of a package that the methods were tested with, put in <library_dir>-tested. The app moves it into the library
# once the engine has stopped, because Windows does not replace files that are in use. Says for each package
#   STAGED name, ALREADY name, or REASON name <offline|r|needed|load> what R said
newer_needed <- function(p, version, inst) {
  # Installed packages that ask for a newer version than the tested one: they would stop working.
  asks <- function(field) { x <- trimws(unlist(strsplit(ifelse(is.na(field), "", field), ","))); x <- x[grepl(paste0("^", gsub(".", "\\.", p, fixed = TRUE), "\\s*\\(>="), x)]; if (length(x)) sub(".*>=\\s*([^) ]+).*", "\\1", x[1]) else NA_character_ }
  least <- vapply(seq_len(nrow(inst)), function(i) asks(paste(stats::na.omit(inst[i, c("Depends", "Imports")]), collapse = ",")), "")
  rownames(inst)[!is.na(least) & vapply(least, function(v) !is.na(v) && utils::compareVersion(v, version) > 0, NA)]
}
fetch_tested <- function(p, version, published, stage) {
  arrived <- function() { f <- file.path(stage, p, "DESCRIPTION"); file.exists(f) && utils::compareVersion(read.dcf(f, "Version")[1], version) == 0 }
  binary <- .Platform$OS.type == "windows" || Sys.info()[["sysname"]] == "Darwin"; said <- "offline"; cran <- "https://cloud.r-project.org"
  quietly <- function(e) suppressWarnings(tryCatch(e, error = function(x) { cat(conditionMessage(x), "\n"); NULL }))
  if (binary) {
    # CRAN keeps ready-made files of the newest version only. Posit's public copy of CRAN keeps them for every day.
    day <- as.Date(published); days <- if (is.na(day)) character() else sprintf("https://packagemanager.posit.co/cran/%s", format(day + c(1, 3)))
    for (repo in c(cran, days)) {
      ap <- quietly(utils::available.packages(utils::contrib.url(repo, "binary"), filters = "duplicates")); if (is.null(ap) || !nrow(ap)) next
      said <- "r"; if (!p %in% rownames(ap) || utils::compareVersion(ap[p, "Version"], version) != 0) next
      quietly(utils::install.packages(p, lib = stage, repos = repo, type = "binary", dependencies = FALSE, quiet = TRUE)); if (arrived()) return("")
    }
  }
  # The original files. Without tools for compiling, only packages written entirely in R can be made from them.
  file <- paste0(p, "_", version, ".tar.gz"); to <- file.path(tempdir(), file)
  for (from in paste0(cran, "/src/contrib/", c("", paste0("Archive/", p, "/")), file)) {
    if (!identical(quietly(utils::download.file(from, to, quiet = TRUE, mode = "wb")), 0L)) next
    said <- "r"; utils::untar(to, files = file.path(p, "DESCRIPTION"), exdir = tempdir()); compile <- identical(unname(read.dcf(file.path(tempdir(), p, "DESCRIPTION"), "NeedsCompilation")[1]), "yes")
    if (compile && binary) break
    quietly(utils::install.packages(to, lib = stage, repos = NULL, type = "source", quiet = TRUE)); if (arrived()) return("")
    break
  }
  # Nothing arrived: say whether the version is gone or the internet is out of reach.
  if (said == "offline" && NROW(quietly(utils::available.packages(utils::contrib.url(cran, "source"))))) said <- "r"
  said
}
put_tested <- function(dir, lib, want) {
  known <- utils::read.csv(file.path(dir, "tested.csv"), stringsAsFactors = FALSE); stage <- paste0(lib, "-tested"); unlink(stage, recursive = TRUE); dir.create(stage, recursive = TRUE)
  .libPaths(c(stage, .libPaths())); options(timeout = 600); ready <- character()
  inst <- utils::installed.packages(); inst <- inst[!duplicated(inst[, "Package"]), , drop = FALSE]
  for (p in want) {
    cat("PACKAGE ", p, "\n", sep = ""); k <- match(p, known$package); if (is.na(k)) next
    v <- known$version[k]; no <- function(why, more = "") { unlink(file.path(stage, p), recursive = TRUE); cat("REASON ", p, " ", why, " ", more, "\n", sep = "") }
    if (p %in% rownames(inst) && utils::compareVersion(inst[p, "Version"], v) == 0) { cat("ALREADY ", p, "\n", sep = ""); next }
    who <- newer_needed(p, v, inst); if (length(who)) { no("needed", paste(who, collapse = ",")); next }
    why <- fetch_tested(p, v, known$published[k], stage); if (nzchar(why)) { no(why); next }
    ready <- c(ready, p)
  }
  # In a process of its own, so that nothing is held open when the app moves the folders.
  for (p in ready) {
    code <- sprintf(".libPaths(c(%s)); loadNamespace('%s')", paste(shQuote(normalizePath(.libPaths(), "/"), "sh"), collapse = ", "), p); f <- tempfile(fileext = ".R"); writeLines(code, f, useBytes = TRUE)
    out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(f)), stdout = TRUE, stderr = TRUE))
    if (is.null(attr(out, "status"))) cat("STAGED ", p, "\n", sep = "") else { unlink(file.path(stage, p), recursive = TRUE); cat("REASON ", p, " load ", paste(utils::tail(out, 2), collapse = " "), "\n", sep = "") }
  }
  cat("EPICANVAS_DONE 0\n")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 4 && args[1] == "tested") { .libPaths(c(args[3], .libPaths())); put_tested(args[2], args[3], strsplit(args[4], ",")[[1]]) }
if (length(args) >= 3 && args[1] %in% c("probe", "install")) {
  mode <- args[1]; dir <- args[2]; lib <- args[3]
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(lib, .libPaths()))
  needs <- scan_needs(dir)
  have <- usable()
  if (mode == "probe") {
    cat("version\t", as.character(getRversion()), "\n", sep = "")
    cat("ok\t", getRversion() >= MIN_R, "\n", sep = "")
    cat("minimum\t", MIN_R, "\n", sep = "")
    cat("library\t", normalizePath(lib, winslash = "/"), "\n", sep = "")
    for (p in needs) cat(if (p %in% have) "have" else "missing", "\t", p, "\t", if (p %in% CORE) "core" else "method", "\n", sep = "")
  } else {
    what <- if (length(args) >= 4) args[4] else "all"
    want <- if (what == "core") CORE else if (what == "all") needs else strsplit(what, ",")[[1]]
    want <- intersect(want, needs)                       # only packages the engine itself asks for
    again <- if (what %in% c("core", "all")) character() else intersect(want, have); want <- union(setdiff(want, have), again)
    if (!length(want)) { cat("Nothing to install.\nEPICANVAS_DONE 0\n"); quit(status = 0) }
    binary <- .Platform$OS.type == "windows" || Sys.info()[["sysname"]] == "Darwin"
    # Ready-made packages wait in a folder beside the library until all are there. The app then stops R for a moment and moves
    # them in: a running R would keep the old version of a package in memory, meet the new one on disk, and refuse both. An
    # installation that was interrupted goes on from what is in that folder. On Linux packages are built for the folder they stay in.
    ours <- lib; stage <- paste0(lib, "-new"); done <- file.path(stage, "complete")
    if (binary) { dir.create(stage, showWarnings = FALSE); unlink(done); .libPaths(c(stage, .libPaths())); ours <- c(stage, lib); lib <- stage; have <- usable(); want <- union(setdiff(want, have), again) }
    cat(sprintf("Installing %d package(s) and what they depend on into %s\n", length(want), lib))
    options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 600, Ncpus = max(1L, parallel::detectCores() - 1L))
    if (binary) { tryCatch(install_together(want, lib, "binary", ours, again), error = function(e) cat("Installing one at a time instead: ", conditionMessage(e), "\n", sep = "")); want_left <- setdiff(want, usable())
      # Also what those packages depend on: R itself only looks one level down for missing ones.
      if (length(want_left)) want_left <- unique(c(tryCatch(resolve(want_left, ours, utils::available.packages(type = "binary")), error = function(e) character()), want_left)) } else {
      # The same on Linux: what is missing or too old further down comes first.
      deps <- tryCatch(resolve(want, lib, utils::available.packages(), newest = FALSE, again = again), error = function(e) character())
      want_left <- c(setdiff(deps, want), want) }
    for (p in want_left) {
      if (!binary && !p %in% again && p %in% usable()) next   # it came with an earlier one
      cat(if (p %in% want) "PACKAGE " else "Installing ", p, "\n", sep = "")
      tryCatch(utils::install.packages(p, lib = lib, type = if (binary) "binary" else getOption("pkgType"), quiet = FALSE),
               error = function(e) cat("FAILED ", p, ": ", conditionMessage(e), "\n", sep = ""))
    }
    left <- setdiff(want, usable())
    if (binary && length(list.files(stage))) writeLines("Epicanvas moves these packages into the library.", done)
    if (length(left)) cat("NOT_INSTALLED ", paste(left, collapse = ","), "\n", sep = "")
    cat("EPICANVAS_DONE ", length(left), "\n", sep = "")
  }
}
