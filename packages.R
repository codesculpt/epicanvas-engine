# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Package check and installer for the R engine. Uses base R only, so it runs on a fresh R installation.
#   Rscript --vanilla packages.R probe   <engine_dir> <library_dir>
#   Rscript --vanilla packages.R install <engine_dir> <library_dir> <core|all|pkg1,pkg2,...>
# Packages are installed from CRAN into Epicanvas's own library folder. The user's R library is never changed.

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

# Installed packages that can load: everything they depend on is there too. An installation that was interrupted can leave a
# package without its dependencies, and asking only for the package's own name would call that complete.
usable <- function() {
  inst <- utils::installed.packages(); inst <- inst[!duplicated(inst[, "Package"]), , drop = FALSE]
  deps <- strsplit(gsub("\\([^)]*\\)|\\s", "", paste(ifelse(is.na(inst[, "Depends"]), "", inst[, "Depends"]), ifelse(is.na(inst[, "Imports"]), "", inst[, "Imports"]), sep = ",")), ",")
  ok <- rownames(inst); names(deps) <- ok
  repeat { keep <- vapply(deps[ok], function(d) all(setdiff(d, c("", "R")) %in% ok), logical(1)); if (all(keep)) return(ok); ok <- ok[keep] }
}
# Everything the wanted packages depend on that is missing, or older than CRAN's in a library that is not ours.
resolve <- function(want, lib, ap) {
  all <- unique(c(want, unlist(tools::package_dependencies(want, ap, c("Depends", "Imports", "LinkingTo"), recursive = TRUE))))
  inst <- utils::installed.packages(); inst <- inst[!duplicated(inst[, "Package"]), , drop = FALSE]
  base <- rownames(inst)[inst[, "Priority"] %in% "base"]; all <- setdiff(intersect(all, rownames(ap)), base)
  fine <- vapply(all, function(p) p %in% rownames(inst) && (normalizePath(inst[p, "LibPath"], "/", FALSE) == normalizePath(lib, "/", FALSE) ||
    utils::compareVersion(inst[p, "Version"], ap[p, "Version"]) >= 0), logical(1))
  all[!fine]
}
# Ready-made packages (Windows and Mac): download them together, then unpack several at a time. One by one takes over twenty minutes.
install_together <- function(want, lib, type) {
  ap <- utils::available.packages(type = type); todo <- resolve(want, lib, ap); if (!length(todo)) return(invisible())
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

args <- commandArgs(trailingOnly = TRUE)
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
    want <- setdiff(intersect(want, needs), have)        # only packages the engine itself asks for
    if (!length(want)) { cat("Nothing to install.\nEPICANVAS_DONE 0\n"); quit(status = 0) }
    binary <- .Platform$OS.type == "windows" || Sys.info()[["sysname"]] == "Darwin"
    cat(sprintf("Installing %d package(s) and what they depend on into %s\n", length(want), lib))
    options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 600, Ncpus = max(1L, parallel::detectCores() - 1L))
    if (binary) { tryCatch(install_together(want, lib, "binary"), error = function(e) cat("Installing one at a time instead: ", conditionMessage(e), "\n", sep = "")); want_left <- setdiff(want, usable())
      # Also what those packages depend on: R itself only looks one level down for missing ones.
      if (length(want_left)) want_left <- unique(c(tryCatch(resolve(want_left, lib, utils::available.packages(type = "binary")), error = function(e) character()), want_left)) } else {
      # The same on Linux: what is missing further down comes first.
      deps <- tryCatch(unlist(tools::package_dependencies(want, utils::available.packages(), c("Depends", "Imports", "LinkingTo"), recursive = TRUE)), error = function(e) character())
      want_left <- unique(c(setdiff(deps, rownames(utils::installed.packages())), want)) }
    for (p in want_left) {
      if (!binary && p %in% usable()) next   # it came with an earlier one
      cat(if (p %in% want) "PACKAGE " else "Installing ", p, "\n", sep = "")
      tryCatch(utils::install.packages(p, lib = lib, type = if (binary) "binary" else getOption("pkgType"), quiet = FALSE),
               error = function(e) cat("FAILED ", p, ": ", conditionMessage(e), "\n", sep = ""))
    }
    left <- setdiff(want, usable())
    if (length(left)) cat("NOT_INSTALLED ", paste(left, collapse = ","), "\n", sep = "")
    cat("EPICANVAS_DONE ", length(left), "\n", sep = "")
  }
}
