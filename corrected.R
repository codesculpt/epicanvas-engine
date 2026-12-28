# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Saved results made before a method was corrected. corrected.csv says which method, the first version with
# right numbers, when a result is affected and what was wrong. Nothing is changed or run again by itself.

ENGINE_VERSION <- "1.0.2"  # the same as in app/package.json, checked by tests/features.mjs

corrections <- function() {
  if (is.null(.E$corrected)) { f <- file.path(.dir, "corrected.csv")
    .E$corrected <- if (file.exists(f)) utils::read.csv(f, colClasses = "character", encoding = "UTF-8") else data.frame(method = character(), version = character(), when = character(), what = character()) }
  .E$corrected
}
# Results saved before 1.0.2 do not say which version made them. A value that is not a version counts as unknown.
made_before <- function(made_with, version) {
  v <- if (is.character(made_with) && length(made_with) == 1) numeric_version(made_with, strict = FALSE) else NA
  is.na(v) || v < numeric_version(version)
}
corrected_since <- function(a) {
  k <- corrections(); k <- k[k$method %in% a$method, , drop = FALSE]
  k <- k[vapply(k$version, function(v) made_before(a$made_with, v), TRUE), , drop = FALSE]
  if (!nrow(k)) return(NULL)
  # Some faults touched every result of a method, most only certain cases.
  list(version = as.character(max(numeric_version(k$version))), always = any(grepl("^every run$|\\balways\\b", k$when)), faults = lapply(seq_len(nrow(k)), function(i) list(method = k$method[i], when = k$when[i], what = k$what[i])))
}
# Data read by an earlier version. Reading the file again is the only way to know, so this asks the person to check.
# The rows of corrected.csv for data are data.import.text (CSV and other text files), data.import.excel and data.merge.
corrected_data <- function(d) {
  if (is.null(d) || isTRUE(d$absent)) return(NULL)
  ext <- tolower(tools::file_ext(sub(", fetched .*$", "", as.character(d$source$label %||% ""))))
  # Identifiers of 16 digits or more were rounded, also when they came through a connection.
  long_numbers <- any(vapply(d$raw, function(v) is.numeric(v) && any(abs(v) >= 2^53, na.rm = TRUE), TRUE))
  kind <- c(if (ext %in% c("csv", "tsv", "txt") || long_numbers) "data.import.text", if (ext %in% c("xlsx", "xls")) "data.import.excel",
            if (any(vapply(d$steps, function(s) grepl("^df <- merge\\(", s$code), TRUE))) "data.merge")
  corrected_since(list(method = kind, made_with = d$made_with))
}
data_checked <- function(name) { get_df(name); .E$data[[name]]$made_with <- ENGINE_VERSION; data_summary(name) }
corrected_line <- function(a) if (is.null(k <- corrected_since(a))) "" else
  sprintf(if (k$always) " These numbers may be wrong: this method was corrected in Epicanvas %s and this result is older. Run it again." else " This method was corrected for some cases in Epicanvas %s and this result is older. Run it again to be sure.", k$version)
