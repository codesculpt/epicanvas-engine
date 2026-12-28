# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Package versions that do not fit together. R keeps a package in memory from the first method that uses it. When a newer
# version is installed after that, R can neither use the new one nor let go of the old one, and every later method that
# needs it fails. Only a new R process helps. So the engine asks for one before it runs anything, and once more when a
# request met a conflict it could not foresee. The app starts R again with the project as it was and repeats the request.

# Packages in memory whose installed version is now another one. Looks again only after a library folder has changed.
changed_packages <- function() {
  at <- file.mtime(.libPaths()); if (identical(at, .E$libraries_at)) return(.E$changed)
  on_disk <- function(k) { f <- file.path(.libPaths(), k, "Meta", "package.rds"); f <- f[file.exists(f)]; if (length(f)) tryCatch(readRDS(f[1])$DESCRIPTION[["Version"]], error = function(e) NA_character_) else NA_character_ }
  k <- setdiff(loadedNamespaces(), "base"); now <- vapply(k, on_disk, ""); mem <- vapply(k, function(x) as.character(getNamespaceVersion(x)), "")
  .E$changed <- k[!is.na(now) & now != mem]; .E$libraries_at <- at; .E$changed
}
CONFLICT <- paste0("cannot be unloaded|is already loaded, but .* is required|is being loaded, but .* is required|",
  "lazy-load database .* is corrupt|unable to load shared object|undefined symbol|maximal number of DLLs")
is_conflict <- function(said) grepl(CONFLICT, gsub("\\s+", " ", said))
# For people, when a new R process met the conflict as well: the packages on disk do not fit each other.
conflict_text <- function(said) {
  need <- .E$needs_now; if (!length(need)) return(said)
  paste0("NEEDS_PACKAGES ", paste(need, collapse = ","), "\nSome of the free add-ons for R on this computer do not fit together. Epicanvas can fetch a set that does, and your own R stays as it is. R said: ", gsub("\\s+", " ", sub("^.*(R said|Technical detail): ", "", said)))
}
# Answers one request. `restart` asks the app for a new R process and for the same request again, marked `again`.
answer <- function(req) {
  first <- !isTRUE(req$again) && req$method != "project.keep"; .E$needs_now <- NULL
  if (first && length(changed_packages())) return(list(id = req$id, ok = FALSE, restart = TRUE, error = "R has to start again, because its add-ons have changed."))
  tryCatch(list(id = req$id, ok = TRUE, result = handle(req)), error = function(e) {
    said <- conditionMessage(e); if (!is_conflict(said)) return(list(id = req$id, ok = FALSE, error = said))
    list(id = req$id, ok = FALSE, restart = first, error = conflict_text(said)) })
}
