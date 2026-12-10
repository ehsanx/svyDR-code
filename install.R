args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript install.R [--verify | svytmle-source.tar.gz]")
library_dir <- Sys.getenv("SVY_LIB", "rlib")
if (identical(args, "--verify")) {
  if (!dir.exists(library_dir)) stop("R library not found: ", library_dir)
} else {
  dir.create(library_dir, recursive = TRUE, showWarnings = FALSE)
}
library_dir <- normalizePath(library_dir, winslash = "/", mustWork = TRUE)
.libPaths(c(library_dir, .libPaths()))
versions <- c(survey = "4.4-8", SuperLearner = "2.0-29", tmle = "2.1.1",
              gam = "1.22-6", glmnet = "4.1-10", nnls = "1.6", ranger = "0.18.0")
revision <- "859d5b2b2d48e64bffc6da3eafe39d5db3936458"
archive_sha <- "41bf20194d6c6ba0a10b5934021238d2c12ee048c3291d8dbd071e6aa12659ed"

installed_version <- function(package) {
  path <- find.package(package, quiet = TRUE)
  if (!length(path)) return(NA_character_)
  as.character(package_version(read.dcf(file.path(path[1L], "DESCRIPTION"), fields = "Version")[1L, 1L]))
}

matches_version <- function(package, target) {
  identical(installed_version(package), as.character(package_version(target)))
}

if (!identical(args, "--verify")) {
  if (length(args)) {
    archive <- normalizePath(args[1], mustWork = TRUE)
    if (!identical(unname(tools::sha256sum(archive)), archive_sha)) stop("The source archive does not match the recorded SHA-256.")
  }
  cran <- "https://cran.r-project.org"
  missing <- names(versions)[!mapply(matches_version, names(versions), versions)]
  if (length(missing) || !length(args)) {
    if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", lib = library_dir, repos = cran)
    for (package in missing) remotes::install_version(package, version = versions[[package]],
                                                       lib = library_dir, repos = cran, upgrade = "never")
  }
  if (length(args)) {
    install.packages(archive, lib = library_dir, repos = NULL, type = "source", INSTALL_opts = "--no-docs")
  } else {
    remotes::install_github("ehsanx/svytmle", ref = revision, auth_token = NULL,
                            lib = library_dir, upgrade = "never")
  }
}

versions <- c(versions, svytmle = "0.1.3.9000")
wrong <- names(versions)[!mapply(matches_version, names(versions), versions)]
if (length(wrong)) stop("Missing or differing package versions: ", paste(wrong, collapse = ", "))
if (!identical(args, "--verify") && !length(args)) {
  installed_sha <- unname(read.dcf(file.path(library_dir, "svytmle", "DESCRIPTION"), fields = "RemoteSha")[1L, 1L])
  if (!identical(installed_sha, revision)) stop("The installed svytmle revision differs from the analysis revision.")
}
for (package in names(versions)) cat(package, installed_version(package), "\n")
