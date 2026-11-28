# Install renv 1.3.1 (the version recorded in environment/renv.lock) into a
# bootstrap library. The source tarball is taken by version, from the current
# CRAN directory or, once a newer renv is released, from the CRAN archive.
# Usage: Rscript environment/bootstrap_renv.R bootstrap
args <- commandArgs(trailingOnly=TRUE)
lib <- if (length(args)) args[[1]] else "bootstrap"
version <- "1.3.1"
dir.create(lib, recursive=TRUE, showWarnings=FALSE)
cran <- "https://cloud.r-project.org/src/contrib/"
tarball <- paste0("renv_", version, ".tar.gz")
urls <- c(paste0(cran, tarball), paste0(cran, "Archive/renv/", tarball))
dest <- file.path(tempdir(), tarball)
ok <- FALSE
for (u in urls) {
    ok <- tryCatch(download.file(u, dest, mode="wb", quiet=TRUE) == 0,
                   error=function(e) FALSE, warning=function(w) FALSE)
    if (ok) break
}
if (!ok) stop("Could not download ", tarball, " from CRAN or the CRAN archive")
install.packages(dest, repos=NULL, type="source", lib=lib)
installed <- as.character(packageVersion("renv", lib.loc=lib))
if (installed != version) stop("renv ", installed, " installed; ", version, " required")
cat("renv", installed, "installed in", normalizePath(lib), "\n")
