# Clean-install validation is separate from producing a lockfile.
# Usage: Rscript environment/restore.R /path/to/empty/library
args <- commandArgs(trailingOnly=TRUE)
target <- if (length(args)) args[[1]] else "rlib"
if (!requireNamespace("renv", quietly=TRUE)) {
    stop("Bootstrap renv 1.3.1 first; see README. No installed analysis library is copied.")
}
stopifnot(as.character(packageVersion("renv")) == "1.3.1")
Sys.setenv(R_MAKEVARS_USER=normalizePath("environment/Makevars"))
# Conda's ImageMagick headers/libraries may already be present while pkg-config
# searches only the OS prefix. Include the active R prefix, not a machine path.
r_prefix <- dirname(dirname(R.home()))
pkg_dirs <- c(file.path(r_prefix, "lib", "pkgconfig"),
              strsplit(Sys.getenv("PKG_CONFIG_PATH"), .Platform$path.sep, fixed=TRUE)[[1]])
Sys.setenv(PKG_CONFIG_PATH=paste(unique(pkg_dirs[nzchar(pkg_dirs)]),
                               collapse=.Platform$path.sep))
# Activation replaces the image's large system library with renv's base/
# recommended-only sandbox. Without activation, restore can incorrectly appear
# complete by finding preinstalled image packages outside the target library.
renv::load(project=getwd())
base_desc <- installed.packages(lib.loc=.Library)
stopifnot(all(base_desc[, "Priority"] %in% c("base", "recommended")))
dir.create(target, recursive=TRUE, showWarnings=FALSE)
target <- normalizePath(target)
renv::restore(project=getwd(), lockfile="environment/renv.lock",
              library=target, prompt=FALSE, clean=TRUE)
lock <- renv::lockfile_read("environment/renv.lock")
rows <- lapply(names(lock$Packages), function(pkg) {
    description <- file.path(target, pkg, "DESCRIPTION")
    location <- "restored library"
    if (!file.exists(description)) {
        description <- file.path(.Library, pkg, "DESCRIPTION")
        if (!file.exists(description)) stop("Package not restored: ", pkg)
        location <- "R base/recommended sandbox"
    }
    desc <- read.dcf(description)
    observed <- desc[1, "Version"]
    expected <- lock$Packages[[pkg]]$Version
    if (observed != expected) stop("Version mismatch: ", pkg)
    data.frame(package=pkg, expected=expected, installed=observed,
               source=lock$Packages[[pkg]]$Source, location=location)
})
dir.create("work", showWarnings=FALSE)
write.csv(do.call(rbind, rows), "work/renv_restore_versions.csv", row.names=FALSE)
.libPaths(c(target, .Library))
for (pkg in c("GSVA", "msigdbr", "tidyestimate", "CMScaller", "openxlsx")) {
    library(pkg, character.only=TRUE)
}
stopifnot(as.character(packageVersion("GSVA")) == "2.0.0",
          as.character(packageVersion("msigdbr")) == "26.1.1",
          as.character(packageVersion("tidyestimate")) == "1.1.0",
          as.character(packageVersion("CMScaller")) == "2.0.1")
cat("All", length(rows), "locked versions verified in the restored library or R sandbox;",
    "primary R namespaces loaded. Statistical output validation is separate.\n")
