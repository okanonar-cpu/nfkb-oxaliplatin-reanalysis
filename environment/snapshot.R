# Capture the complete dependency closure of the R stages, not a hand-written
# list of top-level packages. Run only after pinned sources are installed.
.libPaths(c("rlib", .libPaths()))
stopifnot(requireNamespace("renv", quietly=TRUE))
stopifnot(as.character(packageVersion("GSVA")) == "2.0.0",
          as.character(packageVersion("msigdbr")) == "26.1.1",
          as.character(packageVersion("tidyestimate")) == "1.1.0",
          as.character(packageVersion("CMScaller")) == "2.0.1")
renv::snapshot(project=getwd(),
               library=.libPaths(),
               packages=c("GSVA", "msigdbr", "tidyestimate", "CMScaller",
                          "openxlsx", "renv"),
               lockfile="environment/renv.lock",
               prompt=FALSE, force=TRUE)
lock <- renv::lockfile_read("environment/renv.lock")
cat("Locked packages:", length(lock$Packages), "\n")
cat("CMScaller commit:", lock$Packages$CMScaller$RemoteSha, "\n")
stopifnot(length(lock$Packages) > 30,
          !is.null(lock$Packages$CMScaller$RemoteSha))
