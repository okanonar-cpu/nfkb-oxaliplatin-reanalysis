# Compare function bodies/formals and the actual NTP template before/after
# replacing an unprovenanced local CMScaller installation with a pinned source.
.libPaths(c("rlib", .libPaths()))
ns <- asNamespace("CMScaller")
fns <- Filter(function(n) is.function(get(n, ns)), ls(ns, all.names=TRUE))
template_env <- new.env()
data("templates.CMS",package="CMScaller",envir=template_env)
snapshot <- list(
    functions=setNames(lapply(sort(fns), function(n) {
        f <- get(n, ns)
        list(body=deparse(body(f)), formals=deparse(formals(f)))
    }), sort(fns)),
    templates=get("templates.CMS", template_env))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2) stop("Usage: cms_identity.R save|compare path.rds")
if(args[1]=="save") {
    saveRDS(snapshot,args[2])
    cat("Saved",length(snapshot$functions),"function definitions and CMS template.\n")
} else if(args[1]=="compare") {
    before <- readRDS(args[2])
    stopifnot(identical(before,snapshot))
    cat("Pinned source has identical function bodies/formals and CMS template.\n")
} else stop("Unknown action")
