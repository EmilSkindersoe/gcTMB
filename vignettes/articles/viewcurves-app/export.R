# Exports the viewcurves() app of the article "Exploring observed curves" with Shinylive into the
# built website, as <site>/viewcurves-app/, which the article embeds. Run from the package folder
# after building the site, as the pkgdown workflow does:
#   Rscript vignettes/articles/viewcurves-app/export.R docs
# The exported app (a few MB of Shinylive files) goes only into the website, not into the repository.
args <- commandArgs(trailingOnly=TRUE)
site <- if (length(args) > 0) args[1] else "docs"
if (!dir.exists(site)) stop("the site folder ", site, " does not exist; build the site first.")

app <- file.path(tempdir(), "viewcurves-app")
unlink(app, recursive=TRUE)
dir.create(app)
stopifnot(file.copy(c("vignettes/articles/viewcurves-app/app.R", "R/viewcurves.R", "R/palette.R", "R/typos.R",
                      "data/FabaHeights26.rda"), app))
# Every function the copied code calls must be defined there or come from shiny, ggplot2 or base R,
# since the rest of gcTMB is not in the browser; otherwise the site build stops here.
env <- new.env(parent=globalenv())
for (f in c("R/palette.R", "R/typos.R", "R/viewcurves.R")) sys.source(f, envir=env)
pkgs <- c("shiny", "ggplot2", "grDevices", "graphics", "stats", "utils", "methods", "base")
known <- function(g) exists(g, envir=env, inherits=FALSE) ||
  any(vapply(pkgs, function(p) exists(g, envir=asNamespace(p), inherits=FALSE), logical(1)))
used <- unique(unlist(lapply(as.list(env), function(fn) if (is.function(fn)) codetools::findGlobals(fn, merge=FALSE)$functions)))
missing <- Filter(Negate(known), used)
# functions of gcTMB used as objects, not called, e.g. formals(gcTMB)
if (requireNamespace("gcTMB", quietly=TRUE)){
  vars <- unique(unlist(lapply(as.list(env), function(fn) if (is.function(fn)) codetools::findGlobals(fn, merge=FALSE)$variables)))
  ns <- asNamespace("gcTMB")
  missing <- c(missing, Filter(function(g) !known(g) && exists(g, envir=ns, inherits=FALSE) && is.function(get(g, envir=ns)), vars))
}
if (length(missing) > 0) stop("the browser app of viewcurves() calls functions that are not copied into it: ",
                              paste(missing, collapse=", "), "; add their files to export.R and app.R.")
shinylive::export(app,file.path(site, "viewcurves-app"))
