#' Parallel computation in gcTMB
#'
#' The functions of gcTMB that fit a model many times, \code{\link{bootstrap}},
#' \code{\link{anova.gcTMB}} with \code{test = "boot"} and \code{\link{drop1.gcTMB}} (and the functions that compute a bootstrap
#' sample, e.g. \code{\link{confint.gcTMB}} with \code{method = "boot"}), can run their fits in
#' parallel, through the package future. Except for \code{\link{fitmodels}}, which starts background
#' R sessions of its own when no plan is set (\code{parallel=TRUE}), gcTMB does not choose how: without
#' the packages future and future.apply, or with the default plan of future,
#' \code{future::plan(future::sequential)}, the fits run one after another, with a message when they
#' are expected to take more than a minute; after \code{future::plan(future::multisession)} they are spread over
#' background R sessions, as many as \code{parallelly::availableCores()} (which respects the CPU
#' limits of containers, cloud machines and job schedulers such as Slurm), or the number given by
#' \code{workers}. The plan holds for the R session until it is changed, and other plans of future
#' (e.g. on a cluster through future.batchtools or future.mirai) work the same way.
#'
#' The fits do not depend on the plan: the simulated data are drawn before the fits are sent out, so
#' the results are the same for the same \code{seed}, in parallel or not. The workers load the
#' installed version of gcTMB, so after \code{devtools::load_all()} parallel fits use the installed
#' version, not the loaded one. Starting the workers and sending them the data takes a few seconds,
#' so a few quick fits can be faster without a plan.
#'
#' With \code{progress = TRUE}, a progress bar shows the number of fits done, also from the workers if
#' the package progressr is installed; without progressr, the progress bar is shown only when the
#' fits run one after another.
#'
#' @examples
#' \dontrun{
#' fit <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
#' future::plan(future::multisession, workers=4)
#' b <- bootstrap(fit, nsim=1000, seed=1)
#' future::plan(future::sequential)
#' }
#' @name gcTMB-parallel
#' @aliases gcTMB_parallel
NULL

# FUN applied to each element of X, as lapply, in parallel when future.apply is installed and a
# parallel plan of future is set, one after another otherwise. FUN and the arguments in ... are sent
# to the workers, so they must not hold fitted objects, whose TMB external pointers do not survive
# serialisation: send the plain data of the TMB objects (see refitspec). With progress, a progress
# bar counts the elements done: through progressr if installed, otherwise a text progress bar when
# running one after another
gcapply <- function(X, FUN, ..., progress=interactive(), what="fits"){
  n <- length(X)
  par <- parallelplan()
  useprogressr <- progress && n > 0 && requireNamespace("progressr", quietly=TRUE)
  if (!par){
    # one after another: after the first element, a message if all of them would take more than a
    # minute, as a parallel plan could then save time
    t0 <- proc.time()[["elapsed"]]
    k <- 0L
    timed <- function(x){
      out <- FUN(x, ...)
      k <<- k + 1L
      if (k == 1L && n > 1) serialmessage(n, (proc.time()[["elapsed"]] - t0)*n, what)
      out
    }
    if (useprogressr){
      return(progressr::with_progress({
        p <- progressr::progressor(steps=n)
        lapply(X, function(x){
          on.exit(p())
          timed(x)
        })
      }))
    }
    pb <- progressbar(n, progress)
    on.exit(pb$close())
    return(lapply(X, function(x){
      on.exit(pb$tick())
      timed(x)
    }))
  }
  if (useprogressr){
    return(progressr::with_progress({
      p <- progressr::progressor(steps=n)
      future.apply::future_lapply(X, function(x, ...){
        on.exit(p())
        FUN(x, ...)
      }, ..., future.seed=FALSE)
    }))
  }
  future.apply::future_lapply(X, FUN, ..., future.seed=FALSE)
}

# the message of n jobs (what, e.g. "fits") that run one after another and are expected to take est
# seconds in all: only above a minute, when a parallel plan could save time
serialmessage <- function(n, est, what="fits"){
  if (!is.finite(est) || est <= 60) return(invisible(FALSE))
  t <- if (est < 3600) sprintf("%.0f min", est/60) else sprintf("%.1f h", est/3600)
  message("gcTMB: the ", n, " ", what, " take about ", t, " one after another. ",
          if (requireNamespace("future.apply", quietly=TRUE)) "In parallel they would take a fraction of that: set a plan before the call, e.g. future::plan(future::multisession), see ?gcTMB_parallel."
          else "Installed, the packages future and future.apply can run them in parallel, see ?gcTMB_parallel.")
  invisible(TRUE)
}

# TRUE when future.apply is installed and the plan of future is not sequential
parallelplan <- function(){
  if (!requireNamespace("future.apply", quietly=TRUE)) return(FALSE)
  !inherits(future::plan(), "sequential")
}
