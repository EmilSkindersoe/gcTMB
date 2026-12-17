#' Parallel computation in gcTMB
#'
#' The functions of gcTMB that fit a model many times, \code{\link{bootstrap}},
#' \code{\link{anova.gcTMB}} with \code{test = "boot"} and \code{\link{drop1.gcTMB}} (and the functions that compute a bootstrap
#' sample, e.g. \code{\link{confint.gcTMB}} with \code{method = "boot"}, and \code{\link{createmodel}}), can run their fits in
#' parallel, through the package future.
#'
#' \strong{How the fits are run.} With a plan of future set by the user, e.g.
#' \code{future::plan(future::multisession)}, the fits are spread over its workers (background R
#' sessions, as many as \code{parallelly::availableCores()}, which respects the CPU limits of
#' containers, cloud machines and job schedulers such as Slurm, or the number given by
#' \code{workers}). The plan holds for the R session until it is changed, and other plans of future
#' (e.g. on a cluster through future.batchtools or future.mirai) work the same way. Without a plan
#' (the default of future, \code{future::plan(future::sequential)}), the first fit runs in the session
#' itself, which shows how long all of them would take one after another. If that is more than a
#' minute, gcTMB offers to run the rest in parallel, in an interactive session:
#' \preformatted{gcTMB: the 500 bootstrap fits take about 12 min one after another.
#' Run the remaining 499 in parallel? [Y/n/number of workers, default 31; add 'always' to keep the answer]:}
#' Enter (or y) uses the number of cores less one, a number that many workers, and n runs them one
#' after another; after a no, gcTMB does not ask again in the session (\code{ncores} or the option below
#' still run fits in parallel). With "always" (e.g. \code{8 always} or \code{n always}) the answer holds for the
#' rest of the session, as the option \code{gcTMB.parallel}, which can also be set beforehand:
#' \code{options(gcTMB.parallel = 8)} runs long series of fits on 8 workers without asking (also in
#' scripts and with Rscript), \code{TRUE} on the number of cores less one, and \code{FALSE} one after
#' another without asking. gcTMB starts these workers itself and closes them when the fits are done.
#' Outside an interactive session, and without the option, the fits run one after another, with a
#' message when they take more than a minute. \code{\link{fitmodels}} starts workers of its own
#' with \code{parallel = TRUE} (its default) and never asks.
#'
#' \strong{ncores.} \code{bootstrap}, \code{anova}, \code{drop1} and \code{createmodel} have an argument
#' \code{ncores} that sets the workers of the call, whatever the plan and the option: \code{ncores = 1}
#' runs the fits one after another without asking, and \code{ncores = 8} on 8 background workers, started
#' at the start of the call and closed at its end, so that the rounds of refits of \code{createmodel} share
#' them. NULL (the default) leaves the decision to the plan, the option and the question above. In
#' \code{createmodel} without \code{ncores}, the question is asked for each round of refits that would
#' take more than a minute, judged from the fitting time of the current model, so that it comes up when
#' the model has grown slow to fit even if the first rounds ran one after another; the workers then
#' serve that round only. Functions that compute a bootstrap sample themselves, e.g.
#' \code{confint(method = "boot")}, take one through their argument \code{boot}:
#' \code{confint(fit, method = "boot", boot = bootstrap(fit, ncores = 8))}.
#'
#' \strong{Stopping.} The fits are sent to the workers a few at a time, and the session waits for
#' them in R, so that the Stop button of RStudio or Esc interrupts it at once. The fits still running
#' are cancelled (on Windows their workers are ended, and future starts new ones when they are next
#' needed, which takes a few seconds), and the workers gcTMB started are closed. \code{bootstrap},
#' \code{anova(test = "boot")} and \code{drop1(test = "boot")} then return their results from the
#' fits that were finished, with a warning; the other functions stop with an error, as their results
#' need every fit.
#'
#' The fits do not depend on the plan: the simulated data are drawn before the fits are sent out, so
#' the results are the same for the same \code{seed}, in parallel or not. The workers load the
#' installed version of gcTMB, so after \code{devtools::load_all()} parallel fits use the installed
#' version, not the loaded one. Starting the workers and sending them the data takes a few seconds,
#' so a few quick fits can be faster without a plan.
#'
#' \strong{When it asks.} \code{bootstrap}, \code{anova(test = "boot")} and \code{drop1} expect their
#' fits to take about as long as the optimisation of the fit they refit (\code{fit$runtime}, see
#' \code{\link{gcTMB}}), and ask before the first fit; fits made before gcTMB 0.2.9 have no runtime,
#' and the first fit is then timed first.
#'
#' \strong{Progress bar.} With \code{progress = TRUE}, in parallel or not:
#' \preformatted{\[=============>          \] 312/500  62%  0.8 s per fit (original fit took 0.6 s)  ~2 min left  4 failed}
#' The bar is green while fewer than 5\% of the fits failed (did not converge), orange from 5\% and
#' red from 25\%: many failed refits bias the bootstrap intervals and p-values, so it may be worth
#' stopping and checking the model. The time per fit is compared with the fitting time of the
#' original fit, shown as "original fit took": green below twice that time, yellow below five times,
#' magenta above, as much slower refits point to simulated data that are hard to fit. The time per
#' fit is the elapsed time divided by the fits done, so in parallel it includes starting the workers. The colours follow those of \code{verbose} and are left out
#' in the same cases, e.g. in knitr or with \code{options(gcTMB.colour = FALSE)}.
#'
#' @examples
#' \dontrun{
#' fit <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
#' future::plan(future::multisession, workers=4)
#' b <- bootstrap(fit, nsim=1000, seed=1)
#' future::plan(future::sequential)
#' # or: long series of fits on 8 workers started by gcTMB, without asking
#' options(gcTMB.parallel=8)
#' b <- bootstrap(fit, nsim=1000, seed=1)
#' }
#' @name gcTMB-parallel
#' @aliases gcTMB_parallel
NULL

# FUN applied to each element of X, as lapply. With a parallel plan of future, the elements are sent
# to its workers a few at a time (chunkapply). Without one, gcTMB can run them on workers that it
# starts and closes itself if all of them would take more than a minute (parallelchoice; offer=FALSE
# never does): judged before the first element from ref, the expected seconds of one element (e.g. the
# fitting time of the fit that is refitted, see fitsecs), otherwise from the first element, which then
# runs in the session. FUN and the arguments in ... are sent to the workers, so they must not hold
# fitted objects, whose TMB external pointers do not survive serialisation: send the plain data of
# the TMB objects (see refitspec). An argument strip in ... is set to TRUE for the elements run on
# workers (fitmodeljob then returns the fit without its TMB object, for rebuildfit).
#
# With progress, a progress bar (fitbar) counts the elements done, with the time per element (coloured
# against ref) and the time left, and is coloured by the share of failed elements, those for which
# failed(result) is TRUE.
#
# An interrupt (Esc, the Stop button of RStudio) cancels the running fits and closes the workers that
# gcTMB started. With partial=TRUE, the elements finished so far are returned, the others NULL, with a
# warning and the attribute "done" (a logical vector); otherwise gcapply stops with an error.
gcapply <- function(X, FUN, ..., progress=TRUE, what="fits", offer=TRUE, partial=FALSE, ref=NULL, failed=NULL){
  n <- length(X)
  res <- vector("list", n)
  if (n == 0) return(res)
  dots <- list(...)
  done <- rep(FALSE, n)
  pb <- NULL
  oplan <- NULL
  on.exit({
    if (!is.null(pb)) pb$close()
    # closes the workers gcTMB started
    if (!is.null(oplan)) future::plan(oplan)
  }, add=TRUE)
  isfailed <- function(v) !is.null(failed) && isTRUE(tryCatch(failed(v), error=function(e) FALSE))
  # one element done: its result v and its time in seconds
  record <- function(i, v, secs){
    res[i] <<- list(v)
    done[i] <<- TRUE
    pb$update(secs, isfailed(v))
  }
  ownworkers <- function(k){
    oplan <<- future::plan(future::multisession, workers=k)
    TRUE
  }
  hasref <- is.numeric(ref) && length(ref) == 1 && is.finite(ref)
  if (!hasref) ref <- NULL
  run <- function(){
    par <- parallelplan()
    pb <<- fitbar(n, progress && n > 1, ref=ref)
    if (!par && n > 1 && hasref){
      # the expected time from the fit: decided before the first element
      k <- parallelchoice(n, ref*n, what, offer, rest=n)
      if (k > 1) par <- ownworkers(k)
    }
    if (!par){
      t0 <- proc.time()[["elapsed"]]
      v <- FUN(X[[1]], ...)
      s <- proc.time()[["elapsed"]] - t0
      if (n > 1 && !hasref){
        k <- parallelchoice(n, s*n, what, offer)
        if (k > 1) par <- ownworkers(k)
      }
      record(1, v, s)
    }
    todo <- which(!done)
    if (par){
      pb$workers(future::nbrOfWorkers())
      wdots <- dots
      if ("strip" %in% names(wdots)) wdots$strip <- TRUE
      chunkapply(X, todo, FUN, wdots, function(idx, v, secs) for (j in seq_along(idx)) record(idx[j], v[[j]], secs[j]))
    } else {
      for (i in todo){
        t0 <- proc.time()[["elapsed"]]
        v <- FUN(X[[i]], ...)
        record(i, v, proc.time()[["elapsed"]] - t0)
      }
    }
  }
  interrupted <- FALSE
  tryCatch(run(), interrupt=function(e) interrupted <<- TRUE)
  if (!interrupted) return(res)
  if (!is.null(pb)){
    pb$close()
    pb <- NULL
  }
  if (!partial || !any(done))
    stop("interrupted after ", sum(done), " of ", n, " ", what, call.=FALSE)
  warning("interrupted after ", sum(done), " of ", n, " ", what, ": the results use the ", sum(done), " that were finished", call.=FALSE)
  attr(res, "done") <- done
  res
}

# the elements todo of X on the workers of the current plan: in chunks of a few elements, at most one
# chunk per worker at a time, about four chunks per worker in all, so that an interrupt loses little
# and lands at once (the session waits in R, by Sys.sleep, not inside the sockets). collect(idx, v,
# secs) is called with the results of each chunk as it comes back, and the seconds each element took
# on its worker. On exit, also by an interrupt, the chunks still running are cancelled
chunkapply <- function(X, todo, FUN, dots, collect){
  nw <- max(1L, as.integer(future::nbrOfWorkers()))
  size <- max(1L, ceiling(length(todo)/(4*nw)))
  chunks <- split(todo, ceiling(seq_along(todo)/size))
  # the expression each worker evaluates, with the globals xs, FUN and args of the chunk: the results
  # and the seconds of each element
  chunkexpr <- quote(lapply(xs, function(x){
    t0 <- proc.time()[["elapsed"]]
    v <- do.call(FUN, c(list(x), args))
    list(v=v, secs=proc.time()[["elapsed"]] - t0)
  }))
  running <- list()
  on.exit(for (r in running) try(future::cancel(r$f), silent=TRUE), add=TRUE)
  nxt <- 1L
  while (nxt <= length(chunks) || length(running) > 0){
    while (nxt <= length(chunks) && length(running) < nw){
      idx <- chunks[[nxt]]
      f <- future::future(chunkexpr, substitute=FALSE, globals=list(xs=X[idx], FUN=FUN, args=dots), packages="gcTMB", seed=FALSE)
      running[[length(running) + 1L]] <- list(f=f, idx=idx)
      nxt <- nxt + 1L
    }
    fin <- which(vapply(running, function(r) future::resolved(r$f), logical(1)))
    if (length(fin) == 0){
      Sys.sleep(0.05)
      next
    }
    for (j in fin){
      out <- future::value(running[[j]]$f)
      collect(running[[j]]$idx, lapply(out, function(o) o$v), vapply(out, function(o) o$secs, numeric(1)))
    }
    running <- running[-fin]
  }
  invisible(NULL)
}

# the number of workers for the rest fits of n still to run (all n when decided before the first,
# n - 1 after it), which one after another take est seconds in all:
# 1 (one after another) below a minute, with offer=FALSE, or without future; otherwise the option
# gcTMB.parallel if set (a number of workers, TRUE for the cores less one, FALSE for one after
# another), else the answer to a question in an interactive session, else 1 with a message
# the state of the session: declined, TRUE once the question of parallelchoice was answered no
parallelstate <- new.env(parent=emptyenv())
# whether the question can be asked (an interactive session, not knitting), and the question itself,
# separate so that the tests can replace them
canask <- function() interactive() && !isTRUE(getOption("knitr.in.progress"))
askuser <- function(prompt) readline(prompt)

parallelchoice <- function(n, est, what="fits", offer=TRUE, rest=n - 1L){
  if (!offer || !is.finite(est) || est <= 60 || rest < 2) return(1L)
  if (!requireNamespace("future", quietly=TRUE)){
    serialmessage(n, est, what)
    return(1L)
  }
  rest <- as.integer(rest)
  cores <- as.integer(parallelly::availableCores())
  default <- as.integer(max(1L, min(cores - 1L, rest)))
  opt <- gcTMBoption("gcTMB.parallel")
  if (!is.null(opt)){
    if (isFALSE(opt)) return(1L)
    if (isTRUE(opt)) return(default)
    if (is.numeric(opt) && length(opt) == 1 && is.finite(opt) && opt >= 1) return(as.integer(min(opt, rest)))
    stop("the option gcTMB.parallel must be TRUE, FALSE or a number of workers.", call.=FALSE)
  }
  # a no to an earlier question holds for the rest of the session: no question, no message
  if (isTRUE(parallelstate$declined)) return(1L)
  if (default < 2 || !canask()){
    serialmessage(n, est, what)
    return(1L)
  }
  message("gcTMB: the ", n, " ", what, " take about ", durationtext(est), " one after another.")
  a <- tolower(trimws(askuser(sprintf("%s in parallel? [Y/n/number of workers, default %d; add 'always' to keep the answer]: ",
                                       if (rest == n) "Run them" else paste("Run the remaining", rest), default))))
  always <- grepl("always", a, fixed=TRUE)
  a <- trimws(sub("always", "", a, fixed=TRUE))
  k <- if (a %in% c("", "y", "yes")) default
       else if (a %in% c("n", "no")){
         parallelstate$declined <- TRUE
         message("gcTMB: the ", what, " run one after another, and gcTMB will not ask again in this session; ",
                 "ncores or options(gcTMB.parallel = ...) still run fits in parallel.")
         1L
       }
       else if (grepl("^[0-9]+$", a)) max(1L, min(as.integer(a), cores, rest))
       else {
         message("gcTMB: answer not understood; the ", what, " run one after another.")
         return(1L)
       }
  if (always) options(gcTMB.parallel=if (k > 1) as.integer(k) else FALSE)
  as.integer(k)
}

# the seconds that a refit of fit from its estimates is expected to take: the time of its own
# optimisation (fit$runtime, NULL for fits from versions before 0.2.9)
fitsecs <- function(fit){
  rt <- fit$runtime
  if (is.null(rt) || !"fitting" %in% names(rt)) NULL else rt[["fitting"]]
}

# the progress bar of n fits, on one line of the console, redrawn by update(secs, failed) after each fit
# with its time in seconds and whether it failed:
#   [=============>          ] 312/500  62%  0.8 s per fit (original fit took 0.6 s)  ~2 min left  4 failed
# The bar is green while fewer than 5% of the fits done failed, orange from 5%, red from 25%, as a
# bootstrap with many failed refits is biased. The mean time per fit is green below twice ref (the
# expected seconds of one fit, e.g. the fitting time of the fit refitted), yellow below five times,
# magenta above, as much slower refits point to data that are hard to fit; uncoloured without ref.
# The time left is from the elapsed time of the fits so far (with workers, the fits run side by side).
# Colours as the progress messages of verbose (usecolour). show=FALSE: a bar that does nothing
fitbar <- function(n, show, ref=NULL, clock=function() proc.time()[["elapsed"]], width=NULL){
  noop <- list(update=function(secs, failed=FALSE) invisible(), workers=function(k) invisible(), close=function() invisible())
  # no bar in a knitted document, which keeps every redraw of the line
  if (!show || n < 1 || isTRUE(getOption("knitr.in.progress"))) return(noop)
  col <- progcolours(usecolour("output"))
  done <- 0L
  nfail <- 0L
  total <- 0
  t0 <- clock()
  done0 <- 0L
  drawn <- FALSE
  last <- 0L
  fmt <- function(s) if (s < 1) sprintf("%.2f s", s) else if (s < 60) sprintf("%.1f s", s)
                     else sprintf("%d min %02d s", as.integer(s %/% 60), as.integer(round(s %% 60)))
  left <- function(s) if (s < 1) "<1 s left" else if (s < 60) sprintf("~%.0f s left", s) else paste0("~", durationtext(s), " left")
  draw <- function(){
    w <- if (is.null(width)) max(10L, min(30L, getOption("width", 80L) - 60L)) else width
    k <- floor(w*done/n)
    bar <- paste0(strrep("=", k), if (k < w) ">" , strrep(" ", max(0L, w - k - 1L)))
    share <- nfail/max(done, 1L)
    bar <- (if (share >= 0.25) col$red else if (share >= 0.05) col$orange else col$green)(bar)
    per <- total/done
    pertext <- paste(fmt(per), "per fit")
    if (!is.null(ref)){
      ratio <- per/ref
      pertext <- paste0((if (ratio < 2) col$green else if (ratio < 5) col$yellow else col$magenta)(pertext), " (original fit took ", fmt(ref), ")")
    }
    el <- clock() - t0
    parts <- c(sprintf("[%s] %d/%d %3.0f%%", bar, done, n, 100*done/n), pertext,
               if (done < n && done > done0 && el > 0) left(el/(done - done0)*(n - done)),
               if (nfail > 0) (if (share >= 0.25) col$red else if (share >= 0.05) col$orange else identity)(paste(nfail, "failed")))
    line <- paste(parts, collapse="  ")
    # padded over the previous line, which may have been longer
    nc <- nchar(gsub("\033\\[[0-9;]*m", "", line))
    cat("\r", line, strrep(" ", max(0L, last - nc)), sep="")
    last <<- nc
    drawn <<- TRUE
    utils::flush.console()
  }
  list(
    update=function(secs, failed=FALSE){
      done <<- done + 1L
      total <<- total + secs
      if (isTRUE(failed)) nfail <<- nfail + 1L
      draw()
    },
    # the time left is measured from here, when the workers start
    workers=function(k){
      t0 <<- clock()
      done0 <<- done
    },
    close=function() if (drawn){
      cat("\n")
      drawn <<- FALSE
    }
  )
}

# the message of n jobs (what, e.g. "fits") that run one after another and are expected to take est
# seconds in all: only above a minute, when a parallel plan could save time
serialmessage <- function(n, est, what="fits"){
  if (!is.finite(est) || est <= 60) return(invisible(FALSE))
  message(wraptext("gcTMB: the ", n, " ", what, " take about ", durationtext(est), " one after another. ",
          if (requireNamespace("future", quietly=TRUE)) "In parallel they would take a fraction of that: e.g. options(gcTMB.parallel = TRUE), or set a plan before the call, see ?gcTMB_parallel."
          else "Installed, the package future can run them in parallel, see ?gcTMB_parallel."))
  invisible(TRUE)
}

durationtext <- function(est) if (est < 3600) sprintf("%.0f min", est/60) else sprintf("%.1f h", est/3600)

# TRUE when future is installed and the plan of future is not sequential
# the workers for the fits of one call with the argument ncores: NULL leaves the plan of future, the
# option gcTMB.parallel and the question as they are; 1 runs the fits one after another without asking
# (the plan sequential and gcTMB.parallel = FALSE for the call); k > 1 runs them on k background workers
# (the plan multisession, started once and kept for all the rounds of fits of the call). An explicit
# ncores overrides a plan set by the user for the call. Returns a function that restores the plan and
# the option, for on.exit
usencores <- function(ncores){
  if (is.null(ncores)) return(function() invisible())
  if (!is.numeric(ncores) || length(ncores) != 1 || is.na(ncores) || ncores < 1 || ncores != round(ncores))
    stop("ncores must be NULL or a whole number of at least 1.", call.=FALSE)
  hasfuture <- requireNamespace("future", quietly=TRUE)
  if (ncores > 1 && !hasfuture){
    warning("ncores = ", ncores, " needs the package future; the fits run one after another.", call.=FALSE)
    ncores <- 1
  }
  oopt <- options(gcTMB.parallel=if (ncores > 1) as.integer(ncores) else FALSE)
  oplan <- if (!hasfuture) NULL else if (ncores > 1) future::plan(future::multisession, workers=as.integer(ncores))
           else future::plan(future::sequential)
  function(){
    if (!is.null(oplan)) future::plan(oplan)
    options(oopt)
    invisible()
  }
}

parallelplan <- function(){
  if (!requireNamespace("future", quietly=TRUE)) return(FALSE)
  !inherits(future::plan(), "sequential")
}
