#' Parametric bootstrap of a gcTMB model
#'
#' Simulates responses from the fitted model, with new random effects (see
#' \code{\link{simulate.gcTMB}}), and fits the model again to each simulated response, with the iteration limits of the fit (\code{control} in \code{\link{gcTMB}}), starting at the
#' estimates. The bootstrap sample can be used for confidence intervals of the model parameters and of
#' the times of \code{\link{timeto}}, see \code{\link{confint.gcTMB}}, without fitting the models again.
#' The fits run in parallel after \code{future::plan(future::multisession)}, see \link{gcTMB_parallel}.
#'
#' @param object A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param nsim Integer. Number of simulations
#' @param seed Integer or NULL. Seed for the random number generator; NULL (default) sets no seed: the draws continue from the current state of the random number generator
#' @param progress Logical. Show a progress bar
#' @param ncores Whole number or NULL. The number of background workers for the bootstrap fits: 1 runs
#'   them one after another without asking, NULL (default) leaves it to the plan of future, the option
#'   \code{gcTMB.parallel} or the question of an interactive session; see \link{gcTMB_parallel}.
#' @param x A bootstrap.gcTMB object, the result of \code{bootstrap}.
#' @param digits Integer. Number of significant digits in the printed output
#' @param n Integer or NULL. The maximum number of estimates printed; NULL (default) for the option \code{gcTMB.print.max}, 100 unless set, e.g. \code{options(gcTMB.print.max = 200)}; \code{Inf} for all. When estimates are left out, a note at the end says how many, and how to show or extract all of them
#' @param parm Character or integer vector, or NULL. Parameters, names or positions in \code{coef}; NULL (default) for all of them
#' @param level Numeric between 0 and 1. The confidence level
#' @param ... Not used; confint warns about arguments given here.
#'
#' @examples
#' fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
#' bt <- bootstrap(fit, nsim=50, seed=1, progress=FALSE)
#' bt
#' confint(bt)
#'
#' @return bootstrap returns a bootstrap.gcTMB object, a list with the estimates of \code{coef(object)}
#'   for each simulation (\code{estimates}, a matrix with NA rows for fits that did not converge), the
#'   fitted model (\code{fit}), and \code{nsim} and \code{seed}. confint returns percentile intervals
#'   of the parameters, on the scale of \code{\link{confint.gcTMB}}.
#' @export
#' @aliases bootstrap print.bootstrap.gcTMB confint.bootstrap.gcTMB
bootstrap <- function(object, nsim=500, seed=NULL, progress=TRUE, ncores=NULL){
  if (!inherits(object, "gcTMB")) stop("object must be a gcTMB object.")
  # the workers of the call (ncores), restored at its end
  restoreplan <- usencores(ncores)
  on.exit(restoreplan(), add=TRUE)
  sims <- simulate(object, nsim=nsim, seed=seed)
  spec <- refitspec(object)
  est <- gcapply(as.list(sims), bootjob, spec=spec, progress=progress, what="bootstrap fits", partial=TRUE,
                 ref=fitsecs(object), failed=function(v) is.na(v[1]))
  # interrupted: the fits that were finished
  done <- attr(est, "done")
  if (!is.null(done)){
    est <- est[done]
    nsim <- sum(done)
  }
  est <- do.call(rbind, est)
  est <- matrix(est, nrow=nsim)
  colnames(est) <- names(coef(object))
  nfail <- sum(is.na(est[, 1]))
  if (nfail > 0) message(nfail, " of ", nsim, " bootstrap fits did not converge and are left out.")
  res <- list(estimates=est, fit=object, nsim=nsim, seed=seed)
  class(res) <- "bootstrap.gcTMB"
  res
}

#' @rdname bootstrap
#' @method print bootstrap.gcTMB
#' @export
print.bootstrap.gcTMB <- function(x, digits=max(3L, getOption("digits") - 3L), n=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "print"))) return(eval.parent(cl))
  est <- x$estimates
  ok <- !is.na(est[, 1])
  cat("Parametric bootstrap: ", sum(ok), " of ", x$nsim, " fits converged\n\n", sep="")
  orig <- coef(x$fit)
  tab <- cbind(Estimate=orig, Mean=colMeans(est[ok, , drop=FALSE]),
               Bias=colMeans(est[ok, , drop=FALSE]) - orig, "Std. Error"=apply(est[ok, , drop=FALSE], 2, sd))
  k <- printrows(n, nrow(tab))
  print(tab[seq_len(k), , drop=FALSE], digits=digits)
  printomitted(k, nrow(tab), "estimates", get="x$estimates holds all bootstrap estimates, and confint(x) gives their intervals")
  invisible(x)
}

#' @rdname bootstrap
#' @export
confint.bootstrap.gcTMB <- function(object, parm=NULL, level=0.95, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "confint"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "confint")
  est <- coef(object$fit)
  if (is.null(parm)) parm <- seq_along(est)
  if (is.character(parm)) parm <- match(parm, names(est))
  if (any(is.na(parm))) stop("unknown parameters in parm.")
  ci <- t(apply(bootconverged(object)[, parm, drop=FALSE], 2, quantile, probs=c((1 - level)/2, (1 + level)/2), na.rm=TRUE, names=FALSE))
  natscale(ci, names(est)[parm], corr2names(object$fit), level, fitvarinfo(object$fit))
}

# what a refit to a new response needs of a fit, as plain R objects that can be sent to the workers
# of a parallel plan (see gcapply): the data, parameters and map of its TMB object, the bounds and
# iteration limits of the fit, and for refitnll the design of the starting values
refitspec <- function(fit){
  env <- fit$obj$env
  dat <- env$data
  control <- if (is.null(fit$control)) gcTMBcontrol() else fit$control
  list(data=dat, pars=env$parList(fit$opt$par), map=env$map, random=!is.null(env$random), DLL=env$DLL,
       lower=fit$lower, upper=fit$upper, ctrl=list(iter.max=control$iter.max, eval.max=control$eval.max),
       dd=list(x=dat$x, w=dat$w, bn=dat$bn, mod=dat$mod, trunc=isTRUE(dat$trunc == 1), lnk=dat$lnk, Xs=fit$Xs,
               npi=rep(1:5, vapply(fit$Xs, ncol, integer(1))), family=fit$family),
       start=replace(fit$start, !fit$fix, NA), fix=fit$fix, npar=length(fit$opt$par))
}

# fit of the model of spec (see refitspec) to the response y, starting at the parameters pars (as
# parList); NULL if the optimiser fails
refitopt <- function(spec, y, pars){
  dat <- spec$data
  dat$y <- y
  obj <- MakeADFun(dat, pars, map=spec$map, random=if (spec$random) "u", DLL=spec$DLL, silent=TRUE)
  opt <- suppressWarnings(try(nlminb(obj$par, obj$fn, obj$gr, if (!spec$random) obj$he,
                                     lower=spec$lower, upper=spec$upper, control=spec$ctrl), silent=TRUE))
  if (inherits(opt, "try-error")) NULL else opt
}

# estimates of a bootstrap fit to the simulated response y, starting at the estimates; NA if it did
# not converge
bootjob <- function(y, spec){
  opt <- refitopt(spec, y, spec$pars)
  if (is.null(opt) || opt$convergence != 0 || !is.finite(opt$objective)) return(rep(NA_real_, spec$npar))
  opt$par
}

# minimum negative log-likelihood of the model of spec for a simulated response y: the better of the
# fits starting at the estimates and at the starting values of gcTMB for y, as parameters that are not
# identified under a smaller model (e.g. b2 and b3 for a flat curve) often lead the fit from the
# estimates to a worse local optimum; NA if neither fit gives a finite value
refitnll <- function(spec, y){
  dd <- spec$dd
  dd$y <- y
  sv <- tryCatch(lmstart(dd, spec$start, spec$fix), error=function(e) NULL)
  pars2 <- spec$pars
  if (!is.null(sv)){
    for (i in 1:5) pars2[[paste("b", i, sep="")]] <- sv[dd$npi == i]
    pars2$u[] <- 0
  }
  nll <- vapply(list(spec$pars, if (!is.null(sv)) pars2), function(p){
    opt <- refitopt(spec, y, p)
    if (is.null(opt) || !is.finite(opt$objective)) NA else opt$objective
  }, numeric(1))
  if (all(is.na(nll))) NA else min(nll, na.rm=TRUE)
}

# bootstrap sample for confint: the given one, checked to belong to the fit, or a new one
getboot <- function(fit, boot, nsim, seed, progress=TRUE, ...){
  if (is.null(boot)){
    message("Computing bootstrap confidence intervals (", nsim, " simulations) ...")
    return(bootstrap(fit, nsim=nsim, seed=seed, progress=progress))
  }
  if (!inherits(boot, "bootstrap.gcTMB")) stop("boot must be the result of bootstrap().")
  if (!identical(coef(boot$fit), coef(fit)) || !identical(boot$fit$call, fit$call)) stop("boot is a bootstrap sample of a different model.")
  boot
}

# estimates of the converged bootstrap fits, at least two for standard errors and intervals
bootconverged <- function(boot){
  est <- boot$estimates[!is.na(boot$estimates[, 1]), , drop=FALSE]
  if (nrow(est) < 2) stop("only ", nrow(est), " of ", boot$nsim, " bootstrap fits converged; at least 2 are needed for bootstrap intervals.")
  est
}

# text progress bar of package utils, or nothing (also while a document is knitted, which would keep
# every redraw of the bar)
progressbar <- function(n, show, initial=0){
  if (!show || n < 1 || isTRUE(getOption("knitr.in.progress"))) return(list(tick=function(by=1) invisible(), close=function() invisible()))
  pb <- txtProgressBar(min=0, max=n, initial=initial, style=3)
  i <- initial
  list(tick=function(by=1){
         i <<- i + by
         setTxtProgressBar(pb, i)
       },
       close=function() close(pb))
}
