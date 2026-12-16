# Methods shared by the estimates computed from the curves of a fit: the results of maxrate(), timeto()
# and auc(), of classes c("maxrateTMB", "estimatesTMB"), c("timetoTMB", "estimatesTMB") and
# c("aucTMB", "estimatesTMB")

#' Estimates and covariance of the results of maxrate, timeto and auc
#'
#' @param object A maxrateTMB, timetoTMB or aucTMB object, the result of \code{\link{maxrate}},
#'   \code{\link{timeto}} or \code{\link{auc}}.
#' @param ... Not used; arguments given here give a warning, e.g. an argument of gcTMB() by a
#'   misplaced parenthesis.
#'
#' @return \code{coef}: the estimates, one for each curve and quantity (maxrate), level (timeto) or
#'   interval (auc); \code{vcov}: their covariance matrix.
#' @seealso \code{\link{maxrateTMB-methods}}, \code{\link{timetoTMB-methods}} and
#'   \code{\link{aucTMB-methods}} for their print methods, and \code{\link{confint.maxrateTMB}},
#'   \code{\link{confint.timetoTMB}} and \code{\link{confint.aucTMB}} for their intervals.
#' @examples
#' fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
#' mr <- maxrate(fit)
#' coef(mr)
#' vcov(mr)
#'
#' @name estimatesTMB-methods
#' @aliases coef.maxrateTMB vcov.maxrateTMB coef.timetoTMB vcov.timetoTMB coef.aucTMB vcov.aucTMB
NULL

#' @rdname estimatesTMB-methods
#' @export
coef.estimatesTMB <- function(object, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "coef", unused=TRUE))) return(eval.parent(cl))
  object$estimates
}

#' @rdname estimatesTMB-methods
#' @export
vcov.estimatesTMB <- function(object, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "vcov", unused=TRUE))) return(eval.parent(cl))
  object$variance
}

# parm of the profile of a maxrateTMB, timetoTMB or aucTMB object as positions in the estimates est:
# by default dflt; what names the estimates in the error for unknown names
profileparm <- function(parm, est, dflt, what){
  if (is.null(parm)) parm <- dflt
  if (is.character(parm)) parm <- match(parm, names(est))
  if (any(is.na(parm))) stop("unknown ", what, " in parm.")
  parm
}

# the profiles of the estimates parm (positions) of a maxrateTMB, timetoTMB or aucTMB object, by
# profilesolved: setup(i) gives, for the estimate i, a list with L, the linear functions of the
# coefficients of its curve, ps, the parameter computed from the profiled value, solve(value, lpv), and
# optionally check(k) and the name of the estimate in messages (by default its name)
profileestimates <- function(fitted, parm, level, maxit, progress, setup){
  fit <- fitted$fit
  est <- coef(fitted)
  pb <- progressbar(length(parm), progress)
  prof <- lapply(parm, function(i){
    s <- setup(i)
    d <- profilesolved(fit, s$L, s$ps, s$solve, est[[i]], sqrt(fitted$variance[i, i]),
                       if (is.null(s$name)) names(est)[i] else s$name, level, maxit, check=s$check)
    pb$tick()
    d
  })
  pb$close()
  names(prof) <- names(est)[parm]
  attr(prof, "estimates") <- est[parm]
  attr(prof, "cutoff") <- cutoffattr(fit, rep(TRUE, length(parm)))
  class(prof) <- c(paste0("profile.", class(fitted)[1]), "profile.gcTMB")
  prof
}

#' @rdname partest
#' @export
partest.estimatesTMB <- function(x, contrasts=c("dunnett", "tukey", "rest"), parm=NULL, ref=1, adjust="single-step", level=0.95, nsim=1e5, ratio=FALSE, by=NULL, average=NULL, cld=FALSE, interaction=FALSE, subset=NULL, newdata=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "partest", unused=TRUE))) return(eval.parent(cl))
  # the criterion that selects the curves compared, as subset() of base R
  sf <- subsetfun(substitute(subset), parent.frame())
  contrasts <- cldcontrasts(cld, contrasts, missing(contrasts))
  type <- class(x)[1]
  absolute <- identical(x$type, "absolute")
  # other curves: the estimates of the rows of newdata, with the levels, intervals and settings of x
  if (!is.null(newdata)) x <- switch(type,
    timetoTMB=timeto(x$fit, level=if (!is.null(x$levels)) x$levels else unique(if (absolute) x$q else 100*x$q),
                     newdata=newdata, random=isTRUE(x$random), type=x$type),
    maxrateTMB=maxrate(x$fit, newdata=newdata, random=isTRUE(x$random)),
    aucTMB=auc(x$fit, from=x$from, to=x$to, newdata=newdata, random=isTRUE(x$random)))
  # the covariance of the estimates alone, without the variance of new groups (random=TRUE)
  V <- if (is.null(x$cmpvariance)) x$variance else x$cmpvariance
  cnames <- names(x$curves)
  if (type == "timetoTMB"){
    if (is.numeric(parm)) parm <- if (absolute) paste("y=", parm, sep="") else paste(parm, "%", sep="")
    byname <- "level"
    what <- if (absolute) "the times to reach the responses" else "the times to reach the levels of the asymptote"
  } else if (type == "maxrateTMB"){
    cnames <- cnames[x$curve]
    byname <- "quantity"
    # the title names the quantities compared: those of parm only
    qwhat <- c(tmax="the time of the maximum growth rate (tmax)", rate="the maximum growth rate (rate)",
               fraction="the fraction of the asymptote reached at the maximum growth rate (fraction)")
    what <- if (is.null(parm) || !all(parm %in% names(qwhat)) || length(unique(parm)) == 3)
      "the time (tmax), value (rate) and fraction of the asymptote (fraction) at the maximum growth rate"
      else paste(qwhat[names(qwhat) %in% parm], collapse=" and ")
  } else {
    byname <- "interval"
    what <- "the areas under the curves between the times [from,to]"
  }
  partestestimates(x, V, cnames, byname, parm, contrasts, ref, adjust, level, nsim, ratio, by,
                   what=what, average=average, cld=cld, interaction=interaction, subsetf=sf)
}
