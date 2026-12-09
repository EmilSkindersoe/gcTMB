#' Area under the growth curve between two times
#'
#' Estimates the area under growth curves between two times, the integral of the fitted curve, with
#' standard errors by the delta method and automatic differentiation. The area summarises a whole
#' period of growth in one number: e.g. the area under the disease progress curve (AUDPC) in plant
#' pathology, the tumour burden over a period, or the cumulative biomass.
#'
#' @param x A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param from,to Numeric vectors. The start and end of the time intervals, recycled to the same length:
#'   each pair is an interval. By default the range of the times in the fitted data. \code{from} must be
#'   below \code{to}.
#' @param newdata Data frame or NULL. The values of the covariates in fform, one row for each growth curve, as an alternative to curves; the time is not needed. NULL (default) to use curves; if both are NULL, a curve for every combination of the levels of the categorical covariates, with the numeric covariates at their medians in the fitted data, as in \code{\link{timeto}}. With grouping variables of the random effects and \code{random=TRUE}, the curves of fitted groups. The areas are computed for each interval for each row, named by the covariate and group values (or by the row names of newdata, if set).
#' @param random Logical. FALSE (default): the areas under the population curves of the covariates (the mean curves, with all random effects at zero), with the precision of their estimates; grouping variables in newdata are not used, with a warning. TRUE: the areas under individual curves: the rows of newdata with a fitted group have the curve of that group, with its predicted random effects; the other rows are new curves, with a standard error approximated from the variance of the random effects (first order), as in \code{\link{timeto}}.
#' @param pinteractions Logical (p for print). Whether \code{\link{summary}} and \code{\link{partest}} show and test the interactions of the covariates of the default curves (no curves and no newdata). FALSE (default): the summary gives the intercepts and contrasts, and partest compares the levels of each covariate averaged over the others, with equal weights (its main effects). TRUE: the summary gives the two-way interactions too (and all of them in its \code{coefficients}), and partest compares all the curves and tests the two-way interactions. The areas are estimated for every combination of the levels either way, also when the model has no interactions, as they depend on the parameters nonlinearly: pinteractions only sets what is shown and tested.
#' @param curves Numeric matrix, list of matrices, or NULL. Advanced: custom curves as linear combinations of the model coefficients, instead of newdata, for curves that no row of newdata gives, e.g. a curve averaged over the levels of a factor (weight 1/2 on each of two soils) or a weighted mix of genotypes. Each matrix has 5 rows (b1-b5) and one column for each model coefficient, those of all five parameters, fixed ones included, in their order; the matrices of the curves of newdata are in the element \code{curves} of the result, see the examples of \code{\link{timeto}}. A list gives several curves (each matrix paired with an interval); a named list names them. An averaged curve is the curve of the averaged parameters: as the models are nonlinear, its area is not the average of the areas of the separate curves. NULL (default) for the curves of newdata, or, if newdata is also NULL, the default curves described there.
#'
#' @details The area is the integral of the curve f(t) of \code{\link{predict.gcTMB}} from \code{from} to
#' \code{to}, in units of the response times units of time: for a truncated curve (the default of
#' \code{\link{gcTMB}}) the curve is zero up to its threshold b4; for the chapmanrichards and korf
#' curves the intercept b4 is included, b4 (to - from) plus the area of the growth above it; and the
#' curves on positive times (hill, weibull, gamma) are zero up to time 0. The area divided by the length
#' of the interval is the mean response over the interval.
#'
#' The integral is computed by Gauss-Legendre quadrature, with the interval split at the points where
#' the curve has a kink (the threshold of a truncated curve, the start and end of the beta curve, time
#' 0) and at the times the curve reaches several fractions of its asymptote, so that each panel is
#' smooth; the result is accurate to about the precision of the fit. The gradient of the area with
#' respect to b1-b5 is that of the same quadrature, by automatic differentiation in the TMB template,
#' and gives the standard error by the delta method.
#'
#' The area is linear in the asymptote b1 (also when b1 is the maximum growth rate, \code{b1type="rate"},
#' or the adult height of preecebaines), so that its profile likelihood interval (\code{confint(...,
#' method="profile")}) is computed by b1, as that of the rate of \code{\link{maxrate}}.
#'
#' The standard errors with \code{random=FALSE}, \code{random=TRUE} and for the curves of fitted groups
#' are as in \code{\link{timeto}}. \code{\link{partest}} compares the areas of the curves.
#'
#' @return An aucTMB object: a list with the estimated areas (\code{coef}), their covariance matrix
#'   (\code{vcov}), and what \code{confint}, \code{profile} and \code{partest} need. The areas are named by
#'   the interval, e.g. \code{[0,60]}, followed by the name of the curve for curves from \code{newdata} or
#'   named \code{curves}, e.g. \code{[0,60]:trt=0.1}; several unnamed \code{curves} are numbered.
#' @seealso \code{\link{summary.aucTMB}} for the areas as intercepts, contrasts and interactions, \code{\link{confint.aucTMB}} for confidence intervals, \code{\link{timeto}},
#'   \code{\link{maxrate}}, \code{\link{partest}}
#' @examples
#' fit <- gcTMB(Height ~ DAS, data=FabaHeights25, model="logistic")
#' # the area under the curve over the period of the data, and from day 20 to 60
#' a <- auc(fit, from=c(0, 20), to=c(84, 60))
#' a
#' confint(a)
#'
#' # a curve for each treatment level, compared
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fit2 <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
#' a2 <- auc(fit2, from=0, to=84)
#' a2
#' partest(a2, ratio=TRUE)
#' @export
auc <- function(x, from=NULL, to=NULL, newdata=NULL, random=FALSE, pinteractions=FALSE, curves=NULL){
  checkflag(pinteractions, "pinteractions")
  if (!inherits(x, "gcTMB")) stop("x must be a gcTMB object.")
  if (!(is.logical(random) && length(random) == 1 && !is.na(random))) stop("random must be TRUE or FALSE.")
  # the range of the fitted times by default
  if (is.null(from) || is.null(to)){
    tr <- range(x$data[[all.vars(x$formula[[3]])[1]]], na.rm=TRUE)
    if (is.null(from)) from <- tr[1]
    if (is.null(to)) to <- tr[2]
  }
  if (!is.numeric(from) || !is.numeric(to) || length(from) == 0 || length(to) == 0 || anyNA(c(from, to)) || any(!is.finite(c(from, to))))
    stop("from and to must be finite numbers.")
  n <- max(length(from), length(to))
  if (n %% length(from) != 0 || n %% length(to) != 0) stop("from and to must have the same length or one of them must be of length 1.")
  from <- rep(from, length.out=n)
  to <- rep(to, length.out=n)
  if (any(from >= to)) stop("from must be below to.")
  # the intervals as given, kept for partest with other curves
  from0 <- from
  to0 <- to
  ilab <- paste("[", format(from, trim=TRUE), ",", format(to, trim=TRUE), "]", sep="")

  # the default curves, for the contrasts of summary
  grid <- is.null(curves) && is.null(newdata)
  if (is.null(curves) && is.null(newdata)) newdata <- newdatagrid(x)
  rows <- NULL
  if (!is.null(newdata)){
    if (!is.null(curves)) stop("give either curves or newdata, not both.")
    popcurvewarning(x, newdata, random, given=!missing(random))
    nl <- newdatacurves(x, newdata, groups=random)
    rows <- rep(seq_along(nl), n)
    curves <- rep(nl, n)
    iv <- rep(seq_len(n), each=length(nl))
  } else {
    if (is.null(curves)) curves <- diag(5)
    if (!is.list(curves)) curves <- list(curves)
    if (is.null(names(curves))) names(curves) <- if (length(curves) == 1) "" else seq_along(curves)
    iv <- seq_len(n)
    if (length(curves) != n){
      if (n == 1) iv <- rep(1, length(curves))
      else if (length(curves) == 1) curves <- rep(curves, n)
      else stop("the intervals and curves must have the same length or one of them must be of length 1.")
    }
  }
  curves <- checkcurves(x, curves, is.null(newdata))
  nt <- length(curves)

  pv <- x$start
  nb <- sum(!x$fix)
  pv[!x$fix] <- x$sdrl$par.fixed[seq_len(nb)]
  terms <- x$reterms
  uhat <- if (length(terms) > 0) x$sdrl$par.random else numeric(0)
  nu <- length(uhat)

  # random effects of each area, as in timeto
  W <- rep(list(matrix(0, 5, nu)), nt)
  newterm <- matrix(random, nt, length(terms))
  loads <- lapply(terms, function(tm) reloads(tm, matrix(as.numeric(tm$cnms == "(Intercept)"), nt, length(tm$cnms), byrow=TRUE)))
  if (!is.null(newdata) && random && length(terms) > 0){
    rl <- relevels(x, newdata, skip=TRUE)
    W <- lapply(rows, function(r) reweights(x, rl, r))
    newgroupwarning(x, newdata, rl, paste("their curves have no random effects of this term, whose variance is included in",
                                          "the standard errors of their areas."))
    newterm <- rl$newgroup[rows, , drop=FALSE]
    loads <- lapply(seq_along(terms), function(t) reloads(terms[[t]], rl$X[[t]][rows, , drop=FALSE]))
    if (any(is.na(unlist(loads)))) stop("newdata has missing values in the covariates of the random slopes.")
  } else if (random && any(unlist(lapply(terms, function(tm) tm$cnms)) != "(Intercept)")){
    stop("the variance of the areas depends on the covariates of the random slopes: give their values in newdata, or use random=FALSE.")
  }
  cond <- vapply(W, function(w) any(w != 0), logical(1))

  est <- numeric(nt)
  grad <- matrix(0, nt, nb + nu + sum(vapply(terms, function(tm) length(tm$pars), integer(1))))
  for (i in seq_len(nt)){
    lpv <- as.vector(curves[[i]] %*% pv)
    u <- as.vector(W[[i]] %*% uhat)
    ag <- aucgrad(x, lpv + u, from[iv[i]], to[iv[i]])
    est[i] <- ag$area
    if (!is.finite(ag$area)){
      grad[i, ] <- NA
      next
    }
    g <- ag$gradient
    gnew <- unlist(lapply(seq_along(terms), function(t) g[terms[[t]]$pars] * loads[[t]][i, ] * newterm[i, t]))
    grad[i, ] <- c((g %*% curves[[i]])[!x$fix], g %*% W[[i]], gnew)
  }

  cbu <- if (any(cond)) jointcov(x) else as.matrix(bdiag(fixedcov(x)[seq_len(nb), seq_len(nb), drop=FALSE], matrix(0, nu, nu)))
  cvc <- as.matrix(bdiag(c(list(cbu), lapply(recov(x), function(vc) vc$cov))))
  v <- grad %*% cvc %*% t(grad)
  # the covariance of the areas from the estimates alone, without the variance of new groups, for partest
  ext <- nb + nu + seq_len(ncol(grad) - nb - nu)
  grad0 <- grad
  grad0[, ext] <- 0
  v0 <- grad0 %*% cvc %*% t(grad0)
  nm <- curvelabels(ilab[iv], names(curves))
  if (anyNA(est)) warning("the areas ", paste(nm[is.na(est)], collapse=", "), " could not be computed; they are NA.", call.=FALSE)
  names(est) <- nm
  dimnames(v) <- dimnames(v0) <- list(nm, nm)
  cdat <- if (!is.null(newdata)) data.frame(newdata[rows, , drop=FALSE], row.names=NULL, check.names=FALSE)
  res <- list(estimates=est, variance=v, cmpvariance=v0, curvedata=cdat, from=from0, to=to0,
              interval=setNames(ilab[iv], nm), lower=setNames(from[iv], nm), upper=setNames(to[iv], nm),
              fit=x, curves=curves, random=random, uweights=W, conditional=setNames(cond, nm),
              newvar=setNames(apply(newterm, 1, any) & length(terms) > 0, nm))
  res$grid <- grid && !is.null(newdata)
  res$pinteractions <- pinteractions
  class(res) <- "aucTMB"
  res
}

# Gauss-Legendre nodes and weights on (-1, 1), by the eigenvalues of the Jacobi matrix (Golub-Welsch)
glnodes <- function(n){
  k <- seq_len(n - 1)
  J <- matrix(0, n, n)
  J[cbind(k, k + 1)] <- J[cbind(k + 1, k)] <- k / sqrt(4*k^2 - 1)
  e <- eigen(J, symmetric=TRUE)
  o <- order(e$values)
  list(x=e$values[o], w=2*e$vectors[1, o]^2)
}
gl16 <- glnodes(16)

# quadrature nodes and weights for the area under the curve with the parameters b (b1-b5 on their
# original scale, b1 the asymptote) of model mod between from and to: Gauss-Legendre panels between
# the kinks of the curve (threshold, start and end, time 0) and the times at which it reaches several
# fractions of its asymptote, each panel at most 1/32 of the interval
aucnodes <- function(mod, b, from, to, trunc=FALSE){
  m <- gcmodel(mod)
  bp <- c(from, to)
  if (!islinear(mod)){
    if (isTRUE(m$logtime) || hasintercept(mod)) bp <- c(bp, 0)
    if (trunc && !isstart(mod)) bp <- c(bp, b[4])
    if (mod %in% c(9, 12)) bp <- c(bp, b[4], b[2], b[3], if (mod == 12) 2*b[3] - b[2])
    if (mod == 11) bp <- c(bp, b[2])
    qs <- c(1e-6, 1e-4, 0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99, 0.999, 1 - 1e-4, 1 - 1e-6)
    tq <- vapply(qs, function(q) tryCatch(suppressWarnings(as.numeric(gctimeR(mod, q, b[2], b[3], b[4], b[5], trunc=trunc, b1=b[1]))[1]),
                                          error=function(e) NA_real_), numeric(1))
    bp <- c(bp, tq)
  }
  bp <- sort(unique(bp[is.finite(bp) & bp >= from & bp <= to]))
  # panels of at most 1/32 of the interval
  hmax <- (to - from) / 32
  bp <- unique(unlist(lapply(seq_len(length(bp) - 1), function(j){
    k <- ceiling((bp[j + 1] - bp[j]) / hmax - 1e-9)
    seq(bp[j], bp[j + 1], length.out=k + 1)
  })))
  a <- bp[-length(bp)]
  h <- diff(bp)
  h <- h[h > 0]
  a <- a[diff(bp) > 0]
  list(t=as.vector(outer(gl16$x, rep(1, length(a))) * rep(h/2, each=16) + rep(a + h/2, each=16)),
       w=as.vector(outer(gl16$w, h/2)))
}

# area under the curve of the fit with the parameters lpv (b1-b5 on the scale of the linear predictors,
# random effects included) between from and to, in R
aucvalue <- function(fit, lpv, from, to){
  b <- curvepars(fit, lpv)
  if (any(!is.finite(b[!is.na(truncpars(modelindex(fit$model), fittrunc(fit)))]))) return(NA_real_)
  mod <- modelindex(fit$model)
  nd <- aucnodes(mod, b, from, to, fittrunc(fit))
  sum(nd$w * gcmeanR(mod, nd$t, b[1], b[2], b[3], b[4], b[5], trunc=fittrunc(fit)))
}

# the area and its gradient w.r.t. the linear predictors of b1-b5, from the gcAUC TMB template (the
# quadrature of aucnodes, differentiated automatically)
aucgrad <- function(fit, lpv, from, to){
  b <- curvepars(fit, lpv)
  mod <- modelindex(fit$model)
  used <- !is.na(truncpars(mod, fittrunc(fit)))
  if (any(!is.finite(b[used]))) return(list(area=NA_real_, gradient=rep(NA_real_, 5)))
  nd <- aucnodes(mod, b, from, to, fittrunc(fit))
  obj <- MakeADFun(list(model="gcAUC", mod=mod, trunc=as.integer(fittrunc(fit)), b1rate=as.integer(fitrate(fit)),
                        lnk=as.integer(linkindex(fit$link)), tq=nd$t, wq=nd$w),
                   list(b=lpv, u=numeric(5)), ADreport=TRUE, DLL="gcTMB_TMBExports", silent=TRUE)
  list(area=obj$fn(), gradient=obj$gr()[1:5])
}


#' aucTMB Methods
#'
#' @param x,object An aucTMB object, the result of \code{\link{auc}}.
#' @param n Integer or NULL. The maximum number of curves printed; NULL (default) for the option \code{gcTMB.print.max}, 100 unless set; \code{Inf} for all.
#' @param ... Not used; the methods other than print warn about arguments given here.
#'
#' @return The estimated areas under the curves, and their covariance matrix
#'
#' @name aucTMB-methods
#' @aliases print.aucTMB coef.aucTMB vcov.aucTMB
NULL

#' @rdname aucTMB-methods
#' @method print aucTMB
#' @export
print.aucTMB <- function(x, n=NULL, ...){
  cat("Areas under the curves between the times [from,to]:\n\n")
  cname <- names(x$curves)
  if (is.null(cname)) cname <- rep("", length(x$estimates))
  printestimates(x, cname, x$interval, n)
  invisible(x)
}

#' @rdname aucTMB-methods
#' @export
coef.aucTMB <- function(object, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "coef")
  object$estimates
}

#' @rdname aucTMB-methods
#' @export
vcov.aucTMB <- function(object, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "vcov")
  object$variance
}

#' Confidence intervals for the area under the curve
#'
#' Wald, profile likelihood or parametric bootstrap intervals for the areas estimated by
#' \code{\link{auc}}.
#'
#' @param object An aucTMB object, the result of \code{\link{auc}}.
#' @param parm Character or integer vector, or NULL. Areas, names or positions in \code{coef(object)}; NULL (default) for all of them
#' @param level Numeric between 0 and 1. The confidence level
#' @param method Character string. "wald" for Wald intervals (default), "profile" for profile likelihood intervals, or "boot" for parametric bootstrap percentile intervals
#' @param nsim Integer. Number of bootstrap simulations
#' @param seed Integer or NULL. Seed for the random number generator of the bootstrap; NULL (default) sets no seed
#' @param boot A bootstrap.gcTMB object or NULL. A bootstrap sample of the model from \code{\link{bootstrap}}, used instead of new simulations; implies \code{method="boot"}
#' @param ... Further arguments passed to \code{\link{profile.aucTMB}} or \code{\link{bootstrap}}.
#'
#' @details Profile intervals are computed by b1, in which the area is linear, for the population
#' curves (\code{random=FALSE}); for the curves of fitted groups, bootstrap intervals are available,
#' with the random effects of the groups drawn from their conditional distribution at each bootstrap
#' fit. For the areas of new curves (\code{random=TRUE}), whose standard errors include the variation
#' between groups, Wald intervals are returned with a message. Wald intervals use t quantiles with
#' small-sample inference (\code{\link{gcTMBcontrol}}).
#'
#' @return a matrix with the lower and upper confidence limits
#' @examples
#' fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
#' a <- auc(fit, from=0, to=84)
#' confint(a)
#' confint(a, method="profile")
#' @export
confint.aucTMB <- function(object, parm=NULL, level=0.95, method=c("wald", "profile", "boot"), nsim=500, seed=NULL, boot=NULL, ...){
  method <- if (!is.null(boot)) "boot" else match.arg(method)
  est <- coef(object)
  if (is.null(parm)) parm <- seq_along(est)
  if (is.character(parm)) parm <- match(parm, names(est))
  if (any(is.na(parm))) stop("unknown areas in parm.")
  fit <- object$fit
  lab <- paste(format(100*c((1 - level)/2, (1 + level)/2), trim=TRUE, scientific=FALSE, digits=3), "%")
  ci <- matrix(NA, length(parm), 2, dimnames=list(names(est)[parm], lab))
  se <- sqrt(diag(vcov(object)))[parm]
  z <- zquant(fit, level)
  wald <- cbind(est[parm] - z*se, est[parm] + z*se)
  if (method != "wald" && any(maxrateflag(object, "newvar")[parm])){
    message("Wald intervals: ", method, " intervals are only available for population curves, auc(..., random=FALSE), ",
            "or curves of fitted groups.")
    method <- "wald"
  }
  if (method == "wald") { ci[] <- wald; return(ci) }
  if (method == "boot"){
    cond <- maxrateflag(object)
    draws <- bootdraws(fit, getboot(fit, boot, nsim, seed, ...), any(cond[parm]))
    r <- fit$obj$env$random
    nb <- sum(!fit$fix)
    vals <- sapply(parm, function(i){
      L <- object$curves[[i]]
      apply(draws, 2, function(par){
        pv <- fit$start
        pv[!fit$fix] <- par[seq_len(nb)]
        lpv <- as.vector(L %*% pv)
        if (cond[[i]]) lpv <- lpv + as.vector(object$uweights[[i]] %*% par[r])
        aucvalue(fit, lpv, object$lower[[i]], object$upper[[i]])
      })
    })
    vals <- matrix(vals, ncol=length(parm))
    ci[] <- t(apply(vals, 2, quantile, probs=c((1 - level)/2, (1 + level)/2), na.rm=TRUE, names=FALSE))
    return(ci)
  }
  prof <- aucprofileable(object, parm)
  if (any(!prof)){
    message("Wald intervals for ", paste(names(est)[parm][!prof], collapse=", "),
            ": profile intervals are available for the areas of population curves that depend on an estimated b1.",
            if (any(maxrateflag(object)[parm][!prof])) " Use method=\"boot\" for bootstrap intervals of fitted groups.")
    ci[!prof, ] <- wald[!prof, , drop=FALSE]
  }
  if (any(prof)){
    message("Computing profile confidence intervals ...")
    ci[prof, ] <- confint(profile(object, parm=parm[prof], level=level, ...), level=level)
  }
  ci
}

# areas of an aucTMB object with a profile: finite, of population curves, depending on an estimated
# coefficient of b1 that enters no other parameter, and on b1 at all (a curve that is zero over the
# interval does not)
aucprofileable <- function(object, parm){
  fit <- object$fit
  free <- which(!fit$fix)
  pv <- fit$start
  pv[free] <- fit$sdrl$par.fixed[seq_along(free)]
  vapply(parm, function(i){
    if (!is.finite(object$estimates[[i]]) || maxrateflag(object)[[i]] || maxrateflag(object, "newvar")[[i]]) return(FALSE)
    L <- object$curves[[i]]
    w <- L[1, free]
    if (all(w == 0)) return(FALSE)
    k <- free[which.max(abs(w))]
    if (any(L[2:5, k] != 0)) return(FALSE)
    c01 <- auclinear(fit, as.vector(L %*% pv), object$lower[[i]], object$upper[[i]])
    is.finite(c01[2]) && abs(c01[2]) > 0
  }, logical(1))
}

# the area as the linear function c0 + c1 b1 of b1 on its original scale, for the curve parameters lpv
auclinear <- function(fit, lpv, from, to){
  b <- linkpars(linkindex(fit$link), lpv)
  mod <- modelindex(fit$model)
  trunc <- fittrunc(fit)
  # b1 = 1 and b1 = 0: with b1 the maximum growth rate, the asymptote is proportional to b1
  r1 <- if (fitrate(fit)) rate1(mod, b[2], b[3], b[4], b[5], trunc) else 1
  # the nodes of the curve at the parameters, as in aucvalue
  nd <- aucnodes(mod, curvepars(fit, lpv), from, to, trunc)
  a1 <- sum(nd$w * gcmeanR(mod, nd$t, 1/r1, b[2], b[3], b[4], b[5], trunc=trunc))
  a0 <- sum(nd$w * gcmeanR(mod, nd$t, 0, b[2], b[3], b[4], b[5], trunc=trunc))
  c(a0, a1 - a0)
}

#' Profile likelihood of the area under the curve
#'
#' Profiles the negative log-likelihood over the area under a curve, by b1, in which the area is
#' linear, re-optimising the other coefficients.
#'
#' @param fitted An aucTMB object, the result of \code{\link{auc}}.
#' @param parm Character or integer vector, or NULL. Areas to profile, names or positions in \code{coef(fitted)}; NULL (default) for all of them.
#' @param level Numeric between 0 and 1. The highest confidence level the profiles are computed for.
#' @param maxit Integer. Maximum number of steps in each direction
#' @param progress Logical. Show a progress bar over the profiled areas
#' @param ... Not used; arguments given here give a warning.
#'
#' @return a profile.aucTMB object, which has the confint and plot methods of
#'   \code{\link{profile.gcTMB}}
#' @examples
#' fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
#' pr <- profile(auc(fit, from=0, to=84))
#' confint(pr)
#' @export
profile.aucTMB <- function(fitted, parm=NULL, level=0.99, maxit=100, progress=interactive(), ...){
  warnunused(match.call(expand.dots=FALSE)$..., "profile")
  fit <- fitted$fit
  est <- coef(fitted)
  if (is.null(parm)) parm <- seq_along(est)
  if (is.character(parm)) parm <- match(parm, names(est))
  if (any(is.na(parm))) stop("unknown areas in parm.")
  ok <- aucprofileable(fitted, parm)
  if (any(!ok)) stop("profiles are only available for the finite areas of population curves that depend on an estimated b1: ",
                     paste(names(est)[parm][!ok], collapse=", "), ".")
  lnk <- linkindex(fit$link)
  pb <- progressbar(length(parm), progress)
  prof <- lapply(parm, function(i){
    from <- fitted$lower[[i]]
    to <- fitted$upper[[i]]
    # b1 from the area, given the other parameters
    solve <- function(v, lpv){
      c01 <- auclinear(fit, lpv, from, to)
      suppressWarnings(linkfun(lnk[1], (v - c01[1]) / c01[2]))
    }
    d <- profilesolved(fit, fitted$curves[[i]], 1, solve, est[[i]], sqrt(fitted$variance[i, i]), names(est)[i], level, maxit)
    pb$tick()
    d
  })
  pb$close()
  names(prof) <- names(est)[parm]
  attr(prof, "estimates") <- est[parm]
  attr(prof, "cutoff") <- cutoffattr(fit, rep(TRUE, length(parm)))
  class(prof) <- c("profile.aucTMB", "profile.gcTMB")
  prof
}
