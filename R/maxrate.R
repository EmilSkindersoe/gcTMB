#' Maximum growth rate and its timing
#'
#' Estimates the time at which growth curves grow fastest, the inflection point, the maximum growth
#' rate there, and the fraction of the asymptote reached at that time, with standard errors by the
#' delta method and automatic differentiation. Confidence intervals by \code{confint}: Wald, profile likelihood or parametric
#' bootstrap intervals.
#'
#' @param x A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param newdata Data frame or NULL. The values of the covariates in fform, one row for each growth curve, as an alternative to curves; NULL (default) to use curves; if both are NULL, a curve for every combination of the levels of the categorical covariates, with the numeric covariates at their medians in the fitted data, as in \code{\link{timeto}}. With grouping variables of the random effects, the curves of fitted groups, see Details. The estimates are named by the covariate and group values (or by the row names of newdata, if set).
#' @param random Logical. FALSE (default): the population curves of the covariates (the mean curves,
#'   with all random effects at zero), with the precision of their estimates; grouping variables in
#'   newdata are not used, with a warning. TRUE: individual curves: the rows of newdata with a level of a
#'   grouping variable in the fitted data (e.g. a plant ID of the data) have the curve of that group,
#'   with its predicted random effects; the other rows (a new or missing level, or no grouping
#'   variable) are new curves: the population curve, with a standard error approximated from the
#'   variance of the random effects (first order), see Details.
#' @param pinteractions Logical (p for print). Whether \code{\link{summary}} and \code{\link{partest}} show and test the interactions of the covariates of the default curves (no curves and no newdata). FALSE (default): the summary gives the intercepts and contrasts, and partest compares the levels of each covariate averaged over the others, with equal weights (its main effects). TRUE: the summary gives the two-way interactions too (and all of them in its \code{coefficients}), and partest compares all the curves and tests the two-way interactions. The maximum growth rates are estimated for every combination of the levels either way, also when the model has no interactions, as they depend on the parameters nonlinearly: pinteractions only sets what is shown and tested.
#' @param curves Numeric matrix, list of matrices, or NULL. Advanced: custom curves as linear combinations of the model coefficients, instead of newdata, for curves that no row of newdata gives, e.g. a curve averaged over the levels of a factor (weight 1/2 on each of two soils) or a weighted mix of genotypes. Each matrix has 5 rows (b1-b5) and one column for each model coefficient, those of all five parameters, fixed ones included, in their order; the matrices of the curves of newdata are in the element \code{curves} of the result, see the examples of \code{\link{timeto}}. A list gives several curves; a named list names them. An averaged curve is the curve of the averaged parameters: as the models are nonlinear, its maximum growth rate is not the average of the maximum growth rates of the separate curves. NULL (default) for the curves of newdata, or, if newdata is also NULL, the default curves described there.
#'
#' @details With \code{random=FALSE} (the default), the curves are the population curves of the
#' covariates, the mean curves with all random effects at zero, and the standard errors include the
#' uncertainty of the fixed effects only: the precision of the estimates, e.g. of the maximum growth
#' rate of a genotype, which shrinks with more data. Grouping variables of the random effects in
#' newdata are not used then, with a warning. Without curves and newdata, the curves are those of
#' every combination of the levels of the categorical covariates, with each numeric covariate at its
#' median, as in \code{\link{timeto}}.
#'
#' \strong{The timing is often a parameter itself.} For many curves the time of the maximum growth rate
#' is the timing parameter b2 itself, as b2 is defined as that timing, or b2 plus a term in b3 and b5 for
#' asymmetric curves. When b3 and b5 do not differ between the curves and b2 has the identity link,
#' tmax is then linear in the coefficients of b2, and in a model without interactions on b2 (e.g. \code{b2 ~ Genotype + Treatment}) its interactions in \code{\link{summary.maxrateTMB}}
#' (with \code{pinteractions=TRUE}) are exactly 0, with a standard error of 0 or NaN up to rounding, and so
#' an NA (or meaningless) test; its contrasts are the coefficients of b2. This is expected: unlike the rate and
#' the fraction, which depend on the parameters nonlinearly, tmax has no interactions the model does not
#' have.
#'
#' With \code{random=TRUE}, the curves are individual curves. A curve of a new group (a level not in
#' the data, a missing level, or no grouping variable in newdata) has the estimates of the population
#' curve, and its standard errors also include the variation between groups, e.g. between the plants of
#' a genotype: \strong{the standard error of a new curve is approximated from the variance of the
#' random effects}, by the delta method to first order, as in \code{\link{timeto}}. With q(b) an
#' estimate as a function of the linear predictors b of b1-b5, and u the random effects of a new group
#' with covariance D (\code{\link{VarCorr}}), its variance is g' V g + h' D h: g is the gradient of q
#' with respect to the coefficients (covariance V), and h = Z' g its gradient with respect to u, with Z
#' the columns of the random effects (1 for an intercept, the covariate of a slope, from newdata), both
#' at the population curve (u = 0). The approximation can be poor with large random effects on a
#' parameter that q depends on nonlinearly. The variation of the maximum growth rate between groups is
#' estimated directly, by the likelihood, with \code{b1type="rate"} in \code{\link{gcTMB}}: b1 is then
#' the maximum growth rate, and the standard deviation of its random effects (\code{\link{VarCorr}}) is
#' that variation; for the logistic curve without truncation, the same holds for its timing b2. Profile
#' and bootstrap intervals are not available for the curves of new groups (Wald intervals are returned
#' with a message), and \code{\link{partest}} compares the curves without the variance of the random
#' effects. With nested random effects, a row with only the outer grouping variable, e.g. the plot,
#' has the curve of that plot and the variance of the random effects of a new plant within it.
#'
#' If a row of newdata gives a level of a grouping factor that is in the fitted data (with
#' \code{random=TRUE}), e.g. \code{newdata=data.frame(Plant_ID="46_5")}, its curve is the curve of
#' that group, with its
#' predicted random effects (the conditional modes), as in \code{\link{predict.gcTMB}} and
#' \code{\link{timeto}}. These are shrunken towards the population curve, more so for groups with few
#' observations. The standard errors then include the uncertainty of the fixed effects and the
#' prediction error of the random effects, from the joint precision matrix of
#' \code{\link[TMB]{sdreport}}. A missing level (NA), or a level that is not in the fitted data, gives the
#' population curve for that term, with a warning. Profile intervals are not available for the curves of fitted groups;
#' \code{confint} returns Wald intervals for them, and bootstrap intervals with \code{method="boot"}.
#'
#' For each curve, \code{maxrate} gives
#' \itemize{
#'   \item \code{tmax}: the time of the maximum growth rate, the inflection point of the curve;
#'   \item \code{rate}: the maximum growth rate, the slope of the curve at \code{tmax}, in units of the
#'     response per unit of time;
#'   \item \code{fraction}: the fraction of the asymptote b1 reached at \code{tmax}, how much of the
#'     growth has occurred when the growth is fastest.
#' }
#' For the logistic (Richards), hill and symmetric weibull and gompertz curves these have closed
#' forms; for the gompertz and weibull curves with an asymmetry b5 different from 1 the inflection
#' point is the root of an equation, see the vignette. The hill and weibull curves have an inflection
#' point at a positive time only for b3 b5 > 1; otherwise they grow fastest at t = 0, with an
#' unbounded rate for the hill curve, and the results are NA. The linear model grows at the constant
#' rate b1, without an inflection point: its \code{tmax} and \code{fraction} are NA.
#'
#' A truncated curve (the default of \code{\link{gcTMB}}, at b4 = 0) is the curve without truncation,
#' f(t), shifted down to zero at its threshold b4 and rescaled, b1 (f(t) - f(b4))/(b1 - f(b4)) beyond b4. It has its maximum growth rate at the
#' inflection point of the curve without truncation if that is after the threshold, and otherwise
#' just after the threshold, where the slope jumps from zero: then \code{tmax} is b4 and
#' \code{fraction} zero.
#' For the logistic curve, truncated by default, the inflection point is still at b2 (when b2 > b4),
#' but the maximum growth rate is b1/(4 b3) divided by 1 - f(b4)/b1, larger than that of the curve
#' without truncation, and the fraction of the asymptote reached then is below one half. The closed
#' forms of the logistic curve without truncation, \code{rate} = b1/(4 b3) and \code{fraction} = 1/2,
#' hold only with \code{truncated=FALSE}. The same holds for the curves of fitted groups, with their
#' own b1-b4.
#'
#' The standard errors are by the delta method, with the derivatives of the quantities with respect
#' to the parameters of the curves by automatic differentiation in a TMB template. Where the
#' inflection point is the root of an equation (the gompertz, weibull, normal and gamma curves with an
#' asymmetry b5 different from 1), the root is found numerically and Newton steps from it on the tape
#' of automatic differentiation give the exact derivatives of the implicit function. Profile intervals are available for \code{tmax} (by b2,
#' unless the curve is at its threshold) and \code{rate} (by b1); for \code{fraction}, which depends
#' on the shape of the curve only, \code{confint} returns Wald intervals with a message for
#' \code{method="profile"}.
#'
#' @return A maxrateTMB object: a list with the estimates (\code{coef}), their covariance matrix
#'   (\code{vcov}), and what \code{confint} and \code{profile} need. The estimates are named
#'   \code{tmax}, \code{rate} and \code{fraction}, followed by the name of the curve for curves from
#'   \code{newdata} or named \code{curves}, e.g. \code{rate:trt=0.1}; several unnamed \code{curves}
#'   are numbered.
#' @seealso \code{\link{summary.maxrateTMB}} for the estimates as intercepts, contrasts and interactions, \code{\link{confint.maxrateTMB}} for confidence intervals, \code{\link{timeto}}
#' @examples
#' fit <- gcTMB(Height ~ DAS, data=FabaHeights25, model="logistic")
#' mr <- maxrate(fit)
#' mr
#' confint(mr, method="wald")
#'
#' # the Richards curve, with an estimated asymmetry
#' fitr <- gcTMB(Height ~ DAS, data=FabaHeights25, fix=c(b5=FALSE), link=c(b5="log"))
#' maxrate(fitr)
#'
#' # a curve for each treatment level
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fit2 <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
#' maxrate(fit2)
#'
#' # the curves of two fitted plants, with their predicted random effects
#' fitre <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
#' mrp <- maxrate(fitre, newdata=data.frame(Plant_ID=c(6, 7)), random=TRUE)
#' mrp
#' confint(mrp)
#' @export
maxrate <- function(x, newdata=NULL, random=FALSE, pinteractions=FALSE, curves=NULL){
  checkflag(pinteractions, "pinteractions")
  if (!inherits(x, "gcTMB")) stop("x must be a gcTMB object.")
  if (!(is.logical(random) && length(random) == 1 && !is.na(random))) stop("random must be TRUE or FALSE.")
  if (is.null(curves)) popcurvewarning(x, newdata, random, given=!missing(random))
  terms <- x$reterms
  nu <- if (length(terms) > 0) length(x$sdrl$par.random) else 0
  # weights of the fitted random effects on b1-b5 of each curve: zero for population curves
  W <- NULL
  rl <- NULL
  # without curves or newdata: every combination of the categorical covariates, numeric ones at their medians
  # the default curves, for the contrasts of summary
  grid <- is.null(curves) && is.null(newdata)
  if (is.null(curves) && is.null(newdata)) newdata <- newdatagrid(x)
  if (!is.null(newdata)){
    if (!is.null(curves)) stop("give either curves or newdata, not both.")
    # curves named by the covariates, and by the grouping variables of the random effects with random=TRUE
    curves <- newdatacurves(x, newdata, groups=random)
    if (random && nu > 0){
      rl <- relevels(x, newdata, skip=TRUE)
      W <- lapply(seq_len(nrow(newdata)), function(r) reweights(x, rl, r))
      newgroupwarning(x, newdata, rl, paste("their curves have no random effects of this term, whose variance is included in",
                                            "the standard errors of their estimates."))
    }
  }
  if (is.null(curves)) curves <- diag(5)
  if (!is.list(curves)) curves <- list(curves)
  # unnamed curves: no name for a single curve, numbered otherwise
  if (is.null(names(curves))) names(curves) <- if (length(curves) == 1) "" else seq_along(curves)
  curves <- checkcurves(x, curves, is.null(newdata))
  nc <- length(curves)
  if (is.null(W)) W <- rep(list(matrix(0, 5, nu)), nc)
  cond <- vapply(W, function(w) any(w != 0), logical(1))
  uhat <- if (nu > 0) x$sdrl$par.random else numeric(0)
  # random=TRUE: for each curve and term without a fitted group (a new group), the variance of the
  # random effects is added, with the columns of the term for that curve (1 for the intercept, the
  # covariates of the slopes), as in timeto
  newterm <- matrix(random, nc, length(terms))
  loads <- lapply(terms, function(tm) reloads(tm, matrix(as.numeric(tm$cnms == "(Intercept)"), nc, length(tm$cnms), byrow=TRUE)))
  if (!is.null(rl)){
    newterm <- rl$newgroup
    loads <- lapply(seq_along(terms), function(t) reloads(terms[[t]], rl$X[[t]]))
    if (any(is.na(unlist(loads)))) stop("newdata has missing values in the covariates of the random slopes.")
  } else if (random && any(unlist(lapply(terms, function(tm) tm$cnms)) != "(Intercept)")){
    stop("the variance of the estimates depends on the covariates of the random slopes: give their values in newdata, or use random=FALSE.")
  }

  pv <- x$start
  nb <- sum(!x$fix)
  pv[!x$fix] <- x$sdrl$par.fixed[seq_len(nb)]
  qn <- c("tmax", "rate", "fraction")
  nq <- length(qn)
  est <- numeric(nq*nc)
  # gradient w.r.t. the free coefficients, the fitted random effects, and the random effects of a new
  # group for each term
  nnew <- sum(vapply(terms, function(tm) length(tm$pars), integer(1)))
  grad <- matrix(0, nq*nc, nb + nu + nnew)
  for (i in seq_len(nc)){
    L <- curves[[i]]
    # linear predictors of b1-b5, with the predicted random effects of a fitted group
    lpv <- as.vector(L %*% pv) + as.vector(W[[i]] %*% uhat)
    id <- (i - 1)*nq + seq_len(nq)
    est[id] <- maxratevalue(x, lpv)
    # derivatives w.r.t. the linear predictors of b1-b5, by automatic differentiation
    g <- maxrategradient(x, lpv, est[id])
    # the random effects of a new group u enter b1-b5 additively, so the gradient w.r.t. u is that w.r.t.
    # the parameters of the term, times its columns (first-order, at the population curve)
    gnew <- do.call(cbind, c(list(matrix(0, nq, 0)), lapply(seq_along(terms), function(t)
      g[, terms[[t]]$pars, drop=FALSE] * matrix(loads[[t]][i, ] * newterm[i, t], nq, length(terms[[t]]$pars), byrow=TRUE))))
    grad[id, ] <- cbind((g %*% L)[, !x$fix, drop=FALSE], g %*% W[[i]], gnew)
  }
  # covariance of the coefficients, jointly with the prediction errors of the random effects for the
  # curves of fitted groups, and the covariance of the random effects of a new group
  vc <- if (any(cond)) jointcov(x) else as.matrix(bdiag(fixedcov(x)[seq_len(nb), seq_len(nb), drop=FALSE], matrix(0, nu, nu)))
  cvc <- if (nnew > 0) as.matrix(bdiag(c(list(vc), lapply(recov(x), function(r) r$cov)))) else vc
  v <- grad %*% cvc %*% t(grad)
  # the covariance of the estimates alone, without the variance of new groups, for partest
  grad0 <- grad
  grad0[, nb + nu + seq_len(nnew)] <- 0
  v0 <- grad0 %*% cvc %*% t(grad0)
  nm <- curvelabels(rep(qn, nc), rep(names(curves), each=nq))
  if (anyNA(est) && !islinear(modelindex(x$model))){
    nacurves <- unique(names(curves)[ceiling(which(is.na(est))/nq)])
    warning(if (identical(nacurves, "")) "the curve has" else paste("the curves", paste(nacurves, collapse=", "), "have"),
            " no inflection point at a positive time (b3 b5 <= 1); the results are NA.", call.=FALSE)
  }
  names(est) <- nm
  dimnames(v) <- dimnames(v0) <- list(nm, nm)
  # the covariate values of the curve of each estimate, for the groups of partest
  cdat <- if (!is.null(newdata)) data.frame(newdata[rep(seq_len(nrow(newdata)), each=nq), , drop=FALSE], row.names=NULL, check.names=FALSE)
  res <- list(estimates=est, variance=v, cmpvariance=v0, curvedata=cdat, random=random, fit=x, curves=curves, uweights=W,
              quantity=setNames(rep(qn, nc), nm), curve=setNames(rep(seq_len(nc), each=nq), nm),
              conditional=setNames(rep(cond, each=nq), nm),
              newvar=setNames(rep(apply(newterm, 1, any) & length(terms) > 0, each=nq), nm))
  res$grid <- grid && !is.null(newdata)
  res$pinteractions <- pinteractions
  class(res) <- "maxrateTMB"
  res
}

# names of estimates: the label alone for an unnamed curve, otherwise label:curve
curvelabels <- function(label, curve){
  ifelse(curve == "", label, paste(label, curve, sep=":"))
}

# curves as a list of matrices with 5 rows and one column for each coefficient of the fit; a matrix
# without a row for the asymmetry b5 keeps b5 of the fit, when it is a single coefficient
checkcurves <- function(x, curves, hint=TRUE){
  ncf <- length(x$start)
  npi <- rep(1:5, vapply(x$Xs, ncol, integer(1)))
  lapply(curves, function(L){
    if (!is.matrix(L) || nrow(L) != 5 || ncol(L) != ncf){
      stop("each matrix in curves must have 5 rows (b1-b5) and one column for each of the ", ncf,
           " model coefficients: ", paste(x$coefnames, collapse=", "), ".",
           if (hint && ncf > 5) " Alternatively, give the covariate values of the curves in newdata.")
    }
    if (sum(npi == 5) == 1 && all(L[5, ] == 0)) L[5, npi == 5] <- 1
    L
  })
}

# tmax, rate and fraction of a curve of the fit with the parameters lpv (b1-b5 on the scale of the
# linear predictors)
maxratevalue <- function(fit, lpv){
  b <- curvepars(fit, lpv)
  maxrateR(modelindex(fit$model), b, fittrunc(fit))
}

# Jacobian of tmax, rate and fraction (est, from maxratevalue) w.r.t. the linear predictors lpv of
# b1-b5 of a curve of the fit, a 3 x 5 matrix: from the gcMaxrate TMB template by automatic
# differentiation (method="ad"), with the root of the inflection point found in R, or by central
# differences of maxratevalue (method="fd", the method before version 0.1.0.9044, kept for checks).
# Rows of estimates that are NA or infinite are NA
maxrategradient <- function(fit, lpv, est=maxratevalue(fit, lpv), method=c("ad", "fd")){
  method <- match.arg(method)
  g <- matrix(NA_real_, 3, 5)
  ok <- is.finite(est)
  if (!any(ok)) return(g)
  if (method == "fd"){
    g <- t(sapply(1:5, function(j){
      h <- 1e-5 * max(1, abs(lpv[j]))
      e <- replace(numeric(5), j, h)
      (maxratevalue(fit, lpv + e) - maxratevalue(fit, lpv - e)) / (2*h)
    }))
    g <- t(g)
    g[!ok, ] <- NA
    return(g)
  }
  mod <- modelindex(fit$model)
  b <- curvepars(fit, lpv)
  # the branch of maxrateR, and the root of the inflection point
  branch <- 0L
  x0 <- 0
  if (isstart(mod)){
    if (mod == 8 && b[3] <= 1) branch <- 3L
  } else if (!islinear(mod)){
    m0 <- maxrate0(mod, b[2], b[3], b[5])
    x0 <- if (is.finite(m0[["x"]])) m0[["x"]] else 0
    m <- gcmodel(mod)
    if (fittrunc(fit) && !(m$logtime && b[4] <= 0)) branch <- if (!is.na(m0[["t"]]) && m0[["t"]] > b[4]) 1L else 2L
  }
  obj <- MakeADFun(list(model="gcMaxrate", mod=mod, b1rate=as.integer(fitrate(fit)), lnk=as.integer(linkindex(fit$link)),
                        branch=branch, x0=x0),
                   list(b=lpv), ADreport=TRUE, DLL="gcTMB_TMBExports", silent=TRUE)
  J <- obj$gr()
  g[ok, ] <- J[ok, , drop=FALSE]
  g
}

# inflection point z of the curve without truncation for b1 = 1, as a function of b2, b3 and the
# asymmetry a = b5: the time t, the fraction G of the asymptote and the rate r there; NA without an
# inflection point at a positive time
maxrate0 <- function(mod, b2, b3, a){
  na <- c(t=NA, G=NA, r=NA, x=NA)
  if (!all(is.finite(c(b2, b3, a))) || a <= 0) return(na)
  switch(mod,
    { # logistic, Richards: at z = 0
      c(t=b2, G=(1 + a)^(-1/a), r=(1 + a)^(-(1 + a)/a) / b3, x=0)
    },
    { # gompertz with a power a of the survival function: w = exp(-z), root of
      # (w - 1)(1 - exp(-w)) = (a - 1) w exp(-w)
      w <- if (a == 1) 1 else rootfind(function(w) (w - 1)*(-expm1(-w)) - (a - 1)*w*exp(-w), c(1e-8, 2), "upX")
      if (is.na(w)) return(na)
      S <- -expm1(-w)
      c(t=b2 - b3*log(w), G=-expm1(a*log(S)), r=a*S^(a - 1)*w*exp(-w) / b3, x=w)
    },
    { # hill, LL.5: v = (b2/t)^b3 = (b3 + 1)/(b3 a - 1)
      if (b3*a <= 1 || b2 <= 0) return(na)
      v <- (b3 + 1)/(b3*a - 1)
      tt <- b2 * v^(-1/b3)
      c(t=tt, G=(1 + v)^(-a), r=b3*a*v*(1 + v)^(-a - 1) / tt, x=v)
    },
    { # exponentiated weibull: s = (b3 - 1)/b3 (t/b2)^b3, root of (a - 1) s/(e^s - 1) - s + 1 - 1/b3 = 0
      cc <- (b3 - 1)/b3
      if (b3 <= 1 || b3*a <= 1 || b2 <= 0) return(na)
      s <- if (a == 1) cc else rootfind(function(s) (a - 1)*s/expm1(s) - s + 1 - 1/b3, c(1e-10, 2), "downX")
      if (is.na(s)) return(na)
      tt <- b2 * (s/cc)^(1/b3)
      E <- -expm1(-s)
      c(t=tt, G=E^a, r=b3*a*s*exp(-s)*E^(a - 1) / tt, x=s)
    },
    { # normal, a power a of F: z root of (a - 1) phi(z)/Phi(z) - z = 0, z = 0 for a = 1
      z <- if (a == 1) 0 else rootfind(function(z) (a - 1)*exp(dnorm(z, log=TRUE) - pnorm(z, log.p=TRUE)) - z, c(-1, 1), "downX")
      if (is.na(z)) return(na)
      c(t=b2 + b3*z, G=exp(a*pnorm(z, log.p=TRUE)), r=a*exp((a - 1)*pnorm(z, log.p=TRUE))*dnorm(z) / b3, x=z)
    },
    { # gamma with shape k = b3 and scale b2/(k - 1), a power a of F: x = t (k - 1)/b2, root of
      # (a - 1) p(x)/P(x) + (k - 1)/x - 1 = 0, x = k - 1 for a = 1
      k <- b3
      if (k <= 1 || k*a <= 1 || b2 <= 0) return(na)
      x <- if (a == 1) k - 1 else rootfind(function(x) (a - 1)*exp(dgamma(x, k, log=TRUE) - pgamma(x, k, log.p=TRUE)) + (k - 1)/x - 1,
                                           c(1e-8, k), "downX")
      if (is.na(x)) return(na)
      c(t=x*b2/(k - 1), G=exp(a*pgamma(x, k, log.p=TRUE)), r=a*exp((a - 1)*pgamma(x, k, log.p=TRUE))*dgamma(x, k)*(k - 1)/b2, x=x)
    })
}

# root of a monotone function in an interval, extended in the direction ext
rootfind <- function(f, int, ext){
  tryCatch(uniroot(f, int, extendInt=ext, tol=1e-15, maxiter=1000)$root, error=function(e) NA)
}

# slope dG/dt of the curve without truncation (b1 = 1) at time t
dGdt <- function(mod, t, b2, b3, a){
  m <- gcmodel(mod)
  z <- m$z(t, b2, b3)
  # dz/dt: the gamma time axis is linear, the other models for positive times are on the log time axis
  dz <- if (isTRUE(m$shapeF)) (b3 - 1)/b2 else if (m$logtime) b3/t else 1/b3
  if (m$powS){
    g <- a * exp((a - 1)*m$logS(z, b3)) * m$dens(z, b3)
  } else {
    zs <- z - m$shift(a)
    g <- exp(logG(m, z, a, b3)) * m$pow(a) * m$dens(zs, b3) / m$F(zs, b3)
  }
  g * dz
}

# tmax, rate and fraction of a curve with the parameters b (b1-b5 on their original scale); truncated
# at b4 (trunc=TRUE): the curve without truncation scaled by 1/S4 beyond b4, with S4 = 1 - G(z(b4))
maxrateR <- function(mod, b, trunc=FALSE){
  b <- as.numeric(b)
  # the linear model grows at the constant rate b1, without an inflection point
  if (islinear(mod)) return(c(tmax=NA, rate=b[1], fraction=NA))
  # chapmanrichards, beta and korf: their own closed forms, never truncated
  if (isstart(mod)){
    m0 <- gcmodel(mod)$mr(b[2], b[3], b[4], b[5], b1=b[1])
    return(c(tmax=m0[["t"]], rate=m0[["r"]], fraction=m0[["G"]]))
  }
  m0 <- maxrate0(mod, b[2], b[3], b[5])
  out <- c(tmax=m0[["t"]], rate=b[1]*m0[["r"]], fraction=m0[["G"]])
  if (!trunc) return(out)
  m <- gcmodel(mod)
  # a threshold up to zero does not truncate the curves on the log time axis
  if (m$logtime && b[4] <= 0) return(out)
  S4 <- exp(logS4(m, b[2], b[3], b[4], b[5]))
  if (!is.na(m0[["t"]]) && m0[["t"]] > b[4]){
    return(c(tmax=m0[["t"]], rate=b[1]*m0[["r"]]/S4, fraction=1 - (1 - m0[["G"]])/S4))
  }
  # the curve grows fastest just after its threshold
  c(tmax=b[4], rate=b[1]*dGdt(mod, b[4], b[2], b[3], b[5])/S4, fraction=0)
}


#' maxrateTMB Methods
#'
#' @param x,object A maxrateTMB object, the result of \code{\link{maxrate}}.
#' @param n Integer or NULL. The maximum number of curves printed (rows of the table); NULL (default) for the option \code{gcTMB.print.max}, 100 unless set, e.g. \code{options(gcTMB.print.max = 200)}; \code{Inf} for all. When curves are left out, a note at the end says how many, and how to show or extract all of them
#' @param ... Not used.
#'
#' @return The estimates of the timing and value of the maximum growth rate, and their covariance
#'   matrix
#'
#' @name maxrateTMB-methods
#' @aliases print.maxrateTMB coef.maxrateTMB vcov.maxrateTMB
NULL

#' @rdname maxrateTMB-methods
#' @method print maxrateTMB
#' @export
print.maxrateTMB <- function(x, n=NULL, ...){
  cat("Time of the maximum growth rate (tmax), maximum growth rate (rate) and fraction of the asymptote reached at tmax (fraction):\n\n")
  printestimates(x, names(x$curves)[x$curve], x$quantity, n)
  invisible(x)
}

# the table of the estimates of a timetoTMB or maxrateTMB object, with a row for each curve: a column
# for each covariate of the curves (or their names, for curves given as matrices), and the estimate
# and standard error of each level or quantity (qlab) side by side; n rows at most. cname: the curve of
# each estimate. A footnote says what the standard errors describe
printestimates <- function(x, cname, qlab, n=NULL, digits=3){
  est <- x$estimates
  se <- sqrt(diag(x$variance))
  if (is.null(cname)) cname <- rep("", length(est))
  curves <- unique(cname)
  quants <- unique(qlab)
  first <- match(curves, cname)
  # the covariates of the curves, or their names
  cd <- x$curvedata
  left <- if (!is.null(cd)) {
    out <- cd[first, , drop=FALSE]
    out[] <- lapply(out, function(v) if (is.numeric(v)) format(signif(v, 4)) else as.character(v))
    out
  } else if (length(curves) > 1 || curves != "") data.frame(curve=curves, stringsAsFactors=FALSE) else NULL
  cells <- lapply(quants, function(q){
    id <- vapply(curves, function(cv){
      i <- which(cname == cv & qlab == q)
      if (length(i) == 0) NA_integer_ else i[1]
    }, integer(1))
    e <- est[id]
    s <- se[id]
    fmt <- function(v) ifelse(is.na(v), "NA", format(v, digits=digits))
    setNames(data.frame(fmt(e), fmt(s), stringsAsFactors=FALSE), c(q, "SE"))
  })
  tab <- do.call(cbind, c(if (!is.null(left)) list(left), cells))
  names(tab) <- make.names(names(tab), unique=TRUE)
  heads <- c(if (!is.null(left)) names(left), unlist(lapply(quants, function(q) c(q, "SE"))))
  k <- printrows(n, nrow(tab))
  m <- as.matrix(tab[seq_len(k), , drop=FALSE])
  # the covariates left-aligned, headers included
  if (!is.null(left)) for (j in seq_len(ncol(left))){
    w <- max(nchar(c(heads[j], m[, j])))
    m[, j] <- formatC(m[, j], width=-w)
    heads[j] <- formatC(heads[j], width=-w)
  }
  colnames(m) <- heads
  rownames(m) <- rep("", nrow(m))
  print(m, quote=FALSE, right=TRUE)
  printomitted(k, nrow(tab), "curves", get="coef(x) and vcov(x) return all the estimates, and confint(x) their intervals")
  nv <- x$newvar
  note <- if (!is.null(nv) && any(nv)) "Standard errors of new curves (random=TRUE) include the variance of the random effects, a first-order approximation."
          else if (any(maxrateflag(x))) "Curves of fitted groups, with their predicted random effects."
          else if (length(x$fit$reterms) > 0) "Population curves of the covariates: the standard errors are the precision of the estimates."
  if (!is.null(note)) cat("\n", note, "\n", sep="")
  invisible()
}

#' @rdname maxrateTMB-methods
#' @export
coef.maxrateTMB <- function(object, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "coef")
  object$estimates
}

#' @rdname maxrateTMB-methods
#' @export
vcov.maxrateTMB <- function(object, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "vcov")
  object$variance
}


#' Confidence intervals for the maximum growth rate and its timing
#'
#' Wald, profile likelihood or parametric bootstrap intervals for the estimates of
#' \code{\link{maxrate}}.
#'
#' @param object A maxrateTMB object, the result of \code{\link{maxrate}}.
#' @param parm Character or integer vector, or NULL. Estimates, names or positions in \code{coef(object)}; NULL (default) for all of them
#' @param level Numeric between 0 and 1. The confidence level
#' @param method Character string. "wald" for Wald intervals (default), "profile" for profile likelihood intervals, or "boot" for parametric bootstrap percentile intervals
#' @param nsim Integer. Number of bootstrap simulations
#' @param seed Integer or NULL. Seed for the random number generator of the bootstrap; NULL (default) sets no seed: the draws continue from the current state of the random number generator
#' @param boot A bootstrap.gcTMB object or NULL. A bootstrap sample of the model from \code{\link{bootstrap}}, used instead of new simulations; implies \code{method="boot"}. With NULL (default), method="boot" simulates nsim new bootstrap samples
#' @param ... Further arguments passed to \code{\link{profile.maxrateTMB}} or \code{\link{bootstrap}}.
#'
#' @details Profile intervals are available for \code{tmax} and \code{rate}, see \code{\link{maxrate}};
#' for \code{fraction}, and for \code{tmax} of a curve at its threshold, Wald intervals are returned
#' with a message. Wald intervals use t quantiles with small-sample inference
#' (\code{\link{gcTMBcontrol}}). Bootstrap fits whose curve has no inflection point are left out of
#' the bootstrap intervals.
#'
#' @return a matrix with the lower and upper confidence limits
#' @examples
#' fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
#' mr <- maxrate(fit)
#' confint(mr)
#' confint(mr, parm=c("tmax", "rate"), method="profile")
#' @export
confint.maxrateTMB <- function(object, parm=NULL, level=0.95, method=c("wald", "profile", "boot"), nsim=500, seed=NULL, boot=NULL, ...){
  method <- if (!is.null(boot)) "boot" else match.arg(method)
  est <- coef(object)
  if (is.null(parm)) parm <- seq_along(est)
  if (is.character(parm)) parm <- match(parm, names(est))
  if (any(is.na(parm))) stop("unknown estimates in parm.")
  fit <- object$fit
  lab <- paste(format(100*c((1 - level)/2, (1 + level)/2), trim=TRUE, scientific=FALSE, digits=3), "%")
  ci <- matrix(NA, length(parm), 2, dimnames=list(names(est)[parm], lab))
  se <- sqrt(diag(vcov(object)))[parm]
  z <- zquant(fit, level)
  wald <- cbind(est[parm] - z*se, est[parm] + z*se)
  # estimates with the variance of the random effects of new groups (random=TRUE): Wald intervals only,
  # as the profile and the bootstrap of the coefficients leave that variance out
  if (method != "wald" && any(maxrateflag(object, "newvar")[parm])){
    message("Wald intervals: ", method, " intervals are only available for population curves, maxrate(..., random=FALSE), ",
            "or curves of fitted groups.")
    method <- "wald"
  }
  if (method == "wald") { ci[] <- wald; return(ci) }
  if (method == "boot"){
    # with the random effects of the fitted groups drawn from their conditional distribution at each
    # bootstrap fit, for the curves of fitted groups
    cond <- maxrateflag(object)
    draws <- bootdraws(fit, getboot(fit, boot, nsim, seed, ...), any(cond[parm]))
    r <- fit$obj$env$random
    nb <- sum(!fit$fix)
    vals <- sapply(parm, function(i){
      k <- object$curve[[i]]
      L <- object$curves[[k]]
      q <- match(object$quantity[[i]], c("tmax", "rate", "fraction"))
      apply(draws, 2, function(par){
        pv <- fit$start
        pv[!fit$fix] <- par[seq_len(nb)]
        lpv <- as.vector(L %*% pv)
        if (cond[[i]]) lpv <- lpv + as.vector(object$uweights[[k]] %*% par[r])
        maxratevalue(fit, lpv)[q]
      })
    })
    vals <- matrix(vals, ncol=length(parm))
    ci[] <- t(apply(vals, 2, quantile, probs=c((1 - level)/2, (1 + level)/2), na.rm=TRUE, names=FALSE))
    return(ci)
  }
  # profile: tmax and rate, Wald intervals for the others
  prof <- profileable(object, parm)
  if (any(!prof)){
    message("Wald intervals for ", paste(names(est)[parm][!prof], collapse=", "),
            ": profile intervals are available for tmax and rate of population curves only, and not for tmax at the threshold of a truncated curve.",
            if (any(maxrateflag(object)[parm][!prof])) " Use method=\"boot\" for bootstrap intervals of fitted groups.")
    ci[!prof, ] <- wald[!prof, , drop=FALSE]
  }
  if (any(prof)){
    message("Computing profile confidence intervals ...")
    ci[prof, ] <- confint(profile(object, parm=parm[prof], level=level, ...), level=level)
  }
  ci
}

# estimates parm of a maxrateTMB object with a profile: tmax (not at the threshold of a truncated
# curve) and rate, with finite estimates
profileable <- function(object, parm){
  fit <- object$fit
  b4 <- vapply(parm, function(i){
    pv <- fit$start
    pv[!fit$fix] <- fit$sdrl$par.fixed[seq_len(sum(!fit$fix))]
    linkpars(linkindex(fit$link), as.vector(object$curves[[object$curve[[i]]]] %*% pv))[4]
  }, numeric(1))
  est <- coef(object)[parm]
  q <- object$quantity[parm]
  is.finite(est) & !maxrateflag(object)[parm] & !maxrateflag(object, "newvar")[parm] & (q == "rate" | (q == "tmax" & !(fittrunc(fit) & abs(est - b4) < 1e-10)))
}

# whether the estimates of a maxrateTMB object are for curves of fitted groups, with their predicted
# random effects (FALSE for all estimates of objects without this flag)
maxrateflag <- function(object, flag="conditional"){
  f <- object[[flag]]
  if (is.null(f)) rep(FALSE, length(object$estimates)) else f
}

#' Profile likelihood of the maximum growth rate and its timing
#'
#' Profiles the negative log-likelihood over the time of the maximum growth rate (by b2) or the
#' maximum growth rate (by b1) of a curve, re-optimising the other coefficients.
#'
#' @param fitted A maxrateTMB object, the result of \code{\link{maxrate}}.
#' @param parm Character or integer vector, or NULL. Estimates to profile, names or positions in \code{coef(fitted)}; tmax and rate only. NULL (default) for all of these.
#' @param level Numeric between 0 and 1. The highest confidence level the profiles are computed for.
#' @param maxit Integer. Maximum number of steps in each direction
#' @param progress Logical. Show a progress bar over the profiled estimates
#' @param ... Not used; arguments given here give a warning.
#'
#' @return a profile.maxrateTMB object, which has the confint and plot methods of
#'   \code{\link{profile.gcTMB}}
#' @examples
#' fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
#' pr <- profile(maxrate(fit), parm="rate")
#' confint(pr)
#' @export
profile.maxrateTMB <- function(fitted, parm=NULL, level=0.99, maxit=100, progress=interactive(), ...){
  warnunused(match.call(expand.dots=FALSE)$..., "profile")
  fit <- fitted$fit
  est <- coef(fitted)
  if (is.null(parm)) parm <- which(fitted$quantity != "fraction")
  if (is.character(parm)) parm <- match(parm, names(est))
  if (any(is.na(parm))) stop("unknown estimates in parm.")
  ok <- profileable(fitted, parm)
  if (any(!ok)) stop("profiles are only available for tmax and rate of population curves with finite estimates, and not for tmax at the threshold of a truncated curve: ",
                     paste(names(est)[parm][!ok], collapse=", "), ".")
  mod <- modelindex(fit$model)
  m <- gcmodel(mod)
  trunc <- fittrunc(fit)
  lnk <- linkindex(fit$link)
  pb <- progressbar(length(parm), progress)
  prof <- lapply(parm, function(i){
    q <- fitted$quantity[[i]]
    # the parameter of the curve computed from the profiled value: b2 for tmax, b1 for the rate
    ps <- if (q == "tmax") 2 else 1
    solve <- function(v, lpv){
      b <- linkpars(lnk, lpv)
      if (q == "tmax"){
        # tmax is b2 plus a shift for the curves on the time axis, and b2 times a factor on the log
        # time axis, given b3 and b5; beyond the threshold of a truncated curve
        if (trunc && v <= b[4]) return(NA)
        # chapmanrichards and korf: b2 from the inflection point and b3 in closed form; beta has
        # its inflection point at b2, and the peak of preecebaines is at b2 plus a shift that depends
        # on b4 and b5 only
        if (!is.null(m$b2fromtmax)) return(suppressWarnings(linkfun(lnk[ps], m$b2fromtmax(v, b[3]))))
        if (isstart(mod)) return(suppressWarnings(linkfun(lnk[ps], v - (m$mr(b[2], b[3], b[4], b[5], b1=b[1])[["t"]] - b[2]))))
        u <- maxrate0(mod, if (m$logtime) 1 else 0, b[3], b[5])[["t"]]
        p <- if (m$logtime) v/u else v - u
      } else {
        # the rate is proportional to b1, or b1 itself for b1type="rate"; for preecebaines, to b1 - b3
        p <- if (fitrate(fit)) v else if (!is.null(m$mean)) b[3] + v / maxrateR(mod, replace(b, 1, b[3] + 1), trunc)[["rate"]] else
          v / maxrateR(mod, replace(b, 1, 1), trunc)[["rate"]]
      }
      suppressWarnings(linkfun(lnk[ps], p))
    }
    d <- profilesolved(fit, fitted$curves[[fitted$curve[[i]]]], ps, solve, est[[i]], sqrt(fitted$variance[i, i]),
                       names(est)[i], level, maxit)
    pb$tick()
    d
  })
  pb$close()
  names(prof) <- names(est)[parm]
  attr(prof, "estimates") <- est[parm]
  attr(prof, "cutoff") <- cutoffattr(fit, rep(TRUE, length(parm)))
  class(prof) <- c("profile.maxrateTMB", "profile.gcTMB")
  prof
}

# profile of a quantity of a curve (linear functions L of the coefficients) with the estimate t0 and
# standard error se: at each value, the coefficient of parameter ps with the largest weight in L is
# computed from the value and the other parameters by solvefun(value, lpv), on the scale of its link,
# and the other coefficients are re-optimised
profilesolved <- function(fit, L, ps, solvefun, t0, se, name, level, maxit){
  obj <- fit$obj
  # keep the state of the TMB object, as tmbprofile does
  keep <- c("last.par.best", "random.start", "value.best", "last.par", "inner.control", "tracemgc")
  old <- mget(keep, envir=obj$env, ifnotfound=list(NULL))
  on.exit(for (v in keep) assign(v, old[[v]], envir=obj$env))
  obj$env$inner.control$trace <- FALSE
  obj$env$tracemgc <- FALSE

  free <- which(!fit$fix)
  nf <- length(free)
  par0 <- fit$opt$par
  nllmin <- fit$opt$objective
  cutoff <- profcutoff(level, fit)
  # the Hessian of the likelihood: the model-based covariance, also for a fit with the sandwich covariance
  Hfull <- tryCatch(solve(modelcov(fit)), error=function(e) NULL)
  lo <- if (is.null(fit$lower)) rep(-Inf, length(par0)) else fit$lower
  up <- if (is.null(fit$upper)) rep(Inf, length(par0)) else fit$upper
  oth <- setdiff(1:5, ps)

  w <- L[ps, free]
  if (all(w == 0)) stop(name, " does not depend on an estimated coefficient of b", ps, ".")
  kp <- which.max(abs(w))
  k <- free[kp]
  if (any(L[oth, k] != 0)) stop("the coefficient ", fit$coefnames[k], " of b", ps, " must not enter other parameters in curves.")

  pvfull <- function(par){
    pv <- fit$start
    pv[free] <- par[seq_len(nf)]
    pv
  }
  expand <- function(x, tt){
    par <- append(x, 0, after=kp - 1)
    pv <- pvfull(par)
    lpv <- as.vector(L %*% pv)
    p <- solvefun(tt, lpv)
    par[kp] <- (p - sum(L[ps, -k] * pv[-k])) / L[ps, k]
    list(par=par, lpv=lpv)
  }
  jacobian <- function(e, tt){
    h <- 1e-6
    d <- sapply(oth, function(j){
      hj <- replace(numeric(5), j, h)
      (solvefun(tt, e$lpv + hj) - solvefun(tt, e$lpv - hj)) / (2*h)
    })
    J <- diag(length(par0))[, -kp, drop=FALSE]
    J[kp, seq_len(nf - 1)] <- ((colSums(d * L[oth, free, drop=FALSE]) - L[ps, free]) / L[ps, k])[-kp]
    J
  }
  fn <- function(x, tt){
    e <- expand(x, tt)
    if (!isTRUE(e$par[kp] >= lo[kp] && e$par[kp] <= up[kp])) return(Inf)
    obj$fn(e$par)
  }
  gr <- function(x, tt){
    e <- expand(x, tt)
    as.vector(obj$gr(e$par) %*% jacobian(e, tt))
  }
  he <- if (is.null(Hfull)) NULL else function(x, tt){
    J <- jacobian(expand(x, tt), tt)
    t(J) %*% Hfull %*% J
  }
  step <- se / 5
  side <- function(dir){
    x <- par0[-kp]
    out <- NULL
    for (it in seq_len(maxit)){
      tt <- t0 + dir*it*step
      o <- tryCatch(suppressWarnings(nlminb(x, fn, gr, he, tt=tt, lower=lo[-kp], upper=up[-kp])), error=function(e) NULL)
      if (is.null(o) || !is.finite(o$objective)) break
      x <- o$par
      out <- rbind(out, data.frame(par=tt, deviance=2*(o$objective - nllmin)))
      if (out$deviance[nrow(out)] > cutoff) break
    }
    out
  }
  d <- rbind(side(-1), data.frame(par=t0, deviance=0), side(1))
  d[order(d$par), ]
}
