#' Time to reach a level of the asymptote
#'
#' Estimates the times at which growth curves reach a percentage of their asymptote, or a given
#' response, with standard errors by the delta method and automatic differentiation.
#'
#' @param x A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param level Numeric vector. Levels in percent of the asymptote b1, between 0 and 100 (default 50): the time at which the curve reaches p percent of b1, e.g. b2 + b3 log(p/(100 - p)) for the logistic curve, b2 - b3 log(-log(p/100)) for gompertz, and b2 (p/(100 - p))^(1/b3) for hill. For the logistic, normal and hill curves without truncation, the time of 50 percent is b2. For a curve truncated at the threshold b4 (the default of \code{\link{gcTMB}}), the levels are of the truncated curve, the time at which the curve f without truncation reaches f(b4) + p/100 (b1 - f(b4)). For the chapmanrichards and korf curves, the levels are of the growth above the intercept b4, and for preecebaines of the adult height b1. For \code{type="absolute"}, values of the response; the linear model, which has no asymptote, has only these.
#' @param newdata Data frame or NULL. The values of the covariates in fform, one row for each growth curve, as an alternative to curves; the time is not needed. NULL (default) to use curves; if both are NULL, a curve for every combination of the levels of the categorical covariates (factors, character and logical variables, and numeric ones made factors in the formula, e.g. \code{factor(x)}), with the numeric covariates at their medians in the fitted data, see Details. With grouping variables of the random effects, the curves of fitted groups, see Details. The times are computed at each entry of level for each row, named by the covariate and group values (or by the row names of newdata, if set).
#' @param random Logical. FALSE (default): the times of the population curves of the covariates (the mean curves, with all random effects at zero), with the precision of their estimates; grouping variables in newdata are not used, with a warning. TRUE: the times of individual curves: the rows of newdata with a fitted group (e.g. a plant ID of the data) have the curve of that group, with its predicted random effects; the other rows (a new or missing level, or no grouping variable in newdata) are new curves: the population curve, with a standard error approximated from the variance of the random effects (first order), see Details.
#' @param type Character string. "relative" (default) for levels relative to the asymptote, or "absolute" for the times at which the curves reach the responses in level, on the scale of the response (proportions for binomial, beta-binomial and beta). Responses outside the range of a curve, between zero and the asymptote, give NA, with a warning.
#' @param pinteractions Logical (p for print). Whether \code{\link{summary}} and \code{\link{partest}} show and test the interactions of the covariates of the default curves (no curves and no newdata). FALSE (default): the summary gives the intercepts and contrasts, and partest compares the levels of each covariate averaged over the others, with equal weights (its main effects). TRUE: the summary gives the two-way interactions too (and all of them in its \code{coefficients}), and partest compares all the curves and tests the two-way interactions. The times are estimated for every combination of the levels either way, also when the model has no interactions, as they depend on the parameters nonlinearly: pinteractions only sets what is shown and tested.
#' @param curves Numeric matrix, list of matrices, or NULL. Advanced: custom curves as linear combinations of the model coefficients, instead of newdata, for curves that no row of newdata gives, e.g. a curve averaged over the levels of a factor (weight 1/2 on each of two soils) or a weighted mix of genotypes. Each matrix has 5 rows (b1-b5) and one column for each model coefficient, those of all five parameters, fixed ones included, in their order; the matrices of the curves of newdata are in the element \code{curves} of the result, see the examples of \code{\link{timeto}}. A list gives several curves (each matrix paired with an entry of level); a named list names them. An averaged curve is the curve of the averaged parameters: as the models are nonlinear, its time is not the average of the times of the separate curves. NULL (default) for the curves of newdata, or, if newdata is also NULL, the default curves described there.
#'
#' @details Without curves and newdata, the curves are those of every combination of the levels of the
#' categorical covariates of fform and of the random slopes, with each numeric covariate at its median in
#' the fitted data, named by these values (the medians rounded to 4 significant digits). Combinations that
#' are not in the data are included. These are population curves: the default has no grouping
#' variables of the random effects.
#'
#' Without random effects, or with \code{random=FALSE} (the default), the times are those of the
#' population curves of the covariates, the mean curves with all random effects at zero, and their
#' standard errors include the uncertainty of the fixed effects only: the precision of the estimated
#' times, which shrinks with more data. Grouping variables of the random effects in newdata are not
#' used then, with a warning.
#'
#' With \code{random=TRUE}, the times are those of individual curves. For a curve of a new group (a
#' level not in the data, a missing level, or no grouping variable in newdata), the estimate is that of
#' the population curve, but the standard error also includes the variation of the time between groups,
#' e.g. between the plants of a genotype: \strong{the standard error of a new curve is approximated from
#' the variance of the random effects}, by the delta method to first order at the population curve,
#' g' V g + h' D h, with the gradients g and h of the time with respect to the coefficients (covariance
#' V) and to the random effects of a new group (covariance D, \code{\link{VarCorr}}), as in
#' \code{\link{maxrate}}. The approximation can be poor when the random effects are large and the time
#' depends nonlinearly on the parameters with random effects. For the
#' times that are parameters of the model, e.g. the time of 50 percent of the logistic curve without
#' truncation, b2, the standard deviation of the random effects of that parameter (see
#' \code{\link{VarCorr}}) gives the variation between groups directly. With nested random effects, a
#' row of newdata with only the outer grouping variable, e.g. the plot, has the curve of that plot and
#' the variance of the random effects of a new plant within it.
#'
#' If a row of newdata gives a level of a grouping factor that is in the fitted data (with
#' \code{random=TRUE}), the time of
#' that row is for the curve of the group, with its predicted random effects (the conditional
#' modes), as in \code{\link{predict.gcTMB}}. These are shrunken towards the population curve, more so
#' for groups with few observations. Their standard errors include the uncertainty of the fixed
#' effects and the prediction error of the random effects, from the joint precision matrix of
#' \code{\link[TMB]{sdreport}}. Random effect terms without a grouping variable in newdata, or with a
#' missing level (NA) or a level that is not in the fitted data, are treated as above; the last two
#' with a warning, as in \code{\link{maxrate}}. Profile intervals are not available
#' for the times of fitted groups, see \code{\link{confint.timetoTMB}}.
#'
#' @return A timetoTMB object: a list with the estimated times (\code{coef}), their covariance
#'   matrix (\code{vcov}), and what \code{confint} and \code{profile} need. The times are named by
#'   the level, e.g. \code{10\%} (relative) or \code{y=10} (absolute), followed by the name of the
#'   curve for curves from \code{newdata} or named \code{curves}, e.g. \code{10\%:trt=0.1}; several
#'   unnamed \code{curves} are numbered.
#' @seealso \code{\link{summary.timetoTMB}} for the times as intercepts, contrasts and interactions, \code{\link{confint.timetoTMB}} for confidence intervals, \code{\link{profile.timetoTMB}}
#' @examples
#' fit <- gcTMB(Height ~ DAS, data=FabaHeights25, model="logistic")
#' # days after sowing at which the plants reach 10%, 50% and 90% of their final height
#' tt <- timeto(fit, level=c(10, 50, 90))
#' tt
#' confint(tt)
#' # the day at which they reach a height of 50
#' timeto(fit, level=50, type="absolute")
#'
#' # a curve for each treatment level
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fit2 <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
#' timeto(fit2, level=90)
#' # the same, with the curves given in newdata
#' timeto(fit2, level=90, newdata=data.frame(trt=levels(FabaHeights25$trt)))
#'
#' # advanced: the day at which the curve averaged over the treatments reaches a height of 110, from
#' # the matrices of the curves of the treatments. It is the curve of the averaged parameters, so
#' # its time is not the average of the times of the treatments
#' tr <- timeto(fit2, level=110, type="absolute", newdata=data.frame(trt=levels(FabaHeights25$trt)))
#' avg <- Reduce(`+`, tr$curves)/length(tr$curves)
#' timeto(fit2, level=110, type="absolute", curves=list(average=avg))
#' mean(coef(tr))
#' @export
#'
timeto <- function(x, level=50, newdata=NULL, random=FALSE, type=c("relative", "absolute"), pinteractions=FALSE, curves=NULL){
  checkflag(pinteractions, "pinteractions")
  type <- match.arg(type)
  absolute <- type == "absolute"
  if (!(is.logical(random) && length(random) == 1 && !is.na(random))) stop("random must be TRUE or FALSE.")
  # the levels as given, kept for partest with other curves
  levels0 <- level
  # without curves or newdata: every combination of the categorical covariates, numeric ones at their medians
  # the default curves, for the contrasts of summary
  grid <- is.null(curves) && is.null(newdata)
  if (is.null(curves) && is.null(newdata)) newdata <- newdatagrid(x)
  if (!is.null(newdata)){
    if (!is.null(curves)) stop("give either curves or newdata, not both.")
    popcurvewarning(x, newdata, random, given=!missing(random))
    # every entry of level for every curve, named by the grouping variables only for random=TRUE
    nl <- newdatacurves(x, newdata, groups=random)
    rows <- rep(seq_along(nl), length(level))
    curves <- rep(nl, length(level))
    level <- rep(level, each=length(nl))
  }
  if (is.null(curves)) curves <- diag(5)
  if (!is.list(curves)) curves <- list(curves)
  # unnamed curves: no name for a single curve, numbered otherwise
  if (is.null(names(curves))) names(curves) <- if (length(curves) == 1) "" else seq_along(curves)
  if (length(level) != length(curves)){
    if (length(level) == 1){
      level <- rep(level, length(curves))
    }
    if (length(curves) == 1){
      curves <- rep(curves, length(level))
    }
    if (length(level) != length(curves)){
      stop("level and curves must have the same length or one of them must be of length 1.")
    }
  }
  ncf <- length(x$start)
  # a curves without a row for the asymmetry b5 keeps b5 of the fit, when it is a single coefficient
  npi <- rep(1:5, vapply(x$Xs, ncol, integer(1)))
  if (sum(npi == 5) == 1){
    curves <- lapply(curves, function(L){
      if (is.matrix(L) && nrow(L) == 5 && ncol(L) == ncf && all(L[5, ] == 0)) L[5, npi == 5] <- 1
      L
    })
  }
  for (L in curves){
    if (!is.matrix(L) || nrow(L) != 5 || ncol(L) != ncf){
      stop("each matrix in curves must have 5 rows (b1-b5) and one column for each of the ", ncf,
           " model coefficients: ", paste(x$coefnames, collapse=", "), ".",
           if (is.null(newdata) && ncf > 5) " Alternatively, give the covariate values of the curves in newdata.")
    }
  }
  if (!absolute && islinear(modelindex(x$model))) stop("the linear model has no asymptote; use type=\"absolute\" for the times at which it reaches given responses.")
  if (!absolute && any(level <= 0 | level >= 100)) stop("level must be between 0 and 100 percent of the asymptote.")

  pv <- x$start
  pv[!x$fix] <- x$sdrl$par.fixed[seq_len(sum(!x$fix))]
  nb <- sum(!x$fix)
  terms <- x$reterms
  uhat <- if (length(terms) > 0) x$sdrl$par.random else numeric(0)
  nu <- length(uhat)

  # random effects of each time: the weights W of the fitted random effects on b1-b5, for the rows of
  # newdata with a fitted group (random=TRUE), and the terms whose variance is added for a new group
  # (random=TRUE, no fitted level)
  nt <- length(curves)
  W <- rep(list(matrix(0, 5, nu)), nt)
  newterm <- matrix(random, nt, length(terms))
  # columns of each term for a new group (intercept, covariates of slopes), for each time
  loads <- lapply(terms, function(tm) reloads(tm, matrix(as.numeric(tm$cnms == "(Intercept)"), nt, length(tm$cnms), byrow=TRUE)))
  if (!is.null(newdata) && random && length(terms) > 0){
    rl <- relevels(x, newdata, skip=TRUE)
    W <- lapply(rows, function(r) reweights(x, rl, r))
    newgroupwarning(x, newdata, rl, paste("their curves have no random effects of this term, whose variance is included in",
                                          "the standard errors of their times."))
    newterm <- rl$newgroup[rows, , drop=FALSE]
    loads <- lapply(seq_along(terms), function(t) reloads(terms[[t]], rl$X[[t]][rows, , drop=FALSE]))
    if (any(is.na(unlist(loads)))) stop("newdata has missing values in the covariates of the random slopes.")
  } else if (random && any(unlist(lapply(terms, function(tm) tm$cnms)) != "(Intercept)")){
    stop("the variance of the times depends on the covariates of the random slopes: give their values in newdata, or use random=FALSE.")
  }
  cond <- vapply(W, function(w) any(w != 0), logical(1))

  mod <- modelindex(x$model)
  lnk <- linkindex(x$link)

  # gradient of each time w.r.t. the free coefficients, the fitted random effects, and the random
  # effects of a new group for each term
  tl <- numeric(nt)
  ql <- numeric(nt)
  grad <- matrix(0, nt, nb + nu + sum(vapply(terms, function(tm) length(tm$pars), integer(1))))

  for (i in seq_len(nt)){
    lpv <- as.vector(curves[[i]] %*% pv)
    u <- as.vector(W[[i]] %*% uhat)
    # fraction of the asymptote, or the response for absolute times
    q <- if (absolute) level[i] else level[i]/100
    ql[i] <- q
    qf <- timeq(x, q, lpv + u, absolute)
    if (!is.finite(qf) || (!islinear(mod) && (qf <= 0 || qf >= 1))){
      tl[i] <- NA
      grad[i, ] <- NA
      next
    }

    # time and its gradient w.r.t. (b1-b5, u1-u5) from the gcTime TMB template (its residual r at 0)
    tobj <- MakeADFun(list(model="gcTime", mod=mod, trunc=as.integer(fittrunc(x)), b1rate=as.integer(fitrate(x)), lnk=as.integer(lnk), absolute=as.integer(absolute), q=q),
                      list(b=lpv, u=u, r=0),
                      ADreport=TRUE, DLL="gcTMB_TMBExports", silent=TRUE)
    tl[i] <- tobj$fn()
    tgrad <- tobj$gr()
    gu <- tgrad[6:10]
    gnew <- unlist(lapply(seq_along(terms), function(t) gu[terms[[t]]$pars] * loads[[t]][i, ] * newterm[i, t]))
    grad[i, ] <- c((tgrad[1:5] %*% curves[[i]])[!x$fix], gu %*% W[[i]], gnew)
  }

  # covariance of the free coefficients and the fitted random effects: jointly for times of fitted
  # groups, otherwise of the coefficients only
  cbu <- if (any(cond)) jointcov(x) else as.matrix(bdiag(fixedcov(x)[seq_len(nb), seq_len(nb), drop=FALSE], matrix(0, nu, nu)))
  cvc <- as.matrix(bdiag(c(list(cbu), lapply(recov(x), function(vc) vc$cov))))
  tvar <- grad %*% cvc %*% t(grad)
  # the covariance of the times from the estimates alone, without the variance of the random effects of
  # new groups, for the comparisons of partest
  ext <- nb + nu + seq_len(ncol(grad) - nb - nu)
  grad0 <- grad
  grad0[, ext] <- 0
  cvar <- grad0 %*% cvc %*% t(grad0)
  # 10% (relative) or y=10 (absolute), with the name of the curve if it has one
  tn <- curvelabels(if (absolute) paste("y=", level, sep="") else paste(level, "%", sep=""), names(curves))
  if (anyNA(tl)){
    warning("the curves do not reach the response for ", paste(tn[is.na(tl)], collapse=", "), "; the times are NA.", call.=FALSE)
  }
  names(tl) <- tn
  colnames(tvar) <- rownames(tvar) <- colnames(cvar) <- rownames(cvar) <- tn
  # the fit, linear functions, random effect weights and levels are kept for profile and confint
  names(ql) <- names(tl)
  # the covariate values of the curve of each time, for the groups of partest
  cdat <- if (!is.null(newdata)) data.frame(newdata[rows, , drop=FALSE], row.names=NULL, check.names=FALSE)
  res <- list(estimates=tl, variance=tvar, cmpvariance=cvar, curvedata=cdat, levels=levels0, fit=x, curves=curves, q=ql, type=type, random=random,
              uweights=W, conditional=setNames(cond, names(tl)),
              newvar=setNames(apply(newterm, 1, any) & length(terms) > 0, names(tl)))
  res$grid <- grid && !is.null(newdata)
  res$pinteractions <- pinteractions
  class(res) <- c("timetoTMB", "estimatesTMB")
  return(res)
}

# fraction of the asymptote at a time with level q (absolute=FALSE) or response q (absolute=TRUE), for
# the parameters lpv (b1-b5 on the scale of the linear predictors) of the curve
timeq <- function(fit, q, lpv, absolute){
  if (!absolute) return(q)
  b <- curvepars(fit, lpv)
  (q - intercept(modelindex(fit$model), b[4])) / b[1]
}

# weights of the fitted random effects u on b1-b5 for row r of the random effect design rl of newdata
reweights <- function(object, rl, r){
  w <- matrix(0, 5, length(object$sdrl$par.random))
  uoff <- 0
  for (t in seq_along(object$reterms)){
    tm <- object$reterms[[t]]
    nl <- length(tm$levels)
    for (k in seq_along(tm$pars)) w[tm$pars[k], uoff + (k - 1)*nl + seq_len(nl)] <- as.vector(rl$Zl[[t]][[tm$zcol[k]]][r, ])
    uoff <- uoff + nl*length(tm$pars)
  }
  w
}

# joint covariance of the free coefficients b1-b5 (all fixed parameters with all=TRUE) and the
# prediction errors of the random effects, from the joint precision matrix of sdreport; the likelihood
# is unchanged, so the Hessian of the fit is reused
jointcov <- function(object, all=FALSE){
  env <- object$obj$env
  H <- if (isTRUE(object$sdrl$pdHess)) solve(object$sdrl$cov.fixed)
  sdr <- sdreport(object$obj, par.fixed=object$opt$par, hessian.fixed=H, getJointPrecision=TRUE)
  id <- c(if (all) seq_along(env$par)[-env$random] else seq_len(sum(!object$fix)), env$random)
  C <- tryCatch(solve(sdr$jointPrecision), error=function(e) NULL)
  if (is.null(C)) stop("the joint precision matrix of the coefficients and random effects is singular; check the convergence of the fit.")
  as.matrix(C)[id, id, drop=FALSE]
}

# stop unless the argument named name is TRUE or FALSE
checkflag <- function(v, name){
  if (!is.logical(v) || length(v) != 1 || is.na(v)) stop(name, " must be TRUE or FALSE.", call.=FALSE)
}

# warning of timeto and maxrate with the default random=FALSE (not given) when newdata has grouping
# variables of the random effects (after the bar of each term, not the covariates of the slopes): the
# curves are the population curves of the covariates all the same
popcurvewarning <- function(x, newdata, random, given=FALSE){
  if (isTRUE(random) || given || is.null(newdata) || length(x$reterms) == 0) return(invisible())
  gv <- intersect(names(newdata), unique(unlist(lapply(x$reterms, function(tm) all.vars(str2lang(tm$name)[[3]])))))
  if (length(gv) > 0)
    warning("newdata has the grouping variable", if (length(gv) > 1) "s", " ", paste(gv, collapse=", "), " of the random effects, ",
            "but with random=FALSE (the default) the curves are the population curves of the covariates, without the random effects of these groups; ",
            "random=TRUE gives the curves of the fitted groups.", call.=FALSE)
  invisible()
}

# default newdata of timeto, maxrate and partest: every combination of the levels of the categorical
# covariates of fform (and of the random slopes), with the numeric covariates at their medians in the
# fitted data; NULL without covariates. A numeric covariate made a factor in the formula, e.g.
# factor(trt), counts as categorical, with its values in the data. With parm (1-5), only the covariates
# of that parameter vary, the others are at their first level or median, and the rows are named by the
# covariates of parm only (NULL if it has none). The rows are named by the values, the medians rounded
newdatagrid <- function(x, parm=NULL, by=NULL){
  tl <- c(lapply(x$fterms, function(ft) ft), if (is.null(parm)) lapply(x$reterms, function(tm) tm$xterms))
  tl <- Filter(function(ft) !is.null(ft$terms), tl)
  tv <- all.vars(x$formula[[3]])
  vars <- setdiff(unique(unlist(lapply(tl, function(ft) all.vars(ft$terms)))), tv)
  vary <- if (is.null(parm)) vars else setdiff(all.vars(x$fterms[[parm]]$terms), tv)
  # the covariates of by vary too, also when they do not change parm
  if (!is.null(by)){
    miss <- setdiff(by, vars)
    if (length(miss) > 0) stop("by and average must be among the covariates of fform: ", paste(vars, collapse=", "), "; not ", paste(miss, collapse=", "), ".", call.=FALSE)
    vary <- union(vary, by)
  }
  if (length(vary) == 0) return(NULL)
  xlev <- do.call(c, lapply(tl, function(ft) ft$xlev))
  # variables inside a factor expression of the formula, e.g. factor(trt)
  infactor <- unique(unlist(lapply(setdiff(names(xlev), names(x$data)), function(e) all.vars(str2lang(e)))))
  vals <- lapply(vars, function(v){
    d <- x$data[[v]]
    if (is.null(d)) stop("the covariate ", v, " is not in the fitted data; give the curves in newdata.", call.=FALSE)
    out <- if (!is.null(xlev[[v]])) factor(xlev[[v]], levels=xlev[[v]]) else
      if (is.factor(d)) factor(levels(droplevels(d)), levels=levels(d)) else
      if (is.character(d) || is.logical(d) || v %in% infactor) sort(unique(d[!is.na(d)])) else stats::median(d, na.rm=TRUE)
    if (v %in% vary) out else out[1]
  })
  names(vals) <- vars
  nd <- expand.grid(vals, KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
  lab <- lapply(vary, function(v) paste(v, if (is.numeric(nd[[v]]) && !(v %in% infactor)) format(signif(nd[[v]], 4)) else nd[[v]], sep="="))
  rownames(nd) <- do.call(paste, c(lab, sep=","))
  nd
}

# linear functions of the curves in the rows of newdata: the rows of the design matrices of b1-b5,
# named by the values of the covariates in fform and the grouping variables in newdata, or by the
# row names of newdata if set
newdatacurves <- function(x, newdata, groups=TRUE){
  if (!is.data.frame(newdata) || nrow(newdata) == 0) stop("newdata must be a data frame with at least one row.")
  vars <- unique(unlist(lapply(x$fterms, function(ft) all.vars(ft$terms))))
  miss <- setdiff(vars, names(newdata))
  if (length(miss) > 0) stop("newdata needs the covariates of fform: ", paste(miss, collapse=", "), ".")
  Xs <- lapply(x$fterms, function(ft) designmatrix(ft, newdata))
  if (any(sapply(Xs, anyNA))) stop("newdata has missing values in the covariates of fform.")
  npi <- rep(1:5, sapply(Xs, ncol))
  L <- lapply(seq_len(nrow(newdata)), function(r){
    L <- matrix(0, 5, length(npi))
    for (i in 1:5) L[i, npi == i] <- Xs[[i]][r, ]
    L
  })
  # grouping variables of the random effects in newdata
  gvars <- if (groups) unique(unlist(lapply(x$reterms, function(tm) all.vars(tm$formula))))
  vars <- c(vars, intersect(setdiff(gvars, vars), names(newdata)))
  if (.row_names_info(newdata) > 0){
    names(L) <- rownames(newdata)
  } else if (length(vars) > 0){
    names(L) <- do.call(paste, c(lapply(vars, function(v) paste(v, newdata[[v]], sep="=")), sep=","))
  } else {
    names(L) <- seq_len(nrow(newdata))
  }
  L
}
