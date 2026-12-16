#' Set the parameters of a gcTMB fit
#'
#' \code{update} returns the model with some of its parameters replaced by new values, without fitting
#' it again: the model keeps its structure (fform, rform, model, family, correlation and variance), and
#' \itemize{
#'   \item \code{fixef} sets the coefficients of b1-b5 of \code{fform} (including coefficients fixed in the fit);
#'   \item \code{VarCorr} the covariance matrices of the random effects of \code{rform};
#'   \item \code{sigma} the residual standard deviation, or the dispersion of the other families;
#'   \item \code{corpar} the parameters of the \code{correlation} structure (rho, or the range and nugget);
#'   \item \code{varpar} the parameters of the \code{variance} function.
#' }
#' The parameters that are not given keep their estimates, and the random effects are the conditional
#' modes at the new parameters. The result is not a fit: it is moved away from the maximum of the
#' likelihood, e.g. to be the true model of a simulation study (see \code{\link{simulate.gcTMB}}). The new
#' values are not estimates: the standard errors, the covariance matrix of \code{vcov} and the
#' confidence intervals are NA, and \code{\link{converged}} returns NA. The log-likelihood is that of the
#' data at the new parameters.
#'
#' To fit the model again with other components, e.g. a new \code{fform}, \code{rform},
#' \code{correlation}, \code{variance}, \code{model} or \code{family}, use \code{\link{refit}}; the other
#' arguments of \code{\link{gcTMB}} give an error here. To set parameters of a model with a new
#' component, refit it first and then set the parameters of the new fit, e.g.
#' \code{update(refit(fit, fform=b1 ~ trt), fixef=...)}, as the coefficients of the new fform are not
#' known before the refit.
#'
#' To fit the data as well as possible with a chosen value of a parameter, refit with that parameter
#' fixed instead, e.g. \code{refit(fit, correlation=corCAR1(0.8, form=~ time | ID, fixed=TRUE))} for
#' the autocorrelation, or \code{refit(fit, start=c(b5=2))} for the asymmetry, which is fixed by
#' default; the other parameters are then estimated given it, whereas setting it keeps their values.
#' For gaussian models without random effects, the residual standard deviation set by \code{sigma} is
#' the value given, without the small-sample correction of \code{\link{gcTMB}}.
#'
#' @param object A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param fixef Named numeric vector or NULL. New values of coefficients of b1-b5, named as in
#'   \code{\link{fixef}} (e.g. "b1:(Intercept)"), or by the parameter (e.g. "b1") for a parameter with
#'   a single coefficient. Coefficients fixed in the fit, such as the asymmetry b5 (1 by default), can
#'   be set too, e.g. \code{fixef=c(b5=4)}; they stay fixed. NULL (default) keeps all the coefficients.
#' @param VarCorr List or NULL. New covariance matrices of the random effects, named by the terms as
#'   in \code{\link{VarCorr}}, with the rows and columns in the same order; a single matrix for a model
#'   with one random effect term. The terms that are not given keep their covariance matrices, and NULL (default) keeps all of them.
#' @param sigma Numeric or NULL. The new residual standard deviation (gaussian, of log(y) for
#'   lognormal), or the dispersion parameter of the other families, as returned by
#'   \code{\link{sigma.gcTMB}}. NULL (default) keeps it.
#' @param corpar Numeric or NULL. New parameters of the correlation structure, as returned by
#'   \code{\link{corpars}}, for a model fitted with a \code{correlation} structure: the autocorrelation
#'   rho, between 0 and 1 for \code{\link{corCAR1}} and between -1 and 1 for \code{\link{corAR1}}; for
#'   \code{\link{corExp}} and \code{\link{corGaus}}, a named vector with the new range and/or nugget,
#'   e.g. \code{c(range=10, nugget=0.2)}; for \code{\link{corARMA}}, the p + q coefficients, named as by
#'   \code{corpars} (e.g. \code{c(Phi1=0.5, Theta1=0.2)}) or in that order. NULL (default) keeps them.
#' @param varpar Named numeric vector or NULL. New parameters of the variance function (see
#'   \code{\link{varFunc}}) on their natural scale, named as returned by \code{\link{varpars}}, e.g.
#'   \code{c(power=1)} or \code{c(const=2, power=0.5)} for \code{varConstPower}, or the ratio of a
#'   stratum for \code{varIdent}; the parameters not given keep their values. NULL (default) keeps them.
#' @param ... Not used; other arguments give an error that points to \code{\link{refit}}.
#'
#' @return A gcTMB object.
#' @seealso \code{\link{refit}} to fit the model again with other components.
#'
#' @examples
#' fit <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
#' # a larger asymptote, an asymmetric curve, and a larger variance of b1
#' vc <- VarCorr(fit)$Plant_ID
#' vc[1, 1] <- 2*vc[1, 1]
#' fit2 <- update(fit, fixef=c(b1=150, b5=4), VarCorr=list(Plant_ID=vc))
#' fixef(fit2)
#' VarCorr(fit2)
#' # a weaker autocorrelation of the residuals, the other parameters unchanged
#' fitc <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25,
#'               correlation=corCAR1(form=~ DAS | Plant_ID))
#' corpars(update(fitc, corpar=0.7))
#' # a residual standard deviation proportional to the fitted curve
#' fitv <- gcTMB(Height ~ DAS, data=FabaHeights25, variance=varPower())
#' varpars(update(fitv, varpar=c(power=1)))
#'
#' @importFrom stats update
#' @export
update.gcTMB <- function(object, fixef=NULL, VarCorr=NULL, sigma=NULL, corpar=NULL, varpar=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "update"))) return(eval.parent(cl))
  other <- names(match.call(expand.dots=FALSE)$...)
  if (length(match.call(expand.dots=FALSE)$...) > 0){
    stop("update() sets parameters of a fit (fixef, VarCorr, sigma, corpar, varpar)",
         if (length(other) > 0 && any(other != "")) paste(" and has no argument ", paste(other[other != ""], collapse=", "), sep=""),
         "; to fit the model again with other components, use refit(), e.g. refit(fit, fform=b1 ~ trt).", call.=FALSE)
  }
  if (is.null(fixef) && is.null(VarCorr) && is.null(sigma) && is.null(corpar) && is.null(varpar)){
    stop("give new parameter values in fixef, VarCorr, sigma, corpar or varpar; to fit the model again, use refit().", call.=FALSE)
  }
  env <- object$obj$env
  pl <- env$parList(object$opt$par)
  start <- object$start

  if (!is.null(fixef)){
    j <- matchcoefs(object, fixef)
    npi <- as.integer(sub("^b([1-5]):.*", "\\1", object$coefnames))
    pos <- ave(npi, npi, FUN=seq_along)
    for (k in seq_along(j)){
      pl[[paste("b", npi[j[k]], sep="")]][pos[j[k]]] <- unname(fixef[k])
      start[j[k]] <- unname(fixef[k])
    }
  }

  if (!is.null(VarCorr)){
    tn <- retermnames(object)
    if (is.matrix(VarCorr)){
      if (length(tn) != 1) stop("VarCorr must be a list of covariance matrices named by the random effect terms: ", paste(tn, collapse=", "), ".")
      VarCorr <- setNames(list(VarCorr), tn)
    }
    if (!is.list(VarCorr) || is.null(names(VarCorr)) || any(!(names(VarCorr) %in% tn))){
      stop("VarCorr must be a list of covariance matrices named by the random effect terms: ", paste(tn, collapse=", "), ".")
    }
    toff <- 0
    for (t in seq_along(object$reterms)){
      np <- length(object$reterms[[t]]$pars)
      nt <- np + np*(np - 1)/2
      S <- VarCorr[[tn[t]]]
      if (!is.null(S)) pl$theta[toff + seq_len(nt)] <- covtheta(as.matrix(S), np, tn[t])
      toff <- toff + nt
    }
  }

  if (!is.null(sigma)){
    if (object$family %in% c("poisson", "binomial")) stop("the ", object$family, " family has no residual standard deviation or dispersion parameter.")
    if (length(sigma) != 1 || !is.finite(sigma) || sigma <= 0) stop("sigma must be a single positive number.")
    pl$log_sigma <- log(sigma)
  }

  if (!is.null(corpar)){
    rho <- corpar
    ct <- cortypeindex(object$correlation)
    if (ct == 0) stop("the model has no autocorrelation; fit it with a correlation structure, e.g. correlation=corCAR1(form=~ time | group).")
    if (ct == 5){
      # ARMA(p, q): all the coefficients, named as by corpars
      pn <- names(corpars(object))
      if (!is.numeric(rho) || length(rho) != length(pn) || any(!is.finite(rho)) || (!is.null(names(rho)) && !setequal(names(rho), pn)))
        stop("for corARMA, corpar must be the ", length(pn), " coefficients ", paste(pn, collapse=", "), ", as returned by corpars().")
      if (!is.null(names(rho))) rho <- rho[pn]
      pl$cor_par <- armaunconstrained(unname(rho), attr(object$correlation, "p"))
    } else if (ct >= 3){
      # spatial structures: the range and nugget, as named by corpars
      pn <- names(corpars(object))
      if (!is.numeric(rho) || is.null(names(rho)) || any(!(names(rho) %in% pn)) || any(!is.finite(rho))){
        stop("for ", class(object$correlation)[1], ", corpar must be a named vector with ", paste(pn, collapse=" and/or "), ", as returned by corpars().")
      }
      if ("range" %in% names(rho)){
        if (rho[["range"]] <= 0) stop("the range must be positive.")
        pl$cor_par[1] <- log(rho[["range"]])
      }
      if ("nugget" %in% names(rho)){
        if (rho[["nugget"]] <= 0 || rho[["nugget"]] >= 1) stop("the nugget must be between 0 and 1.")
        pl$cor_par[2] <- stats::qlogis(rho[["nugget"]])
      }
    } else {
      lo <- if (ct == 1) -1 else 0
      if (length(rho) != 1 || !is.finite(rho) || rho <= lo || rho >= 1) stop("corpar must be a single number between ", lo, " and 1 for ", class(object$correlation)[1], ".")
      # on the unconstrained scale of nlme
      pl$cor_par <- if (ct == 1) log((1 + rho)/(1 - rho)) else stats::qlogis(rho)
    }
  }

  if (!is.null(varpar)){
    vt <- vartypeindex(object$variance)
    if (vt == 0) stop("the model has no variance function; fit it with one, e.g. variance=varPower().")
    info <- varparinfo(object$variance, object$varlevels)
    vn <- info$name
    if (!is.numeric(varpar) || is.null(names(varpar)) || any(!(names(varpar) %in% vn)) || any(!is.finite(varpar))){
      stop("varpar must be a named vector with some of ", paste(vn, collapse=", "), ", as returned by varpars().")
    }
    for (nm in names(varpar)){
      k <- match(nm, vn)
      v <- varpar[[nm]]
      if (is.na(info$index[k])) stop("the reference stratum ", nm, " of varIdent has the ratio 1.")
      if (info$log[k]){
        if (v <= 0) stop("the ", info$what[k], " must be positive.")
        pl$var_par[info$index[k]] <- log(v)
      } else {
        pl$var_par[info$index[k]] <- v * info$factor[k]
      }
    }
  }

  # a new objective function: the one of the fit is shared with the original object
  rnd <- !is.null(env$random)
  obj <- MakeADFun(env$data, pl, map=env$map, random=if (rnd) "u", DLL="gcTMB_TMBExports", silent=TRUE)
  par <- obj$par
  nll <- obj$fn(par)
  obj$env$last.par.best <- obj$env$last.par
  # the values at the new parameters, e.g. the conditional modes of the random effects and the
  # correlations of the random effects; no standard errors
  sdr <- suppressWarnings(sdreport(obj, par.fixed=par, hessian.fixed=diag(length(par)), getReportCovariance=FALSE))
  sdr$cov.fixed[] <- NA
  sdr$pdHess <- FALSE
  ssdr <- suppressWarnings(summary(sdr))
  ssdr[, 2] <- NA

  object$obj <- obj
  object$start <- start
  object$estimates <- par
  object$opt$par <- par
  object$opt$objective <- nll
  object$opt$message <- "parameters set by update()"
  object$sdrl <- sdr
  object$ssdrl <- ssdr
  object$rdf <- NULL
  object$vcovinfo <- NULL
  object$modified <- TRUE
  object$call <- match.call()
  object
}

# indices in coefnames of the coefficients named in x: full names, or the parameter (e.g. "b1") for
# a parameter with a single coefficient
matchcoefs <- function(object, x){
  if (is.null(names(x)) || any(names(x) == "")) stop("fixef must be a named vector, e.g. c(b1=150).")
  cn <- object$coefnames
  par <- sub(":.*", "", cn)
  vapply(names(x), function(nm){
    j <- which(cn == nm)
    if (length(j) == 0) j <- which(par == nm)
    if (length(j) == 0) stop("unknown coefficient ", nm, "; the coefficients are ", paste(cn, collapse=", "), ".", call.=FALSE)
    if (length(j) > 1) stop("parameter ", nm, " has several coefficients; give their full names: ", paste(cn[j], collapse=", "), ".", call.=FALSE)
    j
  }, integer(1))
}

# variance parameters theta of a term with np random coefficients from its covariance matrix S: the
# log standard deviations and the unconstrained parameters of the correlation matrix (see corrmatrix)
covtheta <- function(S, np, name){
  if (!all(dim(S) == np)) stop("the covariance matrix of ", name, " must be ", np, " x ", np, ".", call.=FALSE)
  if (!isSymmetric(unname(S)) || any(diag(S) <= 0)) stop("the covariance matrix of ", name, " must be symmetric with positive variances.", call.=FALSE)
  sd <- sqrt(diag(S))
  if (np == 1) return(log(sd))
  Lc <- tryCatch(t(chol(cov2cor(S))), error=function(e) stop("the covariance matrix of ", name, " must be positive definite.", call.=FALSE))
  L <- Lc / diag(Lc)
  c(log(sd), t(L)[upper.tri(L)])
}

#' Convergence of a gcTMB fit
#'
#' Whether the fit converged to a maximum of the likelihood. A fit that failed with an error and was
#' returned by \code{control=list(onerror="warning")} (see \code{\link{gcTMBcontrol}}) has not
#' converged, with its error as the reason. Otherwise: the negative log-likelihood is finite,
#' the optimiser reports convergence, the Hessian of the parameters is positive definite (not checked
#' for fits with \code{control=list(sdreport=FALSE)}, see \code{\link{gcTMBcontrol}}), and the
#' largest absolute gradient is below \code{gradtol}. By default, fits with standard deviations of
#' the random effects close to zero count as converged; with \code{singular=TRUE} such singular fits
#' do not (a standard deviation below \code{sdtol}, or with a standard error of its log that is not
#' finite or above 100, as in \code{summary}). Note that the Hessian of a singular fit is often not
#' positive definite. The reason for a Hessian that is not positive definite names the parameters that
#' the data cannot separate (\code{flatdirs} of \code{summary}, see \code{\link{gcTMB-methods}}).
#'
#' A fit with \code{control=list(restart=TRUE)} (see \code{\link{gcTMBcontrol}}) that was optimised a
#' second time from its estimates, whose log-likelihood the restart changed by less than \code{lltol}
#' (in either direction), and whose largest absolute gradient is at most \code{restartgradtol}, is at
#' the maximum: the convergence message of the optimiser and the gradient are then not checked against
#' gradtol. With few groups and several correlated random effects, the likelihood is often too flat in
#' some directions for nlminb to report convergence or reach a gradient below gradtol, although the
#' maximum is reached. A restart that made the log-likelihood worse (the first fit is then kept), or
#' that leaves a gradient above restartgradtol, does not confirm the maximum.
#'
#' @section Messages of the optimiser:
#' The optimiser, \code{\link{nlminb}} (the PORT routines), ends with a message and its code in
#' brackets, shown by \code{summary} (\code{Optimiser:}) and kept in \code{fit$opt$message}. The codes
#' 3 to 6 are convergence (\code{fit$opt$convergence} is 0), the others are not:
#' \describe{
#'   \item{X-convergence (3)}{the parameters changed by less than their relative tolerance in the last
#'     steps.}
#'   \item{relative convergence (4)}{the negative log-likelihood can decrease by less than its relative
#'     tolerance, the usual message of a converged fit.}
#'   \item{both X-convergence and relative convergence (5)}{both of 3 and 4.}
#'   \item{absolute function convergence (6)}{the negative log-likelihood is close to zero.}
#'   \item{singular convergence (7)}{the Hessian is (nearly) singular at the point where the optimiser
#'     stopped: the likelihood is flat in some direction, so that some parameters, or combinations of
#'     them, are not determined by the data, e.g. a variance of random effects close to zero, more
#'     random effects than the groups can support, or parameters that can trade off against each
#'     other. \code{summary} names these directions (\code{flatdirs}).}
#'   \item{false convergence (8)}{the steps became so small that the optimiser could not continue,
#'     although the gradient is not close enough to zero for convergence: the likelihood decreased less
#'     than the optimiser predicted from its gradient and Hessian. Usual causes are a likelihood that is
#'     very flat in some direction (as for code 7), a likelihood that is not smooth (e.g. the threshold
#'     b4 of a truncated curve at an observation time), parameters on very different scales, or a
#'     likelihood that cannot be evaluated precisely (e.g. a Laplace approximation with extreme random
#'     effects). The fit is often at, or close to, the maximum nonetheless.}
#'   \item{function evaluation limit reached without convergence (9)}{more evaluations are needed:
#'     raise \code{eval.max} of \code{\link{gcTMBcontrol}}.}
#'   \item{iteration limit reached without convergence (10)}{more iterations are needed: raise
#'     \code{iter.max} of \code{\link{gcTMBcontrol}}.}
#' }
#' For the codes 7 and 8: optimise once more from the estimates with \code{control=list(restart=TRUE)}
#' (see \code{\link{gcTMBcontrol}}); a restart that hardly changes the log-likelihood shows that the
#' fit is at the maximum, which \code{converged} then accepts. Otherwise, look at the flat directions
#' of \code{summary}, try other starting values (\code{start}, or a grid search with \code{gsl},
#' \code{gsu} and \code{gsn} of \code{\link{gcTMB}}), a log link for a parameter on a large scale, or a
#' simpler model, e.g. fewer or uncorrelated random effects.
#'
#' @param object A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param gradtol Numeric. The largest acceptable absolute gradient of the negative log-likelihood,
#'   projected on the bounds of the coefficients.
#' @param singular Logical. If TRUE, singular fits, with a standard deviation of the random effects
#'   close to zero, count as not converged; FALSE (default) accepts them.
#' @param sdtol Numeric. With singular=TRUE, standard deviations of the random effects below sdtol
#'   make the fit singular.
#' @param lltol Numeric. For a fit restarted by \code{control=list(restart=TRUE)}: if the restart
#'   changed the log-likelihood by less than lltol (and the gradient is at most restartgradtol), the
#'   optimiser message and the gradient are not checked against gradtol.
#' @param restartgradtol Numeric. For a fit restarted by \code{control=list(restart=TRUE)}: the
#'   largest absolute gradient that a restart which hardly changed the log-likelihood can accept; a
#'   larger gradient is reported, as the optimiser then stalled twice at a point that is not a maximum.
#' @param coeftol Numeric. Coefficients on the scale of a log or logit link (the effects of covariates,
#'   and the intercepts of logit links) larger than coeftol in absolute value are noted, as a sign of a
#'   parameter running off to the edge of its range, e.g. a complete separation. The intercepts of log
#'   links are not checked, as they depend on the units of the data; in a formula without an intercept,
#'   e.g. \code{b1 ~ 0 + Genotype}, the coefficients of the first factor are the intercepts of its levels
#'   and are not checked either.
#' @param scaletol Numeric. Columns of the design matrices of the fixed effects whose standard deviations
#'   differ by a factor larger than scaletol are noted, a cause of false convergence.
#'
#' @details The notes (attribute \code{notes}, only when there are any) are the further diagnostics of
#'   \code{diagnose()} of glmmTMB: large coefficients on a log or logit scale, an asymptote b1 of the
#'   population curves beyond 100 times the largest observation, and covariates on very different
#'   scales. Large Wald statistics are not noted: in growth curves they mostly mean large, precisely
#'   estimated effects, and standard errors that are too small because of a nearly singular Hessian are
#'   found by the check of the Hessian itself. They do not decide the convergence: a fit with notes can have converged,
#'   but its estimates or standard errors deserve a closer look.
#'
#' @return TRUE or FALSE, with the attribute \code{reasons}, a character vector of the failed checks
#'   (empty for a converged fit), and, when there are any, the attribute \code{notes}, the diagnostics
#'   above. NA for a model with parameters set by \code{\link{update.gcTMB}}.
#'
#' @examples
#' fit <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
#' converged(fit)
#'
#' @export
converged <- function(object, gradtol=1e-3, singular=FALSE, sdtol=1e-8, lltol=1e-6, restartgradtol=1, coeftol=10, scaletol=1e4){
  if (isTRUE(object$modified)) return(structure(NA, reasons="parameters set by update()"))
  s <- summary(object)
  sds <- unlist(lapply(s$varcor, function(vc) setNames(vc$sd, paste(vc$group, vc$labels))))
  small <- names(sds)[sds < sdtol]
  # a restart (control restart=TRUE) that hardly changed the log-likelihood, in either direction, and
  # left a gradient that is only moderately large: the fit is at the maximum. A restart that made the
  # fit worse (a negative improvement, the first fit is kept) confirms nothing, nor does one that stalls
  # at the same point with a large gradient.
  imp <- object$restart$improvement
  stable <- !is.null(object$restart) && is.finite(imp) && abs(imp) < lltol &&
    is.finite(s$maxgrad) && s$maxgrad <= restartgradtol
  # a fit that failed with an error (control onerror="warning"): its error is the reason
  if (!is.null(object$fiterror)) return(structure(FALSE, reasons=paste("the fit failed:", object$fiterror)))
  reasons <- c(
    if (!is.finite(as.numeric(s$logLik))) "the log-likelihood is not finite",
    if (!stable && s$convergence != 0) paste("the optimiser did not converge:", optexplain(s$message)),
    if (!isTRUE(s$nosdreport) && (!isTRUE(s$pdHess) || isTRUE(s$nearsingular)))
      paste("the Hessian is", if (isTRUE(s$nearsingular)) " nearly singular" else " not positive definite", if (length(s$flatdirs) > 0)
        paste("; flat direction", if (length(s$flatdirs) > 1) "s", ": ", paste(flattext(s$flatdirs), collapse="; "), sep=""), sep=""),
    if (!stable && is.finite(s$maxgrad) && s$maxgrad > gradtol) paste("the largest absolute gradient is", format(s$maxgrad, digits=2)),
    if (!is.finite(s$maxgrad)) "the gradient is not finite",
    if (singular && length(union(s$singular, small)) > 0) paste("singular fit:", paste(union(s$singular, small), collapse=", ")))
  notes <- convergednotes(object, s, coeftol, scaletol)
  out <- structure(length(reasons) == 0, reasons=reasons)
  # only when a check found something, so that the printed result is otherwise unchanged
  if (length(notes) > 0) attr(out, "notes") <- notes
  out
}

# the diagnostics of converged() that do not decide the convergence (attribute notes), as diagnose() of
# glmmTMB: coefficients that are large on the scale of a log or logit link (not the intercepts of log
# links, which depend on the units of the data, including the intercepts of the levels in a formula
# without an intercept), an asymptote far beyond the data, and columns of the design matrices on very
# different scales. Large Wald statistics are not noted (removed in 0.2.3): growth curves have large,
# precisely estimated effects, and a nearly singular Hessian is checked by converged() itself.
interceptcols <- function(X){
  # the columns of a design matrix that are intercepts: "(Intercept)", or, in a formula without one
  # (e.g. b1 ~ 0 + Genotype), the columns of its first term when they are indicators that add up to one
  # in every row, the intercepts of the levels of a factor coded with all its levels
  out <- colnames(X) == "(Intercept)"
  if (any(out) || ncol(X) == 0) return(out)
  a <- attr(X, "assign")
  if (is.null(a) || length(a) != ncol(X) || !any(a > 0)) return(out)
  first <- a == min(a[a > 0])
  Xf <- X[, first, drop=FALSE]
  if (all(Xf %in% c(0, 1)) && all(abs(rowSums(Xf) - 1) < 1e-12)) out[first] <- TRUE
  out
}

convergednotes <- function(object, s, coeftol, scaletol){
  cf <- s$coefficients
  if (is.null(cf) || nrow(cf) == 0) return(character(0))
  npi <- rep(1:5, vapply(object$Xs, ncol, integer(1)))[!object$fix]
  lnk <- vapply(npi, function(p) object$link[[paste("b", p, sep="")]], character(1))
  icpt <- unlist(lapply(object$Xs, interceptcols))[!object$fix]
  big <- lnk %in% c("log", "logit", "logm1") & (!icpt | lnk == "logit") & is.finite(cf[, 1]) & abs(cf[, 1]) > coeftol
  fmt <- function(v) format(v, digits=3)
  out <- c(
    if (any(big)) paste("large coefficients on the scale of their link (|b| > ", coeftol, "): ",
                        paste(rownames(cf)[big], "=", fmt(cf[big, 1]), collapse=", "),
                        "; a parameter may be running off to the edge of its range", sep=""))
  # the asymptote of the population curves against the largest observation
  ast <- asymptotenote(object)
  if (!is.null(ast)) out <- c(out, ast)
  # standard deviations of the non-constant columns of the design matrices of b1-b5
  sds <- unlist(lapply(object$Xs, function(X) apply(X, 2, stats::sd)))
  sds <- sds[is.finite(sds) & sds > 0]
  if (length(sds) >= 2 && max(sds)/min(sds) > scaletol){
    out <- c(out, paste("the covariates of the fixed effects are on very different scales (standard deviations of the columns of the design from ",
                        fmt(min(sds)), " to ", fmt(max(sds)), "), a cause of false convergence; centre or rescale them, e.g. by scale()", sep=""))
  }
  out
}

# a note when the asymptote b1 of the population curves exceeds 100 times the largest absolute observed
# response, e.g. an asymptote drifting away with no data near it; NULL otherwise, or when b1 is not an
# asymptote (the linear model, b1type = "rate")
asymptotenote <- function(object){
  if (islinear(modelindex(object$model)) || fitrate(object)) return(NULL)
  y <- tryCatch(stats::model.response(stats::model.frame(object$formula, data=object$data, na.action=stats::na.omit)), error=function(e) NULL)
  if (is.null(y)) return(NULL)
  if (is.matrix(y)) y <- y[, 1]/rowSums(y)
  ymax <- max(abs(y), na.rm=TRUE)
  b1 <- tryCatch(predict(object, random=FALSE, type="parameters")[, "b1"], error=function(e) NULL)
  if (is.null(b1) || !is.finite(ymax) || ymax <= 0) return(NULL)
  b1max <- max(abs(b1), na.rm=TRUE)
  if (is.finite(b1max) && b1max > 100*ymax)
    paste("the asymptote b1 of the population curves reaches ", format(b1max, digits=3), ", more than 100 times the largest observation (",
          format(ymax, digits=3), "): it may be drifting away, with no data near it", sep="")
}

# the optimiser message of nlminb that did not converge, with a short explanation of its code and where
# to read more (the section "Messages of the optimiser" of ?converged)
optexplain <- function(msg){
  code <- optcode(msg)
  why <- if (is.na(code)) NULL else switch(as.character(code),
    "7"="the likelihood is flat in some direction, so that some parameters are not determined by the data",
    "8"="the optimiser could not make further progress although the gradient is not close to zero, often from a likelihood that is very flat in some direction or not smooth; the fit may still be at the maximum",
    "9"="the optimiser needs more evaluations of the likelihood",
    "10"="the optimiser needs more iterations",
    NULL)
  paste0(msg, if (!is.null(why)) paste0(": ", why), "; see the section \"Messages of the optimiser\" of ?converged. Fix: ", fithint(code))
}

# the code in brackets at the end of a message of nlminb, NA without one
optcode <- function(msg) suppressWarnings(as.integer(sub(".*\\((\\d+)\\)\\s*$", "\\1", msg)))

# the suggested fix of a problem of a fit, for the warnings of the fit, summary, converged and the
# progress of verbose: kind is the code of a message of the optimiser that is not convergence (7, 8, 9,
# 10; other codes and NA get a general fix), or "nonfinite" (the likelihood is not finite), "hessian"
# (a Hessian that is not positive definite or nearly singular) or "corr" (a correlation of the random
# effects close to -1 or 1)
fithint <- function(kind){
  general <- "control=list(restart=TRUE) optimises once more from the estimates; otherwise try other starting values (start, or a grid search with gsl, gsu and gsn of gcTMB)."
  if (length(kind) != 1 || is.na(kind)) return(general)
  switch(as.character(kind),
    "7"=paste("see the flat or weakest direction in summary(fit), and simplify the parameters it involves: uncorrelated random effects",
              "(the double bar, e.g. b1 + b2 ~ 1 || ID), fewer random effects, or a parameter fixed (fix of gcTMB);",
              "control=list(restart=TRUE) shows whether the fit is at the maximum all the same."),
    "8"=paste("control=list(restart=TRUE) shows whether the fit is at the maximum all the same; otherwise try other starting values",
              "(start, or a grid search with gsl, gsu and gsn of gcTMB), a log link for a parameter on a large scale, covariates",
              "on similar scales, or a simpler model (see the weakest direction in summary(fit))."),
    "9"="raise eval.max of gcTMBcontrol, e.g. control=list(eval.max=4000) (default 2000).",
    "10"="raise iter.max of gcTMBcontrol, e.g. control=list(iter.max=2000) (default 1000).",
    nonfinite=paste("try other starting values (start, or a grid search with gsl, gsu and gsn of gcTMB), and check for observations",
                    "the model cannot give, e.g. zeros with family=\"lognormal\", or positive counts where the curve is zero",
                    "before its threshold b4; a log link keeps a parameter positive."),
    hessian=paste("the data cannot separate the parameters of the direction: fix one of them (fix of gcTMB), drop a covariate",
                  "or random effect among them, or use uncorrelated random effects (the double bar, e.g. b1 + b2 ~ 1 || ID)."),
    corr=paste("the data cannot estimate the correlation: use uncorrelated random effects (the double bar, e.g. b1 + b2 ~ 1 || ID),",
               "or fewer random effects."),
    general)
}
