#' Starting values for a gcTMB model
#'
#' Computes starting values for the fixed-effect parameters of a growth curve,
#' which can be inspected, modified, and passed to the \code{start} argument of \code{\link{gcTMB}}.
#'
#' Method "lm" linearises the growth curve: for a given asymptote b1, the mean response y at each
#' time t is transformed to a straight line in t or log(t): log(y/(b1 - y)) = (t - b2)/b3 for the
#' logistic curve, -log(-log(y/b1)) = (t - b2)/b3 for gompertz, qnorm(y/b1) = (t - b2)/b3 for normal,
#' log(y/(b1 - y)) = b3 (log t - log b2) for hill, and log(-log(1 - y/b1)) = b3 (log t - log b2) +
#' log((b3 - 1)/b3) for weibull. A linear regression of the transformed responses on t or log(t)
#' gives b2 and b3 from its intercept and slope, e.g. b3 as the inverse of the slope and b2 as the time
#' at which the line crosses zero for the logistic model; with b2 or b3 given in \code{start}, only the other one is
#' estimated. The weibull shape b3 starts at least at 1.1. The observed responses
#' often do not reach the asymptote yet, so b1 is profiled: for asymptotes from just above the
#' largest mean response to four times it, the linearised fit gives b2 and b3, b1 is refitted by least
#' squares for this curve, and the asymptote with the smallest residual sum of squares is used.
#' Mean responses below 1\% or above 99\% of the asymptote carry little information about the
#' linearised curve and are left out. With covariates in \code{fform}, the pooled starting value of
#' each parameter is projected onto its design matrix, giving the intercept or each group the pooled
#' value and contrasts a value of zero. Then, for each parameter with coefficients of covariates
#' without a starting value in \code{start} (NA), the starting values are computed in the same way within
#' each combination of the covariates of fform (each cell), and these coefficients are the least
#' squares fit of the cell values, on the scale of the link, on the design, weighted by the numbers of
#' observations of the cells, with the given coefficients kept: e.g. the contrast of a factor is the
#' difference of the starting values of its levels. Coefficients given in \code{start} are kept, so 0
#' for the contrasts gives the pooled starting values. Cells with fewer than 5 distinct times are left
#' out, and with more than 50 cells the pooled starting values are kept. The threshold b4, fixed at 0 by default, starts when estimated where the curve
#' without truncation reaches 1\% of its asymptote; for the count families also before the first
#' time with a positive count, and for the lognormal and beta families before all times, as positive
#' responses are impossible before the threshold. The asymmetry b5 starts at 1, the symmetric curve,
#' with which b2 and b3 are linearised unless b5 is given in start; b4 without truncation starts at 0.
#'
#' The beta, beta_capped, chapmanrichards and korf curves are not linearised: b1-b3 are fitted by
#' least squares to the mean responses (above the intercept b4 of chapmanrichards and korf), with
#' b4 at its value in start, or by default 1.3 (chapmanrichards, korf) or 0 (beta). For chapmanrichards and korf, the
#' asymptote b1 is at most twice the largest mean response, as pooled over groups the least squares may
#' have no finite asymptote. For chapmanrichards they start from the shape b3 = 3, for korf
#' from the shape b3 = 2, with the rate or coefficient b2 that puts the inflection point where the
#' mean response is closest to the fraction of the asymptote reached there.
#'
#' Method "grid" evaluates the likelihood at all combinations of a grid of parameter values and
#' returns the best grid point. The grid is set up in three steps:
#' \enumerate{
#'   \item \emph{Which parameters are searched.} A coefficient is searched if it is estimated (not
#'     fixed), has at least 2 grid points in \code{gsn}, and has a range: both bounds given in
#'     \code{gsl} and \code{gsu}, or a default range. Default ranges exist only for b2 (the time range
#'     extended by a quarter at both ends, positive with the log link) and b3 (1/4 to 4 times its "lm"
#'     starting value, log-spaced; on the scale of its link), and only when the parameter has a single
#'     coefficient in \code{fform}; a bound given in \code{gsl} or \code{gsu} alone replaces that
#'     end of the default range. The asymptote b1, the other parameters and the coefficients of
#'     covariates are therefore only searched with both bounds. The variances of the random effects
#'     (component \code{VarCorr}) and the residual standard deviation or dispersion (\code{sigma}) have
#'     no default ranges and are only searched with both bounds.
#'   \item \emph{The values of each searched parameter.} \code{gsn} points from the lower to the
#'     upper bound: evenly spaced for the coefficients (log-spaced for the default range of b3 with
#'     the identity link), evenly spaced on the log scale of the standard deviation for the variances,
#'     and on the log scale for sigma, so that the bounds of these must be positive.
#'   \item \emph{The grid.} All combinations of these values, so that the number of evaluations is
#'     the product of the numbers of points of the searched parameters, e.g. 10 x 10 = 100 for the
#'     default grid of b2 and b3. The parameters that are not searched stay at their "lm" starting
#'     values (or the values given in \code{start}).
#' }
#' The grid is evaluated without random effects, unless it includes variances of the random effects
#' or sigma of a model with random effects (\code{rform}): then each point is evaluated on the
#' likelihood of that model, with the random effects integrated out by the Laplace approximation,
#' which is much slower, as each point needs an inner optimisation. The correlations of the random
#' effects and the parameters of \code{correlation} and \code{variance} of \code{\link{gcTMB}} are
#' not searched.
#'
#' The arguments \code{gsl}, \code{gsu} and \code{gsn} take the forms of \code{start}: a numeric
#' vector for the coefficients, with one entry for each coefficient, or named by parameter (e.g.
#' \code{c(b2=20)} for all coefficients of b2), or named by coefficient as the output of
#' \code{gcTMBstart}, so that \code{gsl=0.7*s} and \code{gsu=1.3*s} give a grid around the starting
#' values \code{s}; or a list with the components \code{fixef} (the coefficients, as such a vector),
#' \code{VarCorr} (the variances of the random effects: for each term, named as by
#' \code{\link{VarCorr}}, a covariance matrix with NA off the diagonal, or a vector of the variances; a
#' single matrix or vector for one term) and \code{sigma}. NA, or a component left out, means no bound
#' (the default range of b2 and b3). \code{gsn} is a single number of points for all the searched
#' parameters, a vector for the coefficients (the others get 10), or such a list, whose \code{VarCorr}
#' may also be a single number for all the variances; NA, or NULL (default), gives 10 points. A
#' parameter with 1 point is not searched.
#'
#' @param form Formula, with the names of the response and the explanatory variable x (usually time), e.g. \code{weight ~ day}, see \code{\link{gcTMB}}.
#' @param fform Formula, list of formulas, or NULL. Fixed effects for the model parameters: a formula of the form b1 + b2 ~ Treatment, or a list of such formulas, e.g. list(b1 ~ Treatment, b2 ~ Treatment + Site). Parameters not listed have a single intercept (~ 1); NULL (default) gives every parameter a single intercept. A list of five right-hand side formulas, one for each of b1-b5 (X1 = ~ 1, ..., X5 = ~ 1), is also accepted.
#' @param rform Formula, list of formulas, or NULL. Random effects, as in \code{\link{gcTMB}}; only used by method "grid" when the grid includes the variances of the random effects or sigma, see Details. NULL (default) for none.
#' @param data Data frame. Observations with missing values in the variables of the model or in the weights are left out.
#' @param start Numeric vector, list or NULL. Starting values for each model coefficient, as in \code{\link{gcTMB}}. Only NA entries are replaced; NULL (default) computes all of them. Of a start list, the coefficients (\code{fixef}) are used, and \code{VarCorr} and \code{sigma} only by a grid over the variances of the random effects or sigma, for the entries that are not searched.
#' @param fix Logical vector or NULL. A vector with the same length as start. If TRUE, a model coefficient is fixed to the starting value. NULL (default) fixes only the parameters that are fixed by default. The threshold b4 and the asymmetry b5 are fixed by default, at 0 and 1 unless given in start (the intercept b4 of chapmanrichards and korf at 1.3; the rates b4 and b5 of preecebaines are estimated); fix=c(b4=FALSE) or fix=c(b5=FALSE) estimates them. Without truncation, b4 is not used and always fixed, at 0 unless given in start.
#' @param weights Numeric vector or NULL. Weights, one for each row of data; NULL (default) for a weight of 1 for every row.
#' @param family Character string. The distribution of the response, see \code{\link{gcTMB}}.
#' @param model Character string. The growth model: "logistic", "gompertz", "hill", "weibull", "beta", "beta_capped", "normal", "gamma", "chapmanrichards", "korf", "preecebaines" or "linear", see \code{\link{gcTMB}}.
#' @param truncated Logical. If TRUE (default), the curve is truncated at a threshold b4, by default fixed at 0, see \code{\link{gcTMB}}.
#' @param link Named character vector or NULL. Links of the parameters b1-b5; NULL (default) for the default links, see \code{\link{gcTMB}}.
#' @param b1type Character string. The meaning of b1, "asymptote" (default) or "rate" for the maximum growth rate, see \code{\link{gcTMB}}.
#' @param method Character string. One of "lm" or "grid".
#' @param gsl Numeric vector, list or NULL. Lower bounds of the grid search, in the form of start: the coefficients (on the scale of their links, e.g. the rate 1/b3 for b3 with the inverse link), or a list with \code{fixef}, \code{VarCorr} (variances of the random effects) and \code{sigma}, see Details. NA, or NULL (default) for all parameters, for no bound: the default ranges of b2 and b3, and no search of the other parameters.
#' @param gsu Numeric vector, list or NULL. Upper bounds of the grid search, in the same form as gsl.
#' @param gsn Integer or NULL: a single number of grid points for all the searched parameters, a vector for the coefficients in the form of start, or a list with \code{fixef}, \code{VarCorr} and \code{sigma}, see Details. NA, or NULL (default), for 10 points. A parameter with 1 point stays at its "lm" starting value.
#'
#' @return A named numeric vector of starting values, one for each model coefficient. With method "grid" and variances of the random effects or sigma in the grid, a start list for \code{\link{gcTMB}}: the coefficients (\code{fixef}), the variances of the random effects (\code{VarCorr}: the best ones of the grid, those of a start list, and NA for the entries that gcTMB starts from the data) and \code{sigma}.
#' @examples
#' gcTMBstart(Height ~ DAS, data=FabaHeights25, model="gompertz")
#' # with a given asymptote, from which b2 and b3 are linearised
#' gcTMBstart(Height ~ DAS, data=FabaHeights25, start=c(b1=120))
#' # best point of a grid of b2 and b3 values: 10 x 10 points over the default ranges
#' gcTMBstart(Height ~ DAS, data=FabaHeights25, method="grid", gsn=c(1, 10, 10, 1, 1))
#' # a grid of 5 x 5 points within 20\% of the "lm" starting values of b2 and b3
#' s <- gcTMBstart(Height ~ DAS, data=FabaHeights25)
#' gcTMBstart(Height ~ DAS, data=FabaHeights25, method="grid", gsl=0.8*s, gsu=1.2*s, gsn=c(b2=5, b3=5))
#' # with a random asymptote of the plants: 5 variances of the asymptote from 1 to 100 and 5 values
#' # of sigma from 0.5 to 10, with b2 and b3 at their "lm" starting values (1 point for the
#' # coefficients), 25 points on the Laplace likelihood; the result is a start list
#' st <- gcTMBstart(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25, method="grid",
#'                  gsl=list(VarCorr=1, sigma=0.5), gsu=list(VarCorr=100, sigma=10),
#'                  gsn=list(fixef=1, VarCorr=5, sigma=5))
#' st
#' fit <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25, start=st)
#' @export
#'
gcTMBstart <- function(form, fform=NULL, rform=NULL, data, start=NULL, fix=NULL, weights=NULL, family="gaussian", model="logistic", truncated=TRUE, link=NULL, b1type=c("asymptote", "rate"), method="lm", gsl=NULL, gsu=NULL, gsn=NULL){
  b1type <- match.arg(b1type)
  method <- match.arg(method, c("lm", "grid"))
  if (method == "lm" && !(is.null(gsl) && is.null(gsu) && is.null(gsn))) warning("gsl, gsu and gsn are only used by method=\"grid\".", call.=FALSE)
  dd <- gcTMBdata(form, fform=fform, rform=rform, data=data, weights=weights, family=family, model=model, truncated=truncated, link=link, b1type=b1type)
  startvar <- splitstart(start, dd, rform)
  start <- defaultstart(parvector(startvar$fixef, dd$npi, NA, "start"), dd)
  fixbyname <- is.null(fix) || !is.null(names(fix))
  fix <- defaultfix(fix, dd$npi, dd$mod)
  fix[dd$npi %in% unusedpars(dd$mod, dd$trunc)] <- TRUE
  start <- fixedcovariates(dd, start, fix, fixbyname)
  checkb1rate(dd, start, fix)
  sv <- gcTMBstartvals(dd, start, fix, method=method, gsl=gsl, gsu=gsu, gsn=gsn, rform=rform, startvar=startvar)
  fe <- setNames(sv$fixef, coefnames(dd$Xs))
  if (!sv$searched) return(fe)
  # a grid with variances of the random effects or sigma: a start list for gcTMB
  out <- list(fixef=fe)
  if (!is.null(sv$startvar$VarCorr)) out$VarCorr <- sv$startvar$VarCorr
  if (!is.null(sv$startvar$sigma)) out$sigma <- sv$startvar$sigma
  out
}


# model data shared by gcTMB and gcTMBstart
gcTMBdata <- function(form, fform=NULL, rform=NULL, data, weights=NULL, family="gaussian", model="logistic", truncated=TRUE, link=NULL, b1type="asymptote", correlation=NULL, variance=NULL){
  if (!is.logical(truncated) || length(truncated) != 1 || is.na(truncated)) stop("truncated must be TRUE or FALSE.")
  fform <- fforms(fform)
  if (is.null(weights)) weights <- rep(1, nrow(data))
  if (length(weights) != nrow(data)) stop("weights must have one entry for each row of data.")

  # observations with missing values in the variables of the model or in the weights are left out
  rfl <- if (inherits(rform, "formula")) list(rform) else rform
  vars <- c(all.vars(form), unlist(lapply(fform, all.vars)), unlist(lapply(rfl, function(f) all.vars(f[[3]]))), corvars(correlation), varvars(variance))
  keep <- complete.cases(data[, intersect(vars, names(data)), drop=FALSE]) & !is.na(weights)
  data <- data[keep, , drop=FALSE]
  weights <- weights[keep]

  # response and time
  mf <- model.frame(form, data=data)
  if (ncol(mf) != 2 || !is.numeric(mf[, 2])) stop("form must have the response on the left and a single numeric time variable on the right, e.g. weight ~ day.")
  # fixed effects; terms, factor levels and contrasts are kept for the design matrices of new data
  fterms <- lapply(fform, function(f){
    fmf <- model.frame(f, data=data)
    tt <- terms(fmf)
    list(terms=tt, xlev=.getXlevels(tt, fmf), contrasts=attr(model.matrix(tt, fmf), "contrasts"))
  })
  Xs <- lapply(fterms, function(ft) designmatrix(ft, data))
  npars <- sapply(Xs, ncol)

  # model
  mod <- modelindex(model)
  fam <- which(family == c("gaussian", "poisson", "binomial", "beta", "nbinom2", "nbinom1", "betabinomial", "lognormal"))
  if (length(mod) != 1) stop("Unknown model: ", model, "; one of ", paste(modelnames, collapse=", "), ".")
  if (length(fam) != 1) stop("Unknown family: ", family, "; one of gaussian, lognormal, poisson, binomial, betabinomial, beta, nbinom2, nbinom1.")
  m <- gcmodel(mod)
  link <- parlinks(link, m, model)
  lnk <- linkindex(link)

  # response
  y <- mr <- model.response(mf, "any")
  if (family %in% c("binomial", "betabinomial") & ncol(as.matrix(mr)) == 2){
    bn <- mr[,1] + mr[,2]
    y <- mr[,1]
  } else if (family == "betabinomial"){
    stop("the precision of the beta-binomial family is not identifiable for binary responses; give the response as cbind(successes, failures).")
  } else if (family == "binomial"){
    # binary response: one trial per observation
    bn <- rep(1, length(y))
  } else {
    bn <- rep(0, length(y))
  }
  if (family == "lognormal" && any(!is.na(y) & y <= 0)) stop("the lognormal family needs a positive response.")
  if (family == "beta" && any(!is.na(y) & (y <= 0 | y >= 1))) stop("the beta family needs a response strictly between 0 and 1.")

  # random effects
  re <- reterms(rform, data)
  rpars <- unlist(lapply(re$terms, function(tm) tm$pars))
  # the linear model and the models with the intercept b4 (chapmanrichards, korf) are not
  # truncated; beta always is, as it is zero up to its start b4, which only gives b4 its role
  truncated <- if (islinear(mod) || hasintercept(mod) || isFALSE(m$trunc)) FALSE else if (isstart(mod)) TRUE else truncated
  unused <- intersect(unusedpars(mod, truncated), rpars)
  if (length(unused) > 0) stop("The ", if (truncated) "truncated ", model, " model does not use ", paste("b", unused, sep="", collapse=", "), "; remove it from rform.")

  # autocorrelation of the residuals within groups: gaussian and lognormal
  ct <- cortypeindex(correlation)
  if (ct > 0 && !(family %in% c("gaussian", "lognormal"))) stop("correlation is only available for the gaussian and lognormal families.")
  cor <- corsetup(correlation, data, weights, re$terms, function(t, data) termgroups(re$terms[[t]], data))
  # variance function of the residuals: gaussian and lognormal
  if (vartypeindex(variance) > 0 && !(family %in% c("gaussian", "lognormal"))) stop("variance functions are only available for the gaussian and lognormal families.")
  vs <- varsetup(variance, data, y=y, x=mf[,2])

  list(y=y, x=mf[,2], w=weights, bn=bn, fam=fam, mod=mod, trunc=truncated, lnk=lnk, re=re,
       Xs=Xs, fform=fform, fterms=fterms, npars=npars, npi=rep(1:5, npars),
       family=family, model=model, link=link, data=data, b1rate=identical(b1type, "rate"),
       correlation=correlation, cor=cor, variance=variance, var=vs)
}

# b1 as the maximum growth rate: the gompertz, weibull, normal and gamma curves only with the
# symmetric curves, b5 fixed at 1 (their maximum growth rate has no closed form otherwise)
checkb1rate <- function(dd, start, fix){
  if (isTRUE(dd$b1rate) && dd$model == "preecebaines") stop("b1type=\"rate\" is not available for the preecebaines model, whose maximum growth rate is not proportional to b1.")
  if (!isTRUE(dd$b1rate) || !(dd$model %in% c("gompertz", "weibull", "normal", "gamma"))) return(invisible())
  i5 <- which(dd$npi == 5)
  rpars <- unlist(lapply(dd$re$terms, function(tm) tm$pars))
  s5 <- start[i5]
  sym <- length(i5) == 1 && all(fix[i5]) && (is.na(s5) || abs(linkfun(dd$lnk[5], s5, inverse=TRUE) - 1) < 1e-10) && !(5 %in% rpars)
  if (!sym) stop("b5 must be fixed at 1 for the ", dd$model, " model with b1type=\"rate\": its maximum growth rate has no closed form for an asymmetric curve.")
  invisible()
}

# design matrix of a parameter for data, with the terms, factor levels and contrasts of the fit
designmatrix <- function(ft, data){
  # xlev drops contrasts set on a factor of data, with a warning; contrasts.arg restores them
  mf <- withCallingHandlers(model.frame(ft$terms, data=data, xlev=ft$xlev, na.action=na.pass),
                            warning=function(w) if (grepl("^contrasts dropped", conditionMessage(w))) invokeRestart("muffleWarning"))
  model.matrix(ft$terms, mf, contrasts.arg=ft$contrasts)
}


# starting values for all fixed-effect parameters; only NA entries of start are replaced. Returns the
# coefficients (fixef), the start list components VarCorr and sigma (startvar), with those of the grid
# search if it included them (searched)
gcTMBstartvals <- function(dd, start, fix, method="lm", gsl=NULL, gsu=NULL, gsn=NULL, rform=NULL, startvar=NULL, prog=NULL){
  method <- match.arg(method, c("lm", "grid"))
  sv <- lmstart(dd, start, fix)
  sv <- cellstart(dd, start, fix, sv)
  if (method == "grid") return(gridstart(dd, sv, fix, gsl, gsu, gsn, rform=rform, startvar=startvar, prog=prog))
  list(fixef=sv, startvar=startvar, searched=FALSE)
}


# starting values from the linearised growth curve, Finv(y / b1) = z(t), linear in t or log(t),
# profiled over the asymptote b1
lmstart <- function(dd, start, fix){
  npi <- dd$npi
  m <- gcmodel(dd$mod)
  # parameters with a given starting value, and their values on the original scale
  kn <- sapply(1:3, function(i) fix[npi == i][1] | !is.na(start[npi == i][1]))
  kv <- sapply(1:3, function(i) if (kn[i]) linkfun(dd$lnk[i], start[npi == i][1], inverse=TRUE) else NA)
  # b1 as the maximum growth rate: the asymptote of the curves below is not given; the rate follows
  # from the asymptote and the shape at the end
  if (isTRUE(dd$b1rate)) kn[1] <- FALSE
  # asymmetry b5: its starting value, otherwise the symmetric curve
  a <- if (!is.na(start[npi == 5][1])) linkfun(dd$lnk[5], start[npi == 5][1], inverse=TRUE) else 1
  # intercept b4 of chapmanrichards and korf, when it is given: the curve is fitted above it
  icpt <- if (!is.na(start[npi == 4][1])) intercept(dd$mod, linkfun(dd$lnk[4], start[npi == 4][1], inverse=TRUE)) else 0

  # response on the mean scale, aggregated by time; geometric means for the medians of lognormal responses
  if (dd$family %in% c("binomial", "betabinomial") & any(dd$bn > 0)){
    yd <- tapply(dd$w * dd$y, dd$x, sum) / tapply(dd$w * dd$bn, dd$x, sum)
  } else if (identical(dd$family, "lognormal")){
    yd <- exp(tapply(dd$w * log(dd$y), dd$x, sum) / tapply(dd$w, dd$x, sum))
  } else {
    yd <- tapply(dd$w * dd$y, dd$x, sum) / tapply(dd$w, dd$x, sum)
  }
  td <- sort(unique(dd$x))
  yd <- as.vector(yd) - icpt
  # the total weight (number of observations) behind each mean response
  nd <- as.vector(tapply(dd$w, dd$x, sum))
  ok <- is.finite(yd)
  td <- td[ok]
  yd <- yd[ok]
  nd <- nd[ok]
  if (length(td) == 0) stop("no finite responses for the starting values.")
  trange <- if (length(td) > 1) diff(range(td)) else 1

  # b2 and b3 from the linearised curve for a given asymptote b1, Finv(y / b1) = a + c h(t) with the
  # time h(t) = t or log(t) of the model; fallbacks for too few points
  b3range <- if (is.na(m$b3)) NULL else switch(m$b3, shape=c(1.001, 50), slope=c(0.05, 50), NULL)
  linfit <- function(b1){
    q <- yd / b1
    use <- is.finite(q) & q > 0.01 & q < 0.99 & (!m$logtime | td > 0)
    t <- td[use]
    if (isTRUE(m$shapeF)) return(shapefit(q[use], t, b1))
    h <- m$h(t)
    z <- Ginv(m, q[use], a)
    b2 <- kv[2]
    b3 <- kv[3]
    if (!kn[2] && kn[3]){
      cs <- m$cslope(b3)
      if (length(t) > 0) b2 <- m$fromline(mean(z - cs * h), cs)[1]
    } else if (kn[2] && !kn[3] && length(t) > 0){
      if (!m$logtime){
        # z = (t - b2) / b3: slope 1/b3 through the origin
        if (any(t != b2)) b3 <- 1 / (sum((t - b2) * z) / sum((t - b2)^2))
      } else {
        b3 <- optimize(function(b) sum((z - m$z(t, b2, b))^2), b3range)$minimum
      }
    } else if (!kn[2] && !kn[3] && length(unique(t)) >= 2){
      cf <- coefficients(lm(z ~ h))
      cs <- cf[[2]]
      # the weibull shape is larger than 1
      if (identical(m$b3, "shape") && cs < 1.1) cs <- 1.1
      p <- suppressWarnings(m$fromline(mean(z - cs * h), cs))
      b2 <- p[1]
      b3 <- p[2]
    }
    # fallbacks: a scale of an eighth of the time range (a slope or shape of 2), and the time at
    # which the response is closest to half the asymptote
    if (!is.finite(b3) || b3 == 0){
      b3 <- switch(m$b3, shape=2, slope=2, trange / 8)
    }
    if (!is.finite(b2) || (m$logtime && b2 <= 0)){
      tp <- if (m$logtime) td > 0 else rep(TRUE, length(td))
      b2 <- if (any(tp)) td[tp][which.min(abs(yd[tp] / b1 - 0.5))] else 1
    }
    c(b2, b3)
  }
  # models whose F depends on the shape b3 (gamma): for each shape of a grid, b2 from the linearised
  # curve z = t (b3 - 1) / b2 through the origin; the shape with the smallest residual sum of squares of
  # the fractions q of the asymptote
  shapefit <- function(q, t, b1){
    if (length(t) == 0) return(c(if (kn[2]) kv[2] else td[which.min(abs(yd / b1 - 0.5))], if (kn[3]) kv[3] else 2))
    shapes <- if (kn[3]) kv[3] else exp(seq(log(1.2), log(40), length.out=30))
    fits <- lapply(shapes, function(sh){
      z <- Ginv(m, q, a, sh)
      b2 <- if (kn[2]) kv[2] else (sh - 1) / (sum(t * z) / sum(t^2))
      list(b=c(b2, sh), rss=sum((q - exp(logG(m, m$z(t, b2, sh), a, sh)))^2))
    })
    rss <- vapply(fits, function(f) f$rss, numeric(1))
    fits[[if (all(!is.finite(rss))) 1 else which.min(rss)]]$b
  }

  # chapmanrichards, beta and korf: b4 is its starting value (0 by default); for beta, estimated
  # without one, 0 or just before the first time. b1-b3 by least squares of the mean responses (above
  # the intercept b4 of chapmanrichards and korf), from a curve with its inflection point at the time
  # closest to the fraction of the largest response there (1/2 for beta; see forestfit for
  # chapmanrichards and korf). The curves grow from b0: the start b4 of beta, and t = 0 for the
  # others.
  b4s <- NA
  b0 <- 0
  if (isTRUE(m$start)){
    b4s <- if (!is.na(start[npi == 4][1])) linkfun(dd$lnk[4], start[npi == 4][1], inverse=TRUE) else
      if (hasintercept(dd$mod) || fix[npi == 4][1] || min(td) > 0) 0 else min(td) - trange / 10
    if (!hasintercept(dd$mod)) b0 <- b4s
  }
  startfit <- function(b4){
    ymax <- yd[which.max(abs(yd))]
    if (ymax == 0) ymax <- 1
    after <- td > b4
    th <- if (any(after)) td[after][which.min(abs(yd[after] - ymax / 2))] else b4 + trange / 2
    b1 <- if (kn[1]) kv[1] else linkrange(1.1 * ymax, dd$family)
    b2 <- if (kn[2]) kv[2] else if (is.na(m$b2)) 0 else max(th, b4 + trange / 10)
    b3 <- if (kn[3]) kv[3] else b2 + max(max(td) - b2, trange / 10)
    # free parameters: b1, b2 - b4 and b3 on the log scale (b3 - b2, the time from the maximum growth
    # rate to the end of growth, for beta)
    isbeta <- dd$model %in% c("beta", "beta_capped")
    free <- c(!kn[1], !kn[2] && !is.na(m$b2), !kn[3])
    p0 <- c(b1, log(max(b2 - b4, 1e-8 * trange)), if (isbeta) log(max(b3 - b2, 1e-8 * trange)) else log(b3))
    pars <- function(p){
      q <- p0
      q[free] <- p
      p2 <- if (is.na(m$b2)) 0 else if (kn[2]) b2 else b4 + exp(q[2])
      c(q[1], p2, if (isbeta && !kn[3]) p2 + exp(q[3]) else if (kn[3]) b3 else exp(q[3]))
    }
    rss <- function(p){
      b <- pars(p)
      r <- sum((yd - b[1] * m$G(td, b[2], b[3], b4))^2)
      if (is.finite(r)) r else 1e300
    }
    if (any(free)){
      o <- if (sum(free) == 1) optimize(rss, p0[free] + c(-5, 5)) else optim(p0[free], rss, control=list(maxit=2000))
      p <- if (sum(free) == 1) o$minimum else o$par
      if (rss(p) < rss(p0[free])) p0[free] <- p
    }
    pars(p0[free])
  }

  # chapmanrichards and korf: b1-b3 by least squares of the mean responses above the intercept b4,
  # from the asymptote just above the largest mean response, the shape 3 (chapmanrichards) or 2
  # (korf), and b2 that puts the inflection point at the diameter (time) where the mean response is
  # closest to the fraction of the asymptote reached there; b2 on the log scale, and b3 on the log
  # scale of b3 (chapmanrichards) or of b3 - 1 (korf, whose shape is larger than 1)
  forestfit <- function(){
    cr <- dd$model == "chapmanrichards"
    ymax <- max(yd)
    if (ymax <= 0) ymax <- 1
    b1 <- if (kn[1]) kv[1] else linkrange(1.1 * ymax, dd$family)
    b3 <- if (kn[3]) kv[3] else if (cr) 3 else 2
    fm <- if (cr) (1 - 1 / max(b3, 1.5))^max(b3, 1.5) else exp(-b3 / (b3 - 1))
    pos <- td > 0
    th <- if (any(pos)) td[pos][which.min(abs(yd[pos] - fm * b1))] else trange / 2
    th <- max(th, trange / 10)
    b2 <- if (kn[2]) kv[2] else if (cr) log(max(b3, 1.5)) / th else m$b2fromtmax(th, b3)
    b3off <- if (cr) 0 else 1
    free <- !kn
    p0 <- c(b1, log(b2), log(b3 - b3off))
    pars <- function(p){
      q <- p0
      q[free] <- p
      c(q[1], exp(q[2]), b3off + exp(q[3]))
    }
    rss <- function(p){
      b <- pars(p)
      r <- sum((yd - b[1] * m$G(td, b[2], b[3], 0))^2)
      if (is.finite(r)) r else 1e300
    }
    # b1 at most twice the largest mean response: pooled over groups, the least squares may have no
    # finite asymptote (the curve keeps rising over the observed range), and b1 would then drift to
    # values the fit with random effects cannot recover from
    up <- c(linkrange(2 * ymax, dd$family), Inf, Inf)
    if (any(free)){
      o <- if (sum(free) == 1) optimize(rss, c(p0[free] - 5, min(p0[free] + 5, up[free]))) else
        nlminb(p0[free], rss, upper=up[free], control=list(iter.max=2000, eval.max=4000))
      p <- if (sum(free) == 1) o$minimum else o$par
      if (rss(p) < rss(p0[free])) p0[free] <- p
    }
    pars(p0[free])
  }

  if (islinear(dd$mod)){
    # the linear model: least squares, unless given
    cf <- if (length(td) > 1) coefficients(lm(yd ~ td)) else c(yd[1], 0)
    best <- c(if (kn[1]) kv[1] else cf[[2]], if (kn[2]) kv[2] else cf[[1]], 0)
  } else if (!is.null(m$mean)){
    # preecebaines: before and after the middle of puberty b2, log(b1 - f(t)) is close to a line in t with
    # slope -b4 and -b5, so with the adult height b1 just above the largest mean response, a two-segment
    # regression of log(b1 - mean response) on t, its break point on a grid inside the times, gives b2,
    # b3 (the mean response at b2) and the rates b4 and b5. Then least squares of the mean responses,
    # with b2 inside the times, b3 between the smallest mean response and b1, and 1 < b5/b4 < 50, so
    # that the curve cannot become a step at the last time. The means are weighted by the observations
    # behind them, and the smallest and largest means are those of times with at least a fifth of the
    # largest number, as the means of the last ages may rest on a few individuals. Given starting
    # values are kept. b4 and b5 are the rates.
    kn45 <- vapply(4:5, function(i) fix[npi == i][1] | !is.na(start[npi == i][1]), logical(1))
    kv45 <- vapply(4:5, function(i) if (kn45[i - 3]) linkfun(dd$lnk[i], start[npi == i][1], inverse=TRUE) else NA_real_, numeric(1))
    well <- nd >= 0.2 * max(nd)
    lo <- min(yd[well])
    hi <- max(yd[well])
    rng <- max(hi - lo, 1e-8)
    t0 <- min(td)
    p1 <- if (kn[1]) kv[1] else hi + 0.02 * rng
    # the two-segment regression, on the times not close to the adult height
    z <- suppressWarnings(log(p1 - yd))
    use <- well & is.finite(z) & (p1 - yd) > 0.03 * rng
    seg <- NULL
    if (sum(use) >= 4){
      grid <- if (kn[2]) kv[2] else seq(t0 + 0.1 * trange, t0 + 0.9 * trange, length.out=40)
      fits <- lapply(grid, function(th){
        u1 <- pmin(td[use] - th, 0)
        u2 <- pmax(td[use] - th, 0)
        f <- stats::lm.wfit(cbind(1, u1, u2), z[use], nd[use])
        list(th=th, rss=sum(nd[use] * f$residuals^2), s0=-f$coefficients[[2]], s1=-f$coefficients[[3]])
      })
      rs <- vapply(fits, function(f) if (is.finite(f$rss)) f$rss else Inf, numeric(1))
      if (any(is.finite(rs))) seg <- fits[[which.min(rs)]]
    }
    if (is.null(seg)){
      # too few times: the middle of puberty where the mean response reaches 90% of the way up
      i2 <- which.min(abs(yd - (lo + 0.9 * rng)))
      seg <- list(th=td[i2], s0=NA, s1=NA)
    }
    p2 <- if (kn[2]) kv[2] else seg$th
    p3 <- if (kn[3]) kv[3] else stats::approx(td, yd, p2, rule=2)$y
    p4 <- if (kn45[1]) kv45[1] else if (is.finite(seg$s0) && seg$s0 > 0) seg$s0 else 2 / trange
    p5 <- if (kn45[2]) kv45[2] else if (is.finite(seg$s1) && seg$s1 > 1.5 * p4) min(seg$s1, 49 * p4) else 10 * p4
    # the bounded least squares: b1 = lo + exp(q1), b2 in [5%, 95%] of the times, b3 = lo + (b1 - lo)
    # plogis(q3), b4 = exp(q4), b5 = b4 (1 + 49 plogis(q5))
    bl <- t0 + 0.05 * trange
    bu <- t0 + 0.95 * trange
    cl <- function(p) min(max(p, 0.001), 0.999)
    pars <- function(q){
      b1 <- if (kn[1]) p1 else lo + exp(q[1])
      b4 <- if (kn45[1]) p4 else exp(q[4])
      c(b1, if (kn[2]) p2 else bl + (bu - bl) * stats::plogis(q[2]), if (kn[3]) p3 else lo + (b1 - lo) * stats::plogis(q[3]),
        b4, if (kn45[2]) p5 else b4 * (1 + 49 * stats::plogis(q[5])))
    }
    q0 <- c(log(max(p1 - lo, 1e-8)), stats::qlogis(cl((p2 - bl) / (bu - bl))), stats::qlogis(cl((p3 - lo) / max(p1 - lo, 1e-8))),
            log(p4), stats::qlogis(cl((p5 / p4 - 1) / 49)))
    free <- c(!kn[1:3], !kn45)
    rss <- function(p){
      q <- q0
      q[free] <- p
      b <- pars(q)
      r <- sum(nd * (yd - m$mean(td, b[1], b[2], b[3], b[4], b[5]))^2)
      if (is.finite(r)) r else 1e300
    }
    if (any(free)){
      o <- if (sum(free) == 1) optimize(rss, q0[free] + c(-5, 5)) else optim(q0[free], rss, control=list(maxit=5000))
      p <- if (sum(free) == 1) o$minimum else o$par
      if (rss(p) < rss(q0[free])) q0[free] <- p
    }
    # the starting values found (pars keeps the given ones)
    bp <- pars(q0)
    best <- bp[1:3]
    b4s <- bp[4]
    a <- bp[5]
  } else if (hasintercept(dd$mod)){
    best <- forestfit()
  } else if (isTRUE(m$start)){
    best <- startfit(b0)
  } else {
    # candidate asymptotes, from just above the response furthest from zero to four times it
    ymax <- yd[which.max(abs(yd))]
    if (ymax == 0) ymax <- 1
    b1grid <- if (kn[1]) kv[1] else ymax * exp(seq(log(1.01), log(4), length.out=40))
    b1grid <- vapply(b1grid, function(b) linkrange(b, dd$family), numeric(1))
    cand <- lapply(unique(b1grid), function(b1){
      p <- linfit(b1)
      Fz <- suppressWarnings(gcmeanR(dd$mod, td, 1, p[1], p[2], 0, a))
      # the asymptote by least squares for this curve, unless given
      if (!kn[1] && all(is.finite(Fz)) && sum(Fz^2) > 0) b1 <- linkrange(sum(yd * Fz) / sum(Fz^2), dd$family)
      list(b=c(b1, p), rss=sum((yd - b1 * Fz)^2))
    })
    rss <- vapply(cand, function(cd) cd$rss, numeric(1))
    best <- cand[[if (all(!is.finite(rss))) 1 else which.min(rss)]]$b
  }

  # threshold of a truncated curve, when it is estimated without a starting value (by default, it is
  # fixed at 0): where the curve without truncation reaches 1% of its asymptote; for the families with
  # a positive response before the threshold impossible, also before the first time with a positive
  # count (count families) or before all times (lognormal, beta)
  b4 <- 0
  if (isTRUE(m$start)){
    b4 <- b4s
  } else if (isTRUE(dd$trunc) && any(!fix[npi == 4] & is.na(start[npi == 4]))){
    b4 <- suppressWarnings(gctimeR(dd$mod, 0.01, best[2], best[3], b5=a))
    if (dd$family %in% c("lognormal", "beta")){
      b4 <- min(b4, min(td) - trange / 100)
    } else if (dd$family != "gaussian"){
      pos <- td[yd > 0]
      if (length(pos) > 0) b4 <- min(b4, min(pos) - trange / 100)
    }
    if (!is.finite(b4)) b4 <- min(td) - trange / 100
    # models on the log time axis: a threshold up to zero does not truncate the curve, and has no
    # gradient
    if (m$logtime && b4 <= 0) b4 <- min(c(td[td > 0], best[2])) / 2
  }
  orig <- c(best, b4)
  if (isTRUE(dd$b1rate) && !islinear(dd$mod)) orig[1] <- orig[1] * rate1(dd$mod, best[2], best[3], b4, a, isTRUE(dd$trunc))
  pooled <- c(vapply(1:4, function(i) suppressWarnings(linkfun(dd$lnk[i], orig[i])), numeric(1)), linkfun(dd$lnk[5], a))
  # starting values outside the range of their links, e.g. a negative time with the log link
  bad <- setdiff(which(!is.finite(pooled[1:4])), unusedpars(dd$mod, isTRUE(dd$trunc)))
  bad <- bad[vapply(bad, function(i) any(is.na(start[npi == i]) & !fix[npi == i]), logical(1))]
  if (length(bad) > 0) stop("the starting value of ", paste("b", bad, " (", signif(orig[bad], 4), ")", sep="", collapse=", "),
                            " is outside the range of its ", paste(linknames[dd$lnk[bad]], collapse=", "),
                            " link; give a starting value on the scale of the link in start, or use another link.")
  projectstart(dd, start, fix, pooled)
}

# starting values per cell of the covariates of fform. For each parameter with coefficients besides the
# intercept that have no starting value (NA in start) and are not fixed, the starting values of the
# curve are computed within each cell, each combination of the rows of the design matrices of these
# parameters, with the parameters free within the cell (unless fixed). The coefficients of a parameter
# without a starting value are then the least squares fit of the cell values (on the scale of the
# link) on the design, weighted by the number of observations of the cells, with the given and fixed
# coefficients as an offset; e.g. the contrasts of a factor are the differences of the starting values
# of its levels, instead of 0. Given starting values are kept, so start with 0 for the contrasts gives
# the pooled starting values. Cells with fewer than 5 distinct times are left out; with more than 50
# cells, or a fit that is not of full rank, a parameter keeps the pooled starting values sv.
cellstart <- function(dd, start, fix, sv){
  npi <- dd$npi
  # parameters with a coefficient of a covariate (not the intercept) without a starting value
  todo <- function(k){
    cols <- which(npi == k)
    covcol <- colnames(dd$Xs[[k]]) != "(Intercept)"
    length(cols) > 1 && any(is.na(start[cols]) & !fix[cols] & covcol)
  }
  cov <- which(vapply(1:5, todo, logical(1)))
  if (length(cov) == 0) return(sv)
  key <- apply(do.call(cbind, dd$Xs[cov]), 1, paste, collapse="\r")
  cells <- unique(key)
  if (length(cells) < 2 || length(cells) > 50) return(sv)
  # within a cell the parameters with covariates are free, unless fixed
  cstart <- start
  for (k in cov){
    cols <- which(npi == k)
    cstart[cols] <- ifelse(fix[cols], start[cols], NA)
  }
  first <- vapply(cells, function(cc) which(key == cc)[1], integer(1))
  vals <- matrix(NA_real_, length(cells), 5)
  nobs <- vapply(cells, function(cc) sum(key == cc), integer(1))
  for (ci in seq_along(cells)){
    i <- which(key == cells[ci])
    if (length(unique(dd$x[i])) < 5) next
    sub <- dd
    sub$y <- dd$y[i]
    sub$x <- dd$x[i]
    sub$w <- dd$w[i]
    sub$bn <- dd$bn[i]
    sub$Xs <- lapply(dd$Xs, function(X) X[i, , drop=FALSE])
    s <- tryCatch(suppressWarnings(lmstart(sub, cstart, fix)), error=function(e) NULL)
    if (is.null(s) || any(!is.finite(s))) next
    # the linear predictor of each parameter in the cell
    vals[ci, ] <- vapply(1:5, function(k) sum(dd$Xs[[k]][i[1], ] * s[npi == k]), numeric(1))
  }
  for (k in cov){
    cols <- which(npi == k)
    free <- is.na(start[cols]) & !fix[cols]
    ok <- is.finite(vals[, k])
    if (sum(ok) < sum(free)) next
    Xc <- dd$Xs[[k]][first[ok], , drop=FALSE]
    off <- if (any(!free)) as.vector(Xc[, !free, drop=FALSE] %*% sv[cols[!free]]) else 0
    f <- stats::lm.wfit(Xc[, free, drop=FALSE], vals[ok, k] - off, nobs[ok])
    if (f$rank < sum(free) || any(!is.finite(f$coefficients))) next
    sv[cols[free]] <- unname(f$coefficients)
  }
  sv
}

# starting values from pooled values of b1-b5: projected onto each design matrix, for the NA
# entries of start that are not fixed, and for the threshold b4 and the asymmetry b5 also when fixed
# (at 0 and 1 by default)
projectstart <- function(dd, start, fix, pooled){
  npi <- dd$npi
  for (i in 1:5){
    id <- which(npi == i)
    X <- dd$Xs[[i]]
    cf <- qr.coef(qr(X), rep(pooled[i], nrow(X)))
    cf[is.na(cf) | abs(cf) < 1e-8 * max(abs(pooled[i]), 1)] <- 0
    fill <- is.na(start[id]) & (!fix[id] | i >= 4)
    # b4 = 0 fixed by default has no value on the log scale
    if (any(fill) && !is.finite(pooled[i])){
      stop("the default b", i, " = ", linkfun(dd$lnk[i], pooled[i], inverse=TRUE), " is outside the range of its ", linknames[dd$lnk[i]],
           " link; give its value in start, e.g. start=c(b", i, "=0), or estimate it with fix=c(b", i, "=FALSE).")
    }
    start[id[fill]] <- cf[fill]
  }
  start[is.na(start)] <- 0
  as.vector(start)
}


# the grid arguments gsl, gsu and gsn in the form of start: a coefficient vector (by position, or named
# by parameter), or a list with fixef, VarCorr and sigma; VarCorr as a covariance matrix (only its
# diagonal, the variances, is used) or a vector of the variances for each random effect term, named by
# the terms; gsn also as a single number for all the searched parameters, and its VarCorr as a single
# number for all the variances. Returns the coefficients (one entry each), the variances (a vector for
# each term) and sigma, NA where not given.
gridarg <- function(g, dd, terms, arg, count=FALSE){
  np <- length(dd$npi)
  tn <- make.unique(vapply(terms, function(tm) tm$group, character(1)))
  tnp <- vapply(terms, function(tm) length(tm$pars), integer(1))
  out <- list(fixef=rep(NA_real_, np), VarCorr=setNames(lapply(tnp, function(k) rep(NA_real_, k)), tn), sigma=NA_real_)
  if (is.null(g)) return(out)
  # a single number of grid points for all the parameters
  if (count && !is.list(g) && length(g) == 1 && is.null(names(g))){
    out$fixef[] <- g
    out$VarCorr <- lapply(out$VarCorr, function(v) rep(g, length(v)))
    out$sigma <- g
    return(out)
  }
  if (!is.list(g)) g <- list(fixef=g)
  if (length(g) > 0 && (is.null(names(g)) || any(names(g) == "") || any(!(names(g) %in% c("fixef", "VarCorr", "sigma"))))){
    stop("a ", arg, " list can only have the components fixef, VarCorr and sigma, as the start list, e.g. ", arg, "=list(fixef=c(b2=20), sigma=1).")
  }
  if (!is.null(g$fixef)){
    # the names of the coefficients, e.g. of 0.8 * gcTMBstart(...): by position
    if (!is.null(names(g$fixef)) && identical(names(g$fixef), coefnames(dd$Xs))) g$fixef <- unname(g$fixef)
    out$fixef <- if (count && length(g$fixef) == 1 && is.null(names(g$fixef))) rep(g$fixef, np) else parvector(g$fixef, dd$npi, NA, paste("the fixef of", arg))
  }
  if (!is.null(g$sigma)){
    if (dd$family %in% c("poisson", "binomial")) stop("the ", dd$family, " family has no residual standard deviation or dispersion parameter for the sigma of ", arg, ".")
    if (length(g$sigma) != 1 || !is.numeric(g$sigma)) stop("the sigma of ", arg, " must be a single number.")
    out$sigma <- g$sigma
  }
  VC <- g$VarCorr
  if (!is.null(VC)){
    if (length(terms) == 0) stop("the VarCorr of ", arg, " needs random effects (rform).")
    vcmsg <- paste("the VarCorr of ", arg, " must be a list of covariance matrices (or vectors of variances) named by the random effect terms: ",
                   paste(tn, collapse=", "), if (count) ", or a single number" else "", ".", sep="")
    if (count && !is.list(VC) && length(VC) == 1 && is.null(names(VC))){
      out$VarCorr <- lapply(out$VarCorr, function(v) rep(VC, length(v)))
      VC <- list()
    } else if (!is.list(VC)){
      if (length(tn) != 1) stop(vcmsg)
      VC <- setNames(list(VC), tn)
    }
    if (length(VC) > 0 && (is.null(names(VC)) || any(!(names(VC) %in% tn)))) stop(vcmsg)
    for (t in names(VC)){
      S <- VC[[t]]
      k <- tnp[match(t, tn)]
      if (is.matrix(S)){
        if (!all(dim(S) == k)) stop("the covariance matrix of ", t, " in the VarCorr of ", arg, " must be ", k, " x ", k, ".")
        if (any(!is.na(S[row(S) != col(S)]))) stop("only the variances of the random effects can be searched: the VarCorr of ", arg, " must have NA off the diagonal.")
        S <- diag(S)
      }
      if (!(is.numeric(S) || all(is.na(S))) || length(S) != k) stop("the variances of ", t, " in the VarCorr of ", arg, " must be a ", k, " x ", k, " matrix or a vector of ", k, " variances.")
      out$VarCorr[[t]] <- as.numeric(S)
    }
  }
  out
}

# best point of a grid of parameter values: the coefficients, the variances of the random effects and
# sigma. The grid is evaluated without random effects, unless it includes variances of the random effects
# or sigma of a model with random effects (rform), when it is evaluated on the likelihood of that model
# (Laplace approximation). Returns the coefficients, and the start list components VarCorr and sigma
# (startvar) with the best variances and sigma of the grid; searched tells whether the grid included them.
gridstart <- function(dd, start, fix, gsl, gsu, gsn, rform=NULL, startvar=NULL, prog=NULL){
  np <- length(start)
  terms <- if (is.null(rform)) list() else dd$re$terms
  tn <- make.unique(vapply(terms, function(tm) tm$group, character(1)))
  gl <- gridarg(gsl, dd, terms, "gsl")
  gu <- gridarg(gsu, dd, terms, "gsu")
  gn <- gridarg(gsn, dd, terms, "gsn", count=TRUE)
  ncount <- function(n) ifelse(is.na(n), 10, n)

  # grid values of the coefficients: the bounds of gsl and gsu, otherwise default ranges
  dflt <- gridrange(dd, start)
  gvals <- lapply(1:np, function(i){
    n <- ncount(gn$fixef[i])
    lo <- gl$fixef[i]
    up <- gu$fixef[i]
    if (fix[i] | n < 2) return(NULL)
    if (!is.na(lo) & !is.na(up)) return(seq(lo, up, length.out=n))
    if (is.null(dflt[[i]])) return(NULL)
    r <- dflt[[i]]
    if (!is.na(lo)) r$lower <- lo
    if (!is.na(up)) r$upper <- up
    if (r$log) sign(r$lower) * exp(seq(log(abs(r$lower)), log(abs(r$upper)), length.out=n))
    else seq(r$lower, r$upper, length.out=n)
  })
  # positive bounds of a variance or sigma: log-spaced values, on the log scale of the standard
  # deviation (or of sigma); both bounds needed, as they have no default range
  logvals <- function(lo, up, n, name, half){
    if (is.na(lo) && is.na(up)) return(NULL)
    if (is.na(lo) || is.na(up)) stop("the grid of ", name, " needs both bounds, in gsl and gsu: it has no default range.")
    if (!(lo > 0 && up > 0)) stop("the bounds of ", name, " in gsl and gsu must be positive.")
    if (n < 2) return(NULL)
    seq(log(lo), log(up), length.out=n) * if (half) 0.5 else 1
  }
  vvals <- list()
  for (t in seq_along(terms)){
    for (j in seq_along(terms[[t]]$pars)){
      v <- logvals(gl$VarCorr[[t]][j], gu$VarCorr[[t]][j], ncount(gn$VarCorr[[t]][j]),
                   paste("the variance of b", terms[[t]]$pars[j], " | ", tn[t], sep=""), half=TRUE)
      if (!is.null(v)) vvals[[length(vvals) + 1]] <- list(term=t, j=j, vals=v)
    }
  }
  svals <- logvals(gl$sigma, gu$sigma, ncount(gn$sigma), "sigma", half=FALSE)
  gid <- which(!sapply(gvals, is.null))
  out <- list(fixef=start, startvar=startvar, searched=length(vvals) > 0 || !is.null(svals))
  if (length(gid) == 0 && !out$searched){
    if (!is.null(prog)) prog$note("starting values (grid search): no parameter to search")
    return(out)
  }

  # with random effects and their variances or sigma in the grid: the Laplace likelihood
  lap <- !is.null(rform) && out$searched
  obj <- gcTMBobj(dd, start, fix, rform=if (lap) rform, startvar=if (lap) startvar)
  pn <- names(obj$par)
  # positions of the grid parameters in obj$par (fixed coefficients are mapped out); theta has the
  # log standard deviations and then the correlation parameters of each term
  toff <- cumsum(c(0, vapply(terms, function(tm){ k <- length(tm$pars); k + k*(k - 1)/2 }, numeric(1))))
  ppos <- c(cumsum(!fix)[gid],
            vapply(vvals, function(v) which(pn == "theta")[toff[v$term] + v$j], integer(1)),
            if (!is.null(svals)) which(pn == "log_sigma"))
  grid <- expand.grid(c(gvals[gid], lapply(vvals, function(v) v$vals), if (!is.null(svals)) list(svals)))
  if (!is.null(prog)) prog$gridstart(nrow(grid), lap)
  objvals <- vapply(seq_len(nrow(grid)), function(k){
    par <- obj$par
    par[ppos] <- as.numeric(grid[k, ])
    f <- tryCatch(suppressWarnings(as.numeric(obj$fn(par))), error=function(e) NA_real_)
    if (!is.null(prog)) prog$gridpoint(k, f)
    f
  }, numeric(1))
  if (!any(is.finite(objvals))){
    warning("the likelihood is not finite at any point of the grid; the starting values are kept.", call.=FALSE)
    return(out)
  }
  best <- as.numeric(grid[which.min(objvals), ])
  if (!is.null(prog)) prog$griddone(min(objvals, na.rm=TRUE))
  start[gid] <- best[seq_along(gid)]
  out$fixef <- start
  if (!out$searched) return(out)

  # the best variances and sigma as the start list components VarCorr and sigma
  sv <- if (is.null(startvar)) list() else startvar
  if (length(vvals) > 0){
    VC <- sv$VarCorr
    if (is.matrix(VC)) VC <- setNames(list(VC), tn)
    if (is.null(VC)) VC <- list()
    for (k in seq_along(vvals)){
      t <- vvals[[k]]$term
      j <- vvals[[k]]$j
      np_t <- length(terms[[t]]$pars)
      S <- if (!is.null(VC[[tn[t]]])) as.matrix(VC[[tn[t]]]) else matrix(NA_real_, np_t, np_t)
      sd <- sqrt(diag(S))
      sd[j] <- exp(best[length(gid) + k])
      # a whole matrix keeps its correlations
      S <- if (all(is.finite(S))) outer(sd, sd) * cov2cor(S) else { S[j, j] <- sd[j]^2; S }
      VC[[tn[t]]] <- S
    }
    sv$VarCorr <- VC
  }
  if (!is.null(svals)) sv$sigma <- exp(best[length(best)])
  out$startvar <- sv
  out
}
# the starting values of a fit as a start list (see gcTMB): the coefficients (fixef, with the fixed
# ones), the covariance matrices of the random effects (VarCorr, named by the grouping factors of the
# terms) and sigma (the residual standard deviation, precision, size or dispersion of the family; not
# for poisson and binomial), as the TMB object obj starts from them
startlist <- function(obj, dd, start, rform, coefnames){
  pl <- obj$env$parList(obj$par)
  out <- list(fixef=setNames(start, coefnames))
  terms <- if (is.null(rform)) list() else dd$re$terms
  if (length(terms) > 0){
    toff <- 0
    VC <- lapply(terms, function(tm){
      np <- length(tm$pars)
      th <- pl$theta[toff + seq_len(np + np*(np - 1)/2)]
      toff <<- toff + np + np*(np - 1)/2
      sd <- exp(th[seq_len(np)])
      S <- outer(sd, sd) * (if (np > 1) corrmatrix(th[np + seq_len(np*(np - 1)/2)], np) else 1)
      S <- as.matrix(S)
      dimnames(S) <- list(relabels(tm), relabels(tm))
      S
    })
    out$VarCorr <- setNames(VC, make.unique(vapply(terms, function(tm) tm$group, character(1))))
  }
  if (!(dd$family %in% c("poisson", "binomial")) && !is.null(pl$log_sigma)) out$sigma <- exp(pl$log_sigma)
  # the correlation structure and the variance function on their natural scales, as corpars and
  # varpars; a record only, ignored by a start list (they start from the value of the structure)
  ct <- cortypeindex(dd$correlation)
  if (ct > 0) out$correlation <- corrho(ct, pl$cor_par, dd$correlation)
  if (vartypeindex(dd$variance) > 0) out$variance <- varnatural(dd$variance, pl$var_par, dd$var$levels)
  out
}

# default grid ranges for b2 and b3 from the data and the "lm" starting values (on the scale of
# their links); only for parameters with a single coefficient, and not for the asymptote b1
gridrange <- function(dd, start){
  npi <- dd$npi
  x <- dd$x
  rng <- vector("list", length(start))
  single <- function(i) if (dd$npars[i] == 1) which(npi == i) else NULL

  # b2: time of the maximum growth rate within the time range, extended at both ends
  i2 <- single(2)
  if (!is.null(i2) && hasintercept(dd$mod)){
    # the rate of chapmanrichards and the coefficient of korf: between 1/4 and 4 times the "lm"
    # starting value
    b2 <- start[i2]
    rng[[i2]] <- if (dd$lnk[2] == linkindex("log")) list(lower=b2 - log(4), upper=b2 + log(4), log=FALSE) else
      list(lower=b2 / 4, upper=b2 * 4, log=TRUE)
    i2 <- NULL
  }
  if (!is.null(i2)){
    ext <- 0.25*diff(range(x))
    if (ext == 0) ext <- 1
    lo <- min(x) - ext
    up <- max(x) + ext
    # log link and the models on the log time axis: positive times
    if (dd$lnk[2] == linkindex("log") || gcmodel(dd$mod)$logtime) lo <- max(lo, min(x[x > 0], up) / 4)
    rng[[i2]] <- list(lower=linkfun(dd$lnk[2], lo), upper=linkfun(dd$lnk[2], up), log=FALSE)
  }
  # b3: between 1/4 and 4 times its starting value
  i3 <- single(3)
  if (!is.null(i3)){
    b3 <- start[i3]
    if (dd$lnk[3] %in% linkindex(c("log", "logm1"))){
      # log and logm1 links: 1/4 to 4 times the scale (the shape minus 1), on the log scale
      if (!is.finite(b3)) b3 <- 0
      rng[[i3]] <- list(lower=b3 - log(4), upper=b3 + log(4), log=FALSE)
    } else {
      if (!is.finite(b3) || b3 == 0) b3 <- 1
      lo <- b3/4
      # the weibull, gamma and korf shapes are larger than 1
      if (identical(gcmodel(dd$mod)$b3, "shape") && (gcmodel(dd$mod)$logtime || dd$model == "korf") && dd$lnk[3] == 1) lo <- max(lo, 1.01)
      rng[[i3]] <- list(lower=lo, upper=max(b3*4, lo*4), log=TRUE)
    }
  }
  rng
}


# TMB objective function for given starting values
gcTMBobj <- function(dd, start, fix, rform=NULL, startvar=NULL){
  npi <- dd$npi
  sb <- lapply(1:5, function(i) start[npi == i])
  re <- if (is.null(rform)) reterms(NULL, length(dd$y)) else dd$re
  tnp <- vapply(re$terms, function(tm) length(tm$pars), integer(1))
  tnl <- vapply(re$terms, function(tm) length(tm$levels), integer(1))
  # log standard deviations and transformed correlations for each term, from fits of each group;
  # random effects at zero
  vs <- if (length(re$terms) > 0) varstart(dd, start, re) else list(theta=numeric(0))
  stheta <- vs$theta
  # starting values of the covariance matrices of the random effects given in start
  if (!is.null(startvar$VarCorr)) stheta <- varcorrstart(stheta, startvar$VarCorr, re$terms)
  up <- rep(0, sum(tnp*tnl))
  dlist <- list(model="gcTMB", y=dd$y, x=dd$x, w=dd$w, bn=dd$bn, fam=dd$fam, mod=dd$mod, trunc=as.integer(isTRUE(dd$trunc)), b1rate=as.integer(isTRUE(dd$b1rate)), lnk=as.integer(dd$lnk),
                tnp=tnp, tnl=tnl, tpar=as.integer(unlist(lapply(re$terms, function(tm) tm$pars)) - 1),
                tzb=if (length(re$terms) > 0) tzbvec(re$terms) else integer(0),
                simre=1L, Z=re$Z)
  cor <- if (is.null(dd$cor)) corsetup(NULL, data.frame(seq_along(dd$y))) else dd$cor
  # no predictions: see predictse
  Xp <- setNames(lapply(dd$Xs, function(X) X[0, , drop=FALSE]), paste("Xp", 1:5, sep=""))
  vsu <- if (is.null(dd$var)) varsetup(NULL, data.frame(seq_along(dd$y))) else dd$var
  datalist <- c(dlist, dd$Xs, list(xp=numeric(0)), Xp, list(Zp=re$Z[0, , drop=FALSE]),
                cor[c("cortype", "corprev", "cordt", "corlag", "corord", "corgsize", "cordist", "corp")],
                vsu[c("vartype", "varcovt", "varcov", "varstr", "varng", "vardeg", "varoff", "varscale", "varcenter")],
                list(scores=0L))

  # log_sigma: residual sd (gaussian, of log(y) for lognormal), precision (beta, betabinomial), size theta (nbinom2) or dispersion phi
  # (nbinom1); fixed for poisson and binomial
  if (dd$family == "gaussian") slsigma <- if (is.null(rform)) 1 else vs$log_sigma
  # lognormal: sd of log(y), an upper bound of the residual sd
  if (dd$family == "lognormal") slsigma <- if (!is.null(rform)) vs$log_sigma else log(max(sqrt(sum(dd$w * (log(dd$y) - sum(dd$w * log(dd$y))/sum(dd$w))^2)/sum(dd$w)), 1e-3))
  if (dd$family == "beta") slsigma <- 10
  if (dd$family %in% c("nbinom2", "nbinom1")) slsigma <- 0
  if (dd$family == "betabinomial") slsigma <- 2
  if (dd$family %in% c("poisson", "binomial")) slsigma <- 0
  # autocorrelation: its starting value (or fixed value), on the unconstrained scale; log(range) and
  # logit(nugget) for the spatial structures
  scor <- if (cor$cortype == 5) as.numeric(dd$correlation) else if (cor$cortype >= 3) spatialstart(dd$correlation, cor$cormind) else if (cor$cortype == 2) carstart(dd$correlation, cor) else if (cor$cortype == 1) as.numeric(dd$correlation) else 0
  parameters <- list(b1=sb[[1]], b2=sb[[2]], b3=sb[[3]], b4=sb[[4]], b5=sb[[5]], u=up, theta=as.numeric(stheta), log_sigma=slsigma,
                     var_par=vsu$var_par, cor_par=scor)

  # fix parameters to starting values
  lmap <- list()
  if (any(fix)){
    idp <- 1:length(start)
    idp[fix] <- NA
    for (i in 1:5){
      lmap[[paste("b", i, sep="")]] <- as.factor(idp[npi == i])
    }
  }
  if (dd$family %in% c("poisson", "binomial")) lmap$log_sigma <- factor(NA)
  if (cor$cortype == 0 || isTRUE(attr(dd$correlation, "fixed"))) lmap$cor_par <- factor(rep(NA, length(scor)))
  if (length(vsu$var_par) > 0) lmap$var_par <- factor(vsu$map)
  if (!(dd$family %in% c("poisson", "binomial"))){
    parameters$log_sigma <- if (!is.null(startvar$sigma)) log(startvar$sigma) else sigmastart(datalist, parameters, lmap, rform)
  }

  MakeADFun(datalist, parameters, map=lmap, random=if (!is.null(rform)) "u", DLL="gcTMB_TMBExports", silent=TRUE)
}

# starting value of log_sigma (residual sd, precision, size or dispersion), on the scale of the data:
# the maximum likelihood estimate with the coefficients and the variances of the random effects at
# their starting values, starting from the family default; with random effects, the random effects are
# integrated out (Laplace approximation), so that the variation between groups is left to them. The
# family default is kept if the fit fails or is not better.
sigmastart <- function(datalist, parameters, lmap, rform){
  ls0 <- parameters$log_sigma
  map1 <- lmap
  for (i in 1:5){
    b <- paste("b", i, sep="")
    map1[[b]] <- factor(rep(NA, length(parameters[[b]])))
  }
  map1$theta <- factor(rep(NA, length(parameters$theta)))
  map1$cor_par <- factor(rep(NA, length(parameters$cor_par)))
  map1$var_par <- factor(rep(NA, length(parameters$var_par)))
  if (is.null(rform)) map1$u <- factor(rep(NA, length(parameters$u)))
  res <- tryCatch({
    obj1 <- MakeADFun(datalist, parameters, map=map1, random=if (!is.null(rform)) "u", DLL="gcTMB_TMBExports", silent=TRUE)
    f0 <- obj1$fn(ls0)
    o <- suppressWarnings(nlminb(ls0, obj1$fn, obj1$gr, lower=ls0 - 20, upper=ls0 + 20))
    if (is.finite(o$objective) && (!is.finite(f0) || o$objective < f0)) o$par else ls0
  }, error=function(e) ls0)
  unname(res)
}


# starting values of the variance parameters of the random effect terms re, on the scale of the data:
# with the curve at the starting values, the deviations of each group are estimated by one Gauss-Newton
# step, a weighted least squares fit of the residuals of the group on the derivatives of the mean
# w.r.t. the linear predictors of the parameters with random coefficients (times the covariate of
# a random slope); exact for random asymptotes with the identity link. The standard deviations and
# correlations of the deviations start theta, the residual standard deviation of these fits log_sigma
# (gaussian, and lognormal on the log scale). Starting values that are too small leave the optimiser
# in the flat likelihood near zero variance, e.g. with standard deviations of 1 for a response of
# thousands; the deviations include their estimation error, which errs on the safe side.
varstart <- function(dd, start, re){
  npi <- dd$npi
  eta <- sapply(1:5, function(k) as.vector(dd$Xs[[k]] %*% start[npi == k]))
  eta <- matrix(eta, nrow=length(dd$y))
  meanfun <- function(eta) gcmeanR(dd$mod, dd$x, linkfun(dd$lnk[1], eta[, 1], inverse=TRUE), linkfun(dd$lnk[2], eta[, 2], inverse=TRUE),
                                    linkfun(dd$lnk[3], eta[, 3], inverse=TRUE), linkfun(dd$lnk[4], eta[, 4], inverse=TRUE),
                                    linkfun(dd$lnk[5], eta[, 5], inverse=TRUE), trunc=isTRUE(dd$trunc), b1rate=isTRUE(dd$b1rate))
  mu <- meanfun(eta)
  # response on the scale of the mean (proportions for binomial counts), on the log scale for lognormal
  binom <- dd$family %in% c("binomial", "betabinomial")
  lognorm <- dd$family == "lognormal"
  y <- if (binom) dd$y/pmax(dd$bn, 1) else dd$y
  w <- dd$w * (if (binom) dd$bn else 1)
  r <- if (lognorm) log(y) - log(mu) else y - mu
  # derivatives of the mean (log mean for lognormal) w.r.t. the linear predictors of b1-b5
  rpars <- sort(unique(unlist(lapply(re$terms, function(tm) tm$pars))))
  D <- matrix(0, length(y), 5)
  for (k in rpars){
    h <- 1e-5 * pmax(1, abs(eta[, k]))
    ep <- em <- eta
    ep[, k] <- eta[, k] + h
    em[, k] <- eta[, k] - h
    D[, k] <- (if (lognorm) log(meanfun(ep)) - log(meanfun(em)) else meanfun(ep) - meanfun(em)) / (2*h)
  }
  ok <- is.finite(r) & is.finite(w) & w > 0 & apply(is.finite(D), 1, all)
  # fallback scale of the random coefficients of each parameter, on the scale of the link: 10% of the
  # asymptote b1, 10% of the scale b3 for the time b2, and 10% of the linear predictor for b3
  b <- vapply(1:5, function(k) linkfun(dd$lnk[k], start[npi == k][1], inverse=TRUE), numeric(1))
  fscale <- vapply(1:5, function(k){
    # log and logit links: 10% on the scale of the link, a relative variation for log
    if (dd$lnk[k] %in% linkindex(c("log", "logit", "logm1"))) return(0.1)
    s <- switch(k, abs(b[1]), abs(b[3]), abs(linkfun(dd$lnk[3], b[3])), abs(b[4]), abs(b[5]))
    if (!is.finite(s) || s == 0) 1 else 0.1*s
  }, numeric(1))

  zoff <- 0
  rss <- 0
  rdf <- 0
  theta <- unlist(lapply(re$terms, function(tm){
    np <- length(tm$pars)
    nl <- length(tm$levels)
    nc <- length(tm$cnms)
    Zt <- lapply(seq_len(nc), function(c) re$Z[, zoff + (c - 1)*nl + seq_len(nl), drop=FALSE])
    zoff <<- zoff + nc*nl
    # fallback for slopes: per unit of the covariate
    cov <- vapply(seq_len(np), function(j){
      z <- Zt[[tm$zcol[j]]]@x
      if (tm$cnms[tm$zcol[j]] == "(Intercept)" || length(z) < 2 || sd(z) == 0) 1 else sd(z)
    }, numeric(1))
    fb <- fscale[tm$pars] / cov
    est <- matrix(NA, nl, np)
    for (l in seq_len(nl)){
      M <- sapply(seq_len(np), function(j) as.vector(Zt[[tm$zcol[j]]][, l]) * D[, tm$pars[j]])
      M <- matrix(M, ncol=np)
      i <- which(ok & rowSums(M != 0) > 0)
      if (length(i) <= np) next
      fit <- lm.wfit(M[i, , drop=FALSE], r[i], w[i])
      if (fit$rank < np) next
      est[l, ] <- fit$coefficients
      rss <<- rss + sum(w[i] * fit$residuals^2)
      rdf <<- rdf + length(i) - np
    }
    use <- rowSums(is.na(est)) == 0
    sds <- if (sum(use) >= 2) apply(est[use, , drop=FALSE], 2, sd) else rep(NA, np)
    # at least 10% of the fallback scale, to start away from zero variance
    sds <- ifelse(is.finite(sds), pmax(sds, 0.1*fb), fb)
    cpar <- numeric(np*(np - 1)/2)
    if (np > 1 && sum(use) > np){
      R <- suppressWarnings(cor(est[use, , drop=FALSE]))
      if (all(is.finite(R))){
        # shrink towards zero, away from singular correlation matrices
        R <- 0.9*R + 0.1*diag(np)
        C <- t(chol(R))
        L <- C / diag(C)
        cpar <- t(L)[upper.tri(L)]
      }
    }
    c(log(sds), cpar)
  }))
  ls <- if (rdf > 0 && rss > 0) log(sqrt(rss/rdf)) else 0
  list(theta=unname(theta), log_sigma=ls)
}


# a random effect standard deviation that ends close to zero may be stuck in the flat likelihood near
# zero variance rather than estimated as zero: refit once with these standard deviations at their
# starting values, and keep the better fit
retryvariances <- function(obj, opt, terms, lower, upper, ctrl){
  it <- which(names(obj$par) == "theta")
  isd <- it[unlist(lapply(terms, function(tm){
    np <- length(tm$pars)
    c(rep(TRUE, np), rep(FALSE, np*(np - 1)/2))
  }))]
  small <- isd[opt$par[isd] < obj$par[isd] + log(1e-3)]
  if (length(small) == 0 || !is.finite(opt$objective)) return(opt)
  p <- opt$par
  p[small] <- obj$par[small]
  opt2 <- tryCatch(suppressWarnings(nlminb(start=p, objective=obj$fn, gradient=obj$gr, lower=lower, upper=upper, control=ctrl)),
                   error=function(e) NULL)
  if (!is.null(opt2) && is.finite(opt2$objective) && opt2$objective < opt$objective - 1e-6) opt2 else opt
}


# right-hand side formulas X1-X5 for b1-b5 from fform: a formula b1 + b2 ~ Treatment, a list of
# such formulas, or a list of five right-hand side formulas
fforms <- function(fform){
  res <- rep(list(~ 1), 5)
  names(res) <- paste("X", 1:5, sep="")
  if (is.null(fform)) return(res)
  if (inherits(fform, "formula")) fform <- list(fform)
  if (!is.list(fform) || !all(sapply(fform, inherits, "formula"))) stop("fform must be a formula or a list of formulas.")
  twosided <- sapply(fform, length) == 3
  if (!any(twosided)){
    if (length(fform) != 5) stop("A list of right-hand side formulas in fform needs one formula for each of b1 to b5.")
    res[] <- fform
    return(res)
  }
  if (!all(twosided)) stop("Each formula in fform needs parameters on the left-hand side, e.g. b1 + b2 ~ Treatment.")
  done <- integer(0)
  for (f in fform){
    pnames <- all.vars(f[[2]])
    if (!all(pnames %in% paste("b", 1:5, sep=""))) stop("The left-hand side of a formula in fform can only contain b1 to b5.")
    pars <- match(pnames, paste("b", 1:5, sep=""))
    if (any(pars %in% done)) stop("Each parameter can only appear once in fform.")
    done <- c(done, pars)
    rhs <- f
    rhs[2] <- NULL
    res[pars] <- list(rhs)
  }
  res
}

# covariates in fform of a parameter fixed by name or by default (fixbyname: fix NULL or named by
# parameter): the parameter is not estimated, so its covariates have no effect. A warning, and with an
# intercept the coefficients of the covariates are fixed at zero (a start named by parameter would give
# them the value of the intercept); without an intercept all coefficients share the value of start
fixedcovariates <- function(dd, start, fix, fixbyname=TRUE){
  if (!fixbyname) return(start)
  cn <- coefnames(dd$Xs)
  # parameters the model does not use (e.g. b4 without truncation) are fixed anyway
  unused <- unusedpars(dd$mod, dd$trunc)
  for (p in 1:5){
    id <- which(dd$npi == p)
    if (length(id) < 2 || !all(fix[id]) || p %in% unused) next
    icpt <- grepl(":\\(Intercept\\)$", cn[id])
    warning("the covariates of b", p, " in fform are ignored, as b", p, " is fixed",
            if (p %in% 4:5 || !is.null(gcmodel(dd$mod)$defaults[[paste("b", p, sep="")]])) " (by default, or by fix)" else " by fix",
            "; fix=c(b", p, "=FALSE) estimates their effects.", call.=FALSE)
    if (any(icpt)) start[id[!icpt]] <- 0
  }
  start
}

# coefficient names of the form b2:Stressdrought
coefnames <- function(Xs){
  unlist(lapply(1:5, function(i) paste("b", i, ":", colnames(Xs[[i]]), sep="")))
}

# random effect terms from rform, a formula or a list of formulas of the form b1 + b2 ~ 1 | group
# (random intercepts) or b2 ~ x | group (random intercepts and slopes in x); nested grouping factors
# (1 | a/b) give one term per level of nesting. A term has a random coefficient for each parameter
# and each column of its design (intercept, slopes), correlated within the term: pars, the parameter
# of each coefficient, zcol, its column of the design, and labels, e.g. b2 and b2:x; xterms, the
# terms, factor levels and contrasts of the design, for the design matrices of new data. Z has a
# block for each column of each term, with a column for each level.
reterms <- function(rform, data){
  if (is.null(rform)){
    n <- if (is.numeric(data)) data else nrow(data)
    return(list(terms=list(), Z=Matrix::sparseMatrix(i=integer(0), j=integer(0), x=numeric(0), dims=c(n, 0))))
  }
  if (inherits(rform, "formula")) rform <- list(rform)
  rform <- splitdoublebars(rform)
  terms <- list()
  Zl <- list()
  for (f in rform){
    if (length(f) != 3) stop("Each random effect formula needs parameters on the left-hand side, e.g. b1 + b2 ~ 1 | group.")
    pnames <- all.vars(f[[2]])
    if (!all(pnames %in% paste("b", 1:5, sep=""))) stop("The left-hand side of a random effect formula can only contain b1 to b5.")
    pars <- sort(match(pnames, paste("b", 1:5, sep="")))
    frh <- f
    frh[2] <- NULL
    rt <- mkReTrms(findbars(frh), model.frame(subbars(frh), data=data))
    for (j in seq_along(rt$Ztlist)){
      cn <- rt$cnms[[j]]
      zb <- reblocks(rt$Ztlist[[j]], length(cn))
      # design of the intercept and slopes, from the left-hand side of the bar of the term
      xmf <- model.frame(as.formula(call("~", str2lang(names(rt$Ztlist)[j])[[2]])), data=data)
      xt <- terms(xmf)
      xterms <- list(terms=xt, xlev=.getXlevels(xt, xmf), contrasts=attr(model.matrix(xt, xmf), "contrasts"))
      if (!identical(colnames(designmatrix(xterms, data)), cn)) stop("the design of the random effect term ", names(rt$Ztlist)[j], " is not supported.")
      # each parameter with each column of the design
      cf <- expand.grid(zcol=seq_along(cn), par=pars)
      # name and formula identify the term again in new data (predict)
      terms[[length(terms) + 1]] <- list(pars=cf$par, zcol=cf$zcol, cnms=cn, xterms=xterms,
                                         labels=paste("b", cf$par, ifelse(cn[cf$zcol] == "(Intercept)", "", paste(":", cn[cf$zcol], sep="")), sep=""),
                                         name=names(rt$Ztlist)[j], group=sub("^.*\\| ", "", names(rt$Ztlist)[j]),
                                         levels=zb$levels, formula=frh)
      Zl <- c(Zl, zb$blocks)
    }
  }
  list(terms=terms, Z=do.call(cbind, Zl))
}

# independent random effects: a formula with a double bar, e.g. b1 + b2 ~ x || group, becomes a
# formula for each parameter, with a term for each column of the design (b1 ~ (1 | group) +
# (0 + x | group), and the same for b2), so that all the random coefficients are independent, as
# pdDiag of nlme. The double bar of lme4 alone would only separate the columns of the design, and keep
# the parameters of the left-hand side correlated within each term.
splitdoublebars <- function(rform){
  hasdbar <- function(x) is.call(x) && (identical(x[[1]], as.name("||")) || any(vapply(as.list(x)[-1], hasdbar, logical(1))))
  # x || g as (1 | g) + (0 + x | g): a bar for the intercept and for each term of x
  expand <- function(x){
    if (!is.call(x)) return(x)
    if (identical(x[[1]], as.name("||"))){
      tt <- terms(as.formula(call("~", x[[2]])))
      bars <- lapply(attr(tt, "term.labels"), function(l) call("(", call("|", call("+", 0, str2lang(l)), x[[3]])))
      if (attr(tt, "intercept") == 1) bars <- c(list(call("(", call("|", 1, x[[3]]))), bars)
      return(Reduce(function(a, b) call("+", a, b), bars))
    }
    x[-1] <- lapply(as.list(x)[-1], expand)
    x
  }
  out <- list()
  for (f in rform){
    if (length(f) == 3 && hasdbar(f[[3]])){
      rhs <- expand(f[[3]])
      pars <- intersect(paste("b", 1:5, sep=""), all.vars(f[[2]]))
      for (p in pars){
        g <- as.formula(call("~", as.name(p), rhs), env=environment(f))
        out[[length(out) + 1]] <- g
      }
    } else {
      out[[length(out) + 1]] <- f
    }
  }
  out
}

# design blocks of a transposed random effect design Zt of lme4 with nc columns per level (rows by
# level, then column): for each column a matrix with a row for each observation and a column for each
# level, and the levels
reblocks <- function(Zt, nc){
  blocks <- lapply(seq_len(nc), function(c) t(Zt[seq(c, nrow(Zt), by=nc), , drop=FALSE]))
  list(blocks=blocks, levels=rownames(Zt)[seq(1, nrow(Zt), by=nc)])
}

# first column in Z (zero-based) of the design block of each random coefficient of all terms
tzbvec <- function(terms){
  zoff <- 0
  unlist(lapply(terms, function(tm){
    nl <- length(tm$levels)
    zb <- zoff + (tm$zcol - 1)*nl
    zoff <<- zoff + length(tm$cnms)*nl
    as.integer(zb)
  }))
}

# labels of the random coefficients of a term, e.g. b2 and b2:x; parameters for fits without them
relabels <- function(tm){
  if (is.null(tm$labels)) paste("b", tm$pars, sep="") else tm$labels
}

# links of the parameters b1-b5 of model m (see gcmodels), named: the defaults of the model (see
# modellinks), replaced by link, a character vector of links named by parameter
parlinks <- function(link, m, model){
  allowed <- modellinks(m)
  out <- vapply(allowed, function(a) a[1], character(1))
  if (!is.null(link)){
    if (!is.character(link)) stop("link must be a character vector.")
    if (is.null(names(link))) stop("link must be named by parameter, e.g. c(b3=\"inverse\").")
    if (any(!(names(link) %in% names(out))) || any(duplicated(names(link)))) stop("the names of link must be distinct parameter names b1-b5.")
    for (p in names(link)){
      if (is.na(linkindex(link[[p]]))) stop("Unknown link: ", link[[p]], "; one of ", paste(linknames, collapse=", "), ".")
    }
    out[names(link)] <- link
  }
  for (p in names(out)){
    if (!(out[[p]] %in% allowed[[p]])) stop("the ", out[[p]], " link is not available for ", p, " of the ", model, " model; ",
                                             if (length(allowed[[p]]) == 1) "it has the " else "one of ", paste(allowed[[p]], collapse=", "),
                                             if (length(allowed[[p]]) == 1) " link." else ".")
  }
  out
}

# start or fix as a vector with one entry per coefficient: an unnamed vector is used as it is,
# a vector named by parameter (e.g. c(b1=0, b5=0)) gives the value for all coefficients of that parameter
parvector <- function(v, npi, default, arg){
  out <- rep(default, length(npi))
  if (is.null(v)) return(out)
  if (is.null(names(v))){
    if (length(v) != length(npi)) stop(arg, " must have one entry for each of the ", length(npi), " model coefficients, or be named by parameter, e.g. c(b5=0).")
    return(v)
  }
  pn <- match(names(v), paste("b", 1:5, sep=""))
  if (any(is.na(pn)) | any(duplicated(pn))) stop("the names of ", arg, " must be distinct parameter names b1-b5.")
  for (i in seq_along(v)) out[npi == pn[i]] <- v[[i]]
  out
}

# fix as a vector with one entry per coefficient (see parvector); the threshold (or intercept) b4 and
# the asymmetry b5 are fixed unless fix is an unnamed vector or names them, e.g. fix=c(b4=FALSE,
# b5=FALSE) to estimate them; the parameters free of the model mod (the rates b4 and b5 of
# preecebaines) are estimated by default
defaultfix <- function(fix, npi, mod=NULL){
  out <- parvector(fix, npi, FALSE, "fix")
  # parameters fixed by default for the model, e.g. b4 = 1.3 of chapmanrichards and korf (see gcmodels)
  pd <- if (!is.null(mod)) match(names(gcmodel(mod)$defaults), paste("b", 1:5, sep="")) else NULL
  for (p in setdiff(c(4:5, pd), if (!is.null(mod)) gcmodel(mod)$free)){
    if (is.null(fix) || (!is.null(names(fix)) && !(paste("b", p, sep="") %in% names(fix)))) out[npi == p] <- TRUE
  }
  out
}

# starting values of the parameters with a default value for the model (see gcmodels), e.g. b4 = 1.3
# of chapmanrichards and korf, on the scale of their links: for the NA entries of start, whether fixed or estimated
defaultstart <- function(start, dd){
  dv <- gcmodel(dd$mod)$defaults
  for (p in names(dv)){
    i <- match(p, paste("b", 1:5, sep=""))
    id <- which(dd$npi == i)
    # the default for the intercept of the parameter, zero for its other coefficients
    v <- c(linkfun(dd$lnk[i], dv[[p]]), rep(0, length(id) - 1))
    start[id] <- ifelse(is.na(start[id]), v, start[id])
  }
  start
}

# keep an asymptote inside the range of the mean of the family: inside (0, 1) for proportions, and
# positive for counts and lognormal responses
linkrange <- function(f, family){
  if (family %in% c("binomial", "betabinomial", "beta")) return(min(max(f, 1e-4), 1 - 1e-4))
  if (family %in% c("poisson", "nbinom2", "nbinom1", "lognormal")) return(max(f, 1e-4))
  f
}

# the components of start: a numeric vector of starting values of the coefficients, or a list with the
# coefficients (fixef), the covariance matrices of the random effects (VarCorr) and the residual
# standard deviation or dispersion (sigma), checked against the model data dd and rform
splitstart <- function(start, dd, rform){
  # coefficients named as the output of gcTMBstart, e.g. b1:(Intercept): by position
  coefpos <- function(v) if (!is.null(names(v)) && identical(names(v), coefnames(dd$Xs))) unname(v) else v
  if (!is.list(start)) return(list(fixef=coefpos(start), VarCorr=NULL, sigma=NULL))
  # the components correlation and variance of fit$startvalues are a record of the starting values,
  # ignored here: the correlation structure and the variance function start from their value
  if (!is.null(names(start))) start <- start[!(names(start) %in% c("correlation", "variance"))]
  if (length(start) > 0 && (is.null(names(start)) || any(names(start) == "") || any(!(names(start) %in% c("fixef", "VarCorr", "sigma"))))){
    stop("a start list can only have the components fixef, VarCorr and sigma, e.g. start=list(fixef=c(b1=100), sigma=2).")
  }
  if (!is.null(start$VarCorr) && is.null(rform)) stop("the VarCorr of start needs random effects (rform).")
  if (!is.null(start$sigma)){
    if (dd$family %in% c("poisson", "binomial")) stop("the ", dd$family, " family has no residual standard deviation or dispersion parameter for the sigma of start.")
    if (length(start$sigma) != 1 || !is.finite(start$sigma) || start$sigma <= 0) stop("the sigma of start must be a single positive number.")
  }
  list(fixef=coefpos(start$fixef), VarCorr=start$VarCorr, sigma=start$sigma)
}

# starting values theta of the random effects from the covariance matrices VC (named by the terms, as
# VarCorr), replacing those of the data (theta) for the terms given: the standard deviations of the
# finite variances, and the correlations if the whole matrix is given (NA entries start from the data)
varcorrstart <- function(theta, VC, terms){
  tn <- make.unique(vapply(terms, function(tm) tm$group, character(1)))
  if (is.matrix(VC)){
    if (length(tn) != 1) stop("the VarCorr of start must be a list of covariance matrices named by the random effect terms: ", paste(tn, collapse=", "), ".")
    VC <- setNames(list(VC), tn)
  }
  if (!is.list(VC) || is.null(names(VC)) || any(!(names(VC) %in% tn))){
    stop("the VarCorr of start must be a list of covariance matrices named by the random effect terms: ", paste(tn, collapse=", "), ".")
  }
  off <- 0
  for (t in seq_along(terms)){
    np <- length(terms[[t]]$pars)
    nt <- np + np*(np - 1)/2
    S <- VC[[tn[t]]]
    if (!is.null(S)){
      S <- as.matrix(S)
      if (!all(dim(S) == np)) stop("the covariance matrix of ", tn[t], " in the VarCorr of start must be ", np, " x ", np, ".")
      th <- theta[off + seq_len(nt)]
      v <- diag(S)
      ok <- is.finite(v) & v > 0
      th[seq_len(np)][ok] <- log(sqrt(v[ok]))
      if (np > 1 && all(is.finite(S))) th[np + seq_len(nt - np)] <- covtheta(S, np, tn[t])[np + seq_len(nt - np)]
      theta[off + seq_len(nt)] <- th
    }
    off <- off + nt
  }
  theta
}
