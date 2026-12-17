#' Estimated marginal means of a parameter with emmeans
#'
#' With the emmeans package installed, \code{emmeans::emmeans()} and \code{emmeans::ref_grid()} take a
#' \code{gcTMB} fit, for one parameter of the growth curve at a time: \code{emmeans(fit, ~ Genotype,
#' parm="b1")} gives the asymptote of each genotype, and everything emmeans does with such means is
#' available: \code{pairs()}, \code{contrast()}, \code{joint_tests()}, \code{cld()} from multcomp,
#' \code{regrid()} and the plots of emmeans.
#'
#' The means are those of the population curves, with the random effects at zero, as in
#' \code{\link{partest}}: the linear predictor of the parameter from its formula in \code{fform}, with
#' the estimated coefficients and their covariance (\code{\link{vcov.gcTMB}}). Coefficients that are
#' held fixed (\code{fix} in \code{\link{gcTMB}}) count with their values and no variance. The degrees
#' of freedom are those of the fit with small-sample inference (\code{\link{gcTMBcontrol}}), and
#' infinite otherwise, as are those of the sandwich covariance of \code{\link{setvcov}}.
#'
#' The means are on the scale of the link of the parameter. For a link other than the identity, emmeans
#' knows it: \code{type="response"} in \code{emmeans()}, \code{summary()} or \code{regrid()} gives the
#' parameter itself, e.g. the ratios of two asymptotes with the log link. The link "logm1" of a shape,
#' log(b3 - 1), is given to emmeans as a transformation of its own.
#'
#' The comparisons of \code{partest} can be made with emmeans as well, with the same estimates and
#' standard errors: \code{contrasts="tukey"} is \code{pairs()} (with the reversed sign of emmeans,
#' first level minus second), \code{contrasts="dunnett"} is \code{contrast(..., "trt.vs.ctrl")}, and
#' \code{contrasts="rest"} is the row of the reference in \code{contrast(..., "del.eff", adjust="none")}:
#' each level minus the mean of the others with equal weights. The adjustments for the number of
#' comparisons differ in their computation: the single-step adjustment of \code{partest} is simulated
#' (with \code{nsim} draws), and \code{adjust="mvt"} of emmeans computes the same multivariate t
#' probabilities numerically, while the default \code{adjust="tukey"} of \code{pairs()} uses the
#' studentized range, exact only for balanced designs. With a numerical covariate, emmeans takes its
#' mean in the reference grid, where \code{partest} takes its median.
#'
#' The results of \code{\link{timeto}}, \code{\link{maxrate}} and \code{\link{auc}} can be given to
#' \code{emmeans()} as well: \code{emmeans(auc(fit), ~ Genotype | Soil)} gives the areas under the
#' curves of the genotypes on each soil, averaged over the other covariates. emmeans then works with the
#' estimates of these curves and their covariance (from the delta method, without the variance of new
#' groups, as \code{\link{partest}}): the reference grid is the curves the object was computed for,
#' with their covariates as factors, and a further factor for the levels of timeto (\code{level}), the
#' quantities of maxrate (\code{quantity}) or the intervals of auc (\code{interval}), e.g. \code{~
#' Genotype | interval}. A combination of the levels without a curve (from \code{newdata} that is not
#' every combination) is not estimable. The averages over a covariate are the means of the estimates
#' of its curves, as \code{average} in \code{partest}, not the estimate of an averaged curve, and new
#' curves need the object to be computed again with \code{newdata}.
#'
#' @section Arguments for emmeans:
#' \describe{
#'   \item{\code{parm}}{The parameter of the growth curve: "b1" (the default), "b2", "b3", "b4" or
#'   "b5", as in \code{\link{partest}}. Its meaning depends on the model, see \code{\link{gcTMB}}. For
#'   a fit only; the results of timeto, maxrate and auc have their levels, quantities or intervals in
#'   the grid instead.}
#' }
#'
#' @name emmeans-gcTMB
#' @aliases recover_data.gcTMB emm_basis.gcTMB recover_data.estimatesTMB emm_basis.estimatesTMB
#' @seealso \code{\link{partest}} for the comparisons of a parameter between curves in gcTMB itself,
#'   and \code{\link{anova.gcTMB}} for likelihood ratio tests of its covariates.
#' @examples
#' \donttest{
#' if (requireNamespace("emmeans", quietly=TRUE)){
#'   fit <- gcTMB(Height ~ DAS, data=FabaHeights26, model="logistic",
#'                fform=list(b1 ~ Genotype + Soil))
#'   emm <- emmeans::emmeans(fit, ~ Genotype, parm="b1")
#'   emm
#'   # all the pairs of genotypes, as partest(fit, contrasts="tukey", average="Soil")
#'   pairs(emm, adjust="mvt")
#'   # each genotype against the mean of the others, as contrasts="rest"
#'   emmeans::contrast(emm, "del.eff", adjust="none")
#'   # the areas under the curves of the genotypes on each soil
#'   ea <- emmeans::emmeans(auc(fit, from=28, to=122), ~ Genotype | Soil)
#'   emmeans::contrast(ea, "trt.vs.ctrl")
#' }
#' }
NULL

# the parameter of emmeans' parm argument: its index among b1-b5, with an error for anything else
emmparm <- function(parm){
  k <- match(parm, paste("b", 1:5, sep=""))
  if (length(parm) != 1 || is.na(k)) stop("parm must be one of b1, b2, b3, b4 and b5.", call.=FALSE)
  k
}

# the data of a fit for emmeans: the covariates of the formula of the parameter parm in fform, from
# the data of the fit unless emmeans is given data of its own
recover_data.gcTMB <- function(object, parm="b1", data=NULL, ...){
  k <- emmparm(parm)
  trms <- stats::delete.response(object$fterms[[k]]$terms)
  if (is.null(data)) data <- object$data
  emmeans::recover_data(object$call, trms, na.action=NULL, data=data, ...)
}

# the linear predictor of the parameter parm on the reference grid: its design matrix (X), the
# coefficients (bhat, the fixed ones with their values) and their covariance (V, zero for the fixed
# ones), with the link as the transformation of emmeans
emm_basis.gcTMB <- function(object, trms, xlev, grid, parm="b1", ...){
  k <- emmparm(parm)
  X <- designmatrix(object$fterms[[k]], grid)
  npi <- rep(1:5, vapply(object$Xs, ncol, integer(1)))
  free <- which(!object$fix)
  nb <- length(free)
  pv <- object$start
  pv[free] <- object$sdrl$par.fixed[seq_len(nb)]
  Vall <- matrix(0, length(pv), length(pv))
  Vall[free, free] <- fixedcov(object)[seq_len(nb), seq_len(nb)]
  idx <- which(npi == k)
  bhat <- pv[idx]
  V <- Vall[idx, idx, drop=FALSE]
  names(bhat) <- colnames(X)
  dimnames(V) <- list(colnames(X), colnames(X))
  rdf <- waldrdf(object)
  misc <- list(estName=parm)
  misc$tran <- emmtran(object$link[[parm]])
  list(X=X, bhat=bhat, nbasis=matrix(NA), V=V, dffun=function(k, dfargs) dfargs$df,
       dfargs=list(df=if (is.null(rdf)) Inf else rdf), misc=misc)
}

# the link of a parameter as a transformation of emmeans: its name for those emmeans knows, a list
# of its functions for logm1, and NULL for the identity
emmtran <- function(link){
  if (is.null(link) || identical(link, "identity")) return(NULL)
  if (identical(link, "logm1"))
    return(list(linkfun=function(mu) log(mu - 1), linkinv=function(eta) exp(eta) + 1, mu.eta=function(eta) exp(eta),
                valideta=function(eta) TRUE, name="log(mu - 1)"))
  link
}

# the estimates of a timetoTMB, maxrateTMB or aucTMB object for emmeans: a data frame with a row for
# each estimate, its level, quantity or interval (the factor named by estfamily), and the covariates of
# its curve as factors (the curves are those the estimates were computed for, at the values given), or
# a factor curve for curves without covariates; with the estimates (est) and the covariance (V) that
# partest uses, without the variance of new groups
estimatesgrid <- function(object){
  type <- class(object)[1]
  fname <- switch(type, timetoTMB="level", maxrateTMB="quantity", aucTMB="interval")
  est <- object$estimates
  V <- if (is.null(object$cmpvariance)) object$variance else object$cmpvariance
  cnames <- names(object$curves)
  if (type == "maxrateTMB") cnames <- cnames[object$curve]
  if (is.null(cnames)) cnames <- rep("", length(est))
  fam <- ifelse(cnames == "", names(est), substr(names(est), 1, nchar(names(est)) - nchar(cnames) - 1))
  cd <- object$curvedata
  if (is.null(cd)) cd <- data.frame(curve=cnames)
  if (fname %in% names(cd)) stop("a covariate of the curves is named ", fname, ", as the ", fname, "s of the estimates in emmeans.", call.=FALSE)
  cd <- as.data.frame(lapply(cd, function(v) if (is.factor(v)) droplevels(v) else factor(v, levels=unique(sort(v)))))
  out <- data.frame(factor(fam, levels=unique(fam)), cd, check.names=FALSE)
  names(out)[1] <- fname
  rownames(out) <- NULL
  list(data=out, est=est, V=V, fname=fname)
}

# the data of a timetoTMB, maxrateTMB or aucTMB object for emmeans: the level, quantity or interval and
# the covariates of the curves
recover_data.estimatesTMB <- function(object, data=NULL, ...){
  g <- estimatesgrid(object)
  trms <- stats::terms(stats::reformulate(paste0("`", names(g$data), "`")))
  emmeans::recover_data(quote(stats::lm()), trms, na.action=NULL, data=g$data, ...)
}

# the estimates of a timetoTMB, maxrateTMB or aucTMB object on the reference grid of emmeans: a column
# of X for each estimate, 1 in the row of the grid of its curve and level, quantity or interval; the
# rows of the grid without an estimate (a combination of the levels without a curve, or an estimate
# that is NA) are not estimable, by a column of its own with an NA coefficient
emm_basis.estimatesTMB <- function(object, trms, xlev, grid, ...){
  g <- estimatesgrid(object)
  vars <- names(g$data)
  key <- function(d) do.call(paste, c(lapply(vars, function(v) as.character(d[[v]])), sep="\r"))
  kd <- key(g$data)
  kg <- key(grid)
  ne <- length(g$est)
  X <- matrix(0, nrow(grid), ne + 1)
  for (j in seq_len(ne)) X[kg == kd[j], j] <- 1
  X[rowSums(X[, seq_len(ne), drop=FALSE]) == 0, ne + 1] <- 1
  bhat <- c(g$est, NA)
  # NA estimates are not estimable either, as the rows without an estimate
  na <- which(is.na(bhat))
  colnames(X) <- names(bhat) <- c(names(g$est), ".none")
  nbasis <- matrix(0, ne + 1, length(na))
  nbasis[cbind(na, seq_along(na))] <- 1
  ok <- !is.na(g$est)
  V <- as.matrix(g$V)[ok, ok, drop=FALSE]
  rdf <- waldrdf(object$fit)
  list(X=X, bhat=bhat, nbasis=nbasis, V=V, dffun=function(k, dfargs) dfargs$df,
       dfargs=list(df=if (is.null(rdf)) Inf else rdf),
       misc=list(estName=switch(class(object)[1], timetoTMB="time", maxrateTMB="estimate", aucTMB="area")))
}

# the methods are registered with emmeans when gcTMB is loaded, if emmeans is installed (it is only
# suggested), and when emmeans is loaded later
.onLoad <- function(libname, pkgname){
  cls <- c("gcTMB", "estimatesTMB")
  if (requireNamespace("emmeans", quietly=TRUE)) emmeans::.emm_register(cls, pkgname)
  else setHook(packageEvent("emmeans", "onLoad"), function(...) emmeans::.emm_register(cls, pkgname))
  invisible()
}
