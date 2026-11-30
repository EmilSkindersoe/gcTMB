#' Set the covariance of the estimates of a fit
#'
#' Returns the fit with another covariance matrix of its estimated parameters: the sandwich
#' (cluster-robust) covariance, or back the model-based covariance (the inverse Hessian). All Wald
#' standard errors, tests and intervals of the returned fit then use it: \code{\link{summary.gcTMB}},
#' \code{vcov}, \code{\link{partest}}, \code{\link{confint.gcTMB}} (Wald intervals),
#' \code{\link{predict.gcTMB}} (standard errors and confidence intervals), \code{\link{timeto}} and
#' \code{\link{maxrate}}. The likelihood, and everything computed from it, are unchanged: the
#' estimates, \code{logLik}, \code{\link{anova.gcTMB}}, profile intervals, the prediction intervals of
#' new observations, \code{simulate} and \code{\link{bootstrap}}.
#'
#' The sandwich covariance V M V has the inverse Hessian V of the fit as bread and, as meat M, the sum
#' over independent clusters of the outer products of their scores, the gradients of their
#' contributions to the log-likelihood at the estimates. It is a different estimate of the same
#' covariance, not a better one: it remains approximately valid when the variance function or the
#' correlation within the clusters is misspecified, as long as the mean curve is right and the clusters
#' are independent, but it is more variable than the model-based covariance, and too small with few
#' clusters. With fewer than about 30-50 clusters it should be read with caution even with the
#' small-sample adjustment. The fixed effects of a model with random effects are the curve of a typical
#' individual; a misspecified random effect distribution can change these estimates themselves, which
#' the sandwich covariance does not correct.
#'
#' The clusters must contain whole groups of every random effect term and whole series of the
#' correlation structure, which makes them independent under the model. By default the clusters are the
#' groups of the random effect term (or the series of the correlation structure) that all others are
#' nested in, e.g. the plots for random effects of plants within plots; without random effects and
#' correlation structure each observation is a cluster, which gives a covariance robust to a misspecified
#' variance function only (heteroscedasticity-consistent). Without random effects, the scores of the
#' observations are the gradients of their contributions to the log-likelihood, by automatic
#' differentiation, summed within the clusters. With random effects, the score of a cluster is the
#' gradient of the Laplace approximation of its marginal log-likelihood, the likelihood of the fit with
#' the observations of all other clusters left out (the random effects of their groups only have their
#' normal density, which integrates to one); this needs one Laplace approximation for each cluster, of
#' the observations of the cluster only.
#'
#' The bread is the inverse of the observed Hessian, as for all families and for random effects; for
#' gaussian fits \code{sandwich::vcovCL} of the corresponding \code{nls} fit uses the Gauss-Newton
#' approximation of the Hessian instead, which gives slightly different standard errors with the same scores.
#'
#' With adjust="HC1" (default) the covariance is multiplied by G/(G - 1) (n - 1)/(n - p) for G clusters, n
#' observations with positive weights and p estimated parameters, as type="HC1" of
#' \code{sandwich::vcovCL}; "HC0" has no adjustment. The tests and intervals of a fit with the sandwich
#' covariance are z tests and normal intervals, also for gaussian models without random effects that
#' otherwise use t quantiles (\code{\link{df.residual.gcTMB}} is unchanged). The covariance includes all
#' estimated parameters, also the variance parameters, as \code{vcov}.
#'
#' The fit with the sandwich covariance prints the covariance, the clusters and their number in
#' \code{summary}; \code{setvcov(fit, "model")} gives the fit with the model-based covariance back.
#' \code{\link{update.gcTMB}} and \code{\link{refit}} return fits with the model-based covariance.
#'
#' @param object A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param type Character string. "sandwich" (default) for the sandwich covariance, "model" for the
#'   model-based covariance, the inverse Hessian.
#' @param cluster The clusters for type="sandwich": a one-sided formula, e.g. \code{~ Plot_ID},
#'   evaluated in the data of the fit, or a vector with an entry for each observation of the fit (the
#'   rows of the data without missing values). NULL (default) for the default clusters, see Details.
#' @param adjust Character string. The small-sample adjustment for type="sandwich": "HC1" (default) or
#'   "HC0" (none), see Details.
#'
#' @return The gcTMB object with the covariance of its estimates replaced. Its component \code{vcovinfo}
#'   describes the sandwich covariance (NULL for the model-based covariance), with the matrix of scores,
#'   a row for each cluster and a column for each estimated parameter, as \code{scores}.
#'
#' @references Zeileis, A., Koell, S. and Graham, N. (2020). Various versatile variances: an
#'   object-oriented implementation of clustered covariances in R. Journal of Statistical Software
#'   95(1), 1-36.
#'
#' @examples
#' fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
#' # each observation a cluster: robust to a misspecified variance function
#' fs <- setvcov(fit)
#' summary(fs)
#' cbind(model=sqrt(diag(vcov(fit))), sandwich=sqrt(diag(vcov(fs))))
#' # clustered by plant: also robust to correlation within the plants
#' summary(setvcov(fit, cluster=~ Plant_ID))
#' \donttest{
#' # random effects of the plants: the plants are the default clusters
#' fr <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
#' frs <- setvcov(fr)
#' summary(frs)
#' timeto(frs, 50)
#' }
#' @export
setvcov <- function(object, type=c("sandwich", "model"), cluster=NULL, adjust=c("HC1", "HC0")){
  if (!inherits(object, "gcTMB")) stop("object must be a gcTMB fit.")
  type <- match.arg(type)
  adjust <- match.arg(adjust)
  # the model-based covariance of the fit, kept to give it back
  model <- if (!is.null(object$vcovinfo)) object$vcovinfo$model else list(sdrl=object$sdrl, ssdrl=object$ssdrl)
  if (type == "model"){
    if (!is.null(cluster)) warning("cluster is not used for type=\"model\".", call.=FALSE)
    object$sdrl <- model$sdrl
    object$ssdrl <- model$ssdrl
    object$vcovinfo <- NULL
    return(object)
  }
  if (isTRUE(object$modified)) stop("the sandwich covariance is not available for a model with parameters set by update().")
  if (!is.null(object$fiterror)) stop("the sandwich covariance is not available for a fit that failed.")
  if (inherits(model$sdrl, "nosdreport")) stop("the sandwich covariance needs the Hessian of the fit, which is not computed with control sdreport=FALSE.")
  if (!isTRUE(model$sdrl$pdHess)) stop("the Hessian of the fit is not positive definite; check the convergence of the fit (converged()).")
  cl <- scoreclusters(object, cluster)
  S <- clusterscores(object, cl$cluster)
  G <- nrow(S)
  p <- ncol(S)
  if (G <= p) stop("the sandwich covariance needs more clusters (", G, ") than estimated parameters (", p, ").")
  V <- model$sdrl$cov.fixed
  vc <- V %*% crossprod(S) %*% V
  if (adjust == "HC1"){
    n <- sum(object$obj$env$data$w > 0)
    vc <- vc * G/(G - 1) * (n - 1)/(n - p)
  }
  vc <- (vc + t(vc))/2
  dimnames(vc) <- dimnames(V)
  H <- tryCatch(solve(vc), error=function(e) NULL)
  if (is.null(H)) stop("the sandwich covariance is singular; use other clusters.")
  # the standard errors of the reported quantities (e.g. sigma, rho) by the delta method with the sandwich covariance
  sdr <- suppressWarnings(sdreport(object$obj, par.fixed=object$opt$par, hessian.fixed=H))
  sdr$cov.fixed <- vc
  colnames(S) <- names(coef(object))
  object$sdrl <- sdr
  object$ssdrl <- suppressWarnings(summary(sdr))
  object$vcovinfo <- list(type="sandwich", adjust=adjust, cluster=cl$label, nclusters=G, scores=S, model=model)
  object
}

# the sandwich covariance of a fit: its description, NULL for the model-based covariance
issandwich <- function(object) identical(object$vcovinfo$type, "sandwich")

# the model-based covariance of the estimated parameters (the inverse Hessian), also of a fit with the
# sandwich covariance
modelcov <- function(object) if (issandwich(object)) object$vcovinfo$model$sdrl$cov.fixed else object$sdrl$cov.fixed

# residual degrees of freedom of the Wald tests and intervals: those of small-sample inference, none
# (normal quantiles) with the sandwich covariance
waldrdf <- function(object) if (issandwich(object)) NULL else object$rdf

# description of the covariance of a fit with the sandwich covariance, for print and summary
vcovtext <- function(info){
  if (is.null(info)) return(NULL)
  paste0("Covariance of the estimates: sandwich (", info$adjust, "), clusters: ", info$cluster,
         " (", info$nclusters, "); z tests and normal intervals.")
}

# clusters of the observations of a fit and their description: from cluster (a formula or a vector), or
# by default the coarsest of the factors that must be nested in them (random effect groups, series of
# the correlation structure), or the observations
scoreclusters <- function(object, cluster=NULL){
  n <- length(object$obj$env$data$y)
  nested <- nestedfactors(object)
  if (is.null(cluster)){
    if (length(nested) == 0) return(list(cluster=factor(seq_len(n)), label="the observations"))
    top <- Filter(function(f) all(vapply(nested, function(g) isnested(g, f), logical(1))), nested)
    if (length(top) == 0) stop("the random effect groups (or the series of the correlation structure) are not nested in one another; give the clusters in cluster.")
    k <- which.min(vapply(top, nlevels, integer(1)))
    return(list(cluster=top[[k]], label=sub("^(groups|series) of ", "", names(top)[k])))
  }
  if (inherits(cluster, "formula")){
    if (length(cluster) != 2) stop("cluster must be a one-sided formula, e.g. ~ Plot_ID, or a vector.")
    cv <- tryCatch(eval(cluster[[2]], object$data, environment(cluster)), error=function(e) NULL)
    if (is.null(cv) || length(cv) != n) stop("the variables of cluster must be in the data of the fit.")
    label <- deparse1(cluster[[2]])
  } else {
    if (length(cluster) != n) stop("cluster must have an entry for each of the ", n, " observations of the fit.")
    cv <- cluster
    label <- "given"
  }
  if (anyNA(cv)) stop("cluster has missing values.")
  cl <- droplevels(factor(cv))
  for (nm in names(nested)){
    if (!isnested(nested[[nm]], cl)) stop("the ", nm, " must be nested in the clusters.")
  }
  list(cluster=cl, label=label)
}

# factors of the observations that must be nested in the clusters: the groups of the random effect
# terms and the series of the correlation structure
nestedfactors <- function(object){
  f <- list()
  for (t in seq_along(object$reterms)){
    f[[paste("groups of", object$reterms[[t]]$group)]] <- factor(obsgroups(object, t))
  }
  s <- corseries(object)
  if (!is.null(s)){
    grp <- corform(object$correlation)$group
    f[[if (is.null(grp)) "series of the correlation structure" else paste("series of", deparse1(grp))]] <- s
  }
  f
}

# series of the correlation structure of a fit, from its TMB data: the chains of previous observations
# (in time) or the groups of a spatial structure; NULL without correlation structure. Observations with
# weight zero are series of their own.
corseries <- function(object){
  dat <- object$obj$env$data
  if (is.null(object$correlation) || dat$cortype == 0) return(NULL)
  n <- length(dat$y)
  s <- rep(NA_integer_, n)
  ord <- dat$corord + 1L
  if (dat$cortype >= 3){
    off <- 0
    for (g in seq_along(dat$corgsize)){
      s[ord[off + seq_len(dat$corgsize[g])]] <- g
      off <- off + dat$corgsize[g]
    }
  } else {
    # each observation after its previous one in corord
    k <- 0L
    for (i in ord){
      p <- dat$corprev[i]
      if (p < 0){
        k <- k + 1L
        s[i] <- k
      } else {
        s[i] <- s[p + 1L]
      }
    }
  }
  i0 <- which(is.na(s))
  s[i0] <- max(c(0L, s), na.rm=TRUE) + seq_along(i0)
  factor(s)
}

# whether factor g is nested in factor f: each level of g within one level of f
isnested <- function(g, f) all(tapply(as.integer(f), g, function(v) length(unique(v)) == 1))

# scores of the clusters cl of a fit: the gradients of their contributions to the log-likelihood at the
# estimates, a row for each cluster with an observation of positive weight and a column for each
# estimated parameter
clusterscores <- function(object, cl){
  env <- object$obj$env
  dat <- env$data
  keep <- tapply(dat$w, cl, function(v) any(v > 0))
  if (is.null(env$random)){
    # the contributions of the observations to the negative log-likelihood and their Jacobian
    dat$scores <- 1
    sobj <- MakeADFun(dat, env$parList(object$opt$par), map=env$map, ADreport=TRUE, DLL=env$DLL, silent=TRUE)
    idx <- sobj$env$ADreportIndex()$nlli
    J <- sobj$gr(object$opt$par)[idx, , drop=FALSE]
    total <- sum(sobj$fn(object$opt$par)[idx])
    S <- -rowsum(J, cl, reorder=TRUE)
  } else {
    # the Laplace approximation of the marginal likelihood of each cluster: the model of its observations
    # and the random effects of their groups only (those of the other groups only have their normal
    # density, which integrates to one)
    par <- env$last.par.best
    par[-env$random] <- object$opt$par
    par[env$random] <- object$sdrl$par.random
    pl <- env$parList(object$opt$par, par)
    res <- lapply(levels(cl)[keep], function(g){
      sub <- subsetre(subsetdata(dat, which(cl == g)), pl)
      cobj <- MakeADFun(sub$data, sub$parameters, map=env$map, random="u", DLL=env$DLL, silent=TRUE)
      list(nll=cobj$fn(object$opt$par), gr=as.vector(cobj$gr(object$opt$par)))
    })
    total <- sum(vapply(res, function(r) r$nll, numeric(1)))
    S <- -do.call(rbind, lapply(res, function(r) r$gr))
    rownames(S) <- levels(cl)[keep]
  }
  if (!isTRUE(all.equal(total, object$opt$objective, tolerance=1e-6))){
    warning("the negative log-likelihoods of the clusters sum to ", signif(total, 8), ", not to that of the fit, ",
            signif(object$opt$objective, 8), "; check that the random effect groups are nested in the clusters.", call.=FALSE)
  }
  S[rownames(S) %in% names(keep)[keep], , drop=FALSE]
}

# the TMB data of the observations I (indices into the data) of a fit, for the likelihood of a cluster:
# the series of the correlation structure must be within I
subsetdata <- function(dat, I){
  n <- length(dat$y)
  I <- sort(I)
  newidx <- function(old) ifelse(old >= 0, match(old + 1L, I) - 1L, -1L)
  for (nm in c("y", "x", "w", "bn", "cordt", "corlag")) dat[[nm]] <- dat[[nm]][I]
  for (nm in c(paste0("X", 1:5), "varcov", "varstr")) dat[[nm]] <- dat[[nm]][I, , drop=FALSE]
  dat$Z <- methods::as(dat$Z[I, , drop=FALSE], "TsparseMatrix")
  dat$corprev <- as.numeric(newidx(dat$corprev[I]))
  ord <- dat$corord
  if (length(dat$corgsize) > 0){
    # spatial structures: the groups of observations in I, then the other observations in I
    off <- 0
    doff <- 0
    gs <- integer(0)
    keepord <- integer(0)
    dist <- numeric(0)
    for (g in seq_along(dat$corgsize)){
      m <- dat$corgsize[g]
      ig <- ord[off + seq_len(m)]
      if ((ig[1] + 1L) %in% I){
        gs <- c(gs, m)
        keepord <- c(keepord, ig)
        dist <- c(dist, dat$cordist[doff + seq_len(m*m)])
      }
      off <- off + m
      doff <- doff + m*m
    }
    rest <- ord[seq_along(ord) > off]
    keepord <- c(keepord, rest[(rest + 1L) %in% I])
    dat$corgsize <- as.numeric(gs)
    dat$cordist <- dist
    dat$corord <- as.numeric(newidx(keepord))
  } else {
    dat$corord <- as.numeric(newidx(ord[(ord + 1L) %in% I]))
  }
  dat
}

# the TMB data dat (of the observations of a cluster, from subsetdata) and parameters pl with only the
# random effects of the levels in the rows of dat: the columns of their levels in each design block of Z
subsetre <- function(dat, pl){
  Z <- methods::as(dat$Z, "CsparseMatrix")
  used <- Matrix::colSums(abs(Z)) > 0
  nt <- length(dat$tnp)
  newz <- list()
  newstart <- integer(0)
  oldstart <- integer(0)
  newtzb <- dat$tzb
  newtnl <- dat$tnl
  newu <- numeric(0)
  col <- 0L
  uoff <- 0L
  poff <- 0L
  for (t in seq_len(nt)){
    np <- dat$tnp[t]
    nl <- dat$tnl[t]
    idx <- poff + seq_len(np)
    starts <- dat$tzb[idx]
    # the levels of the term with an observation in the cluster, in any of its design blocks
    lev <- which(Reduce(`|`, lapply(unique(starts), function(s0) used[s0 + seq_len(nl)])))
    if (length(lev) == 0) lev <- 1L
    for (k in seq_len(np)){
      s0 <- starts[k]
      j <- match(s0, oldstart)
      if (is.na(j)){
        newz[[length(newz) + 1]] <- Z[, s0 + lev, drop=FALSE]
        oldstart <- c(oldstart, s0)
        newstart <- c(newstart, col)
        col <- col + length(lev)
        j <- length(oldstart)
      }
      newtzb[poff + k] <- newstart[j]
    }
    U <- matrix(pl$u[uoff + seq_len(nl*np)], nl, np)
    newu <- c(newu, as.vector(U[lev, , drop=FALSE]))
    newtnl[t] <- length(lev)
    uoff <- uoff + nl*np
    poff <- poff + np
  }
  dat$Z <- methods::as(do.call(cbind, newz), "TsparseMatrix")
  dat$Zp <- methods::as(Matrix::Matrix(0, 0, ncol(dat$Z), sparse=TRUE), "TsparseMatrix")
  dat$tzb <- as.numeric(newtzb)
  dat$tnl <- as.numeric(newtnl)
  pl$u <- newu
  list(data=dat, parameters=pl)
}
