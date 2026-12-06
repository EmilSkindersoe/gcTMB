#' Tests of the differences of a parameter between growth curves
#'
#' Compares a parameter of the population curves (random effects at zero) between the rows of
#' \code{newdata}, e.g. the treatment levels: every row against a reference row
#' (\code{contrasts="dunnett"}, the default), or every pair of rows (\code{contrasts="tukey"}), with
#' the tests adjusted for the number of comparisons; the summary of the fit
#' (\code{\link{summary.gcTMB}}) gives unadjusted tests of the coefficients. For each
#' comparison it gives the
#' difference of the parameter on the scale of its link, its standard error from the covariance of the
#' fixed effects, a Wald test of no difference, and a confidence interval. With \code{b1type="rate"} in
#' \code{\link{gcTMB}}, b1 is the maximum growth rate, and \code{partest(fit, newdata, "b1")} compares
#' the maximum growth rates.
#'
#' The tests use t quantiles with small-sample inference (\code{\link{gcTMBcontrol}}), and normal
#' quantiles otherwise. The contrasts and the adjustment for the number of comparisons are separate
#' choices, as in the multcomp package (Hothorn, Bretz and Westfall, 2008): the contrasts say which
#' differences are tested, and the adjustment how their p-values and confidence intervals account for
#' the number of them.
#'
#' By default (\code{adjust="single-step"}), the p-values and the confidence intervals are adjusted by
#' the single-step method, the default adjustment of \code{summary.glht} in multcomp: they use the
#' distribution of the largest absolute test statistic of all the comparisons, given the correlations
#' of the differences, so that the intervals cover all the differences simultaneously with probability
#' \code{level}. For the comparisons with a reference, this is Dunnett's test, and for all the pairs,
#' Tukey's honestly significant differences, both generalised to any covariance of the estimates. Dunnett's
#' test controls the familywise error rate of the comparisons with the reference only, so its critical
#' value is smaller than Tukey's for the same rows. The distribution is simulated, with \code{nsim}
#' draws, which gives the adjusted p-values to about 0.002 for the default; the simulation has its own
#' seed and leaves the random number generator as it was. The other methods of \code{\link{p.adjust}},
#' e.g. "holm", adjust the p-values only, and the confidence intervals are then not adjusted; "none"
#' gives the unadjusted Wald tests.
#'
#' For a parameter with the log link, the differences are log ratios, and the ratios with their
#' confidence limits are given as well. Whether all the curves have the same value of the parameter
#' is tested by a likelihood ratio test of the models with and without the covariates of the
#' parameter, see \code{\link{anova.gcTMB}}. With treatment contrasts in fform and the levels in
#' newdata in the order of the factor, the differences to the first level are the coefficients of the
#' parameter in the summary of the fit, and \code{adjust="none"} gives their unadjusted tests of the
#' summary.
#'
#' \code{partest} also compares the estimates of \code{\link{timeto}} and \code{\link{maxrate}}
#' between their curves: the times to reach each level, or the time, value and fraction of the
#' asymptote at the maximum growth rate, as differences on their own scale, or as ratios with
#' \code{ratio=TRUE}. The comparisons are made within each level (timeto) or quantity (maxrate),
#' each with its own adjustment for the number of comparisons, as the \code{by} groups of emmeans. The
#' standard errors are those of the estimates: for the curves of new groups of a model with random
#' effects (\code{random=TRUE} in timeto and maxrate), the variance of the random effects is left out,
#' as the curves differ by the covariates only. These
#' comparisons are exploratory: with \code{b1type="rate"} in \code{\link{gcTMB}}, the maximum growth rate
#' is a parameter of the model, with likelihood ratio tests in \code{\link{anova.gcTMB}}, random effects
#' and covariates of its own, and profile intervals.
#'
#' Without \code{newdata}, the curves are those of every combination of the levels of the categorical
#' covariates of \code{parm}, with its numeric covariates at their means, as the default of
#' \code{\link{timeto}}; the other covariates of fform do not change the parameter.
#'
#' With \code{by}, the curves are grouped by the values of these covariates, and the curves are
#' compared within each group only, by the covariates that differ between them, as the \code{by}
#' groups of emmeans: e.g. with \code{by="Soil"}, the genotypes on each soil. Each group is a family of
#' its own for the adjustment, as in emmeans, and a part of the printed table; for timetoTMB,
#' maxrateTMB and aucTMB objects, within each level, quantity or interval. Without \code{newdata}, the covariates of
#' \code{by} vary in the curves of a gcTMB object even if they do not change \code{parm}; for timetoTMB,
#' maxrateTMB and aucTMB objects, they must be covariates of the curves, from their \code{newdata} or its
#' default. When the differences are the same in every group, e.g. the genotype differences of b1 on
#' each soil without an interaction of genotype and soil on b1, a note below the table says so. The
#' differences of times and rates can differ between groups without an interaction, as they depend
#' on the parameters nonlinearly.
#'
#' With \code{average}, the curves are first averaged over the covariates it names, with equal weights
#' (each combination of their levels counts the same, however many observations it has), as the
#' marginal means of emmeans: e.g. the asymptote of each genotype averaged over the soils and
#' treatments. The comparisons are then of these marginal means, and the printed result shows the
#' means first, with unadjusted confidence limits. For a gcTMB object the parameter is linear in the
#' coefficients on the scale of its link, so the mean is the parameter of the averaged design (on the
#' log scale for the log link, a geometric mean on the original scale), exactly. For timetoTMB,
#' maxrateTMB and aucTMB objects the estimates (times, rates or areas) are averaged, within each level, quantity or interval, and
#' the covariance of the averages is A V A', with A the weights and V the covariance of the estimates;
#' the average is linear in the estimates, so this adds no approximation to their delta method. With
#' interactions, the marginal means average differences that change between the levels averaged over,
#' and should be read with them. Without newdata, the covariates of \code{average} vary in the curves of
#' a gcTMB object; for timetoTMB, maxrateTMB and aucTMB objects they must be covariates of the curves.
#' \code{average} and \code{by} can be combined, e.g. the genotypes on each soil, averaged over the
#' treatments.
#'
#' A named numeric vector as \code{parm} tests a linear combination: the weights of the coefficients
#' of a gcTMB object, named as in \code{coef}, e.g.
#' \code{parm=c("b1:SoilSandy"=1, "b1:TreatmentNotIrrigated"=-1)} tests whether the effects of sandy
#' soil and of no irrigation on b1 are equal; or the weights of the estimates of a timetoTMB,
#' maxrateTMB or aucTMB object, named as in its \code{coef} (on the log scale with \code{ratio=TRUE}). A list of
#' such vectors tests several combinations, adjusted for their number (single-step by their joint
#' distribution, or by \code{p.adjust}); the names of the list name them. \code{contrasts}, \code{ref}
#' and \code{by} are then not used. With the log link of all the weighted coefficients, the exponentiated
#' combination (a ratio for weights of 1 and -1) is given as well.
#'
#' The printed table can be written as a LaTeX table by \code{toLatex}, with the rules of the booktabs
#' package. A table wider than the text, estimated from the number of characters of its columns, is
#' set as a \code{sidewaystable} of the rotating package, turned by 90 degrees on its page.
#'
#' @param x A gcTMB object, the result of \code{\link{gcTMB}}; a timetoTMB, maxrateTMB or aucTMB object,
#'   the result of \code{\link{timeto}}, \code{\link{maxrate}} or \code{\link{auc}}; or for print, a partestTMB object.
#' @param newdata Data frame or NULL. The values of the covariates in fform, one row for each curve to
#'   compare; the rows are named as in \code{\link{timeto}}. NULL (default) for every combination of the
#'   levels of the categorical covariates of \code{parm}, see Details. For a timetoTMB, maxrateTMB or
#'   aucTMB object, the curves to compare instead of those of the object: the times, rates or areas are
#'   computed again for the rows of newdata, with the levels (intervals) and the other settings of the object (e.g.
#'   \code{random}, \code{type}); NULL (default) for the curves of the object.
#' @param parm Character string. For a gcTMB object, the parameter to compare, "b1" to "b5". For a timetoTMB
#'   object, the levels to compare, e.g. \code{50} or \code{"50\%"} (or \code{"y=10"} for absolute
#'   levels), for a maxrateTMB object the quantities, "tmax", "rate" or "fraction", and for an aucTMB
#'   object the intervals, e.g. \code{"[0,60]"}; NULL (default)
#'   for all of them. For a gcTMB object, several parameters, e.g. \code{c("b1", "b2")}, or NULL for all
#'   the parameters with covariates in fform, are compared in a part of the table each, every one with
#'   its own adjustment for the number of comparisons. Alternatively, a named numeric vector of
#'   weights, or a list of them, for tests of linear combinations, see Details.
#' @param contrasts Character string. The comparisons: "dunnett" (default) for each curve against the
#'   reference curve \code{ref}, or "tukey" for all the pairs of curves
#' @param ref Integer or character string. The reference curve for \code{contrasts="dunnett"}: its
#'   position, or its name as in the row names of the result; the first curve by default. Not used for
#'   \code{contrasts="tukey"}
#' @param adjust Character string. Adjustment for the number of comparisons: "single-step" (default)
#'   for the single-step adjustment of the p-values and simultaneous confidence intervals (Tukey's or
#'   Dunnett's method, by \code{contrasts}), a method of
#'   \code{\link{p.adjust}} for adjusted p-values only, e.g. "holm", or "none"
#' @param level Numeric between 0 and 1. The level of the confidence intervals
#' @param nsim Integer. Number of simulations of the largest absolute test statistic for
#'   \code{adjust="single-step"}
#' @param ratio Logical. For timetoTMB, maxrateTMB and aucTMB objects: if TRUE, the differences of the logs of
#'   the estimates, with the ratios and their confidence limits; the estimates must be positive.
#'   FALSE (default) for the differences on the scale of the estimates.
#' @param by Character vector or NULL. Covariates whose groups the comparisons are made within, e.g.
#'   \code{by=c("Treatment", "Soil")} to compare the genotypes within each combination of treatment
#'   and soil, with a part of the table for each group, see Details. NULL (default) for no groups.
#' @param average Character vector or NULL. Covariates to average over, with equal weights: the
#'   curves are compared by their marginal means, e.g. \code{average=c("Soil", "Treatment")} to
#'   compare the genotypes on average over the soils and treatments, see Details. NULL (default) for no
#'   averaging.
#' @param ... Not used by partest. For print with \code{latex=TRUE}, the arguments of \code{\link{toLatex.partestTMB}}.
#'
#' @return A data frame of class partestTMB with a row for each comparison, named "a - b" (preceded
#'   by the level, quantity or interval for timetoTMB, maxrateTMB and aucTMB objects, e.g. "rate: a - b"): the
#'   estimated difference a - b, its standard error, the test statistic, the p-value and the
#'   confidence limits, with the ratio and its limits for the log link or \code{ratio=TRUE}.
#' @references Dunnett, C. W. (1955). A multiple comparison procedure for comparing several treatments
#'   with a control. Journal of the American Statistical Association 50, 1096-1121.
#'
#'   Hothorn, T., Bretz, F. and Westfall, P. (2008). Simultaneous inference in general parametric
#'   models. Biometrical Journal 50, 346-363.
#' @seealso \code{\link{toLatex.partestTMB}} for a LaTeX table of the comparisons
#' @examples
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' # b1 as the maximum growth rate, on the log scale: differences of log rates
#' fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25, b1type="rate", link=c(b1="log"))
#' # each treatment against the first level, by Dunnett's method
#' partest(fit, parm="b1")
#' # all the pairs, by Tukey's method, for the curves given in newdata
#' nd <- data.frame(trt=levels(FabaHeights25$trt))
#' partest(fit, newdata=nd, parm="b1", contrasts="tukey")
#'
#' # the times to 50% and 90% of the asymptote, and the maximum growth rates, as ratios
#' fit2 <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
#' partest(timeto(fit2, level=c(50, 90)))
#' pr <- partest(maxrate(fit2), parm="rate", ratio=TRUE)
#' pr
#' # as a LaTeX table
#' print(pr, latex=TRUE, caption="Maximum growth rates of the treatments.")
#' @export
partest <- function(x, ...) UseMethod("partest")

#' @rdname partest
#' @export
partest.gcTMB <- function(x, newdata=NULL, parm="b1", contrasts=c("dunnett", "tukey"), ref=1, adjust="single-step", level=0.95, nsim=1e5, by=NULL, average=NULL, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "partest")
  k <- match(parm, paste("b", 1:5, sep=""))
  # linear combinations of the coefficients, given by their weights
  if (islincomb(parm)){
    free <- which(!x$fix)
    pv <- x$start
    pv[free] <- x$sdrl$par.fixed[seq_along(free)]
    V <- matrix(0, length(pv), length(pv))
    V[free, free] <- fixedcov(x)[seq_along(free), seq_along(free)]
    npi <- rep(1:5, vapply(x$Xs, ncol, integer(1)))
    clink <- vapply(npi, function(p) x$link[[paste("b", p, sep="")]], character(1))
    return(partestlincomb(pv, V, x$coefnames, parm, adjust, level, nsim, x, what="the coefficients", links=clink))
  }
  # several parameters, or NULL for all those with covariates in fform: the comparisons of each in a
  # part of the table
  if (is.null(parm) || length(parm) > 1){
    npi <- rep(1:5, vapply(x$Xs, ncol, integer(1)))
    withcov <- paste("b", which(vapply(1:5, function(i) any(colnames(x$Xs[[i]]) != "(Intercept)") && any(!x$fix[npi == i]), logical(1))), sep="")
    all <- is.null(parm)
    if (all) parm <- withcov
    bad <- setdiff(parm, paste("b", 1:5, sep=""))
    if (length(bad) > 0 || !is.character(parm)) stop("parm must be among b1, b2, b3, b4 and b5, or named weights of the coefficients (see Details).")
    if (length(parm) == 0) stop("no parameter has covariates in fform: there are no curves to compare.")
    parts <- lapply(parm, function(p){
      r <- tryCatch(partest.gcTMB(x, newdata=newdata, parm=p, contrasts=contrasts, ref=ref, adjust=adjust, level=level, nsim=nsim, by=by, average=average),
                    error=function(e) if (all) NULL else stop(e))
      r
    })
    parts <- Filter(Negate(is.null), parts)
    if (length(parts) == 0) stop("no parameter differs between the curves: there is nothing to compare.")
    if (length(parts) == 1) return(parts[[1]])
    return(partestmerge(parts, x))
  }
  if (is.na(k)) stop("parm must be one of b1, b2, b3, b4 and b5, or named weights of the coefficients (see Details).")
  contrasts <- match.arg(contrasts)
  adjust <- partestadjust(adjust)
  if (!is.null(average) && !is.character(average)) stop("average must be the names of covariates.")
  if (is.null(newdata)){
    # the covariates of by and average vary in the curves too
    newdata <- newdatagrid(x, parm=k, by=c(by, average))
    if (is.null(newdata)) stop(parm, " has no covariates in fform: there are no curves to compare. Give them in newdata.")
  }
  # the linear function of the coefficients for each row, named as the curves of timeto
  L <- newdatacurves(x, newdata, groups=FALSE)
  cn <- names(L)
  Lk <- t(vapply(L, function(Li) Li[k, ], numeric(ncol(L[[1]]))))
  # marginal means: the rows averaged over the covariates of average, with equal weights
  if (!is.null(average)){
    av <- averagerows(newdata, average)
    Lk <- av$A %*% Lk
    newdata <- av$cd
    cn <- av$labels
  }
  nc <- length(cn)
  if (nc < 2) stop(if (is.null(average)) "newdata must have at least two rows to compare." else "after averaging there are fewer than two curves to compare.")
  free <- which(!x$fix)
  if (all(Lk[, free, drop=FALSE] == 0)) stop(parm, " has no estimated coefficients.")
  if (is.null(by) && all(pairmatrix(contrastpairs(cn, contrasts, ref), nc) %*% Lk == 0))
    stop(parm, " is the same for all rows of newdata: it has no covariates that differ between them.")
  pv <- x$start
  nb <- length(free)
  pv[free] <- x$sdrl$par.fixed[seq_len(nb)]
  vc <- fixedcov(x)[seq_len(nb), seq_len(nb), drop=FALSE]
  e <- as.vector(Lk %*% pv)
  V <- Lk[, free, drop=FALSE] %*% vc %*% t(Lk[, free, drop=FALSE])
  ch <- partestby(newdata, cn, by, x)
  lnk <- x$link[[parm]]
  res <- partestchunks(e, V, ch$cnames, ch$key, ch$header, contrasts, ref, adjust, level, nsim, waldrdf(x),
                       logscale=FALSE, ratio=identical(lnk, "log"))
  out <- partestresult(res$table, x, what=paste(parm, " (", parmmeaning(x, k), ")", sep=""), parm=parm, meaning=parmmeaning(x, k),
                       link=lnk, contrasts=contrasts, adjust=adjust, level=level, critical=res$critical,
                       by=if (is.null(by)) NULL else res$key, byheader=res$header, byname=if (!is.null(by)) "group", repeated=res$repeated,
                       bynames=by, compared=ch$compared)
  if (!is.null(average)) out <- addmeans(out, e, V, cn, rep("", nc), average, x, level, ratio=identical(lnk, "log"))
  out
}

# the averaging matrix of the rows of cd over the covariates in average, with equal weights: a row for
# each combination of the other covariates (A), their values (cd) and the names of these curves from
# the covariates that vary between them (labels); extra: a further key that the rows are grouped by
# (the level or quantity of timeto and maxrate)
averagerows <- function(cd, average, extra=NULL){
  bad <- setdiff(average, names(cd))
  if (length(bad) > 0) stop("average must be among the covariates of the curves: ", paste(names(cd), collapse=", "), "; not ", paste(bad, collapse=", "), ".")
  keep <- setdiff(names(cd), average)
  key <- do.call(paste, c(if (!is.null(extra)) list(extra), lapply(keep, function(v) as.character(cd[[v]])), list(sep="\r")))
  if (length(key) == 0 || (length(keep) == 0 && is.null(extra))) key <- rep("", nrow(cd))
  groups <- unique(key)
  A <- t(vapply(groups, function(g){ w <- as.numeric(key == g); w/sum(w) }, numeric(nrow(cd))))
  first <- match(groups, key)
  cdn <- cd[first, keep, drop=FALSE]
  rownames(cdn) <- NULL
  varying <- keep[vapply(keep, function(v) length(unique(cdn[[v]])) > 1, logical(1))]
  fmt <- function(v) if (is.numeric(v)) format(signif(v, 4), trim=TRUE) else as.character(v)
  labels <- if (length(varying) > 0) do.call(paste, c(lapply(varying, function(v) paste(v, fmt(cdn[[v]]), sep="=")), sep=",")) else
    rep("all", length(groups))
  list(A=matrix(A, nrow=length(groups)), cd=cdn, labels=labels, extra=if (!is.null(extra)) extra[first])
}

# the marginal means (e, covariance V) of the curves named cn, in the groups fam (levels or quantities,
# "" for a fit), as the attribute means of a partestTMB object, with unadjusted confidence limits, and
# with ratio the exponentiated means
addmeans <- function(res, e, V, cn, fam, average, fit, level, ratio=FALSE){
  se <- sqrt(pmax(diag(as.matrix(V)), 0))
  z <- zquant(fit, level)
  m <- data.frame(group=fam, curve=cn, mean=e, SE=se, lower=e - z*se, upper=e + z*se, stringsAsFactors=FALSE)
  if (ratio) m[c("exp.mean", "exp.lower", "exp.upper")] <- exp(m[c("mean", "lower", "upper")])
  attr(res, "means") <- m
  attr(res, "averaged") <- average
  res
}

#' @rdname partest
#' @export
partest.timetoTMB <- function(x, newdata=NULL, parm=NULL, contrasts=c("dunnett", "tukey"), ref=1, adjust="single-step", level=0.95, nsim=1e5, ratio=FALSE, by=NULL, average=NULL, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "partest")
  # other curves: the times of the rows of newdata, with the levels and settings of x
  if (!is.null(newdata)){
    lev <- if (!is.null(x$levels)) x$levels else unique(if (identical(x$type, "absolute")) x$q else 100*x$q)
    x <- timeto(x$fit, level=lev, newdata=newdata, random=isTRUE(x$random), type=x$type)
  }
  if (islincomb(parm)) return(partestlincomb(x$estimates, if (is.null(x$cmpvariance)) x$variance else x$cmpvariance, names(x$estimates), parm,
                                             adjust, level, nsim, x$fit, what="the times", logscale=ratio))
  if (is.numeric(parm)) parm <- if (identical(x$type, "absolute")) paste("y=", parm, sep="") else paste(parm, "%", sep="")
  partestestimates(x, x$cmpvariance, names(x$curves), "level", parm, match.arg(contrasts), ref, adjust, level, nsim, ratio, by,
                   what=if (identical(x$type, "absolute")) "the times to reach the responses" else "the times to reach the levels of the asymptote",
                   average=average)
}

#' @rdname partest
#' @export
partest.maxrateTMB <- function(x, newdata=NULL, parm=NULL, contrasts=c("dunnett", "tukey"), ref=1, adjust="single-step", level=0.95, nsim=1e5, ratio=FALSE, by=NULL, average=NULL, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "partest")
  # other curves: the estimates of the rows of newdata, with the settings of x
  if (!is.null(newdata)) x <- maxrate(x$fit, newdata=newdata, random=isTRUE(x$random))
  # the covariance of the estimates alone, without the variance of new groups (random=TRUE)
  V <- if (is.null(x$cmpvariance)) x$variance else x$cmpvariance
  if (islincomb(parm)) return(partestlincomb(x$estimates, V, names(x$estimates), parm, adjust, level, nsim, x$fit,
                                             what="the estimates of maxrate", logscale=ratio))
  partestestimates(x, V, names(x$curves)[x$curve], "quantity", parm, match.arg(contrasts), ref, adjust, level, nsim, ratio, by,
                   what="the time (tmax), value (rate) and fraction of the asymptote (fraction) at the maximum growth rate",
                   average=average)
}

#' @rdname partest
#' @export
partest.aucTMB <- function(x, newdata=NULL, parm=NULL, contrasts=c("dunnett", "tukey"), ref=1, adjust="single-step", level=0.95, nsim=1e5, ratio=FALSE, by=NULL, average=NULL, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "partest")
  # other curves: the areas of the rows of newdata, with the intervals and settings of x
  if (!is.null(newdata)) x <- auc(x$fit, from=x$from, to=x$to, newdata=newdata, random=isTRUE(x$random))
  V <- if (is.null(x$cmpvariance)) x$variance else x$cmpvariance
  if (islincomb(parm)) return(partestlincomb(x$estimates, V, names(x$estimates), parm, adjust, level, nsim, x$fit,
                                             what="the areas under the curves", logscale=ratio))
  partestestimates(x, V, names(x$curves), "interval", parm, match.arg(contrasts), ref, adjust, level, nsim, ratio, by,
                   what="the areas under the curves between the times [from,to]", average=average)
}

# comparisons of the estimates of a timetoTMB or maxrateTMB object between their curves (named cnames,
# one per estimate), within each level or quantity (byname), and within the groups of the covariates by,
# with the covariance V of the estimates
partestestimates <- function(x, V, cnames, byname, parm, contrasts, ref, adjust, level, nsim, ratio, by, what, average=NULL){
  adjust <- partestadjust(adjust)
  fit <- x$fit
  est <- x$estimates
  if (is.null(V)) V <- x$variance
  if (is.null(cnames) || all(cnames == "")) stop("x has a single curve: there are no curves to compare.")
  # the level or quantity of each estimate: its name without the name of the curve
  fam <- ifelse(cnames == "", names(est), substr(names(est), 1, nchar(names(est)) - nchar(cnames) - 1))
  # marginal means: the estimates averaged over the covariates of average, with equal weights, within
  # each level or quantity; the covariance of the averages is A V A'
  if (!is.null(average)){
    if (!is.character(average)) stop("average must be the names of covariates.")
    if (is.null(x$curvedata)) stop("average needs the covariates of the curves: give them in newdata, or leave out curves.")
    av <- averagerows(x$curvedata, average, extra=fam)
    A <- av$A
    A[, is.na(est)] <- 0
    est <- setNames(as.vector(A %*% ifelse(is.na(est), 0, est)), paste(av$extra, av$labels, sep=":"))
    est[rowSums(av$A[, is.na(x$estimates), drop=FALSE]) > 0] <- NA
    V <- A %*% V %*% t(A)
    fam <- av$extra
    cnames <- av$labels
    x <- list(estimates=est, fit=fit, curvedata=av$cd)
  }
  fams <- unique(fam)
  if (!is.null(parm)){
    bad <- setdiff(parm, fams)
    if (length(bad) > 0) stop("parm must be among ", paste(fams, collapse=", "), ": not ", paste(bad, collapse=", "), ".")
    fams <- fams[fams %in% parm]
  }
  id <- which(fam %in% fams)
  if (ratio && any(est[id] <= 0, na.rm=TRUE)) stop("ratio=TRUE needs positive estimates.")
  if (!is.null(by) && is.null(x$curvedata)) stop("by needs the covariates of the curves: give them in newdata of ", if (inherits(x, "timetoTMB")) "timeto" else if (inherits(x, "aucTMB")) "auc" else "maxrate", ", or leave out curves.")
  ch <- partestby(x$curvedata[id, , drop=FALSE], cnames[id], by, fit)
  key <- ifelse(ch$key == "", fam[id], paste(fam[id], ch$key, sep=","))
  header <- ifelse(ch$header == "", paste(byname, "=", fam[id]), paste(byname, " = ", fam[id], ", ", ch$header, sep=""))
  res <- partestchunks(est[id], V[id, id, drop=FALSE], ch$cnames, key, header, contrasts, ref, adjust, level, nsim, waldrdf(fit),
                       logscale=ratio, ratio=ratio, base=fam[id])
  out <- partestresult(res$table, fit, what=what, parm=unique(fam[id]), meaning=NULL, link=if (ratio) "log" else "identity",
                       contrasts=contrasts, adjust=adjust, level=level, critical=res$critical, by=res$key, byheader=res$header,
                       byname=if (is.null(by)) byname else "group", ratio=ratio, repeated=res$repeated, bynames=by, compared=ch$compared)
  if (!is.null(average)) out <- addmeans(out, est[id], V[id, id, drop=FALSE], cnames[id], fam[id], average, fit, level)
  out
}

# the groups of the curves for the covariates by, from the covariate values of the curves (the rows of
# cdat): the key and header of the group of each curve, and the names of the curves within their group
# from the covariates that vary between the curves, other than by. Without by: the names nm, in one
# group (key and header "")
partestby <- function(cdat, nm, by, fit){
  if (is.null(by)) return(list(cnames=nm, key=rep("", length(nm)), header=rep("", length(nm)), compared=NULL))
  if (!is.character(by)) stop("by must be the names of covariates.")
  miss <- setdiff(by, names(cdat))
  if (length(miss) > 0) stop("by must be among the covariates of the curves: ", paste(names(cdat), collapse=", "), "; not ", paste(miss, collapse=", "), ".")
  fmt <- function(v) if (is.numeric(v)) format(signif(v, 4), trim=TRUE) else as.character(v)
  varies <- vapply(names(cdat), function(v) length(unique(cdat[[v]])) > 1, logical(1))
  cmp <- setdiff(names(cdat)[varies], c(by, all.vars(fit$formula[[3]])))
  if (length(cmp) == 0) stop("the curves differ only in ", paste(by, collapse=", "), ": there is nothing to compare within its groups.")
  lab <- function(vars, sep, eq) do.call(paste, c(lapply(vars, function(v) paste(v, fmt(cdat[[v]]), sep=eq)), sep=sep))
  list(cnames=lab(cmp, ",", "="), key=lab(by, ",", "="), header=lab(by, ", ", " = "), compared=cmp)
}

# Wald tests of the differences of the estimates e (covariance V) of the curves named cnames, within the
# groups key (with the headers header): the comparisons within each group, adjusted within it. With
# logscale, the differences of the logs of e; with ratio, the ratios and their limits. Groups with
# the same base (the level or quantity) whose differences are all the same are flagged as repeated
partestchunks <- function(e, V, cnames, key, header, contrasts, ref, adjust, level, nsim, rdf, logscale=FALSE, ratio=FALSE, base=rep("", length(e))){
  if (logscale){
    V <- V / outer(e, e)
    e <- log(e)
  }
  tabs <- list()
  crit <- numeric(0)
  for (g in unique(key)){
    id <- which(key == g)
    if (length(id) < 2) next
    pairs <- contrastpairs(cnames[id], contrasts, ref)
    dt <- difftests(e[id], V[id, id, drop=FALSE], pairmatrix(pairs, length(id)), adjust, level, nsim, rdf)
    tab <- dt$table
    if (ratio) tab[c("ratio", "ratio.lower", "ratio.upper")] <- exp(tab[c("Estimate", "lower", "upper")])
    ct <- paste(cnames[id][pairs[1, ]], "-", cnames[id][pairs[2, ]])
    rownames(tab) <- if (g == "") ct else paste(g, ": ", ct, sep="")
    attr(tab, "key") <- rep(g, nrow(tab))
    attr(tab, "header") <- rep(header[id[1]], nrow(tab))
    attr(tab, "base") <- rep(base[id[1]], nrow(tab))
    tabs[[length(tabs) + 1]] <- tab
    crit[g] <- dt$critical
  }
  if (length(tabs) == 0) stop("there are fewer than two curves in each group: there are no curves to compare.")
  # a single critical value without groups, as before
  if (identical(names(crit), "")) crit <- unname(crit)
  get <- function(a) unlist(lapply(tabs, attr, a), use.names=FALSE)
  # groups of a level or quantity whose comparisons have the same estimates and standard errors
  bs <- get("base")
  rep <- length(unique(get("key"))) > length(unique(bs)) && all(vapply(unique(bs), function(b){
    tb <- tabs[vapply(tabs, function(t) attr(t, "base")[1] == b, logical(1))]
    length(tb) < 2 || all(vapply(tb[-1], function(t) nrow(t) == nrow(tb[[1]]) &&
      isTRUE(all.equal(t[c("Estimate", "Std.Error")], tb[[1]][c("Estimate", "Std.Error")], check.attributes=FALSE, tolerance=1e-8)), logical(1)))
  }, logical(1)))
  list(table=do.call(rbind, tabs), key=get("key"), header=get("header"), critical=crit, repeated=rep)
}

# the comparisons of several parameters of a fit (partestTMB objects of one parameter each) in one table:
# a part for each parameter, or for each parameter and group of by, with the parameter in the names of
# the rows, e.g. "b2: trt=0.3 - trt=0.1"; the ratio columns are NA for parameters without the log link
partestmerge <- function(parts, fit){
  heads <- vapply(parts, function(p) paste(attr(p, "parm"), " (", attr(p, "meaning"), ")", sep=""), character(1))
  rcols <- c("ratio", "ratio.lower", "ratio.upper")
  anyratio <- any(vapply(parts, function(p) "ratio" %in% names(p), logical(1)))
  pieces <- lapply(seq_along(parts), function(i){
    p <- parts[[i]]
    pm <- attr(p, "parm")
    key <- attr(p, "by")
    d <- as.data.frame(p)
    ct <- if (is.null(key)) rownames(d) else substr(rownames(d), nchar(key) + 3, nchar(rownames(d)))
    k2 <- if (is.null(key)) rep(pm, nrow(d)) else paste(pm, key, sep=",")
    h2 <- if (is.null(key)) rep(heads[i], nrow(d)) else paste(heads[i], attr(p, "byheader"), sep=", ")
    if (anyratio && !"ratio" %in% names(d)) d[rcols] <- NA_real_
    rownames(d) <- paste(k2, ": ", ct, sep="")
    crit <- attr(p, "critical")
    names(crit) <- if (is.null(names(crit))) pm else paste(pm, names(crit), sep=",")
    list(d=d, key=k2, header=h2, crit=crit, repeated=isTRUE(attr(p, "repeated")))
  })
  get <- function(a) unlist(lapply(pieces, `[[`, a), use.names=FALSE)
  p1 <- parts[[1]]
  links <- unique(vapply(parts, function(p) attr(p, "link"), character(1)))
  res <- partestresult(do.call(rbind, lapply(pieces, `[[`, "d")), fit,
                       what=paste("the parameters", paste(heads, collapse=", ")), parm=vapply(parts, attr, character(1), "parm"),
                       meaning=NULL, link=if (length(links) == 1) links else "mixed", contrasts=attr(p1, "contrasts"),
                       adjust=attr(p1, "adjust"), level=attr(p1, "level"),
                       critical=unlist(lapply(pieces, `[[`, "crit")), by=get("key"), byheader=get("header"),
                       byname=if (is.null(attr(p1, "bynames"))) "parameter" else "group", bynames=attr(p1, "bynames"),
                       compared=attr(p1, "compared"))
  # the parameters whose differences are the same in every group of by
  attr(res, "repeatedparms") <- vapply(parts, attr, character(1), "parm")[get("repeated")]
  # the marginal means of each parameter
  ms <- lapply(seq_along(parts), function(i){
    m <- attr(parts[[i]], "means")
    if (is.null(m)) return(NULL)
    m$group <- heads[i]
    m
  })
  if (any(!vapply(ms, is.null, logical(1)))){
    cols <- unique(unlist(lapply(ms, names)))
    attr(res, "means") <- do.call(rbind, lapply(Filter(Negate(is.null), ms), function(m){ m[setdiff(cols, names(m))] <- NA; m[cols] }))
    attr(res, "averaged") <- attr(p1, "averaged")
  }
  res
}

# whether parm of partest gives linear combinations: a named numeric vector of weights, or a list of them
islincomb <- function(parm){
  named <- function(w) is.numeric(w) && !is.null(names(w)) && all(names(w) != "")
  named(parm) || (is.list(parm) && length(parm) > 0 && all(vapply(parm, named, logical(1))))
}

# Wald tests of the linear combinations of parm (a named vector of weights, or a list of them) of the
# estimates e (named nm, covariance V), adjusted for their number; with logscale, of the logs of the
# estimates. links: the links of the estimates (for a fit, of its coefficients): with all the weighted
# ones on the log scale, the combinations are also given exponentiated, as ratios
partestlincomb <- function(e, V, nm, parm, adjust, level, nsim, fit, what, logscale=FALSE, links=NULL){
  adjust <- partestadjust(adjust)
  combs <- if (is.list(parm)) parm else list(parm)
  bad <- setdiff(unlist(lapply(combs, names)), nm)
  if (length(bad) > 0) stop("the names of the weights in parm must be among ", paste(nm, collapse=", "), "; not ", paste(bad, collapse=", "), ".")
  W <- t(vapply(combs, function(w){
    out <- setNames(numeric(length(nm)), nm)
    out[names(w)] <- w
    out
  }, numeric(length(nm))))
  used <- colSums(W != 0) > 0
  if (logscale){
    if (any(is.na(e[used])) || any(e[used] <= 0)) stop("ratio=TRUE needs positive estimates.")
    e[used] <- log(e[used])
    V[used, used] <- V[used, used] / outer(exp(e[used]), exp(e[used]))
  }
  dt <- difftests(e, V, W, adjust, level, nsim, waldrdf(fit))
  res <- dt$table
  ratio <- logscale || (!is.null(links) && all(links[used] == "log"))
  if (ratio) res[c("ratio", "ratio.lower", "ratio.upper")] <- exp(res[c("Estimate", "lower", "upper")])
  # the combinations named as given, or by their terms, e.g. "b1:SoilSandy - b1:TreatmentNotIrrigated"
  term <- function(w){
    s <- vapply(seq_along(w), function(i){
      a <- abs(w[[i]])
      sg <- if (i == 1) (if (w[[i]] < 0) "-" else "") else if (w[[i]] < 0) " - " else " + "
      paste(sg, if (a != 1) paste(format(a), "*", sep=""), names(w)[i], sep="")
    }, character(1))
    paste(s, collapse="")
  }
  lab <- names(combs)
  if (is.null(lab)) lab <- rep("", length(combs))
  lab[lab == ""] <- vapply(combs[lab == ""], term, character(1))
  rownames(res) <- make.unique(lab)
  lk <- if (is.null(links)) (if (logscale) "log" else "identity") else if (all(links[used] == "identity")) "identity" else if (all(links[used] == "log")) "log" else "link"
  partestresult(res, fit, what=what, parm=rownames(res), meaning=NULL, link=if (logscale) "log" else lk, contrasts="lincomb",
                adjust=adjust, level=level, critical=dt$critical, by=NULL, ratio=logscale)
}

# the adjustment of partest, with "tukey" for "single-step"
partestadjust <- function(adjust){
  adjust <- match.arg(adjust, c("single-step", "tukey", p.adjust.methods))
  if (adjust == "tukey") "single-step" else adjust
}

# the pairs of curves compared, as the columns of a matrix (first minus second), for the curves named nm
contrastpairs <- function(nm, contrasts, ref){
  nc <- length(nm)
  if (contrasts == "tukey") return(utils::combn(nc, 2))
  r <- if (is.character(ref)) match(ref, nm) else ref
  if (length(ref) != 1 || is.na(r) || !(r %in% seq_len(nc)))
    stop("ref must be the position or the name of a curve: one of ", paste(nm, collapse=", "), ".")
  rbind(setdiff(seq_len(nc), r), r)
}

# matrix of the differences of the pairs of nc estimates
pairmatrix <- function(pairs, nc){
  D <- matrix(0, ncol(pairs), nc)
  D[cbind(seq_len(ncol(pairs)), pairs[1, ])] <- 1
  D[cbind(seq_len(ncol(pairs)), pairs[2, ])] <- -1
  D
}

# Wald tests of the differences D e of the estimates e with covariance V, adjusted for their number;
# differences with a missing estimate are NA. Returns the table and the critical value of the intervals
difftests <- function(e, V, D, adjust, level, nsim, rdf){
  bad <- is.na(e)
  e[bad] <- 0
  V[bad, ] <- 0
  V[, bad] <- 0
  V[is.na(V)] <- 0
  narow <- as.vector(abs(D) %*% bad) > 0
  est <- as.vector(D %*% e)
  Vd <- D %*% V %*% t(D)
  se <- sqrt(pmax(diag(Vd), 0))
  est[narow] <- se[narow] <- NA
  stat <- est/se
  stat[!is.na(se) & se == 0] <- NA
  if (adjust == "single-step"){
    # single-step: the distribution of the largest absolute statistic, with the correlations of the
    # differences
    ok <- which(se > 0)
    p <- rep(NA_real_, length(stat))
    z <- NA_real_
    if (length(ok) > 0){
      mx <- maxabsdraws(stats::cov2cor(Vd[ok, ok, drop=FALSE]), rdf, nsim)
      p[ok] <- vapply(abs(stat[ok]), function(s) mean(mx >= s), numeric(1))
      z <- unname(stats::quantile(mx, level))
    }
  } else {
    p <- stats::p.adjust(if (is.null(rdf)) 2*pnorm(-abs(stat)) else 2*pt(-abs(stat), rdf), adjust)
    z <- if (is.null(rdf)) qnorm((1 + level)/2) else qt((1 + level)/2, rdf)
  }
  res <- data.frame(Estimate=est, Std.Error=se, statistic=stat, p.value=p, lower=est - z*se, upper=est + z*se)
  names(res)[3] <- if (is.null(rdf)) "z value" else "t value"
  list(table=res, critical=z)
}

# the result of partest, with the attributes the print and toLatex methods need
partestresult <- function(res, fit, what, parm, meaning, link, contrasts, adjust, level, critical, by, byname=NULL, ratio=FALSE,
                          byheader=NULL, repeated=FALSE, bynames=NULL, compared=NULL){
  attr(res, "what") <- what
  attr(res, "parm") <- parm
  attr(res, "meaning") <- meaning
  attr(res, "link") <- link
  attr(res, "ratio") <- ratio
  attr(res, "contrasts") <- contrasts
  attr(res, "adjust") <- adjust
  attr(res, "level") <- level
  attr(res, "critical") <- critical
  attr(res, "rdf") <- waldrdf(fit)
  attr(res, "by") <- by
  attr(res, "byname") <- byname
  attr(res, "byheader") <- if (!is.null(by)) byheader
  attr(res, "repeated") <- repeated
  attr(res, "bynames") <- bynames
  attr(res, "compared") <- compared
  class(res) <- c("partestTMB", "data.frame")
  res
}

# nsim draws of the largest absolute value of standard normal statistics with correlation matrix R
# (possibly singular, e.g. all the pairs of three or more groups), or of t statistics on df degrees of
# freedom (df not NULL), with a common scale; by its own seed, leaving the random number generator as it was
maxabsdraws <- function(R, df=NULL, nsim=1e5){
  if (exists(".Random.seed", envir=globalenv(), inherits=FALSE)){
    oldseed <- get(".Random.seed", envir=globalenv(), inherits=FALSE)
    on.exit(assign(".Random.seed", oldseed, envir=globalenv()))
  } else {
    on.exit(if (exists(".Random.seed", envir=globalenv(), inherits=FALSE)) rm(".Random.seed", envir=globalenv()))
  }
  set.seed(1)
  e <- eigen(R, symmetric=TRUE)
  keep <- e$values > 1e-10 * max(e$values)
  A <- e$vectors[, keep, drop=FALSE] %*% diag(sqrt(e$values[keep]), sum(keep))
  Z <- matrix(stats::rnorm(nsim * sum(keep)), nsim) %*% t(A)
  if (!is.null(df)) Z <- Z / sqrt(stats::rchisq(nsim, df) / df)
  apply(abs(Z), 1, max)
}

# meaning of parameter k of a fit, for printing
parmmeaning <- function(x, k){
  if (k == 1) return(if (fitrate(x)) "maximum growth rate" else "asymptote")
  # chapmanrichards and korf: the rate or coefficient b2, the shape b3 and the intercept b4
  if (hasintercept(modelindex(x$model))) return(c(NA, gcmodel(modelindex(x$model))$b2, gcmodel(modelindex(x$model))$b3, "intercept", NA)[k])
  c(NA, "location in time", "scale", "threshold", "asymmetry")[k]
}


# the cells of the table of a partestTMB object, formatted with digits significant digits: a list of
# character data frames, one for each level or quantity (one for a gcTMB object), with the columns
# contrast, estimate, SE, the statistic, p.value and the confidence limits; with ratios, the ratio
# and its confidence limits instead of the limits of the difference
partestcells <- function(x, digits=3, rows=seq_len(nrow(x))){
  d <- as.data.frame(x)
  ratio <- "ratio" %in% names(d)
  sn <- if (is.null(attr(x, "rdf"))) "z.ratio" else "t.ratio"
  fmt <- function(v) ifelse(is.na(v), "NA", format(v, digits=digits, trim=TRUE))
  fmtp <- function(p) ifelse(is.na(p), "NA", ifelse(p < 1e-4, "<.0001", sprintf("%.4f", p)))
  # the contrast without the level or quantity, which heads its block
  by <- attr(x, "by")
  cn <- rownames(d)
  if (!is.null(by)) cn <- substr(cn, nchar(by) + 3, nchar(cn))
  hd <- attr(x, "byheader")
  if (is.null(hd)) hd <- by
  tab <- data.frame(contrast=cn, estimate=fmt(d$Estimate), SE=fmt(d$Std.Error), stat=fmt(d[[3]]), p.value=fmtp(d$p.value),
                    stringsAsFactors=FALSE)
  names(tab)[4] <- sn
  if (ratio){
    tab$ratio <- fmt(d$ratio)
    tab$lower.CL <- fmt(d$ratio.lower)
    tab$upper.CL <- fmt(d$ratio.upper)
  } else {
    tab$lower.CL <- fmt(d$lower)
    tab$upper.CL <- fmt(d$upper)
  }
  tab <- tab[rows, , drop=FALSE]
  g <- if (is.null(by)) rep("", length(rows)) else by[rows]
  h <- if (is.null(by)) rep("", length(rows)) else hd[rows]
  out <- lapply(split(tab, factor(g, levels=unique(g))), function(t){ rownames(t) <- NULL; t })
  names(out) <- h[!duplicated(g)]
  out
}

# the footnotes of a partestTMB object, as in emmeans
partestnotes <- function(x){
  dun <- identical(attr(x, "contrasts"), "dunnett")
  adj <- attr(x, "adjust")
  by <- attr(x, "by")
  m <- if (is.null(by)) nrow(x) else max(table(by))
  lincomb <- identical(attr(x, "contrasts"), "lincomb")
  method <- if (adj == "single-step") (if (lincomb) "single-step" else paste("single-step (", if (dun) "Dunnett" else "Tukey", ")", sep="")) else adj
  ratio <- "ratio" %in% names(x)
  rp <- attr(x, "repeatedparms")
  c(if (ratio && lincomb) "Estimates are on the log scale; the ratio is the exponentiated combination, with its confidence limits."
    else if (ratio && anyNA(x$ratio)) "For the parameters with the log link (those with a ratio), the estimates are differences on the log scale (log ratios), and the confidence limits are those of the ratios."
    else if (ratio) "Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios."
    else if (!identical(attr(x, "link"), "identity") && !is.null(attr(x, "link"))) paste("Results are given on the ", attr(x, "link"), " scale.", sep=""),
    if (is.null(attr(x, "rdf"))) "Wald z tests." else paste("Wald t tests on ", attr(x, "rdf"), " degrees of freedom.", sep=""),
    paste("Confidence level used: ", format(attr(x, "level")), ".", sep=""),
    if (adj == "single-step") paste("Conf-level adjustment: ", method, " method for ", m, " comparisons", if (!is.null(by)) paste(" per", attr(x, "byname")), ".", sep=""),
    paste("P value adjustment: ", if (adj == "none") "none" else paste(method, " method for ", m, " tests", if (!is.null(by)) paste(" per", attr(x, "byname")), sep=""), ".", sep=""),
    if (isTRUE(attr(x, "repeated"))) paste("The differences of ", paste(attr(x, "compared"), collapse=" and "), " are the same in every group of ",
                                          paste(attr(x, "bynames"), collapse=" and "), ": ",
                                          # parameters: an additive model; times and rates: these estimates only, as they
                                          # depend on the parameters nonlinearly
                                          if (!is.null(attr(x, "meaning"))) paste("the model has no interaction of ", paste(attr(x, "compared"), collapse=" and "),
                                                                                  " with ", paste(attr(x, "bynames"), collapse=" and "), " on ", attr(x, "parm"), ".", sep="")
                                          else paste("here they do not depend on ", paste(attr(x, "bynames"), collapse=" and "), ".", sep=""), sep=""),
    if (length(rp) > 0) paste("The differences of ", paste(attr(x, "compared"), collapse=" and "), " on ", paste(rp, collapse=" and "),
                              " are the same in every group of ", paste(attr(x, "bynames"), collapse=" and "),
                              ": the model has no interaction of ", paste(attr(x, "compared"), collapse=" and "), " with ",
                              paste(attr(x, "bynames"), collapse=" and "), " on ", if (length(rp) == 1) "it" else "them", ".", sep=""))
}

# the title of a partestTMB object
partesttitle <- function(x){
  dun <- identical(attr(x, "contrasts"), "dunnett")
  lnk <- attr(x, "link")
  if (identical(attr(x, "contrasts"), "lincomb")) return(paste("Linear combinations of ", attr(x, "what"), sep=""))
  paste(if (dun) "Differences to the reference" else "Pairwise differences", " of ", attr(x, "what"),
        if (!is.null(attr(x, "meaning")) && !is.null(lnk) && !identical(lnk, "identity")) paste(" on the scale of its ", lnk, " link", sep=""), sep="")
}

#' @rdname partest
#' @param digits Integer. Number of significant digits
#' @param n Integer or NULL. The maximum number of comparisons printed; NULL (default) for the option \code{gcTMB.print.max}, 100 unless set, e.g. \code{options(gcTMB.print.max = 200)}; \code{Inf} for all. When comparisons are left out, a note at the end says how many, and how to show or extract all of them
#' @param latex Logical. If TRUE, print the table as a LaTeX table instead, see
#'   \code{\link{toLatex.partestTMB}}, with all the comparisons; the arguments in \code{...} (e.g.
#'   \code{caption}, \code{label}, \code{sideways}, \code{file}) are passed to it. FALSE (default)
#'   for the table in the console.
#' @export
print.partestTMB <- function(x, digits=3, n=NULL, latex=FALSE, ...){
  if (latex){
    tl <- toLatex(x, digits=digits, ...)
    if (is.null(list(...)$file)) print(tl)
    return(invisible(x))
  }
  warnunused(match.call(expand.dots=FALSE)$..., "print")
  # marginal means first, as emmeans
  m <- attr(x, "means")
  if (!is.null(m)){
    cat("Marginal means of ", attr(x, "what"), ", averaged over ", paste(attr(x, "averaged"), collapse=" and "),
        " with equal weights:

", sep="")
    fmt <- function(v) ifelse(is.na(v), "NA", format(v, digits=digits))
    for (g in unique(m$group)){
      if (g != "") cat(g, ":
", sep="")
      mg <- m[m$group == g, , drop=FALSE]
      t <- data.frame(curve=format(mg$curve, justify="left"), mean=fmt(mg$mean), SE=fmt(mg$SE),
                      lower.CL=fmt(mg$lower), upper.CL=fmt(mg$upper), stringsAsFactors=FALSE)
      if ("exp.mean" %in% names(mg)) t[c("exp(mean)", "exp.lower", "exp.upper")] <- lapply(mg[c("exp.mean", "exp.lower", "exp.upper")], fmt)
      names(t)[1] <- format("curve", width=max(nchar(t$curve)))
      print(t, row.names=FALSE, right=TRUE)
      cat("
")
    }
    cat("Confidence limits of the means: unadjusted, ", format(attr(x, "level")), ".

", sep="")
  }
  cat(partesttitle(x), ":\n\n", sep="")
  k <- printrows(n, nrow(x))
  # the comparisons left out that are significant at the level of the confidence limits
  nsig <- sum(x$p.value[-seq_len(k)] < 1 - attr(x, "level"), na.rm=TRUE)
  blocks <- partestcells(x, digits, seq_len(k))
  for (i in seq_along(blocks)){
    b <- names(blocks)[i]
    if (b != "") cat(b, ":\n", sep="")
    t <- blocks[[i]]
    t$contrast <- format(t$contrast, justify="left")
    names(t)[1] <- format("contrast", width=max(nchar(t$contrast)))
    print(t, row.names=FALSE, right=TRUE)
    cat("\n")
  }
  printomitted(k, nrow(x), "comparisons", get="as.data.frame(x) returns all of them, e.g. subset(as.data.frame(x), p.value < 0.05)",
               extra=paste(", ", nsig, " of them with p < ", format(1 - attr(x, "level")), sep=""))
  cat(paste(partestnotes(x), collapse="\n"), "\n", sep="")
  invisible(x)
}

#' LaTeX table of the comparisons of partest
#'
#' Writes the table of \code{\link{partest}} as a LaTeX table, with the rules of the booktabs package,
#' the comparisons of each level or quantity under its own heading, and the footnotes of the printed
#' table below it.
#'
#' A table wider than the text is set as a \code{sidewaystable} of the rotating package, turned by 90
#' degrees on its page. The width is estimated from the number of characters of the widest cell of
#' each column, at 5 pt per character (the width of a digit in a 10 pt font) plus 12 pt of space
#' between the columns, and compared with \code{textwidth}.
#'
#' @param object A partestTMB object, the result of \code{\link{partest}}.
#' @param digits Integer. Number of significant digits
#' @param caption Character string or NULL. The caption of the table; NULL (default) for the title of
#'   the printed table. Written as given, so it may contain LaTeX
#' @param label Character string or NULL. The label of the table, for \code{\\ref}
#' @param sideways Logical or NULL. TRUE for a \code{sidewaystable}, FALSE for a \code{table}; NULL
#'   (default) to choose by the width of the table, see Details
#' @param textwidth Numeric. The width of the text in pt, \code{\\the\\textwidth} in LaTeX; the default
#'   345 is that of the article class with a 10 pt font
#' @param placement Character string. The placement of a \code{table}, e.g. "htbp"
#' @param file Character string or NULL. A file to write the table to; NULL (default) to write none
#' @param ... Not used.
#'
#' @return A character vector of class Latex with the lines of the table, invisibly when written to a
#'   file. Its preamble needs \code{\\usepackage{booktabs}}, and \code{\\usepackage{rotating}} for a
#'   sidewaystable.
#' @seealso \code{\link{partest}}
#' @examples
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
#' pt <- partest(fit, parm="b1", contrasts="tukey")
#' toLatex(pt, caption="Differences of the asymptotes between the treatments.", label="tab:asymptotes")
#' @importFrom utils toLatex
#' @method toLatex partestTMB
#' @export
toLatex.partestTMB <- function(object, digits=3, caption=NULL, label=NULL, sideways=NULL, textwidth=345, placement="htbp", file=NULL, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "toLatex")
  blocks <- partestcells(object, digits)
  all <- do.call(rbind, unname(blocks))
  heads <- c("Contrast", "Estimate", "SE", if (is.null(attr(object, "rdf"))) "$z$" else "$t$", "$p$",
             if ("ratio" %in% names(all)) "Ratio", "Lower", "Upper")
  nc <- ncol(all)
  if (is.null(sideways)){
    w <- vapply(seq_len(nc), function(j) max(nchar(c(gsub("$", "", heads[j], fixed=TRUE), all[[j]]))), numeric(1))
    sideways <- 5*sum(w) + 12*nc > textwidth
  }
  esc <- function(s){
    s <- gsub("\\", "\\textbackslash{}", s, fixed=TRUE)
    s <- gsub("([&%$#_{}])", "\\\\\\1", s)
    s <- gsub("~", "\\textasciitilde{}", s, fixed=TRUE)
    gsub("^", "\\textasciicircum{}", s, fixed=TRUE)
  }
  cell <- function(t){
    t$contrast <- gsub(" - ", " $-$ ", esc(t$contrast), fixed=TRUE)
    t[-1] <- lapply(t[-1], function(v) sub("^<", "$<$", sub("^-", "$-$", v)))
    paste(do.call(paste, c(t, sep=" & ")), "\\\\")
  }
  env <- if (sideways) "sidewaystable" else "table"
  body <- unlist(lapply(seq_along(blocks), function(i){
    b <- names(blocks)[i]
    c(if (b != "") c(if (i > 1) "\\midrule", paste("\\multicolumn{", nc, "}{l}{\\textit{", esc(b), "}} \\\\", sep="")),
      cell(blocks[[i]]))
  }))
  out <- c(paste("% needs \\usepackage{booktabs}", if (sideways) " and \\usepackage{rotating}", sep=""),
           paste("\\begin{", env, "}", if (!sideways) paste("[", placement, "]", sep=""), sep=""),
           "\\centering",
           paste("\\caption{", if (is.null(caption)) esc(partesttitle(object)) else caption, "}", sep=""),
           if (!is.null(label)) paste("\\label{", label, "}", sep=""),
           paste("\\begin{tabular}{l", strrep("r", nc - 1), "}", sep=""),
           "\\toprule",
           paste(paste(heads, collapse=" & "), "\\\\"),
           "\\midrule",
           body,
           "\\bottomrule",
           "\\end{tabular}",
           "",
           paste("\\par\\smallskip{\\footnotesize ", esc(paste(partestnotes(object), collapse=" ")), "}", sep=""),
           paste("\\end{", env, "}", sep=""))
  out <- structure(out, class="Latex")
  if (!is.null(file)){
    writeLines(out, file)
    return(invisible(out))
  }
  out
}
