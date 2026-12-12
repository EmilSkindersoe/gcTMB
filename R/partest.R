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
#' \code{\link{gcTMB}}, b1 is the maximum growth rate, and \code{partest(fit, newdata=newdata, parm="b1")} compares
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
#' With \code{contrasts="rest"}, the reference curve is compared with the mean of all the other curves,
#' each with the same weight however many observations it has: the difference of the reference from
#' that mean (the row "ref - rest"), one test per group of \code{by}, so that no adjustment is needed
#' within a group. It says whether the reference is larger or smaller than the others on average, not
#' that it differs from each of them, which the comparisons with \code{contrasts="dunnett"} test. On
#' the log scale (the log link, or \code{ratio=TRUE}), the mean of the others is their geometric mean.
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
#' covariates of \code{parm}, with its numeric covariates at their medians, as the default of
#' \code{\link{timeto}}; the other covariates of fform do not change the parameter.
#'
#' For a timetoTMB, maxrateTMB or aucTMB object of the default curves (no curves and no newdata) of two or
#' more categorical covariates, and without \code{by} and \code{average}, the comparisons depend on its
#' argument \code{pinteractions}. FALSE (default): the main effects, the levels of each covariate
#' averaged over the levels of the others with equal weights (as \code{average}), each covariate a
#' family of its own for the adjustment within each level, quantity or interval. TRUE: the curves of
#' all the combinations of the levels, and in a family of their own the two-way interactions with
#' treatment contrasts, the difference of the contrast of a level of one covariate between a level of
#' another and its reference, as in \code{\link{summary.maxrateTMB}}. A \code{ref} with an entry for each
#' covariate sets the reference level of each main effect.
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
#' With \code{cld=TRUE}, the result has a compact letter display of the curves (Piepho, 2004): the
#' estimates of the curves (or their marginal means, with \code{average}) with their standard errors and
#' unadjusted confidence limits, in the attribute \code{"means"}, with a column \code{group} of letters,
#' such that two curves share a letter when their difference is not significant at the level
#' \code{1 - level} (0.05 by default), by the p-values of the table. The letters need all the pairs, so
#' \code{contrasts} is \code{"tukey"} by default with \code{cld=TRUE}, and other contrasts are an error. With
#' the single-step adjustment, two curves share a letter exactly when the simultaneous confidence
#' interval of their difference covers 0; with \code{adjust="none"} the letters come from unadjusted
#' p-values, which a note says. The letters are made within each family of the adjustment: each
#' group of \code{by}, each parameter, and each level, quantity or interval for timetoTMB, maxrateTMB
#' and aucTMB objects. "a" goes to the largest estimate, and the next letters follow the estimates down;
#' for the log link or \code{ratio=TRUE}, the means are on the log scale, and given on the original
#' scale as well. The letters are found by the insert-and-absorb algorithm of Piepho (2004), with its
#' sweep of redundant letters, and printed aligned in columns, as in emmeans. They should be read with
#' care: "not significantly different" does not mean "equal" (a curve with a large standard error may
#' share a letter with curves that differ much), and they need not be transitive: a curve with "ab" does
#' not differ significantly from the curves with "a" nor from those with "b", although these differ from
#' each other. The comparisons and their confidence intervals say more.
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
#'   Mostly not needed: \code{subset} selects among the default curves.
#' @param subset A logical expression in the covariates of the curves, or NULL. The curves compared are
#'   those for which it is TRUE, as \code{subset()} of base R, among the default curves (every
#'   combination of the levels, see Details), the curves of newdata, or those of a timetoTMB,
#'   maxrateTMB or aucTMB object; e.g. \code{subset = Soil == "Loamy" & Genotype \%in\% c("Lynx",
#'   "Melodie")} instead of a newdata with these levels. Variables that are not covariates of the
#'   curves are taken from the calling environment. The selection is made before \code{average}, so
#'   the means are over the curves selected. NULL (default) for all the curves.
#' @param parm Character string. For a gcTMB object, the parameter to compare, "b1" to "b5". For a timetoTMB
#'   object, the levels to compare, e.g. \code{50} or \code{"50\%"} (or \code{"y=10"} for absolute
#'   levels), for a maxrateTMB object the quantities, "tmax", "rate" or "fraction", and for an aucTMB
#'   object the intervals, e.g. \code{"[0,60]"}; NULL (default)
#'   for all of them. For a gcTMB object, several parameters, e.g. \code{c("b1", "b2")}, or NULL for all
#'   the parameters with covariates in fform, are compared in a part of the table each, every one with
#'   its own adjustment for the number of comparisons.
#' @param contrasts Character string. The comparisons: "dunnett" (default) for each curve against the
#'   reference curve \code{ref} (each curve minus the reference), "tukey" for all the pairs of curves
#'   (each later curve minus each earlier one, the change from the earlier, as \code{Tukey} of
#'   multcomp and the coefficients of \code{\link{summary.gcTMB}}; the reverse of \code{pairs()} of
#'   emmeans), or "rest" for the reference curve
#'   against the mean of all the other curves (with equal weights; within each group of \code{by}), a
#'   single comparison, e.g. whether the genotype with the largest asymptote exceeds the others on
#'   average, see Details
#' @param ref Integer, character string, a vector or named list with an entry for each covariate, or an
#'   unnamed list of several of these. The
#'   reference curve for \code{contrasts="dunnett"} and \code{contrasts="rest"}: its position (within
#'   each group of \code{by}), or its name as in the row names of the result; the first curve by
#'   default. With several covariates, the reference level of each, in the order of the covariates in
#'   the names of the curves or named by them, as a level or its position among the levels of the
#'   curves, e.g. \code{ref=c(2, 1, 1)}, \code{ref=c(Genotype="Stella", Treatment="Irrigated",
#'   Soil="Loamy")}, or \code{ref=list(Genotype="Stella", Soil=2)} to mix levels and positions (a named
#'   list); an unnamed list gives several references, e.g. \code{ref=list(1, 3)} or
#'   \code{ref=list(c(Genotype="Lynx"), c(Genotype="Stella"))}: the contrasts of each, in one family for
#'   the adjustment (a contrast that two references share is given once); with
#'   \code{contrasts="rest"} and every curve as a reference, \code{ref=as.list(1:4)} for four curves,
#'   each curve against the mean of the others; the
#'   covariates of \code{by} can be left out (and are not used if named), as they are the same within each group. The printed
#'   table names the reference above the comparisons; with Dunnett's contrasts, with the estimate of
#'   the reference curve and its unadjusted confidence limits, on the scale of the response (through
#'   the inverse link), so that the differences can be read against it. That estimate is not tested
#'   and is not one of the comparisons of the adjustment. Not used for \code{contrasts="tukey"}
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
#' @param cld Logical. If TRUE, a compact letter display of the curves: their estimates (or marginal
#'   means) with letters, such that curves sharing a letter do not differ significantly at the level
#'   \code{1 - level}, in the attribute \code{"means"} and printed before the comparisons, see Details.
#'   It needs all the pairs, \code{contrasts="tukey"}, the default with cld. FALSE (default) for none.
#' @param interaction Logical. If TRUE, interaction contrasts: the contrasts of the curves within each
#'   group of \code{by} (as \code{contrasts} and \code{ref} give them), compared between the groups,
#'   each group minus the first (all the pairs of groups with \code{contrasts="tukey"}), e.g. with
#'   \code{by="Treatment"}, \code{contrasts="rest"} and \code{ref=as.list(1:4)}, for each genotype its
#'   difference from the mean of the others under NotIrrigated minus that under Irrigated: whether the
#'   treatment changes the genotype differently from the others. They are one family for the
#'   adjustment (within each level, quantity or interval for timetoTMB, maxrateTMB and aucTMB
#'   objects), and need \code{by}, with the same curves in each of its groups. With Dunnett's
#'   contrasts of a model with treatment contrasts, they are its interaction coefficients, see the
#'   examples. FALSE (default): the contrasts within each group, as described above.
#' @param ... Not used by partest. For print with \code{latex=TRUE}, the arguments of \code{\link{toLatex.partestTMB}}.
#'
#' @return A data frame of class partestTMB with a row for each comparison, named "a - b" (with
#'   \code{interaction=TRUE} "(a - b) x (g2 - g1)" for the groups g1 and g2 of \code{by}; preceded
#'   by the level, quantity or interval for timetoTMB, maxrateTMB and aucTMB objects, e.g. "rate: a - b"): the
#'   estimated difference a - b, its standard error, the test statistic, the p-value and the
#'   confidence limits, with the ratio and its limits for the log link or \code{ratio=TRUE}. With
#'   \code{average} or \code{cld=TRUE}, the attribute \code{"means"} is a data frame of the estimates of the
#'   curves (marginal means with average): their family (the group of \code{by}, the parameter, level,
#'   quantity or interval), curve, mean, SE and unadjusted confidence limits, with \code{exp.mean},
#'   \code{exp.lower} and \code{exp.upper} on the original scale for the log scale, and with cld the
#'   letters in \code{group}.
#' @references Dunnett, C. W. (1955). A multiple comparison procedure for comparing several treatments
#'   with a control. Journal of the American Statistical Association 50, 1096-1121.
#'
#'   Hothorn, T., Bretz, F. and Westfall, P. (2008). Simultaneous inference in general parametric
#'   models. Biometrical Journal 50, 346-363.
#'
#'   Piepho, H.-P. (2004). An algorithm for a letter-based representation of all-pairwise comparisons.
#'   Journal of Computational and Graphical Statistics 13, 456-466.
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
#' # the last treatment against the mean of the others
#' partest(fit, newdata=nd, parm="b1", contrasts="rest", ref=nlevels(FabaHeights25$trt))
#' # a compact letter display: treatments sharing a letter do not differ significantly
#' partest(fit, newdata=nd, parm="b1", cld=TRUE)
#'
#' # the times to 50% and 90% of the asymptote, and the maximum growth rates, as ratios
#' fit2 <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
#' partest(timeto(fit2, level=c(50, 90)))
#' pr <- partest(maxrate(fit2), parm="rate", ratio=TRUE)
#' pr
#' # as a LaTeX table
#' print(pr, latex=TRUE, caption="Maximum growth rates of the treatments.")
#'
#' # interaction contrasts: does the drought change the asymptote of a genotype differently from the
#' # others? Each genotype against the mean of the others, NotIrrigated minus Irrigated
#' \donttest{
#' fit3 <- gcTMB(Height ~ DAS, fform=list(b1 ~ Genotype * Treatment + Soil, b2 ~ Genotype),
#'               data=FabaHeights26)
#' partest(fit3, parm="b1", contrasts="rest", ref=as.list(1:4), by="Treatment", interaction=TRUE,
#'         average="Soil")
#' # with Dunnett's contrasts, the interaction coefficients of the fit
#' partest(fit3, parm="b1", by="Treatment", interaction=TRUE, average="Soil")
#' }
#' @export
partest <- function(x, ...) UseMethod("partest")

#' @rdname partest
#' @export
partest.gcTMB <- function(x, contrasts=c("dunnett", "tukey", "rest"), parm="b1", ref=1, adjust="single-step", level=0.95, nsim=1e5, by=NULL, average=NULL, cld=FALSE, interaction=FALSE, subset=NULL, newdata=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "partest"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "partest")
  # the criterion that selects the curves compared, as subset() of base R
  sf <- subsetfun(substitute(subset), parent.frame())
  contrasts <- cldcontrasts(cld, contrasts, missing(contrasts))
  k <- match(parm, paste("b", 1:5, sep=""))
  # several parameters, or NULL for all those with covariates in fform: the comparisons of each in a
  # part of the table
  if (is.null(parm) || length(parm) > 1){
    npi <- rep(1:5, vapply(x$Xs, ncol, integer(1)))
    withcov <- paste("b", which(vapply(1:5, function(i) any(colnames(x$Xs[[i]]) != "(Intercept)") && any(!x$fix[npi == i]), logical(1))), sep="")
    all <- is.null(parm)
    if (all) parm <- withcov
    bad <- setdiff(parm, paste("b", 1:5, sep=""))
    if (length(bad) > 0 || !is.character(parm)) stop("parm must be among b1, b2, b3, b4 and b5.")
    if (length(parm) == 0) stop("no parameter has covariates in fform: there are no curves to compare.")
    parts <- lapply(parm, function(p){
      r <- tryCatch(partest.gcTMB(x, newdata=newdata, parm=p, contrasts=contrasts, ref=ref, adjust=adjust, level=level, nsim=nsim, by=by, average=average, cld=cld,
                                  interaction=interaction, subset=sf),
                    error=function(e) if (all) NULL else stop(e))
      r
    })
    parts <- Filter(Negate(is.null), parts)
    if (length(parts) == 0) stop("no parameter differs between the curves: there is nothing to compare.")
    if (length(parts) == 1) return(parts[[1]])
    return(partestmerge(parts, x))
  }
  if (is.na(k)) stop("parm must be one of b1, b2, b3, b4 and b5.")
  adjust <- partestadjust(adjust)
  checkinteraction(interaction, by, cld)
  if (!is.null(average) && !is.character(average)) stop("average must be the names of covariates.")
  if (is.null(newdata)){
    # the covariates of by and average vary in the curves too
    newdata <- newdatagrid(x, parm=k, by=c(by, average))
    if (is.null(newdata)) stop(parm, " has no covariates in fform: there are no curves to compare. Give them in newdata.")
  }
  if (!is.null(sf)){
    newdata <- newdata[sf(newdata), , drop=FALSE]
    if (nrow(newdata) == 0) stop("no curve meets subset.", call.=FALSE)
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
  if (is.null(by) && all(contrastmatrix(cn, contrasts, ref)$D %*% Lk == 0))
    stop(parm, " is the same for all rows of newdata: it has no covariates that differ between them.")
  pv <- x$start
  nb <- length(free)
  pv[free] <- x$sdrl$par.fixed[seq_len(nb)]
  vc <- fixedcov(x)[seq_len(nb), seq_len(nb), drop=FALSE]
  e <- as.vector(Lk %*% pv)
  V <- Lk[, free, drop=FALSE] %*% vc %*% t(Lk[, free, drop=FALSE])
  ch <- partestby(newdata, cn, by, x)
  lnk <- x$link[[parm]]
  if (interaction){
    res <- partestinteraction(e, V, ch$cnames, ch$key, rep("", nc), contrasts, refwithoutby(ref, by), adjust, level, nsim, waldrdf(x),
                              ratio=identical(lnk, "log"), by=by)
    return(partestresult(res$table, x, what=paste(parm, " (", parmmeaning(x, k), ")", sep=""), parm=parm, meaning=parmmeaning(x, k),
                         link=lnk, contrasts=contrasts, adjust=adjust, level=level, critical=res$critical, by=NULL,
                         bynames=by, compared=ch$compared, interaction=TRUE))
  }
  res <- partestchunks(e, V, ch$cnames, ch$key, ch$header, contrasts, refwithoutby(ref, by), adjust, level, nsim, waldrdf(x),
                       logscale=FALSE, ratio=identical(lnk, "log"), cld=cld)
  out <- partestresult(res$table, x, what=paste(parm, " (", parmmeaning(x, k), ")", sep=""), parm=parm, meaning=parmmeaning(x, k),
                       link=lnk, contrasts=contrasts, adjust=adjust, level=level, critical=res$critical,
                       by=if (is.null(by)) NULL else res$key, byheader=res$header, byname=if (!is.null(by)) "group", repeated=res$repeated,
                       bynames=by, compared=ch$compared)
  attr(out, "curves") <- res$curves
  # the link of the parameter, to give the estimate of the reference on the scale of the response
  if (!is.null(res$curves)) attr(out, "curves")$link <- if (is.null(lnk)) "identity" else lnk
  # the means (marginal means with average) of the curves; with cld, in the groups of by, with their letters
  if (!is.null(average) || cld)
    out <- addmeans(out, e, V, if (cld) ch$cnames else cn, if (cld) ch$header else rep("", nc), average, x, level,
                    ratio=identical(lnk, "log"), letters=if (cld) res$letters)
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
addmeans <- function(res, e, V, cn, fam, average, fit, level, ratio=FALSE, letters=NULL){
  se <- sqrt(pmax(diag(as.matrix(V)), 0))
  z <- zquant(fit, level)
  m <- data.frame(family=fam, curve=cn, mean=e, SE=se, lower=e - z*se, upper=e + z*se, stringsAsFactors=FALSE)
  if (ratio) m[c("exp.mean", "exp.lower", "exp.upper")] <- exp(m[c("mean", "lower", "upper")])
  # the compact letter display: curves sharing a letter do not differ significantly
  if (!is.null(letters)){
    m$group <- letters
    attr(res, "cld") <- TRUE
  }
  attr(res, "means") <- m
  attr(res, "averaged") <- average
  res
}

# the contrasts of partest with the compact letter display cld: all the pairs, "tukey", the default with
# cld=TRUE (miss: contrasts not given)
cldcontrasts <- function(cld, contrasts, miss){
  if (!is.logical(cld) || length(cld) != 1 || is.na(cld)) stop("cld must be TRUE or FALSE.")
  contrasts <- if (cld && miss) "tukey" else match.arg(contrasts, c("dunnett", "tukey", "rest"))
  if (cld && contrasts != "tukey")
    stop("cld=TRUE needs the comparisons of all the pairs of curves: contrasts=\"tukey\" (the default with cld=TRUE), not \"", contrasts, "\".")
  contrasts
}

# the compact letter display of n curves with estimates est, by the insert-and-absorb algorithm of
# Piepho (2004), with its sweep: sig is a logical n x n matrix, TRUE for the pairs that differ
# significantly. Each letter is a column, the curves that share it; every pair that does not differ
# shares a letter, and no pair that differs does. "a" goes to the column of the largest estimate, the
# next letters in the order of the largest estimates of their columns. Returns a string per curve
cldletters <- function(sig, est){
  n <- length(est)
  sig[is.na(sig)] <- FALSE
  sig <- sig | t(sig)
  # absorb: drop the columns contained in another column
  absorb <- function(cols){
    keep <- rep(TRUE, length(cols))
    for (a in seq_along(cols)) for (b in seq_along(cols))
      if (a != b && keep[a] && keep[b] && all(!cols[[a]] | cols[[b]])) keep[a] <- FALSE
    cols[keep]
  }
  cols <- list(rep(TRUE, n))
  pr <- which(sig & upper.tri(sig), arr.ind=TRUE)
  pr <- pr[order(pr[, 1], pr[, 2]), , drop=FALSE]
  for (r in seq_len(nrow(pr))){
    i <- pr[r, 1]
    j <- pr[r, 2]
    # insert: each column with both curves is split in two, one without each of them
    cols <- absorb(unlist(lapply(cols, function(cl){
      if (!(cl[i] && cl[j])) return(list(cl))
      a <- cl; a[i] <- FALSE
      b <- cl; b[j] <- FALSE
      list(a, b)
    }), recursive=FALSE))
  }
  # sweep: leave out a letter of a curve when the curve shares another letter with each of the other
  # curves of its column, and has another letter
  for (k in seq_along(cols)){
    for (i in which(cols[[k]])){
      others <- setdiff(which(cols[[k]]), i)
      rest <- cols[-k]
      if (!any(vapply(rest, `[`, logical(1), i))) next
      covered <- vapply(others, function(j) any(vapply(rest, function(cl) cl[i] && cl[j], logical(1))), logical(1))
      if (all(covered)) cols[[k]][i] <- FALSE
    }
  }
  cols <- absorb(cols[vapply(cols, any, logical(1))])
  # "a" to the largest estimate: the columns in the order of the ranks of their members
  rk <- rank(-est, na.last=TRUE, ties.method="first")
  key <- vapply(cols, function(cl) min(rk[cl]), numeric(1))
  size <- vapply(cols, sum, numeric(1))
  cols <- cols[order(key, -size)]
  sym <- c(letters, LETTERS, 0:9)
  if (length(cols) > length(sym)) stop("the compact letter display needs more than ", length(sym), " letters.")
  vapply(seq_len(n), function(i) paste(sym[seq_along(cols)][vapply(cols, `[`, logical(1), i)], collapse=""), character(1))
}

# the letters of a family (strings of cldletters) aligned in columns, one per letter, as emmeans
cldalign <- function(g){
  sym <- c(letters, LETTERS, 0:9)
  g[is.na(g)] <- ""
  used <- sym[sym %in% unlist(strsplit(g, ""))]
  vapply(strsplit(g, ""), function(l) paste(ifelse(used %in% l, used, " "), collapse=""), character(1))
}

#' @rdname partest
#' @export
partest.timetoTMB <- function(x, contrasts=c("dunnett", "tukey", "rest"), parm=NULL, ref=1, adjust="single-step", level=0.95, nsim=1e5, ratio=FALSE, by=NULL, average=NULL, cld=FALSE, interaction=FALSE, subset=NULL, newdata=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "partest"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "partest")
  # the criterion that selects the curves compared, as subset() of base R
  sf <- subsetfun(substitute(subset), parent.frame())
  contrasts <- cldcontrasts(cld, contrasts, missing(contrasts))
  # other curves: the times of the rows of newdata, with the levels and settings of x
  if (!is.null(newdata)){
    lev <- if (!is.null(x$levels)) x$levels else unique(if (identical(x$type, "absolute")) x$q else 100*x$q)
    x <- timeto(x$fit, level=lev, newdata=newdata, random=isTRUE(x$random), type=x$type)
  }
  if (is.numeric(parm)) parm <- if (identical(x$type, "absolute")) paste("y=", parm, sep="") else paste(parm, "%", sep="")
  partestestimates(x, x$cmpvariance, names(x$curves), "level", parm, contrasts, ref, adjust, level, nsim, ratio, by,
                   what=if (identical(x$type, "absolute")) "the times to reach the responses" else "the times to reach the levels of the asymptote",
                   average=average, cld=cld, interaction=interaction, subsetf=sf)
}

#' @rdname partest
#' @export
partest.maxrateTMB <- function(x, contrasts=c("dunnett", "tukey", "rest"), parm=NULL, ref=1, adjust="single-step", level=0.95, nsim=1e5, ratio=FALSE, by=NULL, average=NULL, cld=FALSE, interaction=FALSE, subset=NULL, newdata=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "partest"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "partest")
  # the criterion that selects the curves compared, as subset() of base R
  sf <- subsetfun(substitute(subset), parent.frame())
  contrasts <- cldcontrasts(cld, contrasts, missing(contrasts))
  # other curves: the estimates of the rows of newdata, with the settings of x
  if (!is.null(newdata)) x <- maxrate(x$fit, newdata=newdata, random=isTRUE(x$random))
  # the covariance of the estimates alone, without the variance of new groups (random=TRUE)
  V <- if (is.null(x$cmpvariance)) x$variance else x$cmpvariance
  # the title names the quantities compared: those of parm only
  qwhat <- c(tmax="the time of the maximum growth rate (tmax)", rate="the maximum growth rate (rate)",
             fraction="the fraction of the asymptote reached at the maximum growth rate (fraction)")
  what <- if (is.null(parm) || !all(parm %in% names(qwhat)) || length(unique(parm)) == 3)
    "the time (tmax), value (rate) and fraction of the asymptote (fraction) at the maximum growth rate"
    else paste(qwhat[names(qwhat) %in% parm], collapse=" and ")
  partestestimates(x, V, names(x$curves)[x$curve], "quantity", parm, contrasts, ref, adjust, level, nsim, ratio, by,
                   what=what, average=average, cld=cld, interaction=interaction, subsetf=sf)
}

#' @rdname partest
#' @export
partest.aucTMB <- function(x, contrasts=c("dunnett", "tukey", "rest"), parm=NULL, ref=1, adjust="single-step", level=0.95, nsim=1e5, ratio=FALSE, by=NULL, average=NULL, cld=FALSE, interaction=FALSE, subset=NULL, newdata=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "partest"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "partest")
  # the criterion that selects the curves compared, as subset() of base R
  sf <- subsetfun(substitute(subset), parent.frame())
  contrasts <- cldcontrasts(cld, contrasts, missing(contrasts))
  # other curves: the areas of the rows of newdata, with the intervals and settings of x
  if (!is.null(newdata)) x <- auc(x$fit, from=x$from, to=x$to, newdata=newdata, random=isTRUE(x$random))
  V <- if (is.null(x$cmpvariance)) x$variance else x$cmpvariance
  partestestimates(x, V, names(x$curves), "interval", parm, contrasts, ref, adjust, level, nsim, ratio, by,
                   what="the areas under the curves between the times [from,to]", average=average, cld=cld, interaction=interaction, subsetf=sf)
}

# comparisons of the estimates of a timetoTMB or maxrateTMB object between their curves (named cnames,
# one per estimate), within each level or quantity (byname), and within the groups of the covariates by,
# with the covariance V of the estimates
partestestimates <- function(x, V, cnames, byname, parm, contrasts, ref, adjust, level, nsim, ratio, by, what, average=NULL, cld=FALSE, interaction=FALSE,
                             subsetf=NULL){
  adjust <- partestadjust(adjust)
  checkinteraction(interaction, by, cld)
  fit <- x$fit
  est <- x$estimates
  if (is.null(V)) V <- x$variance
  # the curves that meet subset, by their covariates
  if (!is.null(subsetf)){
    if (is.null(x$curvedata)) stop("subset needs the covariates of the curves: give them in newdata, or leave out curves.", call.=FALSE)
    keep <- subsetf(x$curvedata)
    if (!any(keep)) stop("no curve meets subset.", call.=FALSE)
    est <- est[keep]
    V <- V[keep, keep, drop=FALSE]
    cnames <- cnames[keep]
    x$estimates <- est
    x$curvedata <- x$curvedata[keep, , drop=FALSE]
  }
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
  # the default curves of two or more categorical covariates: without pinteractions=TRUE, the main effect
  # of each covariate, averaged over the others; with it, the curves and their two-way interactions
  cd <- x$curvedata
  vary <- if (!is.null(cd)) names(cd)[vapply(cd, function(v) length(unique(v)) > 1, logical(1))] else character(0)
  factorial <- is.null(average) && is.null(by) && isTRUE(x$grid) && !isTRUE(x$random) && length(vary) >= 2
  if (factorial && !isTRUE(x$pinteractions))
    return(partestmains(x, est[id], V[id, id, drop=FALSE], fam[id], cd[id, , drop=FALSE], vary, byname, contrasts, ref, adjust,
                        level, nsim, ratio, what, cld))
  if (!is.null(by) && is.null(x$curvedata)) stop("by needs the covariates of the curves: give them in newdata of ", if (inherits(x, "timetoTMB")) "timeto" else if (inherits(x, "aucTMB")) "auc" else "maxrate", ", or leave out curves.")
  ch <- partestby(x$curvedata[id, , drop=FALSE], cnames[id], by, fit)
  if (interaction){
    res <- partestinteraction(est[id], V[id, id, drop=FALSE], ch$cnames, ch$key, fam[id], contrasts, refwithoutby(ref, by), adjust, level, nsim,
                              waldrdf(fit), logscale=ratio, ratio=ratio, by=by, byname=byname)
    return(partestresult(res$table, fit, what=what, parm=unique(fam[id]), meaning=NULL, link=if (ratio) "log" else "identity",
                         contrasts=contrasts, adjust=adjust, level=level, critical=res$critical, by=res$key, byheader=res$header,
                         byname=byname, ratio=ratio, bynames=by, compared=ch$compared, interaction=TRUE))
  }
  key <- ifelse(ch$key == "", fam[id], paste(fam[id], ch$key, sep=","))
  header <- ifelse(ch$header == "", paste(byname, "=", fam[id]), paste(byname, " = ", fam[id], ", ", ch$header, sep=""))
  res <- partestchunks(est[id], V[id, id, drop=FALSE], ch$cnames, key, header, contrasts, refwithoutby(ref, by), adjust, level, nsim, waldrdf(fit),
                       logscale=ratio, ratio=ratio, base=fam[id], cld=cld)
  if (factorial){
    it <- interactionchunks(est[id], V[id, id, drop=FALSE], fam[id], cd[id, , drop=FALSE], vary, byname, adjust, level, nsim, waldrdf(fit), ratio)
    res$table <- rbind(res$table, it$table)
    res$key <- c(res$key, it$key)
    res$header <- c(res$header, it$header)
    res$critical <- c(res$critical, it$critical)
    if (is.null(by)) by <- character(0)
  }
  out <- partestresult(res$table, fit, what=what, parm=unique(fam[id]), meaning=NULL, link=if (ratio) "log" else "identity",
                       contrasts=contrasts, adjust=adjust, level=level, critical=res$critical, by=res$key, byheader=res$header,
                       byname=if (factorial) "family" else if (is.null(by)) byname else "group", ratio=ratio, repeated=res$repeated,
                       bynames=if (length(by) > 0) by, compared=ch$compared)
  attr(out, "curves") <- res$curves
  # the means (marginal means with average) of the curves, on the log scale with ratio; with cld, in the
  # groups of the comparisons, with their letters
  if (!is.null(average) || cld){
    me <- est[id]
    mV <- V[id, id, drop=FALSE]
    if (ratio){
      mV <- mV / outer(me, me)
      me <- log(me)
    }
    out <- addmeans(out, me, mV, if (cld) ch$cnames else cnames[id], if (cld) header else fam[id], average, fit, level,
                    ratio=ratio, letters=if (cld) res$letters)
  }
  out
}

# the main effects of the default curves of a timetoTMB, maxrateTMB or aucTMB object (estimates e with
# covariance V, of the levels or quantities fam, with the covariates cd) of the categorical covariates
# vary: for each covariate, its levels averaged over the other covariates with equal weights, compared
# within each level or quantity, each covariate a family of its own for the adjustment
partestmains <- function(x, e, V, fam, cd, vary, byname, contrasts, ref, adjust, level, nsim, ratio, what, cld){
  fit <- x$fit
  # the reference level of each covariate: a position or level, the same for all, or one per covariate
  refof <- function(v, ref){
    if (isreflist(ref)) return(lapply(ref, function(r) refof(v, r)))
    if (length(ref) > 1 || (!is.null(names(ref)) && any(names(ref) != ""))){
      r <- as.list(ref)
      if (is.null(names(r)) || all(names(r) == "")) names(r) <- vary[seq_along(r)]
      r <- r[[v]]
      if (is.null(r)) 1 else if (is.numeric(r)) r else paste(v, r, sep="=")
    } else if (is.character(ref)) { if (grepl("=", ref, fixed=TRUE)) ref else paste(v, ref, sep="=") } else ref
  }
  fams <- unique(fam)
  blocks <- list()
  for (f in fams) for (v in vary){
    i <- which(fam == f)
    others <- setdiff(vary, v)
    av <- averagerows(cd[i, , drop=FALSE], others)
    A <- matrix(0, nrow(av$A), length(e))
    A[, i] <- av$A
    blocks[[length(blocks) + 1]] <- list(A=A, labels=paste(v, as.character(av$cd[[v]]), sep="="), fam=f, v=v,
                                         header=paste(byname, " = ", f, ", ", v, ", averaged over ", paste(others, collapse=" and "), sep=""))
  }
  A <- do.call(rbind, lapply(blocks, `[[`, "A"))
  na <- as.vector(abs(A) %*% is.na(e)) > 0
  m <- as.vector(A %*% ifelse(is.na(e), 0, e))
  m[na] <- NA
  Vm <- A %*% V %*% t(A)
  key <- unlist(lapply(blocks, function(b) rep(paste(b$fam, b$v, sep=","), length(b$labels))))
  header <- unlist(lapply(blocks, function(b) rep(b$header, length(b$labels))))
  cn <- unlist(lapply(blocks, `[[`, "labels"))
  if (ratio && any(m <= 0, na.rm=TRUE)) stop("ratio=TRUE needs positive estimates.")
  tabs <- list(); keys <- character(0); heads <- character(0); crit <- numeric(0); curves <- list(); lets <- character(0)
  for (k in unique(key)){
    j <- which(key == k)
    b <- blocks[[match(k, unique(key))]]
    r <- partestchunks(m[j], Vm[j, j, drop=FALSE], cn[j], key[j], header[j], contrasts, refof(b$v, ref), adjust, level, nsim, waldrdf(fit),
                       logscale=ratio, ratio=ratio, base=key[j], cld=cld)
    tabs[[k]] <- r$table; keys <- c(keys, r$key); heads <- c(heads, r$header); crit <- c(crit, r$critical)
    curves[[k]] <- r$curves; lets <- c(lets, r$letters)
  }
  tab <- do.call(rbind, unname(tabs))
  out <- partestresult(tab, fit, what=what, parm=fams, meaning=NULL, link=if (ratio) "log" else "identity",
                       contrasts=contrasts, adjust=adjust, level=level, critical=crit, by=keys, byheader=heads,
                       byname="family", ratio=ratio, repeated=FALSE, bynames=NULL, compared=NULL)
  attr(out, "curves") <- do.call(rbind, unname(curves))
  attr(out, "mains") <- vary
  if (cld){
    me <- m; mV <- Vm
    if (ratio){ mV <- mV / outer(me, me); me <- log(me) }
    out <- addmeans(out, me, mV, cn, header, NULL, fit, level, ratio=ratio, letters=lets)
  }
  out
}

# the two-way interactions of the default curves of a timetoTMB, maxrateTMB or aucTMB object (estimates
# e with covariance V, of the levels or quantities fam, with the covariates cd) of the categorical
# covariates vary, with treatment contrasts: the differences of the contrasts of a level of one
# covariate between a level of another and its reference, the other covariates at their reference
# levels, tested within each level or quantity as a family of their own. With ratio, of the logs
interactionchunks <- function(e, V, fam, cd, vary, byname, adjust, level, nsim, rdf, ratio){
  if (ratio){ V <- V / outer(e, e); e <- log(e) }
  form <- stats::as.formula(paste("~", paste("`", vary, "`", sep="", collapse="*")))
  ord <- attr(stats::terms(form), "order")
  tabs <- list(); keys <- character(0); heads <- character(0); crit <- numeric(0)
  for (f in unique(fam)){
    i <- which(fam == f)
    cells <- cd[i, vary, drop=FALSE]
    for (v in vary) cells[[v]] <- factor(cells[[v]], levels=unique(cd[[v]]))
    X <- stats::model.matrix(form, cells)
    M <- solve(X)
    a <- attr(X, "assign")
    two <- which(c(0L, ord)[a + 1L] == 2L)
    if (length(two) == 0) next
    D <- M[two, , drop=FALSE]
    dt <- difftests(e[i], V[i, i, drop=FALSE], D, adjust, level, nsim, rdf)
    tab <- dt$table
    if (ratio) tab[c("ratio", "ratio.lower", "ratio.upper")] <- exp(tab[c("Estimate", "lower", "upper")])
    # the labels: the levels of the two covariates, e.g. Genotype=Melodie x Treatment=NotIrrigated
    tl <- attr(stats::terms(form), "term.labels")[a[two]]
    lab <- vapply(seq_along(two), function(k){
      vs <- gsub("`", "", strsplit(tl[k], ":", fixed=TRUE)[[1]], fixed=TRUE)
      cn <- gsub("`", "", colnames(X)[two[k]], fixed=TRUE)
      parts <- strsplit(cn, ":", fixed=TRUE)[[1]]
      paste(vapply(seq_along(vs), function(j) paste(vs[j], substring(parts[j], nchar(vs[j]) + 1), sep="="), character(1)), collapse=" x ")
    }, character(1))
    k <- paste(f, "interactions", sep=",")
    rownames(tab) <- paste(k, ": ", lab, sep="")
    refs <- paste(vary, vapply(vary, function(v) as.character(unique(cd[[v]])[1]), character(1)), sep="=", collapse=", ")
    tabs[[k]] <- tab
    keys <- c(keys, rep(k, nrow(tab)))
    heads <- c(heads, rep(paste(byname, " = ", f, ", two-way interactions (differences of the differences to ", refs, ")", sep=""), nrow(tab)))
    crit[k] <- dt$critical
  }
  if (length(tabs) == 0) return(list(table=NULL, key=NULL, header=NULL, critical=NULL))
  list(table=do.call(rbind, unname(tabs)), key=keys, header=heads, critical=crit)
}

# a warning for contrasts "rest" between curves that differ in more than one covariate (cn the names of
# the curves of one family): the mean of the other curves then mixes the levels of all of them, e.g.
# the other genotypes with both treatments, not the other genotypes alone
restwarning <- function(cn, contrasts){
  if (!identical(contrasts, "rest")) return(invisible())
  cv <- curvevalues(cn)
  if (is.null(cv)) return(invisible())
  vary <- colnames(cv)[apply(cv, 2, function(v) length(unique(v)) > 1)]
  if (length(vary) < 2) return(invisible())
  warning("contrasts=\"rest\" compares each reference with the mean of the other ", length(cn) - 1, " curves of its family, ",
          "which differ in ", paste(vary, collapse=" and "), ": the mean mixes the levels of all of them. ",
          "To compare the levels of one covariate only, average over the others (average=) or put them in by=.", call.=FALSE)
}

# the criterion of the argument subset of partest, se unevaluated (as from substitute), as a function of
# the data frame of the covariates of the curves that gives the rows kept: a logical expression in
# them, evaluated in the data frame and then in env, as subset() of base R; NULL for none. A function
# made here (passed on from a call of partest to another) is returned as it is
subsetfun <- function(se, env){
  if (is.null(se)) return(NULL)
  if (is.name(se) && exists(as.character(se), envir=env)){
    v <- get(as.character(se), envir=env)
    if (is.null(v)) return(NULL)
    if (inherits(v, "partestsubset")) return(v)
  }
  f <- function(d){
    r <- tryCatch(eval(se, d, env), error=function(e)
      stop("subset could not be evaluated in the covariates of the curves (", paste(names(d), collapse=", "), "): ", conditionMessage(e), call.=FALSE))
    if (!is.logical(r) || !(length(r) %in% c(1, nrow(d))))
      stop("subset must be a logical expression in the covariates of the curves, e.g. subset = Soil == \"Loamy\" & Genotype %in% c(\"Lynx\", \"Melodie\").", call.=FALSE)
    r <- rep_len(r, nrow(d))
    r & !is.na(r)
  }
  class(f) <- "partestsubset"
  f
}

# interaction=TRUE of partest needs the groups of by, whose levels the contrasts are compared across
checkinteraction <- function(interaction, by, cld){
  if (!is.logical(interaction) || length(interaction) != 1 || is.na(interaction)) stop("interaction must be TRUE or FALSE.", call.=FALSE)
  if (interaction && is.null(by))
    stop("interaction=TRUE compares the contrasts between the groups of by: give by, e.g. by=\"Treatment\".", call.=FALSE)
  if (interaction && cld) stop("cld=TRUE is for the comparisons of the curves, not for interaction=TRUE.", call.=FALSE)
}

# interaction contrasts: the contrasts of the curves within each group of by (keyed by bykey, the
# curves named cnames within it), compared between the groups: each group minus the first, or all the
# pairs of groups with contrasts "tukey". Within each level or quantity (base), all of them are one
# family for the adjustment, as are the comparisons of several references. With logscale, of the logs
# of the estimates e (covariance V), and with ratio their ratios
partestinteraction <- function(e, V, cnames, bykey, base, contrasts, ref, adjust, level, nsim, rdf, logscale=FALSE, ratio=FALSE, by, byname=NULL){
  if (logscale){
    V <- V / outer(e, e)
    e <- log(e)
  }
  tabs <- list(); keys <- character(0); heads <- character(0); crit <- numeric(0)
  for (b in unique(base)){
    ib <- which(base == b)
    groups <- unique(bykey[ib])
    if (length(groups) < 2) stop("by must have at least two groups for interaction=TRUE.", call.=FALSE)
    idx <- lapply(groups, function(g) ib[bykey[ib] == g])
    nm <- cnames[idx[[1]]]
    if (length(nm) < 2) stop("the groups of by have fewer than two curves: there are no contrasts to compare between them.", call.=FALSE)
    # the curves of each group in the order of the first
    idx <- lapply(idx, function(i){
      if (length(i) != length(nm) || !setequal(cnames[i], nm))
        stop("the groups of by must have the same curves for interaction=TRUE.", call.=FALSE)
      i[match(nm, cnames[i])]
    })
    if (b == base[1]) restwarning(nm, contrasts)
    cm <- contrastmatrix(nm, contrasts, ref)
    bp <- if (contrasts == "tukey") utils::combn(length(groups), 2)[2:1, , drop=FALSE] else rbind(seq_along(groups)[-1], 1)
    D <- matrix(0, 0, length(e))
    lab <- character(0)
    for (j in seq_len(ncol(bp))){
      Dj <- matrix(0, nrow(cm$D), length(e))
      Dj[, idx[[bp[1, j]]]] <- cm$D
      Dj[, idx[[bp[2, j]]]] <- Dj[, idx[[bp[2, j]]]] - cm$D
      D <- rbind(D, Dj)
      lab <- c(lab, paste("(", cm$labels, ") x (", groups[bp[1, j]], " - ", groups[bp[2, j]], ")", sep=""))
    }
    dt <- difftests(e, V, D, adjust, level, nsim, rdf)
    tab <- dt$table
    if (ratio) tab[c("ratio", "ratio.lower", "ratio.upper")] <- exp(tab[c("Estimate", "lower", "upper")])
    rownames(tab) <- if (b == "") lab else paste(b, ": ", lab, sep="")
    tabs[[length(tabs) + 1]] <- tab
    keys <- c(keys, rep(b, nrow(tab)))
    heads <- c(heads, rep(if (b == "") "" else paste(byname, "=", b), nrow(tab)))
    crit[b] <- dt$critical
  }
  if (identical(names(crit), "")) crit <- unname(crit)
  list(table=do.call(rbind, tabs), key=if (all(keys == "")) NULL else keys, header=heads, critical=crit)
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
partestchunks <- function(e, V, cnames, key, header, contrasts, ref, adjust, level, nsim, rdf, logscale=FALSE, ratio=FALSE, base=rep("", length(e)), cld=FALSE){
  # the estimates of the curves compared, on their own scale, for summary
  e0 <- e
  se0 <- sqrt(pmax(diag(as.matrix(V)), 0))
  if (logscale){
    V <- V / outer(e, e)
    e <- log(e)
  }
  tabs <- list()
  curves <- list()
  crit <- numeric(0)
  lets <- rep("", length(e))
  restwarning(cnames[key == key[1]], contrasts)
  for (g in unique(key)){
    id <- which(key == g)
    if (length(id) < 2) next
    cm <- contrastmatrix(cnames[id], contrasts, ref)
    r <- if (contrasts == "tukey") NA_integer_ else refindex(cnames[id], ref)
    # named by the covariates that vary between the curves of the family, as the comparisons
    cvn <- cnames[id]
    cvv <- curvevalues(cvn)
    if (!is.null(cvv) && ncol(cvv) > 1){
      vary <- apply(cvv, 2, function(v) length(unique(v)) > 1)
      if (any(vary)) cvn <- apply(cvv[, vary, drop=FALSE], 1, function(v) paste(colnames(cvv)[vary], v, sep="=", collapse=","))
    }
    curves[[length(curves) + 1]] <- data.frame(key=g, curve=cvn, estimate=e0[id], se=se0[id], ref=seq_along(id) %in% r,
                                               stringsAsFactors=FALSE)
    dt <- difftests(e[id], V[id, id, drop=FALSE], cm$D, adjust, level, nsim, rdf)
    # the compact letter display of the group, from the p-values of all its pairs (contrasts "tukey")
    if (cld){
      pairs <- contrastpairs(cnames[id], contrasts, ref)
      sig <- matrix(FALSE, length(id), length(id))
      sig[t(pairs)] <- dt$table$p.value < 1 - level
      lets[id] <- cldletters(sig, e[id])
    }
    tab <- dt$table
    if (ratio) tab[c("ratio", "ratio.lower", "ratio.upper")] <- exp(tab[c("Estimate", "lower", "upper")])
    ct <- cm$labels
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
  list(table=do.call(rbind, tabs), key=get("key"), header=get("header"), critical=crit, repeated=rep, letters=lets,
       curves=do.call(rbind, curves))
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
    key <- attr(p, "by", exact=TRUE)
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
  # the curves compared, in the families of the merged table
  attr(res, "curves") <- do.call(rbind, lapply(parts, function(p){
    cv <- attr(p, "curves")
    if (is.null(cv)) return(NULL)
    pm <- attr(p, "parm")
    cv$key <- ifelse(cv$key == "", pm, paste(pm, cv$key, sep=","))
    cv
  }))
  # the parameters whose differences are the same in every group of by
  attr(res, "repeatedparms") <- vapply(parts, attr, character(1), "parm")[get("repeated")]
  # the marginal means of each parameter
  ms <- lapply(seq_along(parts), function(i){
    m <- attr(parts[[i]], "means")
    if (is.null(m)) return(NULL)
    m$family <- ifelse(m$family == "", heads[i], paste(heads[i], m$family, sep=", "))
    m
  })
  if (any(!vapply(ms, is.null, logical(1)))){
    cols <- unique(unlist(lapply(ms, names)))
    attr(res, "means") <- do.call(rbind, lapply(Filter(Negate(is.null), ms), function(m){ m[setdiff(cols, names(m))] <- NA; m[cols] }))
    attr(res, "averaged") <- attr(p1, "averaged")
    attr(res, "cld") <- attr(p1, "cld")
  }
  res
}

# the adjustment of partest, with "tukey" for "single-step"
partestadjust <- function(adjust){
  adjust <- match.arg(adjust, c("single-step", "tukey", p.adjust.methods))
  if (adjust == "tukey") "single-step" else adjust
}

# the pairs of curves compared, as the columns of a matrix (first minus second), for the curves named nm
contrastpairs <- function(nm, contrasts, ref){
  nc <- length(nm)
  # "tukey": each later curve minus each earlier one, the change from the earlier, as Tukey of multcomp
  # and the coefficients of a fit (the reverse of pairs() of emmeans)
  if (contrasts == "tukey") return(utils::combn(nc, 2)[2:1, , drop=FALSE])
  if (isreflist(ref)) return(do.call(cbind, lapply(ref, function(r) contrastpairs(nm, contrasts, r))))
  r <- refindex(nm, ref)
  rbind(setdiff(seq_len(nc), r), r)
}

# the covariate values of curves named var=value,var=value (as from newdata): a character matrix with a
# row for each curve and a column for each covariate, or NULL for names of another form
curvevalues <- function(nm){
  parts <- strsplit(nm, ",", fixed=TRUE)
  if (any(lengths(parts) == 0) || !all(grepl("=", unlist(parts), fixed=TRUE))) return(NULL)
  vars <- lapply(parts, function(p) sub("=.*$", "", p))
  if (!all(vapply(vars, identical, logical(1), vars[[1]]))) return(NULL)
  vals <- t(vapply(parts, function(p) sub("^[^=]*=", "", p), character(length(vars[[1]]))))
  if (length(vars[[1]]) == 1) vals <- matrix(vals, ncol=1)
  colnames(vals) <- vars[[1]]
  vals
}

# the reference curve by the level of each covariate: ref a vector or list with an entry for each
# covariate of the curves (named, or in the order of the names of the curves), the level or its
# position among the levels of the curves; covariates that do not vary among the curves (e.g. those of
# by) are not used
refbylevels <- function(nm, ref){
  cv <- curvevalues(nm)
  if (is.null(cv)) stop("a ref with an entry for each covariate needs curves named by their covariates, e.g. from newdata.", call.=FALSE)
  vars <- colnames(cv)
  vary <- vars[apply(cv, 2, function(v) length(unique(v)) > 1)]
  ref <- as.list(ref)
  if (is.null(names(ref)) || all(names(ref) == "")){
    if (!(length(ref) %in% c(length(vars), length(vary))))
      stop("ref must have an entry for each covariate of the curves (", paste(vars, collapse=", "), "), or be named by them.", call.=FALSE)
    names(ref) <- if (length(ref) == length(vars)) vars else vary
  }
  bad <- setdiff(names(ref), vars)
  if (length(bad) > 0) stop("ref names covariates that are not those of the curves: ", paste(bad, collapse=", "),
                            "; the covariates are ", paste(vars, collapse=", "), ".", call.=FALSE)
  miss <- setdiff(vary, names(ref))
  if (length(miss) > 0) stop("ref needs the reference level of ", paste(miss, collapse=", "), ".", call.=FALSE)
  keep <- rep(TRUE, nrow(cv))
  for (v in vary){
    lev <- unique(cv[, v])
    r <- ref[[v]]
    if (length(r) != 1) stop("each entry of ref must be a single level or position.", call.=FALSE)
    target <- if (is.numeric(r)) lev[r] else as.character(r)
    if (is.na(target) || !(target %in% lev))
      stop("the reference of ", v, " must be one of its levels (", paste(lev, collapse=", "), ") or a position from 1 to ", length(lev), ".", call.=FALSE)
    keep <- keep & cv[, v] == target
  }
  r <- which(keep)
  if (length(r) != 1) stop("ref does not identify a single curve.", call.=FALSE)
  r
}

# ref without the entries of the covariates of by, which are the same within each group and not in the
# names of its curves
refwithoutby <- function(ref, by){
  if (isreflist(ref)) return(lapply(ref, refwithoutby, by=by))
  if (is.null(by) || is.null(names(ref))) return(ref)
  ref[!names(ref) %in% by]
}

# several references: an unnamed list, each entry a reference of its own (a position, a name, or a
# level of each covariate)
isreflist <- function(ref) is.list(ref) && (is.null(names(ref)) || all(names(ref) == ""))

# the position of the reference curve ref among the curves named nm: a position or a name, or a level
# of each covariate (a vector or list of length above one, or named), see refbylevels
refindex <- function(nm, ref){
  if (isreflist(ref)) return(unique(unlist(lapply(ref, function(r) refindex(nm, r)))))
  if (length(ref) > 1 || (!is.null(names(ref)) && any(names(ref) != ""))) return(refbylevels(nm, ref))
  if (is.list(ref)) ref <- ref[[1]]
  r <- if (is.character(ref)) match(ref, nm) else ref
  if (length(ref) != 1 || is.na(r) || !(r %in% seq_along(nm)))
    stop("ref must be the position or the name of a curve: one of ", paste(nm, collapse=", "), ".")
  r
}

# the contrasts of the curves named nm: a matrix of weights, a row for each comparison, and its labels.
# "dunnett": each curve minus the reference; "tukey": each pair; "rest": the reference minus the mean of
# the other curves, with equal weights, a single comparison
contrastmatrix <- function(nm, contrasts, ref){
  nc <- length(nm)
  # several references (an unnamed list): the contrasts of each, in one family
  if (isreflist(ref)){
    if (contrasts == "tukey") return(contrastmatrix(nm, contrasts, ref[[1]]))
    parts <- lapply(ref, function(r) contrastmatrix(nm, contrasts, r))
    D <- do.call(rbind, lapply(parts, `[[`, "D"))
    lab <- unlist(lapply(parts, `[[`, "labels"))
    keep <- !duplicated(lab)
    return(list(D=D[keep, , drop=FALSE], labels=lab[keep]))
  }
  if (contrasts == "rest"){
    r <- refindex(nm, ref)
    D <- matrix(-1/(nc - 1), 1, nc)
    D[1, r] <- 1
    return(list(D=D, labels=paste(nm[r], "- rest")))
  }
  pairs <- contrastpairs(nm, contrasts, ref)
  list(D=pairmatrix(pairs, nc), labels=paste(nm[pairs[1, ]], "-", nm[pairs[2, ]]))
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
                          byheader=NULL, repeated=FALSE, bynames=NULL, compared=NULL, interaction=FALSE){
  attr(res, "what") <- what
  attr(res, "fitcall") <- fit$call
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
  attr(res, "interaction") <- interaction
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
# contrast, estimate, SE, the statistic, the confidence limits and p.value; with ratios, the ratio
# and its confidence limits instead of the limits of the difference
partestcells <- function(x, digits=3, rows=seq_len(nrow(x))){
  d <- as.data.frame(x)
  ratio <- "ratio" %in% names(d)
  sn <- if (is.null(attr(x, "rdf"))) "z.ratio" else "t.ratio"
  # formatted within each block, so that the small estimates of one block (e.g. interactions) do not
  # change the format of the others
  by <- attr(x, "by", exact=TRUE)
  blk <- if (is.null(by)) rep("", nrow(d)) else by
  fmt <- function(v){
    out <- character(length(v))
    for (g in unique(blk)){
      i <- which(blk == g)
      out[i] <- ifelse(is.na(v[i]), "NA", format(v[i], digits=digits, trim=TRUE))
    }
    out
  }
  fmtp <- function(p) ifelse(is.na(p), "NA", ifelse(p < 1e-4, "<.0001", sprintf("%.4f", p)))
  # the contrast without the level or quantity, which heads its block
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
  # the p-value in the right-most column
  tab <- tab[c(setdiff(names(tab), "p.value"), "p.value")]
  g0 <- if (is.null(by)) rep("", nrow(tab)) else by
  # the labels of each block, compact with several covariates, and its reference curve
  idx <- split(seq_len(nrow(tab)), factor(g0, levels=unique(g0)))
  disp <- lapply(idx, function(i) contrastdisplay(tab$contrast[i], attr(x, "contrasts")))
  for (k in seq_along(idx)) tab$contrast[idx[[k]]] <- disp[[k]]$labels
  tab <- tab[rows, , drop=FALSE]
  g <- g0[rows]
  h <- if (is.null(by)) rep("", length(rows)) else hd[rows]
  out <- lapply(split(tab, factor(g, levels=unique(g))), function(t){ rownames(t) <- NULL; t })
  # the blocks shown are among those of all the rows, in the same order
  shown <- match(unique(g), unique(g0))
  for (k in seq_along(out)){
    attr(out[[k]], "reference") <- disp[[shown[k]]]$reference
    attr(out[[k]], "colname") <- disp[[shown[k]]]$colname
    # with Dunnett's contrasts, the estimate of the reference curve, to read the differences against
    if (identical(attr(x, "contrasts"), "dunnett") && !is.null(disp[[shown[k]]]$reference))
      attr(out[[k]], "refestimate") <- referenceestimate(x, unique(g0)[shown[k]], digits)
  }
  names(out) <- h[!duplicated(g)]
  out
}

# the estimate of the reference curve of family fam (its key) of a partestTMB object, with its unadjusted
# confidence limits, on the scale of the response (through the inverse link of the parameter), as text:
# "estimate 124.4, 95% CI 114.5 to 134.4"; NULL if the curves were not recorded. Not a test: it is not
# among the comparisons, nor counted in their adjustment
referenceestimate <- function(x, fam, digits=3){
  cv <- attr(x, "curves")
  if (is.null(cv)) return(NULL)
  i <- which(cv$ref & cv$key == fam)
  if (length(i) != 1) return(NULL)
  rdf <- attr(x, "rdf")
  lev <- attr(x, "level")
  z <- if (is.null(rdf)) stats::qnorm((1 + lev)/2) else stats::qt((1 + lev)/2, rdf)
  v <- cv$estimate[i] + c(0, -z, z)*cv$se[i]
  lnk <- if (is.null(cv$link)) "identity" else cv$link[i]
  if (!is.na(lnk) && lnk != "identity") v <- linkfun(linkindex(lnk), v, inverse=TRUE)
  v <- c(v[1], sort(v[2:3]))
  f <- vapply(signif(v, digits + 1), format, character(1))
  paste("estimate ", f[1], ", ", format(100*lev), "% CI ", f[2], " to ", f[3], sep="")
}

# the labels of the contrasts of a block of partest as printed, and its reference curve: with curves
# named by several covariates (Genotype=Lynx,Soil=Loamy), the values only, with the names of the
# covariates heading the column; for Dunnett's contrasts only the curve compared with the reference,
# which is given once. With a single covariate, the labels as they are (trt=0.3 - trt=0.1)
contrastdisplay <- function(cn, contrasts){
  sides <- strsplit(cn, " - ", fixed=TRUE)
  out <- list(labels=cn, reference=NULL, colname="contrast")
  if (!all(lengths(sides) == 2)) return(out)
  left <- vapply(sides, `[`, character(1), 1)
  right <- vapply(sides, `[`, character(1), 2)
  rest <- identical(contrasts, "rest")
  refname <- if (identical(contrasts, "dunnett") && length(unique(right)) == 1) right[1] else if (rest && length(unique(left)) == 1) left[1]
  cvl <- curvevalues(left)
  cvr <- if (!rest) curvevalues(right)
  if (!is.null(refname)){
    rv <- curvevalues(refname)
    out$reference <- if (is.null(rv)) refname else paste(colnames(rv), rv[1, ], sep="=", collapse=", ")
  }
  if (is.null(cvl) || ncol(cvl) < 2 || (!rest && (is.null(cvr) || !identical(colnames(cvr), colnames(cvl))))) return(out)
  vals <- function(cv) apply(cv, 1, paste, collapse=",")
  out$colname <- paste(colnames(cvl), collapse=",")
  # Dunnett's contrasts with a single reference show only the curve compared; with several, both
  out$labels <- if (identical(contrasts, "dunnett") && !is.null(refname)) vals(cvl) else if (rest) paste(vals(cvl), "- rest") else paste(vals(cvl), "-", vals(cvr))
  out
}

# the footnotes of a partestTMB object, as in emmeans
partestnotes <- function(x){
  dun <- identical(attr(x, "contrasts"), "dunnett")
  rest <- identical(attr(x, "contrasts"), "rest")
  adj <- attr(x, "adjust")
  by <- attr(x, "by", exact=TRUE)
  pm <- partestmethod(x)
  m <- pm$m
  method <- pm$method
  ratio <- "ratio" %in% names(x)
  rp <- attr(x, "repeatedparms")
  c(if (rest) paste("rest: the mean of the other curves", if (!is.null(by)) paste(" of each", attr(x, "byname")), ", with equal weights",
                    if (ratio) "; the ratio is to their geometric mean", ".", sep=""),
    if (ratio && anyNA(x$ratio)) "For the parameters with the log link (those with a ratio), the estimates are differences on the log scale (log ratios), and the confidence limits are those of the ratios."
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

# the title of the means of a partestTMB object: the marginal means (average), or the estimates of the
# curves (cld)
partestmeanstitle <- function(x){
  av <- attr(x, "averaged")
  if (is.null(av)) paste("Estimates of ", attr(x, "what"), if (isTRUE(attr(x, "cld"))) ", with a compact letter display", sep="")
  else paste("Marginal means of ", attr(x, "what"), ", averaged over ", paste(av, collapse=" and "), " with equal weights",
             if (isTRUE(attr(x, "cld"))) ", with a compact letter display", sep="")
}

# the cells of the means of a partestTMB object, formatted with digits significant digits: a list of
# character data frames, one for each family (named by it), with the columns curve, mean, SE, the
# confidence limits, the exponentiated mean and limits for the log scale, and the letters aligned in
# columns (group)
partestmeanscells <- function(x, digits=3){
  m <- attr(x, "means")
  fmt <- function(v) ifelse(is.na(v), "NA", format(v, digits=digits))
  fam <- factor(m$family, levels=unique(m$family))
  out <- lapply(split(m, fam), function(mg){
    t <- data.frame(curve=mg$curve, mean=fmt(mg$mean), SE=fmt(mg$SE), lower.CL=fmt(mg$lower), upper.CL=fmt(mg$upper),
                    stringsAsFactors=FALSE)
    if ("exp.mean" %in% names(mg)) t[c("exp(mean)", "exp.lower", "exp.upper")] <- lapply(mg[c("exp.mean", "exp.lower", "exp.upper")], fmt)
    if ("group" %in% names(mg)) t$group <- cldalign(mg$group)
    rownames(t) <- NULL
    t
  })
  names(out) <- levels(fam)
  out
}

# the adjustment of a partestTMB object, as the notes name it, and the number of comparisons per family
partestmethod <- function(x){
  adj <- attr(x, "adjust")
  by <- attr(x, "by", exact=TRUE)
  rest <- identical(attr(x, "contrasts"), "rest")
  dun <- identical(attr(x, "contrasts"), "dunnett")
  list(method=if (adj == "single-step") (if (rest) "single-step" else paste("single-step (", if (dun) "Dunnett" else "Tukey", ")", sep="")) else adj,
       m=if (is.null(by)) nrow(x) else { tb <- sort(unique(as.vector(table(by)))); if (length(tb) == 1) tb else paste(paste(tb[-length(tb)], collapse=", "), "or", tb[length(tb)]) },
       per=if (!is.null(by)) paste(" per", attr(x, "byname")) else "")
}

# the notes below the means of a partestTMB object: the confidence limits, and the meaning of the letters
partestmeansnotes <- function(x){
  pm <- partestmethod(x)
  alpha <- format(1 - attr(x, "level"))
  c(paste("Confidence limits of the means: unadjusted, ", format(attr(x, "level")), ".", sep=""),
    if ("exp.mean" %in% names(attr(x, "means"))) "Means on the log scale, with exp(mean) and its limits on the original scale.",
    if (isTRUE(attr(x, "cld")))
      c(paste("Curves sharing a letter do not differ significantly at the ", alpha, " level (",
              if (attr(x, "adjust") == "none") paste("unadjusted p-values of ", pm$m, " comparisons", sep="")
              else paste(pm$method, " method for ", pm$m, " comparisons", sep=""), pm$per, ").", sep=""),
        if (attr(x, "adjust") == "none") "The letters come from unadjusted p-values: they do not control the familywise error rate."))
}

# the title of a partestTMB object
partesttitle <- function(x){
  dun <- identical(attr(x, "contrasts"), "dunnett")
  lnk <- attr(x, "link")
  rest <- identical(attr(x, "contrasts"), "rest")
  paste(if (isTRUE(attr(x, "interaction"))) paste("Interaction contrasts: ", if (rest) "the reference minus the mean of the other curves" else if (dun) "the differences to the reference" else "the pairwise differences",
                                                  ", compared between the groups of ", paste(attr(x, "bynames"), collapse=" and "), sep="")
        else if (rest) "Differences of the reference from the mean of the other curves" else if (dun) "Differences to the reference" else "Pairwise differences", " of ", attr(x, "what"),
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
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "print"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "print")
  # marginal means first, as emmeans
  m <- attr(x, "means")
  if (!is.null(m)){
    cat(partestmeanstitle(x), ":\n\n", sep="")
    blocks <- partestmeanscells(x, digits)
    for (i in seq_along(blocks)){
      g <- names(blocks)[i]
      if (g != "") cat(g, ":\n", sep="")
      t <- blocks[[i]]
      t$curve <- format(t$curve, justify="left")
      names(t)[1] <- format("curve", width=max(nchar(t$curve)))
      print(t, row.names=FALSE, right=TRUE)
      cat("\n")
    }
    cat(paste(partestmeansnotes(x), collapse="\n"), "\n\n", sep="")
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
    ref <- attr(t, "reference")
    if (!is.null(ref)) cat("Reference: ", ref, if (!is.null(attr(t, "refestimate"))) paste(" (", attr(t, "refestimate"), ")", sep=""), "\n", sep="")
    cname <- if (is.null(attr(t, "colname"))) "contrast" else attr(t, "colname")
    t$contrast <- format(t$contrast, width=nchar(cname), justify="left")
    names(t)[1] <- format(cname, width=max(nchar(t$contrast)))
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
#' table below it. With the compact letter display (\code{cld=TRUE}), the means with their letters are
#' a tabular above the comparisons, in the same table.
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
#' @param means Logical or NULL. If TRUE, the table of the means (the estimates of the curves, or
#'   their marginal means with \code{average}) above the comparisons, with the letters of the compact
#'   letter display (\code{cld=TRUE} in \code{\link{partest}}) in the column Group; NULL (default) for
#'   TRUE with cld, FALSE otherwise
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
toLatex.partestTMB <- function(object, digits=3, caption=NULL, label=NULL, sideways=NULL, textwidth=345, placement="htbp", file=NULL, means=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "toLatex"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "toLatex")
  esc <- function(s){
    s <- gsub("\\", "\\textbackslash{}", s, fixed=TRUE)
    s <- gsub("([&%$#_{}])", "\\\\\\1", s)
    s <- gsub("~", "\\textasciitilde{}", s, fixed=TRUE)
    gsub("^", "\\textasciicircum{}", s, fixed=TRUE)
  }
  num <- function(v) sub("^<", "$<$", sub("^-", "$-$", v))
  # the rows of a tabular from blocks of cells, each block under its heading
  body <- function(blocks, cell, nc) unlist(lapply(seq_along(blocks), function(i){
    b <- names(blocks)[i]
    c(if (b != "") c(if (i > 1) "\\midrule", paste("\\multicolumn{", nc, "}{l}{\\textit{", esc(b), "}} \\\\", sep="")),
      cell(blocks[[i]]))
  }))
  tabular <- function(heads, rows){
    nc <- length(heads)
    c(paste("\\begin{tabular}{l", strrep("r", nc - 1), "}", sep=""), "\\toprule", paste(paste(heads, collapse=" & "), "\\\\"),
      "\\midrule", rows, "\\bottomrule", "\\end{tabular}")
  }
  # the width of a table in pt, from the characters of the widest cell of each column
  width <- function(heads, all){
    w <- vapply(seq_along(heads), function(j) max(nchar(c(gsub("$", "", heads[j], fixed=TRUE), all[[j]]))), numeric(1))
    5*sum(w) + 12*length(heads)
  }
  # the comparisons
  blocks <- partestcells(object, digits)
  # the reference curves, in the notes below the table
  refs <- unique(unlist(lapply(seq_along(blocks), function(i){
    r <- attr(blocks[[i]], "reference")
    re <- attr(blocks[[i]], "refestimate")
    if (is.null(r)) return(NULL)
    if (is.null(re)) r else paste(if (length(blocks) > 1 && names(blocks)[i] != "") paste(names(blocks)[i], ": ", sep=""), r, " (", re, ")", sep="")
  })))
  cnames <- unique(vapply(blocks, function(b) if (is.null(attr(b, "colname"))) "contrast" else attr(b, "colname"), character(1)))
  all <- do.call(rbind, unname(blocks))
  heads <- c(if (length(cnames) == 1 && cnames != "contrast") cnames else "Contrast", "Estimate", "SE", if (is.null(attr(object, "rdf"))) "$z$" else "$t$",
             if ("ratio" %in% names(all)) "Ratio", "Lower", "Upper", "$p$")
  nc <- ncol(all)
  cell <- function(t){
    t$contrast <- gsub(" - ", " $-$ ", esc(t$contrast), fixed=TRUE)
    t[-1] <- lapply(t[-1], num)
    paste(do.call(paste, c(t, sep=" & ")), "\\\\")
  }
  wd <- width(heads, all)
  # the means above the comparisons, with the letters of the compact letter display; by default with cld
  if (is.null(means)) means <- isTRUE(attr(object, "cld"))
  mtab <- NULL
  if (means && !is.null(attr(object, "means"))){
    mb <- partestmeanscells(object, digits)
    mall <- do.call(rbind, unname(mb))
    mheads <- c("Curve", "Mean", "SE", "Lower", "Upper", if ("exp(mean)" %in% names(mall)) c("exp(Mean)", "Lower", "Upper"),
                if ("group" %in% names(mall)) "Group")
    mcell <- function(t){
      t$curve <- esc(t$curve)
      # the letters aligned in columns, a missing letter as space of its width
      if ("group" %in% names(t))
        t$group <- vapply(strsplit(t$group, ""), function(l)
          paste("\\texttt{", paste(ifelse(l == " ", "\\phantom{x}", l), collapse=""), "}", sep=""), character(1))
      nums <- !names(t) %in% c("curve", "group")
      t[nums] <- lapply(t[nums], num)
      paste(do.call(paste, c(t, sep=" & ")), "\\\\")
    }
    mtab <- c(tabular(mheads, body(mb, mcell, length(mheads))), "", "\\medskip")
    wd <- max(wd, width(mheads, mall))
  }
  if (is.null(sideways)) sideways <- wd > textwidth
  env <- if (sideways) "sidewaystable" else "table"
  out <- c(paste("% needs \\usepackage{booktabs}", if (sideways) " and \\usepackage{rotating}", sep=""),
           paste("\\begin{", env, "}", if (!sideways) paste("[", placement, "]", sep=""), sep=""),
           "\\centering",
           paste("\\caption{", if (is.null(caption)) esc(partesttitle(object)) else caption, "}", sep=""),
           if (!is.null(label)) paste("\\label{", label, "}", sep=""),
           mtab,
           tabular(heads, body(blocks, cell, nc)),
           "",
           paste("\\par\\smallskip{\\footnotesize ", esc(paste(c(if (length(refs) > 0) paste("Reference: ", paste(refs, collapse="; "), ".", sep=""),
                                                             if (!is.null(mtab)) partestmeansnotes(object), partestnotes(object)), collapse=" ")), "}", sep=""),
           paste("\\end{", env, "}", sep=""))
  out <- structure(out, class="Latex")
  if (!is.null(file)){
    writeLines(out, file)
    return(invisible(out))
  }
  out
}
