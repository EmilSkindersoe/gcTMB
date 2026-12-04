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
#' standard errors are those of the estimates: for the population curves of new groups of a model with
#' random effects, and with \code{residual=TRUE} in timeto, the variance of the random effects and of
#' the residual of the timeto object is left out, as the curves differ by the covariates only. These
#' comparisons are exploratory: with \code{b1type="rate"} in \code{\link{gcTMB}}, the maximum growth rate
#' is a parameter of the model, with likelihood ratio tests in \code{\link{anova.gcTMB}}, random effects
#' and covariates of its own, and profile intervals.
#'
#' Without \code{newdata}, the curves are those of every combination of the levels of the categorical
#' covariates of \code{parm}, with its numeric covariates at their means, as the default of
#' \code{\link{timeto}}; the other covariates of fform do not change the parameter.
#'
#' The printed table can be written as a LaTeX table by \code{toLatex}, with the rules of the booktabs
#' package. A table wider than the text, estimated from the number of characters of its columns, is
#' set as a \code{sidewaystable} of the rotating package, turned by 90 degrees on its page.
#'
#' @param x A gcTMB object, the result of \code{\link{gcTMB}}; a timetoTMB or maxrateTMB object, the
#'   result of \code{\link{timeto}} or \code{\link{maxrate}}; or for print, a partestTMB object.
#' @param newdata Data frame or NULL. The values of the covariates in fform, one row for each curve to
#'   compare; the rows are named as in \code{\link{timeto}}. NULL (default) for every combination of the
#'   levels of the categorical covariates of \code{parm}, see Details.
#' @param parm Character string. For a gcTMB object, the parameter to compare, "b1" to "b5". For a timetoTMB
#'   object, the levels to compare, e.g. \code{50} or \code{"50\%"} (or \code{"y=10"} for absolute
#'   levels), and for a maxrateTMB object the quantities, "tmax", "rate" or "fraction"; NULL (default)
#'   for all of them.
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
#' @param ratio Logical. For timetoTMB and maxrateTMB objects: if TRUE, the differences of the logs of
#'   the estimates, with the ratios and their confidence limits; the estimates must be positive.
#'   FALSE (default) for the differences on the scale of the estimates.
#' @param ... Not used by partest. For print with \code{latex=TRUE}, the arguments of \code{\link{toLatex.partestTMB}}.
#'
#' @return A data frame of class partestTMB with a row for each comparison, named "a - b" (preceded
#'   by the level or quantity for timetoTMB and maxrateTMB objects, e.g. "rate: a - b"): the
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
partest.gcTMB <- function(x, newdata=NULL, parm="b1", contrasts=c("dunnett", "tukey"), ref=1, adjust="single-step", level=0.95, nsim=1e5, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "partest")
  k <- match(parm, paste("b", 1:5, sep=""))
  if (length(parm) != 1 || is.na(k)) stop("parm must be one of b1, b2, b3, b4 and b5.")
  contrasts <- match.arg(contrasts)
  adjust <- partestadjust(adjust)
  if (is.null(newdata)){
    newdata <- newdatagrid(x, parm=k)
    if (is.null(newdata)) stop(parm, " has no covariates in fform: there are no curves to compare. Give them in newdata.")
  }
  # the linear function of the coefficients for each row, named as the curves of timeto
  L <- newdatacurves(x, newdata, groups=FALSE)
  nc <- length(L)
  if (nc < 2) stop("newdata must have at least two rows to compare.")
  Lk <- t(vapply(L, function(Li) Li[k, ], numeric(ncol(L[[1]]))))
  free <- which(!x$fix)
  if (all(Lk[, free, drop=FALSE] == 0)) stop(parm, " has no estimated coefficients.")
  pv <- x$start
  nb <- length(free)
  pv[free] <- x$sdrl$par.fixed[seq_len(nb)]
  vc <- fixedcov(x)[seq_len(nb), seq_len(nb), drop=FALSE]
  pairs <- contrastpairs(names(L), contrasts, ref)
  D <- pairmatrix(pairs, nc)
  if (all(D %*% Lk == 0)) stop(parm, " is the same for all rows of newdata: it has no covariates that differ between them.")
  e <- as.vector(Lk %*% pv)
  V <- Lk[, free, drop=FALSE] %*% vc %*% t(Lk[, free, drop=FALSE])
  dt <- difftests(e, V, D, adjust, level, nsim, waldrdf(x))
  res <- dt$table
  lnk <- x$link[[parm]]
  if (identical(lnk, "log")) res[c("ratio", "ratio.lower", "ratio.upper")] <- exp(res[c("Estimate", "lower", "upper")])
  rownames(res) <- paste(names(L)[pairs[1, ]], "-", names(L)[pairs[2, ]])
  partestresult(res, x, what=paste(parm, " (", parmmeaning(x, k), ")", sep=""), parm=parm, meaning=parmmeaning(x, k),
                link=lnk, contrasts=contrasts, adjust=adjust, level=level, critical=dt$critical, by=NULL)
}

#' @rdname partest
#' @export
partest.timetoTMB <- function(x, parm=NULL, contrasts=c("dunnett", "tukey"), ref=1, adjust="single-step", level=0.95, nsim=1e5, ratio=FALSE, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "partest")
  if (is.numeric(parm)) parm <- if (identical(x$type, "absolute")) paste("y=", parm, sep="") else paste(parm, "%", sep="")
  partestestimates(x, x$cmpvariance, names(x$curves), "level", parm, match.arg(contrasts), ref, adjust, level, nsim, ratio,
                   what=if (identical(x$type, "absolute")) "the times to reach the responses" else "the times to reach the levels of the asymptote")
}

#' @rdname partest
#' @export
partest.maxrateTMB <- function(x, parm=NULL, contrasts=c("dunnett", "tukey"), ref=1, adjust="single-step", level=0.95, nsim=1e5, ratio=FALSE, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "partest")
  partestestimates(x, x$variance, names(x$curves)[x$curve], "quantity", parm, match.arg(contrasts), ref, adjust, level, nsim, ratio,
                   what="the time (tmax), value (rate) and fraction of the asymptote (fraction) at the maximum growth rate")
}

# comparisons of the estimates of a timetoTMB or maxrateTMB object between their curves (named cnames,
# one per estimate), within each level or quantity (by), with the covariance V of the estimates
partestestimates <- function(x, V, cnames, byname, parm, contrasts, ref, adjust, level, nsim, ratio, what){
  adjust <- partestadjust(adjust)
  fit <- x$fit
  est <- x$estimates
  if (is.null(V)) V <- x$variance
  if (is.null(cnames) || all(cnames == "")) stop("x has a single curve: there are no curves to compare.")
  # the level or quantity of each estimate: its name without the name of the curve
  fam <- ifelse(cnames == "", names(est), substr(names(est), 1, nchar(names(est)) - nchar(cnames) - 1))
  fams <- unique(fam)
  if (!is.null(parm)){
    bad <- setdiff(parm, fams)
    if (length(bad) > 0) stop("parm must be among ", paste(fams, collapse=", "), ": not ", paste(bad, collapse=", "), ".")
    fams <- fams[fams %in% parm]
  }
  if (ratio){
    use <- fam %in% fams & !is.na(est)
    if (any(est[use] <= 0)) stop("ratio=TRUE needs positive estimates.")
  }
  tabs <- list()
  crit <- numeric(0)
  for (f in fams){
    id <- which(fam == f)
    if (length(id) < 2) next
    e <- est[id]
    Vf <- V[id, id, drop=FALSE]
    if (ratio){
      Vf <- Vf / outer(e, e)
      e <- log(e)
    }
    pairs <- contrastpairs(cnames[id], contrasts, ref)
    dt <- difftests(e, Vf, pairmatrix(pairs, length(id)), adjust, level, nsim, waldrdf(fit))
    tab <- dt$table
    if (ratio) tab[c("ratio", "ratio.lower", "ratio.upper")] <- exp(tab[c("Estimate", "lower", "upper")])
    rownames(tab) <- paste(f, ": ", cnames[id][pairs[1, ]], " - ", cnames[id][pairs[2, ]], sep="")
    attr(tab, "by") <- rep(f, nrow(tab))
    tabs[[f]] <- tab
    crit[f] <- dt$critical
  }
  if (length(tabs) == 0) stop("x has fewer than two curves for each ", byname, ": there are no curves to compare.")
  by <- unlist(lapply(tabs, attr, "by"), use.names=FALSE)
  res <- do.call(rbind, unname(tabs))
  partestresult(res, fit, what=what, parm=names(tabs), meaning=NULL, link=if (ratio) "log" else "identity",
                contrasts=contrasts, adjust=adjust, level=level, critical=crit, by=by, byname=byname, ratio=ratio)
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
partestresult <- function(res, fit, what, parm, meaning, link, contrasts, adjust, level, critical, by, byname=NULL, ratio=FALSE){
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
  lapply(split(tab, factor(g, levels=unique(g))), function(t){ rownames(t) <- NULL; t })
}

# the footnotes of a partestTMB object, as in emmeans
partestnotes <- function(x){
  dun <- identical(attr(x, "contrasts"), "dunnett")
  adj <- attr(x, "adjust")
  by <- attr(x, "by")
  m <- if (is.null(by)) nrow(x) else max(table(by))
  method <- if (adj == "single-step") paste("single-step (", if (dun) "Dunnett" else "Tukey", ")", sep="") else adj
  ratio <- "ratio" %in% names(x)
  c(if (ratio) "Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios."
    else if (!identical(attr(x, "link"), "identity") && !is.null(attr(x, "link"))) paste("Results are given on the ", attr(x, "link"), " scale.", sep=""),
    if (is.null(attr(x, "rdf"))) "Wald z tests." else paste("Wald t tests on ", attr(x, "rdf"), " degrees of freedom.", sep=""),
    paste("Confidence level used: ", format(attr(x, "level")), ".", sep=""),
    if (adj == "single-step") paste("Conf-level adjustment: ", method, " method for ", m, " comparisons", if (!is.null(by)) paste(" per", attr(x, "byname")), ".", sep=""),
    paste("P value adjustment: ", if (adj == "none") "none" else paste(method, " method for ", m, " tests", if (!is.null(by)) paste(" per", attr(x, "byname")), sep=""), ".", sep=""))
}

# the title of a partestTMB object
partesttitle <- function(x){
  dun <- identical(attr(x, "contrasts"), "dunnett")
  lnk <- attr(x, "link")
  paste(if (dun) "Differences to the reference" else "Pairwise differences", " of ", attr(x, "what"),
        if (is.null(attr(x, "by")) && !is.null(lnk) && !identical(lnk, "identity")) paste(" on the scale of its ", lnk, " link", sep=""), sep="")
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
  cat(partesttitle(x), ":\n\n", sep="")
  k <- printrows(n, nrow(x))
  # the comparisons left out that are significant at the level of the confidence limits
  nsig <- sum(x$p.value[-seq_len(k)] < 1 - attr(x, "level"), na.rm=TRUE)
  blocks <- partestcells(x, digits, seq_len(k))
  for (i in seq_along(blocks)){
    b <- names(blocks)[i]
    if (b != "") cat(attr(x, "byname"), " = ", b, ":\n", sep="")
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
    c(if (b != "") c(if (i > 1) "\\midrule", paste("\\multicolumn{", nc, "}{l}{\\textit{", esc(attr(object, "byname")), " = ", esc(b), "}} \\\\", sep="")),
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
