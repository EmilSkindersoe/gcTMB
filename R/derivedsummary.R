#' Summaries of the maximum growth rate, times to reach levels and areas under the curves
#'
#' @description
#' \strong{Colours:} \code{options(gcTMB.colour = FALSE)} turns off the colours of the printed
#' summary (\code{TRUE} turns them on), as does the environment variable \code{NO_COLOR}; they are
#' those of \code{\link{summary.gcTMB}}: intercepts yellow, contrasts cyan and interactions magenta.
#'
#' summary of the results of \code{\link{maxrate}}, \code{\link{timeto}} and \code{\link{auc}} for
#' the default curves (no curves and no newdata given) expresses the estimates of each quantity as
#' the coefficients of \code{\link{summary.gcTMB}}: an intercept, the estimate of the curve of the
#' reference levels (the first level of each categorical covariate); for each other level, its
#' contrast, the difference to the reference with the other covariates at their reference levels;
#' and the interactions, differences of these differences, e.g. for two factors A and B the
#' difference of the contrast of a level of A between a level of B and the reference of B. With Wald
#' tests that they are zero, as in \code{\link{summary.gcTMB}}: the z value, or the t value with
#' small-sample inference, without significance stars. By default (\code{pinteractions=FALSE} in
#' \code{\link{maxrate}}, \code{\link{timeto}} and \code{\link{auc}}) the table gives the intercepts and
#' contrasts only: the interactions are estimated, and the contrasts are those of the full factorial,
#' but they are neither shown nor tested, and a line says how many there are. With
#' \code{pinteractions=TRUE}, the printed table gives the two-way interactions too; interactions of
#' three or more covariates are left out of it (a line says how many) and are in
#' \code{summary(x)$coefficients}.
#'
#' @details The coefficients are an exact reparametrisation of the estimates of the curves, for each
#' quantity: with q the estimates of the curves of all combinations of the levels and X the design
#' matrix of the full factorial with treatment contrasts (one row and one column for each curve),
#' the coefficients are X^-1 q, with covariance X^-1 V X^-T from the covariance V of q
#' (\code{vcov}). Because the quantities are nonlinear functions of the parameters b1-b5, they have
#' interactions also when fform has none, e.g. \code{b1 + b2 ~ trt + side}: with \code{pinteractions=TRUE}
#' the summary gives all the interactions of the categorical covariates, which reproduce the estimate
#' of every curve (the print shows those of two covariates), and small interactions of a model without
#' them show the nonlinearity. They are often significant and still too small to matter, which is why
#' they are not shown by default. The time of the maximum growth rate (tmax) is often the timing
#' parameter b2 itself, so its interactions are exactly 0, with NaN standard errors and NA tests, when
#' the model has none on b2, see \code{\link{maxrate}}. Numeric covariates are at
#' their medians in the fitted data, as in the default curves, and are not in the table.
#'
#' For curves given by newdata or curves, or with \code{random=TRUE}, the summary is the table of the
#' estimates of the curves as they are, one row for each, with the same tests; contrasts between
#' them, adjusted for their number, are given by \code{\link{partest}}.
#'
#' @param object A maxrateTMB, timetoTMB or aucTMB object.
#' @param x A summary of one of them.
#' @param digits Integer. Number of significant digits in the printed output.
#' @param n Integer or NULL. The maximum number of coefficients printed, as for
#'   \code{\link{print.summary.gcTMB}}.
#' @param ... Not used.
#' @return A summary.estimatesTMB object: a list with \code{coefficients}, the table of estimates,
#'   standard errors and tests; \code{coeftype}, the kind of each row ("intercept", "contrast",
#'   "interaction", or "curve" for the estimates of curves as they are); \code{order}, the number of
#'   covariates of each row's term (0 for intercepts and curves, 2 for two-way interactions); \code{quantity}, the quantity
#'   of each row; \code{contrasts}, TRUE for the coefficients of the default curves; \code{reference},
#'   the reference levels; \code{pinteractions}, whether the interactions are shown, and \code{ninteraction},
#'   the number of them; \code{held}, the values of the covariates that do not vary; and the title.
#' @seealso \code{\link{partest}} for adjusted comparisons of the curves.
#' @examples
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
#' summary(maxrate(fit))
#' summary(timeto(fit, c(50, 90)))
#' # the estimates of given curves, as they are
#' summary(maxrate(fit, newdata=data.frame(trt=c("0.1", "0.8"))))
#' @name estimates-summary
#' @aliases summary.maxrateTMB summary.timetoTMB summary.aucTMB print.summary.estimatesTMB
NULL

#' @rdname estimates-summary
#' @export
summary.maxrateTMB <- function(object, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "summary"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "summary")
  summaryestimates(object, names(object$curves)[object$curve], fun="maxrate",
                   "Time of the maximum growth rate (tmax), maximum growth rate (rate) and fraction of the asymptote reached at tmax (fraction)")
}

#' @rdname estimates-summary
#' @export
summary.timetoTMB <- function(object, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "summary"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "summary")
  summaryestimates(object, names(object$curves), fun="timeto",
                   if (identical(object$type, "absolute")) "Times to reach the responses" else "Times to reach the levels of the asymptote")
}

#' @rdname estimates-summary
#' @export
summary.aucTMB <- function(object, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "summary"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "summary")
  summaryestimates(object, names(object$curves), fun="auc", "Areas under the curves between the times [from,to]")
}

# the summary of the estimates of a maxrateTMB, timetoTMB or aucTMB object, with cnames the name of the
# curve of each estimate: for the default curves (a grid of the levels of the categorical covariates,
# population curves) the coefficients of the full factorial with treatment contrasts within each
# quantity, otherwise the estimates as they are
summaryestimates <- function(x, cnames, title, fun){
  est <- x$estimates
  V <- x$variance
  if (is.null(cnames)) cnames <- rep("", length(est))
  # the quantity of each estimate: its name without the name of the curve
  qlab <- ifelse(cnames == "", names(est), substr(names(est), 1, nchar(names(est)) - nchar(cnames) - 1))
  cd <- x$curvedata
  vary <- if (!is.null(cd)) names(cd)[vapply(cd, function(v) length(unique(v)) > 1, logical(1))] else character(0)
  grid <- isTRUE(x$grid) && !isTRUE(x$random) && length(vary) > 0
  wdf <- waldrdf(x$fit)
  held <- NULL
  reference <- NULL
  if (grid){
    held <- cd[1, setdiff(names(cd), vary), drop=FALSE]
    form <- stats::as.formula(paste("~", paste("`", vary, "`", sep="", collapse="*")))
    ord <- attr(stats::terms(form), "order")
    rows <- list()
    for (q in unique(qlab)){
      id <- which(qlab == q)
      cells <- cd[id, vary, drop=FALSE]
      for (v in vary) cells[[v]] <- factor(cells[[v]], levels=unique(cd[[v]]))
      X <- stats::model.matrix(form, cells)
      M <- solve(X)
      b <- as.vector(M %*% est[id])
      vb <- M %*% V[id, id, drop=FALSE] %*% t(M)
      a <- attr(X, "assign")
      cn <- gsub("`", "", colnames(X), fixed=TRUE)
      o <- c(0L, ord)[a + 1L]
      rows[[q]] <- list(b=b, se=suppressWarnings(sqrt(diag(vb))), name=paste(q, cn, sep=":"), q=rep(q, length(b)),
                        type=ifelse(a == 0, "intercept", ifelse(o == 1L, "contrast", "interaction")), order=o)
    }
    reference <- vapply(vary, function(v) as.character(unique(cd[[v]])[1]), character(1))
    b <- unlist(lapply(rows, `[[`, "b"), use.names=FALSE)
    se <- unlist(lapply(rows, `[[`, "se"), use.names=FALSE)
    nm <- unlist(lapply(rows, `[[`, "name"), use.names=FALSE)
    quantity <- unlist(lapply(rows, `[[`, "q"), use.names=FALSE)
    type <- unlist(lapply(rows, `[[`, "type"), use.names=FALSE)
    order <- unlist(lapply(rows, `[[`, "order"), use.names=FALSE)
    # without pinteractions=TRUE, the interactions are estimated (the contrasts are those of the full
    # factorial) but neither shown nor tested
    nint <- sum(order >= 2)
    if (!isTRUE(x$pinteractions)){
      keep <- order < 2
      b <- b[keep]; se <- se[keep]; nm <- nm[keep]; quantity <- quantity[keep]; type <- type[keep]; order <- order[keep]
    }
  } else {
    # the estimates grouped by quantity, the curves in their order within each
    o <- order(match(qlab, unique(qlab)))
    b <- unname(est)[o]
    se <- suppressWarnings(sqrt(diag(V)))[o]
    nm <- names(est)[o]
    quantity <- qlab[o]
    type <- rep("curve", length(b))
    order <- rep(0L, length(b))
  }
  stat <- b/se
  stat[!is.finite(se) | se <= 0] <- NA
  pval <- if (is.null(wdf)) 2*stats::pnorm(-abs(stat)) else 2*stats::pt(-abs(stat), wdf)
  coefs <- cbind(b, se, stat, pval)
  dimnames(coefs) <- list(nm, c("Estimate", "Std. Error", if (is.null(wdf)) c("z value", "Pr(>|z|)") else c("t value", "Pr(>|t|)")))
  nv <- x$newvar
  note <- if (!is.null(nv) && any(nv)) "Standard errors of new curves (random=TRUE) include the variance of the random effects, a first-order approximation."
          else if (any(vapply(x$conditional, isTRUE, logical(1)))) "Curves of fitted groups, with their predicted random effects."
          else if (length(x$fit$reterms) > 0) "Population curves of the covariates: the standard errors are the precision of the estimates."
  res <- list(title=title, coefficients=coefs, coeftype=type, order=order, quantity=quantity, contrasts=grid, reference=reference,
              pinteractions=isTRUE(x$pinteractions), ninteraction=if (grid) nint else 0L, fun=fun,
              held=held, note=note, vcovinfo=x$fit$vcovinfo[c("type", "adjust", "cluster", "nclusters")])
  class(res) <- "summary.estimatesTMB"
  res
}

#' @rdname estimates-summary
#' @method print summary.estimatesTMB
#' @export
print.summary.estimatesTMB <- function(x, digits=max(3L, getOption("digits") - 3L), n=NULL, ...){
  cat(x$title, ":\n", sep="")
  if (isTRUE(x$contrasts)){
    cat("Intercepts: the curve of the reference levels (", paste(names(x$reference), x$reference, sep=" = ", collapse=", "),
        "); contrasts: differences to it", if (isTRUE(x$pinteractions)) "; interactions: differences of these differences", ".\n", sep="")
  }
  if (length(x$held) > 0){
    hv <- vapply(x$held, function(v) if (is.numeric(v)) format(signif(v, 4)) else as.character(v), character(1))
    cat("Covariates held at: ", paste(names(x$held), hv, sep=" = ", collapse=", "), " (numeric ones at their medians).\n", sep="")
  }
  cat("\nCoefficients:\n")
  # the intercepts, contrasts and two-way interactions; higher ones are left out of the print
  ord <- if (is.null(x$order)) rep(0L, nrow(x$coefficients)) else x$order
  shown <- which(ord <= 2L)
  nhigh <- nrow(x$coefficients) - length(shown)
  k <- printrows(n, length(shown))
  rows <- shown[seq_len(k)]
  # lines between the quantities when they have several rows each
  grp <- if (any(duplicated(x$quantity))) x$quantity[rows]
  printcoeftable(x$coefficients[rows, , drop=FALSE], x$coeftype[rows], digits, group=grp, stars=FALSE)
  printomitted(k, length(shown), "coefficients", get="summary(x)$coefficients returns the whole table")
  if (nhigh > 0) cat(nhigh, if (nhigh == 1) " interaction" else " interactions", " of three or more covariates not shown; ",
                     "summary(x)$coefficients has them.\n", sep="")
  if (!is.null(x$vcovinfo$type)) cat(vcovtext(x$vcovinfo), "\n", sep="")
  hidden <- isTRUE(x$contrasts) && !isTRUE(x$pinteractions) && isTRUE(x$ninteraction > 0)
  if (hidden) cat("The contrasts of a covariate are those at the reference levels of the others. The ", x$ninteraction,
                  if (x$ninteraction == 1) " interaction is" else " interactions are", " estimated but not shown or tested; ",
                  "pinteractions=TRUE in ", x$fun, "() shows and tests them.\n", sep="")
  cat(if (isTRUE(x$contrasts) && isTRUE(x$pinteractions)) "Unadjusted Wald tests; the quantities are nonlinear in the parameters, so they can have interactions also when the model has none."
      else if (isTRUE(x$contrasts)) "Unadjusted Wald tests."
      else "Unadjusted Wald tests that the estimates are zero.",
      " Adjusted comparisons of the curves: partest().\n", sep="")
  if (!is.null(x$note)) cat(x$note, "\n", sep="")
  invisible(x)
}

# the confidence intervals of the estimates of a maxrateTMB, aucTMB or timetoTMB object, for their
# confint methods: Wald intervals; or, after precheck(method, parm), which returns the method to use
# (with a message when it falls back to Wald intervals), profile intervals by profilefun(parm, ci, ...)
# with ci the Wald intervals, or percentile intervals of the parametric bootstrap. what names the
# estimates in the error for an unknown parm; value(i, lpv) is estimate i at the linear predictors lpv
# of b1-b5 of its curve, which is curveof(i) in object$curves and object$uweights
confintestimates <- function(object, parm, level, method, nsim, seed, boot, ..., what, value, curveof=function(i) i, precheck, profilefun){
  est <- coef(object)
  if (is.null(parm)) parm <- seq_along(est)
  if (is.character(parm)) parm <- match(parm, names(est))
  if (any(is.na(parm))) stop("unknown ", what, " in parm.")
  fit <- object$fit
  se <- sqrt(diag(vcov(object)))[parm]
  z <- if (is.null(fit)) qnorm((1 + level)/2) else zquant(fit, level)
  ci <- cbind(est[parm] - z*se, est[parm] + z*se)
  dimnames(ci) <- list(names(est)[parm], cilabels(level))
  if (method != "wald") method <- precheck(method, parm)
  if (method == "wald") return(ci)
  if (method == "profile") return(profilefun(parm, ci, ...))
  # the parameters of the bootstrap fits, with the random effects of the fitted groups drawn from their
  # conditional distribution at each bootstrap fit, for the curves of fitted groups
  cond <- maxrateflag(object)
  draws <- bootdraws(fit, getboot(fit, boot, nsim, seed, ...), any(cond[parm]))
  r <- fit$obj$env$random
  nb <- sum(!fit$fix)
  vals <- sapply(parm, function(i){
    k <- curveof(i)
    apply(draws, 2, function(par){
      pv <- fit$start
      pv[!fit$fix] <- par[seq_len(nb)]
      lpv <- as.vector(object$curves[[k]] %*% pv)
      if (isTRUE(cond[[i]])) lpv <- lpv + as.vector(object$uweights[[k]] %*% par[r])
      value(i, lpv)
    })
  })
  ci[] <- t(apply(matrix(vals, ncol=length(parm)), 2, quantile, probs=c((1 - level)/2, (1 + level)/2), na.rm=TRUE, names=FALSE))
  ci
}

# profile intervals for the estimates parm with ok TRUE, and the Wald intervals ci for the others, with
# a message that names them and why (msg)
profilesome <- function(object, parm, ci, level, ok, msg, ...){
  if (any(!ok)){
    message("Wald intervals for ", paste(rownames(ci)[!ok], collapse=", "), msg,
            if (any(maxrateflag(object)[parm][!ok])) " Use method=\"boot\" for bootstrap intervals of fitted groups.")
  }
  if (any(ok)){
    message("Computing profile confidence intervals ...")
    ci[ok, ] <- confint(profile(object, parm=parm[ok], level=level, ...), level=level)
  }
  ci
}

# the column names of confidence intervals at level, e.g. "2.5 %" and "97.5 %"
cilabels <- function(level) paste(format(100*c((1 - level)/2, (1 + level)/2), trim=TRUE, scientific=FALSE, digits=3), "%")
