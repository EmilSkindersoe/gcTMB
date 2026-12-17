#' Autocorrelation function of the residuals
#'
#' The empirical autocorrelation function (ACF) and partial autocorrelation function (PACF) of the
#' residuals of a fit within its groups, at integer lags, as \code{ACF()} of the package nlme, with the
#' autocorrelations of the fitted correlation structure for comparison. They help to choose the
#' orders of \code{\link[=corStruct]{corARMA}} (Box and Jenkins): the PACF of an AR(p) process is zero
#' beyond lag p, and the ACF of an MA(q) process beyond lag q; ARMA(p, q) with both p and q positive
#' shows neither cut off. Of the normalized residuals, the ACF and PACF are near zero at all lags when
#' the correlation structure describes the correlation of the residuals.
#'
#' The lag of two observations of a group is the difference of their times, which must then be integers
#' (e.g. days), or the difference of their positions within the group in the order of the time of the
#' model (\code{form} without a time, e.g. \code{~ 1 | Plant_ID}). By default, the form of the
#' correlation structure of the fit for \code{corAR1} and \code{corARMA}, whose lags are those of the
#' fit; otherwise the positions within the groups of the correlation structure, or of the random
#' effects (the term with the most levels). Since the plants are measured at the same times, positions
#' are often the natural lags; with gaps between the times, the lags in time are those of the
#' structures in time.
#'
#' The autocorrelation at lag k is the mean of the products of the residuals k apart within the groups,
#' divided by the mean square of the residuals, pooled over the groups as in nlme. The PACF follows
#' from the ACF by the Durbin-Levinson recursion (Yule-Walker equations). The bounds of the plot are
#' plus and minus 1.96/sqrt(n) for the n pairs at each lag, the approximate 95\% limits of an
#' autocorrelation of uncorrelated residuals. For distances that are not integers, or in space, use
#' the semivariogram, \code{plot(fit, type = "correlation")}.
#'
#' @param object A gcTMB object.
#' @param maxLag Integer or NULL. The largest lag. NULL (default): 10 log10(N/m) for N observations in
#'   m groups (as \code{\link[stats]{acf}}), at most the largest lag of the data.
#' @param resType Character string. The residuals: "pearson" (default), "normalized" (decorrelated by
#'   the correlation structure of the fit) or "response".
#' @param form One-sided formula or NULL. The lags and the groups, as the form of a correlation
#'   structure: \code{~ time | group}, or \code{~ 1 | group} for positions. NULL: see Details.
#' @param ... Not used.
#' @return An object of class \code{gcTMBACF}: a data frame with the columns \code{lag}, \code{ACF},
#'   \code{PACF} (NA at lag 0), \code{n} (the pairs of residuals at the lag) and \code{fitted} (the
#'   autocorrelation of the correlation structure of the fit at the lag; NA when it has none, other
#'   lags, or for the normalized residuals), with the attributes \code{resType} and \code{form}. \code{plot()} draws it.
#' @references Box, G.E.P., Jenkins, G.M., Reinsel, G.C. and Ljung, G.M. (2015). Time Series Analysis:
#'   Forecasting and Control, 5th edition. Wiley, Hoboken.
#'
#'   Pinheiro, J.C. and Bates, D.M. (2000). Mixed-Effects Models in S and S-PLUS. Springer, New York.
#' @seealso \code{\link[=corStruct]{corARMA}}, \code{\link{plot.gcTMB}} with \code{type="correlation"}
#'   for the semivariogram.
#' @examples
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
#' a <- ACF(fit, form=~ 1 | Plant_ID)
#' a
#' plot(a)
#' @export
ACF <- function(object, ...) UseMethod("ACF")

#' @rdname ACF
#' @export
ACF.default <- function(object, ...) othergeneric("ACF", object, ...)

#' @rdname ACF
#' @export
#' @rawNamespace if (getRversion() >= "3.6.0") S3method(nlme::ACF, gcTMB)
ACF.gcTMB <- function(object, maxLag=NULL, resType=c("pearson", "normalized", "response"), form=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "ACF", unused=TRUE))) return(eval.parent(cl))
  resType <- match.arg(resType)
  cs <- object$correlation
  ct <- cortypeindex(cs)
  if (is.null(form)){
    form <- if (ct %in% c(1, 5)) attr(cs, "formula") else {
      cf0 <- if (ct > 0) corform(cs) else list(group=NULL)
      if (!is.null(cf0$group)) stats::as.formula(paste("~ 1 |", deparse1(cf0$group))) else ~ 1
    }
  }
  if (!inherits(form, "formula") || length(form) != 2) stop("form must be a one-sided formula, e.g. ~ DAS | Plant_ID or ~ 1 | Plant_ID.")
  cf <- corform(structure(numeric(0), formula=form))
  if (!is.null(cf$time) && length(spatialterms(cf$time)) > 1) stop("the ACF takes lags in a single time; for distances in space use plot(fit, type = \"correlation\").")
  data <- object$data
  n <- nrow(data)
  g <- corgroups(cf, data, object$reterms, function(t, data) obsgroups(object, t, data))
  r <- as.vector(stats::residuals(object, type=resType, random=TRUE))
  use <- as.vector(object$obj$env$data$w) > 0 & is.finite(r)
  if (is.null(cf$time)){
    # positions within the group in the order of the time of the model
    x <- as.vector(object$obj$env$data$x)
    tt <- rep(NA_real_, n)
    o <- order(g, x)
    o <- o[use[o]]
    tt[o] <- stats::ave(seq_along(o), g[o], FUN=seq_along)
  } else {
    tt <- eval(cf$time, data, environment(form))
    if (!is.numeric(tt) || length(tt) != n) stop("the time of form must be a numeric variable of the data.")
    use <- use & is.finite(tt)
    if (any(abs(tt[use] - round(tt[use])) > 1e-8))
      stop("the ACF needs integer lags, and the times of form are not integers; give ~ 1 | group for the positions, or use the semivariogram, plot(fit, type = \"correlation\").")
    if (any(duplicated(data.frame(g, tt)[use, ]))) stop("the times of form must be unique within the groups.")
  }
  idx <- split(which(use), g[use])
  ng <- length(idx)
  # the lags and products of the pairs within each group
  pr <- lapply(idx, function(i){
    if (length(i) < 2) return(NULL)
    D <- abs(outer(tt[i], tt[i], "-"))
    lt <- which(upper.tri(D), arr.ind=TRUE)
    list(lag=round(D[lt]), p=r[i[lt[, 1]]]*r[i[lt[, 2]]])
  })
  lag <- unlist(lapply(pr, `[[`, "lag"), use.names=FALSE)
  prod <- unlist(lapply(pr, `[[`, "p"), use.names=FALSE)
  if (length(lag) == 0) stop("no group has two or more observations; give the groups in form, e.g. form = ~ 1 | Plant_ID.")
  nobs <- sum(use)
  if (is.null(maxLag)) maxLag <- max(1L, as.integer(floor(10*log10(nobs/ng))))
  if (!is.numeric(maxLag) || length(maxLag) != 1 || !is.finite(maxLag) || maxLag < 1) stop("maxLag must be a positive integer.")
  maxLag <- as.integer(min(maxLag, max(lag)))
  lags <- 0:maxLag
  c0 <- mean(r[use]^2)
  npairs <- c(nobs, vapply(lags[-1], function(k) sum(lag == k), integer(1)))
  ck <- c(c0, vapply(lags[-1], function(k) if (any(lag == k)) mean(prod[lag == k]) else NA_real_, numeric(1)))
  acf <- ck/c0
  out <- data.frame(lag=lags, ACF=acf, PACF=c(NA, acfpacf(acf[-1])), n=npairs)
  # the autocorrelations of the correlation structure of the fit, at the same lags
  out$fitted <- NA_real_
  # (of the Pearson and response residuals; the normalized ones are uncorrelated under the model)
  if (ct > 0 && resType != "normalized" && identical(cf, corform(cs))) out$fitted <- 1 - corvariogram(object, lags)
  attr(out, "resType") <- resType
  attr(out, "form") <- form
  attr(out, "structure") <- if (ct > 0) cortext(object)
  class(out) <- c("gcTMBACF", "data.frame")
  out
}

# the partial autocorrelations at the lags 1, ..., K from the autocorrelations a at those lags (the
# Durbin-Levinson recursion); NA from the first lag without an autocorrelation or with a singular step
acfpacf <- function(a){
  K <- length(a)
  out <- rep(NA_real_, K)
  phi <- numeric(0)
  for (k in seq_len(K)){
    if (is.na(a[k])) break
    if (k == 1){
      pk <- a[1]
    } else {
      den <- 1 - sum(phi*a[seq_len(k - 1)])
      if (!is.finite(den) || abs(den) < 1e-12) break
      pk <- (a[k] - sum(phi*a[rev(seq_len(k - 1))]))/den
    }
    if (!is.finite(pk) || abs(pk) >= 1) break
    out[k] <- pk
    phi <- c(phi - pk*rev(phi), pk)
  }
  out
}

#' @rdname ACF
#' @param x A gcTMBACF object, the result of \code{ACF}.
#' @param digits Integer. Number of decimals.
#' @export
print.gcTMBACF <- function(x, digits=3, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "print", unused=TRUE))) return(eval.parent(cl))
  cat("Autocorrelation of the ", attr(x, "resType"), " residuals, lags in ", formtext(attr(x, "form")), "\n", sep="")
  if (!is.null(attr(x, "structure"))) cat("Correlation structure of the fit: ", attr(x, "structure"), "\n", sep="")
  tab <- data.frame(lag=x$lag, ACF=round(x$ACF, digits), PACF=round(x$PACF, digits), bound=round(stats::qnorm(0.975)/sqrt(x$n), digits),
                    pairs=x$n)
  if (any(is.finite(x$fitted))) tab$fitted <- round(x$fitted, digits)
  cat("\n")
  print(tab, row.names=FALSE)
  catwrap("\nbound: 1.96/sqrt(pairs), the approximate 95% limit of an autocorrelation of uncorrelated residuals.\n")
  invisible(x)
}

# the lags of the form of ACF in words
formtext <- function(form){
  cf <- corform(structure(numeric(0), formula=form))
  paste0(if (is.null(cf$time)) "positions" else deparse1(cf$time), if (!is.null(cf$group)) paste(" within", deparse1(cf$group)))
}

#' @rdname ACF
#' @param y Not used.
#' @return \code{plot} returns a ggplot object: the ACF and PACF as bars, with the bounds as dashed lines
#'   and, in the ACF panel, the autocorrelations of the fitted correlation structure as points.
#' @export
plot.gcTMBACF <- function(x, y, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "plot", unused=TRUE))) return(eval.parent(cl))
  d <- rbind(data.frame(lag=x$lag, value=x$ACF, n=x$n, panel="ACF"),
             data.frame(lag=x$lag[-1], value=x$PACF[-1], n=x$n[-1], panel="PACF"))
  d <- d[is.finite(d$value), , drop=FALSE]
  d$panel <- factor(d$panel, levels=c("ACF", "PACF"))
  bd <- d[d$lag > 0, , drop=FALSE]
  bd$bound <- stats::qnorm(0.975)/sqrt(bd$n)
  p <- ggplot2::ggplot(d, ggplot2::aes(x=lag, y=value)) +
    ggplot2::geom_hline(yintercept=0, colour="grey50") +
    ggplot2::geom_segment(ggplot2::aes(xend=lag, yend=0), colour="grey30", linewidth=1) +
    ggplot2::geom_step(data=bd, ggplot2::aes(y=bound), colour="grey50", linetype="dashed", direction="mid") +
    ggplot2::geom_step(data=bd, ggplot2::aes(y=-bound), colour="grey50", linetype="dashed", direction="mid")
  if (any(is.finite(x$fitted))){
    fd <- data.frame(lag=x$lag, value=x$fitted, panel=factor("ACF", levels=c("ACF", "PACF")))
    fd <- fd[is.finite(fd$value), , drop=FALSE]
    p <- p + ggplot2::geom_point(data=fd, colour=singlecolour(), size=2.2)
  }
  rt <- attr(x, "resType")
  sub <- paste0(toupper(substring(rt, 1, 1)), substring(rt, 2), " residuals; lags in ", formtext(attr(x, "form")),
                if (!is.null(attr(x, "structure")) && any(is.finite(x$fitted))) paste0("; points: ", attr(x, "structure")))
  p + ggplot2::facet_wrap(~ panel, nrow=1) +
    ggplot2::scale_x_continuous(breaks=function(l) unique(round(pretty(l)))) +
    ggplot2::labs(x="Lag", y="Autocorrelation", title="Autocorrelation of the residuals", subtitle=sub) +
    theme_gcTMB()
}

# the columns of the ACF plot, for R CMD check
utils::globalVariables(c("lag", "value", "bound"))
