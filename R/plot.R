#' Plots of gcTMB models: validation and fitted curves
#'
#' Validation plots of the residuals (\code{type="validation1"}, the default): residuals against the
#' fitted values, residuals against x (e.g. time) and a normal QQ plot of the residuals, with the data
#' and the fitted curves drawn last on the same page, without a legend. Validation plots of the random
#' effects (\code{type="validation2"}, models with random effects only): normal QQ plots of the
#' predicted random effects. Fitted curves (\code{type="curves"}): for models with random effects,
#' three panels with one legend, the data with the curves of the individuals, the population curves of
#' the fixed effects alone, and the growth rates of the population curves; for models without random
#' effects, two panels, the data with the fitted curves and their growth rates. Several types are drawn on one page, e.g. \code{type=c("validation1", "validation2")};
#' with "validation1", "curves" adds nothing, as the curves already end the page. The graphs are
#' ggplot2 graphs.
#'
#' In models with random effects, the \code{outliers} observations with the largest absolute
#' residuals, the ones closest to being outliers, are drawn as black points with a crimson ring and labelled in the graphs of
#' \code{type="validation1"} by their individual: their level of the finest grouping factor of the
#' random effects (the one with the most levels, e.g. the plant of plants nested in plots). Models
#' without random effects have no labels.
#'
#' The points are more transparent the more of them a graph has (an opacity of about 8/sqrt(n) for n
#' points, between 0.05 and 0.8), so that where many points overlap, e.g. on the line of a QQ plot,
#' the graph is darker, and a few points off the line stand out from many on it.
#'
#' By default the gaussian and lognormal families show the normalized residuals, which are independent
#' standard normal under the model also with a correlation structure, and the other families show the
#' randomised quantile residuals. The randomised quantile residuals are standard normal under the model for all families,
#' so the QQ plot is compared with the identity line; for the discrete families they are drawn
#' uniformly within the jump of the distribution function at each observation, and \code{seed}
#' makes the plots reproducible. For \code{residuals="response"}, the QQ plot line goes through the
#' quartiles. The Pearson and response residuals of the families other than gaussian and lognormal
#' are not normally distributed under the model, so their QQ plot is drawn with a warning. A lowess smoother (crimson) shows trends of the residuals against the fitted values and
#' time.
#'
#' The simulations of \code{\link{simulate.gcTMB}} can also be used for simulation-based residuals,
#' e.g. with \code{createDHARMa()} of the package DHARMa; with \code{random=FALSE}, the simulations
#' are conditional on the predicted random effects, as the residuals of these plots.
#'
#' The QQ plots of the random effects (\code{type="validation2"}) show the predicted random effects of each
#' parameter and grouping factor, with a row for each grouping factor, in the order of the random effect
#' terms (for nested factors, e.g. \code{1 | Plot/Plant}, the finest first), and a column for each
#' parameter; a parameter without random effects at a grouping factor leaves its panel empty. They are shrunk towards zero, so their spread is smaller than the
#' estimated standard deviation, and with few groups they say little about the normality of the
#' random effects.
#'
#' The curves plot shows the data with the fitted curves at \code{times}, by default over the range
#' of the observed times: for models with random effects, the curve of each individual (each
#' combination of the grouping variables of the random effects) with its predicted random effects,
#' and the population curves, with the random effects at zero, as thick lines for each combination
#' of the covariates of the fixed effects (\code{fform}). With \code{type="curves"}, the population
#' curves are in a panel of their own, with their 95\% pointwise confidence intervals (by the delta
#' method, see \code{\link{predict.gcTMB}}), next to the data and the curves of the individuals, and both
#' panels share the colours and the legend. The last panel shows the growth rates of the population
#' curves (the derivative of the mean in time, by a central difference) with their 95\% pointwise Wald
#' confidence intervals by the delta method, as the rate of \code{\link{maxrate}} at the time of the
#' maximum. Points and curves are coloured by these
#' covariates. With two or more covariates, as in \code{\link{viewcurves}}, the one with the fewest
#' values (at most 6) sets the line type of the curves and the others the colour. A single numeric
#' covariate of the colour is shown on a continuous colour scale, with the population
#' curves at its 10\%, 50\% and 90\% quantiles. The covariates of an individual are taken from its
#' first observation.
#'
#' @param x A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param type Character vector, one or more of "validation1" (default) for the validation plots of
#'   the residuals with the data and the fitted curves last, without a legend; "validation2" for the
#'   normal QQ plots of the predicted random effects; "curves" for the data with the curves of the
#'   individuals, the population curves and their growth rates in three panels with one legend
#' @param which Integer vector, a subset of 1:3. The validation plots of \code{type="validation1"}
#'   to draw before the curves: 1 residuals against fitted values, 2 residuals against x, 3 normal QQ
#'   plot of the residuals
#' @param outliers Non-negative integer. The number of observations with the largest absolute
#'   residuals labelled by their individual in the graphs of \code{type="validation1"} (models with
#'   random effects only); 0 for none. Default 1. The same argument of \code{\link{viewcurves}} counts
#'   the individuals with the steepest increase and decrease between successive observations.
#' @param residuals Character string or NULL. Residual type of the validation plots, see
#'   \code{\link{residuals.gcTMB}}: "quantile", "pearson", "response" or "normalized" (decorrelated by the
#'   correlation structure of the fit, see \code{\link{corStruct}}). NULL (default) for "normalized" with the
#'   gaussian and lognormal families and "quantile" with the other families. For the lognormal family the
#'   quantile and pearson residuals are both the standardised residuals of log(y), so the normalized
#'   residuals differ from them only by the decorrelation and suit the scatter plots and the QQ plot alike
#' @param random Logical. If TRUE, residuals and fitted values of the validation plots include the
#'   predicted random effects
#' @param times Numeric vector or NULL. The times at which the curves are drawn, e.g.
#'   \code{seq(0, 61, by=0.1)} to draw them from time 0; NULL (default) for 200 times over the range of the
#'   observed times
#' @param ncol Integer or NULL. Number of columns of the page; NULL (default) for about as many columns as rows, the square root of the number of graphs rounded up
#' @param seed Integer or NULL. Seed for the randomised quantile residuals, which for the discrete
#'   families are random; it has no effect for the continuous families. NULL (default) sets no seed: the draws continue from the current state of the random number generator
#' @param draw Logical. If FALSE, the graphs are returned without drawing them
#' @param ... Not used; arguments given here give a warning.
#'
#' @examples
#' fit <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
#' # validation plots of the residuals, with the curves last
#' plot(fit)
#' # QQ plots of the predicted random effects
#' plot(fit, type="validation2")
#' # the data with the curves of the plants, and the population curve, from sowing
#' plot(fit, type="curves", times=seq(0, 61, by=0.1))
#' # a single graph, changed
#' p <- plot(fit, which=2, draw=FALSE)
#' p$time + ggplot2::labs(x="Days after sowing")
#' \donttest{
#' # by treatment, with the confidence intervals of the population curves and their growth rates
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fitt <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
#' plot(fitt, type="curves")
#' # the three plants with the largest residuals labelled
#' plot(fit, outliers=3)
#' # counts: the randomised quantile residuals are reproducible with a seed
#' fitp <- gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson", fix=c(b4=FALSE))
#' plot(fitp, seed=1)
#' }
#'
#' @return a list of ggplot objects, invisibly, for changing or drawing single graphs: fitted, time,
#'   and qq for "validation1", ranef for "validation2", and curves for the curves plot (with
#'   \code{type="curves"}, one graph with the panels as facets)
#' @export
plot.gcTMB <- function(x, type=c("validation1", "validation2", "curves"), which=1:3, outliers=1, residuals=NULL, random=TRUE,
                       times=NULL, ncol=NULL, seed=NULL, draw=TRUE, ...){
  warnunused(match.call(expand.dots=FALSE)$..., "plot")
  type <- if (missing(type)) "validation1" else unique(match.arg(type, several.ok=TRUE))
  if (!is.numeric(outliers) || length(outliers) != 1 || is.na(outliers) || outliers < 0 || outliers != round(outliers)){
    stop("outliers must be a non-negative integer.")
  }
  # default: normalized residuals for the gaussian and lognormal families, quantile residuals otherwise
  if (is.null(residuals)) residuals <- if (x$family %in% c("gaussian", "lognormal")) "normalized" else "quantile"
  rtype <- match.arg(residuals, c("quantile", "pearson", "response", "normalized"))
  hasre <- length(x$reterms) > 0
  if ("validation2" %in% type && !hasre){
    if (length(type) == 1) stop("the model has no random effects.")
    type <- setdiff(type, "validation2")
  }
  plots <- list()
  d <- NULL
  if ("validation1" %in% type){
    if (!all(which %in% 1:3)) stop("which must be a subset of 1:3; the QQ plots of the random effects are type=\"validation2\".")
    if (!is.null(seed)) set.seed(seed)

    res <- stats::residuals(x, type=rtype, random=random)
    d <- data.frame(fitted=fitted(x, random=random), time=as.vector(x$obj$env$data$x), res=res)
    # the outliers observations with the largest absolute residuals, labelled in every graph by their
    # individual: their level of the finest grouping factor of the random effects (models with random
    # effects only)
    d$label <- NA_character_
    if (hasre && outliers > 0){
      fine <- which.max(vapply(x$reterms, function(tm) length(tm$levels), numeric(1)))
      top <- utils::head(order(abs(res), decreasing=TRUE, na.last=NA), outliers)
      d$label[top] <- obsgroups(x, fine)[top]
    }
    ylab <- switch(rtype, quantile="Quantile residuals", pearson="Pearson residuals", normalized="Normalized residuals", response="Residuals")

    if (1 %in% which){
      plots$fitted <- residplot(d, "fitted", ylab) + ggplot2::labs(x="Fitted values", title="Residuals vs fitted")
    }
    if (2 %in% which){
      xname <- all.vars(x$formula[[3]])[1]
      plots$time <- residplot(d, "time", ylab) + ggplot2::labs(x=xname, title=paste("Residuals vs", xname))
    }
    if (3 %in% which){
      # only the quantile residuals (and the standardised log residuals of the lognormal) are normal
      # under the model for families other than the gaussian
      if (rtype != "quantile" && !(x$family %in% c("gaussian", "lognormal"))){
        warning("the ", rtype, " residuals of the ", x$family, " family are not normally distributed under the model, ",
                "so the normal QQ plot can depart from the line even for a correct model; use residuals=\"quantile\".", call.=FALSE)
      }
      plots$qq <- qqplot(d[, c("res", "label")], identity=rtype != "response") +
        ggplot2::labs(x="Theoretical quantiles", y=ylab, title="Normal QQ plot")
    }
  }
  if ("validation2" %in% type){
    # a row for each grouping factor, in the order of the random effect terms, and a column for each
    # parameter; each panel has its own y axis, and a parameter without random effects at a level
    # leaves its panel empty
    rd <- ranefdata(x)
    pars <- unique(rd$par)
    groups <- unique(rd$group)
    rd$term <- factor(paste(rd$par, "|", rd$group), levels=paste(rep(pars, length(groups)), "|", rep(groups, each=length(pars))))
    plots$ranef <- qqplot(rd, identity=FALSE) +
      ggplot2::facet_wrap(~ term, ncol=length(pars), scales="free_y", drop=FALSE) +
      ggplot2::labs(x="Theoretical quantiles", y="Predicted random effects", title="Random effects")
  }
  # the curves last: with the validation plots a single graph without a legend; alone, the individuals
  # with the data and the population curves side by side, with one legend; none with validation2 alone
  if ("validation1" %in% type){
    plots$curves <- curveplot(x, times, label=d$label) + ggplot2::theme(legend.position="none")
  } else if ("curves" %in% type) plots$curves <- curveplot(x, times, split=TRUE)
  if (draw){
    if (length(plots) == 1) print(plots[[1]]) else drawplots(plots, ncol)
  }
  invisible(plots)
}

# the data with the fitted curves: for models with random effects the curve of each individual (each
# combination of the grouping variables) with its predicted random effects, and the population curves
# (random effects zero) of each combination of the covariates of the fixed effects, at the times, by
# default over the range of the observed times. Points and curves are coloured by the covariates of the fixed effects.
# split=TRUE (models with random effects): two panels with one legend and colour scale, the data with the
# curves of the individuals, and the population curves alone.
# label: NULL, or a character vector over the observations, NA except for the one labelled in the graph
curveplot <- function(x, times=NULL, ngrid=200, split=FALSE, label=NULL){
  tvar <- all.vars(x$formula[[3]])
  if (length(tvar) != 1) stop("the time of the model must be a single variable for fit=TRUE.")
  mf <- model.frame(x$formula, data=x$data, na.action=na.omit)
  y <- model.response(mf)
  # binomial and beta-binomial counts cbind(successes, failures): proportions, the scale of the curves
  if (is.matrix(y)) y <- y[, 1]/rowSums(y)
  obs <- x$data[rownames(mf), , drop=FALSE]
  d <- data.frame(time=obs[[tvar]], y=as.vector(y))
  d$label <- if (!is.null(label) && length(label) == nrow(d)) label else NA_character_
  if (is.null(times)) times <- seq(min(d$time), max(d$time), length.out=ngrid)
  if (!is.numeric(times) || length(times) < 2 || anyNA(times)) stop("times must be a numeric vector of at least two times without missing values.")
  grid <- data.frame(sort(unique(times)))
  names(grid) <- tvar

  covvars <- unique(unlist(lapply(x$fterms, function(ft) all.vars(ft$terms))))
  grpvars <- unique(unlist(lapply(x$reterms, function(tm) all.vars(str2lang(tm$name)[[3]]))))
  slopevars <- unique(unlist(lapply(x$reterms, function(tm) all.vars(tm$xterms$terms))))
  # with two or more covariates, as in viewcurves: the line type by the covariate with the fewest values
  # (at most 6; the later one on a tie), the colour by the others
  ltvar <- NULL
  if (length(covvars) >= 2){
    nv <- vapply(covvars, function(v) length(unique(obs[[v]][!is.na(obs[[v]])])), numeric(1))
    ok <- which(nv <= 6)
    if (length(ok) > 0) ltvar <- covvars[max(ok[nv[ok] == min(nv[ok])])]
  }
  colvars <- setdiff(covvars, ltvar)
  # covariate combination of each row, for the colours
  covlab <- function(nd){
    if (length(colvars) == 0) return(rep("all", nrow(nd)))
    do.call(paste, c(lapply(colvars, function(v) as.character(nd[[v]])), sep=", "))
  }
  d$cov <- covlab(obs)
  ltlab <- function(nd) if (is.null(ltvar)) NULL else factor(nd[[ltvar]], levels=sort(unique(obs[[ltvar]])))
  d$lt <- ltlab(obs)

  # a single numeric covariate of the colours: a continuous colour scale, and the population curves at
  # its 10%, 50% and 90% quantiles
  numcov <- length(colvars) == 1 && is.numeric(obs[[colvars]])
  if (numcov){
    covlab <- function(nd) nd[[colvars]]
    d$cov <- covlab(obs)
  }

  # population curves
  if (numcov){
    pc <- data.frame(signif(unique(stats::quantile(obs[[colvars]], c(0.1, 0.5, 0.9), na.rm=TRUE, names=FALSE)), 3))
    names(pc) <- colvars
    if (!is.null(ltvar)){
      lv <- unique(obs[!is.na(obs[[ltvar]]), ltvar, drop=FALSE])
      pc <- merge(pc, lv)
    }
  } else if (length(covvars) > 0){
    pc <- unique(obs[, covvars, drop=FALSE])
    pc <- pc[stats::complete.cases(pc), , drop=FALSE]
  } else pc <- data.frame(row.names=1)
  pc$curve <- seq_len(nrow(pc))
  pg <- merge(pc, grid)
  pg$y <- predict(x, newdata=pg, random=FALSE)
  pg$time <- pg[[tvar]]
  pg$cov <- covlab(pg)
  pg$lt <- ltlab(pg)

  # curves of the individuals, with the covariates of their first observation
  ig <- NULL
  if (length(x$reterms) > 0){
    vars <- unique(c(grpvars, covvars, slopevars))
    ind <- obs[, vars, drop=FALSE]
    key <- do.call(paste, c(lapply(grpvars, function(v) as.character(ind[[v]])), sep="\r"))
    ind <- ind[!duplicated(key), , drop=FALSE]
    ind <- ind[stats::complete.cases(ind), , drop=FALSE]
    ind$curve <- seq_len(nrow(ind))
    ig <- merge(ind, grid)
    ig$y <- predict(x, newdata=ig, random=TRUE)
    ig$time <- ig[[tvar]]
    ig$cov <- covlab(ig)
    ig$lt <- ltlab(ig)
  }

  yname <- deparse(x$formula[[2]])
  # rates (type="curves" alone): a panel of the growth rates of the population curves
  rates <- split
  split <- split && !is.null(ig)
  band <- NULL
  rg <- NULL
  if (rates){
    panels <- c(if (split) c(paste(yname, ": individuals and data", sep=""), paste(yname, ": population", sep=""))
                else paste(yname, ": data and fitted curves", sep=""),
                paste("Growth rate", if (split) ": population", " (", yname, " per ", tvar, ")", sep=""))
    d$panel <- factor(panels[1], levels=panels)
    if (split) ig$panel <- factor(panels[1], levels=panels)
    pg$panel <- factor(panels[length(panels) - 1], levels=panels)
    # growth rates of the population curves, with their 95% pointwise confidence intervals
    rg <- pg
    rg[c("y", "lwr", "upr")] <- popratecurves(x, pg, tvar, h=1e-3*diff(range(grid[[tvar]])))
    rg$panel <- factor(panels[length(panels)], levels=panels)
  }
  if (split){
    # 95% pointwise confidence intervals of the population curves, by the delta method
    ci <- predict(x, newdata=pg, random=FALSE, interval="confidence")
    pg$lwr <- ci$lwr
    pg$upr <- ci$upr
  }
  # the confidence bands of the population curves and of their growth rates
  bands <- function(bd){
    if (is.null(bd)) return(NULL)
    bd <- bd[is.finite(bd$lwr) & is.finite(bd$upr), , drop=FALSE]
    if (nrow(bd) == 0) return(NULL)
    if (length(covvars) > 0){
      ggplot2::geom_ribbon(data=bd, ggplot2::aes(x=time, ymin=lwr, ymax=upr, group=curve, fill=cov), inherit.aes=FALSE,
                           alpha=0.2, colour=NA, show.legend=FALSE)
    } else {
      ggplot2::geom_ribbon(data=bd, ggplot2::aes(x=time, ymin=lwr, ymax=upr, group=curve), inherit.aes=FALSE,
                           fill=singlecolour(), alpha=0.2, colour=NA)
    }
  }
  if (split) band <- bands(pg)
  lineaes <- if (is.null(ltvar)) ggplot2::aes(group=curve) else ggplot2::aes(group=curve, linetype=lt)
  if (length(covvars) > 0){
    p <- ggplot2::ggplot(d, ggplot2::aes(x=time, y=y, colour=cov)) +
      ggplot2::geom_point(alpha=pointalpha(nrow(d)))
    if (!is.null(ig)) p <- p + ggplot2::geom_line(data=ig, lineaes, alpha=0.35)
    p <- p + band + ggplot2::geom_line(data=pg, lineaes, linewidth=1.2)
    if (!is.null(rg)) p <- p + bands(rg) + ggplot2::geom_line(data=rg, lineaes, linewidth=1.2)
    p <- p + ggplot2::labs(colour=if (length(colvars) > 0) paste(colvars, collapse=", "), linetype=ltvar)
    if (length(colvars) == 0) p <- p + ggplot2::guides(colour="none")
    p <- p + if (numcov) list(scale_colour_gcTMB(discrete=FALSE), if (split || rates) scale_fill_gcTMB(discrete=FALSE))
             else list(scale_colour_gcTMB(), scale_fill_gcTMB())
  } else {
    p <- ggplot2::ggplot(d, ggplot2::aes(x=time, y=y)) +
      ggplot2::geom_point(alpha=pointalpha(nrow(d)), colour="grey40")
    if (!is.null(ig)) p <- p + ggplot2::geom_line(data=ig, ggplot2::aes(group=curve), colour="grey50", alpha=0.49)
    p <- p + band + ggplot2::geom_line(data=pg, ggplot2::aes(group=curve), colour=singlecolour(), linewidth=1.2)
    if (!is.null(rg)) p <- p + bands(rg) + ggplot2::geom_line(data=rg, ggplot2::aes(group=curve), colour=singlecolour(), linewidth=1.2)
  }
  # the label of the observation with the largest residual, on top of the curves
  p <- p + labeltext(d, "time", "y")
  if (rates){
    # the panels of the curves on a common y axis, the growth rates on their own
    if (split){
      yr <- range(c(d$y, ig$y, pg$y, pg$lwr, pg$upr), na.rm=TRUE, finite=TRUE)
      yb <- data.frame(time=min(pg$time), y=rep(yr, 2), panel=factor(rep(panels[1:2], each=2), levels=panels))
      p <- p + ggplot2::geom_blank(data=yb, ggplot2::aes(x=time, y=y), inherit.aes=FALSE)
    }
    p <- p + ggplot2::facet_wrap(~ panel, nrow=1, scales="free_y")
  }
  p + ggplot2::labs(x=tvar, y=if (rates) NULL else yname,
                    title=if (!is.null(ig)) "Fitted curves: individuals and population" else if (nrow(pc) == 1) "Fitted curve" else "Fitted curves") +
    theme_gcTMB()
}

# growth rates of the population curves (random effects zero) at the rows of nd, by a central
# difference of the mean with step h (one-sided at the first and last time of each curve), with their 95% pointwise Wald confidence intervals by the delta
# method: the Jacobian of the rates in the free coefficients (by central differences) and their
# covariance. A matrix with the columns rate, lwr and upr; NA limits without a covariance.
popratecurves <- function(object, nd, tvar, h, level=0.95){
  n <- nrow(nd)
  # one-sided differences at the first and last time of each curve, e.g. at the start b4 of a truncated
  # curve, where the curve has a kink
  tt <- nd[[tvar]]
  cv <- if (is.null(nd$curve)) rep(1, n) else nd$curve
  ends <- ave(tt, cv, FUN=function(v) length(unique(v))) > 1
  hi <- tt + ifelse(ends & tt == ave(tt, cv, FUN=max), 0, h)
  lo <- tt - ifelse(ends & tt == ave(tt, cv, FUN=min), 0, h)
  nd2 <- rbind(nd, nd)
  nd2[[tvar]] <- c(hi, lo)
  pd <- preddata(object, nd2, random=FALSE)
  npi <- rep(1:5, vapply(pd$Xs, ncol, numeric(1)))
  free <- which(!object$fix)
  ests <- object$ssdrl
  cest <- object$start
  cest[free] <- ests[rownames(ests) %in% paste("b", 1:5, sep=""), 1]
  ratefun <- function(b){
    cf <- cest
    cf[free] <- b
    eta <- matrix(vapply(1:5, function(i) as.vector(pd$Xs[[i]] %*% cf[npi == i]), numeric(2*n)), nrow=2*n)
    m <- predmean(pd, eta)
    (m[seq_len(n)] - m[n + seq_len(n)])/(hi - lo)
  }
  b <- cest[free]
  rate <- ratefun(b)
  V <- tryCatch(fixedcov(object)[seq_along(free), seq_along(free), drop=FALSE], error=function(e) NULL)
  se <- rep(NA_real_, n)
  if (!is.null(V) && all(is.finite(V))){
    J <- vapply(seq_along(free), function(j){
      e <- 1e-5*max(1, abs(b[j]))
      bp <- b
      bm <- b
      bp[j] <- b[j] + e
      bm[j] <- b[j] - e
      (ratefun(bp) - ratefun(bm))/(2*e)
    }, numeric(n))
    J <- matrix(J, nrow=n)
    se <- sqrt(pmax(rowSums((J %*% V) * J), 0))
  }
  z <- zquant(object, level)
  cbind(y=rate, lwr=rate - z*se, upr=rate + z*se)
}

# residuals against a variable, with a lowess smoother
residplot <- function(d, var, ylab){
  d$xv <- d[[var]]
  p <- ggplot2::ggplot(d, ggplot2::aes(x=xv, y=res)) +
    ggplot2::geom_hline(yintercept=0, colour="grey50") +
    ggplot2::geom_point(alpha=pointalpha(nrow(d))) +
    labeltext(d, "xv", "res")
  if (length(unique(d$xv)) >= 3){
    lw <- as.data.frame(lowess(d$xv, d$res))
    p <- p + ggplot2::geom_line(data=lw, ggplot2::aes(x=x, y=y), colour=gcTMBcol$highlight)
  }
  p + ggplot2::labs(y=ylab) + theme_gcTMB()
}

# normal QQ plot of res, with the identity line or a line through the quartiles; by term if d has one
qqplot <- function(d, identity=TRUE){
  grp <- if (is.null(d$term)) rep(1, nrow(d)) else d$term
  d$theo <- NA
  for (g in unique(grp)){
    i <- which(grp == g)
    d$theo[i[order(d$res[i])]] <- qnorm(ppoints(length(i)))
  }
  p <- ggplot2::ggplot(d, ggplot2::aes(x=theo, y=res))
  if (identity){
    p <- p + ggplot2::geom_abline(intercept=0, slope=1, colour=gcTMBcol$highlight)
  } else {
    ql <- do.call(rbind, lapply(unique(grp), function(g){
      r <- d$res[grp == g]
      slope <- diff(quantile(r, c(0.25, 0.75), names=FALSE)) / diff(qnorm(c(0.25, 0.75)))
      data.frame(term=g, slope=slope, intercept=quantile(r, 0.25, names=FALSE) - slope*qnorm(0.25))
    }))
    if (is.null(d$term)) ql$term <- NULL
    p <- p + ggplot2::geom_abline(data=ql, ggplot2::aes(intercept=intercept, slope=slope), colour=gcTMBcol$highlight)
  }
  p + ggplot2::geom_point(alpha=pointalpha(nrow(d)/length(unique(grp)))) + labeltext(d, "theo", "res") + theme_gcTMB()
}

# the labelled points of d$label (none if d has no label) redrawn in red, with their text in red next
# to them, on the side of the point towards the middle of the x range, so that it stays inside the panel
labeltext <- function(d, xvar, yvar){
  if (is.null(d$label) || all(is.na(d$label))) return(NULL)
  i <- !is.na(d$label)
  ld <- data.frame(x=d[[xvar]][i], y=d[[yvar]][i], label=d$label[i])
  if (!is.null(d$panel)) ld$panel <- d$panel[i]
  right <- ld$x < mean(range(d[[xvar]], na.rm=TRUE))
  # a black point with a crimson ring, apart from the colours of the groups
  list(ggplot2::geom_point(data=ld, ggplot2::aes(x=x, y=y), inherit.aes=FALSE, shape=21, fill="black",
                           colour=gcTMBcol$highlight, size=2.6, stroke=1.3),
       ggplot2::geom_text(data=ld, ggplot2::aes(x=x, y=y, label=label), inherit.aes=FALSE, colour=gcTMBcol$highlight,
                          hjust=ifelse(right, -0.25, 1.25), size=3.5))
}

# predicted random effects of each parameter (and covariate of random slopes) and grouping factor
ranefdata <- function(object){
  u <- object$sdrl$par.random
  uoff <- 0
  do.call(rbind, lapply(object$reterms, function(tm){
    nl <- length(tm$levels)
    out <- do.call(rbind, lapply(seq_along(tm$pars), function(k){
      data.frame(par=relabels(tm)[k], group=tm$group, res=u[uoff + (k - 1)*nl + seq_len(nl)])
    }))
    uoff <<- uoff + nl*length(tm$pars)
    out
  }))
}

# draw ggplot objects on one page, in ncol columns
drawplots <- function(plots, ncol=NULL){
  n <- length(plots)
  if (is.null(ncol)) ncol <- ceiling(sqrt(n))
  nrow <- ceiling(n/ncol)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout=grid::grid.layout(nrow, ncol)))
  for (i in seq_len(n)){
    print(plots[[i]], vp=grid::viewport(layout.pos.row=(i - 1) %/% ncol + 1, layout.pos.col=(i - 1) %% ncol + 1))
  }
  grid::popViewport()
}

# columns of the plot data used in the aesthetics
utils::globalVariables(c("xv", "res", "x", "y", "theo", "intercept", "slope", "time", "cov", "curve", "panel", "lwr", "upr", "lt"))

# opacity of the points of a graph with n points: nearly opaque for few points and fainter for many,
# so that the density of overlapping points shows, e.g. how many residuals lie on the line of a QQ plot
pointalpha <- function(n) min(0.8, max(0.05, 8/sqrt(max(n, 1))))
