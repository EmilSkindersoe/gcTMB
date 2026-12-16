#' Plots of gcTMB models: validation, fitted curves, variance function and correlation structure
#'
#' Validation plots of the residuals (\code{type="validation1"}, the default): residuals against the
#' fitted values, residuals against x (e.g. time) and a normal QQ plot of the residuals, side by side
#' (the data with the fitted curves are \code{type="curves"}). Validation plots of the random
#' effects (\code{type="validation2"}, models with random effects only): normal QQ plots of the
#' predicted random effects. Fitted curves (\code{type="curves"}): for models with random effects,
#' three panels with one legend, the data with the curves of the individuals, the population curves of
#' the fixed effects alone, and the growth rates of the population curves; for models without random
#' effects, two panels, the data with the fitted curves and their growth rates. Several types, e.g. \code{type=c("validation1", "validation2")}, are drawn each on a page of its own: in a
#' new window on a screen device, as a new page of the plot pane in RStudio and Positron (step through them
#' with its arrows), and on a new page of a file device such as \code{pdf()}. The residual standard
#' deviation (\code{type="variance"}) and the semivariogram of the residuals (\code{type="correlation"})
#' show the variance function and the correlation structure of the fit next to what the residuals show,
#' and, for a fit without one, whether it needs one. The graphs are ggplot2 graphs.
#'
#' The \code{outliers} observations with the largest absolute residuals, the ones closest to being
#' outliers, are drawn as black points with a crimson ring and labelled in the graphs of
#' \code{type="validation1"}: in models with random effects by their individual, their level of the
#' finest grouping factor of the random effects (the one with the most levels, e.g. the plant of plants
#' nested in plots), and otherwise by their row name in the data. With \code{outliers=TRUE}, the
#' observations labelled are those of a Bonferroni outlier test at the level 0.05, as
#' \code{outlierTest} of the car package: those whose absolute residual exceeds the 1 - 0.05/(2n)
#' quantile, for n observations, of the t distribution on n - p degrees of freedom (p the estimated
#' parameters, with those of the variance and correlation) for the gaussian and lognormal families, whose residual scale is estimated, and of
#' the standard normal distribution for the other families, whose quantile residuals are standard
#' normal under the model; none if no observation is flagged. The test uses the residuals drawn, or
#' the default ones for \code{residuals="response"}. Unlike outlierTest, it uses the residuals of the fit
#' to all the observations, not those of fits without each observation, so an outlier that pulls the
#' fit towards itself is flagged a little less readily. In the QQ plots of the random effects
#' (\code{type="validation2"}), the levels with the largest absolute random effects of each plot are
#' labelled by their level.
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
#' The curves plot shows the data with the fitted curves at the x values of \code{xgrid}, by default
#' over the range of the observed x: for models with random effects, the curve of each individual (each
#' combination of the grouping variables of the random effects) with its predicted random effects,
#' and the population curves, with the random effects at zero, as thick lines for each combination
#' of the covariates of the fixed effects (\code{fform}). With \code{type="curves"}, the population
#' curves are in a panel of their own, with their 95\% pointwise confidence intervals (by the delta
#' method, see \code{\link{predict.gcTMB}}), next to the data and the curves of the individuals, and both
#' panels share the colours and the legend. The last panel shows the growth rates of the population
#' curves, the derivative of the mean in time, with their 95\% pointwise Wald confidence intervals by the
#' delta method, from \code{predict(deriv=1, interval="confidence")} (see \code{\link{predict.gcTMB}}),
#' as the rate of \code{\link{maxrate}} at the time of the maximum. Both bands need the covariance matrix of the estimates: for a model fitted with
#' \code{control=gcTMBcontrol(sdreport=FALSE)}, the plot computes it once, with a warning, as it takes
#' about as long as in the fit. Points and curves are coloured by these
#' covariates. With two or more covariates, the one with the fewest values (at most 6; the first in
#' alphabetical order on a tie) sets the line type of the curves and the shape of the points, in one legend, and
#' the others the colour. A single numeric
#' covariate of the colour is shown on a continuous colour scale.
#'
#' \strong{Population curves of a numeric covariate.} A numeric covariate has no levels to draw a
#' population curve for, so the plot draws three: at the 10\%, 50\% and 90\% quantiles of the
#' covariate in the observations (rounded to three significant digits), i.e. for a low, a typical
#' and a high value. The subtitle of the plot says so. Other values are drawn with
#' \code{\link{predict.gcTMB}} and \code{newdata}, as in \code{vignette("fixed-random-effects")}.
#'
#' The covariates of an individual are taken from its first observation.
#'
#' \strong{Variance function.} \code{type="variance"} draws the residual standard deviation
#' \eqn{\sigma g}{sigma g} of the variance function (see \code{\link{varFunc}}) against x at the x values of
#' \code{xgrid}, for the population curves, with the random effects at zero: for \code{fitted(.)} the
#' covariate is the population curve at x, and for \code{rate(.)} its growth rate. There is a line for each
#' combination of the covariates of the fixed effects and of the grouping variables of the variance
#' function (numeric covariates at their 10\%, 50\% and 90\% quantiles, by the line type), and without a
#' variance function the line is the constant \eqn{\sigma}{sigma}. A variance function of another numeric variable of the
#' data, e.g. \code{varPower(form=~ Temperature)}, is drawn against that variable, with \code{xgrid} its
#' values. With a variance for each value of x, e.g. \code{varIdent(form=~ 1 | DAS)}, the standard deviations
#' are drawn at the observed values of x (those of \code{xgrid} only, if given). The points are the
#' empirical standard deviations of the residuals, the root mean square of the residuals with the random
#' effects, for each value of x (with more than 30 values, in 10 bins of about equal numbers of
#' observations) and each line of the categorical variables, sized by the number of observations; the
#' residuals are on the scale of the variance function (log(y) for the lognormal family) and scaled to unit weight.
#' The variance plot is for the gaussian and lognormal families.
#'
#' \strong{Correlation structure.} \code{type="correlation"} draws the empirical semivariogram of the
#' residuals, as \code{Variogram()} of the package nlme: for the pairs of observations of the same group at
#' the distance d (in time, or in space), half the mean of the squared difference of their residuals,
#' \eqn{\gamma(d) = E(r_i - r_j)^2/2}{gamma(d) = E(r_i - r_j)^2/2}, which for residuals of variance 1 is
#' \eqn{1 - cor(d)}{1 - cor(d)}. Each distance is a bin when there are at most 20 of them (e.g. the lags
#' between measurement days), and otherwise 20 bins of about equal numbers of pairs; the points are sized by
#' the number of pairs. The distances and the groups are those of the correlation structure of the fit, of
#' the form given in \code{form}, or without either, the x of the model within the groups of the finest
#' grouping factor of the random effects.
#'
#' How to read it. The residuals are those with the random effects (conditional on the curve of each
#' individual) and scaled by the variance function, so that without correlation every pair has
#' \eqn{\gamma(d) = 1}{gamma(d) = 1}, the dashed line; the shift of a whole curve belongs to the random
#' effects, and the semivariogram shows what is left within the curves.
#' \itemize{
#'   \item The first panel, the Pearson residuals: points below 1 at short distances mean that close
#'     residuals are more alike than distant ones (positive autocorrelation). The height that the points
#'     approach at distance zero is the nugget, the share of the residual variance that is not correlated
#'     (e.g. measurement error), and the distance at which they reach 1 is the range of the correlation.
#'     Points about 1 at all distances: the residuals are uncorrelated, and no correlation structure is
#'     needed. Points above 1 at the larger distances point to a trend left in the residuals (the curve or
#'     the variance function misses something) or to negative correlation, rather than to a correlation
#'     structure. With a correlation structure, its semivariogram \eqn{1 - cor(d)}{1 - cor(d)} (with its
#'     nugget) is drawn as a line over the points: where it runs through them, it describes the correlation.
#'   \item The second panel, drawn only with a correlation structure, the normalized residuals: the
#'     residuals with the correlation of the fitted structure taken out (each residual decorrelated from
#'     the others of its group by the structure, see \code{\link{residuals.gcTMB}}), so that they are
#'     uncorrelated if the structure is right. Then their points lie about 1 at all distances. Points still
#'     below 1 at short distances: the structure takes out too little of the correlation (e.g. too short a range);
#'     points above 1 at short distances: it takes out too much
#'     (too strong or too long a correlation). Without a correlation structure the normalized residuals are
#'     the Pearson residuals, so the first panel is the whole check.
#' }
#'
#' @param x A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param type Character vector, one or more of "validation1" (default) for the validation plots of
#'   the residuals; "validation2" for the
#'   normal QQ plots of the predicted random effects; "curves" for the data with the curves of the
#'   individuals, the population curves and their growth rates in three panels with one legend;
#'   "variance" for the residual standard deviation of the variance function against x; "correlation"
#'   for the semivariogram of the residuals with the one of the correlation structure
#' @param which Integer vector, a subset of 1:3. The validation plots of \code{type="validation1"}
#'   to draw: 1 residuals against fitted values, 2 residuals against x, 3 normal QQ plot of the
#'   residuals
#' @param outliers Non-negative integer, TRUE or FALSE. A number: the number of observations with the
#'   largest absolute residuals labelled in the graphs of \code{type="validation1"}, and the number of
#'   levels with the largest absolute random effects labelled in each QQ plot of
#'   \code{type="validation2"}; 0 for none. TRUE: the observations that a Bonferroni outlier test
#'   flags, see Details, and the largest random effect of each QQ plot (as 1). FALSE: none, as 0.
#'   Default 1. The same argument of \code{\link{viewcurves}} counts the individuals with the steepest
#'   increase and decrease between successive observations.
#' @param residuals Character string or NULL. Residual type of the validation plots, see
#'   \code{\link{residuals.gcTMB}}: "quantile", "pearson", "response" or "normalized" (decorrelated by the
#'   correlation structure of the fit, see \code{\link{corStruct}}). NULL (default) for "normalized" with the
#'   gaussian and lognormal families and "quantile" with the other families. For the lognormal family the
#'   quantile and pearson residuals are both the standardised residuals of log(y), so the normalized
#'   residuals differ from them only by the decorrelation and suit the scatter plots and the QQ plot alike
#' @param random Logical, or the names of grouping factors of the random effects. If TRUE (default),
#'   residuals and fitted values of the validation plots include the predicted random effects, and the
#'   curves plot draws the curve of each individual (each combination of the grouping variables). With
#'   the names of grouping factors, only the random effect terms of these factors: e.g.
#'   \code{random="Plot_ID"} for the curves of the plots with plants nested in plots
#'   (\code{1 | Plot_ID/Plant_ID}), and \code{random=c("Plot_ID", "Plant_ID")} for the curves of the
#'   plants, see \code{\link{predict.gcTMB}}. FALSE for none: residuals around the population curves,
#'   and the curves plot without the curves of the individuals.
#' @param xgrid Numeric vector or NULL. The values of x (the variable on the right-hand side of the
#'   formula of the fit, e.g. the time) at which the curves are drawn, e.g. \code{seq(0, 61, by=0.1)}
#'   to draw them from x = 0; NULL (default) for 200 values over the range of the observed x. The
#'   former name \code{times} still works, with a warning. Also the x values of the variance plot.
#' @param form One-sided formula or NULL. The distances and groups of the semivariogram of
#'   \code{type="correlation"}, as the form of a correlation structure (see \code{\link{corStruct}}), e.g.
#'   \code{~ DAS | Plant_ID}, or \code{~ X + Y | Plot} for distances in space; NULL (default) for the form of
#'   the correlation structure of the fit, or without one the x of the model within the finest grouping factor
#'   of the random effects. With another form than that of the structure, its semivariogram is not drawn
#' @param ncol Integer or NULL. Number of columns of the page of the validation plots; NULL (default) for one row, e.g. \code{ncol = 1} for one column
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
#' plot(fit, type="curves", xgrid=seq(0, 61, by=0.1))
#' # a single graph, changed
#' p <- plot(fit, which=2, draw=FALSE)
#' p$time_plot + ggplot2::labs(x="Days after sowing")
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
#' # the residual standard deviation, and the semivariogram of the residuals of the plants
#' fitv <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25, variance=varPower())
#' plot(fitv, type="variance", xgrid=seq(0, 61, by=0.5))
#' plot(fitv, type="correlation")
#' }
#'
#' @return a list of ggplot objects, invisibly, for changing or drawing single graphs: fitted_plot,
#'   time_plot and qq_plot for "validation1", ranef_plot for "validation2", variance_plot, correlation_plot,
#'   and curves_plot for the curves plot (with \code{type="curves"}, one graph with the panels as facets)
#' @export
plot.gcTMB <- function(x, type=c("validation1", "validation2", "curves", "variance", "correlation"), which=1:3, outliers=1, residuals=NULL, random=TRUE,
                       xgrid=NULL, form=NULL, ncol=NULL, seed=NULL, draw=TRUE, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "plot", protect="times"))) return(eval.parent(cl))
  dots <- match.call(expand.dots=FALSE)$...
  # the former name of xgrid
  if ("times" %in% names(dots)){
    warning("the argument times of plot() is now called xgrid; use xgrid=.", call.=FALSE)
    if (is.null(xgrid)) xgrid <- list(...)$times
    dots$times <- NULL
  }
  warnunused(dots, "plot")
  type <- if (missing(type)) "validation1" else unique(match.arg(type, several.ok=TRUE))
  if (length(outliers) != 1 || is.na(outliers) || !(is.logical(outliers) || (is.numeric(outliers) && outliers >= 0 && outliers == round(outliers)))){
    stop("outliers must be TRUE, FALSE or a non-negative integer.")
  }
  # the count of random effects labelled in their QQ plots: TRUE counts as 1, FALSE as 0
  nranef <- as.numeric(outliers)
  # default: normalized residuals for the gaussian and lognormal families, quantile residuals otherwise
  if (is.null(residuals)) residuals <- if (x$family %in% c("gaussian", "lognormal")) "normalized" else "quantile"
  rtype <- match.arg(residuals, c("quantile", "pearson", "response", "normalized"))
  hasre <- length(x$reterms) > 0
  if ("validation2" %in% type && !hasre){
    if (length(type) == 1) stop("the model has no random effects.")
    type <- setdiff(type, "validation2")
  }
  if ("variance" %in% type && !(x$family %in% c("gaussian", "lognormal"))){
    if (length(type) == 1) stop("the variance plot is for the gaussian and lognormal families, which have variance functions.")
    type <- setdiff(type, "variance")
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
    top <- if (isTRUE(outliers)) outliertest(x, if (rtype == "response") NULL else res, random)
           else if (!isFALSE(outliers) && outliers > 0) utils::head(order(abs(res), decreasing=TRUE, na.last=NA), outliers)
    if (length(top) > 0){
      if (hasre){
        fine <- which.max(vapply(x$reterms, function(tm) length(tm$levels), numeric(1)))
        d$label[top] <- obsgroups(x, fine)[top]
      } else d$label[top] <- rownames(x$data)[top]
    }
    ylab <- switch(rtype, quantile="Quantile residuals", pearson="Pearson residuals", normalized="Normalized residuals", response="Residuals")

    if (1 %in% which){
      plots$fitted_plot <- residplot(d, "fitted", ylab) + ggplot2::labs(x="Fitted values", title="Residuals vs fitted")
    }
    if (2 %in% which){
      xname <- all.vars(x$formula[[3]])[1]
      plots$time_plot <- residplot(d, "time", ylab) + ggplot2::labs(x=xname, title=paste("Residuals vs", xname))
    }
    if (3 %in% which){
      # only the quantile residuals (and the standardised log residuals of the lognormal) are normal
      # under the model for families other than the gaussian
      if (rtype != "quantile" && !(x$family %in% c("gaussian", "lognormal"))){
        warning("the ", rtype, " residuals of the ", x$family, " family are not normally distributed under the model, ",
                "so the normal QQ plot can depart from the line even for a correct model; use residuals=\"quantile\".", call.=FALSE)
      }
      plots$qq_plot <- qqplot(d[, c("res", "label")], identity=rtype != "response") +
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
    # the nranef levels with the largest absolute random effects of each term, labelled
    rd$label <- NA_character_
    if (nranef > 0) for (tm in unique(rd$term)){
      i <- which(rd$term == tm)
      top <- i[utils::head(order(abs(rd$res[i]), decreasing=TRUE, na.last=NA), nranef)]
      rd$label[top] <- rd$level[top]
    }
    plots$ranef_plot <- qqplot(rd, identity=FALSE) +
      ggplot2::facet_wrap(~ term, ncol=length(pars), scales="free_y", drop=FALSE) +
      ggplot2::labs(x="Theoretical quantiles", y="Predicted random effects", title="Random effects")
  }
  if ("variance" %in% type) plots$variance_plot <- varianceplot(x, xgrid)
  if ("correlation" %in% type) plots$correlation_plot <- correlationplot(x, form)
  # the curves: the individuals with the data and the population curves side by side, with one legend
  if ("curves" %in% type) plots$curves_plot <- curveplot(x, xgrid, split=TRUE, random=random)
  if (draw){
    # each type on a page of its own: the plots of validation1 together, in a row unless ncol is given,
    # the others alone; after the first, a new window on a screen device (in RStudio and Positron, a new page of the
    # plot pane, to step through with its arrows; in a file device, a new page)
    groups <- list(validation1=c("fitted_plot", "time_plot", "qq_plot"),
                   validation2="ranef_plot", variance="variance_plot", correlation="correlation_plot",
                   curves="curves_plot")
    groups <- Filter(length, lapply(groups[intersect(names(groups), type)], function(g) intersect(g, names(plots))))
    for (k in seq_along(groups)){
      if (k > 1) newplotwindow()
      g <- plots[groups[[k]]]
      if (length(g) == 1) print(g[[1]]) else drawplots(g, if (is.null(ncol) && names(groups)[k] == "validation1") length(g) else ncol)
    }
  }
  invisible(plots)
}

# a new window for the next plot of plot.gcTMB with several types: dev.new() on a screen device other
# than the plot pane of RStudio or Positron, whose pages are stepped through instead; nothing otherwise
# (a file device, e.g. pdf(), gets a new page as the next plot is drawn)
newplotwindow <- function(){
  if (grDevices::dev.cur() == 1) return(invisible(NULL))
  dev <- names(grDevices::dev.cur())
  pane <- dev %in% c("RStudioGD") || nzchar(Sys.getenv("POSITRON"))
  if (!pane && grDevices::dev.interactive() && interactive()) grDevices::dev.new()
  invisible(NULL)
}

# the data with the fitted curves: for models with random effects the curve of each individual (each
# combination of the grouping variables) with its predicted random effects, and the population curves
# (random effects zero) of each combination of the covariates of the fixed effects, at the x values of
# xgrid, by default over the range of the observed x. Points and curves are coloured by the covariates of the fixed effects.
# split=TRUE (models with random effects): two panels with one legend and colour scale, the data with the
# curves of the individuals, and the population curves alone.
# label: NULL, or a character vector over the observations, NA except for the one labelled in the graph
# the variables that enter the fixed effects as numbers: in a term whose model frame column is numeric
# (e.g. x, log(x), poly(x, 2)), not only in factor(x) or as a factor or character column
# the covariates of the colours and of the point shapes and line types of the plots with several
# covariates: the shapes and line types by the covariate with the fewest values (the first in
# alphabetical order on a tie), if it has at most maxshape of them, and the colours by the
# combinations of the others. obs: the data; vars: the covariates. A list with colour and shape (NULL
# without shapes)
aesvars <- function(obs, vars, maxshape=6){
  if (length(vars) < 2) return(list(colour=vars, shape=NULL))
  nv <- vapply(vars, function(v) length(unique(obs[[v]][!is.na(obs[[v]])])), numeric(1))
  sh <- vars[order(nv, vars)][1]
  if (nv[[sh]] > maxshape) return(list(colour=vars, shape=NULL))
  list(colour=setdiff(vars, sh), shape=sh)
}

# the labels of the combinations of the covariates vars in the rows of nd, a factor with the levels in
# the order of the data obs: of the factor for a single factor, sorted otherwise
aeslabel <- function(nd, vars, obs){
  lab <- function(d) do.call(paste, c(lapply(vars, function(v) as.character(d[[v]])), sep=", "))
  lev <- if (length(vars) == 1 && is.factor(obs[[vars]])) levels(obs[[vars]]) else {
    u <- unique(obs[, vars, drop=FALSE])
    u <- u[stats::complete.cases(u), , drop=FALSE]
    unique(lab(u[do.call(order, unname(as.list(u))), , drop=FALSE]))
  }
  factor(lab(nd), levels=lev)
}

numericcovariates <- function(fterms){
  unique(as.character(unlist(lapply(fterms, function(ft){
    dc <- attr(ft$terms, "dataClasses")
    num <- names(dc)[dc == "numeric" | startsWith(dc, "nmatrix")]
    unlist(lapply(num, function(e) all.vars(str2lang(e))))
  }))))
}

curveplot <- function(x, xgrid=NULL, ngrid=200, split=FALSE, label=NULL, random=TRUE){
  tvar <- all.vars(x$formula[[3]])
  if (length(tvar) != 1) stop("the time of the model must be a single variable for fit=TRUE.")
  mf <- model.frame(x$formula, data=x$data, na.action=na.omit)
  y <- model.response(mf)
  # binomial and beta-binomial counts cbind(successes, failures): proportions, the scale of the curves
  if (is.matrix(y)) y <- y[, 1]/rowSums(y)
  obs <- x$data[rownames(mf), , drop=FALSE]
  d <- data.frame(time=obs[[tvar]], y=as.vector(y))
  d$label <- if (!is.null(label) && length(label) == nrow(d)) label else NA_character_
  if (is.null(xgrid)) xgrid <- seq(min(d$time), max(d$time), length.out=ngrid)
  if (!is.numeric(xgrid) || length(xgrid) < 2 || anyNA(xgrid)) stop("xgrid must be a numeric vector of at least two x values without missing values.")
  grid <- data.frame(sort(unique(xgrid)))
  names(grid) <- tvar

  covvars <- unique(unlist(lapply(x$fterms, function(ft) all.vars(ft$terms))))
  # with two or more covariates: the line type and the point shape by the covariate with the fewest
  # values (at most 6), the colour by the others, see aesvars
  av <- aesvars(obs, covvars)
  colvars <- av$colour
  ltvar <- av$shape
  # covariate combination of each row, for the colours; a single covariate in the order of its values
  covlab <- function(nd){
    if (length(colvars) == 0) return(rep("all", nrow(nd)))
    if (length(colvars) == 1){
      v <- obs[[colvars]]
      lev <- if (is.factor(v)) levels(v) else as.character(sort(unique(v[!is.na(v)])))
      return(factor(as.character(nd[[colvars]]), levels=lev))
    }
    do.call(paste, c(lapply(colvars, function(v) as.character(nd[[v]])), sep=", "))
  }
  d$cov <- covlab(obs)
  ltlab <- function(nd) if (is.null(ltvar)) NULL else aeslabel(nd, ltvar, obs)
  d$lt <- ltlab(obs)

  # a single numeric covariate of the colours: a continuous colour scale, and the population curves at
  # its 10%, 50% and 90% quantiles. Numeric as the fixed effects use it, not as stored in the data: a
  # numeric column in factor(x) has a curve for each value
  numcov <- length(colvars) == 1 && colvars %in% numericcovariates(x$fterms)
  if (numcov){
    covlab <- function(nd) nd[[colvars]]
    d$cov <- covlab(obs)
  }

  # population curves
  if (numcov){
    pc <- data.frame(signif(unique(stats::quantile(obs[[colvars]], c(0.1, 0.5, 0.9), na.rm=TRUE, names=FALSE)), 3))
    names(pc) <- colvars
    if (!is.null(ltvar)){
      lv <- unique(obs[, ltvar, drop=FALSE])
      lv <- lv[stats::complete.cases(lv), , drop=FALSE]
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

  # curves of the individuals, with the covariates of their first observation: of each combination of
  # the grouping variables of the random effect terms that random uses (all for TRUE, none for FALSE,
  # e.g. the plots for random = "Plot_ID" with plants nested in plots)
  ig <- NULL
  use <- reuse(x, random)
  if (any(use)){
    grpvars <- unique(unlist(lapply(x$reterms[use], function(tm) all.vars(str2lang(tm$name)[[3]]))))
    slopevars <- unique(unlist(lapply(x$reterms[use], function(tm) all.vars(tm$xterms$terms))))
    vars <- unique(c(grpvars, covvars, slopevars))
    ind <- obs[, vars, drop=FALSE]
    key <- do.call(paste, c(lapply(grpvars, function(v) as.character(ind[[v]])), sep="\r"))
    ind <- ind[!duplicated(key), , drop=FALSE]
    ind <- ind[stats::complete.cases(ind), , drop=FALSE]
    ind$curve <- seq_len(nrow(ind))
    ig <- merge(ind, grid)
    ig$y <- predict(x, newdata=ig, random=random)
    ig$time <- ig[[tvar]]
    ig$cov <- covlab(ig)
    ig$lt <- ltlab(ig)
  }

  yname <- deparse(x$formula[[2]])
  # rates (type="curves" alone): a panel of the growth rates of the population curves
  rates <- split
  split <- split && !is.null(ig)
  # the confidence bands of the curves and of the rates share one covariance matrix of the estimates,
  # computed here if the fit has none (control sdreport=FALSE)
  if (rates) x <- withsdreport(x, "the confidence bands of the plot")
  band <- NULL
  rg <- NULL
  if (rates){
    panels <- c(if (split) c(paste(yname, ": individuals and data", sep=""), paste(yname, ": population", sep=""))
                else paste(yname, ": data and fitted curves", sep=""),
                paste("Growth rate", if (split) ": population", " (", yname, " per ", tvar, ")", sep=""))
    d$panel <- factor(panels[1], levels=panels)
    if (split) ig$panel <- factor(panels[1], levels=panels)
    pg$panel <- factor(panels[length(panels) - 1], levels=panels)
    # growth rates of the population curves, with their 95% pointwise confidence intervals: predict
    # with deriv=1, the derivative of the curves in time by automatic differentiation, and Wald
    # intervals by the delta method
    rg <- pg
    rr <- predict(x, newdata=pg, random=FALSE, deriv=1, interval="confidence")
    rg[c("y", "lwr", "upr")] <- rr[c("fit", "lwr", "upr")]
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
    # the points shaped by the covariate of the line types, in one legend with them
    p <- ggplot2::ggplot(d, ggplot2::aes(x=time, y=y, colour=cov)) +
      ggplot2::geom_point(if (!is.null(ltvar)) ggplot2::aes(shape=lt), alpha=pointalpha(nrow(d)))
    if (!is.null(ig)) p <- p + ggplot2::geom_line(data=ig, lineaes, alpha=0.35)
    p <- p + band + ggplot2::geom_line(data=pg, lineaes, linewidth=1.2)
    if (!is.null(rg)) p <- p + bands(rg) + ggplot2::geom_line(data=rg, lineaes, linewidth=1.2)
    p <- p + ggplot2::labs(colour=if (length(colvars) > 0) paste(colvars, collapse=", "), linetype=if (!is.null(ltvar)) paste(ltvar, collapse=", "), shape=if (!is.null(ltvar)) paste(ltvar, collapse=", "))
    # opaque keys: the points are drawn faint, and their shapes would hardly show in the legend
    if (!is.null(ltvar)) p <- p + ggplot2::guides(shape=ggplot2::guide_legend(override.aes=list(alpha=1)))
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
    # the panel titles, e.g. "Growth rate: population (Height per DBH)", in smaller text and wrapped
    # over two lines if long, so that they fit the strips of narrow panels
    p <- p + ggplot2::facet_wrap(~ panel, nrow=1, scales="free_y", labeller=ggplot2::label_wrap_gen(width=30))
  }
  p <- p + ggplot2::labs(x=tvar, y=if (rates) NULL else yname,
                         title=if (!is.null(ig)) "Fitted curves: individuals and population" else if (nrow(pc) == 1) "Fitted curve" else "Fitted curves",
                         subtitle=if (numcov) paste("Population curves at the 10%, 50% and 90% quantiles of", colvars, "in the observations")) +
    theme_gcTMB()
  if (rates) p <- p + ggplot2::theme(strip.text=ggplot2::element_text(size=ggplot2::rel(0.75)))
  p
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

# the observations that the Bonferroni outlier test flags: those whose absolute standardised residual
# exceeds the quantile 1 - 0.05/(2n) of the t distribution on the residual degrees of freedom n - p
# (p the estimated parameters, with those of the variance and correlation) for the gaussian and lognormal families, whose scale is estimated,
# and of the standard normal distribution for the others, whose quantile residuals are standard normal
# under the model. res: the standardised residuals drawn, or NULL for the default ones (normalized or
# quantile). The indices of the flagged observations, largest first
outliertest <- function(x, res=NULL, random=TRUE, alpha=0.05){
  if (is.null(res)) res <- stats::residuals(x, type=if (x$family %in% c("gaussian", "lognormal")) "normalized" else "quantile", random=random)
  n <- sum(!is.na(res))
  if (n == 0) return(integer(0))
  q <- 1 - alpha/(2*n)
  df <- n - length(x$opt$par)
  crit <- if (x$family %in% c("gaussian", "lognormal") && df > 0) stats::qt(q, df) else stats::qnorm(q)
  i <- which(abs(res) > crit)
  i[order(abs(res[i]), decreasing=TRUE)]
}

# the labelled points of d$label (none if d has no label) redrawn in red, with their text in red next
# to them, on the side of the point towards the middle of the x range, so that it stays inside the panel
labeltext <- function(d, xvar, yvar){
  if (is.null(d$label) || all(is.na(d$label))) return(NULL)
  i <- !is.na(d$label)
  ld <- data.frame(x=d[[xvar]][i], y=d[[yvar]][i], label=d$label[i])
  if (!is.null(d$panel)) ld$panel <- d$panel[i]
  if (!is.null(d$term)) ld$term <- d$term[i]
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
      data.frame(par=relabels(tm)[k], group=tm$group, level=as.character(tm$levels), res=u[uoff + (k - 1)*nl + seq_len(nl)])
    }))
    uoff <<- uoff + nl*length(tm$pars)
    out
  }))
}

# columns of the plot data used in the aesthetics
utils::globalVariables(c("xv", "res", "x", "y", "theo", "intercept", "slope", "time", "cov", "curve", "panel", "lwr", "upr", "lt"))

# opacity of the points of a graph with n points: nearly opaque for few points and fainter for many,
# so that the density of overlapping points shows, e.g. how many residuals lie on the line of a QQ plot
pointalpha <- function(n) min(0.8, max(0.05, 8/sqrt(max(n, 1))))
