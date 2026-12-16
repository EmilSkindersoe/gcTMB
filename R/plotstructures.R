# The plots of the variance function (type="variance") and of the correlation structure
# (type="correlation") of plot.gcTMB.

# ---- variance ----

# the residual standard deviation sigma*g of the population curves (random effects zero) at the x values
# of xgrid, one line for each combination of the covariates of the fixed effects and the grouping
# variables of the variance function, with the empirical standard deviation of the residuals in bins of x:
# the root mean square of the residuals on the scale of the model (log(y) for the lognormal family),
# scaled to unit weight, e = r sigma g with r the Pearson residuals (with the random effects)
varianceplot <- function(x, xgrid=NULL, ngrid=200){
  if (!(x$family %in% c("gaussian", "lognormal"))) stop("the variance plot is for the gaussian and lognormal families, which have variance functions.")
  tvar <- all.vars(x$formula[[3]])
  if (length(tvar) != 1) stop("the x of the model must be a single variable for the variance plot.")
  obs <- x$data
  comps <- varcomps(x$variance)
  forms <- lapply(comps, function(vc) varform(attr(vc, "formula")))
  covtypes <- vapply(forms, function(vf) if (is.null(vf$cov)) -1L else varcovtype(vf$cov), integer(1))
  # the x axis: the x of the model, or the covariate of the variance function when it is another variable
  # of the data (e.g. varPower(form=~ Temperature))
  othercov <- unique(unlist(lapply(forms[covtypes == 0], function(vf) all.vars(vf$cov))))
  othercov <- setdiff(othercov, tvar)
  if (length(othercov) > 1 || (length(othercov) == 1 && length(all.vars(forms[[which(covtypes == 0)[1]]]$cov)) != 1)){
    stop("the variance plot draws the variance function against a single variable; draw it with sigma() and predict() instead.")
  }
  if (length(othercov) == 1 && any(covtypes %in% 1:2)){
    stop("the variance function depends on both ", othercov, " and the fitted curve, which the variance plot cannot draw against a single variable.")
  }
  xvar <- if (length(othercov) == 1) othercov else tvar
  xobs <- obs[[xvar]]
  if (!is.numeric(xobs)) stop("the variable ", xvar, " of the variance plot must be numeric.")
  groupvars <- unique(unlist(lapply(forms, function(vf) all.vars(vf$group))))
  # a variance for each value of x (e.g. varIdent(form=~ 1 | DAS)): only at the observed values
  stratax <- xvar %in% groupvars
  groupvars <- setdiff(groupvars, xvar)
  if (stratax){
    xs <- sort(unique(xobs[!is.na(xobs)]))
    if (!is.null(xgrid)){
      xs <- xs[xs %in% xgrid]
      if (length(xs) == 0) stop("the variance function has a variance for each value of ", xvar, ", and xgrid has none of the observed values.")
    }
  } else {
    if (is.null(xgrid)) xgrid <- seq(min(xobs, na.rm=TRUE), max(xobs, na.rm=TRUE), length.out=ngrid)
    if (!is.numeric(xgrid) || length(xgrid) < 2 || anyNA(xgrid)) stop("xgrid must be a numeric vector of at least two x values without missing values.")
    xs <- sort(unique(xgrid))
  }

  # the lines: the categorical covariates of the fixed effects and the grouping variables of the variance
  # function by their observed combinations; numeric covariates at their 10%, 50% and 90% quantiles
  covvars <- setdiff(unique(unlist(lapply(x$fterms, function(ft) all.vars(ft$terms)))), xvar)
  numvars <- intersect(covvars, numericcovariates(x$fterms))
  catvars <- setdiff(union(covvars, groupvars), numvars)
  pc <- if (length(catvars) > 0){
    u <- unique(obs[, catvars, drop=FALSE])
    u[stats::complete.cases(u), , drop=FALSE]
  } else data.frame(row.names=1)
  for (v in numvars){
    q <- data.frame(signif(unique(stats::quantile(obs[[v]], c(0.1, 0.5, 0.9), na.rm=TRUE, names=FALSE)), 3))
    names(q) <- v
    pc <- merge(pc, q)
  }
  pc$curve <- seq_len(nrow(pc))
  grid <- data.frame(xs)
  names(grid) <- xvar
  pg <- merge(pc, grid)
  # the time of the model when x is another covariate: any value, as g does not depend on the curve
  if (xvar != tvar) pg[[tvar]] <- stats::median(obs[[tvar]], na.rm=TRUE)
  pg$sd <- sigma(x)*fitvarmult(x, newdata=pg, random=FALSE)
  pg$xv <- pg[[xvar]]
  label <- function(d, vars){
    if (length(vars) == 0) return(rep("all", nrow(d)))
    do.call(paste, c(lapply(vars, function(v) as.character(d[[v]])), sep=", "))
  }
  # the shapes of the points of the empirical standard deviations by the categorical variable with the
  # fewest values, the colours by the others, as in the curves plot (see aesvars)
  av <- aesvars(obs, catvars)
  colvars <- av$colour
  shvars <- av$shape
  pg$cov <- label(pg, colvars)
  pg$sh <- if (length(shvars) > 0) aeslabel(pg, shvars, obs) else NA
  pg$lt <- if (length(numvars) > 0) label(pg, numvars) else NA

  # the empirical standard deviations, by the categorical variables, in bins of x: each observed value of
  # x with up to 30 of them, otherwise 10 bins of about equal numbers of observations
  dat <- x$obj$env$data
  use <- as.vector(dat$w) > 0
  e <- stats::residuals(x, type="pearson", random=TRUE)*sigma(x)*fitvarmult(x, random=TRUE)
  ed <- data.frame(xv=xobs, e=e, cov=label(obs, colvars), sh=label(obs, shvars))[use & is.finite(e) & !is.na(xobs), , drop=FALSE]
  ux <- sort(unique(ed$xv))
  ed$bin <- if (length(ux) <= 30) match(ed$xv, ux) else {
    br <- unique(stats::quantile(ed$xv, seq(0, 1, length.out=11), names=FALSE))
    findInterval(ed$xv, br, rightmost.closed=TRUE)
  }
  emp <- do.call(rbind, lapply(split(ed, list(ed$cov, ed$sh, ed$bin), drop=TRUE), function(b)
    data.frame(xv=mean(b$xv), sd=sqrt(mean(b$e^2)), n=nrow(b), cov=b$cov[1], sh=b$sh[1])))
  shp <- length(shvars) > 0
  if (shp) emp$sh <- factor(emp$sh, levels=levels(pg$sh))

  multi <- length(unique(pg$cov)) > 1
  numl <- length(numvars) > 0
  lineaes <- if (numl) ggplot2::aes(x=xv, y=sd, group=curve, linetype=lt) else ggplot2::aes(x=xv, y=sd, group=curve)
  pointaes <- if (shp) ggplot2::aes(x=xv, y=sd, size=n, shape=sh) else ggplot2::aes(x=xv, y=sd, size=n)
  if (multi){
    # the levels in the order of the data: of the factor for a single variable, sorted otherwise
    lev <- if (length(colvars) == 1 && is.factor(obs[[colvars]])) intersect(levels(obs[[colvars]]), pg$cov) else
      sort(unique(pg$cov))
    pg$cov <- factor(pg$cov, levels=lev)
    emp$cov <- factor(emp$cov, levels=lev)
    p <- ggplot2::ggplot(pg, ggplot2::aes(colour=cov)) +
      ggplot2::geom_point(data=emp, pointaes, alpha=0.6) +
      ggplot2::geom_line(lineaes, linewidth=1.1) +
      scale_colour_gcTMB() + ggplot2::labs(colour=paste(colvars, collapse=", "))
  } else {
    p <- ggplot2::ggplot(pg) +
      ggplot2::geom_point(data=emp, pointaes, colour="grey40", alpha=0.6) +
      ggplot2::geom_line(lineaes, colour=singlecolour(), linewidth=1.1)
  }
  if (stratax) p <- p + ggplot2::geom_point(ggplot2::aes(x=xv, y=sd, group=curve), colour=if (!multi) singlecolour(), size=1.6)
  yname <- deparse1(x$formula[[2]])
  if (x$family == "lognormal") yname <- paste("log(", yname, ")", sep="")
  sub <- if (is.null(x$variance)) "Constant standard deviation (no variance function)" else paste("Variance function:", vartext(x))
  p + sizescale(emp$n, "Observations") +
    ggplot2::expand_limits(y=0) +
    ggplot2::labs(x=xvar, y=paste("Residual standard deviation of", yname), title="Residual standard deviation",
                  subtitle=sub, linetype=if (numl) paste(numvars, collapse=", "),
                  shape=if (shp) paste(shvars, collapse=", ")) +
    theme_gcTMB()
}

# ---- correlation ----

# the empirical semivariogram of the residuals of a fit: half the mean squared difference of the
# residuals of two observations of the same group, in bins of the distance between them (in time, or in
# space), as Variogram() of nlme. form: ~ distance | group as in the correlation structures; NULL for
# the form of the correlation structure of the fit, or without one the x of the model within the finest
# grouping factor of the random effects. A data frame with the columns dist, gamma, n and resid (the
# residual type: types, by default "pearson" and, with a correlation structure, "normalized"), and the attributes form (the form used) and fitted (whether it is the one of the fit).
variogramdata <- function(x, form=NULL, types=NULL, nint=20, maxdist=NULL){
  cs <- x$correlation
  # the normalized residuals differ from the Pearson residuals only with a correlation structure
  if (is.null(types)) types <- if (is.null(cs)) "pearson" else c("pearson", "normalized")
  if (!is.null(form)){
    if (!inherits(form, "formula") || length(form) != 2) stop("form must be a one-sided formula, e.g. ~ DAS | Plant_ID or ~ X + Y | Plot.")
    cf <- corform(structure(numeric(0), formula=form))
  } else if (!is.null(cs)){
    cf <- corform(cs)
    form <- attr(cs, "formula")
  } else {
    tvar <- all.vars(x$formula[[3]])
    if (length(tvar) != 1) stop("the x of the model is not a single variable; give the distance in form, e.g. form=~ time | group.")
    cf <- list(time=as.name(tvar), group=NULL)
    form <- stats::as.formula(paste("~", tvar))
  }
  # the same distances as the correlation structure of the fit (whose curve the plot can then draw)
  samedist <- !is.null(cs) && identical(cf, corform(cs))
  data <- x$data
  n <- nrow(data)
  g <- corgroups(cf, data, x$reterms, function(t, data) obsgroups(x, t, data))
  ingroups <- !is.null(cf$group) || length(x$reterms) > 0
  use <- as.vector(x$obj$env$data$w) > 0
  env <- environment(form)
  if (is.null(cf$time)){
    pos <- matrix(0, n, 1)
    pos[use, 1] <- stats::ave(seq_len(sum(use)), g[use], FUN=seq_along)
  } else {
    pos <- sapply(spatialterms(cf$time), function(e){
      v <- eval(e, data, env)
      if (!is.numeric(v) || length(v) != n) stop("the distance variables of form must be numeric variables of the data.")
      v
    })
    pos <- matrix(pos, nrow=n)
  }
  metric <- if (!is.null(cs) && samedist && !is.null(attr(cs, "metric"))) attr(cs, "metric") else "euclidean"
  use <- use & stats::complete.cases(pos)
  res <- lapply(types, function(tp) as.vector(stats::residuals(x, type=tp, random=TRUE)))
  # the pairs of observations within each group
  pairs <- lapply(split(which(use), g[use]), function(i){
    if (length(i) < 2) return(NULL)
    D <- as.matrix(stats::dist(pos[i, , drop=FALSE], method=metric))
    lt <- which(lower.tri(D), arr.ind=TRUE)
    list(d=D[lt], a=i[lt[, 1]], b=i[lt[, 2]])
  })
  pairs <- pairs[!vapply(pairs, is.null, logical(1))]
  if (length(pairs) == 0) stop("no group has two or more observations, so the semivariogram has no pairs; give the groups in form, e.g. form=~ DAS | Plant_ID.")
  d <- unlist(lapply(pairs, `[[`, "d"), use.names=FALSE)
  a <- unlist(lapply(pairs, `[[`, "a"), use.names=FALSE)
  b <- unlist(lapply(pairs, `[[`, "b"), use.names=FALSE)
  keep <- d > 0
  if (!is.null(maxdist)) keep <- keep & d <= maxdist
  d <- d[keep]
  a <- a[keep]
  b <- b[keep]
  if (length(d) == 0) stop("the semivariogram has no pairs at a positive distance.")
  # the bins: each distance with up to nint of them (e.g. lags in time), otherwise nint bins of about
  # equal numbers of pairs
  ud <- sort(unique(d))
  bin <- if (length(ud) <= nint) match(d, ud) else {
    br <- unique(stats::quantile(d, seq(0, 1, length.out=nint + 1), names=FALSE))
    findInterval(d, br, rightmost.closed=TRUE)
  }
  out <- do.call(rbind, lapply(seq_along(types), function(k){
    sv <- (res[[k]][a] - res[[k]][b])^2/2
    data.frame(dist=as.vector(tapply(d, bin, mean)), gamma=as.vector(tapply(sv, bin, mean)), n=as.vector(tapply(d, bin, length)),
               resid=types[k])
  }))
  attr(out, "form") <- form
  attr(out, "fitted") <- samedist
  attr(out, "ingroups") <- ingroups
  out
}

# the semivariogram 1 - cor(d) of the correlation structure of a fit at the distances d (lags for corAR1)
corvariogram <- function(x, d){
  ct <- cortypeindex(x$correlation)
  cp <- corpars(x)
  if (ct <= 2) return(ifelse(d == 0, 0, 1 - cp[["rho"]]^d))
  if (ct == 5) return(ifelse(d == 0, 0, 1 - armaacf(cp, max(round(d)))[round(d) + 1]))
  nug <- if ("nugget" %in% names(cp)) cp[["nugget"]] else 0
  s <- d/cp[["range"]]
  ifelse(d == 0, 0, 1 - (1 - nug)*(if (ct == 3) exp(-s) else exp(-s^2)))
}

# the semivariogram plot: the empirical semivariogram of the Pearson residuals with the one of the fitted
# correlation structure, and, with a correlation structure, that of the normalized residuals, which is
# flat at 1 when the structure describes the correlation
correlationplot <- function(x, form=NULL){
  hascor <- !is.null(x$correlation) && x$family %in% c("gaussian", "lognormal")
  types <- if (hascor) c("pearson", "normalized") else "pearson"
  vd <- variogramdata(x, form, types)
  panels <- c(pearson="Pearson residuals", normalized="Normalized residuals")
  vd$panel <- factor(panels[vd$resid], levels=panels[types])
  form <- attr(vd, "form")
  rhs <- form[[2]]
  if (is.call(rhs) && identical(rhs[[1]], as.name("|"))) rhs <- rhs[[2]]
  xlab <- if (identical(rhs, 1) || identical(rhs, 1L)) "Lag (observations apart)" else
    if (length(spatialterms(rhs)) > 1) paste("Distance in", paste(vapply(spatialterms(rhs), deparse1, character(1)), collapse=", ")) else
      paste("Distance in", deparse1(rhs))
  p <- ggplot2::ggplot(vd, ggplot2::aes(x=dist, y=gamma)) +
    ggplot2::geom_hline(yintercept=1, colour="grey50", linetype="dashed") +
    ggplot2::geom_point(ggplot2::aes(size=n), colour="grey30", alpha=0.7)
  if (hascor && attr(vd, "fitted")){
    ct <- cortypeindex(x$correlation)
    disc <- ct %in% c(1, 5)
    dg <- if (disc) seq(0, max(vd$dist)) else seq(0, max(vd$dist), length.out=200)
    # the curve from just above 0, where it starts at the nugget
    if (!disc) dg[1] <- min(1e-6*max(vd$dist), dg[2]/100)
    fc <- data.frame(dist=dg, gamma=corvariogram(x, dg), panel=factor(panels[["pearson"]], levels=levels(vd$panel)))
    p <- p + ggplot2::geom_line(data=fc, colour=singlecolour(), linewidth=1.1)
    if (disc) p <- p + ggplot2::geom_point(data=fc, colour=singlecolour(), size=1.4)
  }
  sub <- if (hascor) paste("Correlation structure:", cortext(x)) else "No correlation structure"
  if (hascor && !attr(vd, "fitted")) sub <- paste(sub, "(not drawn: form gives other distances)")
  p <- p + sizescale(vd$n, "Pairs of\nresiduals") +
    ggplot2::expand_limits(y=0) +
    ggplot2::labs(x=xlab, y="Semivariance", title="Semivariogram of the residuals", subtitle=sub) +
    theme_gcTMB()
  if (length(types) > 1) p <- p + ggplot2::facet_wrap(~ panel, nrow=1)
  p
}

# the size of the points by the number of observations or pairs n, with a legend only when it differs
# between the points (a ratio of at least 1.5 between the largest and the smallest)
sizescale <- function(n, name){
  if (max(n) < 1.5*min(n)) return(list(ggplot2::scale_size_area(max_size=3), ggplot2::guides(size="none")))
  ggplot2::scale_size_area(max_size=3.5, name=name)
}

utils::globalVariables(c("sd", "n", "gamma", "dist", "e", "bin", "sh"))
