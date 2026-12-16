# Bootstrap, likelihood ratio tests, simulation and diagnostic plots.

test_that("bootstrap refits equal gcTMB fits to the simulated responses", {
  d <- simgauss("gompertz")
  f <- gcTMB(y ~ day, truncated=FALSE, data=d, model="gompertz")
  bt <- bootstrap(f, nsim=5, seed=1, progress=FALSE)
  expect_s3_class(bt, "bootstrap.gcTMB")
  sims <- simulate(f, nsim=5, seed=1)
  f1 <- gcTMB(y ~ day, truncated=FALSE, data=transform(d, y=sims[[1]]), model="gompertz")
  expect_equal(unname(bt$estimates[1, ]), unname(coef(f1)), tolerance=1e-5)
  expect_output(print(bt), "5 of 5 fits converged")
})

test_that("bootstrap intervals of coefficients and times", {
  f <- gcTMB(y ~ day, truncated=FALSE, data=simgauss("logistic"))
  bt <- bootstrap(f, nsim=200, seed=2, progress=FALSE)
  cb <- confint(f, method="boot", boot=bt)
  cw <- confint(f, method="wald")
  expect_equal(unname(cb[1:3, ]), unname(cw[1:3, ]), tolerance=0.05)
  tt <- timeto(f, c(10, 90))
  tb <- confint(tt, boot=bt)
  # the times of the bootstrap coefficients
  q <- bt$estimates[, 2] + bt$estimates[, 3]*qlogis(0.9)
  expect_equal(unname(tb[2, ]), unname(quantile(q, c(0.025, 0.975))), tolerance=1e-8)
  expect_error(confint(f, boot=bootstrap(gcTMB(y ~ day, truncated=FALSE, data=simgauss("gompertz"), model="gompertz"), nsim=2, progress=FALSE)), "different model")
})

test_that("anova gives likelihood ratio tests and F-tests", {
  d <- rbind(cbind(simgauss("logistic", seed=1), trt="a"),
             cbind(simgauss("logistic", seed=2, b=c(60, 10, 2.5)), trt="b"))
  d$trt <- factor(d$trt)
  f0 <- gcTMB(y ~ day, truncated=FALSE, data=d)
  f1 <- gcTMB(y ~ day, truncated=FALSE, fform=b1 ~ trt, data=d)
  a <- anova(f0, f1)
  expect_equal(a$LR[2], 2*(as.numeric(logLik(f1)) - as.numeric(logLik(f0))))
  expect_equal(a$Df[2], 1)
  expect_lt(a[["Pr(>LR)"]][2], 0.001)
  # F-test as anova of nls
  n0 <- nlsfit("logistic", d)
  n1 <- nls(y ~ (a1 + a2*(trt == "b"))/(1 + exp(-(day - b2)/b3)), data=d, start=list(a1=50, a2=10, b2=10, b3=2.5))
  af <- anova(f0, f1, test="F")
  an <- anova(n0, n1)
  expect_equal(af$F[2], an[["F value"]][2], tolerance=1e-6)
  expect_equal(af[["Pr(>F)"]][2], an[["Pr(>F)"]][2], tolerance=1e-6)
  # observations with zero weights do not count in the residual degrees of freedom
  w <- rep(c(1, 0), c(nrow(d) - 5, 5))
  afw <- anova(gcTMB(y ~ day, truncated=FALSE, data=d, weights=w), gcTMB(y ~ day, truncated=FALSE, fform=b1 ~ trt, data=d, weights=w), test="F")
  ds <- d[w > 0, ]
  afs <- anova(gcTMB(y ~ day, truncated=FALSE, data=ds), gcTMB(y ~ day, truncated=FALSE, fform=b1 ~ trt, data=ds), test="F")
  expect_equal(afw$Res.Df, afs$Res.Df)
  expect_equal(afw$F[2], afs$F[2], tolerance=1e-5)
  expect_error(anova(f0), "at least two")
  expect_error(anova(f0, gcTMB(y ~ day, truncated=FALSE, data=simgauss("logistic"))), "same data")
  # models with b1 the asymptote and the maximum growth rate are not nested: a warning naming both
  f1r <- refit(f1, b1type="rate")
  expect_warning(ar <- anova(f0, f1r), "differ in b1type \\(b1 the asymptote in f0, the maximum growth rate in f1r\\)")
  expect_equal(ar$LR[2], 2*(as.numeric(logLik(f1r)) - as.numeric(logLik(f0))))
  expect_no_warning(anova(f0, f1))
  expect_no_warning(anova(refit(f0, b1type="rate"), f1r))
})

test_that("anova of models with and without random effects, and bootstrap tests", {
  d <- simre()
  f0 <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d)
  f1 <- gcTMB(y ~ day, truncated=FALSE, rform=b1 + b2 ~ 1 | id, data=d)
  a <- anova(f0, f1)
  expect_equal(a$Df[2], 2)
  ab <- anova(f0, f1, test="boot", nsim=10, seed=1, progress=FALSE)
  expect_true(all(c("Pr(boot)") %in% names(ab)))
  expect_length(attr(ab, "boot")[[1]], 10)
})

test_that("simulate has the mean and variance of the fitted model", {
  d <- simre()
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d)
  s <- simulate(f, nsim=2000, seed=1)
  expect_equal(dim(s), c(nrow(d), 2000))
  # new random effects: the marginal variance includes the variance of b1 times F^2
  Fz <- predict(f, random=FALSE)/bcoef(f)[[1]]
  vc <- gcTMB:::recov(f)[[1]]
  v <- residpar(f)^2 + vc$sd^2*Fz^2
  expect_equal(rowMeans(s), predict(f, random=FALSE), tolerance=0.02)
  expect_equal(apply(s, 1, var), v, tolerance=0.15)
  # with the fitted random effects
  s2 <- simulate(f, nsim=2000, seed=1, re="fitted")
  expect_equal(rowMeans(s2), predict(f), tolerance=0.02)
})

test_that("fixed effects and variance components are recovered", {
  d <- simre(ng=40, sd1=5, sd2=1, seed=11)
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 + b2 ~ 1 | id, data=d)
  se <- sqrt(diag(vcov(f)))[1:3]
  expect_true(all(abs(bcoef(f) - truepars) < 3*se))
  expect_equal(unname(gcTMB:::recov(f)[[1]]$sd), c(5, 1), tolerance=0.35)
})

test_that("plot gives diagnostic ggplots", {
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=simre())
  p <- plot(f, type=c("validation1", "validation2"), draw=FALSE, seed=1)
  # validation1: the three residual graphs, without the curves (type = "curves")
  expect_equal(names(p), c("fitted_plot", "time_plot", "qq_plot", "ranef_plot"))
  expect_equal(names(plot(f, draw=FALSE)), c("fitted_plot", "time_plot", "qq_plot"))
  expect_equal(names(plot(f, type=c("validation1", "curves"), draw=FALSE)), c("fitted_plot", "time_plot", "qq_plot", "curves_plot"))
  expect_equal(names(plot(f, type="validation2", draw=FALSE)), "ranef_plot")
  expect_true(all(vapply(p, inherits, logical(1), "ggplot")))
  expect_equal(p$time_plot$labels$x, "day")
  expect_equal(p$time_plot$labels$title, "Residuals vs day")
  # the largest absolute residual is labelled by its individual in the residual graphs
  r <- residuals(f, type="normalized")
  imax <- which.max(abs(r))
  istext <- function(l) inherits(l$geom, "GeomText")
  for (g in c("fitted_plot", "time_plot", "qq_plot")){
    tl <- Filter(istext, p[[g]]$layers)
    expect_length(tl, 1)
    expect_equal(tl[[1]]$data$label, as.character(f$data$id[imax]))
  }
  expect_equal(Filter(istext, p$time_plot$layers)[[1]]$data$y, r[[imax]])
  # the QQ plots of the random effects: the level with the largest random effect of each term
  rt <- Filter(istext, p$ranef_plot$layers)
  expect_length(rt, 1)
  u <- gcTMB:::ranefdata(f)
  u$term <- paste(u$par, "|", u$group)
  big <- vapply(split(u, u$term), function(x) x$level[which.max(abs(x$res))], character(1))
  expect_setequal(rt[[1]]$data$label, unname(big))
  # validation2: a row for each grouping factor, in the order of the terms, a column for each parameter
  d2 <- simre()
  d2$grp <- factor(as.integer(factor(d2$id)) %% 3)
  f2 <- gcTMB(y ~ day, truncated=FALSE, rform=list(b1 + b2 ~ 1 | id, b1 ~ 1 | grp), data=d2)
  pr <- plot(f2, type="validation2", draw=FALSE)$ranef_plot
  lay <- ggplot2::ggplot_build(pr)$layout$layout
  expect_equal(as.character(lay$term), c("b1 | id", "b2 | id", "b1 | grp", "b2 | grp"))
  expect_equal(lay$ROW, c(1, 1, 2, 2))
  expect_equal(lay$COL, c(1, 2, 1, 2))
  expect_false(any(pr$data$term == "b2 | grp"))
  # outliers: the three largest absolute residuals labelled, in each graph; none with outliers=0
  i3 <- order(abs(r), decreasing=TRUE)[1:3]
  p3 <- plot(f, outliers=3, draw=FALSE)
  for (g in c("fitted_plot", "time_plot", "qq_plot")){
    expect_setequal(Filter(istext, p3[[g]]$layers)[[1]]$data$label, as.character(f$data$id[i3]))
  }
  expect_setequal(Filter(istext, p3$time_plot$layers)[[1]]$data$y, r[i3])
  # the labelled points are redrawn in red, and so are their labels
  isred <- function(l) inherits(l$geom, "GeomPoint") && identical(l$aes_params$colour, gcTMBcol$highlight)
  for (g in c("fitted_plot", "time_plot", "qq_plot")){
    rp <- Filter(isred, p3[[g]]$layers)
    expect_length(rp, 1)
    expect_equal(nrow(rp[[1]]$data), 3)
    expect_equal(Filter(istext, p3[[g]]$layers)[[1]]$aes_params$colour, gcTMBcol$highlight)
  }
  expect_setequal(Filter(isred, p3$time_plot$layers)[[1]]$data$y, r[i3])
  p00 <- plot(f, outliers=0, draw=FALSE)
  for (g in names(p00)) expect_length(Filter(istext, p00[[g]]$layers), 0)
  expect_error(plot(f, outliers=-1), "non-negative integer")
  expect_error(plot(f, outliers=1.5), "non-negative integer")
  # nested random effects: the label is the level of the finest grouping factor
  dn <- simre()
  dn$plot <- factor(as.integer(factor(dn$id)) %% 4)
  fn <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | plot/id, data=dn)
  rn <- residuals(fn, type="normalized")
  ln <- Filter(istext, plot(fn, which=1, draw=FALSE)$fitted_plot$layers)[[1]]$data$label
  fine <- which.max(vapply(fn$reterms, function(tm) length(tm$levels), numeric(1)))
  expect_equal(ln, gcTMB:::obsgroups(fn, fine)[which.max(abs(rn))])
  expect_true(grepl(as.character(dn$id[which.max(abs(rn))]), ln, fixed=TRUE))
  # without random effects: the label is the row name in the data
  f0 <- gcTMB(y ~ day, truncated=FALSE, data=simgauss("logistic"))
  p0 <- plot(f0, draw=FALSE)
  r0 <- residuals(f0, type="normalized")
  for (g in c("fitted_plot", "time_plot", "qq_plot")) expect_equal(Filter(istext, p0[[g]]$layers)[[1]]$data$label, rownames(f0$data)[which.max(abs(r0))])
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(f))
  expect_error(plot(f0, type="validation2"), "no random effects")
  expect_equal(names(plot(f0, type=c("validation1", "validation2"), draw=FALSE)), c("fitted_plot", "time_plot", "qq_plot"))
  expect_error(plot(f, which=4), "type=\"validation2\"")
})

test_that("the QQ plot of non-normal residuals warns", {
  fp <- gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson", fix=c(b4=FALSE))
  expect_warning(plot(fp, residuals="pearson", draw=FALSE), "not normally distributed")
  expect_warning(plot(fp, residuals="response", which=3, draw=FALSE), "not normally distributed")
  expect_no_warning(plot(fp, draw=FALSE, seed=1))
  expect_no_warning(plot(fp, residuals="pearson", which=1:2, draw=FALSE))
  # default residuals: quantile for the count families, normalized for the gaussian family
  expect_equal(plot(fp, which=1, draw=FALSE, seed=1)$fitted_plot$labels$y, "Quantile residuals")
  f <- gcTMB(y ~ day, truncated=FALSE, data=simgauss("logistic"))
  expect_equal(plot(f, which=1, draw=FALSE)$fitted_plot$labels$y, "Normalized residuals")
  expect_no_warning(plot(f, residuals="pearson", draw=FALSE))
})

test_that("plot with type='curves' draws the curves of the individuals and the population", {
  d <- simre()
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d)
  p <- plot(f, type="curves", draw=FALSE)$curves_plot
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  # points, the curve of each individual, the confidence band and one population curve
  expect_equal(nrow(b$data[[1]]), nrow(d))
  expect_equal(length(unique(b$data[[2]]$group)), length(unique(d$id)))
  expect_equal(length(unique(b$data[[4]]$group)), 1)
  # the curve of an individual at its observed times is its fitted curve
  ig <- p$layers[[2]]$data
  id1 <- ig[ig$id == ig$id[1], ]
  expect_equal(id1$y, predict(f, newdata=id1))
  # population curve with the random effects at zero
  pg <- p$layers[[4]]$data
  expect_equal(pg$y, predict(f, newdata=pg, random=FALSE))
  # its 95% confidence band, in the population panel, around the curve
  expect_s3_class(p$layers[[3]]$geom, "GeomRibbon")
  ci <- predict(f, newdata=pg, random=FALSE, interval="confidence")
  expect_equal(p$layers[[3]]$data$lwr, ci$lwr)
  expect_equal(p$layers[[3]]$data$upr, ci$upr)
  expect_true(all(pg$lwr < pg$y & pg$y < pg$upr))
  expect_true(all(p$layers[[3]]$data$panel == "y: population"))
  # the growth rates of the population curve in a third panel, with their confidence band
  expect_equal(levels(p$data$panel), c("y: individuals and data", "y: population", "Growth rate: population (y per day)"))
  rg <- p$layers[[6]]$data
  expect_true(all(rg$panel == "Growth rate: population (y per day)"))
  expect_true(all(rg$lwr < rg$y & rg$y < rg$upr))
  # at the time of the maximum rate: the rate and standard error of maxrate
  mr <- maxrate(f, newdata=d[1, ], random=FALSE)
  # (the band of the plot is predict with deriv=1, exact by automatic differentiation)
  expect_equal(rg[c("y", "lwr", "upr")], predict(f, newdata=rg, random=FALSE, deriv=1, interval="confidence")[c("fit", "lwr", "upr")],
               ignore_attr=TRUE)
  nd1 <- d[1, ]
  nd1$day <- coef(mr)[["tmax:1"]]
  rm <- predict(f, newdata=nd1, random=FALSE, deriv=1, se.fit=TRUE)
  expect_equal(rm$fit, coef(mr)[["rate:1"]], tolerance=1e-6, ignore_attr=TRUE)
  expect_equal(rm$se.fit, sqrt(vcov(mr)["rate:1", "rate:1"]), tolerance=1e-4, ignore_attr=TRUE)
  # fitted with sdreport=FALSE: the plot computes the covariance once, with one warning, and draws both
  # bands as the fit with it
  fn <- refit(f, control=list(sdreport=FALSE))
  w <- character(0)
  pn <- withCallingHandlers(plot(fn, type="curves", draw=FALSE)$curves_plot,
                            warning=function(cnd){ w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_length(w, 1)
  expect_match(w, "computed for the confidence bands of the plot.*sdreport=TRUE")
  expect_equal(pn$layers[[3]]$data[c("lwr", "upr")], p$layers[[3]]$data[c("lwr", "upr")], tolerance=1e-5)
  expect_equal(pn$layers[[6]]$data[c("lwr", "upr")], rg[c("lwr", "upr")], tolerance=1e-5)
  # the fit itself keeps no covariance
  expect_s3_class(fn$sdrl, "nosdreport")
  # curves at given times
  pt <- plot(f, type="curves", draw=FALSE, xgrid=seq(0, 5, by=0.5))$curves_plot
  expect_equal(sort(unique(pt$layers[[4]]$data$time)), seq(0, 5, by=0.5))
  expect_error(plot(f, type="curves", xgrid=1), "at least two x values")

  # covariates: a population curve for each level, coloured
  d$grp <- factor(rep(c("a", "b"), length.out=length(unique(d$id))))[as.integer(factor(d$id))]
  fg <- gcTMB(y ~ day, fform=b1 ~ grp, truncated=FALSE, rform=b1 ~ 1 | id, data=d)
  pgp <- plot(fg, type="curves", draw=FALSE)$curves_plot
  expect_equal(length(unique(pgp$layers[[4]]$data$curve)), 2)
  expect_equal(pgp$labels$colour, "grp")
  # a band for each population curve, filled by its covariate, without a legend of its own
  expect_equal(length(unique(pgp$layers[[3]]$data$curve)), 2)
  expect_false(pgp$layers[[3]]$show.legend)

  # two covariates: the line type by the one with fewer values, the colour by the other
  d$h <- factor(rep(c("x", "y", "z"), length.out=length(unique(d$id))))[as.integer(factor(d$id))]
  d$k <- factor(rep(c("u", "v"), length.out=length(unique(d$id))))[as.integer(factor(d$id))]
  f2 <- gcTMB(y ~ day, fform=b1 ~ h + k, truncated=FALSE, rform=b1 ~ 1 | id, data=d)
  p2 <- plot(f2, type="curves", draw=FALSE)$curves_plot
  expect_equal(p2$labels$colour, "h")
  expect_equal(p2$labels$linetype, "k")
  # the points shaped by the same covariate, in the legend of the line types
  expect_equal(p2$labels$shape, "k")
  b2 <- ggplot2::ggplot_build(p2)
  expect_equal(length(unique(b2$data[[1]]$shape)), 2)
  expect_equal(as.character(p2$data$lt), as.character(d$k))
  # one covariate: no shapes
  expect_null(pgp$labels$shape)
  expect_equal(nlevels(p2$layers[[4]]$data$lt), 2)
  expect_equal(length(unique(p2$layers[[4]]$data$curve)), 6)

  # without random effects: only the population curve
  f0 <- gcTMB(y ~ day, truncated=FALSE, data=simgauss("logistic"))
  p0 <- plot(f0, type="curves", draw=FALSE)$curves_plot
  # the data with the curve, and the growth rate with its band
  expect_equal(length(p0$layers), 4)
  expect_equal(levels(p0$data$panel), c("y: data and fitted curves", "Growth rate (y per day)"))
  # titles: a single curve without random effects, curves with them or with covariates
  expect_equal(p0$labels$title, "Fitted curve")
  expect_equal(p$labels$title, "Fitted curves: individuals and population")
  dg <- simgauss("logistic")
  dg$g <- factor(rep(c("a", "b"), length.out=nrow(dg)))
  pg0 <- plot(gcTMB(y ~ day, fform=b1 ~ g, truncated=FALSE, data=dg), type="curves", draw=FALSE)$curves_plot
  expect_equal(pg0$labels$title, "Fitted curves")
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(plot(f, type="curves"))
  # validation plots with the curves last
  pb <- plot(f, type=c("validation1", "validation2", "curves"), draw=FALSE, seed=1)
  expect_equal(names(pb), c("fitted_plot", "time_plot", "qq_plot", "ranef_plot", "curves_plot"))
  expect_silent(plot(f, type=c("curves", "validation1")))
  expect_equal(names(plot(f, type=c("curves", "validation1"), draw=FALSE)), c("fitted_plot", "time_plot", "qq_plot", "curves_plot"))
  # curves alone carry no label
  expect_length(Filter(function(l) inherits(l$geom, "GeomText"), p$layers), 0)
  # the curves on a validation page are the same graph as type = "curves"
  pc <- plot(f, type="curves", draw=FALSE)$curves_plot
  expect_equal(length(pb$curves_plot$layers), length(pc$layers))
  expect_equal(class(pb$curves_plot$facet), class(pc$facet))
  # validation: the default page has the three residual graphs and no curves
  pv <- plot(fg, draw=FALSE)
  expect_equal(names(pv), c("fitted_plot", "time_plot", "qq_plot"))
  expect_null(pv$curves_plot)
  # curves alone: the individuals with the data, the population curves and their growth rates in
  # three panels, one legend
  expect_s3_class(pgp$facet, "FacetWrap")
  bg <- ggplot2::ggplot_build(pgp)
  expect_equal(unique(bg$data[[1]]$PANEL), factor(1, levels=1:3))
  expect_equal(unique(bg$data[[2]]$PANEL), factor(1, levels=1:3))
  expect_equal(unique(bg$data[[3]]$PANEL), factor(2, levels=1:3))
  expect_equal(unique(bg$data[[6]]$PANEL), factor(3, levels=1:3))
  expect_false(identical(pgp$theme$legend.position, "none"))
  # the curves of the individuals and of the population on a common y axis
  expect_equal(ggplot2::layer_scales(pgp, 1, 1)$y$range$range, ggplot2::layer_scales(pgp, 1, 2)$y$range$range)
  # without random effects: the data with the curve, and the growth rate
  expect_s3_class(p0$facet, "FacetWrap")
})

test_that("the curves plot of a numeric covariate says which quantiles its population curves are at, with small wrapped strips", {
  f <- gcTMB(Height ~ DBH, fform=b1 ~ Dmean, data=PineHeightDiameter, model="chapmanrichards")
  p <- plot(f, type="curves", draw=FALSE)$curves_plot
  expect_identical(p$labels$subtitle, "Population curves at the 10%, 50% and 90% quantiles of Dmean in the observations")
  q <- signif(quantile(PineHeightDiameter$Dmean, c(0.1, 0.5, 0.9), names=FALSE), 3)
  expect_equal(sort(unique(p$layers[[2]]$data$Dmean)), sort(unique(q)))
  # the strip text is smaller than that of theme_bw, and long panel titles are wrapped
  expect_equal(unclass(p$theme$strip.text$size), 0.75)
  lab <- ggplot2::ggplot_build(p)$layout$layout$panel
  expect_true(any(grepl("\n", as.character(p$facet$params$labeller(data.frame(panel=levels(lab)))[[1]]))))
  # a factor covariate has no such subtitle
  df <- FabaHeights25
  df$trt <- factor(df$Treatment)
  pf <- plot(gcTMB(Height ~ DAS, fform=b1 ~ trt, data=df), type="curves", draw=FALSE)$curves_plot
  expect_null(pf$labels$subtitle)
})

test_that("the curves plot treats a numeric column in factor() as discrete, with a curve for each value", {
  d <- FabaHeights25
  d$dose <- as.numeric(as.character(d$Treatment))
  f <- gcTMB(Height ~ DAS, fform=b1 ~ factor(dose), data=d)
  expect_identical(numericcovariates(f$fterms), character(0))
  p <- plot(f, type="curves", draw=FALSE)$curves_plot
  pop <- p$layers[[2]]$data
  expect_setequal(unique(pop$dose), c(0.1, 0.3, 0.5, 0.6, 0.8))
  expect_null(p$labels$subtitle)
  # the colours in the order of the values
  expect_identical(levels(pop$cov), c("0.1", "0.3", "0.5", "0.6", "0.8"))
  # a numeric term, also in a function of the column, keeps the continuous scale and the quantiles
  expect_identical(numericcovariates(gcTMB(Height ~ DAS, fform=b1 ~ log(dose), data=d)$fterms), "dose")
  # the factor Treatment of FabaHeights25: a curve for each level
  pt <- plot(gcTMB(Height ~ DAS, fform=b1 ~ Treatment, data=FabaHeights25), type="curves", draw=FALSE)$curves_plot
  expect_identical(levels(pt$layers[[2]]$data$cov), levels(FabaHeights25$Treatment))
})

test_that("plot() takes the grid of the curves as xgrid, and the former name times with a warning", {
  f <- gcTMB(Height ~ DAS, data=FabaHeights25)
  p1 <- plot(f, type="curves", draw=FALSE, xgrid=seq(0, 70, by=1))$curves_plot
  expect_equal(range(p1$layers[[2]]$data$DAS), c(0, 70))
  expect_warning(p2 <- plot(f, type="curves", draw=FALSE, times=seq(0, 70, by=1))$curves_plot, "now called xgrid")
  expect_equal(p2$layers[[2]]$data$DAS, p1$layers[[2]]$data$DAS)
  # other unknown arguments are still reported
  expect_warning(plot(f, type="curves", draw=FALSE, timez=1), "timez")
})
