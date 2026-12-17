# the plots of the variance function and of the correlation structure: plot(type="variance") and
# plot(type="correlation"), with the semivariogram of variogramdata()

# half the mean squared difference of r over the pairs of the same group, by distance: brute force
bruteforce <- function(r, pos, g){
  out <- NULL
  for (i in seq_along(r)) for (j in seq_along(r)){
    if (i < j && g[i] == g[j]) out <- rbind(out, data.frame(d=abs(pos[i] - pos[j]), sv=(r[i] - r[j])^2/2))
  }
  out <- out[out$d > 0, ]
  agg <- aggregate(sv ~ d, out, mean)
  agg$n <- as.vector(table(out$d))
  agg
}

test_that("the semivariogram is half the mean squared difference of residuals of the same group", {
  d <- simre()
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 + b2 ~ 1 | id, data=d, correlation=corCAR1(form=~ day | id))
  vd <- gcTMB:::variogramdata(f)
  # pearson and normalized residuals, each at the 12 lags of 2 days between the times 0, 2, ..., 24
  expect_setequal(vd$resid, c("pearson", "normalized"))
  vp <- vd[vd$resid == "pearson", ]
  bf <- bruteforce(residuals(f, type="pearson"), d$day, d$id)
  expect_equal(vp$dist, bf$d)
  expect_equal(vp$gamma, bf$sv)
  expect_equal(vp$n, bf$n)
  vn <- vd[vd$resid == "normalized", ]
  expect_equal(vn$gamma, bruteforce(residuals(f, type="normalized"), d$day, d$id)$sv)
  # pairs never cross groups: with one observation per group there are none
  expect_error(gcTMB:::variogramdata(f, form=~ day | interaction(id, day)), "no group has two or more observations")
})

test_that("without a correlation structure, the semivariogram is in the x of the model within the random effects groups", {
  d <- simre()
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d)
  vd <- gcTMB:::variogramdata(f)
  expect_identical(unique(vd$resid), "pearson")
  expect_false(attr(vd, "fitted"))
  expect_equal(vd$gamma, bruteforce(residuals(f, type="pearson"), d$day, d$id)$sv)
  # a form gives other distances and groups: the positions within the group, in the order of the data
  vl <- gcTMB:::variogramdata(f, form=~ 1 | id)
  expect_equal(vl$dist, 1:12)
  expect_equal(vl$gamma, bruteforce(residuals(f, type="pearson"), d$day/2, d$id)$sv)
})

test_that("continuous distances are binned into nint bins of about equal numbers of pairs", {
  set.seed(4)
  d <- simgauss("logistic", nrep=2)
  d$px <- runif(nrow(d), 0, 50)
  d$py <- runif(nrow(d), 0, 50)
  d$plot <- factor(rep(1:2, length.out=nrow(d)))
  f <- gcTMB(y ~ day, truncated=FALSE, data=d)
  vd <- gcTMB:::variogramdata(f, form=~ px + py | plot, nint=10)
  expect_equal(nrow(vd), 10)
  npairs <- sum(choose(table(d$plot), 2))
  expect_equal(sum(vd$n), npairs)
  expect_true(all(diff(vd$dist) > 0))
  # the mean of all squared differences is the pair-weighted mean of the bins
  D <- lapply(split(seq_len(nrow(d)), d$plot), function(i){
    r <- residuals(f, type="pearson")[i]
    outer(r, r, "-")[lower.tri(diag(length(i)))]^2/2
  })
  expect_equal(sum(vd$gamma*vd$n)/npairs, mean(unlist(D)))
})

test_that("the fitted semivariogram is one minus the correlation of the structure", {
  d <- simre()
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d, correlation=corCAR1(form=~ day | id))
  rho <- corpars(f)[["rho"]]
  expect_equal(gcTMB:::corvariogram(f, c(0, 2, 5)), c(0, 1 - rho^2, 1 - rho^5))
  set.seed(5)
  d$px <- runif(nrow(d), 0, 20)
  d$py <- runif(nrow(d), 0, 20)
  fe <- gcTMB(y ~ day, truncated=FALSE, data=d, correlation=corExp(c(5, 0.2), form=~ px + py | id, nugget=TRUE))
  cp <- corpars(fe)
  dd <- c(0, 1, 7)
  R <- gcTMB:::spatialcor(3, matrix(c(0, 1, 7), 1, 3), cp)
  expect_equal(gcTMB:::corvariogram(fe, dd), c(0, 1 - R[1, 2:3]))
  # just above zero, the semivariogram is the nugget
  expect_equal(gcTMB:::corvariogram(fe, 1e-10), cp[["nugget"]], tolerance=1e-8)
})

test_that("plot draws the semivariogram with the curve of the structure and a panel of the normalized residuals", {
  d <- simre()
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d, correlation=corCAR1(form=~ day | id))
  p <- plot(f, type="correlation", draw=FALSE)
  expect_named(p, "correlation_plot")
  expect_s3_class(p$correlation_plot, "ggplot")
  expect_setequal(levels(p$correlation_plot$data$panel), c("Pearson residuals", "Normalized residuals"))
  # the fitted curve is a layer of its own
  expect_true(any(vapply(p$correlation_plot$layers, function(l) inherits(l$geom, "GeomLine"), logical(1))))
  # without a structure: one panel and no curve
  f0 <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d)
  p0 <- plot(f0, type="correlation", draw=FALSE)$correlation_plot
  expect_identical(levels(p0$data$panel), "Pearson residuals")
  expect_false(any(vapply(p0$layers, function(l) inherits(l$geom, "GeomLine"), logical(1))))
  # with the validation plots, the curves stay last
  expect_named(plot(f, type=c("validation1", "correlation"), draw=FALSE), c("fitted_plot", "time_plot", "qq_plot", "correlation_plot"))
})

test_that("the variance plot draws sigma g of the population curves at xgrid", {
  d <- simre()
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d, variance=varPower())
  p <- plot(f, type="variance", xgrid=seq(1, 24, by=0.5), draw=FALSE)$variance_plot
  pd <- p$data
  expect_equal(pd$day, seq(1, 24, by=0.5))
  mu <- predict(f, newdata=data.frame(day=pd$day), random=FALSE)
  expect_equal(pd$sd, sigma(f)*abs(mu)^varpars(f)[["power"]])
  # the empirical standard deviation of each time: the root mean square of the residuals
  emp <- p$layers[[1]]$data
  e <- residuals(f, type="response")
  expect_equal(emp$sd, as.vector(sqrt(tapply(e^2, d$day, mean))))
  expect_equal(emp$xv, sort(unique(d$day)))
  # without a variance function: sigma
  f0 <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d)
  expect_equal(plot(f0, type="variance", draw=FALSE)$variance_plot$data$sd, rep(sigma(f0), 200))
})

test_that("the variance plot draws a line for each stratum and group, and varIdent of x at the observed x", {
  d <- simre()
  d$trt <- factor(ifelse(as.integer(d$id) <= 6, "a", "b"))
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d, variance=varIdent(form=~ 1 | trt))
  pd <- plot(f, type="variance", draw=FALSE)$variance_plot$data
  expect_setequal(as.character(pd$cov), c("a", "b"))
  ratio <- varpars(f)
  expect_equal(pd$sd[pd$cov == "b"], rep(sigma(f)*ratio[["b"]], 200))
  # a variance for each time: at the observed times only, those of xgrid among them
  fd <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d, variance=varIdent(form=~ 1 | day))
  expect_equal(plot(fd, type="variance", draw=FALSE)$variance_plot$data$day, sort(unique(d$day)))
  expect_equal(plot(fd, type="variance", xgrid=c(3, 4, 6), draw=FALSE)$variance_plot$data$day, c(4, 6))
  expect_error(plot(fd, type="variance", xgrid=c(3, 5), draw=FALSE), "none of the observed values")
})

test_that("the variance plot is for the gaussian and lognormal families", {
  f <- gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson", fix=c(b4=FALSE))
  expect_error(plot(f, type="variance", draw=FALSE), "gaussian and lognormal")
  # with other types, it is left out
  expect_named(plot(f, type=c("validation1", "variance"), draw=FALSE), c("fitted_plot", "time_plot", "qq_plot"))
})

test_that("the shapes go to the covariate with the fewest levels, the colours to the others", {
  d <- data.frame(g=rep(letters[1:5], 8), t=rep(c("x", "y", "z"), length.out=40), s=rep(c("u", "v"), 20))
  a <- gcTMB:::aesvars(d, c("t", "g", "s"))
  expect_equal(a$shape, "s")
  expect_equal(a$colour, c("t", "g"))
  # a tie of the fewest: the first in alphabetical order
  d$b <- rep(c("p", "q"), each=20)
  a2 <- gcTMB:::aesvars(d, c("t", "s", "g", "b"))
  expect_equal(a2$shape, "b")
  expect_equal(a2$colour, c("t", "s", "g"))
  # more than 6 levels in the fewest: no shapes
  d$h <- rep(1:8, 5)
  d$k <- rep(1:10, 4)
  a3 <- gcTMB:::aesvars(d, c("h", "k"))
  expect_null(a3$shape)
  expect_equal(a3$colour, c("h", "k"))
  # the variance plot: soil and treatment have two levels each, soil first alphabetically: the shapes
  # of the points by soil, the colours by genotype and treatment
  f <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ Genotype + Treatment + Soil, data=FabaHeights26,
             variance=varIdent(form=~ 1 | Treatment))
  p <- plot(f, type="variance", draw=FALSE)$variance_plot
  expect_equal(p$labels$colour, "Genotype, Treatment")
  expect_equal(p$labels$shape, "Soil")
  b <- ggplot2::ggplot_build(p)
  expect_equal(length(unique(b$data[[1]]$colour)), 8L)
})

test_that("several types are drawn each on a page of its own", {
  f <- gcTMB(Height ~ DAS, fform=b1 ~ Treatment, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
  fn <- tempfile(fileext=".pdf")
  pdf(fn)
  pl <- plot(f, type=c("validation1", "validation2", "variance"))
  dev.off()
  expect_named(pl, c("fitted_plot", "time_plot", "qq_plot", "ranef_plot", "variance_plot"))
  pages <- grepRaw("/Type /Page ", readBin(fn, "raw", file.size(fn)), fixed=TRUE, all=TRUE)
  expect_length(pages, 3L)
})

test_that("outliers=TRUE labels the observations of the Bonferroni test, FALSE none", {
  # a quarter of FabaHeights26 (helper-sim.R), with 5 observations flagged by the test
  fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ Genotype, rform=b1 ~ 1 | Plant_ID, data=faba26q)
  res <- residuals(fit, type="normalized")
  n <- sum(!is.na(res))
  crit <- qt(1 - 0.05/(2*n), n - length(fit$opt$par))
  flagged <- gcTMB:::outliertest(fit)
  expect_setequal(flagged, which(abs(res) > crit))
  lab <- function(p) {
    l <- Filter(function(ly) inherits(ly$geom, "GeomText"), p$layers)
    if (length(l) == 0) character(0) else as.character(l[[1]]$data$label)
  }
  pT <- plot(fit, outliers=TRUE, draw=FALSE)
  expect_length(lab(pT$qq_plot), length(flagged))
  expect_length(lab(plot(fit, outliers=FALSE, draw=FALSE)$qq_plot), 0)
  expect_length(lab(plot(fit, outliers=2, draw=FALSE)$qq_plot), 2)
  expect_error(plot(fit, outliers=NA, draw=FALSE), "TRUE, FALSE or a non-negative integer")
  expect_error(plot(fit, outliers=-1, draw=FALSE), "TRUE, FALSE or a non-negative integer")
  # the QQ plot of the random effects: the largest of each term, TRUE as 1
  rp <- plot(fit, type="validation2", outliers=TRUE, draw=FALSE)$ranef_plot
  u <- gcTMB:::ranefdata(fit)
  expect_equal(lab(rp), u$level[which.max(abs(u$res))])
  expect_length(lab(plot(fit, type="validation2", outliers=3, draw=FALSE)$ranef_plot), 3)
  expect_length(lab(plot(fit, type="validation2", outliers=FALSE, draw=FALSE)$ranef_plot), 0)
  # without random effects: labelled by the row names of the data
  f0 <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ Genotype, data=faba26q)
  expect_equal(lab(plot(f0, outliers=1, draw=FALSE)$qq_plot), rownames(faba26q)[which.max(abs(residuals(f0, type="normalized")))])
})
