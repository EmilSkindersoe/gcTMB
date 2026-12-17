# corARMA: the ARMA(p, q) correlation of the residuals, the grid of orders, and ACF()

# 30 groups of 10 integer times with a gap, logistic curves with a random asymptote, ARMA(1, 1) residuals
set.seed(11)
ng <- 30
da <- expand.grid(t=c(1:6, 8:11), id=factor(seq_len(ng)))
b1 <- 100 + rnorm(ng, 0, 8)
mu <- b1[da$id]/(1 + exp(-(da$t - 6)/1.5))
e <- unlist(lapply(seq_len(ng), function(i) as.numeric(stats::arima.sim(list(ar=0.6, ma=0.3), 11))[c(1:6, 8:11)]))
da$y <- mu + 1.5*e

test_that("the constructor matches nlme's corARMA, on the unconstrained scale of partial autocorrelations", {
  for (v in list(list(c(0.5, 0.2), 2, 0), list(-0.3, 0, 1), list(c(0.4, -0.3), 0, 2), list(c(0.6, 0.3), 1, 1),
                 list(c(0.5, 0.2, 0.3, -0.2), 2, 2))){
    a <- corARMA(v[[1]], form=~ t | id, p=v[[2]], q=v[[3]])
    expect_s3_class(a, c("corARMA", "corStruct"))
    expect_identical(c(attr(a, "p"), attr(a, "q")), as.integer(c(v[[2]], v[[3]])))
    # back to the coefficients
    expect_equal(unname(armanatural(as.numeric(a), v[[2]])), v[[1]], tolerance=1e-12)
    skip_if_not_installed("nlme")
    expect_equal(as.numeric(a), as.numeric(nlme::corARMA(v[[1]], form=~ t | id, p=v[[2]], q=v[[3]])), tolerance=1e-10)
  }
  expect_equal(as.numeric(corARMA(form=~ 1 | id, p=1, q=1)), c(0, 0))
  expect_error(corARMA(p=0, q=0), "correlation = NULL")
  expect_error(corARMA(1.2, p=1), "stationary")
  expect_error(corARMA(c(0.1, 0.2), p=1), "p \\+ q = 1")
  expect_error(corARMA(p=-1), "non-negative integers")
  # a grid: several orders, no values
  g <- corARMA(form=~ t | id, p=0:2, q=c(1, 0, 1))
  expect_true(armagrid(g))
  expect_identical(attr(g, "q"), 0:1)
  expect_error(corARMA(0.5, p=0:1), "several orders")
})

test_that("the likelihood is the multivariate normal density with the ARMA autocorrelations of the lags", {
  fit <- gcTMB(y ~ t, data=da, truncated=FALSE, correlation=corARMA(c(0.5, 0.2), form=~ t | id, p=1, q=1))
  expect_equal(fit$opt$convergence, 0)
  cp <- corpars(fit)
  expect_named(cp, c("Phi1", "Theta1"))
  mu <- predict(fit)
  s <- sigma(fit)
  ll <- sum(sapply(split(seq_len(nrow(da)), da$id), function(i){
    D <- abs(outer(da$t[i], da$t[i], "-"))
    R <- matrix(stats::ARMAacf(ar=cp[["Phi1"]], ma=cp[["Theta1"]], lag.max=max(D))[D + 1], length(i))
    ee <- da$y[i] - mu[i]
    -0.5*(length(ee)*log(2*pi) + determinant(s^2*R)$modulus + sum(ee*solve(s^2*R, ee)))
  }))
  expect_equal(as.numeric(logLik(fit)), ll, tolerance=1e-8)
  # the coefficients near those simulated
  fr <- gcTMB(y ~ t, rform=b1 ~ 1 | id, data=da, correlation=corARMA(form=~ t | id, p=1, q=1))
  expect_equal(unname(corpars(fr)), c(0.6, 0.3), tolerance=0.35)
  # ARMA(1, 0) is AR(1)
  f1 <- gcTMB(y ~ t, rform=b1 ~ 1 | id, data=da, correlation=corARMA(form=~ t | id, p=1))
  f2 <- gcTMB(y ~ t, rform=b1 ~ 1 | id, data=da, correlation=corAR1(form=~ t | id))
  expect_equal(as.numeric(logLik(f1)), as.numeric(logLik(f2)), tolerance=1e-6)
  expect_equal(corpars(f1)[["Phi1"]], corpars(f2)[["rho"]], tolerance=1e-4)
  # integer times, unique within groups
  db <- da
  db$t <- db$t + 0.5*(db$id == "1")*(db$t == 1)
  expect_error(gcTMB(y ~ t, data=db, correlation=corARMA(form=~ t | id, p=1)), "integer valued")
})

test_that("the fit without random effects agrees with nlme::gnls", {
  skip_if_not_installed("nlme")
  d1 <- da[da$id %in% 1:10, ]
  fit <- gcTMB(y ~ t, data=d1, truncated=FALSE, correlation=corARMA(form=~ t | id, p=1, q=1))
  cf <- coef(fit)
  cp <- corpars(fit)
  g <- suppressWarnings(nlme::gnls(y ~ b1/(1 + exp(-(t - b2)/b3)), data=d1, start=c(b1=cf[[1]], b2=cf[[2]], b3=cf[[3]]),
                                   correlation=nlme::corARMA(unname(cp), form=~ t | id, p=1, q=1),
                                   control=nlme::gnlsControl(returnObject=TRUE)))
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(g)), tolerance=1e-6)
  expect_equal(unname(cp), unname(coef(g$modelStruct$corStruct, unconstrained=FALSE)), tolerance=1e-4)
})

test_that("the methods work with ARMA: coef, print, update, refit, simulate and the residuals", {
  fit <- gcTMB(y ~ t, rform=b1 ~ 1 | id, data=da, correlation=corARMA(form=~ t | id, p=1, q=1))
  expect_true(all(c("cor_par:Phi1", "cor_par:Theta1") %in% names(coef(fit))))
  expect_output(print(fit), "ARMA\\(1, 1\\) in t within id")
  u <- update(fit, corpar=c(Phi1=0.4, Theta1=0.1))
  expect_equal(unname(corpars(u)), c(0.4, 0.1), tolerance=1e-10)
  expect_error(update(fit, corpar=0.4), "coefficients Phi1, Theta1")
  r <- refit(fit)
  expect_equal(as.numeric(logLik(r)), as.numeric(logLik(fit)), tolerance=1e-6)
  s <- simulate(fit, nsim=2, seed=1)
  expect_identical(dim(as.matrix(s)), c(nrow(da), 2L))
  # the normalized residuals: L^-1 of the Pearson residuals within each group
  rn <- residuals(fit, type="normalized")
  rp <- residuals(fit, type="pearson")
  cp <- corpars(fit)
  i <- which(da$id == "3")
  D <- abs(outer(da$t[i], da$t[i], "-"))
  R <- matrix(stats::ARMAacf(ar=cp[["Phi1"]], ma=cp[["Theta1"]], lag.max=max(D))[D + 1], length(i))
  expect_equal(unname(rn[i]), as.vector(forwardsolve(t(chol(R)), rp[i])), tolerance=1e-8)
  # the semivariogram of the structure at the lags
  expect_equal(corvariogram(fit, 0:3), c(0, 1 - stats::ARMAacf(ar=cp[["Phi1"]], ma=cp[["Theta1"]], lag.max=3)[-1]), ignore_attr=TRUE)
})

test_that("a grid of orders fits each combination once, without the orders the data cannot identify", {
  op <- options(gcTMB.parallel=FALSE)
  on.exit(options(op), add=TRUE)
  g <- corARMA(form=~ t | id, p=c(0, 1, 1), q=0:1)
  expect_identical(vapply(armaorders(g), function(o) paste(o$p, o$q), ""), c("0 0", "1 0", "0 1", "1 1"))
  expect_identical(vapply(armaorders(corARMA(p=0:3, q=0:3), maxlag=2), function(o) o$p + o$q, 0L) <= 2, rep(TRUE, 6))
  expect_identical(armamaxlag(g, da, b1 ~ 1 | id), 10L)
  fits <- suppressWarnings(gcTMB(y ~ t, rform=b1 ~ 1 | id, data=da, correlation=g))
  expect_s3_class(fits, "gcTMBmodels")
  expect_named(fits, c("uncorrelated", "ARMA(1, 0)", "ARMA(0, 1)", "ARMA(1, 1)"))
  expect_null(fits[["uncorrelated"]]$correlation)
  expect_identical(attr(fits[["ARMA(0, 1)"]]$correlation, "q"), 1L)
  # each fit is a fit of gcTMB with its own call
  expect_equal(as.numeric(logLik(refit(fits[["ARMA(1, 1)"]]))), as.numeric(logLik(fits[["ARMA(1, 1)"]])), tolerance=1e-6)
  expect_output(print(fits), "ARMA\\(1, 1\\)")
  # with more parameters than lags: no order left
  d2 <- da[da$t <= 2, ]
  expect_error(gcTMB(y ~ t, data=d2, correlation=corARMA(form=~ t | id, p=2:3, q=1)), "no order of corARMA")
})

test_that("a fit whose autoregressive and moving average roots nearly cancel is redundant", {
  fit <- gcTMB(y ~ t, rform=b1 ~ 1 | id, data=da, correlation=corARMA(form=~ t | id, p=1, q=1))
  expect_null(armaredundant(fit))
  # phi = -theta: the common factor cancels, white noise
  red <- update(fit, corpar=c(Phi1=0.5, Theta1=-0.48))
  expect_match(armaredundant(red), "redundant: .* ARMA\\(0, 0\\)")
  expect_null(armaredundant(gcTMB(y ~ t, rform=b1 ~ 1 | id, data=da, correlation=corARMA(form=~ t | id, p=1))))
})

test_that("SAMBA takes a grid of ARMA orders as candidate correlations", {
  cc <- residcands(quote(list(corARMA(form=~ t | id, p=0:1, q=0:1))), list(corARMA(form=~ t | id, p=0:1, q=0:1)), "correlations", "corStruct")
  expect_identical(vapply(cc, `[[`, "", "label"), c("uncorrelated", "ARMA(1, 0)", "ARMA(0, 1)", "ARMA(1, 1)"))
  expect_null(cc[[1]]$obj)
  # the draws of SAMBA: the ARMA likelihood of the residuals given the means
  M <- matrix(mu)
  f <- resfitdraws(da$y, M, da, list(label="constant", obj=NULL), cc[[4]], "t", as.character(da$id))
  expect_identical(f$npar, 3)
  expect_equal(unname(armanatural(f$cor, 1)), c(0.6, 0.3), tolerance=0.35)
})

test_that("ACF gives the autocorrelations and partial autocorrelations of the residuals within groups", {
  fit <- gcTMB(y ~ t, rform=b1 ~ 1 | id, data=da)
  a <- ACF(fit, form=~ t | id, resType="response")
  expect_s3_class(a, "gcTMBACF")
  expect_identical(a$lag, 0:as.integer(max(a$lag)))
  # by hand: the mean products at lag 2, over the mean square
  r <- residuals(fit, type="response")
  pr <- unlist(lapply(split(seq_len(nrow(da)), da$id), function(i){
    D <- outer(da$t[i], da$t[i], "-")
    k <- which(D == 2, arr.ind=TRUE)
    r[i[k[, 1]]]*r[i[k[, 2]]]
  }))
  expect_equal(a$ACF[a$lag == 2], mean(pr)/mean(r^2), tolerance=1e-10)
  expect_identical(a$n[a$lag == 2], length(pr))
  # the PACF from the ACF by the Durbin-Levinson recursion
  ac <- stats::ARMAacf(ar=c(0.5, -0.3), lag.max=5)[-1]
  expect_equal(acfpacf(ac), as.numeric(stats::ARMAacf(ar=c(0.5, -0.3), lag.max=5, pacf=TRUE)), tolerance=1e-10)
  # the default lags of a fit with ARMA: its form; the autocorrelations of the structure beside them
  fa <- gcTMB(y ~ t, rform=b1 ~ 1 | id, data=da, correlation=corARMA(form=~ t | id, p=1, q=1))
  aa <- ACF(fa)
  expect_identical(attr(aa, "form"), ~ t | id)
  cp <- corpars(fa)
  expect_equal(aa$fitted, as.numeric(stats::ARMAacf(ar=cp[["Phi1"]], ma=cp[["Theta1"]], lag.max=max(aa$lag))), tolerance=1e-10)
  expect_true(all(is.na(ACF(fa, resType="normalized")$fitted)))
  # positions: the lag in the order of the time within the groups
  ap <- ACF(fit, form=~ 1 | id)
  expect_identical(ap$n[2], as.integer(ng*9))
  expect_output(print(aa), "Correlation structure of the fit: ARMA\\(1, 1\\)")
  expect_s3_class(plot(aa), "ggplot")
  expect_error(ACF(fit, form=~ I(t/2) | id), "integer lags")
})
