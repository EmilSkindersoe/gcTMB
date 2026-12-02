test_that("print shows the call, model, coefficients and variance parameters", {
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 + b2 ~ 1 | id, data=simre())
  out <- capture.output(res <- print(f))
  expect_identical(res, f)
  expect_true(any(grepl("^Call:", out)))
  expect_true(any(grepl("^Model:  logistic", out)))
  expect_true(any(grepl("^Family: gaussian, identity link", out)))
  expect_true(any(grepl("^ id +b1", out)))
  expect_true(any(grepl("^Residual standard deviation", out)))
  expect_false(any(grepl("Std. Error", out)))
  # user-fixed coefficients are listed
  out <- capture.output(print(gcTMB(y ~ day, truncated=FALSE, data=simgauss("logistic"), start=c(b1=50), fix=c(b1=TRUE))))
  expect_true(any(grepl("^Fixed: b1:\\(Intercept\\) = 50", out)))
})

test_that("logLik, AIC, BIC and nobs agree with nls (faba bean heights)", {
  d <- FabaHeights25
  f <- gcTMB(Height ~ DAS, truncated=FALSE, data=d, model="gompertz")
  n <- fabanls("gompertz")
  expect_equal(as.numeric(logLik(f)), as.numeric(logLik(n)), tolerance=1e-8)
  expect_equal(attr(logLik(f), "df"), attr(logLik(n), "df"))
  expect_equal(AIC(f), AIC(n), tolerance=1e-8)
  expect_equal(BIC(f), BIC(n), tolerance=1e-8)
  expect_equal(nobs(f), nrow(d))
})

test_that("summary contains the coefficient table, sample sizes and variance components", {
  d <- simre()
  f <- gcTMB(y ~ day, truncated=FALSE, rform=list(b1 ~ 1 | id, b2 ~ 1 | id), data=d)
  s <- summary(f)
  expect_s3_class(s, "summary.gcTMB")
  # unadjusted Wald z tests (random effects: no small-sample inference)
  expect_equal(colnames(coef(s)), c("Estimate", "Std. Error", "z value", "Pr(>|z|)"))
  expect_equal(unname(coef(s)[, 3]), unname(coef(s)[, 1]/coef(s)[, 2]))
  expect_equal(unname(coef(s)[, 4]), unname(2*pnorm(-abs(coef(s)[, 3]))))
  # no covariates in fform: no pointer to partest
  expect_false(any(grepl("partest", capture.output(print(s)))))
  expect_equal(coef(s)[, 1], bcoef(f))
  expect_equal(unname(coef(s)[, 2]), unname(sqrt(diag(vcov(f)))[1:3]))
  expect_equal(s$nobs, nrow(d))
  expect_equal(s$ngroups, c(id=12))
  expect_equal(s$residpar, unname(exp(coef(f)["log_sigma"])))
  expect_length(s$varcor, 2)
  expect_true(s$pdHess)
  out <- capture.output(print(s))
  expect_true(any(grepl("^Log-likelihood", out)))
  expect_true(any(grepl("groups: id 12", out)))
  expect_true(any(grepl("^Optimiser", out)))
  s$pdHess <- FALSE
  expect_true(any(grepl("not positive definite", capture.output(print(s)))))
})

test_that("logLik counts the variance parameters of mixed models", {
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 + b2 ~ 1 | id, data=simre())
  # 3 coefficients, 2 standard deviations, 1 correlation, residual sd
  expect_equal(attr(logLik(f), "df"), 7)
  expect_equal(as.numeric(logLik(f)), -f$opt$objective)
})

test_that("coef names the variance parameters", {
  f <- gcTMB(y ~ day, truncated=FALSE, rform=list(b1 + b2 ~ 1 | id, b3 ~ 1 | id), data=simre(ng=20))
  cf <- coef(f)
  expect_equal(names(cf)[-(1:3)], c("log_sd:b1|id", "log_sd:b2|id", "corr_par:b2,b1|id", "log_sd:b3|id", "log_sigma"))
  expect_equal(rownames(vcov(f)), names(cf))
})

test_that("fitted values and residuals", {
  d <- simre()
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=d)
  expect_equal(fitted(f), predict(f))
  expect_equal(fitted(f, random=FALSE), predict(f, random=FALSE))
  expect_equal(residuals(f, type="response"), d$y - predict(f))
  sig <- exp(coef(f)[["log_sigma"]])
  expect_equal(residuals(f), (d$y - predict(f))/sig)
  expect_equal(residuals(f, type="quantile"), residuals(f))
})

test_that("normalized residuals fall back to pearson residuals with a warning for the count families", {
  fp <- gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson", fix=c(b4=FALSE))
  expect_warning(rn <- residuals(fp, type="normalized"), "only available for the gaussian and lognormal")
  expect_equal(rn, residuals(fp, type="pearson"))
  expect_no_warning(residuals(gcTMB(y ~ day, truncated=FALSE, data=simgauss("logistic")), type="normalized"))
})

test_that("predict uses the factor levels of the fit for new data", {
  d <- simgauss("logistic")
  d$trt <- factor(rep(c("a", "b"), length.out=nrow(d)))
  d$y <- d$y + 5*(d$trt == "b")*(d$day > 10)
  f <- gcTMB(y ~ day, truncated=FALSE, fform=b1 ~ trt, data=d)
  p <- predict(f)
  i <- match(c("a", "b"), d$trt)
  nd <- data.frame(day=d$day[i], trt=factor(c("a", "b"), levels=c("b", "a")))
  expect_equal(predict(f, newdata=nd), p[i])
  expect_equal(predict(f, newdata=data.frame(day=d$day[i], trt=c("a", "b"))), p[i])
})

test_that("observations with missing values are left out", {
  d <- simgauss("logistic")
  d$w <- rep(1:2, length.out=nrow(d))
  f <- gcTMB(y ~ day, truncated=FALSE, data=d, weights=d$w)
  dn <- rbind(d, data.frame(day=c(NA, 1, 2), y=c(5, NA, 5), w=c(1, 1, NA)))
  fn <- gcTMB(y ~ day, truncated=FALSE, data=dn, weights=dn$w)
  expect_equal(coef(fn), coef(f), tolerance=1e-6)
  expect_equal(nobs(fn), nrow(d))
  expect_error(gcTMB(y ~ day, truncated=FALSE, data=d, weights=1:3), "weights")
})

test_that("small-sample inference of gaussian models without random effects", {
  d <- simgauss("logistic")
  n <- nrow(d)
  f <- gcTMB(y ~ day, truncated=FALSE, data=d)
  fml <- gcTMB(y ~ day, truncated=FALSE, data=d, control=list(smallsample=FALSE))
  expect_equal(df.residual(f), n - 3)
  expect_equal(df.residual(fml), Inf)
  expect_equal(logLik(f), logLik(fml))
  expect_equal(coef(f), coef(fml))
  expect_equal(vcov(f)[1:3, 1:3], vcov(fml)[1:3, 1:3]*n/(n - 3))
  expect_equal(residpar(f)^2, sum(residuals(f, type="response")^2)/(n - 3))
  expect_output(print(summary(f)), paste("on", n - 3, "degrees of freedom"))
  expect_equal(timeto(f)$variance, timeto(fml)$variance*n/(n - 3))
  expect_equal(df.residual(gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 | id, data=simre())), Inf)
})

test_that("methods for the count and proportion families", {
  set.seed(3)
  d <- data.frame(day=rep(days, each=4), n=25)
  mu <- gcmean("logistic", d$day, truepars)
  d$cnt <- rnbinom(nrow(d), size=8, mu=mu)
  p <- gcmean("gompertz", d$day, c(0.8, 10, 2.5))
  d$k <- rbinom(nrow(d), d$n, rbeta(nrow(d), p*15, (1 - p)*15))
  f2 <- gcTMB(cnt ~ day, truncated=FALSE, data=d, family="nbinom2")
  f1 <- gcTMB(cnt ~ day, truncated=FALSE, data=d, family="nbinom1")
  fp <- gcTMB(cnt ~ day, truncated=FALSE, data=d, family="poisson")
  expect_equal(names(coef(f2))[4], "log_theta")
  expect_equal(names(coef(f1))[4], "log_phi")
  expect_lt(AIC(f2), AIC(fp))
  mu2 <- fitted(f2)
  th <- exp(coef(f2)[["log_theta"]])
  expect_equal(residuals(f2), (d$cnt - mu2)/sqrt(mu2*(1 + mu2/th)))
  expect_true(all(abs(bcoef(f2) - truepars) < 3*sqrt(diag(vcov(f2)))[1:3]))

  fbb <- gcTMB(cbind(k, n - k) ~ day, truncated=FALSE, data=d, family="betabinomial", model="gompertz")
  fb <- gcTMB(cbind(k, n - k) ~ day, truncated=FALSE, data=d, family="binomial", model="gompertz")
  expect_equal(names(coef(fbb))[4], "log_phi")
  expect_lt(AIC(fbb), AIC(fb))
  expect_true(all(abs(bcoef(fbb) - c(0.8, 10, 2.5)) < 3*sqrt(diag(vcov(fbb)))[1:3]))
  out <- capture.output(print(summary(fbb)))
  expect_true(any(grepl("number of trials", out)))
  pp <- predict(fbb, data.frame(day=c(5, 10), k=0, n=25), interval="prediction", seed=1)
  expect_true(all(pp$lwr*25 == round(pp$lwr*25)))
  expect_error(predict(fbb, data.frame(day=1), interval="prediction"), "number of trials")
  expect_equal(dim(simulate(f2, 2, seed=1)), c(nrow(d), 2))
})

test_that("lognormal responses: a nonlinear regression of log(y)", {
  set.seed(5)
  d <- data.frame(day=rep(days, each=3))
  d$y <- gcmean("gompertz", d$day, truepars) * exp(rnorm(nrow(d), 0, 0.1))
  d <- d[d$y > 0, ]
  f <- gcTMB(y ~ day, truncated=FALSE, data=d, model="gompertz", family="lognormal")
  n <- nls(log(y) ~ log(b1) - exp(-(day - b2)/b3), data=d, start=list(b1=50, b2=10, b3=2.5))
  expect_equal(unname(bcoef(f)), unname(coef(n)), tolerance=1e-5)
  expect_equal(residpar(f), summary(n)$sigma, tolerance=1e-5)
  expect_error(gcTMB(I(y - 100) ~ day, data=d, family="lognormal"), "positive response")
  expect_error(gcTMB(y ~ day, truncated=FALSE, data=d, family="beta"), "strictly between 0 and 1")
})

test_that("a non-finite objective at the estimates gives a warning", {
  # positive counts at times where the fixed curve is zero
  d <- data.frame(day=c(-200, days), y=c(3, rpois(length(days), gcmean("logistic", days, truepars))))
  expect_warning(gcTMB(y ~ day, truncated=FALSE, data=d, family="poisson", start=c(b2=10, b3=0.1), fix=c(b2=TRUE, b3=TRUE)),
                 "not finite")
})

test_that("non-finite simulations of a count model suggest the log link of b1", {
  f <- gcTMB(Pods ~ DAS, rform=b1 ~ 1 | Tube_ID, data=FabaCounts23, family="poisson")
  expect_warning(s <- simulate(f, nsim=1000, seed=1), 'link=c(b1="log")', fixed=TRUE)
  fl <- gcTMB(Pods ~ DAS, rform=b1 ~ 1 | Tube_ID, data=FabaCounts23, family="poisson", link=c(b1="log"))
  expect_no_warning(simulate(fl, nsim=1000, seed=1))
})

test_that("with restart, the warnings of the optimiser name the round of fitting", {
  fitw <- function(restart){
    w <- character()
    withCallingHandlers(gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson", start=c(b1=-5), control=list(restart=restart)),
                        warning=function(x){ w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
    w
  }
  w <- fitw(TRUE)
  expect_true("first round of fitting: NA/NaN function evaluation" %in% w)
  expect_true(any(startsWith(w, "the negative log-likelihood is not finite")))
  w0 <- fitw(FALSE)
  expect_true("NA/NaN function evaluation" %in% w0)
  expect_false(any(grepl("round of fitting", w0)))
  # a warning of the first round that the restart did not give again is named at the end
  wr <- character()
  withCallingHandlers(gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson", fix=c(b4=FALSE), start=c(b1=5.956, b2=25.304, b3=8.65),
                            control=list(restart=TRUE, sdreport=FALSE)),
                      warning=function(x){ wr <<- c(wr, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_true("first round of fitting: NA/NaN function evaluation" %in% wr)
  expect_identical(wr[length(wr)], "second round of fitting: the restart did not give the warning of the first round: \"NA/NaN function evaluation\"")
  # no restart (a likelihood that is not finite): no such warning
  expect_false(any(grepl("did not give", w)))
})

test_that("methods warn about arguments they do not use", {
  f <- gcTMB(Height ~ DAS, data=FabaHeights25)
  # an argument of gcTMB() after a misplaced parenthesis
  expect_warning(plot(f, rform=b1 ~ 1 | Plot_ID, draw=FALSE), "rform is an argument of gcTMB(): check the parentheses", fixed=TRUE)
  expect_warning(predict(f, foo=1), "argument foo is not used by predict()", fixed=TRUE)
  expect_warning(coef(f, 2, bar=3), "arguments 2, bar are not used by coef()", fixed=TRUE)
  expect_warning(simulate(f, seed=1, bar=2), "not used by simulate()", fixed=TRUE)
  expect_no_warning(c(nobs(f, use.fallback=TRUE), AIC(f), BIC(f)))
  expect_no_warning(vcov(f))
})

test_that("a Hessian that is not positive definite names the parameters the data cannot separate", {
  d <- FabaHeights25
  d$A <- as.numeric(as.numeric(as.character(d$Treatment)) > 0.7)
  d$B <- d$A
  # two identical covariates: only the sum of their coefficients is estimable
  f <- suppressWarnings(gcTMB(Height ~ DAS, fform=b1 ~ A + B, data=d))
  # the singular Hessian may pass as positive definite through rounding, depending on the platform;
  # it is caught either way: not positive definite, or nearly singular
  s <- summary(f)
  expect_true(!isTRUE(f$sdrl$pdHess) || isTRUE(s$nearsingular))
  expect_length(s$flatdirs, 1)
  ld <- s$flatdirs[[1]]$loadings
  expect_setequal(names(ld), c("b1:A", "b1:B"))
  expect_equal(abs(unname(ld)), rep(sqrt(1/2), 2), tolerance=1e-3)
  expect_equal(sign(prod(ld)), -1)
  out <- capture.output(print(s))
  expect_true(any(grepl("The likelihood is flat, or not at a maximum, in this direction", out)))
  expect_true(any(grepl("b1:B (+0.71), b1:A (-0.71)", out, fixed=TRUE)) || any(grepl("b1:A (+0.71), b1:B (-0.71)", out, fixed=TRUE)))
  expect_true(any(grepl("flat direction: b1:", attr(converged(f), "reasons"), fixed=TRUE)))
  # with random effects: a singular Hessian has no covariance, so the Hessian by finite differences
  fr <- suppressWarnings(gcTMB(Height ~ DAS, fform=b1 ~ A + B, rform=b1 ~ 1 | Plant_ID, data=d))
  sr <- summary(fr)
  expect_setequal(names(sr$flatdirs[[1]]$loadings), c("b1:A", "b1:B"))
  expect_equal(fr$opt$objective, as.numeric(fr$obj$fn(fr$opt$par)))
  # a Hessian that passed as positive definite but is nearly singular: the same directions, with
  # their own warning
  fp <- f
  fp$sdrl$pdHess <- TRUE
  fp$sdrl$cov.fixed <- solve(fixedhessian(f) + diag(1e-12, length(f$opt$par)))
  sp <- summary(fp)
  expect_true(sp$nearsingular)
  expect_setequal(names(sp$flatdirs[[1]]$loadings), c("b1:A", "b1:B"))
  expect_true(any(grepl("Warning: the Hessian is nearly singular", capture.output(print(sp)), fixed=TRUE)))
  expect_true(any(startsWith(attr(converged(fp), "reasons"), "the Hessian is nearly singular; flat direction: b1:")))
  # a positive definite Hessian: no directions, and the Hessian is the inverse covariance
  g <- gcTMB(Height ~ DAS, data=d)
  expect_null(summary(g)$flatdirs)
  expect_false(summary(g)$nearsingular)
  expect_equal(fixedhessian(g), solve(g$sdrl$cov.fixed), tolerance=1e-6, ignore_attr=TRUE)
})
