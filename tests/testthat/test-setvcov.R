test_that("the sandwich covariance of a gaussian fit: scores, meat and small-sample adjustment", {
  d <- FabaHeights25
  f <- gcTMB(Height ~ DAS, truncated=FALSE, data=d)
  b <- unname(bcoef(f))
  sig <- exp(coef(f)[["log_sigma"]])
  mu <- function(b) b[1]/(1 + exp(-(d$DAS - b[2])/b[3]))
  J <- numDeriv::jacobian(mu, b)
  r <- d$Height - mu(b)
  # scores of the observations: the gradients of their log-likelihood contributions
  f0 <- setvcov(f, adjust="HC0")
  S <- f0$vcovinfo$scores
  expect_equal(unname(S), cbind(J*r/sig^2, r^2/sig^2 - 1), tolerance=1e-6)
  V <- f$sdrl$cov.fixed
  expect_equal(unname(vcov(f0)), unname(V %*% crossprod(S) %*% V))
  # clusters: the scores summed within the plants, and the HC1 adjustment
  fc <- setvcov(f, cluster=~ Plant_ID)
  Sc <- rowsum(S, d$Plant_ID)
  G <- nrow(Sc)
  n <- nrow(d)
  expect_equal(fc$vcovinfo$nclusters, G)
  expect_equal(unname(vcov(fc)), unname(V %*% crossprod(Sc) %*% V * G/(G - 1) * (n - 1)/(n - 4)), tolerance=1e-8)
  expect_equal(unname(vcov(setvcov(f, cluster=d$Plant_ID))), unname(vcov(fc)))
  # the likelihood is unchanged, z tests instead of t tests
  expect_equal(logLik(fc), logLik(f))
  expect_equal(coef(fc), coef(f))
  s <- summary(fc)
  expect_equal(colnames(coef(s))[3], "z value")
  expect_equal(unname(coef(s)[, 2]), unname(sqrt(diag(vcov(fc)))[1:3]))
  expect_true(any(grepl("sandwich (HC1), clusters: Plant_ID (25)", capture.output(print(s)), fixed=TRUE)))
  expect_true(any(grepl("sandwich", capture.output(print(fc)))))
  ci <- confint(fc)
  expect_equal(unname(ci[1, 2]), unname(bcoef(f)[1] + qnorm(0.975)*sqrt(vcov(fc)[1, 1])))
  # back to the model-based covariance
  fm <- setvcov(fc, "model")
  expect_equal(vcov(fm), vcov(f))
  expect_equal(summary(fm)$coefficients, summary(f)$coefficients)
  expect_null(fm$vcovinfo)
})

test_that("the sandwich covariance with random effects and correlation structures", {
  d <- FabaHeights25
  fr <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=d)
  expect_no_warning(frs <- setvcov(fr))
  # the default clusters are the plants, and the scores of the clusters sum to the gradient, zero
  expect_equal(frs$vcovinfo$cluster, "Plant_ID")
  expect_equal(frs$vcovinfo$nclusters, 25)
  expect_lt(max(abs(colSums(frs$vcovinfo$scores))), 1e-3)
  # the standard errors of predictions and derived quantities use the sandwich covariance
  nd <- data.frame(DAS=30)
  expect_false(isTRUE(all.equal(predict(frs, nd, random=FALSE, se.fit=TRUE)$se.fit, predict(fr, nd, random=FALSE, se.fit=TRUE)$se.fit)))
  expect_equal(sqrt(vcov(maxrate(frs))[1, 1]), sqrt(vcov(frs)[2, 2]), tolerance=1e-6)
  # observations within a plant are not independent: clusters must contain whole plants
  expect_error(setvcov(fr, cluster=seq_len(nrow(d))), "must be nested in the clusters")
  # fewer clusters than parameters
  expect_error(setvcov(fr, cluster=rep(1:2, length.out=nrow(d)) * 0 + (d$Plant_ID > 15)), "more clusters")
  # update() returns the fit with the model-based covariance
  expect_null(update(frs, fixef=c(b1=110))$vcovinfo)

  fc <- gcTMB(Height ~ DAS, data=d, correlation=corCAR1(form=~ DAS | Plant_ID))
  fcs <- setvcov(fc)
  expect_equal(fcs$vcovinfo$cluster, "Plant_ID")
  expect_error(setvcov(fc, cluster=seq_len(nrow(d))), "series of Plant_ID must be nested")
})

test_that("the likelihoods of the clusters add up with random effects and correlation structures", {
  d <- FabaHeights25
  d$Plot <- factor((d$Plant_ID - 6) %/% 2)
  # temporal and spatial correlation within the plants, random effects of the plants within plots;
  # the scores of the clusters sum to the gradient, and no warning about the sum of the likelihoods
  for (cs in list(corCAR1(form=~ DAS | Plant_ID), corExp(form=~ DAS | Plant_ID))){
    f <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=d, correlation=cs)
    expect_no_warning(fs <- setvcov(f))
    expect_equal(fs$vcovinfo$nclusters, 25)
    expect_lt(max(abs(colSums(fs$vcovinfo$scores))), 1e-2)
    expect_no_warning(fp <- setvcov(f, cluster=~ Plot))
    expect_equal(fp$vcovinfo$nclusters, nlevels(d$Plot))
  }
  # two nested terms: the default clusters are the plots, and the clusters must contain whole plots
  f2 <- gcTMB(Height ~ DAS, rform=list(b1 ~ 1 | Plot, b1 + b2 ~ 1 | Plant_ID), data=d)
  expect_no_warning(f2s <- setvcov(f2))
  expect_equal(f2s$vcovinfo$cluster, "Plot")
  expect_lt(max(abs(colSums(f2s$vcovinfo$scores))), 1e-2)
  expect_error(setvcov(f2, cluster=~ Plant_ID), "groups of Plot must be nested")
})

test_that("the sandwich covariance of a count model", {
  fn <- gcTMB(Pods ~ DAS, rform=b1 ~ 1 | Tube_ID, data=FabaCounts23, family="nbinom2", link=c(b1="log"))
  expect_no_warning(fns <- setvcov(fn, adjust="HC0"))
  expect_equal(fns$vcovinfo$nclusters, length(unique(FabaCounts23$Tube_ID)))
  V <- fn$sdrl$cov.fixed
  S <- fns$vcovinfo$scores
  expect_equal(unname(vcov(fns)), unname(V %*% crossprod(S) %*% V), tolerance=1e-8)
})
