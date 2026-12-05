# Times at which the curves reach a level of their asymptote.

test_that("times are b2 + b3 Finv(p), with standard errors of the delta method", {
  for (m in models){
    f <- gcTMB(y ~ day, truncated=FALSE, data=simgauss(m), model=m)
    b <- bcoef(f)
    p <- c(10, 50, 90)
    tt <- timeto(f, level=p)
    expect_s3_class(tt, "timetoTMB")
    expect_equal(names(coef(tt)), paste(p, "%", sep=""))
    expect_equal(unname(coef(tt)), b[[2]] + b[[3]]*Finv[[m]](p/100), tolerance=1e-10, label=m)
    V <- vcov(f)[1:3, 1:3]
    se <- sapply(p, function(pp){
      g <- c(0, 1, Finv[[m]](pp/100))
      sqrt(drop(t(g) %*% V %*% g))
    })
    expect_equal(unname(sqrt(diag(vcov(tt)))), se, tolerance=1e-8, label=m)
    # the curve reaches the level at the time
    expect_equal(predict(f, newdata=data.frame(day=coef(tt))), b[[1]]*p/100, tolerance=1e-8)
  }
  # the logistic curve reaches half of its asymptote at b2
  f <- gcTMB(y ~ day, truncated=FALSE, data=simgauss("logistic"))
  expect_equal(unname(coef(timeto(f))), bcoef(f)[[2]])
  expect_equal(unname(vcov(timeto(f))[1, 1]), vcov(f)[2, 2])
})

test_that("times do not depend on the link of b3", {
  d <- simgauss("gompertz")
  f <- gcTMB(y ~ day, truncated=FALSE, data=d, model="gompertz")
  fi <- gcTMB(y ~ day, truncated=FALSE, data=d, model="gompertz", link=c(b3="inverse"))
  expect_equal(coef(timeto(fi, c(5, 95))), coef(timeto(f, c(5, 95))), tolerance=1e-6)
  expect_equal(vcov(timeto(fi, c(5, 95))), vcov(timeto(f, c(5, 95))), tolerance=1e-4)
  expect_equal(suppressMessages(confint(timeto(fi, 95), method="profile")), suppressMessages(confint(timeto(f, 95), method="profile")), tolerance=1e-4)
})

test_that("absolute times: times at which the curve reaches a response", {
  f <- gcTMB(y ~ day, truncated=FALSE, data=simgauss("logistic"))
  b <- bcoef(f)
  tt <- timeto(f, level=c(10, 40), type="absolute")
  expect_equal(names(coef(tt)), c("y=10", "y=40"))
  expect_equal(unname(coef(tt)), b[[2]] + b[[3]]*qlogis(c(10, 40)/b[[1]]), tolerance=1e-10)
  # the standard errors include the asymptote
  g <- function(bb) bb[2] + bb[3]*qlogis(40/bb[1])
  gr <- numDeriv::grad(g, unname(b))
  expect_equal(sqrt(vcov(tt)[2, 2]), sqrt(drop(t(gr) %*% vcov(f)[1:3, 1:3] %*% gr)), tolerance=1e-6)
  # responses beyond the asymptote are not reached
  expect_warning(tt <- timeto(f, level=c(20, 80), type="absolute"), "do not reach")
  expect_true(is.na(coef(tt)[2]))
  expect_error(timeto(f, level=100), "between 0 and 100")
})

test_that("timeto with newdata gives the times of the curve of each row", {
  d <- rbind(cbind(simgauss("logistic", seed=1), trt="a"),
             cbind(simgauss("logistic", seed=2, b=c(60, 12, 3)), trt="b"))
  d$trt <- factor(d$trt)
  f <- gcTMB(y ~ day, truncated=FALSE, fform=list(b1 ~ trt, b2 ~ trt, b3 ~ trt), data=d)
  tt <- timeto(f, c(50, 90), newdata=data.frame(trt=c("a", "b")))
  expect_equal(names(coef(tt)), c("50%:trt=a", "50%:trt=b", "90%:trt=a", "90%:trt=b"))
  b <- bcoef(f)
  expect_equal(unname(coef(tt)[1:2]), unname(c(b[3], b[3] + b[4])))
  # the same as curves
  L <- matrix(0, 5, 8)
  L[1, 1] <- L[2, 3] <- L[3, 5] <- 1
  L[1, 2] <- L[2, 4] <- L[3, 6] <- 1
  expect_equal(unname(coef(timeto(f, 90, curves=L))), unname(coef(tt)[4]))
  # without curves and newdata: the curve of each level of trt, as newdata
  expect_equal(coef(timeto(f, c(50, 90))), coef(tt))
  # a matrix of the wrong size
  expect_error(timeto(f, curves=diag(5)), "8 model coefficients")
  expect_error(timeto(f, newdata=data.frame(x=1)), "covariates of fform")
  expect_error(timeto(f, curves=L, newdata=data.frame(trt="a")), "either curves or newdata")
})

test_that("times of fitted groups and of the population", {
  d <- simre()
  f <- gcTMB(y ~ day, truncated=FALSE, rform=b1 + b2 ~ 1 | id, data=d)
  # population: the fixed effects
  tp <- timeto(f, 50, random=FALSE)
  expect_equal(unname(coef(tp)), bcoef(f)[[2]])
  expect_equal(unname(vcov(tp)[1, 1]), vcov(f)[2, 2])
  # a new group: the variance of the random effects of b2 is added
  tn <- timeto(f, 50, random=TRUE)
  vc <- gcTMB:::recov(f)[[1]]
  expect_equal(unname(vcov(tn)[1, 1]), vcov(f)[2, 2] + vc$cov[2, 2], tolerance=1e-8)
  # fitted groups: the curves with their predicted random effects
  tg <- timeto(f, 50, newdata=data.frame(id=c("1", "2")), random=TRUE)
  pp <- predict(f, newdata=data.frame(id=c("1", "2")), type="parameters")
  expect_equal(unname(coef(tg)), unname(pp[, "b2"]), tolerance=1e-8)
  expect_true(all(tg$conditional))
  # profile intervals are not available for fitted groups
  expect_message(ci <- confint(tg, method="profile"), "Wald intervals")
  expect_equal(dim(ci), c(2, 2))
  # the default: population curves, the precision of the fixed effects, with a warning for the ids
  expect_equal(vcov(timeto(f, 50)), vcov(tp))
  expect_warning(td <- timeto(f, 50, newdata=data.frame(id=c("1", "2"))), "population curves of the covariates")
  expect_equal(unname(coef(td)), rep(unname(coef(tp)), 2))
})

test_that("nested random effects: the plot curve with a new plant, or the curve of a fitted plant", {
  skip_on_cran()
  d <- FabaHeights26[FabaHeights26$Plot_ID <= 6, ]
  f <- suppressWarnings(gcTMB(Height ~ DAS, rform=b2 ~ 1 | Plot_ID/Plant_ID, data=d))
  vc <- VarCorr(f)
  tp <- timeto(f, 50)
  # only the plot: the curve of that plot, and the variance of the random effects of a new plant in it
  ndp <- data.frame(Plot_ID=1)
  t1 <- timeto(f, 50, newdata=ndp, random=TRUE)
  t1f <- suppressWarnings(timeto(f, 50, newdata=ndp))
  expect_false(isTRUE(all.equal(unname(coef(t1)), unname(coef(tp)))))
  expect_equal(unname(coef(t1f)), unname(coef(tp)))
  m1 <- maxrate(f, newdata=ndp, random=TRUE)
  expect_equal(unname(coef(m1)[1]), unname(coef(t1)), tolerance=1e-3)
  # the plot curve with the variance of a new plant in it: a larger standard error than the plot alone
  expect_true(all(m1$newvar))
  expect_gt(vcov(t1)[1, 1], t1$cmpvariance[1, 1])
  expect_gt(vcov(m1)[1, 1], m1$cmpvariance[1, 1])
  # the plot and the plant: the curve of the plant, without the variance of new groups
  pl <- as.character(d$Plant_ID[d$Plot_ID == 1][1])
  ndq <- data.frame(Plot_ID=1, Plant_ID=pl)
  t2 <- timeto(f, 50, newdata=ndq, random=TRUE)
  expect_true(all(t2$conditional))
  expect_false(any(t2$newvar))
  expect_true(all(t1$newvar))
  p2 <- predict(f, newdata=ndq, type="parameters")
  expect_equal(unname(coef(maxrate(f, newdata=ndq, random=TRUE))[1]), unname(p2[, "b2"]), tolerance=1e-3)
  # the default: the population curve, with a warning for the grouping variables
  expect_warning(t3 <- timeto(f, 50, newdata=ndq), "grouping variables Plot_ID, Plant_ID")
  expect_equal(unname(coef(t3)), unname(coef(tp)))
})

test_that("print returns the times invisibly", {
  f <- gcTMB(y ~ day, truncated=FALSE, data=simgauss("logistic"))
  tt <- timeto(f)
  out <- capture.output(res <- withVisible(print(tt)))
  expect_false(res$visible)
  expect_identical(res$value, tt)
  expect_true(any(grepl("^Times to reach the percentages of the asymptote", out)))
})
