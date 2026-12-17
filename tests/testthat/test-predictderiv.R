test_that("predict with deriv gives the derivatives of the curves in time", {
  d <- FabaHeights25
  nd <- data.frame(DAS=c(5, 20, 35, 50, 65), Treatment=d$Treatment[1])
  h <- 1e-3
  up <- nd
  dn <- nd
  up$DAS <- up$DAS + h
  dn$DAS <- dn$DAS - h
  for (m in c("logistic", "gompertz", "gamma", "beta", "linear")){
    for (tr in c(TRUE, FALSE)){
      f <- suppressWarnings(gcTMB(Height ~ DAS, fform=b1 ~ Treatment, data=d, model=m, truncated=tr))
      p0 <- predict(f, nd)
      pu <- predict(f, up)
      pdn <- predict(f, dn)
      # against central differences of the curve
      expect_equal(predict(f, nd, deriv=1), (pu - pdn)/(2*h), tolerance=1e-6, info=paste(m, tr))
      expect_equal(predict(f, nd, deriv=2), (pu - 2*p0 + pdn)/h^2, tolerance=1e-3, info=paste(m, tr))
    }
  }
  # b1 as the maximum growth rate, and a fixed asymmetry b5
  fr <- gcTMB(Height ~ DAS, fform=b1 ~ Treatment, data=d, b1type="rate")
  expect_equal(predict(fr, nd, deriv=1), (predict(fr, up) - predict(fr, dn))/(2*h), tolerance=1e-6)
  fg <- gcTMB(Height ~ DAS, fform=b1 ~ Treatment, data=d, model="gompertz", start=c(b5=1.5), fix=c(b5=TRUE))
  expect_equal(predict(fg, nd, deriv=1), (predict(fg, up) - predict(fg, dn))/(2*h), tolerance=1e-6)
})

test_that("predict with deriv gives standard errors and intervals of the growth rate", {
  d <- FabaHeights25
  f <- gcTMB(Height ~ DAS, fform=b1 ~ Treatment, rform=b1 ~ 1 | Plant_ID, data=d)
  nd <- data.frame(DAS=c(30, 50), Treatment=d$Treatment[1], Plant_ID=d$Plant_ID[1])
  for (r in c(TRUE, FALSE)){
    ci <- predict(f, nd, random=r, deriv=1, interval="confidence")
    expect_named(ci, c("fit", "se.fit", "lwr", "upr"))
    expect_equal(ci$fit, predict(f, nd, random=r, deriv=1))
    expect_true(all(ci$se.fit > 0))
    # Wald intervals on the scale of the rate
    z <- gcTMB:::zquant(f, 0.95)
    expect_equal(ci$lwr, ci$fit - z*ci$se.fit)
    expect_equal(ci$upr, ci$fit + z*ci$se.fit)
  }
  # at the time of the maximum, the rate and standard error of maxrate
  mr <- maxrate(f, newdata=nd[1, ], random=FALSE)
  nm <- nd[1, ]
  nm$DAS <- coef(mr)[[1]]
  rm <- predict(f, nm, random=FALSE, deriv=1, se.fit=TRUE)
  expect_equal(rm$fit, coef(mr)[[2]], tolerance=1e-6, ignore_attr=TRUE)
  expect_equal(rm$se.fit, sqrt(diag(vcov(mr)))[[2]], tolerance=1e-4, ignore_attr=TRUE)
  # errors: no prediction intervals, no parameters, deriv 0 to 2
  expect_error(predict(f, nd, deriv=1, interval="prediction"), "no growth rate")
  expect_error(predict(f, nd, deriv=1, type="parameters"), "do not depend on the time")
  expect_error(predict(f, nd, deriv=3), "deriv must be 0")
  # fix takes logical values, with the values in start
  expect_error(gcTMB(Height ~ DAS, data=d, fix=list(b5=1.5)), "fix must be a logical vector")
})

test_that("the delta method of the predictions equals sdreport of TMB, for curves and rates, with fitted groups", {
  # the loamy plots of a quarter of FabaHeights26 (helper-sim.R): 8 plots, 40 plants
  d <- faba26q[faba26q$Soil == "Loamy", ]
  fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ Genotype + Treatment, rform=b1 ~ 1 | Plant_ID, data=d)
  # the standard errors of sdreport, from mu ADREPORTed by the template
  sdrse <- function(pd, deriv){
    obj <- gcTMB:::predobj(fit, pd, deriv)
    H <- if (isTRUE(fit$sdrl$pdHess)) solve(gcTMB:::fixedcov(fit))
    s <- summary(TMB::sdreport(obj, par.fixed=fit$opt$par, hessian.fixed=H, getReportCovariance=FALSE), "report")
    s[rownames(s) == "mu", , drop=FALSE]
  }
  nd <- expand.grid(Genotype=c("Lynx", "Stella"), Treatment=c("Irrigated", "NotIrrigated"), DAS=c(20, 50, 80), stringsAsFactors=FALSE)
  for (dv in 0:2){
    pd <- gcTMB:::preddata(fit, nd, FALSE)
    s <- sdrse(pd, dv)
    v <- gcTMB:::predictse(fit, pd, dv, value=TRUE)
    expect_equal(v$fit, unname(s[, 1]), tolerance=1e-10)
    expect_equal(v$se, unname(s[, 2]), tolerance=1e-8)
  }
  # curves of fitted plants, with the prediction errors of their random effects
  i <- c(1, 60, 300)
  nd2 <- d[i, c("Plant_ID", "Genotype", "Treatment", "DAS")]
  for (dv in 0:1){
    pd <- gcTMB:::preddata(fit, nd2, TRUE)
    s <- sdrse(pd, dv)
    v <- gcTMB:::predictse(fit, pd, dv, value=TRUE)
    expect_equal(v$fit, unname(s[, 1]), tolerance=1e-10)
    expect_equal(v$se, unname(s[, 2]), tolerance=1e-8)
  }
})
