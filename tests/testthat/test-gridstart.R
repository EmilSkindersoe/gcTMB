test_that("gsl, gsu and gsn take the forms of start", {
  d <- FabaHeights25
  s <- gcTMBstart(Height ~ DAS, data=d)
  # by position, named by parameter and named by coefficient give the same grid
  g1 <- gcTMBstart(Height ~ DAS, data=d, method="grid", gsl=c(NA, 25, 8, NA, NA), gsu=c(NA, 40, 14, NA, NA), gsn=c(1, 4, 4, 1, 1))
  g2 <- gcTMBstart(Height ~ DAS, data=d, method="grid", gsl=c(b2=25, b3=8), gsu=c(b2=40, b3=14), gsn=c(b2=4, b3=4, b1=1))
  g3 <- gcTMBstart(Height ~ DAS, data=d, method="grid", gsl=list(fixef=c(b2=25, b3=8)), gsu=list(fixef=c(b2=40, b3=14)), gsn=list(fixef=c(b1=1, b2=4, b3=4)))
  expect_equal(g1, g2)
  expect_equal(g1, g3)
  expect_true(g1[[2]] %in% seq(25, 40, length.out=4))
  expect_true(g1[[3]] %in% seq(8, 14, length.out=4))
  # a grid around the starting values, named by coefficient
  g4 <- gcTMBstart(Height ~ DAS, data=d, method="grid", gsl=0.8*s, gsu=1.2*s, gsn=c(b2=5, b3=5))
  expect_named(g4, names(s))
  expect_true(g4[[2]] %in% seq(0.8*s[[2]], 1.2*s[[2]], length.out=5))
  # gsn=1 for the coefficients and no other parameters: the "lm" values
  expect_equal(gcTMBstart(Height ~ DAS, data=d, method="grid", gsn=1), s)
  # a start named by coefficient (the output of gcTMBstart) is accepted by gcTMB
  expect_equal(logLik(gcTMB(Height ~ DAS, data=d, start=s)), logLik(gcTMB(Height ~ DAS, data=d)), tolerance=1e-6)
})

test_that("the grid searches the variances of the random effects and sigma", {
  d <- FabaHeights25
  # sigma without random effects
  ss <- gcTMBstart(Height ~ DAS, data=d, method="grid", gsl=list(sigma=1), gsu=list(sigma=20), gsn=list(fixef=1, sigma=6))
  expect_type(ss, "list")
  expect_equal(names(ss), c("fixef", "sigma"))
  expect_true(any(abs(ss$sigma - exp(seq(log(1), log(20), length.out=6))) < 1e-10))
  # the variance of a random asymptote and sigma on the Laplace likelihood
  rf <- b1 ~ 1 | Plant_ID
  st <- gcTMBstart(Height ~ DAS, rform=rf, data=d, method="grid", gsl=list(VarCorr=1, sigma=0.5),
                   gsu=list(VarCorr=list(Plant_ID=matrix(400)), sigma=10), gsn=list(fixef=1, VarCorr=5, sigma=4))
  expect_equal(names(st), c("fixef", "VarCorr", "sigma"))
  expect_true(any(abs(st$VarCorr$Plant_ID[1, 1] - exp(seq(log(1), log(400), length.out=5))) < 1e-8))
  # the best point of the grid, checked against the Laplace likelihood at all its points
  vals <- expand.grid(v=exp(seq(log(1), log(400), length.out=5)), s=exp(seq(log(0.5), log(10), length.out=4)))
  dd <- gcTMBdata(Height ~ DAS, rform=rf, data=d)
  fix <- defaultfix(NULL, dd$npi, dd$mod)
  nll <- apply(vals, 1, function(p){
    obj <- gcTMBobj(dd, unname(st$fixef), fix, rform=rf, startvar=list(VarCorr=matrix(p[1]), sigma=p[2]))
    obj$fn(obj$par)
  })
  expect_equal(c(st$VarCorr$Plant_ID[1, 1], st$sigma), unname(unlist(vals[which.min(nll), ])), tolerance=1e-8)
  # the start list gives the same fit, and gcTMB runs the same grid
  f0 <- gcTMB(Height ~ DAS, rform=rf, data=d)
  f1 <- gcTMB(Height ~ DAS, rform=rf, data=d, start=st)
  f2 <- gcTMB(Height ~ DAS, rform=rf, data=d, gsl=list(VarCorr=1, sigma=0.5), gsu=list(VarCorr=400, sigma=10), gsn=list(fixef=1, VarCorr=5, sigma=4))
  expect_equal(logLik(f1), logLik(f0), tolerance=1e-4)
  expect_equal(logLik(f2), logLik(f0), tolerance=1e-4)
  # one variance of two, as a vector of the variances; the other entries start from the data (NA)
  s2 <- gcTMBstart(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=d, method="grid",
                   gsl=list(VarCorr=c(1, NA)), gsu=list(VarCorr=c(100, NA)), gsn=list(fixef=1, VarCorr=3))
  expect_true(is.na(s2$VarCorr$Plant_ID[2, 2]) && is.na(s2$VarCorr$Plant_ID[1, 2]))
  expect_true(s2$VarCorr$Plant_ID[1, 1] %in% c(1, 10, 100) || any(abs(s2$VarCorr$Plant_ID[1, 1] - c(1, 10, 100)) < 1e-8))
})

test_that("the grid arguments are checked", {
  d <- FabaHeights25
  expect_error(gcTMBstart(Height ~ DAS, data=d, method="grid", gsl=list(sigma=0.5)), "needs both bounds")
  expect_error(gcTMBstart(Height ~ DAS, data=d, method="grid", gsl=list(sigma=-1), gsu=list(sigma=1)), "must be positive")
  expect_error(gcTMBstart(Height ~ DAS, data=d, method="grid", gsl=list(VarCorr=1), gsu=list(VarCorr=2)), "needs random effects")
  expect_error(gcTMBstart(Height ~ DAS, data=d, method="grid", gsl=list(foo=1)), "fixef, VarCorr and sigma")
  expect_error(gcTMBstart(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=d, method="grid",
                          gsl=list(VarCorr=matrix(1, 2, 2)), gsu=list(VarCorr=matrix(2, 2, 2))), "NA off the diagonal")
  expect_error(gcTMBstart(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=d, method="grid",
                          gsl=list(VarCorr=list(Tube=1)), gsu=list(VarCorr=2)), "named by the random effect terms")
  expect_error(gcTMBstart(Height ~ DAS, data=d, method="grid", gsl=c(1, 2)), "one entry for each")
  expect_warning(gcTMBstart(Height ~ DAS, data=d, gsn=5), "only used by method")
})
