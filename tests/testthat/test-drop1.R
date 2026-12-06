# drop1(): single term deletions of the fixed effects, under marginality, per parameter

fd <- FabaHeights25
fd$trt <- factor(fd$Treatment)
# two crossed two-level factors and a third, made up from the tube number, for the marginality
fd$A <- factor(fd$Tube_ID %% 2)
fd$B <- factor((fd$Tube_ID %/% 2) %% 2)
fd$C <- factor((fd$Tube_ID %/% 4) %% 2)

fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ A*B + trt, data=fd)
d <- drop1(fit, progress=FALSE)

test_that("only the terms contained in no other term of their parameter are offered", {
  f3 <- gcTMB(Height ~ DAS, fform=b1 ~ A*B*C, data=fd)
  expect_equal(names(drop1candidates(f3)), "b1: A:B:C")
  f2 <- gcTMB(Height ~ DAS, fform=b1 ~ A*C + B, data=fd)
  expect_setequal(names(drop1candidates(f2)), c("b1: B", "b1: A:C"))
  # the dropped three-way interaction keeps the two-way interactions and main effects
  ff <- eval(drop1candidates(f3)[[1]]$fform)
  expect_setequal(attr(terms(ff), "term.labels"), c("A", "B", "C", "A:B", "A:C", "B:C"))
})

test_that("a formula shared by several parameters is split per parameter", {
  expect_equal(rownames(d), c("<none>", "b1: trt", "b1: A:B", "b2: trt", "b2: A:B"))
  fits <- attr(d, "fits")
  expect_equal(names(fits), rownames(d)[-1])
  # the term is dropped from b1 and stays on b2
  r <- fits[["b1: A:B"]]
  expect_setequal(attr(terms(r$fform$X1), "term.labels"), c("A", "B", "trt"))
  expect_setequal(attr(terms(r$fform$X2), "term.labels"), c("A", "B", "trt", "A:B"))
  expect_equal(d$Df, c(NA, 4, 1, 4, 1))
  # the refit is a fit of refit(startfrom = "fit"): the call names the data and starts from the fit
  expect_identical(r$call$data, quote(fd))
  expect_false(is.null(r$call$start))
  expect_equal(as.numeric(logLik(r)), as.numeric(logLik(refit(fit, fform=list(b1 ~ A + B + trt, b2 ~ A*B + trt)))), tolerance=1e-4)
})

test_that("the likelihood ratio tests equal those of anova() of the same refits", {
  for (nm in rownames(d)[-1]){
    a <- anova(attr(d, "fits")[[nm]], fit)
    expect_equal(d[nm, "LR"], a$LR[2], tolerance=1e-8)
    expect_equal(d[nm, "Df"], a$Df[2])
    expect_equal(d[nm, "Pr(>LR)"], a[["Pr(>LR)"]][2], tolerance=1e-8)
  }
  expect_true(all(d$LR[-1] > -1e-6))
})

test_that("the criteria are those of criteria()", {
  cr <- criteria(c(list(fit), attr(d, "fits")), which=c("logLik", "AIC", "BIC", "BICc"))
  expect_equal(unname(as.matrix(d[, c("logLik", "AIC", "BIC", "BICc")])), unname(as.matrix(cr)), tolerance=1e-8)
  # with random effects, BICc penalises the coefficients of the plants by log of their number
  fr <- gcTMB(Height ~ DAS, fform=b1 ~ trt, rform=b1 ~ 1 | Plant_ID, data=fd)
  dr <- drop1(fr, progress=FALSE)
  expect_equal(rownames(dr), c("<none>", "b1: trt"))
  cr <- criteria(fr, attr(dr, "fits")[[1]], which=c("BIC", "BICc"))
  expect_equal(dr$BICc, cr$BICc, tolerance=1e-8)
  expect_true(all(dr$BICc < dr$BIC))
})

test_that("refits that fail converged() are flagged, with their reasons", {
  expect_equal(d$converged, rep("yes", 5))
  expect_length(attr(d, "reasons"), 0)
  expect_warning(fb <- gcTMB(Height ~ DAS, fform=b1 ~ trt, data=fd, control=list(iter.max=2)), "did not converge")
  db <- suppressWarnings(drop1(fb, progress=FALSE))
  # the refit inherits the iteration limit
  expect_equal(db$converged, c("no", "no"))
  expect_equal(names(attr(db, "reasons")), c("<none>", "b1: trt"))
  expect_match(attr(db, "reasons")[["b1: trt"]], "did not converge", all=FALSE)
  expect_output(print(db), "Not converged")
})

test_that("nothing to drop gives only the full model", {
  f0 <- gcTMB(Height ~ DAS, data=fd)
  d0 <- drop1(f0, progress=FALSE)
  expect_equal(rownames(d0), "<none>")
  expect_length(attr(d0, "fits"), 0)
  expect_output(print(d0), "No term can be dropped")
  expect_equal(d0$AIC, AIC(f0))
  # covariates of a fixed parameter are not offered
  fx <- suppressWarnings(gcTMB(Height ~ DAS, fform=b4 ~ trt, data=fd))
  expect_length(drop1candidates(fx), 0)
})

test_that("a formula without intercept is reduced to the intercept", {
  fn <- gcTMB(Height ~ DAS, fform=b1 ~ trt - 1, data=fd)
  dn <- drop1(fn, progress=FALSE)
  expect_equal(rownames(dn), c("<none>", "b1: trt"))
  expect_equal(dn$Df[2], 4)
  r <- attr(dn, "fits")[[1]]
  expect_null(r$call$fform)
  f0 <- gcTMB(Height ~ DAS, data=fd)
  expect_equal(as.numeric(logLik(r)), as.numeric(logLik(f0)), tolerance=1e-4)
  # without intercept and with another term: the other term's coding changes, nested all the same
  fn2 <- gcTMB(Height ~ DAS, fform=b1 ~ A + trt - 1, data=fd)
  expect_setequal(names(drop1candidates(fn2)), c("b1: A", "b1: trt"))
})

test_that("scope restricts the terms", {
  ds <- drop1(fit, scope="trt", progress=FALSE)
  expect_equal(rownames(ds), c("<none>", "b1: trt", "b2: trt"))
  ds1 <- drop1(fit, scope="b2: A:B", progress=FALSE)
  expect_equal(rownames(ds1), c("<none>", "b2: A:B"))
  expect_error(drop1(fit, scope="A"), "cannot be dropped")
})

test_that("test = \"boot\" adds bootstrap p-values", {
  db <- drop1(fit, scope="b2: trt", test="boot", nsim=10, seed=1, progress=FALSE)
  expect_true(is.na(db[["Pr(boot)"]][1]))
  p <- db[["Pr(boot)"]][2]
  expect_true(p > 0 && p <= 1)
  expect_length(attr(db, "boot")[["b2: trt"]], 10)
  # the same seed gives the same p-value
  db2 <- drop1(fit, scope="b2: trt", test="boot", nsim=10, seed=1, progress=FALSE)
  expect_equal(db2[["Pr(boot)"]], db[["Pr(boot)"]])
})
