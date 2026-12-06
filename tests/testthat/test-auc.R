# Area under the curve between two times.

# the area of a fit without covariates by numerical integration of predict()
aucint <- function(f, from, to, newdata=NULL){
  tv <- all.vars(f$formula[[3]])[1]
  g <- function(t){
    nd <- if (is.null(newdata)) data.frame(t) else data.frame(t, newdata[rep(1, length(t)), , drop=FALSE], row.names=NULL)
    names(nd)[1] <- tv
    as.vector(predict(f, newdata=nd))
  }
  integrate(g, from, to, rel.tol=1e-11, subdivisions=2000L)$value
}

# delta-method standard error with a numerical gradient of the area w.r.t. the free coefficients
aucsefd <- function(f, from, to){
  nb <- sum(!f$fix)
  pv <- f$start
  a <- function(p){
    pv[!f$fix] <- p
    gcTMB:::aucvalue(f, pv, from, to)
  }
  g <- numDeriv::grad(a, f$sdrl$par.fixed[seq_len(nb)])
  sqrt(drop(t(g) %*% vcov(f)[seq_len(nb), seq_len(nb)] %*% g))
}

# simulated data of every model: name, arguments of gcTMB, true parameters b1-b5 and times
aucsetups <- list(
  logistic=list(args=list(truncated=FALSE), b=c(50, 10, 2.5, 0, 1), t=0:24),
  logistic_trunc=list(model="logistic", args=list(), b=c(50, 10, 2.5, 0, 1), t=0:24),
  logistic_trunc5=list(model="logistic", args=list(start=c(b4=5)), b=c(50, 10, 2.5, 5, 1), t=0:24, trunc=TRUE),
  richards=list(model="logistic", args=list(truncated=FALSE, fix=c(b5=FALSE), link=c(b5="log"), start=c(b5=0)), b=c(50, 10, 2.5, 0, 2), t=0:24),
  gompertz=list(args=list(), b=c(50, 10, 2.5, 0, 1), t=0:24, trunc=TRUE),
  normal=list(args=list(truncated=FALSE), b=c(50, 10, 2.5, 0, 1), t=0:24),
  hill=list(args=list(), b=c(50, 10, 4, 0, 1), t=1:30),
  weibull=list(args=list(), b=c(50, 10, 3, 0, 1), t=1:30),
  gamma=list(args=list(), b=c(50, 10, 4, 0, 1), t=1:30),
  linear=list(args=list(), b=c(2, 1, 0, 0, 1), t=0:24),
  chapmanrichards=list(args=list(start=c(b4=1.3)), b=c(25, 0.05, 1.5, 1.3, 1), t=seq(2, 50, 2)),
  korf=list(args=list(start=c(b4=1.3)), b=c(30, 3, 1.5, 1.3, 1), t=seq(2, 60, 2)),
  beta=list(args=list(), b=c(50, 12, 20, 0, 1), t=0:30),
  beta_capped=list(args=list(), b=c(50, 12, 20, 0, 1), t=0:30),
  preecebaines=list(args=list(), b=c(170, 13, 158, 0.1, 1), t=seq(2, 20, 0.5))
)

aucfit <- function(nm, seed=1){
  s <- aucsetups[[nm]]
  m <- if (is.null(s$model)) nm else s$model
  set.seed(seed)
  d <- data.frame(day=rep(s$t, 2))
  b <- s$b
  mu <- gcTMB:::gcmeanR(gcTMB:::modelindex(m), d$day, b[1], b[2], b[3], b[4], b[5], trunc=isTRUE(s$trunc) || (is.null(s$args$truncated) && m %in% c("logistic", "gompertz", "normal")))
  d$y <- mu + rnorm(nrow(d), 0, max(abs(mu))/100)
  do.call(gcTMB, c(list(y ~ day, data=d, model=m), s$args))
}

test_that("auc is the integral of predict() for every growth model, with the delta-method SE of a numerical gradient", {
  for (nm in names(aucsetups)){
    f <- aucfit(nm)
    tr <- range(f$data$day)
    # the data range, and an interval inside it that starts before the threshold of a truncated curve
    from <- c(tr[1], tr[1] + 0.3*diff(tr))
    to <- c(tr[2], tr[1] + 0.7*diff(tr))
    a <- auc(f, from=from, to=to)
    expect_s3_class(a, "aucTMB")
    expect_equal(names(coef(a)), paste("[", format(from, trim=TRUE), ",", format(to, trim=TRUE), "]", sep=""))
    # the default interval is the range of the data
    expect_equal(unname(coef(auc(f))), unname(coef(a)[1]), label=nm)
    for (j in 1:2){
      expect_equal(unname(coef(a)[j]), aucint(f, from[j], to[j]), tolerance=1e-7, label=paste(nm, j))
      # the area in R and in the TMB template agree
      pv <- f$start
      pv[!f$fix] <- f$sdrl$par.fixed[seq_len(sum(!f$fix))]
      expect_equal(unname(coef(a)[j]), gcTMB:::aucvalue(f, pv, from[j], to[j]), tolerance=1e-12, label=paste(nm, j))
      expect_equal(unname(sqrt(vcov(a)[j, j])), aucsefd(f, from[j], to[j]), tolerance=1e-5, label=paste(nm, "SE", j))
    }
  }
})

test_that("auc of the logistic curve has its closed form, with truncation at b4 and an interval before the threshold", {
  f <- aucfit("logistic")
  b <- unname(bcoef(f))
  A <- function(t) b[1]*b[3]*log1p(exp((t - b[2])/b[3]))
  a <- auc(f, from=c(0, -10), to=c(24, 30))
  expect_equal(unname(coef(a)), c(A(24) - A(0), A(30) - A(-10)), tolerance=1e-10)
  # the gradient of b1 A(t) by hand: b1 enters linearly
  g <- function(bb, t0, t1) bb[1]*bb[3]*(log1p(exp((t1 - bb[2])/bb[3])) - log1p(exp((t0 - bb[2])/bb[3])))
  gr <- numDeriv::grad(g, b, t0=0, t1=24)
  expect_equal(unname(sqrt(vcov(a)[1, 1])), sqrt(drop(t(gr) %*% vcov(f)[1:3, 1:3] %*% gr)), tolerance=1e-6)
  # truncated at b4 = 5: zero before the threshold, f(t) - f(b4) rescaled after it
  ft <- aucfit("logistic_trunc5")
  expect_true(ft$truncated)
  expect_equal(unname(coef(auc(ft, from=0, to=5))), 0)
  bt <- unname(bcoef(ft))
  F <- function(t) plogis((t - bt[2])/bt[3])
  At <- function(t) bt[3]*log1p(exp((t - bt[2])/bt[3]))
  F4 <- F(5)
  expect_equal(unname(coef(auc(ft, from=0, to=24))), bt[1]*((At(24) - At(5)) - F4*19)/(1 - F4), tolerance=1e-9)
})

test_that("auc of the forestry models includes the intercept b4, and of the linear model is exact", {
  for (m in c("chapmanrichards", "korf")){
    f <- aucfit(m)
    expect_equal(unname(f$start[4]), 1.3)
    a <- auc(f, from=c(0, 2), to=c(10, 50))
    expect_equal(unname(coef(a)), c(aucint(f, 0, 10), aucint(f, 2, 50)), tolerance=1e-7, label=m)
    # the intercept alone over the interval is in the area
    expect_gt(unname(coef(a)[1]), 1.3*10)
  }
  f <- aucfit("linear")
  b <- unname(bcoef(f))
  a <- auc(f, from=0, to=10)
  expect_equal(unname(coef(a)), b[1]*50 + b[2]*10, tolerance=1e-12)
  g <- c(50, 10)
  expect_equal(unname(vcov(a)[1, 1]), drop(t(g) %*% vcov(f)[1:2, 1:2] %*% g), tolerance=1e-10)
})

test_that("auc does not depend on the links, nor on b1 as the maximum growth rate", {
  d <- simgauss("logistic")
  f <- gcTMB(y ~ day, truncated=FALSE, data=d)
  fl <- gcTMB(y ~ day, truncated=FALSE, data=d, link=c(b1="log", b3="inverse"))
  fr <- gcTMB(y ~ day, truncated=FALSE, data=d, b1type="rate")
  for (g in list(fl, fr)){
    expect_equal(coef(auc(g, 0, 20)), coef(auc(f, 0, 20)), tolerance=1e-6)
    expect_equal(vcov(auc(g, 0, 20)), vcov(auc(f, 0, 20)), tolerance=1e-4)
  }
})

test_that("auc errors and argument checks", {
  f <- aucfit("logistic")
  expect_error(auc(f, from=10, to=5), "below")
  expect_error(auc(f, from=c(0, 1, 2), to=c(5, 6)), "same length")
  expect_error(auc(f, from=NA, to=5), "finite")
  expect_error(auc(f, random=NA), "TRUE or FALSE")
  expect_error(auc(lm(y ~ day, f$data)), "gcTMB object")
  expect_warning(coef(auc(f), foo=1))
  out <- capture.output(print(auc(f, from=c(0, 5), to=20)))
  expect_match(out[1], "Areas under the curves")
  expect_true(any(grepl("\\[0,20\\]", out)) && any(grepl("\\[5,20\\]", out)))
})

test_that("auc has Wald, profile and bootstrap intervals", {
  f <- aucfit("logistic")
  a <- auc(f, from=c(0, 5), to=c(24, 15))
  ci <- confint(a)
  se <- sqrt(diag(vcov(a)))
  z <- gcTMB:::zquant(f, 0.95)
  expect_equal(unname(ci), unname(cbind(coef(a) - z*se, coef(a) + z*se)))
  # profile by b1: close to Wald for this well-determined fit, and the likelihood at the limits is at
  # the cutoff
  cp <- suppressMessages(confint(a, method="profile"))
  expect_equal(unname(cp), unname(ci), tolerance=0.02)
  expect_true(all(cp[, 1] < coef(a) & cp[, 2] > coef(a)))
  pr <- profile(a, parm=1, progress=FALSE)
  expect_s3_class(pr, "profile.aucTMB")
  expect_equal(confint(pr), cp[1, , drop=FALSE], tolerance=1e-6)
  # the profile at a fixed area: the nll of a fit with b1 solved from it is above the minimum
  d <- pr[[1]]
  expect_true(all(d$deviance >= -1e-6))
  # bootstrap
  bt <- bootstrap(f, nsim=30, seed=1, progress=FALSE)
  cb <- confint(a, boot=bt)
  expect_true(all(cb[, 1] < coef(a) & cb[, 2] > coef(a)))
  # for a curve that is zero over the interval, profiles are not available: Wald intervals
  ft <- aucfit("logistic_trunc5")
  a0 <- auc(ft, from=c(0, 0), to=c(4, 20))
  expect_message(c0 <- confint(a0, method="profile"), "Wald intervals for \\[0,4\\]")
  expect_equal(unname(c0[1, ]), c(0, 0))
})

test_that("auc for curves of newdata, fitted groups and new groups", {
  d <- rbind(cbind(simgauss("logistic", seed=1), trt="a"),
             cbind(simgauss("logistic", seed=2, b=c(60, 12, 3)), trt="b"))
  d$trt <- factor(d$trt)
  f <- gcTMB(y ~ day, truncated=FALSE, fform=list(b1 ~ trt, b2 ~ trt, b3 ~ trt), data=d)
  a <- auc(f, from=c(0, 5), to=c(24, 15))
  expect_equal(names(coef(a)), c("[0,24]:trt=a", "[0,24]:trt=b", "[5,15]:trt=a", "[5,15]:trt=b"))
  expect_equal(coef(a), coef(auc(f, from=c(0, 5), to=c(24, 15), newdata=data.frame(trt=c("a", "b")))))
  expect_equal(unname(coef(a)[2]), aucint(f, 0, 24, data.frame(trt="b")), tolerance=1e-8)
  # the same with curves given as matrices
  L <- gcTMB:::newdatacurves(f, data.frame(trt=c("a", "b")))
  expect_equal(unname(coef(auc(f, 0, 24, curves=L))), unname(coef(a)[1:2]))

  # fitted groups: the curve of the group, with its predicted random effects
  fr <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
  nd <- data.frame(Plant_ID=c(6, 7))
  ap <- auc(fr, from=0, to=84, newdata=nd, random=TRUE)
  expect_equal(names(coef(ap)), c("[0,84]:Plant_ID=6", "[0,84]:Plant_ID=7"))
  expect_equal(unname(coef(ap)[1]), aucint(fr, 0, 84, data.frame(Plant_ID=6)), tolerance=1e-7)
  expect_true(all(ap$conditional))
  # bootstrap intervals of fitted groups, profile not available
  expect_message(confint(ap, method="profile"), "Wald intervals")
  # new groups: the population curve, with the variance of the random effects added
  an <- auc(fr, from=0, to=84, random=TRUE)
  a0 <- auc(fr, from=0, to=84)
  expect_equal(coef(an), coef(a0))
  expect_true(vcov(an)[1, 1] > vcov(a0)[1, 1])
  # the variance added is g' D g of the gradient w.r.t. b1 (first order)
  pv <- fr$start
  pv[!fr$fix] <- fr$sdrl$par.fixed[seq_len(sum(!fr$fix))]
  g <- gcTMB:::aucgrad(fr, pv, 0, 84)$gradient[1]
  expect_equal(unname(vcov(an)[1, 1] - vcov(a0)[1, 1]), g^2*gcTMB:::recov(fr)[[1]]$cov[1, 1], tolerance=1e-6)
  expect_message(confint(an, method="boot"), "Wald intervals")
  # grouping variables with random=FALSE: a warning, the population curve
  expect_warning(aw <- auc(fr, from=0, to=84, newdata=nd), "grouping variable")
  expect_equal(unname(coef(aw)), rep(unname(coef(a0)), 2))
})

test_that("partest compares the areas of the curves, with by, newdata, average and linear combinations", {
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  d$soil <- factor(ifelse(d$Plant_ID %% 2 == 0, "Loamy", "Sandy"))
  f <- gcTMB(Height ~ DAS, fform=list(b1 ~ trt + soil, b2 ~ trt), data=d)
  a <- auc(f, from=c(0, 20), to=c(84, 60))
  expect_equal(nrow(a$curvedata), length(coef(a)))
  p <- partest(a, adjust="none")
  expect_s3_class(p, "partestTMB")
  # the differences and their standard errors from the covariance of the areas
  e <- coef(a)
  V <- vcov(a)
  i1 <- "[0,84]:trt=0.3,soil=Loamy"
  i0 <- "[0,84]:trt=0.1,soil=Loamy"
  expect_true(all(c(i0, i1) %in% names(e)))
  r <- grep("^\\[0,84\\]: trt=0.3,soil=Loamy - trt=0.1,soil=Loamy$", rownames(p))
  expect_length(r, 1)
  expect_equal(p$Estimate[r], unname(e[i1] - e[i0]))
  expect_equal(p$Std.Error[r], sqrt(V[i1, i1] + V[i0, i0] - 2*V[i1, i0]))
  # parm selects the intervals
  p1 <- partest(a, parm="[20,60]", adjust="none")
  expect_true(all(grepl("^\\[20,60\\]", rownames(p1))))
  expect_error(partest(a, parm="[1,2]"), "parm must be among")
  # tukey, and ratios
  ntrt <- nlevels(d$trt)
  pt <- partest(a, parm="[0,84]", contrasts="tukey", ratio=TRUE, adjust="none")
  expect_equal(nrow(pt), choose(2*ntrt, 2))
  expect_equal(pt$ratio, exp(pt$Estimate))
  # by: the treatments within each soil
  pb <- partest(a, parm="[0,84]", by="soil", adjust="none")
  expect_true(all(grepl("soil=", rownames(pb))))
  expect_equal(nrow(pb), 2*(ntrt - 1))
  # newdata: the areas computed again for its rows, with the intervals of the object
  nd <- data.frame(trt=factor(c("0.1", "0.3")), soil="Loamy")
  expect_equal(partest(a, newdata=nd, adjust="none"), partest(auc(f, from=c(0, 20), to=c(84, 60), newdata=nd), adjust="none"))
  # average: the treatments averaged over the soils
  pa <- partest(a, parm="[0,84]", average="soil", adjust="none")
  m <- attr(pa, "means")
  expect_equal(m$mean[1], mean(e[c("[0,84]:trt=0.1,soil=Loamy", "[0,84]:trt=0.1,soil=Sandy")]))
  # linear combinations of the areas
  w <- setNames(c(1, -1), c(i1, i0))
  pl <- partest(a, parm=w)
  expect_equal(pl$Estimate, p$Estimate[r])
  expect_equal(pl$Std.Error, p$Std.Error[r])
  pl2 <- partest(a, parm=list(diff=w, mean=setNames(c(0.5, 0.5), c(i1, i0))), adjust="none")
  expect_equal(rownames(pl2), c("diff", "mean"))
  expect_equal(pl2$Estimate[2], unname(mean(e[c(i1, i0)])))
  # a single curve: nothing to compare
  expect_error(partest(auc(gcTMB(Height ~ DAS, data=d))), "single curve")
  # random=TRUE: compared without the variance of new groups
  fr <- gcTMB(Height ~ DAS, fform=b1 ~ trt, rform=b1 ~ 1 | Plant_ID, data=d)
  expect_equal(partest(auc(fr, random=TRUE), adjust="none")$Std.Error, partest(auc(fr), adjust="none")$Std.Error, tolerance=1e-10)
})
