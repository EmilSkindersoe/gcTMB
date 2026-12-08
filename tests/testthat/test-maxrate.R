# maxrate: the time of the maximum growth rate, the rate and the fraction of the asymptote reached then

# the maximum of the slope of a curve on a fine grid
gridmax <- function(mod, b, trunc=FALSE){
  t <- seq(max(0.01, b[4] - 5), 150, by=0.001)
  f <- gcTMB:::gcmeanR(mod, t, b[1], b[2], b[3], b[4], b[5], trunc=trunc)
  r <- diff(f)/0.001
  i <- which.max(r)
  c(tmax=t[i] + 0.0005, rate=r[i], fraction=mean(f[i + 0:1])/b[1])
}

test_that("tmax, rate and fraction are the maximum of the slope of the curves", {
  pars <- list(c(50, 30, 5), c(50, 30, 5), c(50, 30, 4), c(50, 30, 3))
  for (mod in 1:4){
    for (a in c(0.5, 1, 2.5)){
      b <- c(pars[[mod]], 0, a)
      expect_equal(gcTMB:::maxrateR(mod, b), gridmax(mod, b), tolerance=1e-3, label=paste(mod, a))
    }
  }
  # closed forms of the symmetric logistic and gompertz curves
  expect_equal(gcTMB:::maxrateR(1, c(50, 30, 5, 0, 1)), c(tmax=30, rate=50/20, fraction=0.5))
  expect_equal(gcTMB:::maxrateR(2, c(50, 30, 5, 0, 1)), c(tmax=30, rate=50/(exp(1)*5), fraction=exp(-1)))
})

test_that("truncated curves grow fastest at the inflection point or just after the threshold", {
  for (mod in 1:4){
    # threshold before the inflection point
    b <- c(50, 30, 4, 15, 1.5)
    expect_equal(gcTMB:::maxrateR(mod, b, trunc=TRUE), gridmax(mod, b, trunc=TRUE), tolerance=1e-3, label=mod)
    # threshold after the inflection point: the rate just after the threshold
    b <- c(50, 30, 4, 40, 1.5)
    mr <- gcTMB:::maxrateR(mod, b, trunc=TRUE)
    expect_equal(mr[["tmax"]], 40)
    expect_equal(mr[["fraction"]], 0)
    h <- 1e-6
    slope <- (gcTMB:::gcmeanR(mod, 40 + 2*h, 50, 30, 4, 40, 1.5, trunc=TRUE) - gcTMB:::gcmeanR(mod, 40 + h, 50, 30, 4, 40, 1.5, trunc=TRUE))/h
    expect_equal(mr[["rate"]], slope, tolerance=1e-4, label=mod)
  }
})

test_that("hill and weibull curves without an inflection point give NA", {
  expect_true(all(is.na(gcTMB:::maxrateR(3, c(50, 30, 2, 0, 0.4)))))
  expect_true(all(is.na(gcTMB:::maxrateR(4, c(50, 30, 2, 0, 0.4)))))
})

test_that("maxrate has standard errors of the delta method and Wald, profile and bootstrap intervals", {
  d <- simgauss("logistic")
  f <- gcTMB(y ~ day, truncated=FALSE, data=d, fix=c(b5=FALSE), link=c(b5="log"), start=c(b5=0))
  mr <- maxrate(f)
  expect_equal(names(coef(mr)), c("tmax", "rate", "fraction"))
  b <- bcoef(f)
  val <- function(p) gcTMB:::maxrateR(1, c(p[1:3], 0, exp(p[4])))
  expect_equal(unname(coef(mr)), unname(val(b)))
  J <- numDeriv::jacobian(val, unname(b))
  expect_equal(unname(vcov(mr)), unname(J %*% vcov(f)[1:4, 1:4] %*% t(J)), tolerance=1e-5)
  w <- confint(mr, method="wald")
  expect_equal(unname(w[, 2] - w[, 1]), unname(2*qt(0.975, f$rdf)*sqrt(diag(vcov(mr)))))
  p <- suppressMessages(confint(mr, parm=c("tmax", "rate"), method="profile"))
  expect_equal(p, w[1:2, ], tolerance=0.05)
  # the profile is the likelihood with the quantity fixed: refit with b2 or b1 at a limit
  lim <- p[1, 1]
  fl <- function(b2) gcTMB(y ~ day, truncated=FALSE, data=d, fix=c(b2=TRUE, b5=FALSE), link=c(b5="log"), start=c(b2=b2, b5=0))$opt$objective
  # for the Richards curve, tmax is b2
  expect_equal(2*(fl(lim) - f$opt$objective), gcTMB:::profcutoff(0.95, f), tolerance=1e-3)
  bt <- bootstrap(f, nsim=20, seed=1, progress=FALSE)
  bci <- confint(mr, boot=bt)
  expect_true(all(bci[, 1] <= coef(mr) + 1e-8 & bci[, 2] >= coef(mr) - 1e-8))
})

test_that("maxrate for curves of newdata and for truncated fits", {
  d <- simgauss("logistic")
  d$g <- factor(rep(c("a", "b"), length.out=nrow(d)))
  f <- gcTMB(y ~ day, truncated=FALSE, fform=b1 ~ g, data=d)
  mr <- maxrate(f, newdata=data.frame(g=c("a", "b")))
  b <- bcoef(f)
  expect_equal(unname(coef(mr)[c("rate:g=a", "rate:g=b")]), c(b[[1]], b[[1]] + b[[2]])/(4*b[[4]]))
  ft <- gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson", fix=c(b4=FALSE))
  bt <- coef(ft)[1:4]
  expect_equal(unname(coef(maxrate(ft))), unname(gcTMB:::maxrateR(1, c(bt, 1), trunc=TRUE)))
  # a hill curve with b3 b5 < 1, by a linear function that scales b5 = 1 down to 0.01
  fh <- gcTMB(Height ~ DAS, truncated=FALSE, data=FabaHeights25, model="hill")
  expect_warning(mh <- maxrate(fh, curves=diag(c(1, 1, 1, 1, 0.01))), "no inflection point")
  expect_true(all(is.na(coef(mh))))
})

test_that("without curves and newdata, every combination of the categorical covariates, numeric ones at their means", {
  d <- simgauss("logistic")
  d$g <- factor(rep(c("a", "b"), length.out=nrow(d)), levels=c("b", "a"))
  d$h <- rep(c("u", "v", "w"), length.out=nrow(d))
  d$x <- rep(c(1, 2, 4), each=2, length.out=nrow(d))
  f <- gcTMB(y ~ day, truncated=FALSE, fform=list(b1 ~ g + x, b2 ~ h), data=d)
  nd <- gcTMB:::newdatagrid(f)
  # 2 x 3 rows, in the order of the factor levels, x at its median (2; the mean is 2.33)
  expect_equal(nrow(nd), 6)
  expect_equal(as.character(nd$g), rep(c("b", "a"), 3))
  expect_equal(nd$h, rep(c("u", "v", "w"), each=2))
  expect_equal(nd$x, rep(median(d$x), 6))
  expect_false(isTRUE(all.equal(median(d$x), mean(d$x))))
  expect_equal(rownames(nd)[1], paste0("g=b,x=", format(signif(median(d$x), 4)), ",h=u"))
  mr <- maxrate(f)
  expect_equal(coef(mr), coef(maxrate(f, newdata=nd)))
  expect_equal(names(coef(mr))[1], paste0("tmax:", rownames(nd)[1]))
  tt <- timeto(f, c(10, 50))
  expect_equal(coef(tt), coef(timeto(f, c(10, 50), newdata=nd)))
  expect_length(coef(tt), 12)
  # a numeric covariate made a factor in the formula is categorical
  fx <- gcTMB(y ~ day, truncated=FALSE, fform=b1 ~ factor(x), data=d)
  expect_equal(gcTMB:::newdatagrid(fx)$x, c(1, 2, 4))
  # without covariates: a single unnamed curve, as before
  f0 <- gcTMB(y ~ day, truncated=FALSE, data=d)
  expect_null(gcTMB:::newdatagrid(f0))
  expect_equal(names(coef(maxrate(f0))), c("tmax", "rate", "fraction"))
  # with a random slope of a covariate outside fform: the population curve at its mean
  # (two groups only: the convergence of the fit does not matter here)
  fr <- suppressWarnings(gcTMB(y ~ day, truncated=FALSE, rform=b1 ~ 1 + x | g, data=d))
  expect_equal(nrow(gcTMB:::newdatagrid(fr)), 1)
  expect_no_error(timeto(fr))
})

test_that("maxrate gives the curves of fitted groups, with their predicted random effects", {
  d <- FabaHeights25
  # without truncation: tmax = b2, rate = b1/(4 b3), fraction 1/2 of the plant's own curve
  f <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, truncated=FALSE, data=d)
  nd <- data.frame(Plant_ID=c(6, 7))
  mr <- maxrate(f, newdata=nd, random=TRUE)
  expect_equal(names(coef(mr))[1:3], c("tmax:Plant_ID=6", "rate:Plant_ID=6", "fraction:Plant_ID=6"))
  p <- predict(f, newdata=nd, type="parameters")
  expect_equal(unname(coef(mr)[c(1, 4)]), unname(p[, "b2"]), tolerance=1e-6)
  expect_equal(unname(coef(mr)[c(2, 5)]), unname(p[, "b1"]/(4*p[, "b3"])), tolerance=1e-6)
  expect_equal(unname(coef(mr)[c(3, 6)]), c(0.5, 0.5))
  # the plants differ from the population curve; random=FALSE (the default) gives the population curve,
  # with a warning when newdata has a grouping variable
  pop <- coef(maxrate(f))
  expect_false(isTRUE(all.equal(unname(coef(mr)[1:3]), unname(pop))))
  expect_equal(unname(coef(maxrate(f, newdata=nd[1, , drop=FALSE], random=FALSE))), unname(pop))
  expect_warning(md <- maxrate(f, newdata=nd), "population curves of the covariates")
  expect_equal(unname(coef(md))[1:3], unname(pop))
  expect_no_warning(maxrate(f))
  # the standard error of tmax is that of the time to 50% of the plant's curve, its inflection point
  tt <- timeto(f, 50, newdata=nd, random=TRUE)
  expect_equal(unname(sqrt(diag(vcov(mr)))[c(1, 4)]), unname(sqrt(diag(vcov(tt)))), tolerance=1e-4)
  # profile intervals are not available for fitted groups: Wald intervals, with a message
  expect_message(ci <- confint(mr, method="profile"), "population curves only")
  expect_equal(ci, confint(mr))
  expect_error(profile(mr, parm="rate:Plant_ID=6"), "population curves")
  # a level that is not in the fitted data: the population curve, with a warning
  expect_warning(mu <- maxrate(f, newdata=data.frame(Plant_ID=999), random=TRUE), "not in the fitted data")
  expect_equal(unname(coef(mu)), unname(pop))
  # a missing level as well, in maxrate and in timeto, which names the rows
  expect_warning(mn <- maxrate(f, newdata=data.frame(Plant_ID=c(6, NA)), random=TRUE), "missing or not in the fitted data in rows 2 ")
  expect_equal(unname(coef(mn))[4:6], unname(pop))
  expect_warning(tn <- timeto(f, 50, newdata=data.frame(Plant_ID=c(6, NA)), random=TRUE), "missing or not in the fitted data in rows 2 ")
  expect_equal(unname(coef(tn))[1], unname(coef(tt))[1])
  expect_no_warning(timeto(f, 50, newdata=data.frame(Plant_ID=6), random=TRUE))
})

test_that("maxrate of new curves adds the variance of the random effects, as timeto", {
  # without truncation tmax = b2: its variance for a new plant is that of b2 plus that of its random effects
  f <- gcTMB(Height ~ DAS, rform=b2 ~ 1 | Plant_ID, truncated=FALSE, data=FabaHeights25)
  mp <- maxrate(f)
  mn <- maxrate(f, random=TRUE)
  expect_equal(coef(mn), coef(mp))
  d2 <- gcTMB:::recov(f)[[1]]$cov[1, 1]
  expect_equal(unname(vcov(mn)[1, 1]), unname(vcov(mp)[1, 1] + d2), tolerance=1e-6)
  expect_equal(unname(vcov(mn)[1, 1]), unname(vcov(timeto(f, 50, random=TRUE))[1, 1]), tolerance=1e-6)
  expect_true(all(mn$newvar) && !any(mp$newvar))
  # a fitted plant has no variance of new groups
  expect_false(any(maxrate(f, newdata=data.frame(Plant_ID=6), random=TRUE)$newvar))
  # new curves: Wald intervals only, with a message
  expect_message(ci <- confint(mn, parm="rate", method="profile"), "only available for population curves")
  expect_equal(ci, confint(mn, parm="rate"))
  # random slopes need their covariates: from newdata, or at their median in the default grid; curves
  # without covariates give an error
  d <- FabaHeights25
  d$x <- as.numeric(as.character(d$Treatment))
  fs <- suppressWarnings(gcTMB(Height ~ DAS, rform=b2 ~ 1 + x | Plant_ID, truncated=FALSE, data=d))
  expect_error(maxrate(fs, curves=diag(5), random=TRUE), "covariates of the random slopes")
  expect_equal(vcov(maxrate(fs, random=TRUE)), vcov(maxrate(fs, newdata=data.frame(x=median(d$x)), random=TRUE)), ignore_attr=TRUE)
})

test_that("maxrate of a fitted group of a truncated logistic curve is rescaled by the truncation", {
  f <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
  nd <- data.frame(Plant_ID=6)
  mr <- maxrate(f, newdata=nd, random=TRUE)
  p <- predict(f, newdata=nd, type="parameters")
  b1 <- p[, "b1"]; b2 <- p[, "b2"]; b3 <- p[, "b3"]; b4 <- 0
  f4 <- b1/(1 + exp(-(b4 - b2)/b3))
  # the inflection point stays at b2; the rate is b1/(4 b3) divided by 1 - f(b4)/b1
  expect_equal(unname(coef(mr)[1]), unname(b2), tolerance=1e-6)
  expect_equal(unname(coef(mr)[2]), unname(b1/(4*b3)/(1 - f4/b1)), tolerance=1e-6)
  expect_equal(unname(coef(mr)[3]), unname(1 - 0.5/(1 - f4/b1)), tolerance=1e-6)
  expect_lt(coef(mr)[[3]], 0.5)
})

test_that("bootstrap intervals of fitted groups draw their random effects at each bootstrap fit", {
  skip_on_cran()
  f <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, truncated=FALSE, data=FabaHeights25)
  mr <- maxrate(f, newdata=data.frame(Plant_ID=6), random=TRUE)
  bt <- bootstrap(f, nsim=20, seed=1, progress=FALSE)
  ci <- suppressMessages(confint(mr, boot=bt, parm=c("tmax:Plant_ID=6", "rate:Plant_ID=6")))
  expect_true(all(is.finite(ci)) && all(ci[, 1] < ci[, 2]))
  expect_true(all(ci[, 1] <= coef(mr)[1:2] + 1 & ci[, 2] >= coef(mr)[1:2] - 1))
})

test_that("the gradient of maxrate by automatic differentiation agrees with numerical derivatives for every branch", {
  set.seed(2)
  sim <- function(m, b, t, trunc=FALSE){
    mu <- gcTMB:::gcmeanR(gcTMB:::modelindex(m), t, b[1], b[2], b[3], b[4], b[5], trunc=trunc)
    data.frame(day=rep(t, 2), y=rep(mu, 2) + rnorm(2*length(t), 0, max(abs(mu))/100))
  }
  asym <- list(fix=c(b5=FALSE), link=c(b5="log"), start=c(b5=0))
  cases <- list(
    list(m="logistic", b=c(50, 10, 2.5, 12, 1), t=0:30, a=list(start=c(b4=12)), tr=TRUE, thr=TRUE),
    list(m="logistic", b=c(50, 10, 2.5, 5, 1), t=0:24, a=list(start=c(b4=5)), tr=TRUE),
    list(m="logistic", b=c(50, 10, 2.5, 0, 2), t=0:24, a=c(list(truncated=FALSE), asym)),
    list(m="gompertz", b=c(50, 10, 2.5, 0, 2), t=0:24, a=c(list(truncated=FALSE), asym)),
    list(m="gompertz", b=c(50, 10, 2.5, 4, 0.6), t=0:24, a=list(start=c(b4=4, b5=0), fix=c(b5=FALSE), link=c(b5="log")), tr=TRUE),
    list(m="hill", b=c(50, 10, 4, 0, 1.5), t=1:30, a=asym),
    list(m="weibull", b=c(50, 10, 3, 0, 2), t=1:30, a=asym),
    list(m="weibull", b=c(50, 10, 3, 13, 1), t=1:30, a=list(start=c(b4=13)), tr=TRUE, thr=TRUE),
    list(m="normal", b=c(50, 10, 2.5, 0, 2), t=0:24, a=c(list(truncated=FALSE), asym)),
    list(m="gamma", b=c(50, 10, 4, 3, 2), t=1:30, a=list(start=c(b4=3, b5=0), fix=c(b5=FALSE), link=c(b5="log")), tr=TRUE),
    list(m="gompertz", b=c(50, 10, 2.5, 0, 1), t=0:24, a=list(truncated=FALSE, b1type="rate", link=c(b1="log"))),
    list(m="chapmanrichards", b=c(25, 0.05, 1.5, 1.3, 1), t=seq(2, 50, 2), a=list(start=c(b4=1.3))),
    list(m="korf", b=c(30, 3, 1.5, 1.3, 1), t=seq(2, 60, 2), a=list(start=c(b4=1.3))),
    list(m="beta", b=c(50, 12, 20, 0, 1), t=0:30, a=list()),
    list(m="preecebaines", b=c(170, 13, 158, 0.1, 1), t=seq(2, 20, 0.5), a=list())
  )
  for (s in cases){
    f <- suppressWarnings(do.call(gcTMB, c(list(y ~ day, data=sim(s$m, s$b, s$t, isTRUE(s$tr)), model=s$m), s$a)))
    lab <- paste(s$m, paste(s$b, collapse=","))
    pv <- f$start
    pv[!f$fix] <- f$sdrl$par.fixed[seq_len(sum(!f$fix))]
    est <- gcTMB:::maxratevalue(f, pv)
    # the branch of a truncated curve that grows fastest just after its threshold
    if (isTRUE(s$thr)) expect_equal(unname(est[1]), unname(pv[4]), label=lab)
    Jad <- gcTMB:::maxrategradient(f, pv, est)
    Jref <- numDeriv::jacobian(function(p) gcTMB:::maxratevalue(f, p), pv, method="Richardson", method.args=list(r=6, d=1e-3))
    used <- !f$fix
    err <- apply(abs(Jad[, used] - Jref[, used]), 1, max) / pmax(apply(abs(Jref[, used]), 1, max), 1e-8)
    expect_true(all(err < 1e-7), label=paste(lab, "max error", signif(max(err), 2)))
    # the standard errors of maxrate are those of this gradient
    V <- vcov(f)[seq_len(sum(used)), seq_len(sum(used))]
    se <- sqrt(diag(Jad[, used] %*% V %*% t(Jad[, used])))
    expect_equal(unname(sqrt(diag(vcov(maxrate(f))))), unname(se), tolerance=1e-10, label=lab)
  }
})
