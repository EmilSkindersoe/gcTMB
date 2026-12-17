# summary of maxrate, timeto and auc: the estimates of the default curves as intercepts, contrasts and
# interactions, as the coefficients of summary.gcTMB; the estimates as they are for given curves

estdata <- function(){
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  d$side <- factor(ifelse(d$Tube_ID %% 2 == 0, "left", "right"))
  d
}

test_that("summary of maxrate reparametrises the curves exactly, with all interactions", {
  d <- estdata()
  fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt * side, data=d)
  mr <- maxrate(fit, pinteractions=TRUE)
  s <- summary(mr)
  expect_s3_class(s, "summary.estimatesTMB")
  expect_true(s$contrasts)
  expect_equal(s$reference, c(trt="0.1", side="left"))
  cf <- s$coefficients
  # 3 quantities x (1 + 4 + 1 + 4) coefficients
  expect_equal(nrow(cf), 30L)
  expect_equal(colnames(cf), colnames(summary(fit)$coefficients))
  expect_equal(table(s$coeftype[s$quantity == "rate"]), table(c("intercept", rep("contrast", 5), rep("interaction", 4))))
  # the intercept, a contrast and an interaction rebuild the estimate of a curve
  e <- coef(mr)
  r <- function(n) cf[paste("rate", n, sep=":"), "Estimate"]
  expect_equal(r("(Intercept)"), unname(e["rate:trt=0.1,side=left"]))
  expect_equal(r("(Intercept)") + r("trt0.5"), unname(e["rate:trt=0.5,side=left"]))
  expect_equal(r("(Intercept)") + r("trt0.5") + r("sideright") + r("trt0.5:sideright"), unname(e["rate:trt=0.5,side=right"]))
  # the standard error of a contrast is that of the difference of the two curves
  V <- vcov(mr)
  a <- c("rate:trt=0.5,side=left", "rate:trt=0.1,side=left")
  expect_equal(cf["rate:trt0.5", "Std. Error"], sqrt(V[a[1], a[1]] + V[a[2], a[2]] - 2*V[a[1], a[2]]))
  # the time of the maximum growth rate of the truncated logistic curve is b2: the same coefficients,
  # standard errors and tests as summary of the fit
  sf <- summary(fit)$coefficients
  expect_equal(unname(cf[grepl("^tmax:", rownames(cf)), ]), unname(sf[grepl("^b2:", rownames(sf)), ]), tolerance=1e-6)
  expect_equal(sub("^tmax:", "", rownames(cf)[grepl("^tmax:", rownames(cf))]), sub("^b2:", "", rownames(sf)[grepl("^b2:", rownames(sf))]))
})

test_that("the quantities have interactions also when the model has none", {
  d <- estdata()
  fa <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt + side, data=d)
  s <- summary(maxrate(fa, pinteractions=TRUE))
  ia <- s$coefficients[s$coeftype == "interaction" & s$quantity == "rate", "Estimate"]
  expect_length(ia, 4L)
  expect_true(all(ia != 0))
  # small next to the contrasts
  expect_lt(max(abs(ia)), 0.1*max(abs(s$coefficients[s$coeftype == "contrast" & s$quantity == "rate", "Estimate"])))
})

test_that("summaries of timeto and auc, numeric covariates at their medians, and given curves", {
  d <- estdata()
  d$x <- rep(c(1, 2, 4), length.out=nrow(d))
  fit <- gcTMB(Height ~ DAS, fform=list(b1 ~ trt + x, b2 ~ trt), data=d)
  st <- summary(timeto(fit, c(50, 90)))
  expect_true(st$contrasts)
  expect_equal(unique(st$quantity), c("50%", "90%"))
  expect_equal(rownames(st$coefficients)[1:2], c("50%:(Intercept)", "50%:trt0.3"))
  # the numeric covariate at its median, not its mean
  expect_equal(st$held$x, median(d$x))
  out <- capture.output(print(st))
  expect_true(any(grepl("Covariates held at: x = 2 (numeric ones at their medians)", out, fixed=TRUE)))
  expect_true(any(grepl("trt = 0.1", out, fixed=TRUE)))
  expect_equal(sum(grepl("^-{20,}$", out)), 1L)
  sa <- summary(auc(fit, from=0, to=80))
  expect_true(sa$contrasts)
  expect_equal(nrow(sa$coefficients), 5L)
  expect_equal(sa$coefficients[1, "Estimate"], unname(coef(auc(fit, from=0, to=80))[1]))
  # given curves: the estimates as they are, grouped by quantity
  sn <- summary(maxrate(fit, newdata=data.frame(trt=c("0.1", "0.8"), x=2)))
  expect_false(sn$contrasts)
  expect_equal(unique(sn$coeftype), "curve")
  expect_equal(sn$quantity, rep(c("tmax", "rate", "fraction"), each=2))
  expect_equal(unname(sn$coefficients[, "Estimate"]), unname(coef(maxrate(fit, newdata=data.frame(trt=c("0.1", "0.8"), x=2)))[c(1, 4, 2, 5, 3, 6)]))
  on <- capture.output(print(sn))
  expect_equal(sum(grepl("^-{20,}$", on)), 2L)
  expect_true(any(grepl("Unadjusted Wald tests that the estimates are zero", on, fixed=TRUE)))
  # without covariates: a row for each quantity, no lines
  s0 <- summary(maxrate(gcTMB(Height ~ DAS, data=d)))
  expect_equal(rownames(s0$coefficients), c("tmax", "rate", "fraction"))
  expect_false(any(grepl("^-{20,}$", capture.output(print(s0)))))
})

test_that("individual curves are not reparametrised, and the summary has the colours of summary.gcTMB", {
  d <- estdata()
  fr <- gcTMB(Height ~ DAS, fform=b1 ~ trt, rform=b1 ~ 1 | Plant_ID, data=d)
  sr <- summary(maxrate(fr, random=TRUE))
  expect_false(sr$contrasts)
  # z tests with random effects
  expect_equal(colnames(sr$coefficients)[3], "z value")
  old <- options(gcTMB.colour=TRUE)
  on.exit(options(old))
  s <- summary(maxrate(fr))
  oc <- capture.output(print(s))
  expect_true(all(grepl("^\033\\[33m(tmax|rate|fraction):\\(Intercept\\)", oc[grepl("(Intercept)", oc, fixed=TRUE)])))
  expect_equal(sum(grepl("^\033\\[36m(tmax|rate|fraction):trt", oc)), 12L)
  # the estimates of given curves are not coloured
  options(gcTMB.colour=TRUE)
  on <- capture.output(print(summary(maxrate(fr, newdata=data.frame(trt=c("0.1", "0.8"))))))
  expect_false(any(grepl("\033", on, fixed=TRUE)))
  options(gcTMB.colour=NULL)
  expect_false(any(grepl("\033", capture.output(print(s)), fixed=TRUE)))
})

test_that("partest of maxrate with parm names only the quantities compared", {
  d <- estdata()
  mr <- maxrate(gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=d))
  out <- capture.output(print(partest(mr, contrasts="dunnett", parm="rate")))
  expect_equal(out[1], "Differences to the reference of the maximum growth rate (rate):")
  out2 <- capture.output(print(partest(mr, contrasts="dunnett", parm=c("tmax", "fraction"))))
  # the title, wrapped to the width of the console: its lines up to the first ending with ":"
  title <- function(o) paste(o[seq_len(which(grepl(":$", o))[1])], collapse=" ")
  expect_match(title(out2), "of the time of the maximum growth rate \\(tmax\\) and the fraction of the asymptote reached at the maximum growth rate \\(fraction\\):$")
  out3 <- capture.output(print(partest(mr, contrasts="dunnett")))
  expect_match(title(out3), "the time \\(tmax\\), value \\(rate\\) and fraction of the asymptote \\(fraction\\)")
})

test_that("the printed summary of maxrate has no stars and only interactions of two covariates", {
  d <- estdata()
  d$pot <- factor(ifelse(d$Tube_ID %% 3 == 0, "a", "b"))
  fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt + side + pot, data=d)
  s <- summary(maxrate(fit, pinteractions=TRUE))
  # all the interactions in the object, which rebuild every curve: 5 x 2 x 2 = 20 per quantity
  expect_equal(nrow(s$coefficients), 3L*20L)
  expect_equal(sum(s$order == 3L), 3L*4L)
  old <- options(gcTMB.colour=FALSE)
  on.exit(options(old))
  out <- capture.output(print(s))
  expect_false(any(grepl("Signif. codes", out, fixed=TRUE)))
  expect_false(any(grepl("[*.] *$", out[grepl("^(tmax|rate|fraction):", out)])))
  # two-way interactions printed, three-way ones not, with a line that says so
  expect_true(any(grepl("^rate:trt0.3:sideright ", out)))
  expect_false(any(grepl("^rate:trt0.3:sideright:potb ", out)))
  expect_equal(sum(grepl("^(tmax|rate|fraction):", out)), 3L*16L)
  expect_true("12 interactions of three or more covariates not shown; summary(x)$coefficients has them." %in% out)
})
