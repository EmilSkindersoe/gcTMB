# summary of partest: the curves compared, unadjusted and adjusted p-values, and the confidence limits
# with the critical value of each family, as summary and confint of multcomp

test_that("summary of partest reports the curves, both p-values and the family of each comparison", {
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=d)
  pt <- partest(fit, parm="b1")
  s <- summary(pt)
  expect_s3_class(s, "summary.partestTMB")
  cf <- s$coefficients
  expect_equal(colnames(cf), c("Estimate", "Std. Error", "t value", "p.unadjusted", "p.adjusted", "lower", "upper"))
  expect_equal(unname(cf[, "Estimate"]), pt$Estimate)
  expect_equal(unname(cf[, "p.adjusted"]), pt$p.value)
  expect_equal(unname(cf[, "p.unadjusted"]), 2*pt(-abs(pt[[3]]), fit$rdf))
  expect_true(all(cf[, "p.unadjusted"] <= cf[, "p.adjusted"]))
  # the curves compared: the estimates of b1 of each treatment, the reference marked
  cv <- s$curves
  expect_equal(nrow(cv), 5L)
  expect_equal(cv$ref, c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(cv$estimate[2] - cv$estimate[1], pt$Estimate[1])
  b <- coef(fit)
  expect_equal(cv$estimate[1], unname(b["b1:(Intercept)"]))
  expect_equal(cv$se[1], unname(sqrt(vcov(fit)["b1:(Intercept)", "b1:(Intercept)"])))
  # the family: the reference, the number of comparisons and the critical value of the intervals
  expect_equal(s$families$reference, "trt=0.1")
  expect_equal(s$families$comparisons, 4L)
  expect_equal(s$families$critical, attr(pt, "critical"))
  expect_equal(unname(cf[, "upper"] - cf[, "Estimate"]), attr(pt, "critical")*pt$Std.Error)
  expect_equal(s$call, fit$call)
  out <- capture.output(print(s))
  expect_true(any(grepl("Simultaneous Tests for General Linear Hypotheses", out, fixed=TRUE)))
  expect_true(any(grepl("^Fit: gcTMB\\(", out)))
  expect_true("Reference: trt=0.1" %in% out)
  expect_true(any(grepl("^trt=0.1 \\(reference\\)", out)))
  expect_true(any(grepl("Unadj. p Pr(>|t|)", out, fixed=TRUE)))
  expect_true("Quantile = 2.469" %in% out || any(grepl("^Quantile = 2\\.4[67]", out)))
  expect_true(any(grepl("95% family-wise confidence level, 4 comparisons", out, fixed=TRUE)))
  expect_false(any(grepl("\033", out, fixed=TRUE)))
})

test_that("summary of partest with Tukey's contrasts, by, other adjustments, ratios and several parameters", {
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  d$side <- factor(ifelse(d$Tube_ID %% 2 == 0, "left", "right"))
  f2 <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt * side, data=d)
  s <- summary(partest(f2, parm="b1", contrasts="tukey", by="side", adjust="holm"))
  expect_equal(nrow(s$families), 2L)
  expect_true(all(is.na(s$families$reference)))
  expect_equal(nrow(s$curves), 10L)
  expect_false(any(s$curves$ref))
  # later minus earlier
  expect_equal(s$labels[1], "trt=0.3 - trt=0.1")
  i <- s$family == s$families$family[1]
  expect_equal(unname(s$coefficients[i, "p.adjusted"]), unname(p.adjust(s$coefficients[i, "p.unadjusted"], "holm")))
  out <- capture.output(print(s))
  expect_true(any(grepl("Confidence Intervals (unadjusted)", out, fixed=TRUE)))
  expect_false(any(grepl("^Quantile", out)))
  expect_equal(sum(out %in% c("side = left:", "side = right:")), 2L)
  # ratios of maxrate: the curves on their own scale, the differences on the log scale
  fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=d)
  mr <- maxrate(fit)
  sr <- summary(partest(mr, parm="rate", ratio=TRUE))
  expect_true(sr$ratio)
  expect_equal(sr$curves$estimate, unname(coef(mr)[grepl("^rate:", names(coef(mr)))]))
  expect_true(all(c("ratio", "ratio.lower", "ratio.upper") %in% colnames(sr$coefficients)))
  expect_true(any(grepl("log ratios", capture.output(print(sr)), fixed=TRUE)))
  # several parameters: a family for each
  s2 <- summary(partest(fit, parm=c("b1", "b2")))
  expect_equal(s2$families$family, c("b1", "b2"))
  expect_equal(nrow(s2$curves), 10L)
  expect_equal(unique(s2$curves$family), c("b1", "b2"))
  # a full line between the families, as between the parameters of summary.gcTMB
  o2 <- capture.output(print(s2))
  ln <- grep("^-+$", o2)
  expect_equal(length(ln), 1L)
  expect_true(ln > grep("^b1", o2)[1] && ln < grep("^b2", o2)[1])
  expect_equal(nchar(o2[ln]), max(nchar(o2[grep("^b1", o2)[1]:length(o2)])))
  # rest
  s3 <- summary(partest(fit, parm="b1", contrasts="rest", ref=3))
  expect_equal(s3$families$reference, "trt=0.5")
  expect_equal(which(s3$curves$ref), 3L)
  # colours: the comparisons cyan, the reference yellow
  old <- options(gcTMB.colour=TRUE)
  on.exit(options(old))
  oc <- capture.output(print(summary(partest(fit, parm="b1"))))
  expect_true(any(grepl("^\033\\[33mtrt=0.1 \\(reference\\)", oc)))
  expect_equal(sum(grepl("^\033\\[36mtrt=0\\.[3568] - trt=0\\.1", oc)), 4L)
})
