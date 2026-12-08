# partest: the reference by a level of each covariate, compact labels with several covariates, and the
# reference named above the comparisons

reffit <- function(){
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  d$side <- factor(ifelse(d$Tube_ID %% 2 == 0, "left", "right"))
  gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt * side, data=d)
}

test_that("ref can give the reference level of each covariate", {
  fit <- reffit()
  p0 <- partest(fit, parm="b1", ref="trt=0.5,side=right")
  # by level, unnamed in the order of the covariates, named, by position, or mixed in a list
  for (r in list(c("0.5", "right"), c(side="right", trt="0.5"), c(3, 2), list(trt="0.5", side=2))){
    p <- partest(fit, parm="b1", ref=r)
    expect_equal(as.data.frame(p), as.data.frame(p0))
  }
  expect_true(all(grepl(" - trt=0.5,side=right$", rownames(p0))))
  expect_error(partest(fit, parm="b1", ref=c("0.5", "middle")), "the reference of side must be one of its levels \\(left, right\\)")
  expect_error(partest(fit, parm="b1", ref=c(trt="0.5")), "ref needs the reference level of side")
  expect_error(partest(fit, parm="b1", ref=c(trt="0.5", soil="x")), "not those of the curves: soil")
  expect_error(partest(fit, parm="b1", ref=c("0.5", "right", "x")), "an entry for each covariate of the curves \\(trt, side\\)")
  # within the groups of by, the covariates of by can be left out
  pb <- partest(fit, parm="b1", by="side", ref=c(trt="0.8"))
  expect_true(all(grepl("trt=0.8$", rownames(pb))))
  expect_equal(as.data.frame(pb), as.data.frame(partest(fit, parm="b1", by="side", ref=c(trt=5, side=1))))
  # a single position or name is still a curve
  expect_equal(as.data.frame(partest(fit, parm="b1", ref=2)), as.data.frame(partest(fit, parm="b1", ref="trt=0.3,side=left")))
})

test_that("the printed table names the reference and shows only the curves compared with several covariates", {
  fit <- reffit()
  out <- capture.output(print(partest(fit, parm="b1", ref=c("0.5", "right")), n=Inf))
  expect_true("Reference: trt=0.5, side=right" %in% out)
  expect_true(any(grepl("^ trt,side +estimate", out)))
  expect_true(any(grepl("^ 0\\.1,left +-?[0-9]", out)))
  expect_false(any(grepl(" - ", out[grepl("^ 0\\.", out)], fixed=TRUE)))
  # the result keeps the full names
  expect_true(all(grepl(" - ", rownames(partest(fit, parm="b1")), fixed=TRUE)))
  # pairs: the values of both curves
  ot <- capture.output(print(partest(fit, parm="b1", contrasts="tukey"), n=2))
  # later minus earlier
  expect_true(any(grepl("^ 0\\.3,left - 0\\.1,left", ot)))
  expect_false(any(grepl("^Reference", ot)))
  # rest
  orr <- capture.output(print(partest(fit, parm="b1", contrasts="rest", ref=c(2, 1))))
  expect_true("Reference: trt=0.3, side=left" %in% orr)
  expect_true(any(grepl("^ 0\\.3,left - rest", orr)))
  # a single covariate: the contrasts as they are, and the reference
  fs <- gcTMB(Height ~ DAS, fform=b1 ~ factor(Treatment), data=FabaHeights25)
  os <- capture.output(print(partest(fs, parm="b1")))
  expect_true("Reference: Treatment=0.1" %in% os)
  expect_true(any(grepl("Treatment=0.3 - Treatment=0.1", os, fixed=TRUE)))
  # by: each group names its reference
  ob <- capture.output(print(partest(fit, parm="b1", by="side")))
  expect_equal(sum(ob == "Reference: trt=0.1"), 2L)
  # LaTeX: the covariates head the column, and the reference is in the notes
  tl <- toLatex(partest(fit, parm="b1"))
  expect_true(any(grepl("^trt,side & Estimate", tl)))
  expect_true(any(grepl("Reference: trt=0.1, side=left.", tl, fixed=TRUE)))
})
