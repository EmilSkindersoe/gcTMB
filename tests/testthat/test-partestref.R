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
  expect_true(any(grepl("^Reference: trt=0.5, side=right \\(estimate [0-9.]+, 95% CI [0-9.]+ to [0-9.]+\\)$", out)))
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
  expect_warning(prr <- partest(fit, parm="b1", contrasts="rest", ref=c(2, 1)), "mean of the other")
  orr <- capture.output(print(prr))
  expect_true("Reference: trt=0.3, side=left" %in% orr)
  expect_true(any(grepl("^ 0\\.3,left - rest", orr)))
  # a single covariate: the contrasts as they are, and the reference
  fs <- gcTMB(Height ~ DAS, fform=b1 ~ factor(Treatment), data=FabaHeights25)
  os <- capture.output(print(partest(fs, parm="b1")))
  expect_true(any(grepl("^Reference: Treatment=0.1 \\(estimate ", os)))
  expect_true(any(grepl("Treatment=0.3 - Treatment=0.1", os, fixed=TRUE)))
  # by: each group names its reference
  ob <- capture.output(print(partest(fit, parm="b1", by="side")))
  expect_equal(sum(grepl("^Reference: trt=0.1 \\(estimate ", ob)), 2L)
  # LaTeX: the covariates head the column, and the reference is in the notes
  tl <- toLatex(partest(fit, parm="b1"))
  expect_true(any(grepl("^trt,side & Estimate", tl)))
  expect_true(any(grepl("Reference: trt=0.1, side=left (estimate ", tl, fixed=TRUE)))
})

test_that("with Dunnett's contrasts the reference line gives the estimate of the reference curve, not tested", {
  fit <- reffit()
  pt <- partest(fit, parm="b1")
  out <- capture.output(print(pt, n=Inf))
  # the estimate and unadjusted limits of b1 of the reference curve, the population curve of trt=0.1, side=left
  cv <- attr(pt, "curves")
  e <- cv$estimate[cv$ref]
  z <- qt(0.975, attr(pt, "rdf"))
  lim <- e + c(-1, 1)*z*cv$se[cv$ref]
  expect_equal(e, unname(fixef(fit)["b1:(Intercept)"]), tolerance=1e-8)
  expect_true(paste("Reference: trt=0.1, side=left (estimate ", format(signif(e, 4)), ", 95% CI ", format(signif(lim[1], 4)),
                    " to ", format(signif(lim[2], 4)), ")", sep="") %in% out)
  # not a comparison: 9 curves against the reference, adjusted for 9
  expect_equal(nrow(pt), 9L)
  expect_true(any(grepl("method for 9 tests", out, fixed=TRUE)))
  # on the scale of the response with a log link: the exponentiated estimate and limits
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  fl <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=d, link=c(b1="log"))
  pl <- partest(fl, parm="b1")
  ol <- capture.output(print(pl))
  cl <- attr(pl, "curves")
  el <- exp(cl$estimate[cl$ref] + c(0, -1, 1)*qt(0.975, attr(pl, "rdf"))*cl$se[cl$ref])
  expect_true(paste("Reference: trt=0.1 (estimate ", format(signif(el[1], 4)), ", 95% CI ", format(signif(el[2], 4)),
                    " to ", format(signif(el[3], 4)), ")", sep="") %in% ol)
  # the summary gives the curves compared on the same scale, without the standard error of the log scale
  sl <- summary(pl)
  expect_equal(sl$curves$response, exp(cl$estimate), tolerance=1e-10)
  expect_equal(sl$curves$response.lower[cl$ref], el[2], tolerance=1e-10)
  expect_equal(sl$curves$response.upper[cl$ref], el[3], tolerance=1e-10)
  os <- capture.output(print(sl))
  expect_true(any(grepl("on the scale of the response from the log scale", os, fixed=TRUE)))
  hdr <- os[grep("^Curves compared", os) + 1]
  expect_false(grepl("Std. Error", hdr, fixed=TRUE))
  refrow <- os[startsWith(os, "trt=0.1 (reference)")]
  expect_length(refrow, 1L)
  expect_equal(as.numeric(strsplit(trimws(sub("trt=0.1 (reference)", "", refrow, fixed=TRUE)), " +")[[1]][1]), el[1], tolerance=1e-3)
  # with the identity link the table keeps the standard error
  oi <- capture.output(print(summary(pt)))
  expect_true(grepl("Std. Error", oi[grep("^Curves compared", oi)[1] + 1], fixed=TRUE))
  # Tukey's contrasts and rest get no estimate of a reference
  expect_false(any(grepl("(estimate ", capture.output(print(partest(fit, parm="b1", contrasts="tukey"))), fixed=TRUE)))
  expect_warning(prr <- partest(fit, parm="b1", contrasts="rest"), "mean of the other")
  expect_false(any(grepl("(estimate ", capture.output(print(prr)), fixed=TRUE)))
  # maxrate: the reference estimate on its own scale, also with ratios
  mr <- maxrate(gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=d))
  om <- capture.output(print(partest(mr, parm="rate", ratio=TRUE)))
  expect_true(any(grepl(paste("^Reference: trt=0.1 \\(estimate ", format(signif(coef(mr)[["rate:trt=0.1"]], 4)), ",", sep=""), om)))
})
