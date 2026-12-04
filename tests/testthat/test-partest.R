fabatrt <- function(){
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  d$soil <- factor(ifelse(d$Plant_ID %% 2 == 0, "Loamy", "Sandy"))
  d
}

test_that("partest without newdata compares the levels of the covariates of parm", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=list(b1 ~ trt, b2 ~ soil), data=d)
  # the curves of b1 vary by trt only, those of b2 by soil only
  p1 <- partest(f, parm="b1")
  expect_equal(p1, partest(f, newdata=data.frame(trt=levels(d$trt), soil="Loamy"), parm="b1"), ignore_attr="row.names")
  expect_equal(rownames(p1), paste("trt=", levels(d$trt)[-1], " - trt=0.1", sep=""))
  p2 <- partest(f, parm="b2")
  expect_equal(rownames(p2), "soil=Sandy - soil=Loamy")
  expect_error(partest(f, parm="b3"), "no covariates in fform")
  expect_s3_class(p1, "partestTMB")
  expect_warning(partest(f, parm="b1", foo=1), "not used")
})

test_that("partest compares the times of timeto within each level", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=d)
  tt <- timeto(f, level=c(50, 90))
  pt <- partest(tt, contrasts="tukey", adjust="none")
  expect_equal(nrow(pt), 2*choose(5, 2))
  expect_equal(unique(attr(pt, "by")), c("50%", "90%"))
  expect_equal(rownames(pt)[1], "50%: trt=0.1 - trt=0.3")
  cf <- coef(tt)
  V <- vcov(tt)
  expect_equal(pt$Estimate[1], unname(cf[1] - cf[2]))
  expect_equal(pt$Std.Error[1], sqrt(V[1, 1] + V[2, 2] - 2*V[1, 2]))
  expect_equal(pt$p.value[1], 2*pt(-abs(pt$Estimate[1]/pt$Std.Error[1]), f$rdf))
  # one level, by number or name, with the single-step adjustment per level
  p90 <- partest(tt, parm=90)
  expect_equal(p90, partest(tt, parm="90%"))
  expect_equal(nrow(p90), 4)
  expect_equal(unname(attr(partest(tt), "critical")[2]), unname(attr(p90, "critical")), tolerance=1e-12)
  expect_error(partest(tt, parm=70), "parm must be among")
  # a single curve has nothing to compare
  expect_error(partest(timeto(gcTMB(Height ~ DAS, data=d))), "single curve")
})

test_that("partest of timeto leaves out the variance of new groups and of the residual", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b2 ~ trt, rform=b2 ~ 1 | Plant_ID, data=d)
  pr <- partest(timeto(f, 50), adjust="none")
  p0 <- partest(timeto(f, 50, random=FALSE), adjust="none")
  expect_equal(pr$Std.Error, p0$Std.Error, tolerance=1e-10)
  expect_equal(pr$Estimate, p0$Estimate)
  # the times of new groups have the larger standard errors of the random effects of b2
  expect_true(all(sqrt(diag(vcov(timeto(f, 50)))) > sqrt(diag(vcov(timeto(f, 50, random=FALSE))))))
  pres <- partest(timeto(f, 50, residual=TRUE, random=FALSE), adjust="none")
  expect_equal(pres$Std.Error, p0$Std.Error, tolerance=1e-10)
})

test_that("partest compares the quantities of maxrate, as ratios with ratio=TRUE", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=d)
  mr <- maxrate(f)
  pm <- partest(mr, adjust="none")
  expect_equal(unique(attr(pm, "by")), c("tmax", "rate", "fraction"))
  expect_equal(nrow(pm), 3*4)
  cf <- coef(mr)
  expect_equal(pm["rate: trt=0.3 - trt=0.1", "Estimate"], unname(cf["rate:trt=0.3"] - cf["rate:trt=0.1"]))
  pr <- partest(mr, parm="rate", ratio=TRUE, adjust="none")
  expect_equal(pr$Estimate, log(cf[paste("rate:trt=", levels(d$trt)[-1], sep="")]) - log(cf[["rate:trt=0.1"]]), ignore_attr=TRUE)
  expect_equal(pr$ratio, exp(pr$Estimate))
  expect_equal(pr$ratio.lower, exp(pr$lower))
  # the delta method on the log scale
  V <- vcov(mr)[c("rate:trt=0.3", "rate:trt=0.1"), c("rate:trt=0.3", "rate:trt=0.1")]
  g <- c(1/cf[["rate:trt=0.3"]], -1/cf[["rate:trt=0.1"]])
  expect_equal(pr$Std.Error[1], sqrt(drop(g %*% V %*% g)))
  # the reference by name
  expect_equal(rownames(partest(mr, parm="rate", ref="trt=0.5"))[1], "rate: trt=0.1 - trt=0.5")
})

test_that("print of partest is a table for each level, with the footnotes", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=d)
  out <- capture.output(print(partest(timeto(f, level=c(50, 90)))))
  expect_true("level = 50%:" %in% out)
  expect_true("level = 90%:" %in% out)
  expect_true(any(grepl("^ contrast +estimate +SE +t.ratio +p.value +lower.CL +upper.CL$", out)))
  expect_true(any(grepl("^ trt=0.3 - trt=0.1 ", out)))
  expect_true(any(grepl("single-step \\(Dunnett\\) method for 4 tests per level", out)))
  # ratios: the ratio and its limits
  out <- capture.output(print(partest(maxrate(f), parm="rate", ratio=TRUE)))
  expect_true(any(grepl("p.value +ratio +lower.CL +upper.CL$", out)))
  expect_true(any(grepl("log ratios", out)))
})

test_that("toLatex writes the table of partest, sideways when it is wider than the text", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=d)
  pt <- partest(timeto(f, level=c(50, 90)))
  tl <- toLatex(pt, caption="Times.", label="tab:t")
  expect_s3_class(tl, "Latex")
  expect_true("\\begin{table}[htbp]" %in% tl)
  expect_true("\\caption{Times.}" %in% tl)
  expect_true("\\label{tab:t}" %in% tl)
  expect_true("\\multicolumn{7}{l}{\\textit{level = 50\\%}} \\\\" %in% tl)
  expect_true(any(grepl("^trt=0.3 \\$-\\$ trt=0.1 & ", tl)))
  expect_equal(sum(tl == "\\midrule"), 2)
  # the ratios make it wider than the 345 pt of the article class
  pr <- partest(maxrate(f), parm="rate", ratio=TRUE)
  expect_true("\\begin{sidewaystable}" %in% toLatex(pr))
  expect_true("\\begin{table}[htbp]" %in% toLatex(pr, textwidth=500))
  expect_true("\\begin{table}[htbp]" %in% toLatex(pr, sideways=FALSE))
  expect_true(any(grepl("rotating", toLatex(pr))))
  # the same from print, with the arguments of toLatex
  expect_equal(capture.output(print(pt, latex=TRUE, caption="Times.", label="tab:t")), capture.output(print(tl)))
  expect_warning(print(pt, caption="x"), "not used")
  # to a file
  tf <- tempfile(fileext=".tex")
  toLatex(pt, file=tf)
  expect_equal(readLines(tf), unclass(toLatex(pt)))
})
