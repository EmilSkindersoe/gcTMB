fabatrt <- function(){
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  d$soil <- factor(ifelse(d$Plant_ID %% 2 == 0, "Loamy", "Sandy"))
  d$geno <- factor(c("G1", "G2", "G3")[d$Plant_ID %% 3 + 1])
  d
}

test_that("partest with by compares within the groups, adjusted within each, with a note when they repeat", {
  d <- fabatrt()
  # genotype and soil on b1 without an interaction: the same differences on each soil
  f <- gcTMB(Height ~ DAS, fform=list(b1 ~ geno + soil, b2 ~ trt), data=d)
  pb <- partest(f, parm="b1", by="soil", adjust="none")
  expect_equal(rownames(pb), paste(rep(c("soil=Loamy", "soil=Sandy"), each=2), ": geno=G", c(2, 3), " - geno=G1", sep=""))
  expect_equal(pb$Estimate[1:2], pb$Estimate[3:4])
  expect_equal(pb$Estimate[1:2], unname(coef(f)[c("b1:genoG2", "b1:genoG3")]))
  expect_true(attr(pb, "repeated"))
  out <- capture.output(print(pb))
  expect_true(all(c("soil = Loamy:", "soil = Sandy:") %in% out))
  expect_true(any(grepl("are the same in every group of soil", out)))
  # the same as the comparisons of the rows of one soil
  p1 <- partest(f, newdata=data.frame(geno=levels(d$geno), soil="Sandy", trt="0.1"), parm="b1", adjust="none")
  expect_equal(pb$Std.Error[3:4], p1$Std.Error)
  # with an interaction: other differences on each soil, the adjustment within each soil
  f2 <- gcTMB(Height ~ DAS, fform=b1 ~ geno*soil, data=d)
  p2 <- partest(f2, parm="b1", by="soil", contrasts="tukey")
  expect_false(attr(p2, "repeated"))
  expect_false(any(grepl("same in every group", capture.output(print(p2)))))
  expect_equal(nrow(p2), 6)
  loamy <- partest(f2, newdata=data.frame(geno=levels(d$geno), soil="Loamy"), parm="b1", contrasts="tukey")
  expect_equal(p2$p.value[1:3], loamy$p.value)
  expect_equal(unname(attr(p2, "critical")[1]), attr(loamy, "critical"))
  expect_true(any(grepl("3 tests per group", capture.output(print(p2)))))
  # groups in LaTeX
  tl <- toLatex(p2)
  expect_true("\\multicolumn{7}{l}{\\textit{soil = Sandy}} \\\\" %in% tl)
  expect_error(partest(f2, parm="b1", by="trt"), "by and average must be among the covariates of fform")
  expect_error(partest(f2, parm="b1", by=c("geno", "soil")), "nothing to compare")
})

test_that("partest with average compares marginal means, with equal weights", {
  d <- fabatrt()
  # genotype and soil: one mean per genotype, over the two soils
  f1 <- gcTMB(Height ~ DAS, fform=b1 ~ geno + soil, data=d)
  cf <- coef(f1)
  V <- vcov(f1)
  p <- partest(f1, parm="b1", average="soil", adjust="none")
  m <- attr(p, "means")
  # the mean of the first genotype over the two soils: intercept + soil/2
  expect_equal(m$mean[1], unname(cf["b1:(Intercept)"] + cf["b1:soilSandy"]/2))
  expect_equal(m$curve, paste("geno=", levels(d$geno), sep=""))
  w <- setNames(numeric(length(cf)), names(cf)); w[c("b1:(Intercept)", "b1:soilSandy")] <- c(1, 0.5)
  expect_equal(m$SE[1], sqrt(drop(w %*% V[names(cf), names(cf)] %*% w)))
  # the differences of the means; in an additive model the same as without averaging
  expect_equal(p$Estimate, unname(cf[c("b1:genoG2", "b1:genoG3")]))
  out <- capture.output(print(p))
  expect_match(out[1], "^Marginal means of b1 \\(asymptote\\), averaged over soil with equal weights")
  expect_true(any(grepl("Differences to the reference of b1", out)))
  # several covariates, and with by; the treatments not averaged over stay as curves
  f <- gcTMB(Height ~ DAS, fform=b1 ~ geno + soil + trt, data=d)
  cf <- coef(f)
  expect_equal(nrow(attr(partest(f, parm="b1", average="soil", adjust="none"), "means")), 3*5)
  p2 <- partest(f, parm="b1", average=c("soil", "trt"), adjust="none")
  expect_equal(attr(p2, "means")$mean[1], unname(cf["b1:(Intercept)"] + cf["b1:soilSandy"]/2 +
                                                     mean(c(0, cf[paste("b1:trt", levels(d$trt)[-1], sep="")]))))
  pb <- partest(f, parm="b1", average="trt", by="soil", adjust="none")
  expect_equal(nrow(pb), 4)
  expect_error(partest(f, parm="b1", average="nothere"), "must be among the covariates")
  # timeto and maxrate: the estimates averaged, with covariance A V A'
  mr <- maxrate(f)
  pm <- partest(mr, parm="rate", average=c("soil", "trt"), adjust="none")
  mm <- attr(pm, "means")
  r <- coef(mr)[grep("^rate:geno=G1,", names(coef(mr)))]
  expect_equal(mm$mean[1], mean(r))
  ids <- match(names(r), names(coef(mr)))
  expect_equal(mm$SE[1], sqrt(sum(vcov(mr)[ids, ids]))/length(ids))
  expect_equal(nrow(pm), 2)
})

test_that("partest compares several parameters, each in a part of the table", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=list(b1 ~ geno + soil, b2 ~ trt), data=d, link=c(b1="log"))
  p1 <- partest(f, parm="b1")
  p2 <- partest(f, parm="b2")
  pa <- partest(f, parm=NULL)
  expect_equal(partest(f, parm=c("b1", "b2")), pa)
  expect_equal(nrow(pa), nrow(p1) + nrow(p2))
  expect_equal(pa$Estimate, c(p1$Estimate, p2$Estimate))
  expect_equal(pa$p.value, c(p1$p.value, p2$p.value))
  expect_equal(rownames(pa), c(paste("b1:", rownames(p1)), paste("b2:", rownames(p2))))
  # b1 on the log scale has ratios, b2 not
  expect_equal(pa$ratio, c(p1$ratio, rep(NA, nrow(p2))))
  out <- capture.output(print(pa))
  expect_true(all(c("b1 (asymptote):", "b2 (location in time):") %in% out))
  expect_true(grepl("per parameter", paste(out, collapse=" ")))
  expect_true(any(grepl("For the parameters with the log link", out)))
  # with by: a part for each parameter and group
  pb <- partest(f, parm=NULL, by="soil", adjust="none")
  expect_true("b1 (asymptote), soil = Loamy:" %in% capture.output(print(pb)))
  expect_true(any(grepl("on b1 and b2 are the same in every group of soil", capture.output(print(pb)))))
  # the default is still b1 only
  expect_equal(partest(f), p1)
  expect_error(partest(f, parm=c("b1", "b7")), "parm must be among")
  expect_error(partest(f, parm=c("b1", "b3")), "has no covariates")
})

test_that("parm of partest takes parameters or levels, not weights of coefficients", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b1 ~ geno + soil + trt, data=d)
  expect_error(partest(f, parm=c("b1:soilSandy"=1, "b1:genoG2"=-1)), "parm must be among")
  expect_error(partest(f, parm=c("b1:soilSandy"=1)), "parm must be one of")
  # numbers in parm of a timeto object are its levels: by default the main effects of the 3 genotypes,
  # 2 soils and 5 treatments, each level against the first
  tt <- timeto(f, c(50, 90))
  expect_equal(nrow(partest(tt, parm=90)), 2 + 1 + 4)
  # with pinteractions=TRUE, the 3 x 2 x 5 curves, each against the first, and the two-way interactions
  ti <- timeto(f, c(50, 90), pinteractions=TRUE)
  expect_equal(nrow(partest(ti, parm=90)), 3*2*5 - 1 + 2*1 + 2*4 + 1*4)
})

test_that("partest of timeto and maxrate takes the curves in newdata, with the settings of the object", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=list(b1 ~ geno + soil, b2 ~ trt), data=d)
  nd <- data.frame(geno=c("G1", "G2", "G3"), soil="Sandy", trt="0.5")
  # the same as computing the times for newdata first
  tt <- timeto(f, c(50, 90), type="relative")
  expect_equal(tt$levels, c(50, 90))
  expect_equal(partest(tt, newdata=nd, adjust="none"), partest(timeto(f, c(50, 90), newdata=nd), adjust="none"))
  ta <- timeto(f, 60, type="absolute")
  expect_equal(partest(ta, newdata=nd, adjust="none"), partest(timeto(f, 60, newdata=nd, type="absolute"), adjust="none"))
  mr <- maxrate(f)
  pm <- partest(mr, newdata=nd, parm="rate", ratio=TRUE, adjust="none")
  expect_equal(pm, partest(maxrate(f, newdata=nd), parm="rate", ratio=TRUE, adjust="none"))
  expect_equal(nrow(pm), 2)
  # with by: the curves of newdata, grouped
  nd2 <- expand.grid(geno=c("G1", "G2"), soil=c("Loamy", "Sandy"), trt="0.5", stringsAsFactors=FALSE)
  expect_equal(nrow(partest(mr, newdata=nd2, parm="tmax", by="soil")), 2)
})

test_that("partest with by on timeto and maxrate, within each level or quantity", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=list(b1 ~ geno + soil, b2 ~ trt), data=d)
  mr <- maxrate(f)
  expect_equal(nrow(mr$curvedata), length(coef(mr)))
  pm <- partest(mr, parm="rate", by=c("soil", "trt"), adjust="none")
  expect_equal(nrow(pm), 2*5*2)
  expect_equal(rownames(pm)[1], "rate,soil=Loamy,trt=0.1: geno=G2 - geno=G1")
  cf <- coef(mr)
  nm <- function(g) paste("rate:geno=", g, ",soil=Loamy,trt=0.1", sep="")
  expect_equal(pm$Estimate[1], unname(cf[nm("G2")] - cf[nm("G1")]))
  expect_true("quantity = rate, soil = Loamy, trt = 0.1:" %in% capture.output(print(pm, n=Inf)))
  tt <- timeto(f, c(50, 90))
  pt <- partest(tt, by="geno", adjust="none")
  # each curve against the first of its group, soil Loamy and trt 0.1
  expect_equal(rownames(pt)[1], "50%,geno=G1: soil=Sandy,trt=0.1 - soil=Loamy,trt=0.1")
  # curves given as matrices have no covariates
  f0 <- gcTMB(Height ~ DAS, data=d)
  expect_error(partest(maxrate(f0, curves=list(a=diag(5), b=diag(5))), by="soil"), "by needs the covariates")
})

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
  expect_equal(rownames(pt)[1], "50%: trt=0.3 - trt=0.1")
  cf <- coef(tt)
  V <- vcov(tt)
  # later minus earlier
  expect_equal(pt$Estimate[1], unname(cf[2] - cf[1]))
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

test_that("partest of timeto and maxrate leaves out the variance of new groups", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b2 ~ trt, rform=b2 ~ 1 | Plant_ID, data=d)
  pr <- partest(timeto(f, 50, random=TRUE), adjust="none")
  p0 <- partest(timeto(f, 50, random=FALSE), adjust="none")
  expect_equal(pr$Std.Error, p0$Std.Error, tolerance=1e-10)
  expect_equal(pr$Estimate, p0$Estimate)
  # the times of new groups have the larger standard errors of the random effects of b2
  expect_true(all(sqrt(diag(vcov(timeto(f, 50, random=TRUE)))) > sqrt(diag(vcov(timeto(f, 50, random=FALSE))))))
  # the default is the population curves, with their precision
  expect_equal(vcov(timeto(f, 50)), vcov(timeto(f, 50, random=FALSE)))
  # the same for maxrate: new curves with a larger standard error, compared without it
  expect_true(all(sqrt(diag(vcov(maxrate(f, random=TRUE)))) >= sqrt(diag(vcov(maxrate(f))))))
  expect_equal(partest(maxrate(f, random=TRUE), adjust="none")$Std.Error, partest(maxrate(f), adjust="none")$Std.Error, tolerance=1e-10)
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
  expect_true(any(grepl("^ contrast +estimate +SE +t.ratio +lower.CL +upper.CL +p.value$", out)))
  expect_true(any(grepl("^ trt=0.3 - trt=0.1 ", out)))
  expect_true(any(grepl("single-step \\(Dunnett\\) method for 4 tests per level", out)))
  # ratios: the ratio and its limits
  out <- capture.output(print(partest(maxrate(f), parm="rate", ratio=TRUE)))
  expect_true(any(grepl("t.ratio +ratio +lower.CL +upper.CL +p.value$", out)))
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
  # the p-value in the last column, as printed
  expect_true(any(grepl("& Lower & Upper & $p$ \\\\", tl, fixed=TRUE)))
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

test_that("contrasts = \"rest\" compares the reference with the mean of the other curves", {
  d <- fabatrt()
  f <- gcTMB(Height ~ DAS, fform=b1 ~ geno * soil + trt, data=d)
  # the genotypes averaged over the soils and treatments: the third against the mean of the other two
  pr <- partest(f, average=c("soil", "trt"), contrasts="rest", ref=3, adjust="none")
  pd <- partest(f, average=c("soil", "trt"), ref=3, adjust="none")
  expect_equal(nrow(pr), 1)
  expect_match(rownames(pr), "G3 - rest$")
  # minus the mean of the Dunnett differences (other - reference)
  expect_equal(pr$Estimate, -mean(pd$Estimate))
  out <- capture.output(print(pr))
  # after the table of the marginal means
  expect_true(any(grepl("^Differences of the reference from the mean of the other curves", out)))
  expect_true(any(grepl("rest: the mean of the other curves, with equal weights", out)))
  # within each soil: one comparison per group
  pb <- partest(f, average="trt", by="soil", contrasts="rest", ref=3, adjust="none")
  expect_equal(nrow(pb), 2)
  # the estimate and its standard error from the estimates and their covariance: the areas, which
  # depend on b1 and so on the genotype (the times to 50% of the asymptote do not, in this model)
  nd <- data.frame(geno=c("G1", "G2", "G3"), soil="Loamy", trt="0.1")
  au <- auc(f, newdata=nd)
  pa <- partest(au, contrasts="rest", ref=1, adjust="none")
  w <- c(1, -0.5, -0.5)
  expect_gt(abs(pa$Estimate), 0)
  expect_equal(pa$Estimate, sum(w*coef(au)))
  expect_equal(pa$Std.Error, sqrt(drop(t(w) %*% vcov(au) %*% w)))
  # ratio = TRUE: the ratio to the geometric mean of the others
  par <- partest(au, contrasts="rest", ref=1, ratio=TRUE, adjust="none")
  expect_equal(par$ratio, unname(coef(au)[1]/sqrt(coef(au)[2]*coef(au)[3])))
  # by name; maxrate and timeto objects
  expect_equal(partest(au, contrasts="rest", ref="geno=G1,soil=Loamy,trt=0.1", adjust="none")$Estimate, pa$Estimate)
  expect_equal(nrow(partest(maxrate(f, newdata=nd), parm="rate", contrasts="rest", ref=2)), 1)
  tt <- timeto(f, 50, newdata=nd)
  expect_equal(nrow(partest(tt, contrasts="rest", ref=1)), 1)
  expect_error(partest(tt, contrasts="rest", ref=4), "ref must be the position or the name")
  # without ref: the first curve
  expect_equal(partest(au, contrasts="rest", adjust="none")$Estimate, pa$Estimate)
})
