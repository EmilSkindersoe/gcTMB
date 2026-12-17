skip_if_not_installed("emmeans")

fitemm <- gcTMB(Height ~ DAS, data=FabaHeights26, model="logistic", fform=list(b1 ~ Genotype + Soil, b2 ~ Genotype), verbose=FALSE)

test_that("the marginal means of emmeans are those of partest with average", {
  emm <- summary(emmeans::emmeans(fitemm, ~ Genotype, parm="b1"))
  m <- attr(partest(fitemm, parm="b1", contrasts="tukey", average="Soil", nsim=1e3), "means")
  expect_equal(paste0("Genotype=", emm$Genotype), m$curve)
  expect_equal(emm$emmean, m$mean, tolerance=1e-8)
  expect_equal(emm$SE, m$SE, tolerance=1e-8)
  expect_equal(emm$df, rep(fitemm$rdf, 4))
})

test_that("pairs() of emmeans are the tukey contrasts of partest, with the reversed sign", {
  pr <- summary(pairs(emmeans::emmeans(fitemm, ~ Genotype, parm="b1"), adjust="none"))
  pt <- partest(fitemm, parm="b1", contrasts="tukey", average="Soil", adjust="none")
  # partest gives "B - A" where emmeans gives "A - B"
  lab <- vapply(strsplit(sub("^Genotype=", "", rownames(pt)), " - Genotype="), function(s) paste(s[2], "-", s[1]), "")
  i <- match(lab, as.character(pr$contrast))
  expect_false(anyNA(i))
  expect_equal(pr$estimate[i], -pt$Estimate, tolerance=1e-8)
  expect_equal(pr$SE[i], pt$Std.Error, tolerance=1e-8)
  expect_equal(pr$p.value[i], pt$p.value, tolerance=1e-6)
})

test_that("the del.eff contrast of emmeans is contrasts=\"rest\" of partest", {
  de <- summary(emmeans::contrast(emmeans::emmeans(fitemm, ~ Genotype, parm="b1"), "del.eff", adjust="none"))
  for (r in 1:4){
    pr <- partest(fitemm, parm="b1", contrasts="rest", average="Soil", ref=r, nsim=1e3)
    expect_equal(de$estimate[r], pr$Estimate, tolerance=1e-8)
    expect_equal(de$SE[r], pr$Std.Error, tolerance=1e-8)
    expect_equal(de$t.ratio[r], pr[["t value"]], tolerance=1e-8)
  }
})

test_that("a parameter whose formula has other covariates gives its own grid", {
  emm <- summary(emmeans::emmeans(fitemm, ~ Genotype, parm="b2"))
  m <- attr(partest(fitemm, parm="b2", contrasts="tukey", average=NULL, cld=TRUE, nsim=1e3), "means")
  expect_equal(emm$emmean, m$mean[match(paste0("Genotype=", emm$Genotype), m$curve)], tolerance=1e-8)
  expect_error(emmeans::emmeans(fitemm, ~ Soil, parm="b2"), "Soil")
  expect_error(suppressWarnings(utils::capture.output(emmeans::emmeans(fitemm, ~ Genotype, parm="b6"), type="message")))
})

test_that("the link of the parameter is the transformation of emmeans", {
  fitl <- gcTMB(Height ~ DAS, data=FabaHeights26, model="logistic", fform=list(b1 ~ Genotype), link=c(b1="log"), verbose=FALSE)
  emm <- emmeans::emmeans(fitl, ~ Genotype, parm="b1")
  r <- summary(emm, type="response")
  expect_equal(r$response, exp(summary(emm)$emmean), tolerance=1e-8)
  rat <- summary(pairs(emm, reverse=TRUE), type="response", adjust="none")
  pt <- partest(fitl, parm="b1", contrasts="tukey", adjust="none")
  expect_equal(sort(rat$ratio), sort(exp(pt$Estimate)), tolerance=1e-8)
  # logm1, log(b3 - 1), a transformation of its own
  fitw <- gcTMB(Height ~ DAS, data=FabaHeights26, model="weibull", fform=list(b3 ~ Soil), verbose=FALSE)
  ew <- emmeans::emmeans(fitw, ~ Soil, parm="b3")
  expect_equal(summary(ew, type="response")$response, exp(summary(ew)$emmean) + 1, tolerance=1e-8)
})

test_that("fixed coefficients count with their values and no variance", {
  # the start of growth b4 is fixed at 2
  fitf <- gcTMB(Height ~ DAS, data=FabaHeights26, model="logistic", start=c(b4=2), verbose=FALSE)
  emm <- summary(emmeans::emmeans(fitf, ~ 1, parm="b4"))
  expect_equal(emm$emmean, 2)
  expect_equal(emm$SE, 0)
  e1 <- summary(emmeans::emmeans(fitf, ~ 1, parm="b1"))
  expect_equal(e1$emmean, fixef(fitf)[["b1:(Intercept)"]], tolerance=1e-8)
  expect_gt(e1$SE, 0)
})

test_that("auc, timeto and maxrate give their estimates to emmeans, as partest compares them", {
  a <- auc(fitemm, from=28, to=122)
  ea <- emmeans::emmeans(a, ~ Genotype | Soil)
  de <- summary(emmeans::contrast(ea, "trt.vs.ctrl", adjust="none"))
  pa <- partest(a, contrasts="dunnett", by="Soil", adjust="none")
  expect_equal(de$estimate, pa$Estimate, tolerance=1e-8)
  expect_equal(de$SE, pa$Std.Error, tolerance=1e-8)
  # differences of differences
  ic <- summary(emmeans::contrast(emmeans::emmeans(a, ~ Genotype * Soil),
                                  interaction=c(Genotype="trt.vs.ctrl", Soil="trt.vs.ctrl")))
  pi <- partest(a, contrasts="dunnett", by="Soil", interaction=TRUE, adjust="none")
  expect_equal(ic$estimate, pi$Estimate, tolerance=1e-8)
  expect_equal(ic$SE, pi$Std.Error, tolerance=1e-8)
  # the means of the curves are the estimates themselves
  em <- summary(emmeans::emmeans(a, ~ Genotype * Soil))
  cd <- a$curvedata
  i <- match(paste(cd$Genotype, cd$Soil), paste(em$Genotype, em$Soil))
  expect_equal(em$emmean[i], unname(coef(a)), tolerance=1e-8)
  expect_equal(em$SE[i], unname(sqrt(diag(vcov(a)))), tolerance=1e-8)
  # several intervals, levels and quantities are a factor of the grid
  a2 <- auc(fitemm, from=c(28, 28), to=c(70, 122))
  expect_equal(levels(summary(emmeans::emmeans(a2, ~ Genotype | interval))$interval), c("[28,70]", "[28,122]"))
  tt <- timeto(fitemm, level=c(50, 90))
  et <- summary(emmeans::emmeans(tt, ~ Genotype | level))
  pt <- partest(tt, contrasts="tukey", average="Soil", nsim=1e3)
  m <- attr(pt, "means")
  expect_equal(et$emmean, m$mean[match(paste(et$level, et$Genotype), paste(m$family, sub("^Genotype=", "", m$curve)))], tolerance=1e-8)
  mr <- maxrate(fitemm)
  expect_setequal(levels(summary(emmeans::emmeans(mr, ~ Genotype | quantity))$quantity), c("tmax", "rate", "fraction"))
})

test_that("a combination of the levels without a curve is not estimable", {
  nd <- data.frame(Genotype=c("Lynx", "Stella", "Lynx"), Soil=c("Loamy", "Loamy", "Sandy"))
  an <- auc(fitemm, from=28, to=122, newdata=nd)
  em <- summary(emmeans::emmeans(an, ~ Genotype * Soil))
  expect_equal(sum(is.na(em$emmean)), 1)
  expect_true(is.na(em$emmean[em$Genotype == "Stella" & em$Soil == "Sandy"]))
  ok <- !is.na(em$emmean)
  i <- match(paste(em$Genotype, em$Soil)[ok], paste(nd$Genotype, nd$Soil))
  expect_equal(em$emmean[ok], unname(coef(an))[i], tolerance=1e-8)
})
