# subset of partest: a logical expression that selects the curves compared

test_that("subset selects among the default curves, as the same newdata", {
  f <- gcTMB(Height ~ DAS, fform=list(b1 ~ Genotype * Treatment + Soil, b2 ~ Genotype), data=FabaHeights26)
  ps <- partest(f, parm="b1", subset=Soil == "Loamy" & Genotype %in% c("Lynx", "Melodie"), adjust="none")
  nd <- expand.grid(Genotype=c("Lynx", "Melodie"), Treatment=c("Irrigated", "NotIrrigated"), Soil="Loamy", stringsAsFactors=FALSE)
  pn <- partest(f, parm="b1", newdata=nd, adjust="none")
  expect_setequal(rownames(ps), rownames(pn))
  expect_equal(ps[rownames(pn), "Estimate"], pn$Estimate, tolerance=1e-10)
  expect_equal(ps[rownames(pn), "Std.Error"], pn$Std.Error, tolerance=1e-10)
  # variables of the calling environment, several parameters, and before average
  gs <- c("Lynx", "Stella")
  pm <- partest(f, parm=c("b1", "b2"), subset=Genotype %in% gs, by="Treatment", average="Soil", adjust="none")
  expect_true(all(grepl("Genotype=Stella - Genotype=Lynx", rownames(pm), fixed=TRUE)))
  expect_equal(nrow(pm), 4L)
  # within a function: its variables are found
  g <- function(lev) partest(f, parm="b1", subset=Genotype == lev & Soil == "Loamy", adjust="none")
  expect_equal(nrow(g("Stella")), 1L)
  expect_error(partest(f, parm="b1", subset=Soill == "x"), "subset could not be evaluated in the covariates of the curves")
  expect_error(partest(f, parm="b1", subset=Genotype == "Nope"), "no curve meets subset")
  expect_error(partest(f, parm="b1", subset="Loamy"), "subset must be a logical expression")
})

test_that("subset selects among the curves of maxrate, timeto and auc", {
  f <- gcTMB(Height ~ DAS, fform=list(b1 ~ Genotype * Treatment + Soil, b2 ~ Genotype), data=FabaHeights26)
  m <- maxrate(f)
  ps <- partest(m, parm="rate", subset=Soil == "Loamy" & Treatment == "Irrigated", adjust="none")
  nd <- data.frame(Genotype=c("Lynx", "Melodie", "Navarra", "Stella"), Treatment="Irrigated", Soil="Loamy")
  pn <- partest(maxrate(f, newdata=nd), parm="rate", adjust="none")
  expect_equal(ps$Estimate, pn$Estimate, tolerance=1e-8)
  expect_equal(ps$Std.Error, pn$Std.Error, tolerance=1e-8)
  # with the interaction contrasts
  pi <- partest(m, "rest", parm="rate", ref=as.list(1:2), subset=Genotype %in% c("Lynx", "Stella"), by="Treatment",
                average="Soil", interaction=TRUE)
  expect_equal(nrow(pi), 2L)
  expect_equal(pi$Estimate[1], -pi$Estimate[2], tolerance=1e-8)
  # curves given as matrices have no covariates to select by
  expect_error(partest(maxrate(f, curves=m$curves[1:2]), subset=Soil == "Loamy"), "subset needs the covariates of the curves")
})
