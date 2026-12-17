# pinteractions = FALSE / TRUE in maxrate, timeto and auc: what summary and partest show and test

# fitted once, on first use, and shared by the tests (see sharedfit() in helper-sim.R)
fitgt <- function() sharedfit("gt", gcTMB(Height ~ DAS, fform=b1 + b2 ~ Genotype + Treatment, data=FabaHeights26))

test_that("summary hides the interactions by default and shows them with pinteractions=TRUE", {
  fit <- fitgt()
  s0 <- summary(maxrate(fit))
  s1 <- summary(maxrate(fit, pinteractions=TRUE))
  expect_false(any(s0$coeftype == "interaction"))
  expect_equal(s0$ninteraction, 9L)
  expect_true(any(s1$coeftype == "interaction"))
  # the contrasts are those of the full factorial either way
  expect_equal(s0$coefficients, s1$coefficients[rownames(s0$coefficients), ])
  out <- capture.output(print(s0))
  # the note is wrapped to the width of the console: matched in the joined lines
  expect_true(grepl("9 interactions are estimated but not shown or tested; pinteractions=TRUE in maxrate()", paste(out, collapse=" "), fixed=TRUE))
  expect_false(any(grepl(":TreatmentNotIrrigated", out, fixed=TRUE) & grepl("Genotype", out, fixed=TRUE)))
  expect_true(any(grepl("rate:GenotypeMelodie:TreatmentNotIrrigated", capture.output(print(s1)), fixed=TRUE)))
  expect_error(maxrate(fit, pinteractions=NA), "pinteractions must be TRUE or FALSE")
  expect_error(timeto(fit, pinteractions="yes"), "pinteractions must be TRUE or FALSE")
  expect_false(any(summary(auc(fit))$coeftype == "interaction"))
})

test_that("partest compares the main effects by default, averaged over the other covariates", {
  fit <- fitgt()
  m <- maxrate(fit)
  pt <- partest(m, parm="rate")
  # the same as the comparisons of the curves averaged with average=, for each covariate
  g <- partest(maxrate(fit, newdata=expand.grid(Genotype=sort(unique(FabaHeights26$Genotype)), Treatment=sort(unique(FabaHeights26$Treatment)),
                                                 stringsAsFactors=FALSE)), parm="rate", average="Treatment")
  d <- as.data.frame(pt)
  dg <- as.data.frame(g)
  expect_equal(d$Estimate[grepl("Genotype", rownames(d))], dg$Estimate, tolerance=1e-10)
  expect_equal(d$Std.Error[grepl("Genotype", rownames(d))], dg$Std.Error, tolerance=1e-10)
  expect_equal(sum(grepl("Treatment=NotIrrigated - Treatment=Irrigated", rownames(d), fixed=TRUE)), 1L)
  # each covariate a family of its own: the treatment difference is a plain t test
  tr <- d[grepl("Treatment", rownames(d)), ]
  expect_equal(tr$p.value, 2*pt(-abs(tr[[3]]), attr(pt, "rdf")), tolerance=1e-3)
  out <- capture.output(print(pt))
  expect_true(any(grepl("Genotype, averaged over Treatment", out, fixed=TRUE)))
  expect_true(any(grepl("Reference: Genotype=Lynx (estimate", out, fixed=TRUE)))
  # a reference level for each covariate
  pr <- partest(m, parm="rate", ref=c(Genotype="Stella", Treatment="NotIrrigated"))
  expect_true(any(grepl("Genotype=Lynx - Genotype=Stella", rownames(pr), fixed=TRUE)))
  expect_true(any(grepl("Treatment=Irrigated - Treatment=NotIrrigated", rownames(pr), fixed=TRUE)))
})

test_that("partest with pinteractions=TRUE compares the curves and tests the two-way interactions", {
  fit <- fitgt()
  m <- maxrate(fit, pinteractions=TRUE)
  pt <- partest(m, parm="rate")
  d <- as.data.frame(pt)
  it <- d[grepl("interactions", rownames(d)), ]
  expect_equal(nrow(it), 3L)
  co <- summary(m)$coefficients
  expect_equal(it$Estimate, unname(co[grepl("^rate:Genotype.*:Treatment", rownames(co)), "Estimate"]), tolerance=1e-8)
  expect_equal(sum(!grepl("interactions", rownames(d))), 7L)
  out <- capture.output(print(pt))
  expect_true(any(grepl("Genotype=Melodie x Treatment=NotIrrigated", out, fixed=TRUE)))
  # the interactions in their own format, not forcing the curves into scientific notation
  expect_false(any(grepl("e-01", out, fixed=TRUE)))
})
