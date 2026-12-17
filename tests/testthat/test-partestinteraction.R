# interaction contrasts of partest (interaction=TRUE) and several references (ref as an unnamed list)

# fitgt3(), the fit of the genotype by treatment interaction of FabaHeights26, is in helper-sim.R: made
# once, and shared with test-partestsubset.R

test_that("interaction contrasts with Dunnett's contrasts are the interaction coefficients", {
  f <- fitgt3()
  pt <- partest(f, parm="b1", by="Treatment", interaction=TRUE, average="Soil", adjust="none")
  b <- fixef(f)
  ia <- grep("^b1:Genotype.*:TreatmentNotIrrigated$", names(b))
  expect_equal(pt$Estimate, unname(b[ia]), tolerance=1e-8)
  expect_equal(pt$Std.Error, unname(sqrt(diag(vcov(f))[ia])), tolerance=1e-6)
  expect_equal(rownames(pt)[1], "(Genotype=Melodie - Genotype=Lynx) x (Treatment=NotIrrigated - Treatment=Irrigated)")
  expect_null(attr(pt, "by", exact=TRUE))
  out <- capture.output(print(pt))
  # the title is wrapped to the width of the console: matched in the joined lines
  expect_true(grepl("^Interaction contrasts: the differences to the reference, compared between the groups of Treatment", paste(out, collapse=" ")))
})

test_that("each genotype against the rest, compared between the treatments, with several references in one family", {
  f <- fitgt3()
  pt <- partest(f, parm="b1", contrasts="rest", ref=as.list(1:4), by="Treatment", interaction=TRUE, average="Soil")
  b <- fixef(f)
  V <- vcov(f)
  ia <- grep("^b1:Genotype.*:TreatmentNotIrrigated$", names(b))
  # the drought effect of each genotype relative to Lynx, minus the mean of the other genotypes
  A <- rbind(0, diag(3))
  L <- t(sapply(1:4, function(g) A[g, ] - colMeans(A[-g, , drop=FALSE])))
  expect_equal(pt$Estimate, as.vector(L %*% b[ia]), tolerance=1e-8)
  expect_equal(pt$Std.Error, sqrt(diag(L %*% V[ia, ia] %*% t(L))), tolerance=1e-6)
  expect_equal(nrow(pt), 4L)
  expect_true(all(endsWith(rownames(pt), " - rest) x (Treatment=NotIrrigated - Treatment=Irrigated)")))
  # one family of four: the single-step critical value is above that of a single test
  expect_gt(attr(pt, "critical"), qt(0.975, attr(pt, "rdf")))
  expect_true(any(grepl("single-step method for 4 tests", capture.output(print(pt)), fixed=TRUE)))
})

test_that("interaction contrasts of maxrate, within each quantity", {
  f <- fitgt3()
  m <- maxrate(f)
  pt <- partest(m, contrasts="rest", ref=list("Genotype=Lynx", "Genotype=Stella"), by="Treatment", interaction=TRUE, average="Soil")
  expect_equal(nrow(pt), 3L*2L)
  expect_setequal(unique(attr(pt, "by", exact=TRUE)), c("tmax", "rate", "fraction"))
  # by hand: the rates of the curves averaged over the soils
  cd <- m$curvedata
  e <- coef(m)
  V <- vcov(m)
  r <- grepl("^rate:", names(e))
  w <- function(g, t) as.numeric(r & cd$Genotype[match(sub("^rate:", "", names(e)), names(m$curves))] == g)
  keep <- which(r)
  cdr <- cd[keep, ]
  lev <- unique(cdr$Genotype)
  M <- function(g, t) { v <- numeric(length(e)); i <- keep[cdr$Genotype == g & cdr$Treatment == t]; v[i] <- 1/length(i); v }
  rest <- function(g, t) M(g, t) - Reduce(`+`, lapply(setdiff(lev, g), M, t=t))/(length(lev) - 1)
  Lx <- rest("Lynx", "NotIrrigated") - rest("Lynx", "Irrigated")
  i <- which(startsWith(rownames(pt), "rate: (Genotype=Lynx - rest)"))
  expect_equal(pt$Estimate[i], sum(Lx * e), tolerance=1e-8)
  expect_equal(pt$Std.Error[i], sqrt(as.numeric(t(Lx) %*% V %*% Lx)), tolerance=1e-6)
})

test_that("several references: the contrasts of each, labelled with both curves, in one family", {
  f <- fitgt3()
  nd <- data.frame(Genotype=c("Lynx", "Melodie", "Navarra", "Stella"), Treatment="Irrigated", Soil="Loamy")
  p1 <- partest(f, newdata=nd, parm="b1", ref=1, adjust="none")
  p13 <- partest(f, newdata=nd, parm="b1", ref=list(1, 3), adjust="none")
  # 3 against Lynx and 3 against Navarra, Navarra - Lynx and Lynx - Navarra both
  expect_equal(nrow(p13), 6L)
  expect_equal(p13$Estimate[1:3], p1$Estimate)
  expect_true("Genotype=Lynx,Treatment=Irrigated,Soil=Loamy - Genotype=Navarra,Treatment=Irrigated,Soil=Loamy" %in% rownames(p13))
  out <- capture.output(print(p13))
  expect_true(any(grepl("Lynx,Irrigated,Loamy - Navarra,Irrigated,Loamy", out, fixed=TRUE)))
  # a named list is still one reference, by covariate
  expect_equal(nrow(partest(f, parm="b1", ref=list(Genotype="Stella", Treatment=1, Soil=1), adjust="none")), 15L)
})

test_that("interaction=TRUE needs by, and not cld", {
  f <- fitgt3()
  expect_error(partest(f, parm="b1", interaction=TRUE), "interaction=TRUE compares the contrasts between the groups of by")
  expect_error(partest(f, parm="b1", by="Treatment", interaction=TRUE, cld=TRUE), "cld=TRUE is for the comparisons")
  expect_error(partest(f, parm="b1", by="Treatment", interaction=NA), "interaction must be TRUE or FALSE")
})

test_that("contrasts rest warns when the other curves differ in more than one covariate", {
  f <- fitgt3()
  expect_warning(partest(f, parm="b1", contrasts="rest", ref=list(c(1, 1), c(2, 1)), by="Treatment"),
                 "mean of the other 7 curves of its family, which differ in Genotype and Soil")
  expect_warning(partest(f, parm="b1", contrasts="rest", ref=list(c(1, 1), c(2, 1)), by="Treatment", interaction=TRUE),
                 "differ in Genotype and Soil")
  # one covariate only: no warning
  expect_no_warning(partest(f, parm="b1", contrasts="rest", ref=as.list(1:4), by="Treatment", average="Soil"))
  expect_no_warning(partest(f, parm="b1", contrasts="rest", ref=as.list(1:4), by=c("Treatment", "Soil")))
})
