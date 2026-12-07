# createmodel(): model building; method = "drop", backward elimination by drop1()

fd <- FabaHeights25
fd$trt <- factor(fd$Treatment)
# two crossed two-level factors made up from the tube number: no effect on the curves
fd$A <- factor(fd$Tube_ID %% 2)
fd$B <- factor((fd$Tube_ID %/% 2) %% 2)

fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ A*B + trt, data=fd)
cm <- createmodel(fit, progress=FALSE, trace=FALSE)

test_that("backward elimination by p-value drops the made-up interaction and keeps the treatment on b1", {
  expect_s3_class(cm, "gcTMBcreatemodel")
  p <- cm$path
  expect_identical(p$Dropped[1], "<start>")
  # the first round is the largest p-value of drop1() on the full model
  d <- drop1(fit, progress=FALSE)
  expect_identical(p$Dropped[2], rownames(d)[-1][which.max(d[["Pr(>LR)"]][-1])])
  expect_identical(p$Dropped[2], "b1: A:B")
  expect_equal(p[["Pr(>LR)"]][2], max(d[["Pr(>LR)"]][-1]), tolerance=1e-8)
  expect_equal(p$LR[2], d["b1: A:B", "LR"], tolerance=1e-8)
  # every dropped term had a p-value above p.drop, and the last round has none above it
  expect_true(all(p[["Pr(>LR)"]][-1] > 0.05))
  last <- cm$drop1[[length(cm$drop1)]]
  expect_true(all(last[["Pr(>LR)"]][-1] <= 0.05))
  expect_length(cm$drop1, nrow(p))
  expect_match(cm$stop, "at most p.drop")
  # the treatment stays on b1, and the final model is the refit of the last step
  expect_true("trt" %in% attr(terms(cm$fit$fform$X1), "term.labels"))
  expect_false("A:B" %in% attr(terms(cm$fit$fform$X1), "term.labels"))
  expect_equal(as.numeric(logLik(cm$fit)), p$logLik[nrow(p)], tolerance=1e-8)
  expect_equal(AIC(cm$fit), p$AIC[nrow(p)], tolerance=1e-8)
  expect_identical(p$fform[nrow(p)], fformcompact(cm$fit$fform))
  # marginality at every round: a main effect goes only after its interaction on the same parameter
  for (pp in c("b1", "b2")){
    j <- match(paste0(pp, ": A:B"), p$Dropped)
    for (m in paste0(pp, c(": A", ": B"))) if (m %in% p$Dropped) expect_true(match(m, p$Dropped) > j)
  }
  # a stricter threshold drops no more terms
  cm0 <- createmodel(fit, p.drop=0.999, progress=FALSE, trace=FALSE)
  expect_equal(nrow(cm0$path), 1)
  expect_identical(cm0$fit, fit)
  out <- paste(capture.output(print(cm)), collapse="\n")
  expect_match(out, "Path:", fixed=TRUE)
  expect_match(out, "b1: A:B", fixed=TRUE)
  expect_match(out, "optimistic", fixed=TRUE)
  expect_match(out, paste0("Final model: fform = ", p$fform[nrow(p)]), fixed=TRUE)
})

test_that("with a criterion, each round drops the term that lowers it the most, until none does", {
  cb <- createmodel(fit, criterion="BIC", maxsteps=2, progress=FALSE, trace=FALSE)
  d <- drop1(fit, progress=FALSE)
  expect_identical(cb$path$Dropped[2], rownames(d)[-1][which.min(d$BIC[-1])])
  expect_equal(cb$path$BIC[2], min(d$BIC[-1]), tolerance=1e-8)
  expect_true(all(diff(cb$path$BIC) < 0))
  expect_equal(nrow(cb$path), 3)
  expect_match(cb$stop, "maxsteps")
  ca <- createmodel(fit, criterion="AIC", progress=FALSE, trace=FALSE)
  expect_true(all(diff(ca$path$AIC) < 0))
  last <- ca$drop1[[length(ca$drop1)]]
  expect_true(all(last$AIC[-1] >= last$AIC[1]))
  expect_match(ca$stop, "no removal lowers AIC")
  expect_output(print(ca), "lowers AIC the most")
})

test_that("mechanistic terms, and the terms they contain, are never dropped", {
  cm2 <- createmodel(fit, criterion="BIC", mechanistic=list(b1 ~ B:A), progress=FALSE, trace=FALSE)
  # given in the other order of the variables; A and B on b1 stay by marginality
  expect_setequal(intersect(attr(terms(cm2$fit$fform$X1), "term.labels"), c("A", "B", "A:B")), c("A", "B", "A:B"))
  expect_false(any(c("b1: A:B", "b1: A", "b1: B") %in% cm2$path$Dropped))
  for (d in cm2$drop1) expect_false(any(c("b1: A:B", "b1: A", "b1: B") %in% rownames(d)))
  # both parameters by one formula
  cm3 <- createmodel(fit, mechanistic=b1 + b2 ~ trt, progress=FALSE, trace=FALSE)
  for (d in cm3$drop1) expect_false(any(c("b1: trt", "b2: trt") %in% rownames(d)))
  expect_true("trt" %in% attr(terms(cm3$fit$fform$X2), "term.labels"))
  expect_output(print(cm3), "Mechanistic terms, never dropped: b1 + b2 ~ trt", fixed=TRUE)
  # all terms mechanistic: nothing to do
  cm4 <- createmodel(fit, mechanistic=b1 + b2 ~ A*B + trt, progress=FALSE, trace=FALSE)
  expect_equal(nrow(cm4$path), 1)
  expect_length(cm4$drop1, 0)
  expect_match(cm4$stop, "mechanistic")
  expect_error(createmodel(fit, mechanistic=b3 ~ trt), "not in fform of b3")
  expect_error(createmodel(fit, mechanistic=~ trt), "parameters on the left")
  expect_error(createmodel(fit, mechanistic="trt"), "formula")
})

test_that("refits that do not converge are not dropped, with a note", {
  expect_warning(fb <- gcTMB(Height ~ DAS, fform=b1 ~ trt, data=fd, control=list(iter.max=2)), "did not converge")
  expect_warning(cb <- createmodel(fb, p.drop=0, progress=FALSE, trace=FALSE), "starting model does not pass converged")
  expect_equal(nrow(cb$path), 1)
  expect_identical(cb$notes, list("round 1"="b1: trt"))
  expect_match(cb$stop, "no refit of the last round converged")
  expect_output(print(cb), "did not converge")
})

test_that("the other methods are not implemented yet, and the arguments are checked", {
  for (m in c("scm", "scm+", "samba", "cossac"))
    expect_error(createmodel(fit, method=m), "not implemented yet")
  expect_error(createmodel(fit, method="forward"), "should be one of")
  expect_error(createmodel(fit, p.drop=1), "p.drop")
  expect_error(createmodel(fit, criterion="Cp"), "should be one of")
  expect_error(createmodel(list()), "gcTMB object")
  # nothing in fform: nothing to drop
  f0 <- gcTMB(Height ~ DAS, data=fd)
  c0 <- createmodel(f0, progress=FALSE, trace=FALSE)
  expect_equal(nrow(c0$path), 1)
  expect_match(c0$stop, "no term of fform")
})
