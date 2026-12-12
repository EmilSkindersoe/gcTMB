# createmodel(): model building; method = "drop", backward elimination by drop1(); "scm" and "scm+",
# stepwise covariate modelling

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
  for (m in c("samba", "cossac"))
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

# stepwise covariate modelling from the model without covariates
f0 <- gcTMB(Height ~ DAS, data=fd)
s1 <- createmodel(f0, method="scm", covariates=~ trt + A*B, progress=FALSE, trace=FALSE)
s2 <- createmodel(f0, method="scm+", covariates=~ trt + A*B, progress=FALSE, trace=FALSE)

test_that("SCM adds the relation with the smallest p-value in each forward step, then eliminates backwards", {
  expect_s3_class(s1, "gcTMBcreatemodel")
  p <- s1$path
  expect_identical(p$Step[1], "<start>")
  # the first step tries every main effect on b1-b3 (b4 and b5 are fixed), no interaction yet
  t1 <- s1$steps[["forward 1"]]
  expect_setequal(rownames(t1)[-1], paste0(rep(c("b1", "b2", "b3"), each=3), ": ", c("trt", "A", "B")))
  expect_identical(p$Term[2], rownames(t1)[-1][which.min(t1[["Pr(>LR)"]][-1])])
  # its test is the likelihood ratio test of anova() between the two fits
  a <- anova(f0, attr(t1, "fits")[[p$Term[2]]])
  expect_equal(p$LR[2], a$LR[2], tolerance=1e-6)
  expect_equal(p[["Pr(>LR)"]][2], a[["Pr(>LR)"]][2], tolerance=1e-6)
  # every added relation had p < 0.01, and the last forward step none
  expect_identical(c(s1$p.forward, s1$p.backward), c(0.01, 0.001))
  fw <- p$Step == "forward"
  expect_true(all(p[["Pr(>LR)"]][fw] < 0.01))
  lastf <- s1$steps[[max(grep("^forward", names(s1$steps)))]]
  expect_true(all(lastf[["Pr(>LR)"]][-1] >= 0.01))
  expect_match(s1$stop[["forward"]], "p.forward = 0.01")
  # the backward step tried exactly the added relations that drop1 can remove
  b1 <- s1$steps[["backward 1"]]
  expect_setequal(rownames(b1)[-1], p$Term[fw])
  expect_true(all(b1[["Pr(>LR)"]][-1] <= 0.001))
  expect_equal(as.numeric(logLik(s1$fit)), p$logLik[nrow(p)], tolerance=1e-8)
  expect_identical(p$fform[nrow(p)], fformcompact(s1$fit$fform))
  out <- paste(capture.output(print(s1)), collapse="\n")
  expect_match(out, "stepwise covariate modelling", fixed=TRUE)
  expect_match(out, paste("+", p$Term[2]), fixed=TRUE)
  expect_match(out, "optimistic", fixed=TRUE)
})

test_that("an interaction is a candidate only once the terms it contains are in the model on its parameter", {
  # B never enters, so A:B is never tried
  for (s in list(s1, s2)){
    expect_false("B" %in% unlist(lapply(s$fit$fform, function(f) attr(terms(f), "term.labels"))))
    for (nm in grep("^forward", names(s$steps), value=TRUE))
      expect_length(grep("A:B", rownames(s$steps[[nm]])), 0)
  }
  # with A and B on b1 in fform, A:B on b1 is tried from the first step; on b2 it can never enter
  fAB <- gcTMB(Height ~ DAS, fform=b1 ~ A + B, data=fd)
  expect_warning(sab <- createmodel(fAB, method="scm", covariates=b1 + b2 ~ A:B, progress=FALSE, trace=FALSE),
                 "can never enter.*b2: A:B")
  expect_identical(rownames(sab$steps[["forward 1"]])[-1], "b1: A:B")
})

test_that("SCM+ sets aside the candidates not significant at p.forward and tries them again at the end", {
  t1 <- s2$steps[["forward 1"]]
  t2 <- s2$steps[["forward 2"]]
  aside <- rownames(t1)[-1][t1[["Pr(>LR)"]][-1] >= 0.01]
  expect_true(length(aside) > 0)
  expect_length(intersect(rownames(t2)[-1], aside), 0)
  # a retest step tries the candidates set aside, not those just tried against the same model
  rt <- vapply(s2$steps, function(t) isTRUE(attr(t, "retest")), logical(1))
  expect_true(any(rt))
  j <- which(rt)[1]
  expect_true(length(intersect(rownames(s2$steps[[j]])[-1], aside)) > 0)
  expect_length(intersect(rownames(s2$steps[[j]])[-1], rownames(s2$steps[[j - 1]])[-1]), 0)
  # fewer refits than SCM, here for the same model
  nref <- function(s) sum(vapply(s$steps, nrow, integer(1)) - 1L)
  expect_lt(nref(s2), nref(s1))
  expect_identical(s2$path$fform[nrow(s2$path)], s1$path$fform[nrow(s1$path)])
  expect_output(print(s2), "SCM+, with adaptive scope reduction", fixed=TRUE)
})

test_that("exploratory relations are searched after the others, candidates in fform can be removed, base terms stay", {
  se <- createmodel(f0, method="scm+", covariates=~ trt + A, exploratory=b2 ~ A, progress=FALSE, trace=FALSE)
  fsteps <- grep("^forward", names(se$steps), value=TRUE)
  has <- vapply(fsteps, function(nm) "b2: A" %in% rownames(se$steps[[nm]]), logical(1))
  expect_true(any(has))
  # once b2: A is tried, no structural candidate is tried any more
  first <- which(has)[1]
  for (nm in fsteps[seq_len(first - 1)]) expect_false("b2: A" %in% rownames(se$steps[[nm]]))
  for (nm in fsteps[first:length(fsteps)]) expect_setequal(rownames(se$steps[[nm]])[-1], "b2: A")
  expect_named(se$stop, c("forward (structural)", "forward (exploratory)", "backward"))
  expect_output(print(se), "Exploratory, searched after them: b2: A", fixed=TRUE)
  # B on b1 in fform and among the candidates: removed backwards; on b2 in fform only: the base model
  fB <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ B, data=fd)
  sb <- createmodel(fB, method="scm", covariates=b1 ~ B + trt, progress=FALSE, trace=FALSE)
  expect_true("b1: B" %in% sb$path$Term[sb$path$Step == "backward"])
  expect_false("B" %in% attr(terms(sb$fit$fform$X1), "term.labels"))
  expect_true("B" %in% attr(terms(sb$fit$fform$X2), "term.labels"))
  for (nm in grep("^backward", names(sb$steps), value=TRUE)) expect_false("b2: B" %in% rownames(sb$steps[[nm]]))
  # mechanistic: never removed
  sm <- createmodel(fB, method="scm", covariates=b1 ~ B, mechanistic=b1 ~ B, progress=FALSE, trace=FALSE)
  expect_true("B" %in% attr(terms(sm$fit$fform$X1), "term.labels"))
  expect_match(sm$stop[["backward"]], "can be removed")
})

test_that("the arguments of SCM are checked", {
  expect_error(createmodel(f0, method="scm"), "needs the candidate relations")
  expect_error(createmodel(f0, method="scm", covariates=~ nothere), "not in the data")
  expect_error(createmodel(f0, method="scm", covariates=~ trt, exploratory=~ A), "not among covariates")
  expect_error(createmodel(f0, method="scm", covariates=b4 ~ trt), "fixed")
  expect_error(createmodel(f0, method="scm", covariates=b6 ~ trt), "b1-b5")
  expect_error(createmodel(f0, method="scm", covariates="trt"), "formula")
  expect_error(createmodel(f0, method="scm", covariates=~ trt, criterion="BIC"), "criterion is an argument")
  expect_error(createmodel(f0, method="scm", covariates=~ trt, p.drop=0.1), "p.backward")
  expect_error(createmodel(f0, method="scm+", covariates=~ trt, p.forward=1), "p.forward")
  expect_error(createmodel(fit, covariates=~ trt), "not of method = \"drop\"")
  expect_warning(createmodel(f0, method="scm", covariates=~ trt + A:B, maxsteps=0, progress=FALSE, trace=FALSE),
                 "can never enter")
  s0 <- createmodel(f0, method="scm", covariates=~ trt, maxsteps=0, progress=FALSE, trace=FALSE)
  expect_equal(nrow(s0$path), 1)
  expect_match(s0$stop[["forward"]], "maxsteps")
})
