# createmodel(): model building; method = "drop", backward elimination by drop1(); "scm" and "scm+",
# stepwise covariate modelling

fd <- FabaHeights25
fd$trt <- factor(fd$Treatment)
# two crossed two-level factors made up from the tube number: no effect on the curves
fd$A <- factor(fd$Tube_ID %% 2)
fd$B <- factor((fd$Tube_ID %/% 2) %% 2)

fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ A*B + trt, data=fd)
cm <- createmodel(fit, progress=FALSE, verbose=FALSE)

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
  # the refits of the rounds are not kept
  expect_true(all(vapply(cm$drop1, function(d) is.null(attr(d, "fits")), logical(1))))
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
  cm0 <- createmodel(fit, p.drop=0.999, progress=FALSE, verbose=FALSE)
  expect_equal(nrow(cm0$path), 1)
  expect_identical(cm0$fit, fit)
  out <- paste(capture.output(print(cm)), collapse="\n")
  expect_match(out, "Path:", fixed=TRUE)
  expect_match(out, "b1: A:B", fixed=TRUE)
  expect_match(out, "optimistic", fixed=TRUE)
  expect_match(out, paste0("Final model: fform = ", p$fform[nrow(p)]), fixed=TRUE)
  # the criteria of the path as their change from the step before, blank on the first row
  lines <- capture.output(print(cm))
  h <- grep("dAIC", lines)[1]
  expect_true(all(c("logLik", "dAIC", "dBIC", "dBICc") %in% strsplit(trimws(lines[h]), " +")[[1]]))
  expect_false(grepl("(^| )AIC( |$)", lines[h]))
  rows <- strsplit(trimws(lines[h + seq_len(nrow(p))]), " +")
  last <- function(r, k) as.numeric(r[length(r) - k])
  expect_equal(vapply(rows[-1], last, numeric(1), k=0), round(diff(p$BICc), 2))
  expect_equal(vapply(rows[-1], last, numeric(1), k=2), round(diff(p$AIC), 2))
  expect_match(paste(lines, collapse=" "), "the change of the criterion from the step before", fixed=TRUE)
})

test_that("with a criterion, each round drops the term that lowers it the most, until none does", {
  cb <- createmodel(fit, criterion="BIC", maxsteps=2, progress=FALSE, verbose=FALSE)
  d <- drop1(fit, progress=FALSE)
  expect_identical(cb$path$Dropped[2], rownames(d)[-1][which.min(d$BIC[-1])])
  expect_equal(cb$path$BIC[2], min(d$BIC[-1]), tolerance=1e-8)
  expect_true(all(diff(cb$path$BIC) < 0))
  expect_equal(nrow(cb$path), 3)
  expect_match(cb$stop, "maxsteps")
  ca <- createmodel(fit, criterion="AIC", progress=FALSE, verbose=FALSE)
  expect_true(all(diff(ca$path$AIC) < 0))
  last <- ca$drop1[[length(ca$drop1)]]
  expect_true(all(last$AIC[-1] >= last$AIC[1]))
  expect_match(ca$stop, "no removal lowers AIC")
  expect_output(print(ca), "lowers AIC the most")
})

test_that("mechanistic terms, and the terms they contain, are never dropped", {
  cm2 <- createmodel(fit, criterion="BIC", mechanistic=list(b1 ~ B:A), progress=FALSE, verbose=FALSE)
  # given in the other order of the variables; A and B on b1 stay by marginality
  expect_setequal(intersect(attr(terms(cm2$fit$fform$X1), "term.labels"), c("A", "B", "A:B")), c("A", "B", "A:B"))
  expect_false(any(c("b1: A:B", "b1: A", "b1: B") %in% cm2$path$Dropped))
  for (d in cm2$drop1) expect_false(any(c("b1: A:B", "b1: A", "b1: B") %in% rownames(d)))
  # both parameters by one formula
  cm3 <- createmodel(fit, mechanistic=b1 + b2 ~ trt, progress=FALSE, verbose=FALSE)
  for (d in cm3$drop1) expect_false(any(c("b1: trt", "b2: trt") %in% rownames(d)))
  expect_true("trt" %in% attr(terms(cm3$fit$fform$X2), "term.labels"))
  expect_output(print(cm3), "Mechanistic terms, never dropped: b1 + b2 ~ trt", fixed=TRUE)
  # all terms mechanistic: nothing to do
  cm4 <- createmodel(fit, mechanistic=b1 + b2 ~ A*B + trt, progress=FALSE, verbose=FALSE)
  expect_equal(nrow(cm4$path), 1)
  expect_length(cm4$drop1, 0)
  expect_match(cm4$stop, "mechanistic")
  # a mechanistic term that is not in the model is added to the base model, with a warning
  expect_warning(cm5 <- createmodel(fit, mechanistic=b3 ~ trt, progress=FALSE, verbose=FALSE),
                 "mechanistic term b3: trt is not in the model: the base model is extended")
  expect_true("trt" %in% attr(terms(cm5$fit$fform[[3]]), "term.labels"))
  expect_false(any(grepl("^b3: trt", cm5$path$Term)))
  expect_error(createmodel(fit, mechanistic=b4 ~ trt), "fixed")
  expect_error(createmodel(fit, mechanistic=~ trt), "parameters on the left")
  expect_error(createmodel(fit, mechanistic="trt"), "formula")
})

test_that("refits that do not converge are not dropped, with a note", {
  expect_warning(fb <- gcTMB(Height ~ DAS, fform=b1 ~ trt, data=fd, control=list(iter.max=2)), "did not converge")
  expect_warning(cb <- createmodel(fb, p.drop=0, progress=FALSE, verbose=FALSE), "starting model does not pass converged")
  expect_equal(nrow(cb$path), 1)
  expect_identical(cb$notes, list("round 1"="b1: trt"))
  expect_match(cb$stop, "no refit of the last round converged")
  expect_output(print(cb), "did not converge")
})

test_that("the arguments are checked, and COSSAC and SAMBA need random effects", {
  for (m in c("samba", "cossac"))
    expect_error(createmodel(fit, method=m, covariates=~ trt, verbose=FALSE), "no random intercept")
  expect_error(createmodel(fit, method="forward"), "should be one of")
  expect_error(createmodel(fit, p.drop=1), "p.drop")
  expect_error(createmodel(fit, criterion="Cp"), "should be one of")
  expect_error(createmodel(list()), "gcTMB object")
  # nothing in fform: nothing to drop
  f0 <- gcTMB(Height ~ DAS, data=fd)
  c0 <- createmodel(f0, progress=FALSE, verbose=FALSE)
  expect_equal(nrow(c0$path), 1)
  expect_match(c0$stop, "no term of fform")
})

# stepwise covariate modelling from the model without covariates
f0 <- gcTMB(Height ~ DAS, data=fd)
s1 <- createmodel(f0, method="scm", covariates=~ trt + A*B, progress=FALSE, verbose=FALSE)
s2 <- createmodel(f0, method="scm+", covariates=~ trt + A*B, progress=FALSE, verbose=FALSE)

test_that("SCM adds the relation with the smallest p-value in each forward step, then eliminates backwards", {
  expect_s3_class(s1, "gcTMBcreatemodel")
  p <- s1$path
  expect_identical(p$Step[1], "<start>")
  # the first step tries every main effect on b1-b3 (b4 and b5 are fixed), no interaction yet
  t1 <- s1$steps[["forward 1"]]
  expect_setequal(rownames(t1)[-1], paste0(rep(c("b1", "b2", "b3"), each=3), ": ", c("trt", "A", "B")))
  expect_identical(p$Term[2], rownames(t1)[-1][which.min(t1[["Pr(>LR)"]][-1])])
  # its test is the likelihood ratio test of anova() between the two fits
  # the refits are not kept, only their fform, from which refit() gives them back
  expect_null(attr(t1, "fits"))
  expect_true(all(vapply(s1$steps, function(t) is.null(attr(t, "fits")), logical(1))))
  expect_identical(attr(t1, "fforms")[[p$Term[2]]], p$fform[2])
  f1 <- refit(f0, fform=eval(str2lang(p$fform[2])))
  a <- anova(f0, f1)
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
  # the printout, its lines (wrapped to the console width) joined and the spaces collapsed
  out <- gsub("[[:space:]]+", " ", paste(capture.output(print(s1)), collapse=" "))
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
  expect_warning(sab <- createmodel(fAB, method="scm", covariates=b1 + b2 ~ A:B, progress=FALSE, verbose=FALSE),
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
  se <- createmodel(f0, method="scm+", covariates=~ trt + A, exploratory=b2 ~ A, progress=FALSE, verbose=FALSE)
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
  sb <- createmodel(fB, method="scm", covariates=b1 ~ B + trt, progress=FALSE, verbose=FALSE)
  expect_true("b1: B" %in% sb$path$Term[sb$path$Step == "backward"])
  expect_false("B" %in% attr(terms(sb$fit$fform$X1), "term.labels"))
  expect_true("B" %in% attr(terms(sb$fit$fform$X2), "term.labels"))
  for (nm in grep("^backward", names(sb$steps), value=TRUE)) expect_false("b2: B" %in% rownames(sb$steps[[nm]]))
  # mechanistic: never removed
  sm <- createmodel(fB, method="scm", covariates=b1 ~ B, mechanistic=b1 ~ B, progress=FALSE, verbose=FALSE)
  expect_true("B" %in% attr(terms(sm$fit$fform$X1), "term.labels"))
  expect_match(sm$stop[["backward"]], "can be removed")
})

test_that("the arguments of SCM are checked", {
  expect_error(createmodel(f0, method="scm"), "needs the candidate relations")
  expect_error(createmodel(f0, method="scm", covariates=~ nothere), "not in the data")
  expect_error(createmodel(f0, method="scm", covariates=~ trt, exploratory=~ A), "not among covariates")
  expect_error(createmodel(f0, method="scm", covariates=b4 ~ trt), "fixed")
  expect_error(createmodel(f0, method="scm", covariates=b6 ~ trt), "b1-b5")
  expect_error(createmodel(f0, method="scm", covariates="A +"), "is not a term")
  expect_error(createmodel(f0, method="scm", covariates=c("trt", "")), "empty")
  expect_error(createmodel(f0, method="scm", covariates=1), "character vector of terms")
  expect_error(createmodel(f0, method="scm", covariates=~ trt, criterion="BIC"), "criterion is an argument")
  expect_error(createmodel(f0, method="scm", covariates=~ trt, p.drop=0.1), "p.drop \\(an argument of method = \"drop\"\\) is not used by method = \"scm\"")
  expect_error(createmodel(f0, method="scm+", covariates=~ trt, p.forward=1), "p.forward")
  expect_error(createmodel(fit, covariates=~ trt), "not used by method = \"drop\"")
  expect_warning(createmodel(f0, method="scm", covariates=~ trt + A:B, maxsteps=0, progress=FALSE, verbose=FALSE),
                 "can never enter")
  s0 <- createmodel(f0, method="scm", covariates=~ trt, maxsteps=0, progress=FALSE, verbose=FALSE)
  expect_equal(nrow(s0$path), 1)
  expect_match(s0$stop[["forward"]], "maxsteps")
})

# ---- COSSAC and SAMBA: from the random effects drawn from their conditional distribution ----

test_that("the screening tests are the Pearson correlation and the one-way ANOVA, and the selection is hierarchical", {
  set.seed(3)
  d <- data.frame(f=factor(rep(1:3, 8)), g=factor(rep(1:2, each=12)), x=rnorm(24))
  d$y <- d$x + rnorm(24)
  expect_equal(lmftest(d, "y", character(), "x"), cor.test(d$x, d$y)$p.value, tolerance=1e-10)
  expect_equal(lmftest(d, "y", character(), "f"), anova(lm(y ~ f, d))[["Pr(>F)"]][1], tolerance=1e-10)
  # an interaction over the terms it contains
  expect_equal(lmftest(d, "y", c("f", "g"), "f:g"), anova(lm(y ~ f + g, d), lm(y ~ f*g, d))[["Pr(>F)"]][2], tolerance=1e-10)
  s <- lmselect(d, "y", character(), c("x", "f", "g", "f:g"), log(24))
  # all hierarchical subsets: 2^3 without the interaction, and those with f and g
  expect_equal(nrow(s$table), 8 + 2)
  expect_false(any(grepl("f:g", s$table$terms) & !(grepl("\\bf\\b", sub("f:g", "", s$table$terms)) & grepl("\\bg\\b", sub("f:g", "", s$table$terms)))))
  expect_true("x" %in% s$best)
  expect_true(all(diff(s$table$criterion) >= 0))
  # the penalty is per coefficient of the candidates
  m0 <- lm(y ~ 1, d); m1 <- lm(y ~ x + f, d)
  expect_equal(s$table$criterion[s$table$terms == "x + f"], -2*as.numeric(logLik(m1)) + log(24)*3, tolerance=1e-10)
  # forced terms stay in every model
  s2 <- lmselect(d, "y", "g", c("x", "f:g"), 2)
  expect_true(all(!grepl("f:g", s2$table$terms)))
  # the models are keyed whatever the order of their terms
  expect_identical(modelkey(list(~ x + A, ~ 1, ~ 1, ~ 1, ~ 1)), modelkey(list(~ A + x, ~ 1, ~ 1, ~ 1, ~ 1)))
  expect_identical(modelkey(rep(list(~ 1), 5)), "none")
  expect_identical(relkeys("b1", character()), character())
})

fr <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Tube_ID, data=fd, control=list(sdreport=FALSE))

test_that("the random effects are drawn from their conditional distribution, with the covariates at the levels", {
  rp <- reparams(fr)
  expect_named(rp, c("b1", "b2"))
  expect_identical(rp$b1$group, "Tube_ID")
  # many draws average to the conditional modes
  set.seed(1)
  u <- condmeansample(fr, 4000)
  re <- ranef(fr)$Tube_ID
  expect_equal(u[rp$b1$idx], re$b1, tolerance=0.05, ignore_attr=TRUE)
  expect_equal(u[rp$b2$idx], re$b2, tolerance=0.05, ignore_attr=TRUE)
  pd <- paramdata(fr, rp, c("trt", "A"), 10)
  expect_equal(nrow(pd$b1), length(unique(fd$Tube_ID)))
  # the treatment and A are constant within a tube
  expect_identical(attr(groupdata(fr, 1, rp$b1$levels, c("trt", "A")), "varying"), character())
  expect_identical(as.character(pd$b1$trt), as.character(fd$trt[match(rp$b1$levels, fd$Tube_ID)]))
  # the individual parameter is the fixed part plus the random effect
  expect_equal(pd$b1$.psi - pd$b1$.eta, rep(fixef(fr)[["b1:(Intercept)"]], nrow(pd$b1)), tolerance=1e-8, ignore_attr=TRUE)
  # a numeric covariate that varies within a tube is averaged, with a warning
  expect_warning(varyingwarn(fr, rp, "DAS"), "vary within the levels")
})

test_that("COSSAC alternates the steps, never returns to a model of its path, and SCM+ follows on request", {
  set.seed(2)
  msgs <- character()
  cc <- withCallingHandlers(createmodel(fr, method="cossac", covariates=list(b1 ~ trt + A, b3 ~ trt), followup="scm+", progress=FALSE, verbose=TRUE),
                            message=function(m){ msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_s3_class(cc, "gcTMBcreatemodel")
  p <- cc$path
  expect_identical(p$Step[1], "<start>")
  expect_true(all(p$Step %in% c("<start>", "forward", "backward", "final backward", "SCM+ forward", "SCM+ retest", "SCM+ backward")))
  # the thresholds of the paper: added at p < 0.05, removed at p > 0.01, without a final backward step
  expect_identical(c(cc$p.forward, cc$p.backward), c(0.05, 0.01))
  expect_true(all(p[["Pr(>LR)"]][p$Step == "forward"] < 0.05))
  expect_true(all(p[["Pr(>LR)"]][grepl("backward", p$Step)] > 0.01))
  expect_false(any(p$Step == "final backward"))
  # the first iteration starts with the backward step, which has nothing to remove
  expect_match(msgs[2], "Iteration 1, backward: no relation to try")
  expect_true(any(grepl("^Iteration [0-9]+, forward: ", msgs)))
  # each model on the path is there once
  keys <- vapply(p$fform, function(t) modelkey(fforms(if (t == "none") NULL else eval(str2lang(t)))), character(1))
  expect_false(anyDuplicated(keys) > 0)
  # the steps: the relations tried in each iteration, and the screening tests of all
  sc <- attr(cc$steps[["iteration 1"]], "screen")
  expect_setequal(sc$Term, c("b1: trt", "b1: A"))
  tr <- cc$steps[["iteration 1"]]
  expect_true(all(tr$p.screen < 0.3))
  expect_true(all(diff(tr$p.screen[tr$Step == "forward"]) >= 0))
  expect_lte(sum(tr$accepted), 1)
  # b3 has no random effects: the model of COSSAC alone has nothing on b3, SCM+ adds the treatment
  expect_identical(cc$scm, "b3: trt")
  expect_identical(attr(terms(cc$identified$fform$X3), "term.labels"), character())
  expect_true("SCM+ forward" %in% p$Step)
  expect_true("trt" %in% attr(terms(cc$fit$fform$X3), "term.labels"))
  expect_true(any(grepl("^Model identified by COSSAC alone: fform = ", msgs)))
  expect_true(any(grepl("^Model after SCM\\+: fform = ", msgs)))
  expect_output(print(cc), "Identified by COSSAC alone")
  expect_output(print(cc), "After SCM\\+")
})

test_that("COSSAC and SAMBA leave the relations on parameters without random effects out by default", {
  expect_warning(c1 <- createmodel(fr, method="cossac", covariates=list(b1 ~ A, b3 ~ trt), maxsteps=0, progress=FALSE, verbose=FALSE),
                 "left out; followup = \"scm\\+\"")
  expect_null(c1$followup)
  expect_identical(c1$fit, c1$identified)
  expect_output(print(c1), "Left out, as on parameters without random effects")
  expect_warning(s1 <- createmodel(fr, method="samba", covariates=list(b1 ~ A, b3 ~ trt), components="covariates", maxsteps=0,
                                   progress=FALSE, verbose=FALSE), "left out; followup = \"scm\\+\"")
  expect_identical(nrow(s1$path), 1L)
})

test_that("the helpers of SAMBA: blocks of correlated random effects and residual models are identified", {
  # Bell numbers of set partitions
  expect_length(setpartitions(paste0("b", 1:3)), 5)
  expect_length(setpartitions(paste0("b", 1:5)), 52)
  set.seed(4)
  N <- 200
  z <- matrix(rnorm(3*N), N)
  eta <- cbind(b1=z[, 1], b2=0.7*z[, 1] + sqrt(1 - 0.49)*z[, 2], b3=z[, 3])
  b <- blockselect(eta, log(N), 3)
  expect_identical(blockstext(b$best), "(b1, b2) (b3)")
  # blocks of at most 1: the diagonal
  expect_identical(blockstext(blockselect(eta, log(N), 1)$best), "(b1) (b2) (b3)")
  expect_identical(blockstext(list("b2", c("b2", "b1"))), "(b1, b2) (b2)")
  # residuals with sd 0.4 mu^0.5 and continuous-time AR(1) 0.9 per day
  ng <- 80
  tt <- rep(seq(0, 45, by=5), ng)
  g <- rep(seq_len(ng), each=10)
  mu <- 120/(1 + exp(-(tt - 20)/4))
  e <- unlist(lapply(seq_len(ng), function(k){
    z <- numeric(10); z[1] <- rnorm(1)
    for (j in 2:10) z[j] <- 0.9^5*z[j - 1] + sqrt(1 - 0.9^10)*rnorm(1)
    z
  }))
  y <- mu + 0.4*sqrt(mu)*e
  M <- matrix(mu)
  dd <- data.frame(Day=tt, g=factor(g))
  vcs <- c(sambaerrormodels()[1:3], residcands(quote(list(varPower(), varConstPower())), list(varPower(), varConstPower()), "variances", "varFunc"))
  ccs <- residcands(quote(list(NULL, corCAR1(form=~ Day | g), corGaus(form=~ Day | g))), list(NULL, corCAR1(form=~ Day | g), corGaus(form=~ Day | g)),
                    "correlations", "corStruct")
  grid <- expand.grid(v=seq_along(vcs), c=seq_along(ccs))
  fits <- lapply(seq_len(nrow(grid)), function(k) resfitdraws(y, M, dd, vcs[[grid$v[k]]], ccs[[grid$c[k]]], "Day", as.character(g)))
  cr <- vapply(fits, function(f) f$m2ll + log(length(tt))*f$npar, numeric(1))
  best <- which.min(cr)
  expect_identical(vcs[[grid$v[best]]]$label, "varPower()")
  expect_identical(ccs[[grid$c[best]]]$label, "corCAR1(form = ~Day | g)")
  expect_equal(fits[[best]]$var, 0.5, tolerance=0.15)
  expect_equal(plogis(fits[[best]]$cor), 0.9, tolerance=0.05)
  # without a time in the form, the distance is in the order of the observations, as in the fit
  dd$pos <- ave(seq_along(g), g, FUN=seq_along)
  vp <- vcs[[4]]
  f1 <- resfitdraws(y, M, dd, vp, residcands(quote(list(corCAR1(form=~ 1 | g))), list(corCAR1(form=~ 1 | g)), "correlations", "corStruct")[[1]], "Day", as.character(g))
  f2 <- resfitdraws(y, M, dd, vp, residcands(quote(list(corCAR1(form=~ pos | g))), list(corCAR1(form=~ pos | g)), "correlations", "corStruct")[[1]], "Day", as.character(g))
  expect_equal(f1$m2ll, f2$m2ll, tolerance=1e-6)
  # the paper's error models: proportional and combined1 have the power fixed at 1
  expect_identical(vapply(sambaerrormodels(), `[[`, "", "label"), c("constant", "proportional", "combined1", "exponential"))
  expect_identical(fits[[which(grid$v == 2 & grid$c == 1)]]$npar, 1)
  expect_identical(fits[[which(grid$v == 3 & grid$c == 1)]]$npar, 2)
  # the arguments of the refit: the blocks, and the residual model as selected
  st <- list(blocks=list("b1", "b2"), group="Plant", var="constant", cor="uncorrelated")
  ns <- list(blocks=list(c("b1", "b2")), group="Plant", var="varPower()", cor="corCAR1(form = ~Day | Plant)",
             vobj=varPower(), cobj=corCAR1(form=~ Day | Plant), lognormal=FALSE)
  cur <- list(fform=fforms(NULL), family="gaussian")
  ex <- sambaextras(cur, fforms(NULL), st, ns)
  expect_identical(deparse1(ex$rform), "b1 + b2 ~ 1 | Plant")
  expect_s3_class(ex$variance, "varPower")
  expect_s3_class(ex$correlation, "corCAR1")
  expect_null(ex$fform)
  expect_null(ex$family)
  # back to uncorrelated random effects: the double bar, and no variance function or correlation
  ex2 <- sambaextras(cur, fforms(NULL), ns, st)
  expect_identical(deparse1(ex2$rform), "b1 + b2 ~ 1 || Plant")
  expect_true(all(c("variance", "correlation") %in% names(ex2)) && is.null(ex2$variance) && is.null(ex2$correlation))
  # the exponential error model: the lognormal family
  ex4 <- sambaextras(cur, fforms(NULL), st, c(st[1:2], list(var="exponential", cor="uncorrelated", vobj=NULL, lognormal=TRUE)))
  expect_identical(ex4$family, "lognormal")
  # a block and a single one: a list
  st3 <- list(blocks=list(c("b1", "b2"), "b3"), group="Plant", var="constant", cor="uncorrelated")
  ex3 <- sambaextras(cur, fforms(NULL), st, st3)
  expect_identical(deparse1(ex3$rform), "list(b1 + b2 ~ 1 | Plant, b3 ~ 1 | Plant)")
  # the penalty of a covariate as a likelihood ratio test at p < 0.01
  set.seed(5)
  d <- data.frame(x=rnorm(30), f=factor(rep(1:3, 10)))
  d$y <- 0.3*d$x + rnorm(30)
  s <- lmselect(d, "y", character(), c("x", "f"), function(df) qchisq(0.99, df))
  m0 <- lm(y ~ 1, d); m1 <- lm(y ~ f, d)
  expect_equal(s$table$criterion[s$table$terms == "f"], -2*as.numeric(logLik(m1)) + qchisq(0.99, 2), tolerance=1e-10)
})

test_that("SAMBA selects the covariates, the blocks and the residual model, and reports the model it identified", {
  set.seed(2)
  msgs <- character()
  sa <- withCallingHandlers(createmodel(fr, method="samba", covariates=b1 ~ trt + A, progress=FALSE, verbose=TRUE),
                            message=function(m){ msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  p <- sa$path
  # by BICc, as in the paper; the correlation of the residuals by default among uncorrelated and corCAR1
  # in the time variable within the grouping factor of the random effects
  expect_identical(sa$criterion, "BICc")
  expect_identical(sa$components, c("covariates", "ranef", "variance", "autocorrelation"))
  expect_true(all(c("ranef", "variance", "correlation") %in% names(p)))
  it <- p$Step == "<start>" | grepl("^iteration", p$Step)
  # the result is the last model of the path, as in the paper
  expect_identical(sa$selected, sum(it))
  expect_equal(as.numeric(logLik(sa$identified)), p$logLik[sum(it)])
  expect_match(sa$stop$samba, "current model again|fitted before|maxsteps|failed")
  expect_true(any(grepl("^Iteration 1: (the draws select|no change)", msgs)))
  # one refit per iteration that changes the model
  flat <- gsub("\n *", " ", msgs)
  expect_identical(sum(grepl("^Iteration [0-9]+: refitted, BICc [0-9.]+", flat)), sum(it) - 1L)
  st <- sa$steps[["iteration 1"]]
  expect_true(all(c("b1", "random effects", "residuals") %in% names(st)))
  expect_setequal(st$b1$terms, c("none", "trt", "A", "trt + A"))
  cr <- st$residuals$criterion
  expect_true(all(diff(cr[is.finite(cr)]) >= 0))
  expect_setequal(st$residuals$variance, c("constant", "proportional", "combined1", "exponential"))
  expect_setequal(st$residuals$correlation, c("uncorrelated", paste0("corCAR1(form = ~", deparse1(fr$formula[[3]]), " | ", fr$reterms[[1]]$group, ")")))
  # no correlation of the random effects in the first iteration
  expect_false(any(grepl(",", st[["random effects"]]$blocks)))
  # the final model has the structure of its row of the path
  last <- p[sum(it), ]
  expect_true(last$variance %in% c("constant", "proportional", "combined1", "exponential"))
  expect_true(last$correlation %in% st$residuals$correlation)
  expect_true(any(grepl("^Model identified by SAMBA alone: fform = ", msgs)))
  expect_output(print(sa), "Identified by SAMBA alone")
  # maxsteps = 0: no iteration, the starting model
  s0 <- createmodel(fr, method="samba", covariates=b1 ~ A, maxsteps=0, progress=FALSE, verbose=FALSE)
  expect_identical(nrow(s0$path), 1L)
})

test_that("the arguments of COSSAC and SAMBA are checked, and trace still works", {
  expect_error(createmodel(fr, method="samba", covariates=~ trt, p.screen=c(0.3, 0.01)), "p.screen .*not used by method = \"samba\"")
  expect_error(createmodel(fr, method="samba", components="nothing"), "components must be")
  expect_error(createmodel(fr, method="samba", components="covariates"), "needs the candidate relations")
  # SAMBA selects by a criterion, not by p-values; the residual correlation needs candidates
  expect_error(createmodel(fr, method="samba", covariates=~ trt, criterion="p"), "selects by criterion")
  expect_error(createmodel(fr, method="samba", covariates=~ trt, components="covariates", correlations=list(corCAR1())), "components leaves out")
  expect_error(createmodel(fr, method="scm", covariates=~ trt, variances=list(varPower())), "variances .*not used by method = \"scm\"")
  expect_error(createmodel(fr, method="cossac", covariates=~ trt, exploratory=~ trt), "exploratory .*not used by method = \"cossac\"")
  expect_error(createmodel(fr, method="cossac", covariates=~ trt, components="ranef"), "components .*not used by method = \"cossac\"")
  expect_error(createmodel(fr, method="cossac", covariates=~ trt, followup="yes"), "followup must be")
  expect_error(createmodel(fit, followup="scm+"), "followup .*not used by method = \"drop\"")
  expect_error(createmodel(fr, method="cossac", covariates=~ trt, p.screen=0.3), "p.screen must be two numbers")
  expect_error(createmodel(fr, method="cossac", covariates=~ trt, nsamples=0), "nsamples must be")
  expect_error(createmodel(fr, method="cossac", covariates=b3 ~ trt), "none of the candidate relations")
  expect_error(createmodel(fr, method="cossac"), "needs the candidate relations")
  # one level of random effects only: a second grouping factor is an error
  fd2 <- fd
  fd2$Pair <- factor(fd2$Tube_ID %/% 2)
  f2 <- gcTMB(Height ~ DAS, rform=list(b1 ~ 1 | Tube_ID, b1 ~ 1 | Pair), data=fd2, control=list(sdreport=FALSE))
  for (m in c("cossac", "samba"))
    expect_error(createmodel(f2, method=m, covariates=b1 ~ trt), "single level of random effects .*Tube_ID, Pair")
  expect_error(createmodel(fit, nsamples=5), "nsamples .*not used by method = \"drop\"")
  expect_warning(ct <- createmodel(fit, maxsteps=0, progress=FALSE, trace=FALSE), "trace is now called verbose")
  expect_identical(nrow(ct$path), 1L)
})

test_that("covariates as a character vector of terms: every estimated parameter, or one named as \"b1: A\"", {
  keys <- function(x) sort(unname(relationkeys(x, f0, "covariates")))
  expect_identical(keys(c("trt", "A", "B", "A:B")), keys(~ trt + A*B))
  expect_identical(keys("A*B"), keys(~ A*B))
  expect_identical(keys(c("b1: A", "b2:B:A")), keys(list(b1 ~ A, b2 ~ B:A)))
  # the same path as with the formula
  s1c <- createmodel(f0, method="scm", covariates=c("trt", "A", "B", "A:B"), progress=FALSE, verbose=FALSE)
  expect_identical(s1c$path$fform, s1$path$fform)
  expect_equal(s1c$path$logLik, s1$path$logLik, tolerance=1e-6)
  # exploratory in the same form
  se <- createmodel(f0, method="scm+", covariates=c("trt", "A"), exploratory="b2: A", progress=FALSE, verbose=FALSE)
  expect_identical(unname(se$exploratory), "b2: A")
})

test_that("a mechanistic term outside the base model extends it before SCM, and stays", {
  expect_warning(sm <- createmodel(f0, method="scm", covariates=c("A", "B"), mechanistic=b1 ~ trt, progress=FALSE, verbose=FALSE),
                 "base model is extended to fform = b1 ~ trt")
  # the path starts from the extended model, which keeps trt on b1
  ext <- refit(f0, fform=b1 ~ trt)
  expect_equal(sm$path$logLik[1], as.numeric(logLik(ext)), tolerance=1e-4)
  expect_true("trt" %in% attr(terms(sm$fit$fform[[1]]), "term.labels"))
  # an interaction brings the terms it contains
  expect_warning(createmodel(f0, method="scm", covariates="trt", mechanistic=b1 ~ A:B, maxsteps=0, progress=FALSE, verbose=FALSE),
                 "b1: A, b1: B, b1: A:B are not in the model")
})

test_that("an interaction that contains an exploratory term is searched with the exploratory relations", {
  expect_message(se <- createmodel(f0, method="scm", covariates=~ trt + A*B, exploratory=b1 ~ A, maxsteps=0,
                                   progress=FALSE, verbose=TRUE),
                 "Searched with the exploratory relations")
  expect_setequal(se$exploratory, c("b1: A", "b1: A:B"))
  # the interactions of the other parameters stay in the first stage
  expect_false("b2: A:B" %in% se$exploratory)
})

test_that("verbose says why a refit is not used", {
  # the main reason, short: the error, or the first reason of converged() without its details
  expect_identical(failkey("Error in nlminb: NA/NaN gradient evaluation"), "error: Error in nlminb: NA/NaN gradient evaluation")
  expect_lte(nchar(failkey(paste(rep("long", 100), collapse=" "))), nchar("error: ") + 60)
  expect_warning(fb <- gcTMB(Height ~ DAS, fform=b1 ~ trt, data=fd, control=list(iter.max=2)), "did not converge")
  kb <- failkey(fb)
  expect_true(nchar(kb) > 0 && nchar(kb) < 80 && !grepl("[:;]", kb))
  expect_match(fitoutcome(f0), "^BICc [0-9.]+$")
  expect_match(fitoutcome(fb), "^did not converge \\(")
  expect_match(fitoutcome("Error in x"), "^failed \\(error: Error in x\\)$")
  # the refits of a step grouped by reason: one line per reason with the terms it hit
  msg <- tryCatch(vfailed("Forward step 1", list(fb, "Error in x", fb), c("b1: trt", "b2: trt", "b3: trt")), message=function(m) conditionMessage(m))
  ln <- strsplit(sub("\n$", "", msg), "\n")[[1]]
  expect_match(ln[1], "^Forward step 1: 3 refits not considered, as they failed or did not converge:$")
  expect_length(ln, 3)
  expect_true(any(startsWith(ln, paste0("  ", kb)) & endsWith(ln, ": b1: trt, b3: trt")))
  expect_true(any(ln == "  error: Error in x: b2: trt"))
  # the labels of the candidate residual models of SAMBA: their names, their expressions, or the plain ones
  vc <- residcands(quote(list(varPower(), pw=varExp(), NULL, "lognormal")), list(varPower(), pw=varExp(), NULL, "lognormal"), "variances", "varFunc")
  expect_identical(vapply(vc, `[[`, "", "label"), c("varPower()", "pw", "constant", "exponential"))
  expect_identical(vapply(vc, function(v) v$lognormal, TRUE), c(FALSE, FALSE, FALSE, TRUE))
  expect_error(residcands(quote(list(1)), list(1), "variances", "varFunc"), "not a variance function")
})

test_that("summary() gives the history of the selection: each candidate model and what became of it", {
  # backward elimination: one table per round, the term dropped first and matching the path
  sm <- summary(cm)
  expect_s3_class(sm, "summary.gcTMBcreatemodel")
  h <- sm$history
  p <- cm$path
  expect_setequal(unique(h$Step), paste("round", seq_along(cm$drop1)))
  for (r in seq_along(cm$drop1)){
    hr <- h[h$Step == paste("round", r), ]
    expect_setequal(hr$Candidate, rownames(cm$drop1[[r]])[-1])
    if (r < nrow(p)){
      expect_identical(hr$Candidate[1], p$Dropped[r + 1])
      expect_identical(hr$Outcome, c("dropped", rep("kept", nrow(hr) - 1)))
      expect_equal(hr[["Pr(>LR)"]][1], p[["Pr(>LR)"]][r + 1])
      # the others by p-value, largest first
      expect_false(is.unsorted(rev(hr[["Pr(>LR)"]][-1])))
    } else expect_true(all(hr$Outcome == "kept"))
  }
  expect_identical(unname(sm$results[nrow(p) - 1]), paste0("dropped ", p$Dropped[nrow(p)], " (p = ", format.pval(p[["Pr(>LR)"]][nrow(p)], digits=3), ")"))
  expect_identical(unname(sm$results[length(cm$drop1)]), "nothing dropped")
  out <- paste(capture.output(print(sm)), collapse="\n")
  expect_match(out, "Selection history", fixed=TRUE)
  expect_match(out, "Round 1", fixed=TRUE)
  expect_match(out, "=> dropped b1: A:B", fixed=TRUE)
  expect_match(out, "optimistic", fixed=TRUE)
  # SCM: the forward steps add the smallest p-value, the backward ones keep or remove; one row each
  # for the path, and the SCM+ steps that try the candidates set aside say so
  for (s in list(s1, s2)){
    h <- summary(s)$history
    taken <- h[h$Outcome %in% c("added", "removed"), ]
    expect_identical(taken$Candidate, s$path$Term[-1])
    expect_identical(sum(h$Outcome == "added"), sum(s$path$Step %in% c("forward", "retest")))
    for (st in grep("^forward", unique(h$Step), value=TRUE)){
      hs <- h[h$Step == st, ]
      expect_setequal(hs$Candidate, rownames(s$steps[[st]])[-1])
      expect_false(is.unsorted(hs[["Pr(>LR)"]][hs$Outcome != "failed"]))
    }
  }
  s2s <- summary(s2)
  retest <- names(Filter(function(t) isTRUE(attr(t, "retest")), s2$steps))
  expect_identical(names(s2s$notes), retest)
  # top: the candidate taken stays, the others are counted
  out <- capture.output(print(summary(s1, top=1)))
  expect_true(any(grepl("^  \\.\\.\\. and [0-9]+ more \\([0-9]+ not added; top = 1\\)", out)))
  expect_true(any(grepl("added *$", out)))
  expect_error(summary(s1, top=0), "top must be")
  # in colour, the rows taken are green, those discarded red
  old <- options(gcTMB.colour=TRUE)
  out <- capture.output(print(summary(cm)))
  options(old)
  expect_true(any(grepl("^\033\\[32m  b1: A:B .*dropped", out)))
  expect_true(any(grepl("^\033\\[31m  .*kept", out)))
})

test_that("summary() of COSSAC lists the relations tried, not tried and screened out, and of SAMBA each table", {
  set.seed(2)
  cc <- createmodel(fr, method="cossac", covariates=list(b1 ~ trt + A, b3 ~ trt), followup="scm+", progress=FALSE, verbose=FALSE)
  h <- summary(cc)$history
  it <- h[grepl("^iteration", h$Step), ]
  expect_true(all(it$Outcome %in% c("added", "removed", "not added", "kept", "failed", "on the path", "not tried", "screened out")))
  expect_true(all(grepl("^[+-] ", it$Candidate)))
  # every relation of the screening of each iteration, once
  for (s in grep("^iteration", names(cc$steps), value=TRUE))
    expect_setequal(it$Candidate[it$Step == s], paste(ifelse(attr(cc$steps[[s]], "screen")$Step == "forward", "+", "-"), attr(cc$steps[[s]], "screen")$Term))
  expect_identical(sum(it$Outcome %in% c("added", "removed")), sum(cc$path$Step %in% c("forward", "backward")))
  expect_identical(h$Candidate[h$Outcome == "added" & grepl("^SCM", h$Step)], cc$path$Term[grepl("^SCM\\+ (forward|retest)", cc$path$Step)])
  set.seed(2)
  sa <- createmodel(fr, method="samba", covariates=b1 ~ trt + A, progress=FALSE, verbose=FALSE)
  ss <- summary(sa)
  h <- ss$history
  expect_setequal(unique(h$Component), c("covariates of b1", "blocks of correlated random effects", "residual model (variance, correlation)"))
  for (s in names(sa$steps)) for (cn in unique(h$Component[h$Step == s])){
    hc <- h[h$Step == s & h$Component == cn, ]
    # one selected, the first, with the smallest criterion
    expect_identical(hc$Outcome[1], "selected")
    expect_true(all(hc$Outcome[-1] %in% c("not selected", "failed")))
    expect_false(is.unsorted(hc$criterion[is.finite(hc$criterion)]))
  }
  refits <- grep("^iteration", sa$path$Step, value=TRUE)
  expect_true(all(startsWith(ss$results[refits], "refitted with ")))
  expect_identical(unname(ss$results[length(ss$results)]), paste0("stopped: ", sa$stop$samba))
  out <- paste(capture.output(print(ss)), collapse="\n")
  expect_match(out, "residual model (variance, correlation):", fixed=TRUE)
  expect_match(out, "Identified by SAMBA alone", fixed=TRUE)
})
