fit <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)

test_that("fixef, ranef, VarCorr and sigma agree with the fit", {
  fe <- fixef(fit)
  expect_equal(names(fe), c("b1:(Intercept)", "b2:(Intercept)", "b3:(Intercept)"))
  expect_equal(unname(fe), unname(coef(fit)[1:3]))
  re <- ranef(fit)$Plant_ID
  expect_equal(colnames(re), c("b1", "b2"))
  # the parameters of a plant are the fixed effects plus its random effects
  pp <- predict(fit, newdata=data.frame(Plant_ID=rownames(re)[1:3]), type="parameters")
  expect_equal(unname(pp[, 1:2]), unname(sweep(as.matrix(re[1:3, ]), 2, fe[1:2], "+")))
  vc <- VarCorr(fit)$Plant_ID
  expect_equal(unname(sqrt(diag(vc))), unname(exp(coef(fit)[c("log_sd:b1|Plant_ID", "log_sd:b2|Plant_ID")])))
  expect_equal(sigma(fit), unname(exp(coef(fit)["log_sigma"])))
  expect_equal(attr(VarCorr(fit), "sc"), sigma(fit))
  expect_length(corpars(fit), 0)
  expect_length(varpars(fit), 0)
})

test_that("VarCorr gives the coefficients of variation of the random effects", {
  # identity link, no covariates: the standard deviation over the parameter of the population curve
  vc <- VarCorr(fit)$Plant_ID
  expect_equal(attr(vc, "cv"), attr(vc, "stddev")/fixef(fit)[1:2], ignore_attr=TRUE)
  expect_named(attr(vc, "cv"), c("b1", "b2"))
  # covariates in fform: averaged over the levels, each with its own population parameter
  d <- FabaHeights25
  fc <- suppressWarnings(gcTMB(Height ~ DAS, fform=b1 ~ Treatment, rform=b1 ~ 1 | Plant_ID, data=d,
                               control=list(sdreport=FALSE)))
  b1 <- predict(fc, newdata=data.frame(Treatment=levels(d$Treatment)), random=FALSE, type="parameters")[, "b1"]
  np <- tapply(d$Plant_ID, d$Treatment, function(p) length(unique(p)))
  vcc <- VarCorr(fc)$Plant_ID
  expect_equal(unname(attr(vcc, "cv")), sum(np*attr(vcc, "stddev")/b1)/sum(np))
  # log link: the coefficient of variation is the standard deviation; random slopes get NA
  set.seed(1)
  d$x <- rnorm(nrow(d))
  fl <- suppressWarnings(gcTMB(Height ~ DAS, link=c(b1="log"), rform=b1 ~ x | Plant_ID, data=d,
                               control=list(sdreport=FALSE)))
  vcl <- VarCorr(fl)$Plant_ID
  expect_equal(unname(attr(vcl, "cv")[1]), unname(attr(vcl, "stddev")[1]))
  expect_true(all(is.na(attr(vcl, "cv")[-1])))
})

test_that("VarCorr of nested random effects has a matrix and coefficients of variation for each level", {
  d <- FabaHeights25
  d$Block <- factor(d$Treatment)
  fn <- suppressWarnings(gcTMB(Height ~ DAS, rform=b1 ~ 1 | Block/Plant_ID, data=d, control=list(sdreport=FALSE)))
  vn <- VarCorr(fn)
  expect_named(vn, c("Plant_ID:Block", "Block"))
  for (t in names(vn)) expect_equal(attr(vn[[t]], "cv"), attr(vn[[t]], "stddev")/fixef(fn)[1], ignore_attr=TRUE)
})

test_that("fixef includes coefficients fixed by the user", {
  fr <- gcTMB(Height ~ DAS, data=FabaHeights25, start=c(b5=4))
  expect_equal(unname(fixef(fr)["b5:(Intercept)"]), 4)
  expect_false("b5:(Intercept)" %in% names(fixef(fit)))
})

test_that("criteria computes the information and goodness-of-fit criteria", {
  f0 <- gcTMB(Height ~ DAS, data=FabaHeights25)
  cr <- criteria(mixed=fit, fixed=f0)
  expect_equal(rownames(cr), c("mixed", "fixed"))
  expect_equal(cr$AIC, c(AIC(fit), AIC(f0)))
  expect_equal(cr$BIC, c(BIC(fit), BIC(f0)))
  r <- residuals(fit, type="response")
  expect_equal(cr$RMSE.c[1], sqrt(mean(r^2)))
  expect_equal(cr$ME.c[1], mean(r))
  # without random effects: conditional equals marginal, no conditional RTSE
  expect_equal(cr$R2.c[2], cr$R2.m[2])
  expect_true(is.na(cr$RTSE.c[2]))
  expect_equal(criteria(list(a=fit, b=f0)), cr, ignore_attr=TRUE)
  sel <- criteria(mixed=fit, fixed=f0, which=c("AIC", "R2", "RMSE.m"))
  expect_equal(names(sel), c("AIC", "R2.c", "R2.m", "RMSE.m"))
  expect_equal(sel, cr[names(sel)])
  expect_error(criteria(fit, which="nonsense"), "unknown criteria")
  # the small-sample corrections, suffix sc
  k <- attr(logLik(fit), "df")
  n <- nobs(fit)
  expect_equal(cr$AICsc[1], AIC(fit) + 2*k*(k + 1)/(n - k - 1))
  expect_equal(cr$BICsc[1], BIC(fit) + k*(k + 2)*log(n)/(n - k - 2))
  # without random effects BICc is BIC
  expect_equal(cr$BICc[2], cr$BIC[2])
})

test_that("BICc penalises the parameters with random effects by the number of individuals (Delattre et al. 2014)", {
  # one level: the coefficients and variances of b1 and b2 by log N, b3 and sigma by log n
  k <- attr(logLik(fit), "df")
  n <- nobs(fit)
  N <- length(unique(FabaHeights25$Plant_ID))
  expect_equal(criteria(fit)$BICc, -2*as.numeric(logLik(fit)) + 5*log(N) + 2*log(n))
  # several levels: plants within plots, b1 with plot and plant random effects; all coefficients of
  # b1 (Genotype of the plots and a covariate of the plants) by the term with the fewest levels, the
  # plots; a covariate on b3 (no random effects) by n; each variance by the levels of its term
  # a quarter of FabaHeights26 (helper-sim.R): 16 plots, 80 plants
  d <- faba26q
  set.seed(1)
  pv <- setNames(rnorm(length(unique(d$Plant_ID))), unique(d$Plant_ID))
  d$x <- pv[as.character(d$Plant_ID)]
  fn <- suppressWarnings(gcTMB(Height ~ DAS, fform=list(b1 ~ Genotype + x, b3 ~ Soil),
                               rform=b1 ~ 1 | Plot_ID/Plant_ID, data=d, control=list(sdreport=FALSE)))
  k <- attr(logLik(fn), "df")
  n <- nobs(fn)
  Np <- length(unique(d$Plot_ID))
  Npl <- length(unique(d$Plant_ID))
  # 11 parameters. b1: intercept, 3 Genotype coefficients and x by the plots; b2 and the 2 of b3 by n;
  # one variance per level; sigma by n
  pen <- 5*log(Np) + 3*log(n) + log(Npl) + log(Np) + 1*log(n)
  expect_equal(k, 11)
  expect_equal(criteria(fn)$BICc, -2*as.numeric(logLik(fn)) + pen)
})

test_that("the generics work with and without nlme, for gcTMB and nlme fits", {
  skip_if_not_installed("nlme")
  fe <- gcTMB::fixef(fit)
  expect_equal(nlme::fixef(fit), fe)
  expect_equal(nlme::VarCorr(fit), gcTMB::VarCorr(fit))
  lf <- nlme::lme(Height ~ DAS, random=~1 | Plant_ID, data=FabaHeights25)
  expect_equal(gcTMB::fixef(lf), nlme::fixef(lf))
  expect_equal(gcTMB::ranef(lf), nlme::ranef(lf))
})

test_that("fixef, ranef and VarCorr of an object that is not a fit stop with an error instead of recursing", {
  # these went to the generics of nlme, which found the default methods of gcTMB again: C stack overflow
  for (o in list(Height ~ DAS, 1:3, FabaHeights25[1:5, ])){
    expect_error(fixef(o), "extracts from a fitted model", fixed=TRUE)
    expect_error(ranef(o), "extracts from a fitted model", fixed=TRUE)
    expect_error(VarCorr(o), "extracts from a fitted model", fixed=TRUE)
  }
  skip_if_not_installed("nlme")
  fl <- nlme::lme(distance ~ age, random=~ 1 | Subject, data=nlme::Orthodont)
  expect_equal(fixef(fl), nlme::fixef(fl))
  expect_equal(ranef(fl), nlme::ranef(fl))
  skip_if_not_installed("lme4")
  fm <- lme4::lmer(Reaction ~ Days + (1 | Subject), data=lme4::sleepstudy)
  expect_equal(fixef(fm), lme4::fixef(fm))
  expect_equal(ranef(fm), lme4::ranef(fm))
  expect_equal(VarCorr(fm), lme4::VarCorr(fm))
})
