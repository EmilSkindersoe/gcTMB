test_that("closestname reads British and American spellings silently and close typos with a note", {
  expect_equal(closestname("color", c("colour", "linetype")), list(name="colour", spelling=TRUE))
  expect_equal(closestname("optimizer", c("optimiser", "iter.max")), list(name="optimiser", spelling=TRUE))
  expect_equal(closestname("centre", c("center")), list(name="center", spelling=TRUE))
  # one edit from 3 letters, two (e.g. two letters swapped) from 4 letters
  expect_equal(closestname("modle", c("model", "data")), list(name="model", spelling=FALSE))
  expect_equal(closestname("tpye", c("type", "which")), list(name="type", spelling=FALSE))
  expect_equal(closestname("fx", c("fix")), NULL)
  expect_equal(closestname("abc", c("abcdef")), NULL)
  # a known name, or none close: left as it is
  expect_null(closestname("model", c("model")))
  expect_null(closestname("blah", c("model", "data")))
  # equally close to two known names: an error that names both
  expect_error(closestname("lat", c("bat", "cat"), where="f(): "), "f\\(\\): argument lat is not known; did you mean bat or cat\\?")
})

test_that("fixnames renames with a message for typos and none for spellings", {
  expect_message(nm <- fixnames(c("modle", "data"), c("model", "data"), "gcTMB"), "gcTMB\\(\\): argument modle was read as model")
  expect_equal(nm, c("model", "data"))
  expect_silent(nm <- fixnames(c("color", ""), c("colour"), "viewcurves"))
  expect_equal(nm, c("colour", ""))
  # a name already given is not a target
  expect_equal(fixnames(c("type", "tpye"), c("type", "which"), "plot"), c("type", "tpye"))
})

test_that("misspelled arguments of gcTMB(), its control list and its methods are read as the closest", {
  d <- subset(FabaHeights26, Plant_ID %in% unique(Plant_ID)[1:20])
  expect_message(fit <- gcTMB(Height ~ DAS, data=d, modle="hill"), "argument modle was read as model")
  expect_equal(fit$call$model, "hill")
  # the call keeps gcTMB() with the corrected name, for print() and refit()
  expect_identical(fit$call[[1]], as.name("gcTMB"))
  expect_true("model" %in% names(fit$call))
  expect_error(gcTMB(Height ~ DAS, data=d, blah=3), "unused argument \\(blah = 3\\)")
  expect_message(f2 <- gcTMB(Height ~ DAS, data=d, control=list(restrat=TRUE, optimizer="nlminb")),
                 "control restrat was read as restart")
  expect_equal(gcTMBcontrol(optimizer="nlminb")$optimiser, "nlminb")
  expect_error(gcTMBcontrol(foo=1), "unused argument")
  expect_message(ci <- confint(fit, levl=0.9), "confint\\(\\): argument levl was read as level")
  expect_equal(ci, confint(fit, level=0.9))
  expect_message(r <- refit(fit, fixx=c(b5=FALSE)), "refit\\(\\): argument fixx was read as fix")
  expect_true("fix" %in% names(r$call))
  expect_message(anova(fit, f2, tset="LR"), "anova\\(\\): argument tset was read as test")
  pdf(NULL)
  on.exit(dev.off())
  expect_message(p <- plot(fit, tpye="curves"), "plot\\(\\): argument tpye was read as type")
  # an argument close to none is still reported as unused
  expect_warning(summary(fit, digts=2), "argument digts is not used by summary")
  # viewcurves: the American spelling of colour, silently
  expect_silent(vc <- viewcurves(d, DAS, Height, Plant_ID, covariates=Genotype, color=Genotype,
                                 output="jpeg", outliers=0, file=tempfile(fileext=".jpg")))
  expect_equal(vc$curves$labels$colour, "Genotype")
  expect_error(viewcurves(d, DAS, Height, Plant_ID, blah=1), "unused argument")
})

test_that("nsim without a bootstrap method asks whether the bootstrap was meant", {
  d <- subset(FabaHeights26, Plant_ID %in% unique(Plant_ID)[1:20])
  fit <- gcTMB(Height ~ DAS, data=d)
  expect_message(confint(fit, nsim=10), "nsim is the number of bootstrap fits and is not used with method = \"wald\"; did you mean method = \"boot\"\\?")
  fit2 <- fit
  expect_message(anova(fit, fit2, nsim=10), "test = \"LR\"; did you mean test = \"boot\"")
  expect_silent(confint(fit))
  expect_silent(nsimunused(quote(f(nsim=10)), "method", "boot"))
})

test_that("gcTMB options are read under the other spelling silently and under a typo with a note once", {
  old <- options(gcTMB.colour=NULL, gcTMB.color=FALSE, gcTMB.paralel=NULL, gcTMB.parallel=NULL)
  on.exit(options(old), add=TRUE)
  expect_false(gcTMBoption("gcTMB.colour"))
  expect_false(usecolour("output"))
  options(gcTMB.color=NULL, gcTMB.paralel=3)
  rm(list=ls(optionnotes), envir=optionnotes)
  expect_message(v <- gcTMBoption("gcTMB.parallel"), "options\\(gcTMB.paralel\\) was read as gcTMB.parallel")
  expect_equal(v, 3)
  expect_silent(gcTMBoption("gcTMB.parallel"))
  # an option that is set wins, and a default is kept
  options(gcTMB.parallel=FALSE)
  expect_false(gcTMBoption("gcTMB.parallel"))
  expect_equal(gcTMBoption("gcTMB.print.max", 100), 100)
})
