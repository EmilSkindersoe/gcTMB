test_that("fitmodels fits each model as gcTMB does, and ranks them", {
  fits <- fitmodels(Height ~ DAS, data=FabaHeights25, models=c("logistic", richards="logistic", "gompertz"),
                    fix=list(richards=c(b5=FALSE)), link=list(richards=c(b5="log")), parallel=FALSE, progress=FALSE)
  expect_s3_class(fits, "gcTMBmodels")
  expect_equal(names(fits), c("logistic", "richards", "gompertz"))
  g <- gcTMB(Height ~ DAS, data=FabaHeights25, model="gompertz")
  expect_equal(coef(fits[["gompertz"]]), coef(g))
  expect_equal(summary(fits[["gompertz"]])$coefficients, summary(g)$coefficients)
  expect_equal(predict(fits[["gompertz"]], se.fit=TRUE), predict(g, se.fit=TRUE))
  # the call names the data, so that refit works
  expect_identical(fits[["gompertz"]]$call$data, quote(FabaHeights25))
  expect_s3_class(refit(fits[["gompertz"]], model="logistic"), "gcTMB")
  # richards: the logistic curve under another label, with b5 estimated on the log scale
  expect_equal(fits[["richards"]]$model, "logistic")
  expect_false(fits[["richards"]]$fix[5])
  # no shorthand: "richards" is not a model
  expect_match(attr(fitmodels(Height ~ DAS, data=FabaHeights25, models=c("logistic", "richards"), parallel=FALSE, progress=FALSE),
                    "criteria")["richards", "converged"], "Unknown model")
  expect_equal(fits[["richards"]]$link[["b5"]], "log")
  # the criteria, and the table ranked by AIC
  tab <- attr(fits, "criteria")
  expect_equal(tab$AIC, criteria(fits)$AIC)
  expect_equal(criteria(fits), criteria(logistic=fits[[1]], richards=fits[[2]], gompertz=fits[[3]]))
  out <- capture.output(print(fits))
  expect_true(any(grepl("ranked by AIC", out)))
  # the columns of the table (printed over several lines in a narrow console)
  expect_true(all(c("deltaAIC", "CCC.m", "CCC.c", "RMSE.m", "RMSE.c", "ME.m", "ME.c") %in% names(modelstable(fits))))
  rows <- out[grep("^ (logistic|richards|gompertz) ", out)]
  expect_equal(sub("^ ([a-z]+) .*", "\\1", rows), rownames(tab)[order(tab$AIC)])
  expect_true(any(grepl("richards  logistic; fix c(b5 = FALSE); link c(b5 = \"log\")", out, fixed=TRUE)))
  sel <- selectedmodels(fits)
  expect_equal(sel[["AIC"]], rownames(tab)[which.min(tab$AIC)])
  expect_equal(sel[["CCC.m"]], rownames(tab)[which.max(tab$CCC.m)])
  # another ranking: larger is better for CCC
  fc <- fitmodels(Height ~ DAS, data=FabaHeights25, models=c("logistic", "gompertz"), rank="CCC.m", parallel=FALSE, progress=FALSE)
  expect_true(any(grepl("ranked by CCC.m", capture.output(print(fc)))))
  expect_error(fitmodels(Height ~ DAS, data=FabaHeights25, models="logistic", rank="XYZ", parallel=FALSE, progress=FALSE), "rank must be")
})

test_that("fform, fix, link and start can be given for each model", {
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  # named by the labels: the others get the default
  f <- fitmodels(Height ~ DAS, data=d, models=c(a="logistic", b="logistic", c="gompertz"),
                 fform=list(b=b1 ~ trt, c=b1 ~ trt), fix=list(c(b4=FALSE), NULL, NULL), parallel=FALSE, progress=FALSE)
  expect_equal(length(coef(f[["a"]])), 5)
  expect_false(f[["a"]]$fix[4])
  expect_equal(coef(f[["b"]]), coef(gcTMB(Height ~ DAS, fform=b1 ~ trt, data=d)))
  expect_equal(coef(f[["c"]]), coef(gcTMB(Height ~ DAS, fform=b1 ~ trt, data=d, model="gompertz")))
  # a list of formulas of another length is the same for all the models, as in gcTMB
  f2 <- fitmodels(Height ~ DAS, data=d, models=c("logistic", "gompertz", "hill"), fform=list(b1 ~ trt, b2 ~ trt), parallel=FALSE, progress=FALSE)
  expect_equal(coef(f2[["hill"]]), coef(gcTMB(Height ~ DAS, fform=list(b1 ~ trt, b2 ~ trt), data=d, model="hill")))
  expect_equal(coef(f2[["logistic"]]), coef(gcTMB(Height ~ DAS, fform=list(b1 ~ trt, b2 ~ trt), data=d)))
  # beta_capped beside the sigmoid curves with an estimated b4
  f3 <- fitmodels(Height ~ DAS, data=d, models=c("logistic", "beta_capped"), fix=list(c(b4=FALSE), NULL), parallel=FALSE, progress=FALSE)
  expect_false(f3[["logistic"]]$fix[4])
  expect_error(fitmodels(Height ~ DAS, data=d, models=c("logistic", "gompertz", "hill"), fix=list(NULL, NULL), parallel=FALSE, progress=FALSE),
               "fix must be the same for all models")
})

test_that("a failed fit is kept as its error and not ranked; subsetting and plot", {
  f <- fitmodels(Height ~ DAS, data=FabaHeights25, models=c("logistic", "nosuchmodel", "gompertz"), parallel=FALSE, progress=FALSE)
  expect_type(f[["nosuchmodel"]], "character")
  expect_match(attr(f, "criteria")["nosuchmodel", "converged"], "the fit failed: Unknown model")
  out <- capture.output(print(f))
  expect_true(any(grepl("Not converged or failed, not ranked", out)))
  expect_equal(rownames(criteria(f)), c("logistic", "gompertz"))
  s <- f[c("gompertz", "logistic")]
  expect_s3_class(s, "gcTMBmodels")
  expect_equal(rownames(attr(s, "criteria")), c("gompertz", "logistic"))
  p <- plot(f)
  expect_s3_class(p, "ggplot")
  expect_equal(levels(p$layers[[2]]$data$model), c("logistic", "gompertz"))
})

test_that("fitmodels runs the fits in parallel, with the same results", {
  skip_on_cran()
  skip_if_not_installed("future.apply")
  oplan <- future::plan(future::multisession, workers=2)
  on.exit(future::plan(oplan))
  fp <- fitmodels(Height ~ DAS, data=FabaHeights25, models=c("logistic", "gompertz"), progress=FALSE)
  fs <- fitmodels(Height ~ DAS, data=FabaHeights25, models=c("logistic", "gompertz"), parallel=FALSE, progress=FALSE)
  expect_equal(attr(fp, "criteria"), attr(fs, "criteria"))
  expect_equal(summary(fp[["gompertz"]])$coefficients, summary(fs[["gompertz"]])$coefficients)
})

test_that("fits that run one after another give a message when they would take more than a minute", {
  expect_message(serialmessage(100, 250, "bootstrap fits"), "the 100 bootstrap fits take about 4 min one after another")
  expect_silent(serialmessage(100, 50, "bootstrap fits"))
  expect_message(serialmessage(1000, 7300), "2.0 h")
})
