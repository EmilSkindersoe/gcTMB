# random as the names of grouping factors in predict, fitted and plot; the notes of converged(); the
# small-sample notes of summary() and anova()

nestedfit <- function(fform=b1 ~ 1){
  d <- FabaHeights25
  d$Block <- factor(d$Treatment)
  # blocks that differ clearly, so that their random effects are not zero
  d$Height <- d$Height*c(0.7, 0.85, 1, 1.15, 1.3)[as.integer(d$Block)]
  suppressWarnings(gcTMB(Height ~ DAS, fform=fform, rform=b1 ~ 1 | Block/Plant_ID, data=d))
}

test_that("random takes the names of grouping factors: the random effect terms of those factors", {
  fn <- nestedfit()
  d <- fn$data
  pall <- predict(fn, random=TRUE)
  pnone <- predict(fn, random=FALSE)
  # both factors of the nested term: the same as TRUE
  expect_equal(predict(fn, random=c("Block", "Plant_ID")), pall)
  # the blocks only: the plants count as new groups, without their random effects
  pblock <- predict(fn, random="Block")
  nd <- d
  nd$Plant_ID <- "not fitted"
  expect_equal(pblock, suppressWarnings(predict(fn, newdata=nd, random=TRUE)))
  expect_false(isTRUE(all.equal(pblock, pall)))
  expect_false(isTRUE(all.equal(pblock, pnone)))
  # fitted and residuals pass it on
  expect_equal(fitted(fn, random="Block"), pblock)
  expect_equal(residuals(fn, type="response", random="Block"), unname(d$Height - pblock), ignore_attr=TRUE)
  # standard errors and intervals with the names
  ci <- predict(fn, random="Block", interval="prediction")
  expect_equal(ci$fit, pblock)
  expect_true(all(ci$lwr < ci$fit & ci$fit < ci$upr))
  # the inner factor alone selects no term; unknown names
  expect_error(predict(fn, random="Plant_ID"), "name the outer ones too")
  expect_error(predict(fn, random="Plot"), "not among the grouping factors")
  expect_error(predict(gcTMB(Height ~ DAS, data=d), random="Block"), "no random effects")
  expect_error(predict(fn, random=1), "random must be TRUE, FALSE or the names")
})

test_that("the curves plot draws the curves of the groups that random names, or none", {
  fn <- nestedfit()
  ncurves <- function(p){
    b <- ggplot2::ggplot_build(p$curves_plot)
    # the layers of the curves of the individuals: one group per curve
    max(vapply(b$data, function(l) if ("group" %in% names(l)) length(unique(l$group)) else 0L, integer(1)))
  }
  pall <- plot(fn, type="curves", draw=FALSE)
  pblock <- plot(fn, type="curves", random="Block", draw=FALSE)
  expect_s3_class(pblock$curves_plot, "ggplot")
  expect_lt(ncurves(pblock), ncurves(pall))
  expect_s3_class(plot(fn, type="curves", random=FALSE, draw=FALSE)$curves_plot, "ggplot")
  expect_s3_class(plot(fn, type=c("validation1", "curves"), random="Block", draw=FALSE)$curves_plot, "ggplot")
})

test_that("converged notes large coefficients, a far asymptote and covariate scales, not large Wald statistics", {
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  f <- gcTMB(Height ~ DAS, fform=b1 ~ trt, link=c(b1="log"), data=d)
  cv <- converged(f)
  # a fit without findings: no attribute notes, so the printed result is unchanged
  expect_null(attr(cv, "notes"))
  # the notes do not change the result
  low <- converged(f, coeftol=0)
  expect_identical(as.vector(low), as.vector(cv))
  expect_identical(attr(low, "reasons"), attr(cv, "reasons"))
  expect_true(any(grepl("^large coefficients on the scale of their link", attr(low, "notes"))))
  # large Wald statistics are no longer noted, and ztol is no longer an argument
  expect_false(any(grepl("Wald", attr(low, "notes"))))
  expect_false("ztol" %in% names(formals(converged)))
  # the intercepts of a log link are not checked
  expect_false(any(grepl("b1:\\(Intercept\\)", attr(low, "notes"))))
  # nor, in a formula without an intercept, the intercepts of the levels of its first factor
  f0 <- gcTMB(Height ~ DAS, fform=b1 ~ 0 + trt, link=c(b1="log"), data=d)
  expect_true(all(interceptcols(f0$Xs[[1]])))
  expect_null(attr(converged(f0, coeftol=0), "notes"))
  # but a second factor of such a formula is an effect, and is checked
  d$g <- factor(rep(c("a", "b"), length.out=nrow(d)))
  X <- model.matrix(~ 0 + trt + g, d)
  expect_identical(interceptcols(X), c(rep(TRUE, nlevels(d$trt)), FALSE))
  # covariates on very different scales
  d$x <- seq(0, 1, length.out=nrow(d))
  d$big <- d$x*1e6 + rep(c(0, 3e5), length.out=nrow(d))
  fs <- suppressWarnings(gcTMB(Height ~ DAS, fform=list(b1 ~ x, b2 ~ big), data=d))
  expect_true(any(grepl("very different scales", attr(converged(fs), "notes"))))
  # an asymptote far beyond the data: the same estimates against data on another scale
  ff <- f
  ff$data$Height <- ff$data$Height/1000
  expect_match(asymptotenote(ff), "more than 100 times the largest observation")
  expect_null(asymptotenote(f))
})

test_that("summary and anova note asymptotic tests with few groups", {
  fn <- nestedfit(fform=b1 ~ Block)
  s <- summary(fn)
  # 5 blocks: fewer than 10 groups
  expect_match(s$smallsample, "^Few groups \\(Block 5\\)")
  expect_true(any(grepl("^Few groups", capture.output(print(s)))))
  # 25 plants: no note
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  fp <- gcTMB(Height ~ DAS, fform=b1 ~ trt, rform=b1 ~ 1 | Plant_ID, data=d)
  expect_null(summary(fp)$smallsample)
  expect_false(any(grepl("^Few groups", capture.output(print(summary(fp))))))
  # gaussian without random effects: t tests, no note
  expect_null(summary(gcTMB(Height ~ DAS, fform=b1 ~ trt, data=d))$smallsample)
  # anova: in the heading of the likelihood ratio tests
  f0 <- nestedfit()
  a <- anova(f0, fn)
  expect_true(any(grepl("Few groups \\(Block 5\\)", attr(a, "heading"))))
  expect_false(any(grepl("Few groups", attr(anova(gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=d), fp), "heading"))))
})
