test_that("every problem of a fit has a suggested fix", {
  for (k in list(7, 8, 9, 10, NA, 3, "nonfinite", "hessian", "corr")) expect_true(nchar(fithint(k)) > 20)
  expect_match(fithint(7), "||", fixed=TRUE)
  expect_match(fithint(8), "restart=TRUE", fixed=TRUE)
  expect_match(fithint(9), "eval.max=4000", fixed=TRUE)
  expect_match(fithint(10), "iter.max=2000", fixed=TRUE)
  expect_match(optexplain("singular convergence (7)"), "Fix: see the flat or weakest direction", fixed=TRUE)
  expect_equal(optcode("false convergence (8)"), 8L)
  expect_true(is.na(optcode("no code")))
})

test_that("verbose gives a fix, or what follows, after a round that did not converge", {
  op <- options(gcTMB.colour=FALSE)
  on.exit(options(op))
  d <- FabaHeights25
  out <- capture.output(suppressWarnings(gcTMB(Height ~ DAS, data=d, verbose=TRUE, control=list(iter.max=3))), type="message")
  i <- grep("iteration limit reached without convergence \\(10\\)$", out)
  expect_length(i, 1)
  expect_equal(out[i + 1], paste("  fix:", fithint(10)))
  # with restart=TRUE: the restart follows instead of a fix
  out <- capture.output(suppressWarnings(gcTMB(Height ~ DAS, data=d, verbose=TRUE, control=list(iter.max=3, restart=TRUE))), type="message")
  i <- grep("without convergence \\(10\\)$", out)[1]
  expect_match(out[i + 1], "^  next: the second round optimises once more")
  # a converged fit has no fix line
  out <- capture.output(gcTMB(Height ~ DAS, data=d, verbose=TRUE), type="message")
  expect_false(any(grepl("fix:", out)))
})

test_that("summary flags correlations close to -1 or 1 and the weakest direction of singular convergence", {
  d <- FabaHeights25
  d$x <- as.numeric(as.character(d$Treatment))
  d$g <- factor(ifelse(d$Plant_ID %% 2 == 0, "a", "b"))
  f <- suppressWarnings(gcTMB(Height ~ DAS, rform=b1 ~ 1 + x | g, data=d))
  s <- summary(f)
  # two groups cannot estimate the correlation of the intercept and slope: it runs to -1
  expect_match(s$boundcor, "^g: b1:x and b1 \\(-1.00\\)$")
  out <- capture.output(print(s))
  expect_true(any(grepl("Correlations of the random effects close to -1 or 1", out)))
  expect_true(paste("Fix:", fithint("corr")) %in% out)
  # the weakest direction, when the optimiser stops with code 7 or 8 and the Hessian passes (which
  # depends on the platform)
  if (optcode(f$opt$message) %in% 7:8 && length(s$flatdirs) == 0){
    expect_length(s$weakdir, 1)
    expect_true(any(grepl("its weakest direction", capture.output(print(s)))))
  }
  # a fit without problems has neither
  s0 <- summary(gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25))
  expect_null(s0$boundcor)
  expect_null(s0$weakdir)
})
