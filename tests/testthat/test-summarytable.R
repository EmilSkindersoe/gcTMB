# the coefficient table of the printed summary: lines between parameters, rows coloured by type

test_that("coeftype classifies intercepts, contrasts and interactions", {
  d <- FabaHeights25
  d$x <- as.numeric(d$Tube_ID %% 2)
  f <- gcTMB(Height ~ DAS, fform=list(b1 ~ Treatment*x, b2 ~ factor(Treatment), b3 ~ 0 + Treatment), data=d)
  s <- summary(f)
  ct <- setNames(s$coeftype, rownames(s$coefficients))
  expect_length(s$coeftype, nrow(s$coefficients))
  expect_equal(unname(ct[c("b1:(Intercept)", "b2:(Intercept)")]), c("intercept", "intercept"))
  expect_true(all(ct[c("b1:Treatment0.3", "b1:x", "b2:factor(Treatment)0.8")] == "contrast"))
  expect_true(all(ct[grepl("^b1:Treatment.*:x$", names(ct))] == "interaction"))
  expect_equal(sum(ct == "interaction"), 4L)
  # levels of a formula without an intercept are the intercepts of the curves
  expect_true(all(ct[grepl("^b3:", names(ct))] == "intercept"))
  # a covariate without an intercept is a slope, not an intercept
  f0 <- gcTMB(Height ~ DAS, fform=list(b1 ~ 0 + x), data=transform(d, x=x + 1))
  expect_equal(summary(f0)$coeftype[1], "contrast")
})

test_that("the printed table separates parameters by lines and colours rows only with colour", {
  f <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ factor(Treatment), data=FabaHeights25)
  s <- summary(f)
  old <- options(gcTMB.colour=NULL)
  on.exit(options(old))
  out <- capture.output(print(s))
  hdr <- grep("Estimate", out)
  b1 <- grep("^b1:", out)
  b2 <- grep("^b2:", out)
  b3 <- grep("^b3:", out)
  # a line of dashes just before the first coefficient of b2 and of b3, none before b1
  expect_match(out[min(b2) - 1], "^-{20,}$")
  expect_match(out[min(b3) - 1], "^-{20,}$")
  expect_equal(min(b1), hdr + 1)
  expect_equal(sum(grepl("^-{20,}$", out)), 2L)
  # no colour codes in captured output by default
  expect_false(any(grepl("\033", out, fixed=TRUE)))
  # with colour, those of verbose: yellow intercepts, cyan contrasts, each reset at the end
  options(gcTMB.colour=TRUE)
  oc <- capture.output(print(s))
  icp <- oc[grepl("(Intercept)", oc, fixed=TRUE)]
  expect_length(icp, 3L)
  expect_true(all(grepl("^\033\\[33mb[123]:\\(Intercept\\).*\033\\[0m$", icp)))
  expect_equal(sum(grepl("^\033\\[36mb[12]:factor\\(Treatment\\).*\033\\[0m$", oc)), 8L)
  # the separator lines are not coloured
  expect_equal(sum(grepl("^-{20,}$", oc)), 2L)
  # interactions in magenta
  d <- FabaHeights25
  d$x <- as.numeric(d$Tube_ID %% 2)
  oi <- capture.output(print(summary(gcTMB(Height ~ DAS, fform=b1 ~ Treatment*x, data=d))))
  expect_true(all(grepl("^\033\\[35m", oi[grepl("^\\S*b1:Treatment[0-9.]+:x", oi)])))
  expect_equal(sum(grepl("^\033\\[35m", oi)), 4L)
  options(gcTMB.colour=FALSE)
  expect_false(any(grepl("\033", capture.output(print(s)), fixed=TRUE)))
  # cut tables (n) keep the lines and types of the rows shown
  on2 <- capture.output(print(s, n=6))
  expect_equal(sum(grepl("^-{20,}$", on2)), 1L)
})

test_that("colours follow cli.num_colors in pkgdown, and stay off in knitr", {
  old <- options(gcTMB.colour=NULL, cli.num_colors=256, knitr.in.progress=NULL)
  oldenv <- Sys.getenv(c("IN_PKGDOWN", "NO_COLOR"), unset=NA)
  on.exit({
    options(old)
    for (v in names(oldenv)) if (is.na(oldenv[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, as.list(oldenv[v]))
  })
  Sys.setenv(IN_PKGDOWN="true")
  Sys.unsetenv("NO_COLOR")
  # the examples of the reference pages: output captured, as pkgdown does, but coloured
  expect_true(capture.output(print(gcTMB:::usecolour("output"))) == "[1] TRUE")
  expect_true(gcTMB:::usecolour("message"))
  options(cli.num_colors=1)
  expect_false(gcTMB:::usecolour("output"))
  # the vignettes, also on the website, only by gcTMB.colour (set there with the hooks of fansi)
  options(cli.num_colors=256, knitr.in.progress=TRUE)
  expect_false(gcTMB:::usecolour("output"))
  options(gcTMB.colour=TRUE)
  expect_true(gcTMB:::usecolour("output"))
  # outside pkgdown, cli.num_colors does not colour captured output
  options(gcTMB.colour=NULL, knitr.in.progress=NULL)
  Sys.unsetenv("IN_PKGDOWN")
  expect_true(capture.output(print(gcTMB:::usecolour("output"))) == "[1] FALSE")
})
