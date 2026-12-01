test_that("verbose reports the stages and iterations of the fit without changing it", {
  old <- options(gcTMB.colour=FALSE)
  on.exit(options(old))
  d <- FabaHeights25
  f0 <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=d)
  expect_silent(gcTMB(Height ~ DAS, data=d, verbose=FALSE))
  msg <- capture_messages(f1 <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=d, verbose=2))
  expect_identical(f1$opt$par, f0$opt$par)
  expect_identical(f1$opt$objective, f0$opt$objective)
  out <- paste(msg, collapse="")
  expect_match(out, "starting values (linear models)", fixed=TRUE)
  expect_match(out, "building the TMB objective", fixed=TRUE)
  expect_match(out, "gcTMB: fitting\n", fixed=TRUE)
  expect_match(out, "  started: -logLik [0-9.]+ at the starting values\n")
  expect_match(out, "iter    2  -logLik")
  expect_match(out, "iterations, -logLik [0-9.]+, [0-9.]+ s: ")
  expect_match(out, "covariance of the estimates (sdreport)", fixed=TRUE)
  expect_match(out, "gcTMB: fitted in [0-9.]+ s")
  # the fit keeps the untraced TMB object
  expect_silent(f1$obj$fn(f1$opt$par))

  # the restart, the grid search, and no sdreport
  out <- paste(capture_messages(gcTMB(Height ~ DAS, data=d, gsn=3, verbose=TRUE,
                                      control=list(restart=TRUE, sdreport=FALSE))), collapse="")
  expect_match(out, "starting values (grid search)", fixed=TRUE)
  expect_match(out, "first round of fitting", fixed=TRUE)
  expect_match(out, "no restart needed|second round of fitting")
  expect_no_match(out, "sdreport")

  # refit reuses verbose
  expect_match(paste(capture_messages(refit(f1, model="gompertz")), collapse=""), "gcTMB: fitted in")

  expect_error(gcTMB(Height ~ DAS, data=d, verbose=-1), "verbose must be")
  expect_error(gcTMB(Height ~ DAS, data=d, verbose=1.5), "verbose must be")
  expect_error(gcTMB(Height ~ DAS, data=d, verbose=NA), "verbose must be")
})

test_that("verbose reports the refinement at the threshold b4", {
  old <- options(gcTMB.colour=FALSE)
  on.exit(options(old))
  out <- paste(capture_messages(gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson", fix=c(b4=FALSE),
                                      verbose=TRUE)), collapse="")
  expect_match(out, "refining the fit at the threshold b4", fixed=TRUE)
})

test_that("the progress messages are coloured on request", {
  old <- options(gcTMB.colour=TRUE)
  on.exit(options(old))
  out <- paste(capture_messages(gcTMB(Height ~ DAS, data=FabaHeights25, verbose=TRUE)), collapse="")
  expect_match(out, "\033[32mstarted\033[0m", fixed=TRUE)
  expect_match(out, "\033[36mgcTMB:\033[0m", fixed=TRUE)
  expect_match(out, "\033[1m\033[32mfitted\033[0m\033[0m in \033[32m", fixed=TRUE)
  options(gcTMB.colour=FALSE)
  expect_no_match(paste(capture_messages(gcTMB(Height ~ DAS, data=FabaHeights25, verbose=TRUE)), collapse=""), "\033[", fixed=TRUE)
  expect_identical(progcolours(TRUE)$yellow("x"), "\033[33mx\033[0m")
  expect_identical(progcolours(FALSE)$red("x"), "x")
})
