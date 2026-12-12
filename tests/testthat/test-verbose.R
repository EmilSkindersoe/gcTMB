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
  expect_match(out, "checking the likelihood at 9 grid points", fixed=TRUE)
  # fewer than 10 points: only the lowest negative log-likelihood at the end
  expect_no_match(out, "checked [0-9]+ of 9")
  expect_match(out, "  lowest -logLik [0-9.]+, [0-9.]+ s: the fit starts there")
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

test_that("verbose shows a stop without convergence in orange, a failed fit in red", {
  old <- options(gcTMB.colour=TRUE)
  on.exit(options(old))
  orange <- "\033[38;5;208m"
  red <- "\033[31m"
  expect_identical(progcolours(TRUE)$orange("x"), paste0(orange, "x\033[0m"))
  # the iteration limit: a warning, not an error
  out <- paste(capture_messages(suppressWarnings(gcTMB(Height ~ DAS, data=FabaHeights25, verbose=TRUE,
                                                       control=list(iter.max=3)))), collapse="")
  expect_match(out, paste0(orange, "iteration limit reached without convergence (10)"), fixed=TRUE)
  expect_no_match(out, paste0(red, "iteration limit"), fixed=TRUE)
  # a fit that failed, or whose likelihood is not finite, stays red
  prog <- fitprogress(1)
  out <- paste(capture_messages(prog$rounddone(list(objective=NaN, convergence=1L, message="error: x"))), collapse="")
  expect_match(out, paste0(red, "error: x"), fixed=TRUE)
  out <- paste(capture_messages(prog$rounddone(list(objective=10, convergence=1L, message="false convergence (8)"))), collapse="")
  expect_match(out, paste0(orange, "false convergence (8)"), fixed=TRUE)
})

test_that("verbose says when the restart barely changed the log-likelihood", {
  old <- options(gcTMB.colour=FALSE)
  on.exit(options(old))
  # the flat likelihood of test-update.R: three plants and three correlated random effects, where
  # nlminb reports false convergence at the maximum (on Windows; not on every platform)
  f3 <- gcTMB(Height ~ DAS, rform=b1 + b2 + b3 ~ 1 | Plant_ID, data=FabaHeights25)
  nd <- expand.grid(DAS=seq(10, 80, length.out=8), Plant_ID=paste0("p", 1:3))
  nd$Height <- simulate(f3, newdata=nd, seed=1)[[1]]
  out <- paste(capture_messages(f1 <- suppressWarnings(gcTMB(Height ~ DAS, rform=b1 + b2 + b3 ~ 1 | Plant_ID, data=nd,
                                                             verbose=TRUE, control=list(restart=TRUE, sdreport=FALSE)))),
               collapse="")
  if (is.null(f1$restart)) skip("the fit converges on this platform, so there is nothing to restart")
  # the note agrees with converged(), which accepts the fit by the same rule
  expect_true(isTRUE(converged(f1)))
  expect_match(out, "the restart barely changed the log-likelihood (by ", fixed=TRUE)
  expect_match(out, "the optimum seems to have been found", fixed=TRUE)
  expect_no_match(out, "the restart improved the log-likelihood")
  # a restart that does change the log-likelihood says by how much
  out <- paste(capture_messages(suppressWarnings(gcTMB(Height ~ DAS, data=FabaHeights25, verbose=TRUE,
                                                       control=list(iter.max=2, restart=TRUE)))), collapse="")
  expect_match(out, "the restart improved the log-likelihood by ", fixed=TRUE)
  expect_no_match(out, "barely changed")
})

test_that("the elapsed time of a progress line is coloured by the time since the previous line", {
  old <- options(gcTMB.colour=TRUE)
  on.exit(options(old))
  # a clock that returns the given times in turn
  times <- c(0, 0, 5, 30, 200, 205)
  k <- 0
  clock <- function(){ k <<- k + 1; times[k] }
  prog <- fitprogress(1, clock=clock)
  out <- capture_messages({
    prog$gridstart(4, FALSE)            # 0
    for (i in 1:4) prog$gridpoint(i, 100 - i)   # 5, 30, 200, 205
  })
  green <- "\033[32m"; yellow <- "\033[33m"; magenta <- "\033[35m"
  # 5 s after the start: green; 25 s after it: yellow, although 30 s elapsed in all
  expect_match(out[2], paste0(green, "5.0 s"), fixed=TRUE)
  expect_match(out[3], paste0(yellow, "30.0 s"), fixed=TRUE)
  # 170 s since the previous line: magenta; then 5 s: green, although more than 3 minutes elapsed
  expect_match(out[4], paste0(magenta, "3 min 20 s"), fixed=TRUE)
  expect_match(out[5], paste0(green, "3 min 25 s"), fixed=TRUE)
})

test_that("the refits of drop1, bootstrap, anova, profile and fitmodels are quiet with verbose", {
  old <- options(gcTMB.colour=FALSE)
  on.exit(options(old))
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  expect_message(fv <- gcTMB(Height ~ DAS, fform=b1 ~ trt, data=d, verbose=TRUE), "gcTMB: fitted in")
  f0 <- gcTMB(Height ~ DAS, data=d, verbose=5)
  # no progress lines from the refits, whatever verbose the fit had
  expect_no_message(dv <- drop1(fv, progress=FALSE))
  expect_no_message(drop1(fv, test="boot", nsim=3, seed=1, progress=FALSE))
  expect_no_message(bootstrap(fv, nsim=3, seed=1, progress=FALSE))
  expect_no_message(anova(f0, fv, test="boot", nsim=3, seed=1, progress=FALSE))
  expect_no_message(profile(fv, parm="b2:(Intercept)", level=0.5, progress=FALSE))
  expect_no_message(fm <- fitmodels(Height ~ DAS, data=d, models=c("logistic", "gompertz"), verbose=TRUE,
                                    parallel=FALSE, progress=FALSE))
  # the refits are the same as without verbose
  dq <- drop1(gcTMB(Height ~ DAS, fform=b1 ~ trt, data=d), progress=FALSE)
  expect_equal(dv$logLik, dq$logLik)
  # the calls keep verbose: a refit() by the user shows the progress again
  expect_identical(stats::getCall(attr(dv, "fits")[[1]])$verbose, TRUE)
  expect_match(paste(capture_messages(refit(attr(dv, "fits")[[1]])), collapse=""), "gcTMB: fitted in")
  expect_match(paste(capture_messages(refit(fm$logistic)), collapse=""), "gcTMB: fitted in")
})
