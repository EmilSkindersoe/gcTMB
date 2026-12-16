test_that("bootstrap and anova(test = 'boot') give the same results in parallel as one after another", {
  skip_on_cran()
  skip_if_not_installed("future")
  fit0 <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
  fit1 <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
  future::plan(future::sequential)
  bs <- bootstrap(fit0, nsim=8, seed=1, progress=FALSE)
  as <- anova(fit0, fit1, test="boot", nsim=8, seed=2, progress=FALSE)
  oplan <- future::plan(future::multisession, workers=2)
  on.exit(future::plan(oplan), add=TRUE)
  expect_true(parallelplan())
  bp <- bootstrap(fit0, nsim=8, seed=1, progress=FALSE)
  ap <- anova(fit0, fit1, test="boot", nsim=8, seed=2, progress=FALSE)
  expect_equal(bp$estimates, bs$estimates)
  expect_equal(ap, as)
})

test_that("gcapply keeps the order of the jobs and passes the extra arguments", {
  skip_on_cran()
  skip_if_not_installed("future")
  oplan <- future::plan(future::multisession, workers=2)
  on.exit(future::plan(oplan), add=TRUE)
  expect_equal(gcapply(as.list(1:6), function(x, a) x + a, a=10, progress=FALSE), as.list(11:16))
  future::plan(future::sequential)
  expect_false(parallelplan())
  expect_equal(gcapply(as.list(1:3), function(x, a) x*a, a=2, progress=FALSE), list(2, 4, 6))
})

test_that("parallelchoice: one after another below a minute, otherwise the option or the question", {
  old <- options(gcTMB.parallel=NULL)
  on.exit(options(old))
  expect_identical(parallelchoice(100, 50), 1L)
  expect_identical(parallelchoice(100, 500, offer=FALSE), 1L)
  skip_if_not_installed("future")
  # not interactive and no option: one after another, with the message
  expect_message(k <- parallelchoice(100, 500, "bootstrap fits"), "options(gcTMB.parallel = TRUE)", fixed=TRUE)
  expect_identical(k, 1L)
  options(gcTMB.parallel=3)
  expect_identical(parallelchoice(100, 500), 3L)
  # never more workers than fits left
  expect_identical(parallelchoice(3, 500), 2L)
  options(gcTMB.parallel=FALSE)
  expect_silent(expect_identical(parallelchoice(100, 500), 1L))
  options(gcTMB.parallel=TRUE)
  expect_identical(parallelchoice(100, 500), max(1L, min(parallelly::availableCores() - 1L, 99L)))
  options(gcTMB.parallel="many")
  expect_error(parallelchoice(100, 500), "must be TRUE, FALSE or a number")
})

test_that("gcapply runs the rest on workers of its own when chosen, and closes them", {
  skip_on_cran()
  skip_if_not_installed("future")
  oplan <- future::plan(future::sequential)
  on.exit(future::plan(oplan), add=TRUE)
  local_mocked_bindings(parallelchoice=function(...) 2L)
  # the first element runs in the session (strip as given), the others on the workers (strip TRUE)
  out <- gcapply(as.list(1:7), function(x, a, strip) list(x=x + a, strip=strip, pid=Sys.getpid()), a=10, strip=FALSE, progress=FALSE)
  expect_equal(vapply(out, function(o) o$x, numeric(1)), 11:17)
  expect_equal(vapply(out, function(o) o$strip, logical(1)), c(FALSE, rep(TRUE, 6)))
  expect_equal(out[[1]]$pid, Sys.getpid())
  expect_true(all(vapply(out[-1], function(o) o$pid, numeric(1)) != Sys.getpid()))
  # the plan of the session is back
  expect_s3_class(future::plan(), "sequential")
})

interruptcondition <- function() signalCondition(structure(class=c("interrupt", "condition"), list(message="interrupt", call=NULL)))

test_that("an interrupt returns the finished fits with partial = TRUE, and stops otherwise", {
  # no parallel plan left by an earlier test; without future (a Suggests), gcapply runs in the session anyway
  if (requireNamespace("future", quietly=TRUE)) future::plan(future::sequential)
  k <- 0
  f <- function(x){
    k <<- k + 1
    if (k == 4) interruptcondition()
    x*2
  }
  expect_warning(r <- gcapply(as.list(1:6), f, progress=FALSE, partial=TRUE), "interrupted after 3 of 6 fits")
  expect_equal(attr(r, "done"), rep(c(TRUE, FALSE), c(3, 3)))
  expect_equal(unlist(r[attr(r, "done")]), c(2, 4, 6))
  k <- 0
  expect_error(gcapply(as.list(1:6), f, progress=FALSE), "interrupted after 3 of 6 fits")
  # bootstrap keeps the finished fits
  fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
  real <- bootjob
  n <- 0
  local_mocked_bindings(bootjob=function(y, spec){
    n <<- n + 1
    if (n == 4) interruptcondition()
    real(y, spec)
  })
  expect_warning(b <- bootstrap(fit, nsim=8, seed=1, progress=FALSE), "interrupted after 3 of 8 bootstrap fits")
  expect_equal(b$nsim, 3)
  expect_equal(nrow(b$estimates), 3)
})

test_that("an interrupt while waiting for the workers cancels the chunks still running", {
  skip_on_cran()
  skip_if_not_installed("future")
  oplan <- future::plan(future::multisession, workers=2)
  on.exit(future::plan(oplan), add=TRUE)
  # 8 jobs on 2 workers: chunks of one. Job 1 takes 1 s, job 2 3 s, the others 40 s: when job 2
  # comes back, the interrupt finds jobs 3 and 4 running on both workers
  slow <- function(x) { Sys.sleep(if (x == 1) 1 else if (x == 2) 3 else 40); x }
  got <- integer()
  t0 <- proc.time()[["elapsed"]]
  tryCatch(chunkapply(as.list(1:8), 1:8, slow, list(), function(idx, v, secs){
    got <<- c(got, unlist(v))
    if (length(got) == 2) interruptcondition()
  }), interrupt=function(e) NULL)
  expect_setequal(got, 1:2)
  # the plan works again at once (future starts new workers in place of the cancelled ones); without
  # the cancel, this future would wait for a worker until jobs 3 and 4 end, about 40 s
  expect_equal(future::value(future::future(1 + 1)), 2)
  expect_lt(proc.time()[["elapsed"]] - t0, 25)
})

test_that("a fit keeps its runtime, which bootstrap uses to offer parallel fits before the first", {
  fit <- gcTMB(Height ~ DAS, data=FabaHeights25)
  expect_named(fit$runtime, c("total", "fitting"))
  expect_true(all(fit$runtime >= 0))
  expect_lte(fit$runtime[["fitting"]], fit$runtime[["total"]])
  expect_identical(fitsecs(fit), fit$runtime[["fitting"]])
  old <- fit
  old$runtime <- NULL
  expect_null(fitsecs(old))
  # with the runtime: asked before the first fit, for all of them; without: after the first
  # no parallel plan left by an earlier test; without future (a Suggests), gcapply runs in the session anyway
  if (requireNamespace("future", quietly=TRUE)) future::plan(future::sequential)
  asked <- NULL
  local_mocked_bindings(parallelchoice=function(n, est, what, offer, rest=n - 1L){ asked <<- rest; 1L })
  bootstrap(fit, nsim=3, seed=1, progress=FALSE)
  expect_identical(asked, 3L)
  bootstrap(old, nsim=3, seed=1, progress=FALSE)
  expect_identical(asked, 2L)
})

test_that("the progress bar shows failures, time per fit and time left, coloured", {
  old <- options(gcTMB.colour=TRUE)
  on.exit(options(old))
  times <- c(0, 10, 20, 30, 40)
  k <- 0
  clock <- function(){ k <<- k + 1; times[k] }
  pb <- fitbar(4, TRUE, ref=1, clock=clock, width=8)
  out <- capture.output({
    pb$update(1)            # at 10 s
    pb$update(1, TRUE)      # at 20 s
    pb$update(9)            # at 30 s
    pb$close()
  })
  out <- strsplit(paste(out, collapse=""), "\r", fixed=TRUE)[[1]][-1]
  green <- "\033[32m"; orange <- "\033[38;5;208m"; red <- "\033[31m"; yellow <- "\033[33m"
  expect_match(out[1], paste0("[", green, "==>     \033[0m] 1/4  25%"), fixed=TRUE)
  expect_match(out[1], paste0(green, "1.0 s per fit\033[0m (original fit took 1.0 s)"), fixed=TRUE)
  expect_match(out[1], "~30 s left", fixed=TRUE)
  # one of two failed: red, and named
  expect_match(out[2], paste0("[", red, "====>   \033[0m] 2/4  50%"), fixed=TRUE)
  expect_match(out[2], paste0(red, "1 failed"), fixed=TRUE)
  # 11/3 s per fit against 1 s: yellow
  expect_match(out[3], paste0(yellow, "3.7 s per fit"), fixed=TRUE)
  # without colour: no escape codes; without ref: no comparison
  options(gcTMB.colour=FALSE)
  pb <- fitbar(2, TRUE, clock=function() 0, width=4)
  out <- paste(capture.output({ pb$update(0.5); pb$close() }), collapse="")
  expect_no_match(out, "\033[", fixed=TRUE)
  expect_match(out, "0.50 s per fit", fixed=TRUE)
  expect_no_match(out, "(original fit took", fixed=TRUE)
  expect_silent(fitbar(3, FALSE)$update(1))
})

test_that("ncores sets the workers of one call and restores the plan and the option after it", {
  skip_on_cran()
  skip_if_not_installed("future")
  fit0 <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
  oplan <- future::plan(future::sequential)
  on.exit(future::plan(oplan), add=TRUE)
  oopt <- options(gcTMB.parallel=NULL)
  on.exit(options(oopt), add=TRUE)
  # within the call: the workers and the option; after it: as before
  restore <- usencores(3)
  expect_true(parallelplan())
  expect_identical(future::nbrOfWorkers(), 3L)
  expect_identical(getOption("gcTMB.parallel"), 3L)
  restore()
  expect_false(parallelplan())
  expect_null(getOption("gcTMB.parallel"))
  restore <- usencores(1)
  expect_false(parallelplan())
  expect_false(getOption("gcTMB.parallel"))
  restore()
  expect_null(getOption("gcTMB.parallel"))
  expect_identical(usencores(NULL)(), invisible())
  expect_error(usencores(0), "whole number")
  expect_error(usencores(2.5), "whole number")
  # the same results with 2 workers as one after another, and the plan of the session kept
  bs <- bootstrap(fit0, nsim=6, seed=1, progress=FALSE, ncores=1)
  bp <- bootstrap(fit0, nsim=6, seed=1, progress=FALSE, ncores=2)
  expect_equal(bp$estimates, bs$estimates)
  expect_false(parallelplan())
  expect_error(bootstrap(fit0, nsim=6, ncores="a"), "whole number")
})

test_that("the question of parallel fits: a no holds for the rest of the session", {
  skip_if_not_installed("future")
  skip_if(parallelly::availableCores() < 3, "needs 3 cores for the question")
  old <- options(gcTMB.parallel=NULL)
  on.exit(options(old), add=TRUE)
  rm(list=ls(parallelstate), envir=parallelstate)
  on.exit(rm(list=ls(parallelstate), envir=parallelstate), add=TRUE)
  asked <- 0
  answer <- "2"
  local_mocked_bindings(canask=function() TRUE, askuser=function(prompt){ asked <<- asked + 1; answer })
  expect_message(k <- parallelchoice(100, 500), "take about")
  expect_identical(k, 2L)
  expect_identical(asked, 1)
  # a yes without always: asked again
  expect_message(parallelchoice(100, 500), "take about")
  expect_identical(asked, 2)
  answer <- "n"
  expect_message(k <- parallelchoice(100, 500), "will not ask again")
  expect_identical(k, 1L)
  # no question and no message after the no, however long the fits
  expect_silent(k <- parallelchoice(100, 5000))
  expect_identical(k, 1L)
  expect_identical(asked, 3)
  # the option still runs them in parallel
  options(gcTMB.parallel=2)
  expect_identical(parallelchoice(100, 500), 2L)
})
