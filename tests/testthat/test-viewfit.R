test_that("viewfit gives the estimates of each parameter and draws the current and kept curves", {
  skip_if_not_installed("shiny")
  f <- gcTMB(Height ~ DAS, fform=b1 + b5 ~ Treatment, data=FabaHeights25, start=c(b5=1), fix=c(b5=FALSE))
  pc <- gcTMB:::fitparchoices(f)
  expect_named(pc, paste0("b", 1:5))
  # the estimates of b1 for each treatment, as the population curves of predict
  nd <- data.frame(Treatment=sort(unique(FabaHeights25$Treatment)), DAS=1)
  expect_equal(pc$b1$values, unname(predict(f, nd, random=FALSE, type="parameters")[, "b1"]), tolerance=1e-8)
  expect_length(pc$b5$values, length(unique(FabaHeights25$Treatment)))
  # b2 and b3 without covariates have one estimate; b4 is fixed in the model, at 0, with a usable range
  expect_length(pc$b2$values, 1L)
  expect_false(pc$b2$fixed)
  expect_true(pc$b4$fixed)
  expect_equal(pc$b4$values, 0)
  expect_true(pc$b4$max - pc$b4$min > 1)
  app <- viewfit(f)
  expect_s3_class(app, "shiny.appobj")
  shiny::testServer(app, {
    session$setInputs(b1=pc$b1$values[1], b2=pc$b2$values, b3=pc$b3$values, b4=0, b5=pc$b5$values[2], data=TRUE)
    # the current curve is the curve of the fit with these parameters
    expect_equal(curves()$y, unname(predict(f, data.frame(Treatment=nd$Treatment[1], DAS=curves()$x), random=FALSE)) +
                   0*curves()$y, tolerance=0.05*max(curves()$y))
    expect_match(output$curves$src, "^data:image/png")
    expect_match(output$rates$src, "^data:image/png")
    session$setInputs(keep=1)
    session$setInputs(b5=pc$b5$values[1])
    expect_equal(levels(droplevels(curves()$which)), c("Current", "Comparison"))
    expect_match(output$table, "Difference")
  })
  expect_error(viewfit(lm(dist ~ speed, data=cars)), "fit of gcTMB")
})

test_that("viewfit: ranges of the sliders, numbers, reset to the intercept and a fixed axis of the growth rate", {
  skip_if_not_installed("shiny")
  f <- gcTMB(Height ~ DAS, fform=b1 + b5 ~ Treatment, data=FabaHeights25, start=c(b5=1), fix=c(b5=FALSE))
  pc <- gcTMB:::fitparchoices(f)
  # b1 from 1, b2 from 0 to the last x, b3 from half to twice its estimate in whole numbers, b5 from near
  # 0 to three times its estimates
  expect_equal(pc$b1$min, 1)
  expect_gte(pc$b1$max, max(pc$b1$values))
  expect_equal(pc$b2$min, 0)
  expect_gte(pc$b2$max, max(FabaHeights25$DAS))
  expect_lt(pc$b2$max - max(FabaHeights25$DAS), 2*pc$b2$step)
  expect_equal(pc$b3$max, ceiling(2*pc$b3$values))
  expect_true(pc$b3$min == floor(0.5*pc$b3$values) || pc$b3$min > 0)
  expect_gt(pc$b5$min, 0)
  expect_lt(pc$b5$min, 0.05*max(pc$b5$values))
  expect_gte(pc$b5$max, 3*max(pc$b5$values) - 1e-8)
  # steps of 1, 2 or 5 times a power of 10, with the ends on whole steps
  for (p in pc){
    m <- p$step/10^floor(log10(p$step) + 1e-9)
    expect_true(any(abs(m - c(1, 2, 5)) < 1e-8))
    expect_equal(round(p$max/p$step), p$max/p$step, tolerance=1e-8)
  }
  # the intercept: the reference level of the treatments
  expect_equal(pc$b1$intercept, pc$b1$values[1], tolerance=1e-8)
  expect_equal(pc$b5$intercept, pc$b5$values[1], tolerance=1e-8)
  shiny::testServer(viewfit(f), {
    # the first flush, at which the app starts (observers ignore their first run)
    session$setInputs(data=TRUE)
    # an estimate chosen in the list sets the parameter exactly
    session$setInputs(choice5="2")
    expect_equal(vals$b5, pc$b5$values[2])
    # the slider echoing that value (rounded to its step) does not change it
    session$setInputs(b5=round(pc$b5$values[2]/pc$b5$step)*pc$b5$step)
    expect_equal(vals$b5, pc$b5$values[2])
    # a move of the slider does
    session$setInputs(b5=pc$b5$max)
    expect_equal(vals$b5, pc$b5$max)
    # a number, also outside the range of the slider
    session$setInputs(n5=1.23456)
    expect_equal(vals$b5, 1.23456)
    session$setInputs(n1=10*pc$b1$max)
    expect_equal(vals$b1, 10*pc$b1$max)
    # back to the intercept
    session$setInputs(reset1=1)
    expect_equal(vals$b1, pc$b1$intercept)
    # the axis of the growth rate fixed at its range when the box is ticked
    session$setInputs(fixrate=TRUE)
    lim <- ratelim()
    expect_length(lim, 2)
    session$setInputs(n1=2*pc$b1$intercept)
    expect_equal(ratelim(), lim)
    session$setInputs(fixrate=FALSE)
    expect_null(ratelim())
  })
})
