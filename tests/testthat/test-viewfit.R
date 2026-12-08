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
