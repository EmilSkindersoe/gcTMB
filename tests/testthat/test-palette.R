test_that("the palette, its scales and the theme", {
  expect_identical(gcTMBpalette(3), c("#1F78B4", "#A3304D", "#F29E1F"))
  expect_length(gcTMBpalette(9), 9)
  # ten colours of their own, navy last; more are interpolated
  expect_identical(gcTMBpalette(10)[10], "#23395D")
  expect_identical(gcTMBpalette(10)[1:9], unname(gcTMBpalette(9)))
  expect_false(identical(gcTMBpalette(11)[1:10], gcTMBpalette(10)))
  expect_length(unique(gcTMBpalette(12)), 12)
  expect_identical(gcTMBpalette(0), character(0))
  expect_identical(gcTMBpalette(2, type="numeric")[c(1, 2)], c("#EBCB8B", "#3F1E3A"))
  expect_error(gcTMBpalette(-1), "non-negative whole number")
  expect_s3_class(scale_colour_gcTMB(), "ScaleDiscrete")
  expect_s3_class(scale_fill_gcTMB(discrete=FALSE), "ScaleContinuous")
  expect_identical(theme_gcTMB()$strip.background$fill, "#F3EAD7")

  # the options replace the colours of all plots
  old <- options(gcTMB.palette=c("black", "white", "grey50", "red", "blue"), gcTMB.palette.numeric=c("white", "black"))
  on.exit(options(old))
  expect_identical(gcTMBpalette(2), c("black", "white"))
  expect_identical(gcTMBpalette(2, type="numeric"), c("#FFFFFF", "#000000"))
  d <- FabaHeights25
  d$trt <- factor(d$Treatment)
  f <- gcTMB(Height ~ DAS, fform=b1 ~ trt, data=d)
  b <- ggplot2::ggplot_build(plot(f, type="curves", draw=FALSE)$curves_plot)
  expect_setequal(unique(b$data[[1]]$colour), c("black", "white", "grey50", "red", "blue"))
  options(old)
  b <- ggplot2::ggplot_build(plot(f, type="curves", draw=FALSE)$curves_plot)
  expect_setequal(unique(b$data[[1]]$colour), gcTMBpalette(5))
  # a single curve in the first colour, with beige strips
  p0 <- plot(gcTMB(Height ~ DAS, data=d), type="curves", draw=FALSE)$curves_plot
  expect_identical(ggplot2::ggplot_build(p0)$data[[2]]$colour[1], gcTMBpalette(1))
  expect_identical(p0$theme$strip.background$fill, "#F3EAD7")
})
