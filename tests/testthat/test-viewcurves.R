test_that("curvedata builds the individuals, sorted by x, without missing x or y", {
  d <- data.frame(t=c(2, 1, 1, 2, 3), h=c(5, 3, 1, NA, 4), plot=c(1, 1, 2, 2, 2), plant=c("a", "a", "a", "a", "a"), g=c("u", "u", "v", "v", "v"))
  cd <- gcTMB:::curvedata(d, "t", "h", c("plot", "plant"), "g")
  expect_equal(cd$id, c("1:a", "1:a", "2:a", "2:a"))
  expect_equal(cd$x, c(1, 2, 1, 3))
  expect_equal(cd$y, c(3, 5, 1, 4))
  expect_equal(cd$g, c("u", "u", "v", "v"))
  expect_equal(unique(gcTMB:::curvedata(d, "t", "h", NULL, NULL)$id), "all")
  expect_error(gcTMB:::curvedata(d, "t", "nonsense", "plot"), "columns not in data: nonsense")
  expect_error(gcTMB:::curvedata(d, "t", "g"), "must be numeric")
  expect_error(gcTMB:::curvedata(d, c("t", "h"), "h"), "single column name")
})

test_that("stepping wraps around the ends", {
  s <- c("a", "b", "c")
  expect_equal(gcTMB:::stepid(s, "a", 1), "b")
  expect_equal(gcTMB:::stepid(s, "c", 1), "a")
  expect_equal(gcTMB:::stepid(s, "a", -1), "c")
  expect_equal(gcTMB:::stepid(s, "z", 1), "a")
})

test_that("the growth rate is the difference quotient at the middle of the intervals", {
  r <- gcTMB:::growthrate(data.frame(x=c(0, 2, 2, 6), y=c(1, 5, 6, 10)))
  expect_equal(r$mid, c(1, 4))
  expect_equal(r$rate, c(2, 1))
  expect_equal(nrow(gcTMB:::growthrate(data.frame(x=1, y=1))), 0)
})

test_that("viewcurves gives a shiny app whose filters and buttons step through the individuals", {
  skip_if_not_installed("shiny")
  app <- viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID,
                    covariates=c(Genotype, Treatment, DAS), colour=Genotype, linetype=Treatment)
  expect_s3_class(app, "shiny.appobj")
  expect_error(viewcurves(FabaHeights26, DAS, Height, Plant_ID, covariates=Genotype, colour=Soil), "colour must be one of")
  expect_error(viewcurves(FabaHeights26, DAS, Height, Plant_ID, covariates=DAS, linetype=DAS), "at most 6 values")
  ids <- levels(FabaHeights26$Plant_ID)
  shiny::testServer(app, {
    session$setInputs(filter1="All", filter2="All", filter3=range(FabaHeights26$DAS), ind=ids[1],
                      colour="Genotype", linetype="Treatment", others=TRUE, fixy=TRUE)
    expect_equal(length(shown()), length(ids))
    expect_match(output$curve$src, "^data:image/png")
    expect_match(output$growth$src, "^data:image/png")
    g1 <- FabaHeights26$Genotype[1]
    session$setInputs(filter1=g1)
    expect_equal(length(shown()), length(unique(FabaHeights26$Plant_ID[FabaHeights26$Genotype == g1])))
    # a range filter of a numeric covariate keeps the observations within it
    session$setInputs(filter3=c(40, 60))
    expect_true(all(kept()$x >= 40 & kept()$x <= 60))
    # a selected individual without observations left (a moment after a filter change, before the
    # selection follows) gives no table of observations instead of the error of xtable
    other <- setdiff(ids, shown())[1]
    session$setInputs(ind=other)
    expect_error(output$obs, class="shiny.silent.error")
  })
  # the fixed axis of the growth rate graph: the range of the growth rates of all plants, from the
  # drop of 46_5 (132 cm at DAS 83 to 77 cm at DAS 90) to the rise of 39_4 (6.375 cm/day)
  rd <- gcTMB:::allrates(gcTMB:::curvedata(FabaHeights26, "DAS", "Height", "Plant_ID"))
  expect_equal(range(rd$y), c((77 - 132)/7, 6.375))
})

test_that("the growth rate keeps the interval it belongs to", {
  r <- gcTMB:::growthrate(data.frame(x=c(0, 2, 4, 8), y=c(0, 2, 8, 12)))
  expect_equal(r$from, c(0, 2, 4))
  expect_equal(r$to, c(2, 4, 8))
})

test_that("output='jpeg' maps the first two covariates and highlights the steepest increase and decrease", {
  # four individuals: a straight line, a jump upwards (b), a drop (c), a mild rise (d)
  d <- data.frame(t=rep(1:5, 4), id=rep(c("a", "b", "c", "d"), each=5),
                  g=rep(c("g1", "g2", "g3", "g1"), each=5), trt=rep(c("t1", "t2", "t1", "t2"), each=5))
  d$h <- c(1:5, c(1, 2, 3, 10, 17), c(1, 2, 3, 0, -3), c(1, 2, 3, 5, 7))
  pdf(NULL)
  on.exit(dev.off())
  expect_message(vc <- viewcurves(d, x=t, y=h, id=id, covariates=c(trt, g), output="jpeg"),
                 "Largest increase between successive observations: id b .growth rate 7 from t 3 to 4.")
  expect_equal(vc$outliers$id, c("b", "c"))
  expect_equal(vc$outliers$direction, c("increase", "decrease"))
  expect_equal(vc$outliers$rate, c(7, -3))
  expect_equal(vc$outliers$from, c(3, 3))
  expect_equal(vc$outliers$to, c(4, 4))
  expect_true(all(vapply(vc[c("curves", "rate")], inherits, logical(1), "ggplot")))
  # colour by g (three values), line type by trt (two values)
  expect_equal(vc$curves$labels$colour, "g")
  expect_equal(vc$curves$labels$linetype, "trt")
  expect_equal(vc$rate$labels$colour, "g")
  # the highlighted curves in red, labelled by their id
  red <- Filter(function(l) identical(l$aes_params$colour, gcTMBcol$highlight), vc$curves$layers)
  expect_length(red, 2)
  expect_setequal(red[[2]]$data$id, c("b", "c"))
  # reported in the console, not in the graph
  expect_null(vc$curves$labels$subtitle)
  # two of each direction, where there are growth rates of that sign (b and d increase most, only c decreases); none
  expect_equal(suppressMessages(viewcurves(d, t, h, id, output="jpeg", outliers=2))$outliers$id, c("b", "d", "c"))
  v0 <- viewcurves(d, t, h, id, output="jpeg", outliers=0)
  expect_equal(nrow(v0$outliers), 0)
  expect_length(Filter(function(l) identical(l$aes_params$colour, gcTMBcol$highlight), v0$curves$layers), 0)
  expect_null(v0$curves$labels$colour)
  # explicit colour and line type are kept
  vx <- suppressMessages(viewcurves(d, t, h, id, covariates=c(trt, g), colour=trt, output="jpeg"))
  expect_equal(vx$curves$labels$colour, "trt")
  expect_null(vx$curves$labels$linetype)
  expect_error(viewcurves(d, t, h, id, output="jpeg", outliers=-1), "non-negative integer")
  # written to a JPEG file
  f <- tempfile(fileext=".jpg")
  suppressMessages(viewcurves(d, t, h, id, covariates=g, output="jpeg", file=f))
  expect_true(file.exists(f) && file.size(f) > 0)
})

test_that("in FabaHeights26 the steepest increase is plant 39_4 and the steepest decrease plant 46_5", {
  pdf(NULL)
  on.exit(dev.off())
  vc <- suppressMessages(viewcurves(FabaHeights26, DAS, Height, Plant_ID, output="jpeg"))
  expect_equal(vc$outliers$id, c("39_4", "46_5"))
  # 46_5: 132 cm at DAS 83, 77 cm at DAS 90
  expect_equal(vc$outliers$rate[2], (77 - 132)/7)
  expect_equal(unlist(vc$outliers[2, c("from", "to")], use.names=FALSE), c(83, 90))
})

test_that("the tooltips show the individual, x and y, or the interval and the growth rate", {
  pt <- data.frame(x=83, y=132, id="46_5")
  expect_equal(gcTMB:::obstext(pt, "Plant_ID", "DAS", "Height"), c("<b>Plant_ID 46_5</b>", "DAS: 83", "Height: 132"))
  r <- gcTMB:::growthrate(data.frame(x=c(83, 90), y=c(132, 77)))
  expect_equal(gcTMB:::ratetext(r, "DAS", "Height"), c("<b>DAS 83 to 90</b>", "Growth rate of Height: -7.857"))
  # names are escaped for the HTML of the tooltip
  expect_equal(gcTMB:::obstext(data.frame(x=1, y=2, id="a<b"), "id", "x", "y & z")[c(1, 3)], c("<b>id a&lt;b</b>", "y &amp; z: 2"))
})

test_that("numbers are shown with the decimals of the whole data, the same for every individual", {
  expect_equal(gcTMB:::decimals(c(3, 2.5, 4)), 1L)
  expect_equal(gcTMB:::decimals(c(28, 35, 42)), 0L)
  expect_equal(gcTMB:::decimals(c(1, 0.125, NA)), 3L)
  expect_equal(gcTMB:::fmtdec(c(3, 4.5, 15), 1), c("3.0", "4.5", "15.0"))
  expect_equal(gcTMB:::fmtdec(c(28, 35), 0), c("28", "35"))
  expect_equal(gcTMB:::obstext(data.frame(x=83, y=82, id="1_1"), "Plant_ID", "DAS", "Height", 0, 1)[2:3],
               c("DAS: 83", "Height: 82.0"))
  # a plant whose heights are all whole numbers still gets the one decimal of the data
  skip_if_not_installed("shiny")
  h <- FabaHeights26[!is.na(FabaHeights26$Height), ]
  whole <- tapply(h$Height, h$Plant_ID, function(v) all(v == round(v)))
  pid <- names(whole)[which(whole)[1]]
  skip_if(is.na(pid), "no plant with whole heights only")
  app <- viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID)
  shiny::testServer(app, {
    session$setInputs(ind=pid, others=TRUE, rate=FALSE, fixy=TRUE)
    cells <- regmatches(output$obs, gregexpr("<td>[^<]*</td>", output$obs))[[1]]
    vals <- gsub("<td>|</td>|[[:space:]]", "", cells)
    heights <- vals[(which(vals == "Height") + 1):length(vals)]
    expect_true(length(heights) > 0 && all(grepl("^[0-9]+[.][0-9]$", heights)))
  })
})

test_that("the app steps through the plots of id=c(Plot_ID, Plant_ID), each plant a curve of its own", {
  skip_if_not_installed("shiny")
  # the levels the app offers, from the environment of its server function
  levels_of <- function(app) unname(environment(app$serverFuncSource())$levelchoices)
  # the order of the id columns does not matter for the levels
  for (app in list(viewcurves(FabaHeights26, x=DAS, y=Height, id=c(Plot_ID, Plant_ID), covariates=Genotype),
                   viewcurves(FabaHeights26, x=DAS, y=Height, id=c(Plant_ID, Plot_ID), covariates=Genotype))){
    # Plant_ID alone identifies the plants, so only the plots are a coarser level
    expect_equal(levels_of(app), c(".individual", "Plot_ID"))
    shiny::testServer(app, {
      session$setInputs(filter1="All", others=TRUE, fixy=TRUE)
      # the individuals by default, as with a single id column
      expect_equal(length(shown()), length(unique(FabaHeights26$Plant_ID)))
      session$setInputs(level="Plot_ID", ind="1")
      expect_equal(shown(), unique(as.character(FabaHeights26$Plot_ID)))
      # the plot shows all its plants, each sorted by DAS
      p1 <- ind()
      plants <- unique(as.character(FabaHeights26$Plant_ID[FabaHeights26$Plot_ID == 1]))
      expect_equal(length(unique(p1$id)), length(plants))
      expect_true(all(tapply(p1$x, p1$id, function(v) !is.unsorted(v))))
      # the growth rates are those of each plant between its own measurements, none across two plants
      r <- indrates()
      for (i in unique(p1$id)){
        expect_equal(r[r$id == i, c("mid", "rate")], gcTMB:::growthrate(p1[p1$id == i, ])[, c("mid", "rate")],
                     ignore_attr=TRUE)
      }
      expect_equal(nrow(r), sum(tapply(p1$x, p1$id, length) - 1))
      expect_match(output$curve$src, "^data:image/png")
      expect_match(output$growth$src, "^data:image/png")
      # the table: a row of x, then a row of heights for each plant
      expect_equal(lengths(regmatches(output$obs, gregexpr("<tr>", output$obs))), length(plants) + 1)
      expect_match(output$info, "Individuals")
      expect_match(output$position, "Plot_ID 1 of 64")
      # the filters apply to the plots as to the plants
      g1 <- as.character(FabaHeights26$Genotype[1])
      session$setInputs(filter1=g1)
      expect_setequal(shown(), unique(as.character(FabaHeights26$Plot_ID[FabaHeights26$Genotype == g1])))
    })
  }
  # one id column, or several that each identify the individuals: no coarser level
  expect_equal(levels_of(viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID)), ".individual")
  d <- data.frame(t=rep(1:3, 4), a=rep(c("p", "q", "r", "s"), each=3), b=rep(1:4, each=3), h=1:12)
  expect_equal(levels_of(viewcurves(d, x=t, y=h, id=c(a, b))), ".individual")
})

test_that("viewcurves takes the columns unquoted, as aes() of ggplot2, and not as character strings", {
  vc <- viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID, covariates=c(Genotype, Treatment),
                   output="jpeg", file=tempfile(fileext=".jpeg"))
  expect_identical(names(vc$curves$data)[1:3], c("x", "y", "id"))
  expect_equal(vc$curves$data$x, FabaHeights26$DAS[order(FabaHeights26$Plant_ID, FabaHeights26$DAS)])
  d <- data.frame(Plot=1, Plant=2, `Plant ID`=3, check.names=FALSE)
  expect_identical(gcTMB:::columnnames(quote(c(Plot, Plant)), d, "id"), c("Plot", "Plant"))
  expect_identical(gcTMB:::columnnames(quote(`Plant ID`), d, "id"), "Plant ID")
  expect_null(gcTMB:::columnnames(NULL, d, "id"))
  # a column, not a variable of the same name
  DAS <- "Height"
  expect_identical(gcTMB:::columnnames(quote(DAS), FabaHeights26, "x", single=TRUE), "DAS")
  # character strings give an error with the unquoted form
  expect_error(viewcurves(FabaHeights26, x="DAS", y=Height, output="jpeg"),
               'x takes the columns unquoted, as aes() of ggplot2: x=DAS, not "DAS".', fixed=TRUE)
  expect_error(viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID, covariates=c("Genotype", Soil), output="jpeg"),
               'covariates=c(Genotype, Soil), not c("Genotype", Soil).', fixed=TRUE)
  cv <- c("Genotype", "Soil")
  expect_error(viewcurves(FabaHeights26, x=DAS, y=Height, covariates=cv, output="jpeg"), "columns not in data: cv")
  expect_error(viewcurves(FabaHeights26, x=Days, y=Height, output="jpeg"), "columns not in data: Days")
  expect_error(viewcurves(FabaHeights26, x=c(DAS, Height), y=Height, output="jpeg"), "x must be a single column")
  expect_error(viewcurves(FabaHeights26, y=Height, output="jpeg"), "argument x is missing")
  expect_error(viewcurves(FabaHeights26, x=1, y=Height, output="jpeg"), "x must be a column of data, unquoted, e.g. x=DAS; not 1.", fixed=TRUE)
})

test_that("output='jpeg' splits into panels by rows and cols and draws the mean curves of the groups", {
  # two groups g, two soils s, one individual of each group in each soil, all measured at t = 1:4;
  # z has 16 distinct values
  d <- data.frame(t=rep(1:4, 4), id=rep(c("a", "b", "c", "d"), each=4),
                  g=rep(c("g1", "g2", "g1", "g2"), each=4), s=rep(c("s1", "s2"), each=8), z=1:16)
  d$h <- c(1:4, 2*(1:4), 3*(1:4), 4*(1:4))
  pdf(NULL)
  on.exit(dev.off())
  vc <- viewcurves(d, x=t, y=h, id=id, covariates=g, cols=s, means=TRUE, output="jpeg", outliers=0)
  expect_s3_class(vc$curves$facet, "FacetGrid")
  expect_equal(levels(vc$curves$data$.col), c("s: s1", "s: s2"))
  expect_s3_class(vc$rate$facet, "FacetGrid")
  # the means of each group in each panel: here one individual each, so its own curve
  m <- vc$curves$layers[[2]]$data
  expect_equal(m$y[m$colour == "g1" & m$.col == "s: s1"], 1:4)
  expect_equal(m$y[m$colour == "g2" & m$.col == "s: s2"], 4*(1:4))
  # two individuals of g1 in s1, e measured only at t = 1 and 2: their mean where both are observed,
  # and that of a alone at t = 3 and 4 (at least half of the two)
  e <- rbind(d, data.frame(t=1:2, id="e", g="g1", s="s1", z=17:18, h=c(10, 20)))
  vm <- viewcurves(e, t, h, id, covariates=g, rows=s, means="only", output="jpeg")
  mm <- vm$curves$layers[[1]]$data
  expect_equal(mm$y[mm$colour == "g1" & mm$.row == "s: s1"], c(5.5, 11, 3, 4))
  # "only": the means alone, no individual curves and no red ones
  expect_length(vm$curves$layers, 2)
  expect_equal(nrow(vm$outliers), 0)
  expect_match(vm$curves$labels$title, "Mean curves")
  # without a discrete colour, the means of each panel in black
  vb <- viewcurves(d, t, h, id, rows=s, means=TRUE, output="jpeg", outliers=0)
  expect_equal(vb$curves$layers[[2]]$aes_params$colour, "black")
  expect_equal(nrow(vb$curves$layers[[2]]$data), 8)
  # the arguments are for output = "jpeg" only, and must be valid
  expect_error(viewcurves(d, t, h, id, rows=s), "for output = \"jpeg\"")
  expect_error(viewcurves(d, t, h, id, means="yes", output="jpeg"), "means must be")
  expect_error(viewcurves(d, t, h, id, rows=z, output="jpeg"), "at most 12 distinct values")
  expect_error(viewcurves(d, t, h, id, rows="s", output="jpeg"), "unquoted")
})
