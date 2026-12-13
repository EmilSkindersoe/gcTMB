#' Viewer of observed growth curves
#'
#' A Shiny app to step through the individuals of a data set and see the observed curve of each, with
#' the other individuals in the background, filters by covariates, colour and line type by
#' covariates, and below it the growth rate between successive observations (\code{output="html"}); or two
#' ggplot2 graphs of all the individuals, of the curves and of their growth rates, with the curves
#' of the largest increase and decrease between successive observations in red (\code{output="jpeg"}).
#'
#' The columns are given unquoted, as the aesthetics of \code{aes()} in ggplot2, e.g. \code{x=DAS}, and
#' several with \code{c()}, e.g. \code{id=c(Plot, Plant)}; a name with spaces in backticks, e.g.
#' \code{x=`Days after sowing`}. A character string, e.g. \code{x="DAS"}, gives an error.
#'
#' The individuals are the combinations of the \code{id} columns, e.g. \code{id=c(Plot, Plant)}
#' for plants numbered within plots, and are labelled by their values joined by ":". Without
#' \code{id}, all observations are one curve. The rows are sorted by \code{x} within each individual,
#' and rows with a missing \code{x} or \code{y} are left out.
#'
#' With several \code{id} columns, the app can also step through the values of each column that has
#' fewer values than there are individuals, e.g. the plots of \code{id=c(Plot_ID, Plant_ID)}: "Step
#' through" chooses the level, from the individuals (the default) to the coarsest column, and the
#' selected unit shows all its individuals together, each still a curve of its own, in both graphs.
#' The order of the \code{id} columns does not matter for this. Changing the level keeps the place: a
#' plant moves to its plot, and a plot to its first plant.
#'
#' Each covariate gets a filter: a choice of one value for a character, factor or logical covariate,
#' or a numeric one with at most 12 distinct values, and a range for the other numeric covariates.
#' The filters select observations, and the previous and next buttons (or the left and right arrow
#' keys) step through the individuals with observations left. The covariates can also set the colour
#' of the curves (a continuous scale for numeric covariates with more than 12 values) or their line
#' type (covariates with at most 6 values). The covariates of the selected individual, from its first
#' observation, are shown below the title of the graph. With "Same axes for all individuals" (on by
#' default), both graphs keep their axes as the individuals change: the graph of the curves the range
#' of \code{x} and \code{y} of all observations, and the graph of the growth rate the range of the
#' growth rates of all individuals. Moving the mouse over a graph shows the observation nearest to it:
#' its individual, \code{x} and \code{y} (the selected individual first, then the others shown), or on
#' the graph of the growth rate the interval and the rate.
#'
#' The growth rate is the difference of \code{y} between successive observations divided by the
#' difference of \code{x}, drawn at the middle of each interval; observations at the same \code{x} give no
#' rate.
#'
#' The app needs the package shiny. It is returned as a \code{shiny.appobj}, which starts when it is
#' printed, e.g. by calling \code{viewcurves()} at the console, or with \code{shiny::runApp()}.
#'
#' With \code{output="jpeg"}, the two graphs are drawn side by side, or written to the JPEG file
#' \code{file}. Without \code{colour} and \code{linetype}, the first two covariates set them: the one
#' with more distinct values the colour, the other the line type (if it has at most 6 values; the
#' first of them on a tie). A single covariate sets the colour. The \code{outliers} individuals
#' with the largest positive growth rate (the steepest increase between two successive observations)
#' and the \code{outliers} individuals with the most negative growth rate (the steepest decrease),
#' each individual counted at its own steepest interval, are drawn in red in the graph of the curves
#' and labelled at their last observation, the others fainter; they are reported by a message and
#' returned. A single wrong measurement shows up as an increase followed by a decrease, or the reverse.
#'
#' With \code{output="jpeg"}, \code{rows} and \code{cols} split both graphs into panels by a covariate,
#' as \code{facet_grid()} of ggplot2, e.g. \code{rows=Treatment, cols=Soil}; each individual goes to the
#' panel of its first observation. \code{means=TRUE} draws, in each panel, the mean curve of each
#' group of the colour (and line type) covariate as a thick line with points, over the individual
#' curves drawn fainter, and the mean growth rate likewise; \code{means="only"} draws the means
#' alone, without the individuals and the red ones. A mean is taken at each value of \code{x} at which
#' at least half of the individuals of its group are observed, so it needs individuals measured at the
#' same times, e.g. on the same days; a group with no such time gets no mean curve. With a colour
#' covariate on a continuous scale, the means are those of all the individuals of a panel, in black.
#'
#' @param data A data frame.
#' @param x The column of the times (the x axis), unquoted.
#' @param y The column of the response (the y axis), unquoted.
#' @param id Columns, unquoted, with \code{c()} for several, or NULL. The columns that together identify an individual; NULL (default)
#'   for a single curve of all observations. In the app, the individuals can also be stepped through
#'   by the values of one of several columns, e.g. by plot, see Details.
#' @param covariates Columns, unquoted, with \code{c()} for several, or NULL. Columns for the filters and the colour and line type of
#'   the curves.
#' @param colour,linetype A column, unquoted, or NULL. The covariate that sets the colour or the line type;
#'   NULL (default) for none when the app starts (both can be changed in the app), and for the first
#'   two covariates with \code{output="jpeg"}.
#' @param rows,cols A column, unquoted, or NULL (default). With \code{output="jpeg"}, the covariate
#'   whose values split the graphs into rows or columns of panels: a character, factor or logical
#'   column, or a numeric one with at most 12 distinct values. It need not be among \code{covariates}.
#' @param means Logical or "only". With \code{output="jpeg"}, TRUE draws the mean curves of the groups
#'   over the individual curves, "only" the mean curves alone; FALSE (default) none.
#' @param output Character string. "html" (default) for the Shiny app; "jpeg" for the two graphs of
#'   all the individuals.
#' @param outliers Non-negative integer. With \code{output="jpeg"}, the number of individuals drawn in
#'   red for each direction, the largest increase and the largest decrease between successive
#'   observations, so up to twice as many individuals in all; 0 for none. Default 1. The same
#'   argument of \code{\link{plot.gcTMB}} counts the observations with the largest absolute residuals.
#' @param ... Only for misspelled argument names: a name within one or two letters of exactly one
#'   argument is read as that argument, with a message, e.g. \code{covariate} as \code{covariates}, and the
#'   British or American spelling of an argument (e.g. \code{color} for \code{colour}) without one;
#'   any other argument is an error, as for a function without \code{...}. The methods of gcTMB
#'   read misspelled arguments in the same way.
#' @param file Character string or NULL. With \code{output="jpeg"}, the JPEG file to write the two
#'   graphs to (12 inches wide, 5 inches high plus 2.5 for each row of panels after the first, at 150
#'   dpi); NULL (default) draws them.
#'
#' @return With \code{output="html"}, a \code{shiny.appobj}. With \code{output="jpeg"}, invisibly, a
#'   list of the two ggplot graphs, \code{curves} and \code{rate}, and \code{outliers}, a data frame
#'   of the individuals drawn in red: \code{id}, \code{direction} ("increase" or "decrease"),
#'   \code{rate} (the growth rate) and \code{from} and \code{to} (the interval of \code{x}); with
#'   \code{means="only"}, none.
#'
#' @examples
#' if (interactive() && requireNamespace("shiny", quietly=TRUE)) {
#'   viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID,
#'              covariates=c(Genotype, Treatment, Soil), colour=Genotype)
#'   # step through the plots, with all the plants of a plot together ("Step through" in the app)
#'   viewcurves(FabaHeights26, x=DAS, y=Height, id=c(Plot_ID, Plant_ID),
#'              covariates=c(Genotype, Treatment, Soil), colour=Genotype)
#' }
#' # the curves and growth rates of all plants, coloured by genotype, line type by treatment, with
#' # the plants of the steepest increase and decrease between two measurements in red
#' vc <- viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID,
#'                  covariates=c(Genotype, Treatment), output="jpeg")
#' vc$outliers
#' # split by treatment and soil, with the mean curve of each genotype
#' viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID, covariates=Genotype,
#'            rows=Treatment, cols=Soil, means=TRUE, output="jpeg", outliers=0)
#' @export
viewcurves <- function(data, x, y, id=NULL, covariates=NULL, colour=NULL, linetype=NULL,
                       rows=NULL, cols=NULL, means=FALSE, output=c("html", "jpeg"), outliers=1, file=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "viewcurves"))) return(eval.parent(cl))
  unusedargs(match.call())
  output <- match.arg(output)
  # the columns, unquoted as in aes() of ggplot2: x=DAS, id=c(Plot, Plant)
  if (!is.data.frame(data)) stop("data must be a data frame.", call.=FALSE)
  x <- columnnames(substitute(x), data, "x", single=TRUE)
  y <- columnnames(substitute(y), data, "y", single=TRUE)
  id <- columnnames(substitute(id), data, "id")
  covariates <- columnnames(substitute(covariates), data, "covariates")
  colour <- columnnames(substitute(colour), data, "colour", single=TRUE)
  linetype <- columnnames(substitute(linetype), data, "linetype", single=TRUE)
  rows <- columnnames(substitute(rows), data, "rows", single=TRUE)
  cols <- columnnames(substitute(cols), data, "cols", single=TRUE)
  if (!(isFALSE(means) || isTRUE(means) || identical(means, "only"))) stop('means must be TRUE, FALSE or "only".', call.=FALSE)
  if (output == "html" && (!is.null(rows) || !is.null(cols) || !isFALSE(means))){
    stop('rows, cols and means are for output = "jpeg"; the app shows one individual at a time.', call.=FALSE)
  }
  d <- curvedata(data, x, y, id, union(covariates, c(rows, cols)))
  ids <- unique(as.character(d$id))
  numx <- function(v) is.numeric(v) && length(unique(v)) > 12
  colchoices <- c("None", covariates)
  ltchoices <- c("None", Filter(function(v) !numx(d[[v]]) && length(unique(d[[v]])) <= 6, covariates))
  idname <- if (is.null(id)) "Individual" else paste(id, collapse=":")
  if (output == "jpeg"){
    if (!is.numeric(outliers) || length(outliers) != 1 || is.na(outliers) || outliers < 0 || outliers != round(outliers)){
      stop("outliers must be a non-negative integer.", call.=FALSE)
    }
    # the first two covariates: colour by the one with more values, line type by the other
    if (is.null(colour) && is.null(linetype) && length(covariates) > 0){
      cv <- covariates[seq_len(min(2, length(covariates)))]
      nv <- vapply(cv, function(v) length(unique(d[[v]][!is.na(d[[v]])])), numeric(1))
      ordv <- order(-nv)
      colour <- cv[ordv[1]]
      if (length(cv) == 2 && cv[ordv[2]] %in% ltchoices) linetype <- cv[ordv[2]]
    }
  }
  if (!is.null(colour) && !(colour %in% colchoices)) stop("colour must be one of the covariates.", call.=FALSE)
  if (!is.null(linetype) && !(linetype %in% ltchoices)) stop("linetype must be one of the covariates with at most 6 values.", call.=FALSE)
  for (f in c(rows, cols)){
    if (numx(d[[f]])) stop("rows and cols must be columns with at most 12 distinct values; ", f, " has more.", call.=FALSE)
  }
  if (output == "jpeg") return(staticcurves(d, x, y, idname, colour, linetype, numx, outliers, file, rows, cols, means))
  if (!requireNamespace("shiny", quietly=TRUE)) stop("viewcurves() needs the package shiny.", call.=FALSE)
  if (is.null(colour)) colour <- "None"
  if (is.null(linetype)) linetype <- "None"
  xr <- range(d$x)
  yr <- range(d$y)
  # the number of decimals of x and y in the whole data, the same for every individual
  dx <- decimals(d$x)
  dy <- decimals(d$y)
  # the range of the growth rates of all individuals, for the fixed axis of the growth rate graph
  rr <- allrates(d)$y
  rr <- if (length(rr) > 0) range(rr) else NULL

  # the levels to step through: the individuals, and each id column with fewer values (e.g. the plots
  # of id=c(Plot, Plant)), from the finest to the coarsest. A unit of a coarser level is all the
  # individuals with its value; each individual is still a curve of its own
  idvals <- list()
  if (length(id) > 1){
    lab <- do.call(paste, c(lapply(id, function(v) as.character(data[[v]])), sep=":"))
    first <- match(ids, lab)
    for (v in id) idvals[[v]] <- as.character(data[[v]])[first]
  }
  coarse <- character(0)
  if (length(idvals) > 0){
    nval <- vapply(names(idvals), function(v) length(unique(idvals[[v]])), numeric(1))
    coarse <- names(idvals)[nval > 1 & nval < length(ids)]
    coarse <- coarse[order(-nval[coarse])]
  }
  levelchoices <- stats::setNames(c(".individual", coarse), c(idname, coarse))
  # the unit of each row of dd at level l: its individual, or its value of the id column l
  unitof <- function(dd, l) if (l == ".individual") as.character(dd$id) else idvals[[l]][match(as.character(dd$id), ids)]

  # a filter for each covariate: a choice of one value, or a range
  filterinput <- function(k){
    v <- d[[covariates[k]]]
    if (numx(v)){
      shiny::sliderInput(paste0("filter", k), covariates[k], min=min(v, na.rm=TRUE), max=max(v, na.rm=TRUE),
                         value=range(v, na.rm=TRUE))
    } else {
      shiny::selectInput(paste0("filter", k), covariates[k], c("All", sort(unique(as.character(v[!is.na(v)])))))
    }
  }

  ui <- shiny::fluidPage(
    shiny::titlePanel(paste("Observed curves of", y)),
    shiny::sidebarLayout(
      shiny::sidebarPanel(
        width=3,
        lapply(seq_along(covariates), filterinput),
        if (length(coarse) > 0) shiny::selectInput("level", "Step through", levelchoices),
        shiny::selectizeInput("ind", idname, choices=ids),
        shiny::fluidRow(
          shiny::column(6, shiny::actionButton("prev", "< Previous", width="100%")),
          shiny::column(6, shiny::actionButton("nxt", "Next >", width="100%"))
        ),
        shiny::tags$p(shiny::textOutput("position"), style="margin-top: 8px; color: grey;"),
        shiny::hr(),
        if (length(covariates) > 0) shiny::selectInput("colour", "Colour by", colchoices, selected=colour),
        if (length(ltchoices) > 1) shiny::selectInput("linetype", "Line type by", ltchoices, selected=linetype),
        shiny::checkboxInput("others", "Show the other individuals", TRUE),
        shiny::checkboxInput("fixy", "Same axes for all individuals", TRUE),
        shiny::hr(),
        shiny::tableOutput("info")
      ),
      shiny::mainPanel(
        width=9,
        # the graphs with a tooltip of the observation nearest to the mouse
        shiny::div(style="position: relative;",
                   shiny::plotOutput("curve", height="450px", hover=shiny::hoverOpts("curvehover", delay=50, delayType="throttle")),
                   shiny::uiOutput("curvetip")),
        shiny::div(style="position: relative;",
                   shiny::plotOutput("growth", height="300px", hover=shiny::hoverOpts("growthhover", delay=50, delayType="throttle")),
                   shiny::uiOutput("growthtip")),
        shiny::div(shiny::tableOutput("obs"), style="overflow-x: auto;")
      )
    ),
    # the left and right arrow keys step through the individuals
    shiny::tags$script(shiny::HTML("
      document.addEventListener('keydown', function(e) {
        if (['INPUT', 'TEXTAREA'].includes(document.activeElement.tagName)) return;
        if (e.key === 'ArrowLeft')  document.getElementById('prev').click();
        if (e.key === 'ArrowRight') document.getElementById('nxt').click();
      });"))
  )

  server <- function(input, output, session){
    # the observations that pass the filters
    kept <- shiny::reactive({
      keep <- rep(TRUE, nrow(d))
      for (k in seq_along(covariates)){
        f <- input[[paste0("filter", k)]]
        if (is.null(f)) next
        v <- d[[covariates[k]]]
        if (numx(v)) keep <- keep & !is.na(v) & v >= f[1] & v <= f[2]
        else if (f != "All") keep <- keep & !is.na(v) & as.character(v) == f
      }
      d[keep, , drop=FALSE]
    })
    # the level stepped through, and the units of it with observations left, in the order of the data
    lev <- shiny::reactive(if (is.null(input$level)) ".individual" else input$level)
    unitname <- shiny::reactive(if (lev() == ".individual") idname else lev())
    shown <- shiny::reactive(unique(unitof(kept(), lev())))

    # after a change of the filters, the selection stays if it is still shown; after a change of the
    # level, it moves to the unit that holds the selected one (a plant to its plot, a plot to its first
    # plant)
    prevlev <- shiny::reactiveVal(".individual")
    shiny::observeEvent(shown(), {
      s <- shown()
      cur <- input$ind
      if (!identical(prevlev(), lev())){
        k <- kept()
        m <- unitof(k, lev())[unitof(k, prevlev()) %in% cur]
        cur <- if (length(m) > 0) m[1] else NULL
        prevlev(lev())
      }
      sel <- if (isTRUE(cur %in% s)) cur else s[1]
      shiny::updateSelectizeInput(session, "ind", label=unitname(), choices=s, selected=sel)
    })
    step <- function(k){
      s <- shown()
      if (length(s) > 0) shiny::updateSelectizeInput(session, "ind", selected=stepid(s, input$ind, k))
    }
    shiny::observeEvent(input$prev, step(-1))
    shiny::observeEvent(input$nxt, step(1))

    output$position <- shiny::renderText({
      s <- shown()
      if (length(s) == 0) return("No observations pass the filters.")
      paste0(unitname(), " ", match(input$ind, s), " of ", length(s), " (arrow keys step through them)")
    })

    # the observations of the selected individual that pass the filters, with the mapped covariates
    mapped <- function(dd){
      cv <- if (is.null(input$colour)) "None" else input$colour
      lt <- if (is.null(input$linetype)) "None" else input$linetype
      if (cv != "None") dd$colour <- if (numx(d[[cv]])) dd[[cv]] else factor(dd[[cv]], levels=sort(unique(d[[cv]])))
      if (lt != "None") dd$linetype <- factor(dd[[lt]], levels=sort(unique(d[[lt]])))
      dd
    }
    # the observations of the selected unit: one individual, or all the individuals of e.g. a plot,
    # each still its own curve (grouped by id), so that no line joins two individuals
    ind <- shiny::reactive({
      shiny::req(input$ind)
      dd <- kept()
      dd[unitof(dd, lev()) == input$ind, , drop=FALSE]
    })
    # the growth rates of the selected individuals, each between its own successive observations
    indrates <- shiny::reactive({
      p1 <- ind()
      r <- lapply(split(p1, factor(p1$id, levels=unique(p1$id))), function(di){
        ri <- growthrate(di)
        ri$id <- rep(di$id[1], nrow(ri))
        ri
      })
      if (length(r) == 0) return(data.frame(mid=numeric(0), rate=numeric(0), from=numeric(0), to=numeric(0), id=character(0)))
      r <- do.call(rbind, r)
      rownames(r) <- NULL
      r
    })

    output$curve <- shiny::renderPlot({
      p1 <- mapped(ind())
      shiny::req(nrow(p1) > 0)
      bg <- mapped(kept())
      bg <- bg[!(bg$id %in% p1$id), , drop=FALSE]
      hascol <- !is.null(p1$colour)
      haslt <- !is.null(p1$linetype)
      aesl <- if (hascol && haslt) ggplot2::aes(x=x, y=y, group=id, colour=colour, linetype=linetype)
              else if (hascol) ggplot2::aes(x=x, y=y, group=id, colour=colour)
              else if (haslt) ggplot2::aes(x=x, y=y, group=id, linetype=linetype)
              else ggplot2::aes(x=x, y=y, group=id)
      g <- ggplot2::ggplot(mapping=aesl)
      if (input$others && nrow(bg) > 0){
        g <- g + if (hascol) ggplot2::geom_line(data=bg, alpha=0.3) else ggplot2::geom_line(data=bg, colour="grey80")
      }
      # the selected individual: with a colour covariate, outlined in black to stand out from the others
      if (hascol){
        g <- g + ggplot2::geom_line(data=p1, colour="black", linewidth=2.6, show.legend=FALSE) +
          ggplot2::geom_line(data=p1, linewidth=1.4) +
          ggplot2::geom_point(data=p1, ggplot2::aes(fill=colour), shape=21, colour="black", size=3, show.legend=FALSE)
        if (is.numeric(p1$colour)) g <- g + scale_fill_gcTMB(discrete=FALSE)
        else g <- g + scale_fill_gcTMB(drop=FALSE)
      } else {
        g <- g + ggplot2::geom_line(data=p1, linewidth=1.3, colour=singlecolour()) +
          ggplot2::geom_point(data=p1, size=2.5, colour=singlecolour())
      }
      if (hascol && is.numeric(p1$colour)) g <- g + scale_colour_gcTMB(discrete=FALSE)
      if (hascol && is.factor(p1$colour)) g <- g + scale_colour_gcTMB(drop=FALSE)
      if (haslt) g <- g + ggplot2::scale_linetype_discrete(drop=FALSE)
      # the covariates at the first observation of each selected individual, their distinct values
      firsts <- p1[!duplicated(p1$id), , drop=FALSE]
      sub <- if (length(covariates) > 0) paste(paste(covariates, vapply(covariates, function(v) paste(unique(as.character(firsts[[v]])), collapse=" / "), ""),
                                                     sep=": "), collapse=", ")
      nind <- nrow(firsts)
      title <- paste(unitname(), input$ind)
      if (nind > 1) title <- paste0(title, " (", nind, " individuals)")
      g <- g + ggplot2::labs(title=title, subtitle=sub, x=x, y=y,
                             colour=if (hascol) input$colour, linetype=if (haslt) input$linetype) +
        theme_gcTMB(base_size=14)
      if (input$fixy) g <- g + ggplot2::coord_cartesian(xlim=xr, ylim=yr)
      g
    })

    output$growth <- shiny::renderPlot({
      r <- indrates()
      shiny::req(nrow(r) > 0)
      g <- ggplot2::ggplot(r, ggplot2::aes(x=mid, y=rate, group=id)) +
        ggplot2::geom_hline(yintercept=0, colour="grey50") +
        ggplot2::geom_line(colour=unname(gcTMBpalette(2)[2]), linewidth=1) +
        ggplot2::geom_point(colour=unname(gcTMBpalette(2)[2]), size=2.5) +
        ggplot2::labs(x=paste(x, "(middle of interval)"), y=paste("Growth rate of", y, "per unit of", x)) +
        theme_gcTMB(base_size=14)
      if (input$fixy) g <- g + ggplot2::coord_cartesian(xlim=xr, ylim=rr)
      g
    })

    # tooltips: the observation of the selected individual nearest to the mouse, else that of the other
    # individuals shown; on the growth rate graph, the interval of the selected individual
    tip <- function(hover, lines){
      if (is.null(hover) || length(lines) == 0) return(NULL)
      shiny::div(shiny::HTML(paste(lines, collapse="<br>")),
                 style=paste0("position: absolute; pointer-events: none; z-index: 100; left: ", hover$coords_css$x + 14,
                              "px; top: ", hover$coords_css$y + 14, "px; background: rgba(255, 255, 255, 0.92); ",
                              "border: 1px solid #999; border-radius: 4px; padding: 4px 8px; font-size: 13px; white-space: nowrap;"))
    }
    output$curvetip <- shiny::renderUI({
      h <- input$curvehover
      if (is.null(h)) return(NULL)
      near <- function(dd) if (nrow(dd) == 0) dd else shiny::nearPoints(dd, h, xvar="x", yvar="y", threshold=10, maxpoints=1)
      pt <- near(ind())
      if (nrow(pt) == 0 && isTRUE(input$others)){
        dd <- kept()
        pt <- near(dd[!(dd$id %in% ind()$id), , drop=FALSE])
      }
      if (nrow(pt) == 0) return(NULL)
      tip(h, obstext(pt, idname, x, y, dx, dy))
    })
    output$growthtip <- shiny::renderUI({
      h <- input$growthhover
      if (is.null(h)) return(NULL)
      r <- indrates()
      if (nrow(r) == 0) return(NULL)
      pt <- shiny::nearPoints(r, h, xvar="mid", yvar="rate", threshold=10, maxpoints=1)
      if (nrow(pt) == 0) return(NULL)
      # with several individuals shown, also the one the rate belongs to
      lines <- ratetext(pt, x, y, dx)
      if (length(unique(r$id)) > 1) lines <- c(paste0("<b>", idname, " ", htmlesc(pt$id[1]), "</b>"), lines)
      tip(h, lines)
    })

    output$info <- shiny::renderTable({
      p1 <- ind()
      shiny::req(nrow(p1) > 0)
      n <- nrow(p1)
      ni <- length(unique(p1$id))
      if (ni > 1){
        top <- which.max(p1$y)
        return(data.frame(` `=c("Individuals", "Observations", "Largest"),
                          Value=c(ni, n, paste(fmtdec(p1$y[top], dy), "at", fmtdec(p1$x[top], dx), "of", p1$id[top])),
                          check.names=FALSE))
      }
      data.frame(` `=c("Observations", "First", "Last", "Largest"),
                 Value=c(n, paste(fmtdec(p1$y[1], dy), "at", fmtdec(p1$x[1], dx)),
                         paste(fmtdec(p1$y[n], dy), "at", fmtdec(p1$x[n], dx)), fmtdec(max(p1$y), dy)), check.names=FALSE)
    })

    output$obs <- shiny::renderTable({
      p1 <- ind()
      # no observations (e.g. at the start, before the filters exist): no table, as xtable fails on a
      # matrix without columns
      shiny::req(nrow(p1) > 0)
      pid <- unique(p1$id)
      if (length(pid) == 1){
        m <- rbind(fmtdec(p1$x, dx), fmtdec(p1$y, dy))
        rownames(m) <- c(x, y)
        return(m)
      }
      # several individuals: a row of y for each, under the values of x of all of them
      xs <- sort(unique(p1$x))
      m <- do.call(rbind, c(list(fmtdec(xs, dx)), lapply(pid, function(i){
        di <- p1[p1$id == i, , drop=FALSE]
        v <- rep("", length(xs))
        v[match(di$x, xs)] <- fmtdec(di$y, dy)
        v
      })))
      rownames(m) <- c(x, paste(y, "of", pid))
      m
    }, rownames=TRUE, colnames=FALSE)
  }

  shiny::shinyApp(ui, server)
}

# the lines of the tooltip of an observation (a row of the data of viewcurves): its individual, x and y,
# with dx and dy decimals (NULL: as format() shows them)
obstext <- function(pt, idname, xname, yname, dx=NULL, dy=NULL){
  c(paste0("<b>", idname, " ", htmlesc(pt$id[1]), "</b>"),
    paste0(htmlesc(xname), ": ", fmtdec(pt$x[1], dx)), paste0(htmlesc(yname), ": ", fmtdec(pt$y[1], dy)))
}

# the lines of the tooltip of a growth rate (a row of growthrate()): its interval, with dx decimals, and
# the rate
ratetext <- function(pt, xname, yname, dx=NULL){
  c(paste0("<b>", htmlesc(xname), " ", fmtdec(pt$from[1], dx), " to ", fmtdec(pt$to[1], dx), "</b>"),
    paste0("Growth rate of ", htmlesc(yname), ": ", format(pt$rate[1], digits=4)))
}

# the number of decimals needed to show every finite value of v exactly, up to 6
decimals <- function(v){
  v <- v[is.finite(v)]
  for (k in 0:5) if (all(abs(v*10^k - round(v*10^k)) < 1e-6)) return(k)
  6L
}

# v with k decimals, or as format() shows it for k = NULL
fmtdec <- function(v, k=NULL){
  if (is.null(k)) format(v, trim=TRUE) else formatC(v, format="f", digits=k)
}

htmlesc <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", as.character(s), fixed=TRUE), fixed=TRUE), fixed=TRUE)

# the data of viewcurves: columns x, y and id (the individual), the covariates under their own names,
# without the rows with a missing x or y, sorted by x within the individuals
curvedata <- function(data, x, y, id=NULL, covariates=NULL){
  if (!is.data.frame(data)) stop("data must be a data frame.", call.=FALSE)
  one <- function(v, what) if (!is.character(v) || length(v) != 1) stop(what, " must be a single column name.", call.=FALSE)
  one(x, "x")
  one(y, "y")
  if (!is.null(id) && !is.character(id)) stop("id must be a character vector of column names or NULL.", call.=FALSE)
  if (!is.null(covariates) && !is.character(covariates)) stop("covariates must be a character vector of column names or NULL.", call.=FALSE)
  miss <- setdiff(c(x, y, id, covariates), names(data))
  if (length(miss) > 0) stop("columns not in data: ", paste(miss, collapse=", "), ".", call.=FALSE)
  if (!is.numeric(data[[x]]) || !is.numeric(data[[y]])) stop("x and y must be numeric columns.", call.=FALSE)
  bad <- intersect(covariates, c("x", "y", "id", "colour", "linetype"))
  if (length(bad) > 0) stop("covariates cannot be named ", paste(bad, collapse=", "), "; rename the columns.", call.=FALSE)
  d <- data.frame(x=data[[x]], y=data[[y]],
                  id=if (is.null(id)) "all" else do.call(paste, c(lapply(id, function(v) as.character(data[[v]])), sep=":")))
  for (v in covariates) d[[v]] <- data[[v]]
  d <- d[!is.na(d$x) & !is.na(d$y), , drop=FALSE]
  if (nrow(d) == 0) stop("no rows with both x and y observed.", call.=FALSE)
  # individuals in the order of the id columns (factor levels or sorted values), then by x
  ord <- if (is.null(id)) order(d$x) else {
    keys <- lapply(id, function(v) data[[v]][!is.na(data[[x]]) & !is.na(data[[y]])])
    do.call(order, c(keys, list(d$x)))
  }
  d <- d[ord, , drop=FALSE]
  rownames(d) <- NULL
  d
}

# the individual k steps from cur in s, wrapping around at the ends; the first if cur is not in s
stepid <- function(s, cur, k){
  i <- match(cur, s)
  s[if (is.na(i)) 1 else (i - 1 + k) %% length(s) + 1]
}

# growth rate between successive observations of one individual, at the middle of each interval, and
# the end of the interval (to)
growthrate <- function(d){
  n <- nrow(d)
  if (n < 2) return(data.frame(mid=numeric(0), rate=numeric(0), from=numeric(0), to=numeric(0)))
  dx <- diff(d$x)
  r <- data.frame(mid=(d$x[-n] + d$x[-1])/2, rate=diff(d$y)/dx, from=d$x[-n], to=d$x[-1])
  r[dx > 0, , drop=FALSE]
}

# the growth rates of all individuals, in columns x (middle of the interval), y (rate) and id, with the
# colour and linetype columns of d (if any) of each individual's first observation
allrates <- function(d){
  rd <- do.call(rbind, lapply(split(d, factor(d$id, levels=unique(d$id))), function(di){
    r <- growthrate(di)
    if (nrow(r) == 0) return(NULL)
    out <- data.frame(x=r$mid, y=r$rate, id=di$id[1])
    if (!is.null(di$colour)) out$colour <- di$colour[1]
    if (!is.null(di$linetype)) out$linetype <- di$linetype[1]
    out
  }))
  if (is.null(rd)) rd <- data.frame(x=numeric(0), y=numeric(0), id=character(0))
  rownames(rd) <- NULL
  rd
}

# the individuals with the largest increase (largest positive growth rate) and the largest decrease
# (most negative growth rate) between successive observations, n of each, each at its own extreme
largestchanges <- function(d, n){
  none <- data.frame(id=character(0), direction=character(0), rate=numeric(0), from=numeric(0), to=numeric(0))
  if (n == 0) return(none)
  ch <- do.call(rbind, lapply(split(d, factor(d$id, levels=unique(d$id))), function(di){
    r <- growthrate(di)
    if (nrow(r) == 0) return(NULL)
    rbind(data.frame(id=di$id[1], direction="increase", r[which.max(r$rate), c("rate", "from", "to")]),
          data.frame(id=di$id[1], direction="decrease", r[which.min(r$rate), c("rate", "from", "to")]))
  }))
  if (is.null(ch)) return(none)
  inc <- ch[ch$direction == "increase" & ch$rate > 0, ]
  dec <- ch[ch$direction == "decrease" & ch$rate < 0, ]
  out <- rbind(utils::head(inc[order(-inc$rate), ], n), utils::head(dec[order(dec$rate), ], n))
  rownames(out) <- NULL
  out
}

# the two graphs of output="jpeg": the curves of all individuals, with the highlighted ones in red and
# labelled, and their growth rates (in columns x and y, so that they use the same mapping)
staticcurves <- function(d, xname, yname, idname, colour, linetype, numx, outliers, file,
                         rows=NULL, cols=NULL, means=FALSE){
  hascol <- !is.null(colour)
  haslt <- !is.null(linetype)
  if (hascol) d$colour <- if (numx(d[[colour]])) d[[colour]] else factor(d[[colour]], levels=sort(unique(d[[colour]])))
  if (haslt) d$linetype <- factor(d[[linetype]], levels=sort(unique(d[[linetype]])))
  # the panels: each individual in the panel of its first observation, labelled "covariate: value"
  first <- match(d$id, d$id)
  facets <- c(.row=rows, .col=cols)
  for (f in names(facets)){
    v <- d[[facets[[f]]]]
    lv <- if (is.factor(v)) levels(droplevels(v)) else sort(unique(v))
    d[[f]] <- factor(paste(facets[[f]], v[first], sep=": "), levels=paste(facets[[f]], lv, sep=": "))
  }
  onlymeans <- identical(means, "only")
  if (onlymeans) outliers <- 0
  facet <- function(g){
    if (length(facets) == 0) return(g)
    g + ggplot2::facet_grid(rows=if (!is.null(rows)) ggplot2::vars(.row), cols=if (!is.null(cols)) ggplot2::vars(.col))
  }
  discol <- hascol && !is.numeric(d$colour)
  aesl <- if (hascol && haslt) ggplot2::aes(x=x, y=y, group=id, colour=colour, linetype=linetype)
          else if (hascol) ggplot2::aes(x=x, y=y, group=id, colour=colour)
          else if (haslt) ggplot2::aes(x=x, y=y, group=id, linetype=linetype)
          else ggplot2::aes(x=x, y=y, group=id)
  lines <- function(alpha) if (hascol) ggplot2::geom_line(alpha=alpha) else ggplot2::geom_line(alpha=alpha, colour="grey40")
  styled <- function(g){
    if (hascol) g <- g + scale_colour_gcTMB(discrete=!is.numeric(d$colour))
    g + ggplot2::labs(colour=colour, linetype=linetype) + theme_gcTMB()
  }

  hl <- largestchanges(d, outliers)
  dx <- decimals(d$x)
  hd <- d[d$id %in% hl$id, , drop=FALSE]
  gc <- ggplot2::ggplot(d, aesl)
  if (!onlymeans) gc <- gc + lines(if (!isFALSE(means)) 0.2 else if (nrow(hd) > 0) 0.35 else 0.7)
  gc <- gc + meanlayers(groupmeans(d, discol, haslt, means), discol, haslt)
  if (nrow(hd) > 0){
    last <- hd[!duplicated(hd$id, fromLast=TRUE), , drop=FALSE]
    gc <- gc + ggplot2::geom_line(data=hd, colour=gcTMBcol$highlight, linewidth=1.1, show.legend=FALSE) +
      ggplot2::geom_text(data=last, ggplot2::aes(label=id), colour=gcTMBcol$highlight, hjust=-0.15, size=3.5, show.legend=FALSE) +
      ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(0.05, 0.12))) +
      ggplot2::coord_cartesian(clip="off")
  }
  gc <- facet(styled(gc)) + ggplot2::labs(title=paste(if (onlymeans) "Mean curves of" else "Observed curves of", yname),
                                           x=xname, y=yname)

  rd <- allrates(d)
  for (f in names(facets)) rd[[f]] <- d[[f]][match(rd$id, d$id)]
  gr <- ggplot2::ggplot(rd, aesl) + ggplot2::geom_hline(yintercept=0, colour="grey50")
  if (!onlymeans) gr <- gr + lines(if (!isFALSE(means)) 0.2 else 0.5)
  gr <- gr + meanlayers(groupmeans(rd, discol, haslt, means, quiet=TRUE), discol, haslt)
  gr <- facet(styled(gr)) + ggplot2::labs(title=paste("Growth rate of", yname), x=paste(xname, "(middle of interval)"),
                                   y=paste("Growth rate per unit of", xname))

  for (i in seq_len(nrow(hl))){
    message("Largest ", hl$direction[i], " between successive observations: ", idname, " ", hl$id[i], " (growth rate ",
            format(hl$rate[i], digits=3), " from ", xname, " ", fmtdec(hl$from[i], dx), " to ", fmtdec(hl$to[i], dx), ")")
  }
  plots <- list(curves=gc, rate=gr)
  if (!is.null(file)){
    nr <- if (is.null(rows)) 1 else nlevels(d$.row)
    grDevices::jpeg(file, width=12, height=5 + 2.5*(nr - 1), units="in", res=150, quality=95)
    on.exit(grDevices::dev.off())
  }
  drawplots(plots, ncol=2)
  invisible(c(plots, list(outliers=hl)))
}

# the mean y of each group (the colour and line type groups, if discrete, within each panel .row and
# .col) at each x at which at least half of the individuals of the group are observed, with a column
# .group that tells the groups apart; NULL without means
groupmeans <- function(d, bycol, bylt, means, quiet=FALSE){
  if (isFALSE(means) || nrow(d) == 0) return(NULL)
  keys <- intersect(c(if (bycol) "colour", if (bylt) "linetype", ".row", ".col"), names(d))
  grp <- if (length(keys) == 0) factor(rep("all", nrow(d))) else interaction(d[keys], drop=TRUE, lex.order=TRUE)
  out <- do.call(rbind, lapply(split(seq_len(nrow(d)), grp, drop=TRUE), function(i){
    di <- d[i, , drop=FALSE]
    n <- tapply(di$id, di$x, function(v) length(unique(v)))
    m <- tapply(di$y, di$x, mean)
    keep <- n >= length(unique(di$id))/2
    if (!any(keep)) return(NULL)
    r <- data.frame(x=as.numeric(names(m))[keep], y=as.numeric(m)[keep], .group=as.character(grp[i[1]]))
    for (k in keys) r[[k]] <- di[[k]][1]
    r
  }))
  if (is.null(out) && !quiet) message("No group has a time at which at least half of its individuals are observed: no means are drawn.")
  out
}

# the layers of the mean curves: thick lines with points, coloured by group or black
meanlayers <- function(m, bycol, bylt){
  if (is.null(m)) return(NULL)
  a <- if (bycol && bylt) ggplot2::aes(x=x, y=y, group=.group, colour=colour, linetype=linetype)
       else if (bycol) ggplot2::aes(x=x, y=y, group=.group, colour=colour)
       else if (bylt) ggplot2::aes(x=x, y=y, group=.group, linetype=linetype)
       else ggplot2::aes(x=x, y=y, group=.group)
  fixed <- if (bycol) list() else list(colour="black")
  list(do.call(ggplot2::geom_line, c(list(data=m, mapping=a, linewidth=1.2, inherit.aes=FALSE), fixed)),
       do.call(ggplot2::geom_point, c(list(data=m, mapping=a, size=1.6, inherit.aes=FALSE, show.legend=FALSE), fixed)))
}

utils::globalVariables(c("mid", "rate", "id", "colour", "linetype", "label", ".row", ".col", ".group"))

# draw ggplot objects on one page, in ncol columns (also used by plot.gcTMB())
drawplots <- function(plots, ncol=NULL){
  n <- length(plots)
  if (is.null(ncol)) ncol <- ceiling(sqrt(n))
  nrow <- ceiling(n/ncol)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout=grid::grid.layout(nrow, ncol)))
  for (i in seq_len(n)){
    print(plots[[i]], vp=grid::viewport(layout.pos.row=(i - 1) %/% ncol + 1, layout.pos.col=(i - 1) %% ncol + 1))
  }
  grid::popViewport()
}

# the column names of an argument of viewcurves, given unquoted as in aes() of ggplot2: a name of a column
# of data (x=DAS, or `Plant ID` with backticks), c() of names (id=c(Plot, Plant)), or NULL. A character
# string, e.g. x="DAS", gives an error that shows the unquoted form, as do names that are not columns.
columnnames <- function(e, data, what, single=FALSE){
  if (is.null(e)) return(NULL)
  if (identical(e, quote(expr=))) stop("argument ", what, " is missing.", call.=FALSE)
  els <- if (is.call(e) && identical(e[[1]], as.name("c"))) as.list(e)[-1] else list(e)
  str <- vapply(els, is.character, logical(1))
  if (any(str)){
    shown <- vapply(els, function(el) if (is.character(el)) paste(el, collapse=", ") else deparse1(el), character(1))
    stop(what, " takes the columns unquoted, as aes() of ggplot2: ", what, "=",
         if (length(els) > 1) paste("c(", paste(shown, collapse=", "), ")", sep="") else shown,
         ", not ", deparse1(e), ".", call.=FALSE)
  }
  if (!all(vapply(els, is.name, logical(1)))){
    stop(what, " must be ", if (single) "a column" else "columns", " of data, unquoted, e.g. ", what, "=",
         if (single) "DAS" else "c(Genotype, Soil)", "; not ", deparse1(e), ".", call.=FALSE)
  }
  out <- vapply(els, as.character, character(1))
  miss <- setdiff(out, names(data))
  if (length(miss) > 0) stop("columns not in data: ", paste(miss, collapse=", "), ".", call.=FALSE)
  if (single && length(out) > 1) stop(what, " must be a single column.", call.=FALSE)
  out
}
