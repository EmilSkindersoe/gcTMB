#' Explore the parameters of a fitted growth curve
#'
#' \code{viewfit} opens an app to change the parameters b1-b5 of a fitted model by hand and see what
#' the curve and its growth rate do. It is meant to judge whether an effect matters in practice, on top
#' of being significant: e.g. whether a clearly significant treatment effect on the asymmetry b5 changes
#' the curve by more than a fraction of a centimetre.
#'
#' Each parameter that the model uses has a slider and a choice of the values the model estimates for
#' it: one for each combination of the covariates of that parameter in \code{fform} (e.g.
#' "Treatment=NotIrrigated" for b5), with the random effects at zero (the population curves). Choosing
#' one sets the slider to its value; the slider then moves the parameter freely, also to values outside
#' those estimated. The list of the estimates folds away under the slider (it starts open for three
#' values or fewer), and the graphs and the table stay in view while the parameters are scrolled. The parameters are set independently, so the app can make curves that no row of
#' the data has, e.g. the asymptote b1 of one genotype with the timing b2 of another. Numeric covariates
#' of \code{fform} are at their 10\%, 50\% and 90\% quantiles. A parameter without covariates has its
#' single estimate, and a parameter fixed in the fit (e.g. the start of growth b4 = 0, or b5 = 1 for the
#' symmetric curve) is marked as fixed in the model; its slider still moves it, to show what freeing it
#' could change. The parameters are on their original scale, as \code{predict(type = "parameters")}
#' gives them; b1 is the maximum growth rate for a fit with \code{b1type = "rate"}.
#'
#' The curve and its growth rate are drawn over the range of x in the data, or \code{xgrid}, with the
#' data in grey. "Keep as comparison" keeps the current curve, drawn dashed, so that changing a single
#' parameter shows its effect on the curve and on its growth rate, and the table under the graphs gives
#' the two curves at a few times, with their difference. The growth rates are the derivatives of the
#' curve computed numerically, and the maximum growth rate and its time in the table are those on the
#' grid of x.
#'
#' @param fit A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param xgrid Numeric vector or NULL. The x values at which the curves are drawn; NULL (default) for
#'   200 values over the range of x in the data.
#' @return A shiny app object (print it, or run it with \code{shiny::runApp}), as \code{\link{viewcurves}}.
#'   It needs the package shiny.
#' @seealso \code{\link{viewcurves}} for the observed curves, \code{\link{plot.gcTMB}} for the fitted
#'   curves with their confidence bands, \code{\link{partest}} for tests of the effects.
#' @examples
#' \dontrun{
#' fit <- gcTMB(Height ~ DAS, fform = b1 + b5 ~ Treatment, data = FabaHeights25,
#'              start = c(b5 = 1), fix = c(b5 = FALSE))
#' viewfit(fit)
#' }
#' @export
viewfit <- function(fit, xgrid=NULL){
  if (!inherits(fit, "gcTMB")) stop("fit must be a fit of gcTMB().", call.=FALSE)
  if (!requireNamespace("shiny", quietly=TRUE)) stop("viewfit() needs the package shiny.", call.=FALSE)
  pars <- fitparchoices(fit)
  tvar <- all.vars(fit$formula[[3]])
  if (length(tvar) != 1) stop("the x of the model must be a single variable for viewfit().", call.=FALSE)
  mf <- model.frame(fit$formula, data=fit$data, na.action=na.omit)
  y <- model.response(mf)
  if (is.matrix(y)) y <- y[, 1]/rowSums(y)
  obs <- data.frame(x=fit$data[rownames(mf), tvar], y=as.vector(y))
  if (is.null(xgrid)) xgrid <- seq(min(obs$x), max(obs$x), length.out=200)
  if (!is.numeric(xgrid) || length(xgrid) < 2 || anyNA(xgrid)) stop("xgrid must be a numeric vector of at least two x values without missing values.", call.=FALSE)
  xgrid <- sort(unique(xgrid))
  yname <- deparse1(fit$formula[[2]])
  mod <- modelindex(fit$model)
  trunc <- isTRUE(fittrunc(fit))
  b1rate <- isTRUE(fitrate(fit))
  curve <- function(b) fitcurve(mod, xgrid, b, trunc, b1rate)
  # times of the table: five values over the grid
  ttab <- signif(stats::quantile(xgrid, c(0.1, 0.3, 0.5, 0.7, 0.9), names=FALSE), 3)

  parinput <- function(p){
    k <- p$k
    # the slider first, and the estimates of the model in a list that folds away (open when short), so
    # that the sliders of all the parameters stay close together
    shiny::wellPanel(style="padding:8px 12px; margin-bottom:8px;",
      shiny::tags$b(p$label),
      if (p$fixed) shiny::tags$div(style="color:#B05A00;", "fixed in the model at ", format(signif(p$values[1], 4))),
      if (length(p$values) <= 1 && !p$fixed) shiny::tags$div("no covariates: one estimate, ", format(signif(p$values[1], 4))),
      shiny::sliderInput(paste0("b", k), NULL, min=p$min, max=p$max, value=p$values[1], step=p$step, width="100%"),
      if (length(p$values) > 1)
        shiny::tags$details(open=if (length(p$values) <= 3) NA,
          shiny::tags$summary(style="cursor:pointer;", paste0("Estimates of the model (", length(p$values), ")")),
          shiny::radioButtons(paste0("choice", k), NULL,
                              choiceNames=paste0(p$names, " (", format(signif(p$values, 4)), ")"),
                              choiceValues=as.character(seq_along(p$values)), selected="1"))
    )
  }

  ui <- shiny::fluidPage(
    # the graphs and the table stay in view while the parameters are scrolled, and scroll on their own
    # if they are taller than the window
    shiny::tags$style(shiny::HTML(".viewfit-main{position:sticky; top:8px; max-height:calc(100vh - 16px); overflow-y:auto;} summary{display:list-item;}")),
    shiny::titlePanel(paste("Parameters of the fitted", fit$model, "curve")),
    shiny::sidebarLayout(
      shiny::sidebarPanel(width=4,
        shiny::actionButton("keep", "Keep as comparison"),
        shiny::actionButton("clear", "Clear comparison"),
        shiny::checkboxInput("data", "Show the data", TRUE),
        lapply(pars, parinput)
      ),
      shiny::mainPanel(width=8, class="viewfit-main",
        shiny::plotOutput("curves", height="330px"),
        shiny::plotOutput("rates", height="250px"),
        shiny::tableOutput("table")
      )
    )
  )

  server <- function(input, output, session){
    # a choice of an estimate sets the slider of its parameter
    lapply(pars, function(p){
      if (length(p$values) > 1){
        shiny::observeEvent(input[[paste0("choice", p$k)]], {
          i <- as.integer(input[[paste0("choice", p$k)]])
          shiny::updateSliderInput(session, paste0("b", p$k), value=p$values[i])
        }, ignoreInit=TRUE)
      }
    })
    # the parameters b1-b5 of the current curve (unused ones at their values in the fit)
    current <- shiny::reactive({
      b <- vapply(1:5, function(k){
        p <- pars[[paste0("b", k)]]
        if (is.null(p)) return(fitparvalue(fit, k))
        v <- input[[paste0("b", k)]]
        if (is.null(v)) p$values[1] else v
      }, numeric(1))
      b
    })
    comp <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$keep, comp(current()))
    shiny::observeEvent(input$clear, comp(NULL))
    curves <- shiny::reactive({
      cd <- data.frame(x=xgrid, y=curve(current()), which="Current")
      if (!is.null(comp())) cd <- rbind(cd, data.frame(x=xgrid, y=curve(comp()), which="Comparison"))
      cd$which <- factor(cd$which, levels=c("Current", "Comparison"))
      cd
    })
    output$curves <- shiny::renderPlot({
      cd <- curves()
      p <- ggplot2::ggplot(cd, ggplot2::aes(x=x, y=y))
      if (isTRUE(input$data)) p <- p + ggplot2::geom_point(data=obs, colour="grey60", alpha=pointalpha(nrow(obs)))
      p + ggplot2::geom_line(ggplot2::aes(linetype=which), colour=singlecolour(), linewidth=1.2) +
        ggplot2::scale_linetype_manual(values=c(Current="solid", Comparison="dashed"), drop=TRUE) +
        ggplot2::labs(x=tvar, y=yname, linetype=NULL, title="Curve") + theme_gcTMB()
    })
    output$rates <- shiny::renderPlot({
      cd <- curves()
      rd <- do.call(rbind, lapply(split(cd, cd$which, drop=TRUE), function(c) data.frame(x=c$x, y=numrate(c$x, c$y), which=c$which[1])))
      ggplot2::ggplot(rd, ggplot2::aes(x=x, y=y, linetype=which)) +
        ggplot2::geom_hline(yintercept=0, colour="grey70") +
        ggplot2::geom_line(colour=singlecolour(), linewidth=1.1) +
        ggplot2::scale_linetype_manual(values=c(Current="solid", Comparison="dashed"), drop=TRUE) +
        ggplot2::labs(x=tvar, y=paste(yname, "per", tvar), linetype=NULL, title="Growth rate") + theme_gcTMB()
    })
    output$table <- shiny::renderTable({
      cd <- curves()
      at <- function(c) stats::approx(c$x, c$y, xout=ttab, rule=2)$y
      cur <- cd[cd$which == "Current", ]
      tab <- data.frame(c(paste(tvar, "=", format(ttab)), "Maximum growth rate", paste("at", tvar)), check.names=FALSE)
      names(tab) <- " "
      summ <- function(c){
        r <- numrate(c$x, c$y)
        i <- which.max(r)
        c(at(c), r[i], c$x[i])
      }
      tab$Current <- summ(cur)
      if (!is.null(comp())){
        tab$Comparison <- summ(cd[cd$which == "Comparison", ])
        tab$Difference <- tab$Current - tab$Comparison
      }
      tab
    }, digits=3)
  }
  shiny::shinyApp(ui, server)
}

# the parameters of a fit for viewfit: for each parameter that the model uses, its values for the
# combinations of its covariates in fform (population curves, numeric covariates at their 10%, 50% and
# 90% quantiles), their labels, whether it is fixed in the fit, and the range and step of its slider. A
# list named b1-b5 (only the parameters used)
fitparchoices <- function(fit){
  mod <- modelindex(fit$model)
  used <- setdiff(1:5, unusedpars(mod, isTRUE(fittrunc(fit))))
  covs <- lapply(fit$fterms, function(ft) all.vars(ft$terms))
  num <- numericcovariates(fit$fterms)
  obs <- fit$data
  pd0 <- preddata(fit, fillcovariates(fit, data.frame(row.names=1)), random=FALSE)
  npi <- rep(1:5, vapply(pd0$Xs, ncol, numeric(1)))
  xr <- diff(range(obs[[all.vars(fit$formula[[3]])[1]]], na.rm=TRUE))
  out <- list()
  for (k in used){
    cv <- covs[[k]]
    # the combinations of the covariates of b_k in the data, numeric ones at their quantiles
    cat <- setdiff(cv, num)
    g <- if (length(cat) > 0){
      u <- unique(obs[, cat, drop=FALSE])
      u <- u[stats::complete.cases(u), , drop=FALSE]
      u[do.call(order, unname(as.list(u))), , drop=FALSE]
    } else data.frame(row.names=1)
    for (v in intersect(cv, num)){
      q <- data.frame(signif(unique(stats::quantile(obs[[v]], c(0.1, 0.5, 0.9), na.rm=TRUE, names=FALSE)), 3))
      names(q) <- v
      g <- merge(g, q)
    }
    # the other covariates of the model at any value: b_k depends only on its own
    nd <- fillcovariates(fit, g)
    vals <- fitparvalues(fit, nd, k)
    nms <- if (length(cv) > 0) do.call(paste, c(lapply(cv, function(v) paste(v, "=", as.character(g[[v]]), sep="")), sep=", ")) else "all"
    keep <- !duplicated(signif(vals, 10)) | length(cv) > 0
    vals <- vals[keep]
    nms <- nms[keep]
    fixed <- length(npi) == length(fit$fix) && all(fit$fix[npi == k])
    lo <- min(vals)
    hi <- max(vals)
    # the slider spans the estimates and as much again on each side; a parameter at 0 (e.g. the start
    # of growth b4) a quarter of the range of x for the times b2 and b4, 1 otherwise
    span <- max(hi - lo, 0.5*max(abs(c(lo, hi))))
    if (span < 1e-8) span <- if (k %in% c(2, 4) && !(fit$model %in% c("chapmanrichards", "korf", "preecebaines", "linear"))) xr/4 else 1
    lo <- lo - span
    hi <- hi + span
    lnk <- fit$link[[k]]
    # the bounds of the links: positive for log, above 1 for logm1, in (0, 1) for logit
    if (lnk %in% "log") lo <- max(lo, min(vals)/10)
    if (lnk %in% "logm1") lo <- max(lo, 1 + (min(vals) - 1)/10)
    if (lnk %in% "logit"){
      lo <- max(lo, min(vals)/10)
      hi <- min(hi, 1 - (1 - max(vals))/10)
    }
    step <- signif((hi - lo)/500, 2)
    out[[paste0("b", k)]] <- list(k=k, label=parlabel(fit, k), values=vals, names=nms, fixed=fixed,
                                  min=signif(lo, 4), max=signif(hi, 4), step=step)
  }
  out
}

# newdata g with the covariates of the fixed effects that are not in it at their first value in the data
# (they do not enter the parameter asked for), and the time
fillcovariates <- function(fit, g){
  if (nrow(g) == 0) g <- data.frame(row.names=1)
  allcv <- unique(unlist(lapply(fit$fterms, function(ft) all.vars(ft$terms))))
  for (v in c(setdiff(allcv, names(g)), setdiff(all.vars(fit$formula[[3]]), names(g)))){
    x <- fit$data[[v]]
    g[[v]] <- if (is.factor(x)) factor(levels(droplevels(x))[1], levels=levels(x)) else x[!is.na(x)][1]
  }
  g
}

# parameter k (1-5) of the population curves in the rows of nd, on its original scale
fitparvalues <- function(fit, nd, k){
  pd <- preddata(fit, nd, random=FALSE)
  b <- linkpars(pd$lnk, pd$eta)
  as.vector(b[, k])
}

# parameter k of the fit for one row of the data (for the parameters the model does not use)
fitparvalue <- function(fit, k) fitparvalues(fit, fillcovariates(fit, data.frame(row.names=1)), k)

# the curve of model mod at the x values x with the parameters b (b1-b5, original scale)
fitcurve <- function(mod, x, b, trunc, b1rate){
  as.vector(gcmeanR(mod, x, b[1], b[2], b[3], b[4], b[5], trunc=trunc, b1rate=b1rate))
}

# the derivative of y in x by differences (central inside, one-sided at the ends)
numrate <- function(x, y){
  n <- length(x)
  if (n < 2) return(rep(NA_real_, n))
  c((y[2] - y[1])/(x[2] - x[1]), if (n > 2) (y[3:n] - y[1:(n - 2)])/(x[3:n] - x[1:(n - 2)]), (y[n] - y[n - 1])/(x[n] - x[n - 1]))
}

# the meaning of parameter k of a fit, for the labels of viewfit
parlabel <- function(fit, k){
  m <- fit$model
  lab <- if (m %in% c("chapmanrichards", "korf"))
    c("b1: asymptote (above b4)", if (m == "korf") "b2: coefficient" else "b2: rate", "b3: shape", "b4: intercept (breast height)", "b5")[k]
  else if (m == "preecebaines") c("b1", "b2", "b3: height", "b4: rate", "b5")[k]
  else if (m == "linear") c("b1: slope", "b2: intercept", "b3", "b4", "b5")[k]
  else c(if (isTRUE(fitrate(fit))) "b1: maximum growth rate" else "b1: asymptote", "b2: time of the maximum growth",
         "b3: scale", "b4: start of growth", "b5: asymmetry")[k]
  lab
}
