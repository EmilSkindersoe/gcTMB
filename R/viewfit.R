#' Explore the parameters of a fitted growth curve
#'
#' \code{viewfit} opens an app to change the parameters b1-b5 of a fitted model by hand and see what
#' the curve and its growth rate do. It is meant to judge whether an effect matters in practice, on top
#' of being significant: e.g. whether a clearly significant treatment effect on the asymmetry b5 changes
#' the curve by more than a fraction of a centimetre.
#'
#' Each parameter that the model uses has a slider, a box to type a value, a button that sets it to
#' the intercept of the model (the reference levels of its covariates, or its value fixed in the fit),
#' and the list of the values the model estimates for it: one for each combination of the covariates of
#' that parameter in \code{fform} (e.g. "Treatment=NotIrrigated" for b5), with the random effects at
#' zero (the population curves). Choosing one sets the parameter to its value; the slider and the box
#' then move the parameter freely, also to values outside those estimated (a typed value outside the
#' slider widens it). The estimate the parameter is on (within half a step of the slider) is ticked in
#' the list, and none when it is on none. The lists are open and can be folded away, and the graphs and
#' the table stay in view while the parameters are scrolled. The parameters are set independently, so
#' the app can make curves that no row of the data has, e.g. the asymptote b1 of one genotype with the
#' timing b2 of another. Numeric covariates of \code{fform} are at their 10\%, 50\% and 90\% quantiles.
#' A parameter without covariates has its single estimate, and a parameter fixed in the fit (e.g. the
#' start of growth b4 = 0, or b5 = 1 for the symmetric curve) is marked as fixed in the model; its
#' slider still moves it, to show what freeing it could change. The parameters are on their original
#' scale, as \code{predict(type = "parameters")} gives them; b1 is the maximum growth rate for a fit
#' with \code{b1type = "rate"}.
#'
#' The sliders of the sigmoid curves span the asymptote b1 from 1 (from 0 for responses up to 2), the
#' timing b2 from 0 to the last x of the data, the scale b3 from half to twice its estimates rounded
#' down and up to whole numbers, and the asymmetry b5 from near 0 to three times its estimates; the
#' other parameters span their estimates and as much again on each side. The steps are 1, 2 or 5 times
#' a power of 10, about a 500th of the range.
#'
#' The curve (in blue) and its growth rate (in red, as in \code{\link{viewcurves}}) are drawn over the
#' range of x in the data, or \code{xgrid}, with the data in grey. "Fix the y-axis of the growth rate"
#' keeps the axis of the growth rate at its range when ticked, so that changes of the rate are seen
#' against a fixed scale. "Keep as comparison" keeps the current curve, drawn dashed, so that changing a
#' single parameter shows its effect on the curve and on its growth rate, and the table under the graphs
#' gives the two curves at a few times, with their difference. The growth rates are the derivatives of
#' the curve computed numerically, and the maximum growth rate and its time in the table are those on
#' the grid of x.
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
    # the slider with a box for a number beside it, a button back to the intercept of the model, and
    # the estimates of the model in a list that can be folded away
    shiny::wellPanel(style="padding:8px 12px; margin-bottom:8px;",
      shiny::div(style="display:flex; align-items:center; gap:6px;",
        shiny::tags$b(style="flex:1;", p$label),
        shiny::div(class="viewfit-num", shiny::numericInput(paste0("n", k), NULL, value=signif(p$start, 6), step=p$step, width="110px")),
        shiny::actionButton(paste0("reset", k), "Reset", class="btn-xs",
                            title=paste(if (p$fixed) "The value fixed in the model:" else "The intercept of the model:", format(signif(p$intercept, 4))))),
      if (p$fixed) shiny::tags$div(style="color:#B05A00;", "fixed in the model at ", format(signif(p$values[1], 4))),
      if (length(p$values) <= 1 && !p$fixed) shiny::tags$div("no covariates: one estimate, ", format(signif(p$values[1], 4))),
      shiny::sliderInput(paste0("b", k), NULL, min=p$min, max=p$max, value=p$start, step=p$step, width="100%"),
      if (length(p$values) > 1)
        shiny::tags$details(open=NA,
          shiny::tags$summary(style="cursor:pointer;", paste0("Estimates of the model (", length(p$values), ")")),
          shiny::radioButtons(paste0("choice", k), NULL,
                              choiceNames=paste0(p$names, " (", format(signif(p$values, 4)), ")"),
                              choiceValues=as.character(seq_along(p$values)), selected="1"))
    )
  }

  ratecol <- unname(gcTMBpalette(2)[2])
  ui <- shiny::fluidPage(
    # the graphs and the table stay in view while the parameters are scrolled, and scroll on their own
    # if they are taller than the window
    shiny::tags$style(shiny::HTML(".viewfit-main{position:sticky; top:8px; max-height:calc(100vh - 16px); overflow-y:auto;} summary{display:list-item;} .viewfit-num .form-group{margin-bottom:0;}")),
    shiny::titlePanel(paste("Parameters of the fitted", fit$model, "curve")),
    shiny::sidebarLayout(
      shiny::sidebarPanel(width=4,
        shiny::actionButton("keep", "Keep as comparison"),
        shiny::actionButton("clear", "Clear comparison"),
        shiny::checkboxInput("data", "Show the data", TRUE),
        shiny::checkboxInput("fixrate", "Fix the y-axis of the growth rate", FALSE),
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
    # the value of each parameter, exactly: the slider shows it rounded to its step and the box to six
    # digits, and the estimate it is on is ticked in the list
    vals <- do.call(shiny::reactiveValues, lapply(pars, `[[`, "start"))
    setpar <- function(p, v, from){
      k <- p$k
      id <- paste0("b", k)
      vals[[id]] <- v
      if (from != "slider"){
        sv <- shiny::isolate(input[[id]])
        rng <- c(p$min, p$max)
        # a number outside the range of the slider widens it
        if (v < rng[1] || v > rng[2]) shiny::updateSliderInput(session, id, min=min(rng[1], v), max=max(rng[2], v), value=v)
        else if (is.null(sv) || abs(sv - v) > p$step/2) shiny::updateSliderInput(session, id, value=v)
      }
      if (from != "number") shiny::updateNumericInput(session, paste0("n", k), value=signif(v, 6))
      if (length(p$values) > 1){
        # the estimate within half a step of the value, if any
        i <- which(abs(p$values - v) <= p$step/2)
        shiny::updateRadioButtons(session, paste0("choice", k), selected=if (length(i) > 0) as.character(i[1]) else character(0))
      }
    }
    lapply(pars, function(p){
      k <- p$k
      id <- paste0("b", k)
      # an estimate chosen in the list
      if (length(p$values) > 1){
        shiny::observeEvent(input[[paste0("choice", k)]], {
          v <- p$values[as.integer(input[[paste0("choice", k)]])]
          if (!isTRUE(all.equal(v, shiny::isolate(vals[[id]])))) setpar(p, v, "choice")
        }, ignoreInit=TRUE)
      }
      # the slider: a move of at least half a step (not the echo of a value set elsewhere)
      shiny::observeEvent(input[[id]], {
        v <- input[[id]]
        if (abs(v - shiny::isolate(vals[[id]])) > p$step/2) setpar(p, v, "slider")
      }, ignoreInit=TRUE)
      # a number typed in the box
      shiny::observeEvent(input[[paste0("n", k)]], {
        v <- input[[paste0("n", k)]]
        if (is.numeric(v) && length(v) == 1 && is.finite(v) && abs(v - shiny::isolate(vals[[id]])) > 1e-9*max(1, abs(v))) setpar(p, v, "number")
      }, ignoreInit=TRUE)
      shiny::observeEvent(input[[paste0("reset", k)]], setpar(p, p$intercept, "reset"), ignoreInit=TRUE)
    })
    # the parameters b1-b5 of the current curve (unused ones at their values in the fit)
    current <- shiny::reactive({
      vapply(1:5, function(k){
        p <- pars[[paste0("b", k)]]
        if (is.null(p)) fitparvalue(fit, k) else vals[[paste0("b", k)]]
      }, numeric(1))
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
    rates <- shiny::reactive({
      cd <- curves()
      do.call(rbind, lapply(split(cd, cd$which, drop=TRUE), function(c) data.frame(x=c$x, y=numrate(c$x, c$y), which=c$which[1])))
    })
    # the y-axis of the growth rate, fixed at its range when the box is ticked
    ratelim <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$fixrate, {
      ratelim(if (isTRUE(input$fixrate)) range(c(0, shiny::isolate(rates())$y), na.rm=TRUE))
    }, ignoreInit=TRUE)
    output$curves <- shiny::renderPlot({
      cd <- curves()
      p <- ggplot2::ggplot(cd, ggplot2::aes(x=x, y=y))
      if (isTRUE(input$data)) p <- p + ggplot2::geom_point(data=obs, colour="grey60", alpha=pointalpha(nrow(obs)))
      p + ggplot2::geom_line(ggplot2::aes(linetype=which), colour=singlecolour(), linewidth=1.2) +
        ggplot2::scale_linetype_manual(values=c(Current="solid", Comparison="dashed"), drop=TRUE) +
        ggplot2::labs(x=tvar, y=yname, linetype=NULL, title="Curve") + theme_gcTMB()
    })
    output$rates <- shiny::renderPlot({
      g <- ggplot2::ggplot(rates(), ggplot2::aes(x=x, y=y, linetype=which)) +
        ggplot2::geom_hline(yintercept=0, colour="grey70") +
        ggplot2::geom_line(colour=ratecol, linewidth=1.1) +
        ggplot2::scale_linetype_manual(values=c(Current="solid", Comparison="dashed"), drop=TRUE) +
        ggplot2::labs(x=tvar, y=paste(yname, "per", tvar), linetype=NULL, title="Growth rate") + theme_gcTMB()
      if (!is.null(ratelim())) g <- g + ggplot2::coord_cartesian(ylim=ratelim())
      g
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
  xobs <- obs[[all.vars(fit$formula[[3]])[1]]]
  xr <- diff(range(xobs, na.rm=TRUE))
  xmax <- max(xobs, na.rm=TRUE)
  yobs <- model.response(model.frame(fit$formula, data=obs, na.action=na.omit))
  if (is.matrix(yobs)) yobs <- yobs[, 1]/rowSums(yobs)
  sigmoid <- !(fit$model %in% c("chapmanrichards", "korf", "preecebaines", "linear"))
  b1rate <- isTRUE(fitrate(fit))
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
    if (span < 1e-8) span <- if (k %in% c(2, 4) && sigmoid) xr/4 else 1
    lo <- lo - span
    hi <- hi + span
    # the ranges of the sigmoid curves: the asymptote from 1 (from 0 for responses up to 2, e.g.
    # proportions), the timing over the x of the data, the scale from half to twice its estimates
    # (rounded down and up to whole numbers) and the asymmetry from near 0 to three times its estimates
    if (sigmoid){
      if (k == 1 && !b1rate) lo <- if (max(abs(yobs), na.rm=TRUE) > 2) 1 else 0
      if (k == 2){
        lo <- 0
        hi <- max(xmax, max(vals))
      }
      if (k == 3){
        lo <- floor(0.5*min(vals))
        if (lo <= 0) lo <- signif(0.5*min(vals), 1)
        hi <- ceiling(2*max(vals))
      }
      if (k == 5){
        hi <- 3*max(vals)
        lo <- signif(hi/300, 1)
      }
    }
    lnk <- fit$link[[k]]
    # the bounds of the links: positive for log, above 1 for logm1, in (0, 1) for logit
    if (lnk %in% "log") lo <- max(lo, min(vals)/10)
    if (lnk %in% "logm1") lo <- max(lo, 1 + (min(vals) - 1)/10)
    if (lnk %in% "logit"){
      lo <- max(lo, min(vals)/10)
      hi <- min(hi, 1 - (1 - max(vals))/10)
    }
    # a step of 1, 2 or 5 times a power of 10, about 1/500 of the range, and the ends on whole steps
    st <- nicestep((hi - lo)/500)
    lo2 <- floor(lo/st)*st
    if (lo2 < lo && (lnk %in% c("log", "logm1", "logit") || (k == 5 && sigmoid))) lo2 <- lo2 + st
    hi2 <- ceiling(hi/st)*st
    if (hi2 > hi && lnk %in% "logit") hi2 <- hi2 - st
    out[[paste0("b", k)]] <- list(k=k, label=parlabel(fit, k), values=vals, names=nms, fixed=fixed,
                                  start=vals[1], intercept=fitparintercept(fit, k),
                                  min=signif(lo2, 10), max=signif(hi2, 10), step=st)
  }
  out
}

# a step of 1, 2 or 5 times a power of 10, at least raw
nicestep <- function(raw){
  if (!is.finite(raw) || raw <= 0) return(0.01)
  e <- 10^floor(log10(raw))
  m <- c(1, 2, 5, 10)
  signif(e*m[which(e*m >= raw*(1 - 1e-12))[1]], 1)
}

# parameter k at the intercept of its linear predictor: the reference levels of its categorical
# covariates and 0 for its numeric ones, on the original scale
fitparintercept <- function(fit, k){
  ft <- fit$fterms[[k]]
  num <- numericcovariates(fit$fterms)
  g <- data.frame(row.names=1)
  for (v in all.vars(ft$terms)){
    g[[v]] <- if (v %in% num) 0 else if (!is.null(ft$xlev[[v]])) ft$xlev[[v]][1] else fit$data[[v]][!is.na(fit$data[[v]])][1]
  }
  fitparvalues(fit, fillcovariates(fit, g), k)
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
