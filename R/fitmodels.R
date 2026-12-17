#' Fit and compare several growth models
#'
#' Fits the same data with several growth models, one call of \code{\link{gcTMB}} each, and compares
#' them by information criteria and goodness of fit (see \code{\link{criteria}}). The fits are kept,
#' so that each can be used as any other, e.g. \code{fits[["gompertz"]]}.
#'
#' The arguments \code{fform}, \code{fix}, \code{link} and \code{start} are either the same for all
#' the models, as in \code{\link{gcTMB}}, or given for each model: a list with one entry for each
#' model, of the same length as \code{models}, or named by the labels of the models (models left out
#' get the default, NULL). An entry is what \code{gcTMB} takes, NULL included. Since a list of
#' formulas is also the form of \code{fform} in \code{gcTMB}, a list of formulas of the same length as
#' \code{models} is read as one entry for each model; to give the same list of formulas to all the
#' models, repeat it for each. The printed comparison lists how each model was fitted, so that this can
#' be checked. The other arguments of \code{gcTMB} in \code{...}, e.g. \code{rform}, \code{family},
#' \code{correlation} or \code{control}, are the same for all the models, except \code{correlation}
#' given as a list with a structure for each model (NULL for none), of the same length as \code{models}
#' or named by their labels: e.g. the same growth model with several correlation structures, as
#' \code{\link{gcTMB}} does for \code{corARMA} with several orders. Such a fit of ARMA(p, q), p and q
#' positive, whose autoregressive and moving average roots nearly cancel is marked redundant and not
#' ranked (see \code{\link{corStruct}}).
#'
#' The same model can be fitted several times with other arguments, under other labels: e.g. the
#' logistic curve with and without an estimated asymmetry b5, the Richards curve, with
#' \code{models=c(logistic="logistic", richards="logistic")} and \code{fix=list(richards=c(b5=FALSE))},
#' \code{link=list(richards=c(b5="log"))}. Any model can estimate its asymmetry in the same way, and
#' the threshold b4 (fixed at 0 by default) with \code{fix=c(b4=FALSE)}, e.g. to compare the sigmoid
#' curves with \code{"beta_capped"}, which estimates the start of growth b4.
#'
#' The fits run in parallel (\code{parallel=TRUE}, the default, with the package future):
#' with the plan of future set by the user (see \link{gcTMB_parallel}), or otherwise
#' in background R sessions that fitmodels starts and closes itself, one for each model up to the
#' number of cores less one (\code{parallelly::availableCores()}). Starting them takes a few seconds.
#' The workers use the installed version of gcTMB. With \code{parallel=FALSE}, or without this
#' package, the fits run one after another, without the offer to run them in parallel that
#' \link{gcTMB_parallel} describes. A fit that fails is kept as its error,
#' and a fit that did not converge (see \code{\link{converged}}) is kept, but not ranked. Since the
#' models are not nested, they are compared by the criteria, not by likelihood ratio tests.
#'
#' @param form Formula. The response and the time, as in \code{\link{gcTMB}}.
#' @param data Data frame.
#' @param models Character vector. The growth models (see \code{model} of \code{\link{gcTMB}}). The
#'   names of the vector, if given, are the labels of the fits, otherwise the models (made unique). By
#'   default the sigmoid curves: logistic, gompertz, hill, weibull, normal and gamma.
#' @param fform,fix,link,start The arguments of \code{\link{gcTMB}}: the same for all models, or a
#'   list with an entry for each model, see Details.
#' @param ... Further arguments of \code{\link{gcTMB}}, the same for all models. The fits do not show
#'   the progress messages of \code{verbose}, which would flood the console; the calls of the fits
#'   keep it, so that \code{\link{refit}} of one of them shows them.
#' @param rank Character string. The criterion the models are ranked by, a column of
#'   \code{\link{criteria}}, e.g. "AIC" (default), "BIC" or "CCC.m"; criteria where larger is better
#'   (R2, CCC) rank decreasing.
#' @param parallel Logical. If TRUE (default), fit the models in parallel, see Details; FALSE for one
#'   after another, also with a parallel plan set.
#' @param progress Logical. Show a progress bar over the fits.
#'
#' @return A gcTMBmodels object: a named list of the fits (gcTMB objects, or the error message of a fit
#'   that failed), with the attributes \code{criteria} (the data frame of \code{\link{criteria}} of all
#'   the fits, with the column \code{converged}), \code{rank} and \code{specs} (how each model was
#'   fitted) and \code{seconds} (the time of each fit). \code{criteria(x)} gives the criteria of the
#'   fits again.
#' @seealso \code{\link{criteria}}, \code{\link{plot.gcTMBmodels}}
#' @examples
#' fits <- fitmodels(Height ~ DAS, data=FabaHeights25, models=c("logistic", "gompertz", "weibull"))
#' fits
#'
#' # the logistic curve with and without an estimated asymmetry b5 (the Richards curve)
#' fitr <- fitmodels(Height ~ DAS, data=FabaHeights25,
#'                   models=c(logistic="logistic", richards="logistic"),
#'                   fix=list(richards=c(b5=FALSE)), link=list(richards=c(b5="log")))
#' plot(fits)
#'
#' # the sigmoid curves with an estimated start of growth b4, beside beta_capped
#' fits4 <- fitmodels(Height ~ DAS, data=FabaHeights25,
#'                    models=c("logistic", "gompertz", "beta_capped"),
#'                    fix=list(c(b4=FALSE), c(b4=FALSE), NULL))
#' fits4
#' @export
fitmodels <- function(form, data, models=c("logistic", "gompertz", "hill", "weibull", "normal", "gamma"),
                      fform=NULL, fix=NULL, link=NULL, start=NULL, ..., rank="AIC", parallel=TRUE, progress=TRUE){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "fitmodels", extra=names(formals(gcTMB))))) return(eval.parent(cl))
  if (!is.character(models) || length(models) == 0) stop("models must be a character vector of growth models.")
  labels <- if (is.null(names(models))) models else ifelse(names(models) == "", models, names(models))
  labels <- make.unique(labels)
  n <- length(models)
  dots <- list(...)
  if ("model" %in% names(dots)) stop("give the growth models in models, not model.")
  fforms <- permodel(fform, labels, "fform", formulas=TRUE)
  fixes <- permodel(fix, labels, "fix")
  links <- permodel(link, labels, "link")
  starts <- permodel(start, labels, "start", formulas=FALSE, startlist=TRUE)
  # correlation: a structure for all models, or a list with one for each (NULL for none)
  cors <- if (is.list(dots$correlation) && !inherits(dots$correlation, "corStruct")) permodel(dots$correlation, labels, "correlation") else
    setNames(rep(list(dots$correlation), n), labels)
  dots$correlation <- NULL
  specs <- vector("list", n)
  names(specs) <- labels
  for (i in seq_len(n)) specs[[i]] <- list(model=models[[i]], fform=fforms[[i]], fix=fixes[[i]], link=links[[i]], start=starts[[i]],
                                           correlation=cors[[i]])
  # the data as named in the call of fitmodels, for the calls of the fits
  dname <- substitute(data)
  args <- lapply(specs, function(sp) c(list(form=form, model=sp$model), Filter(Negate(is.null), sp[c("fform", "fix", "link", "start", "correlation")]), dots))
  # in parallel: a plan of the user, or background R sessions of its own when none is set
  if (isTRUE(parallel) && n > 1 && !parallelplan() && requireNamespace("future", quietly=TRUE)){
    nw <- min(n, parallelly::availableCores() - 1L)
    if (nw > 1){
      oplan <- future::plan(future::multisession, workers=nw)
      on.exit(future::plan(oplan), add=TRUE)
    }
  }
  # parallel=FALSE: one after another, also with a plan of the user
  if (!isTRUE(parallel) && parallelplan()){
    oplan <- future::plan(future::sequential)
    on.exit(future::plan(oplan), add=TRUE)
  }
  res <- gcapply(args, fitmodeljob, data=data, strip=parallelplan(), progress=progress, what="model fits", offer=FALSE,
                 failed=function(r) !is.null(r$error))
  fits <- lapply(seq_len(n), function(i){
    r <- res[[i]]
    if (!is.null(r$error)) return(r$error)
    fit <- rebuildfit(r)
    # the call names the data as the call of fitmodels does, so that the fit prints, refits and updates
    # as a fit of gcTMB
    fit$call <- as.call(c(list(quote(gcTMB)), c(args[[i]][1], list(data=dname), args[[i]][-1])))
    attr(fit, "fitwarnings") <- r$warn
    fit
  })
  names(fits) <- labels
  ok <- vapply(fits, inherits, logical(1), what="gcTMB")
  if (!any(ok)) stop("all the fits failed: ", paste(labels, unlist(fits), sep=": ", collapse="; "))
  crit <- criteria(fits[ok])
  if (!rank %in% names(crit)) stop("rank must be a column of criteria(): one of ", paste(names(crit), collapse=", "), ".")
  tab <- as.data.frame(matrix(NA_real_, n, ncol(crit), dimnames=list(labels, names(crit))))
  tab[ok, ] <- crit
  tab$converged <- vapply(seq_len(n), function(i){
    if (!ok[i]) return(fits[[i]])
    cv <- converged(fits[[i]])
    if (isTRUE(cv)) return("yes")
    # the reasons in short: the message of the optimiser without its explanation (in summary)
    rs <- attr(cv, "reasons")
    rs[grepl("^the optimiser did not converge", rs)] <- paste("the optimiser did not converge:", fits[[i]]$opt$message)
    paste(rs, collapse="; ")
  }, character(1))
  # ARMA(p, q) whose autoregressive and moving average roots nearly cancel: redundant, not ranked
  for (i in which(ok & tab$converged == "yes")){
    rd <- armaredundant(fits[[i]])
    if (!is.null(rd)) tab$converged[i] <- rd
  }
  # how each model was fitted: what differs from the defaults of gcTMB
  attr(fits, "specs") <- vapply(specs, specline, character(1))
  attr(fits, "seconds") <- setNames(vapply(res, function(r) r$secs, numeric(1)), labels)
  attr(fits, "criteria") <- tab
  attr(fits, "rank") <- rank
  attr(fits, "form") <- form
  attr(fits, "hasre") <- "rform" %in% names(dots) && !is.null(dots$rform)
  class(fits) <- "gcTMBmodels"
  fits
}

# the fit of one model of fitmodels, on a worker of a parallel plan or in the session: gcTMB with the
# arguments args and the data, with its warnings kept. The TMB object holds external pointers that do
# not survive the way back from a worker, so it is left out, with the plain data to build it again
# (refitspec; see rebuildfit). A fit that fails gives its error. The fits are quiet whatever verbose:
# its progress messages, from fit after fit or from the workers of a plan, would flood the console
# (the calls of the fits, set by fitmodels and drop1, keep verbose, for a refit() of one of them)
fitmodeljob <- function(args, data, strip=TRUE){
  args$verbose <- NULL
  warn <- character()
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(withCallingHandlers(do.call(gcTMB, c(args[1], list(data=data), args[-1])),
    warning=function(w){
      warn <<- c(warn, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error=function(e) e)
  secs <- proc.time()[["elapsed"]] - t0
  if (inherits(fit, "error")) return(list(error=paste("the fit failed:", conditionMessage(fit)), warn=warn, secs=secs))
  # in the session itself (no workers), the fit is kept as it is
  if (!strip) return(list(fit=fit, warn=warn, secs=secs))
  spec <- refitspec(fit)
  fit$obj <- NULL
  # the call holds the data itself; fitmodels gives the fit its call
  fit$call <- NULL
  if (!is.null(fit$sdrl)) fit$sdrl$env <- NULL
  list(fit=fit, spec=spec, warn=warn, secs=secs)
}

# a fit of fitmodelsjob with its TMB object built again, at the estimates
rebuildfit <- function(r){
  fit <- r$fit
  if (is.null(r$spec)) return(fit)
  sp <- r$spec
  obj <- TMB::MakeADFun(sp$data, sp$pars, map=sp$map, random=if (sp$random) "u", DLL=sp$DLL, silent=TRUE)
  obj$fn(fit$opt$par)
  fit$obj <- obj
  if (!is.null(fit$sdrl)) fit$sdrl$env <- obj$env
  fit
}

# an argument of fitmodels for each model: a list of the same length as the models, or named by their
# labels, gives an entry for each; anything else is the same for all. With formulas, a single formula
# is the same for all; with startlist, a list with the components of a start list of gcTMB is the same
# for all
permodel <- function(arg, labels, what, formulas=FALSE, startlist=FALSE){
  n <- length(labels)
  same <- rep(list(arg), n)
  names(same) <- labels
  if (is.null(arg) || !is.list(arg) || inherits(arg, "formula")) return(same)
  if (startlist && any(names(arg) %in% c("fixef", "VarCorr", "sigma"))) return(same)
  nm <- names(arg)
  if (!is.null(nm) && all(nm %in% labels)){
    out <- rep(list(NULL), n)
    names(out) <- labels
    for (k in nm) if (!is.null(arg[[k]])) out[[k]] <- arg[[k]]
    return(out)
  }
  if (length(arg) == n){
    names(arg) <- labels
    return(arg)
  }
  if (formulas && all(vapply(arg, inherits, logical(1), what="formula"))) return(same)
  stop(what, " must be the same for all models, or a list with an entry for each of the ", n, " models (or named by their labels: ",
       paste(labels, collapse=", "), ").")
}

# one line on how a model of fitmodels was fitted: the model and the arguments that are not the defaults
specline <- function(sp){
  dep <- function(x) paste(deparse(x, width.cutoff=500L), collapse=" ")
  parts <- c(sp$model,
             if (!is.null(sp$fform)) paste("fform", if (is.list(sp$fform)) paste(vapply(sp$fform, dep, character(1)), collapse=", ") else dep(sp$fform)),
             if (!is.null(sp$fix)) paste("fix", dep(sp$fix)),
             if (!is.null(sp$link)) paste("link", dep(sp$link)),
             if (!is.null(sp$start)) paste("start", dep(sp$start)),
             if (!is.null(sp$correlation) && (is.call(sp$correlation) || is.name(sp$correlation))) paste("correlation", dep(sp$correlation)))
  paste(parts, collapse="; ")
}

#' @rdname fitmodels
#' @param x A gcTMBmodels object, the result of \code{fitmodels}.
#' @param digits Integer. Number of significant digits
#' @export
print.gcTMBmodels <- function(x, digits=4, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "print", unused=TRUE))) return(eval.parent(cl))
  tab <- attr(x, "criteria")
  rk <- attr(x, "rank")
  catwrap("Comparison of ", length(x), " models (", paste(deparse(attr(x, "form")), collapse=" "), "), ranked by ", rk, ":\n\n")
  out <- modelstable(x)
  print(out, row.names=FALSE, right=TRUE)
  cat("\nModels:\n")
  sp <- attr(x, "specs")
  for (i in seq_along(sp)) catprefixed(paste0("  ", format(names(sp))[i], "  "), sp[i])
  sel <- selectedmodels(x)
  if (length(sel) > 0) catwrap("\nSelected by each criterion (converged fits): ", paste(names(sel), sel, sep=" ", collapse="; "), ".\n", exdent=2)
  bad <- tab$converged != "yes"
  if (any(bad)){
    catwrap("\nNot converged or failed, not ranked (summary() of a fit explains its warnings, with a fix):\n")
    for (i in which(bad)) catprefixed(paste0("  ", rownames(tab)[i], ": "), tab$converged[i])
  }
  catwrap("delta", rk, ": the difference to the best model. CCC: concordance correlation, RMSE: root mean squared error, ME: mean error;",
      " .m marginal (the mean observation of each time against the population curves), .c conditional (the observations against",
      " the fitted curves, with the random effects), see ?criteria.\n")
  invisible(x)
}

# the printed table of a gcTMBmodels object: the fits ranked by the criterion of rank (the fits that
# did not converge last), with df, logLik, AIC and its difference to the best, BIC, and the
# concordance correlations, RMSE and mean errors, marginal and conditional (one of each without random
# effects, where they are the same)
modelstable <- function(x, digits=4){
  tab <- attr(x, "criteria")
  rk <- attr(x, "rank")
  ok <- tab$converged == "yes"
  larger <- grepl("^(R2|CCC)", rk)
  o <- order(!ok, if (larger) -tab[[rk]] else tab[[rk]], na.last=TRUE)
  tab <- tab[o, , drop=FALSE]
  ok <- ok[o]
  best <- if (any(ok)) (if (larger) max else min)(tab[[rk]][ok], na.rm=TRUE) else NA
  cols <- unique(c("df", "logLik", "AIC", "BIC", rk))
  gof <- c("CCC.m", "CCC.c", "RMSE.m", "RMSE.c", "ME.m", "ME.c")
  # the log-likelihood and the information criteria with one decimal, the goodness of fit with digits
  # significant digits (e notation for very small values, e.g. mean errors close to zero)
  fmt <- function(v) vapply(v, function(z) if (is.na(z)) "" else format(signif(z, digits), digits=digits), character(1))
  fmtic <- function(v) ifelse(is.na(v), "", formatC(v, format="f", digits=1))
  w <- max(5, nchar(rownames(tab)))
  out <- data.frame(model=formatC(rownames(tab), width=-w), stringsAsFactors=FALSE, check.names=FALSE)
  for (cn in cols){
    out[[cn]] <- if (cn == "df") ifelse(is.na(tab$df), "", as.character(tab$df)) else if (grepl("^(R2|CCC)", cn)) fmt(tab[[cn]]) else fmtic(tab[[cn]])
    if (cn == rk) out[[paste("delta", rk, sep="")]] <- ifelse(ok, formatC(abs(tab[[rk]] - best), digits=2, format="f"), "")
  }
  for (cn in gof) out[[cn]] <- fmt(tab[[cn]])
  out$converged <- ifelse(ok, "yes", "no")
  names(out)[1] <- formatC("model", width=-w)
  out
}

# the model each criterion selects among the converged fits: the information criteria (smallest), and
# R2 and CCC (largest), marginal and conditional; RMSE (smallest). NULL without converged fits
selectedmodels <- function(x){
  tab <- attr(x, "criteria")
  ok <- tab$converged == "yes"
  if (!any(ok)) return(NULL)
  t <- tab[ok, , drop=FALSE]
  crit <- c("AIC", "AICsc", "BIC", "BICsc", "BICc", "CCC.m", "CCC.c", "RMSE.m", "RMSE.c")
  crit <- intersect(crit, names(t))
  sel <- vapply(crit, function(cn){
    v <- t[[cn]]
    if (all(is.na(v))) return(NA_character_)
    rownames(t)[if (grepl("^(R2|CCC)", cn)) which.max(v) else which.min(v)]
  }, character(1))
  names(sel) <- crit
  sel[!is.na(sel)]
}

#' Plot of the curves of several growth models
#'
#' The population curves (random effects at zero) of the fits of \code{\link{fitmodels}} over the
#' data, one colour for each model. With categorical covariates in fform, a panel for each combination
#' of their levels; numeric covariates at their medians.
#'
#' @param x A gcTMBmodels object, the result of \code{\link{fitmodels}}.
#' @param models Character vector or NULL. The labels of the models to plot; NULL (default) for all
#'   the fits that did not fail.
#' @param npoints Integer. Number of time points of the curves.
#' @param ... Not used.
#' @return A ggplot object.
#' @examples
#' fits <- fitmodels(Height ~ DAS, data=FabaHeights25, models=c("logistic", "gompertz", "hill"))
#' plot(fits)
#' @export
plot.gcTMBmodels <- function(x, models=NULL, npoints=200, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "plot", unused=TRUE))) return(eval.parent(cl))
  if (!requireNamespace("ggplot2", quietly=TRUE)) stop("plot needs the package ggplot2.")
  # the columns of the data of the plot, for R CMD check
  time <- y <- model <- NULL
  fits <- Filter(function(f) inherits(f, "gcTMB"), unclass(x))
  if (!is.null(models)){
    bad <- setdiff(models, names(fits))
    if (length(bad) > 0) stop("models must be among the fitted models: ", paste(names(fits), collapse=", "), ".")
    fits <- fits[models]
  }
  f1 <- fits[[1]]
  dat <- f1$data
  tv <- all.vars(f1$formula[[3]])[1]
  yv <- all.vars(f1$formula[[2]])[1]
  # the covariates of all the models: a panel for each combination of the categorical ones
  grids <- lapply(fits, function(f) newdatagrid(f))
  vars <- unique(unlist(lapply(grids, names)))
  catv <- vars[vapply(vars, function(v) !is.numeric(dat[[v]]) || any(vapply(grids, function(g) !is.null(g[[v]]) && length(unique(g[[v]])) > 1, logical(1))), logical(1))]
  vals <- lapply(vars, function(v){
    gv <- unlist(lapply(grids, function(g) if (!is.null(g[[v]])) as.character(g[[v]])))
    if (v %in% catv) unique(gv) else stats::median(dat[[v]], na.rm=TRUE)
  })
  names(vals) <- vars
  cells <- if (length(vars) > 0) expand.grid(vals, KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE) else data.frame(row.names=1)
  times <- seq(min(dat[[tv]], na.rm=TRUE), max(dat[[tv]], na.rm=TRUE), length.out=npoints)
  panel <- function(d) if (length(catv) > 0) do.call(paste, c(lapply(catv, function(v) paste(v, d[[v]], sep="=")), sep=", ")) else ""
  cur <- do.call(rbind, lapply(names(fits), function(m){
    nd <- cells[rep(seq_len(nrow(cells)), each=npoints), , drop=FALSE]
    nd[[tv]] <- rep(times, nrow(cells))
    for (v in catv) if (is.factor(dat[[v]])) nd[[v]] <- factor(nd[[v]], levels=levels(dat[[v]]))
    y <- tryCatch(predict(fits[[m]], newdata=nd, random=FALSE), error=function(e) rep(NA_real_, nrow(nd)))
    data.frame(time=nd[[tv]], y=as.numeric(y), model=m, panel=panel(nd))
  }))
  cur$model <- factor(cur$model, levels=names(fits))
  pts <- data.frame(time=dat[[tv]], y=dat[[yv]], panel=panel(dat))
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data=pts, ggplot2::aes(x=time, y=y), colour="grey55", alpha=0.6, size=1.2) +
    ggplot2::geom_line(data=cur, ggplot2::aes(x=time, y=y, colour=model), linewidth=0.9) +
    scale_colour_gcTMB() + ggplot2::labs(x=tv, y=yv, colour="Model") + theme_gcTMB()
  if (length(catv) > 0) p <- p + ggplot2::facet_wrap(~ panel)
  p
}

#' @rdname fitmodels
#' @param i Indices or labels of the fits to keep.
#' @export
`[.gcTMBmodels` <- function(x, i){
  out <- unclass(x)[i]
  attr(out, "criteria") <- attr(x, "criteria")[i, , drop=FALSE]
  attr(out, "specs") <- attr(x, "specs")[i]
  attr(out, "seconds") <- attr(x, "seconds")[i]
  for (a in c("rank", "form", "hasre")) attr(out, a) <- attr(x, a)
  class(out) <- "gcTMBmodels"
  out
}
