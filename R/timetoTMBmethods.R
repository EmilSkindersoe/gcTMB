#' timetoTMB Methods
#'
#' @param x,object A timetoTMB object, the result of \code{\link{timeto}}.
#' @param n Integer or NULL. The maximum number of curves printed (rows of the table); NULL (default) for the option \code{gcTMB.print.max}, 100 unless set, e.g. \code{options(gcTMB.print.max = 200)}; \code{Inf} for all. When curves are left out, a note at the end says how many, and how to show or extract all of them
#' @param ... Not used; the methods other than print (and nobs) warn about arguments given here, e.g. an argument of gcTMB() by a misplaced parenthesis.
#'
#' @return Estimated times to reach the levels of the asymptote, and their covariance matrix
#'
#' @name timetoTMB-methods
#' @aliases print.timetoTMB coef.timetoTMB vcov.timetoTMB
NULL

#' @rdname timetoTMB-methods
#' @method print timetoTMB
#' @export
print.timetoTMB <- function(x, n=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "print"))) return(eval.parent(cl))
    cat(if (identical(x$type, "absolute")) "Times to reach the responses:\n\n" else "Times to reach the percentages of the asymptote:\n\n")
    est <- x$estimates
    cname <- names(x$curves)
    if (is.null(cname)) cname <- rep("", length(est))
    # the level of each time: its name without the name of the curve
    lev <- ifelse(cname == "", names(est), substr(names(est), 1, nchar(names(est)) - nchar(cname) - 1))
    printestimates(x, cname, lev, n)
    invisible(x)
}

#' @rdname timetoTMB-methods
#' @export
coef.timetoTMB <- function(object, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "coef"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "coef")
    return(object$estimates)
}

#' @rdname timetoTMB-methods
#' @export
vcov.timetoTMB <- function(object, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "vcov"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "vcov")
    return(object$variance)
}
