#' timetoTMB Methods
#'
#' @param x A timetoTMB object, the result of \code{\link{timeto}}.
#' @param n Integer or NULL. The maximum number of curves printed (rows of the table); NULL (default) for the option \code{gcTMB.print.max}, 100 unless set, e.g. \code{options(gcTMB.print.max = 200)}; \code{Inf} for all. When curves are left out, a note at the end says how many, and how to show or extract all of them
#' @param ... Not used.
#'
#' @return The object x, invisibly; its estimates and their covariance are given by
#'   \code{coef} and \code{vcov}, see \code{\link{estimatesTMB-methods}}
#'
#' @name timetoTMB-methods
#' @aliases print.timetoTMB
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

