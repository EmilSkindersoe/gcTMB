#' Summary of the comparisons of partest
#'
#' @description
#' \strong{Colours:} \code{options(gcTMB.colour = FALSE)} turns off the colours of the printed
#' summary (\code{TRUE} turns them on), as does the environment variable \code{NO_COLOR}; they are
#' those of \code{\link{summary.gcTMB}}: the comparisons in cyan, as contrasts, and the reference curve
#' in yellow, as an intercept.
#'
#' The full report of the comparisons of \code{\link{partest}}, as \code{summary} of multcomp: where
#' the printed table gives the comparisons alone, the summary gives, for each family of comparisons
#' (each group of \code{by}, level or quantity), the estimates of the curves compared with their
#' standard errors and unadjusted confidence limits, the reference marked; the comparisons with both
#' their unadjusted and adjusted p-values; and the simultaneous confidence limits with the critical
#' value of the family (the quantile of multcomp). Above them, the fitted call, the parameter or
#' quantity, the scale, and the tests: t tests with their degrees of freedom or z tests.
#'
#' @details The comparisons are those of the printed table: with Dunnett's contrasts each curve minus
#' the reference, with Tukey's contrasts each later curve minus each earlier one, as \code{Dunnett}
#' and \code{Tukey} of multcomp, and with "rest" the reference minus the mean of the other curves. The
#' adjusted p-values and the simultaneous confidence limits are those of \code{partest}: by the
#' single-step method, from simulated draws of the largest absolute statistic (\code{nsim}), which
#' agree with the exact values of multcomp to about two decimals; with another \code{adjust}, the
#' p-values are adjusted by \code{\link[stats]{p.adjust}} and the confidence limits are unadjusted.
#'
#' @param object A partestTMB object, the result of \code{\link{partest}}.
#' @param x A summary.partestTMB object.
#' @param digits Integer. Number of significant digits.
#' @param ... Not used.
#' @return A summary.partestTMB object: a list with \code{coefficients}, a matrix with a row for each
#'   comparison (Estimate, Std. Error, the statistic, the unadjusted p-value \code{p.unadjusted}, the
#'   adjusted one \code{p.adjusted}, and the confidence limits \code{lower} and \code{upper}, with the
#'   ratio and its limits for ratios); \code{family}, the family of each row; \code{curves}, a data
#'   frame of the estimates of the curves compared in each family, with their standard errors,
#'   unadjusted confidence limits and whether each is the reference, on the scale of the link, and
#'   \code{response}, \code{response.lower} and \code{response.upper}, the estimate and limits on the
#'   scale of the response (the same with the identity link); the print shows these, without the
#'   standard error when a link other than the identity is used; \code{families}, a data frame
#'   with the heading, reference, number of comparisons and critical value of each family; and the
#'   call of the fit and the settings of the comparisons.
#' @seealso \code{\link{partest}}
#' @name summary.partestTMB
#' @aliases print.summary.partestTMB
NULL

#' @rdname summary.partestTMB
#' @export
summary.partestTMB <- function(object, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "summary", unused=TRUE))) return(eval.parent(cl))
  d <- as.data.frame(object)
  n <- nrow(d)
  rdf <- attr(object, "rdf")
  fam <- attr(object, "by", exact=TRUE)
  if (is.null(fam)) fam <- attr(object, "key")
  if (is.null(fam)) fam <- rep("", n)
  hd <- attr(object, "byheader")
  if (is.null(hd)) hd <- attr(object, "header")
  if (is.null(hd)) hd <- rep("", n)
  stat <- d[[3]]
  punadj <- if (is.null(rdf)) 2*stats::pnorm(-abs(stat)) else 2*stats::pt(-abs(stat), rdf)
  cf <- cbind(d$Estimate, d$Std.Error, stat, punadj, d$p.value, d$lower, d$upper)
  colnames(cf) <- c("Estimate", "Std. Error", names(d)[3], "p.unadjusted", "p.adjusted", "lower", "upper")
  if ("ratio" %in% names(d)) cf <- cbind(cf, ratio=d$ratio, ratio.lower=d$ratio.lower, ratio.upper=d$ratio.upper)
  rownames(cf) <- rownames(d)
  # the labels of the comparisons within their family, as printed, and the reference of each family
  fams <- unique(fam)
  crit <- attr(object, "critical")
  labels <- rownames(d)
  families <- do.call(rbind, lapply(fams, function(f){
    i <- which(fam == f)
    cn <- rownames(d)[i]
    if (f != "") cn <- substr(cn, nchar(f) + 3, nchar(cn))
    disp <- contrastdisplay(cn, attr(object, "contrasts"))
    labels[i] <<- disp$labels
    q <- if (length(crit) == 1 && is.null(names(crit))) crit else if (f %in% names(crit)) crit[[f]] else NA_real_
    data.frame(family=f, header=hd[i[1]], reference=if (is.null(disp$reference)) NA_character_ else disp$reference,
               colname=disp$colname, comparisons=length(i), critical=unname(q), stringsAsFactors=FALSE)
  }))
  # the curves compared, with unadjusted confidence limits
  cv <- attr(object, "curves")
  if (!is.null(cv)){
    z <- if (is.null(rdf)) stats::qnorm((1 + attr(object, "level"))/2) else stats::qt((1 + attr(object, "level"))/2, rdf)
    cv$lower <- cv$estimate - z*cv$se
    cv$upper <- cv$estimate + z*cv$se
    # on the scale of the response, through the link of each parameter (as the reference of print)
    lnk <- if (is.null(cv$link)) rep("identity", nrow(cv)) else cv$link
    back <- function(v) vapply(seq_along(v), function(j)
      if (is.na(lnk[j]) || lnk[j] == "identity") v[j] else linkfun(linkindex(lnk[j]), v[j], inverse=TRUE), numeric(1))
    cv$response <- back(cv$estimate)
    rl <- back(cv$lower)
    ru <- back(cv$upper)
    cv$response.lower <- pmin(rl, ru)
    cv$response.upper <- pmax(rl, ru)
    names(cv)[names(cv) == "key"] <- "family"
    # with cld, the letters of the curves (as in print), matched by family and curve
    m <- attr(object, "means")
    if (isTRUE(attr(object, "cld")) && !is.null(m$group)){
      k <- function(f, cu) paste(gsub(" ", "", f, fixed=TRUE), cu, sep="\r")
      j <- match(k(cv$family, cv$curve), k(m$family, m$curve))
      # from the largest to the smallest within each family, so that "a" comes first, as in print
      if (!anyNA(j)){
        cv$group <- m$group[j]
        cv <- cv[order(match(cv$family, unique(cv$family)), -cv$estimate), , drop=FALSE]
      }
    }
  }
  res <- list(coefficients=cf, family=fam, labels=labels, families=families, curves=cv, call=attr(object, "fitcall"),
              title=partesttitle(object), contrasts=attr(object, "contrasts"), adjust=attr(object, "adjust"),
              method=partestmethod(object)$method, level=attr(object, "level"), rdf=rdf, link=attr(object, "link"),
              ratio="ratio" %in% names(d), notes=partestnotes(object))
  class(res) <- "summary.partestTMB"
  res
}

#' @rdname summary.partestTMB
#' @method print summary.partestTMB
#' @export
print.summary.partestTMB <- function(x, digits=max(3L, getOption("digits") - 3L), ...){
  ss <- identical(x$adjust, "single-step")
  cat("\n\t ", if (ss) "Simultaneous Tests for General Linear Hypotheses" else "Multiple Comparisons", "\n\n", sep="")
  catwrap(x$title, ": ", switch(x$contrasts, dunnett="Dunnett contrasts, each curve minus the reference",
                            tukey="Tukey contrasts, each later curve minus each earlier one",
                            rest="the reference minus the mean of the other curves"), "\n")
  if (!is.null(x$call)) catwrap("Fit: ", paste(deparse(x$call, width.cutoff=500L), collapse=" "), "\n", exdent=2)
  cat(if (is.null(x$rdf)) "Wald z tests" else paste("Wald t tests on", x$rdf, "degrees of freedom"),
      if (isTRUE(x$ratio)) "; estimates are differences on the log scale (log ratios)"
      else if (!is.null(x$link) && !x$link %in% c("identity", "mixed")) paste("; estimates on the", x$link, "scale"), ".\n", sep="")
  stat <- colnames(x$coefficients)[3]
  pn <- if (is.null(x$rdf)) "Pr(>|z|)" else "Pr(>|t|)"
  # each family printed on its own, with a full line between the families (the parameters, quantities
  # or groups of by), as between the parameters of summary.gcTMB
  # (captured, with the colours of the console decided before)
  old <- options(gcTMB.colour=usecolour("output"))
  on.exit(options(old))
  fams <- lapply(seq_len(nrow(x$families)), function(k) utils::capture.output(printpartestfamily(x, k, digits, stat, pn)))
  w <- max(nchar(gsub("\033\\[[0-9;]*m", "", unlist(fams)), type="width"))
  for (k in seq_along(fams)){
    cat("\n")
    if (k > 1) cat(strrep("-", w), "\n\n", sep="")
    cat(fams[[k]], sep="\n")
  }
  invisible(x)
}

# the report of family k of a summary.partestTMB object: the curves compared, the comparisons and the
# confidence limits
printpartestfamily <- function(x, k, digits, stat, pn){
  ss <- identical(x$adjust, "single-step")
  {
    f <- x$families[k, ]
    i <- which(x$family == f$family)
    if (!is.na(f$header) && f$header != "") cat(f$header, ":\n", sep="")
    if (!is.na(f$reference)) cat("Reference: ", f$reference, "\n", sep="")
    # the curves compared
    cv <- x$curves
    if (!is.null(cv)){
      cv <- cv[cv$family == f$family, , drop=FALSE]
      if (nrow(cv) > 0){
        # on the scale of the response; with a link other than the identity without the standard error,
        # which is on the link scale, and with the limits transformed from there
        lk <- if (is.null(cv$link)) "identity" else unique(cv$link[!is.na(cv$link)])
        linked <- length(lk) > 0 && any(lk != "identity")
        cat("Curves compared (unadjusted ", format(100*x$level), "% confidence limits",
            if (linked) paste(", on the scale of the response from the", paste(setdiff(lk, "identity"), collapse="/"), "scale"), "):\n", sep="")
        cm <- if (linked) as.matrix(cv[c("response", "response.lower", "response.upper")])
              else as.matrix(cv[c("estimate", "se", "lower", "upper")])
        dimnames(cm) <- list(paste(cv$curve, ifelse(cv$ref, " (reference)", ""), sep=""),
                             if (linked) c("Estimate", "lower", "upper") else c("Estimate", "Std. Error", "lower", "upper"))
        cf <- format(as.data.frame(cm), digits=digits)
        if (!is.null(cv$group)) cf$group <- cldalign(cv$group)
        out <- utils::capture.output(print(cf, quote=FALSE))
        if (usecolour("output") && any(cv$ref)){
          col <- progcolours(TRUE)
          j <- 1L + which(cv$ref)
          out[j] <- col$yellow(out[j])
        }
        cat(out, sep="\n")
      }
    }
    # the comparisons, with unadjusted and adjusted p-values
    cat("\nLinear Hypotheses", if (f$colname != "contrast") paste(" (", f$colname, ")", sep=""), ":\n", sep="")
    tab <- x$coefficients[i, c("Estimate", "Std. Error", stat, "p.unadjusted", "p.adjusted"), drop=FALSE]
    colnames(tab) <- c("Estimate", "Std. Error", stat, "Unadj. p", pn)
    rownames(tab) <- x$labels[i]
    printcoeftable(tab, rep("contrast", length(i)), digits, group=NULL)
    cat("(Adjusted p values reported -- ", if (x$adjust == "none") "none" else paste(x$method, " method", sep=""),
        "; Unadj. p without adjustment)\n", sep="")
    # the confidence limits, simultaneous with the single-step method
    cat("\n", if (ss) "Simultaneous Confidence Intervals" else "Confidence Intervals (unadjusted)", "\n", sep="")
    if (ss && !is.na(f$critical)) cat("Quantile = ", format(f$critical, digits=4), "\n", sep="")
    cat(format(100*x$level), "% ", if (ss) "family-wise " else "", "confidence level, ", f$comparisons,
        if (f$comparisons == 1) " comparison" else " comparisons", "\n\n", sep="")
    ci <- x$coefficients[i, c("Estimate", "lower", "upper"), drop=FALSE]
    colnames(ci) <- c("Estimate", "lwr", "upr")
    if (isTRUE(x$ratio)){
      ci <- cbind(ci, x$coefficients[i, c("ratio", "ratio.lower", "ratio.upper"), drop=FALSE])
      colnames(ci)[4:6] <- c("ratio", "lwr", "upr")
    }
    rownames(ci) <- x$labels[i]
    print(format(as.data.frame(ci), digits=digits), quote=FALSE)
  }
  invisible(NULL)
}
