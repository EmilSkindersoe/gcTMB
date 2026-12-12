#' Build a gcTMB model by a selection algorithm
#'
#' \code{createmodel} builds the fixed effects of a model from a fitted gcTMB model by a selection
#' algorithm, chosen by \code{method}. This first version has only \code{method = "drop"}, backward
#' elimination; the methods \code{"scm"}, \code{"scm+"}, \code{"samba"} and \code{"cossac"} are planned
#' and stop with an error for now.
#'
#' \code{method = "drop"} is backward elimination by \code{\link{drop1.gcTMB}}: in each round, the model
#' is fitted again without each term of \code{fform} that can be removed, and one term is dropped,
#' until no more can be. With \code{criterion = "p"} (default) it is the term with the largest p-value of
#' the likelihood ratio test, if that p-value is above \code{p.drop}; with \code{criterion = "AIC"},
#' \code{"BIC"} or \code{"BICc"} the term whose removal lowers the criterion the most, if it lowers it at
#' all. As in \code{drop1}, the terms follow the principle of marginality at every round (a term goes only
#' once no other term of its parameter contains it, e.g. the main effects only after their interactions),
#' and each parameter b1-b5 is handled separately, so that a term can be dropped from b1 and stay on b2.
#' It is the natural method for a pre-specified model of a factorial design, e.g. \code{fform = b1 + b2
#' ~ Genotype*Treatment*Soil}.
#'
#' The terms of \code{mechanistic} are never offered for removal, e.g. \code{mechanistic = list(b1 ~
#' Genotype)} keeps the genotype on the asymptote, whatever its test; a term given there keeps also the
#' terms it contains, by marginality (\code{b1 ~ Genotype:Soil} keeps \code{Genotype} and \code{Soil}
#' on b1). The terms must be in \code{fform} of the fit.
#'
#' The refits of each round run in parallel after \code{future::plan(future::multisession)} (see
#' \link{gcTMB_parallel}), as in \code{drop1}, and start from the estimates of the current model. A refit
#' that fails, or does not pass \code{\link{converged}}, is not considered in its round: its term is not
#' dropped in that round (it may be in a later one, from another starting point), and the path notes it.
#' If the starting model does not pass \code{converged()}, a warning says so, as its log-likelihood may
#' not be the maximum and the tests against it are then not reliable.
#'
#' The selection needs only the log-likelihoods of the refits, not their standard errors. To speed it up,
#' fit the starting model with \code{control = list(sdreport = FALSE)} (see \code{\link{gcTMBcontrol}}):
#' all refits of all rounds inherit it and skip the covariance matrix of the estimates, which saves about
#' a quarter of the time of each fit with random effects. The cost is a weaker check of the intermediate
#' models: \code{\link{converged}} cannot check that the Hessian is positive definite, so a refit at a flat
#' or non-identifiable optimum may be accepted in its round. The final model then has no standard errors
#' either; refit it with them, e.g. \code{refit(res$fit, control = modifyList(res$fit$control,
#' list(sdreport = TRUE)), startfrom = "fit")}, and check it with \code{converged()}.
#'
#' The tests and confidence intervals of the final model are optimistic: the terms were selected on the
#' same data, the dropped ones for their small effects, so the p-values of the remaining terms are too
#' small and their intervals too narrow.
#'
#' @param fit A gcTMB object, the result of \code{\link{gcTMB}}: the starting model, with all candidate
#'   terms in \code{fform}.
#' @param method Character string. The algorithm: "drop" (default), backward elimination. "scm",
#'   "scm+", "samba" and "cossac" are not implemented yet.
#' @param criterion Character string. The rule of \code{method = "drop"}: "p" (default) drops the term with
#'   the largest likelihood ratio p-value above \code{p.drop}; "AIC", "BIC" or "BICc" (see
#'   \code{\link{criteria}}) the term whose removal lowers the criterion the most.
#' @param p.drop Numeric. With \code{criterion = "p"}, a term is dropped only if its p-value is above
#'   \code{p.drop} (default 0.05).
#' @param mechanistic Formula, list of formulas or NULL. Terms that are never removed, by parameter, e.g.
#'   \code{list(b1 ~ Genotype, b2 ~ Treatment)}, or \code{b1 + b2 ~ Genotype} for both parameters.
#'   NULL (default): all terms of \code{fform} may be removed.
#' @param maxsteps Integer. The largest number of terms to drop (default no limit).
#' @param progress Logical. Show a progress bar for the refits of each round.
#' @param trace Logical. Report each round by a message.
#' @param x,digits,... For \code{print}: the result and the number of significant digits; \code{...} is
#'   not used.
#'
#' @return An object of class \code{gcTMBcreatemodel}, a list with \code{fit}, the final model;
#'   \code{path}, a data frame with a row for the starting model (\code{<start>}) and one for each round,
#'   with the term dropped (as the rows of \code{drop1}, e.g. \code{"b1: Soil:Genotype"}), its number of
#'   coefficients (Df), likelihood ratio statistic (LR) and p-value (Pr(>LR)) against the model of the
#'   round before, the log-likelihood, AIC, BIC and BICc of the model after the round, and its \code{fform}
#'   in short; \code{drop1}, the \code{drop1} table of each round (with the refits in their attribute
#'   \code{"fits"}), including the last one, where nothing was dropped; \code{notes}, the refits that
#'   failed or did not converge in each round; and \code{method}, \code{criterion}, \code{p.drop},
#'   \code{mechanistic} and \code{stop}, why the elimination stopped. \code{print} shows the path as a
#'   table.
#' @seealso \code{\link{drop1.gcTMB}} for a single round, \code{\link{anova.gcTMB}} to compare two fits.
#'
#' @examples
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fit <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ trt, data = FabaHeights25)
#' cm <- createmodel(fit)
#' cm
#' cm$fit
#' # by BIC, keeping the treatment on b1
#' createmodel(fit, criterion = "BIC", mechanistic = b1 ~ trt)
#' \dontrun{
#' # a factorial design, the refits of each round in parallel
#' future::plan(future::multisession)
#' fitf <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype * Treatment * Soil,
#'               rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
#' createmodel(fitf, mechanistic = b1 + b2 ~ Genotype)
#' future::plan(future::sequential)
#' }
#' @export
createmodel <- function(fit, method=c("drop", "scm", "scm+", "samba", "cossac"), criterion=c("p", "AIC", "BIC", "BICc"),
                        p.drop=0.05, mechanistic=NULL, maxsteps=Inf, progress=interactive(), trace=interactive(), ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "createmodel"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "createmodel")
  method <- match.arg(method)
  if (method != "drop")
    stop("method = \"", method, "\" is not implemented yet; only method = \"drop\" is available.", call.=FALSE)
  if (!inherits(fit, "gcTMB")) stop("fit must be a gcTMB object, the result of gcTMB().", call.=FALSE)
  criterion <- match.arg(criterion)
  if (!is.numeric(p.drop) || length(p.drop) != 1 || is.na(p.drop) || p.drop < 0 || p.drop >= 1)
    stop("p.drop must be a single number in [0, 1).", call.=FALSE)
  if (!is.numeric(maxsteps) || length(maxsteps) != 1 || is.na(maxsteps) || maxsteps < 0)
    stop("maxsteps must be a non-negative number.", call.=FALSE)
  if (isTRUE(fit$modified)) stop("the parameters of this model were set by update(), not estimated; createmodel() needs a fitted model.", call.=FALSE)
  keep <- mechanisticterms(mechanistic, fit)
  env <- parent.frame()

  cv0 <- converged(fit)
  if (!isTRUE(cv0))
    warning("the starting model does not pass converged(): its log-likelihood may not be the maximum, and the tests against it are not reliable; refit it, e.g. with control = list(restart = TRUE).", call.=FALSE)

  current <- fit
  ll <- logLik(fit)
  k <- attr(ll, "df")
  n <- nobs(fit)
  L <- as.numeric(ll)
  rows <- list(data.frame(Dropped="<start>", Df=NA_real_, LR=NA_real_, "Pr(>LR)"=NA_real_, logLik=L,
                          AIC=-2*L + 2*k, BIC=-2*L + log(n)*k, BICc=-2*L + bicpenalty(fit, k, n),
                          fform=fformcompact(fit$fform), check.names=FALSE, stringsAsFactors=FALSE))
  tables <- list()
  notes <- list()
  stopwhy <- NULL
  round <- 0
  repeat {
    cands <- names(drop1candidates(current))
    cands <- cands[!termkey(cands) %in% keep]
    if (length(cands) == 0){
      stopwhy <- if (round == 0 && length(drop1candidates(current)) == 0) "no term of fform can be dropped" else
        "no term left to drop (the others are mechanistic or contain them)"
      break
    }
    if (round >= maxsteps){
      stopwhy <- paste("maxsteps =", maxsteps, "reached")
      break
    }
    round <- round + 1
    # in the caller's environment, so that drop1 finds the data and the other arguments of the calls
    d <- eval(quote(drop1(.createmodel.fit, scope=.createmodel.scope, progress=.createmodel.progress)),
              list(.createmodel.fit=current, .createmodel.scope=cands, .createmodel.progress=progress), env)
    tables[[round]] <- d
    rn <- rownames(d)
    fits <- attr(d, "fits")
    tl <- rn[-1]
    ok <- vapply(tl, function(t) inherits(fits[[t]], "gcTMB"), logical(1)) & d$converged[-1] == "yes"
    if (any(!ok)){
      bad <- tl[!ok]
      notes[[paste("round", round)]] <- bad
      if (trace) message("Round ", round, ": not considered (refit failed or did not converge): ", paste(bad, collapse=", "))
    }
    sel <- NA_integer_
    if (criterion == "p"){
      p <- d[["Pr(>LR)"]][-1]
      ok <- ok & is.finite(p)
      if (any(ok)){
        i <- which(ok)[which.max(p[ok])]
        if (p[i] > p.drop) sel <- i
      }
    } else {
      cr <- d[[criterion]]
      ok <- ok & is.finite(cr[-1])
      if (any(ok)){
        i <- which(ok)[which.min(cr[-1][ok])]
        if (cr[i + 1] < cr[1]) sel <- i
      }
    }
    if (is.na(sel)){
      stopwhy <- if (!any(ok)) "no refit of the last round converged" else if (criterion == "p")
        paste("all p-values are at most p.drop =", p.drop) else paste("no removal lowers", criterion)
      if (trace) message("Round ", round, ": nothing dropped (", stopwhy, ").")
      break
    }
    term <- tl[sel]
    current <- fits[[term]]
    rows[[length(rows) + 1]] <- data.frame(Dropped=term, Df=d$Df[sel + 1], LR=d$LR[sel + 1], "Pr(>LR)"=d[["Pr(>LR)"]][sel + 1],
                                           logLik=d$logLik[sel + 1], AIC=d$AIC[sel + 1], BIC=d$BIC[sel + 1], BICc=d$BICc[sel + 1],
                                           fform=attr(d, "fforms")[[term]], check.names=FALSE, stringsAsFactors=FALSE)
    if (trace) message("Round ", round, ": dropped ", term, if (criterion == "p") paste0(" (p = ", format.pval(d[["Pr(>LR)"]][sel + 1], digits=3), ")")
                       else paste0(" (", criterion, " ", format(d[[criterion]][sel + 1], digits=6), ")"))
  }
  path <- do.call(rbind, rows)
  rownames(path) <- NULL
  structure(list(fit=current, path=path, drop1=tables, notes=notes, method=method, criterion=criterion,
                 p.drop=p.drop, mechanistic=mechanistic, stop=stopwhy, call=match.call()),
            class="gcTMBcreatemodel")
}

# the terms of mechanistic (a formula or list of formulas b1 + b2 ~ terms) as keys "bp: sorted:variables",
# with the terms they contain; an error for a term not in fform of its parameter
mechanisticterms <- function(mechanistic, fit){
  if (is.null(mechanistic)) return(character())
  if (inherits(mechanistic, "formula")) mechanistic <- list(mechanistic)
  if (!is.list(mechanistic) || !all(vapply(mechanistic, inherits, logical(1), "formula")))
    stop("mechanistic must be a formula or a list of formulas, e.g. list(b1 ~ Genotype).", call.=FALSE)
  out <- character()
  for (f in mechanistic){
    if (length(f) != 3) stop("each formula of mechanistic needs the parameters on the left, e.g. b1 ~ Genotype.", call.=FALSE)
    ps <- all.vars(f[[2]])
    if (length(ps) == 0 || !all(ps %in% paste0("b", 1:5)))
      stop("the left-hand side of a formula of mechanistic must name parameters b1-b5, e.g. b1 + b2 ~ Genotype.", call.=FALSE)
    labs <- attr(terms(stats::as.formula(call("~", f[[3]]))), "term.labels")
    if (length(labs) == 0) next
    for (p in ps){
      have <- attr(terms(fit$fform[[as.integer(sub("b", "", p))]]), "term.labels")
      hk <- termkey(paste0(p, ": ", have))
      for (lab in labs){
        v <- strsplit(lab, ":", fixed=TRUE)[[1]]
        # the term and all the terms it contains
        subs <- unlist(lapply(seq_along(v), function(m) apply(utils::combn(v, m), 2, function(s) termkey(paste0(p, ": ", paste(s, collapse=":"))))))
        if (!termkey(paste0(p, ": ", lab)) %in% hk)
          stop("the mechanistic term ", lab, " is not in fform of ", p, ".", call.=FALSE)
        out <- c(out, subs[subs %in% hk])
      }
    }
  }
  unique(out)
}

# a key of terms named "bp: A:B" that does not depend on the order of the variables: "bp: A:B" sorted
termkey <- function(x){
  vapply(x, function(s){
    p <- sub(": .*$", "", s)
    lab <- sub("^b[1-5]: ", "", s)
    paste0(p, ": ", paste(sort(strsplit(lab, ":", fixed=TRUE)[[1]]), collapse=":"))
  }, character(1), USE.NAMES=FALSE)
}

#' @rdname createmodel
#' @export
print.gcTMBcreatemodel <- function(x, digits=max(getOption("digits") - 2L, 3L), ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "print"))) return(eval.parent(cl))
  cat("Model building by createmodel(), method = \"", x$method, "\": backward elimination\n", sep="")
  cat(if (x$criterion == "p") paste0("Dropping the term with the largest likelihood ratio p-value above ", x$p.drop)
      else paste0("Dropping the term whose removal lowers ", x$criterion, " the most"), "\n", sep="")
  if (length(x$mechanistic) > 0){
    m <- if (inherits(x$mechanistic, "formula")) list(x$mechanistic) else x$mechanistic
    cat("Mechanistic terms, never dropped: ", paste(vapply(m, deparse1, character(1)), collapse=", "), "\n", sep="")
  }
  cat("\nPath:\n")
  p <- x$path
  out <- data.frame(Dropped=p$Dropped, check.names=FALSE)
  out$Df <- ifelse(is.na(p$Df), "", format(p$Df))
  out$LR <- ifelse(is.na(p$LR), "", formatC(p$LR, format="f", digits=3))
  s <- format.pval(p[["Pr(>LR)"]], digits=max(1L, digits - 3L), eps=.Machine$double.eps)
  out[["Pr(>LR)"]] <- ifelse(is.na(p[["Pr(>LR)"]]), "", s)
  for (nm in c("logLik", "AIC", "BIC", "BICc")) out[[nm]] <- format(p[[nm]], digits=digits)
  print(out, right=TRUE, row.names=FALSE)
  cat("\nThe model after each step, fform:\n")
  w <- max(nchar(p$Dropped))
  cat(paste0("  ", formatC(p$Dropped, width=-w), "  ", p$fform, "\n"), sep="")
  if (length(x$notes) > 0){
    cat("\nNot considered, as their refit failed or did not converge:\n")
    cat(paste0("  ", names(x$notes), ": ", vapply(x$notes, paste, character(1), collapse=", "), "\n"), sep="")
  }
  cat("\nStopped: ", x$stop, ".\n", sep="")
  cat("Final model: fform = ", p$fform[nrow(p)], " (in $fit).\n", sep="")
  cat(strwrap("Tests and intervals of the final model are optimistic, as its terms were selected on the same data."), sep="\n")
  invisible(x)
}
