#' Drop single fixed-effect terms from a gcTMB model
#'
#' For each term of the fixed effects (\code{fform}) that can be removed, \code{drop1} fits the model
#' again without it and compares the refit with the full model, by a likelihood ratio test and by the
#' information criteria AIC, BIC and BICc, as \code{\link[stats]{drop1}} does for linear models. It is
#' the first step of simplifying a model of a factorial design, e.g. \code{fform = b1 + b2 ~
#' Genotype*Treatment*Soil}: the term with the largest p-value, or whose removal lowers the chosen
#' criterion the most, is dropped, and \code{drop1} is called again on the smaller model.
#'
#' The terms follow the principle of marginality, as for \code{drop1} of linear models: a term can be
#' removed only if it is contained in no other term of the same parameter. \code{Genotype*Treatment*Soil}
#' offers only the three-way interaction, \code{Genotype*Soil + Treatment} offers \code{Genotype:Soil}
#' and \code{Treatment}, and the main effects of \code{Genotype} and \code{Soil} only once their
#' interaction is gone. Each parameter b1-b5 is handled separately: a formula shared by several
#' parameters, e.g. \code{b1 + b2 ~ Genotype*Treatment}, is split per parameter, so that a term can be
#' dropped from b1 while it stays on b2. The rows are named by the parameter and the term, e.g.
#' \code{"b1: Genotype:Treatment"}. Removing the last term of a parameter leaves its intercept, also for
#' a formula without intercept (\code{~ Genotype - 1}, one coefficient per genotype, becomes \code{~ 1}).
#' Parameters whose coefficients are all fixed (e.g. b4 and b5 by default) offer no terms. Only fixed
#' effects are dropped, not random effects (whose tests are on the boundary of the parameter space).
#'
#' Each refit is \code{\link{refit}(object, fform = ..., startfrom = "fit")}: it starts from the
#' estimates of \code{object}, the coefficients of the dropped term left out, and reuses all the other
#' arguments of the fit, except \code{verbose}: the refits do not show its progress messages. The refits run in parallel after \code{future::plan(future::multisession)}, see
#' \link{gcTMB_parallel}, with a progress bar for \code{progress = TRUE}.
#'
#' The table needs only the log-likelihoods of the refits, not their standard errors. To speed it up,
#' fit \code{object} with \code{control = list(sdreport = FALSE)} (see \code{\link{gcTMBcontrol}}): the
#' refits inherit it and skip the covariance matrix of the estimates, which saves about a quarter of the
#' time of each fit with random effects. The cost is a weaker check of the refits: \code{\link{converged}}
#' cannot check that the Hessian is positive definite, so a refit at a flat or non-identifiable optimum
#' may be marked as converged. The tests and criteria themselves are the same.
#'
#' The likelihood ratio statistic LR is twice the difference of the log-likelihoods of the full model
#' and the refit, with the number of coefficients removed as degrees of freedom (Df), as
#' \code{\link{anova.gcTMB}} of the two fits gives. BICc (see \code{\link{criteria}}) penalises the
#' coefficients of covariates that are constant within the groups of the random effects (e.g. the
#' treatment of a plant) by the logarithm of the number of groups instead of the number of observations,
#' so for the fixed effects of a design with repeated measurements it is the criterion that counts the
#' experimental units; without random effects it is BIC. The column \code{converged} is \code{"no"} for
#' a fit that fails \code{\link{converged}} (the full model, row \code{<none>}, included): its
#' log-likelihood may not be the maximum, and its test and criteria are not reliable. The reasons are in
#' the attribute \code{"reasons"}.
#'
#' Under the table, the printout gives the \code{fform} of each smaller model, in short: the terms
#' contained in no other term, written with \code{*}, e.g. \code{b1 ~ Genotype*Treatment +
#' Genotype*Soil + Treatment*Soil} for the model without \code{Genotype:Treatment:Soil}. It then
#' suggests the next step of backward selection by BIC: among the refits that converged, the smaller
#' model with the lowest BIC, if it is lower than the BIC of the full model, with its \code{fform};
#' its fit is in the attribute \code{"fits"}.
#'
#' \code{test = "boot"} adds parametric bootstrap p-values, as \code{\link{anova.gcTMB}} with
#' \code{test = "boot"}: for each term, \code{nsim} responses are simulated from the refit without it,
#' both models are fitted to each of them, and \code{Pr(boot)} is the proportion of the simulated
#' likelihood ratio statistics at least as large as the observed one. All the bootstrap fits run in one
#' parallel batch.
#'
#' @param object A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param scope Character vector or missing. The terms to try, by their row names (e.g.
#'   \code{"b1: Treatment"}) or by their labels (e.g. \code{"Treatment"}, for every parameter that has
#'   it); missing (default) for all terms that can be removed. A term contained in another term of its
#'   parameter cannot be given.
#' @param test Character string. "LR" (default) for likelihood ratio tests, or "boot" for parametric
#'   bootstrap likelihood ratio tests in addition. "Chisq" is accepted for "LR".
#' @param nsim Integer. Number of simulations of each test for \code{test = "boot"}.
#' @param seed Integer or NULL. Seed for the random number generator, for \code{test = "boot"}; NULL
#'   (default) sets no seed.
#' @param progress Logical. Show a progress bar for the refits and the bootstrap fits.
#' @param ncores Whole number or NULL. The number of background workers for the refits and the
#'   bootstrap fits: 1 runs them one after another without asking, NULL (default) leaves it to the plan
#'   of future, the option \code{gcTMB.parallel} or the question; see \link{gcTMB_parallel}.
#' @param ... Not used.
#'
#' @return A data frame of class \code{gcTMBdrop1} (and \code{anova}) with a row for the full model
#'   (\code{<none>}) and one for each dropped term: the number of coefficients removed (Df), the
#'   log-likelihood (logLik), AIC, BIC and BICc, the likelihood ratio statistic (LR) and its p-value
#'   (Pr(>LR)), for \code{test = "boot"} the bootstrap p-value (Pr(boot)), and \code{converged}
#'   (\code{"yes"} or \code{"no"}). The attribute \code{"fits"} holds the refits, named by the rows, e.g.
#'   to continue with the smaller model; \code{"reasons"} the reasons of the fits that did not converge;
#'   for \code{test = "boot"}, \code{"boot"} the simulated likelihood ratio statistics of each term;
#'   \code{"fforms"} the \code{fform} of each refit in short, as text.
#'   With no term to drop, only the row \code{<none>}.
#' @seealso \code{\link{anova.gcTMB}} to compare two fits, \code{\link{refit}} for a single refit.
#'
#' @examples
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fit <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ trt, data = FabaHeights25)
#' d <- drop1(fit)
#' d
#' # the model without the treatment on b2
#' fit1 <- attr(d, "fits")[["b2: trt"]]
#' fit1$call
#' \dontrun{
#' # in parallel, with parametric bootstrap tests
#' future::plan(future::multisession)
#' drop1(fit, test = "boot", nsim = 200, seed = 1)
#' future::plan(future::sequential)
#' }
#' @importFrom stats drop1
#' @export
drop1.gcTMB <- function(object, scope, test=c("LR", "boot"), nsim=1000, seed=NULL, progress=TRUE, ncores=NULL, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "drop1"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "drop1")
  # the workers of the call (ncores), restored at its end
  restoreplan <- usencores(ncores)
  on.exit(restoreplan(), add=TRUE)
  if (identical(test, "Chisq")) test <- "LR"
  test <- match.arg(test)
  nsimunused(match.call(), "test", test)
  if (isTRUE(object$modified)) stop("the parameters of this model were set by update(), not estimated; drop1() needs a fitted model.", call.=FALSE)
  env <- parent.frame()
  cands <- drop1candidates(object)
  if (!missing(scope)){
    if (!is.character(scope)) stop("scope must be a character vector of terms, e.g. \"b1: Treatment\" or \"Treatment\".")
    lab <- sub("^b[1-5]: ", "", names(cands))
    pick <- names(cands) %in% scope | lab %in% scope
    bad <- setdiff(scope, c(names(cands), lab[pick]))
    if (length(bad) > 0) stop("these terms cannot be dropped (not in fform, or contained in another term of their parameter): ",
                              paste(bad, collapse=", "), if (length(cands) > 0) paste(". Terms that can be dropped:", paste(names(cands), collapse=", ")), ".", call.=FALSE)
    cands <- cands[pick]
  }

  ll0 <- logLik(object)
  k0 <- attr(ll0, "df")
  cv0 <- converged(object)
  row0 <- drop1row(object, ll0, k0)
  rows <- list(row0)
  conv <- if (isTRUE(cv0)) "yes" else "no"
  reasons <- if (!isTRUE(cv0)) list("<none>"=attr(cv0, "reasons")) else list()
  fits <- list()

  if (length(cands) > 0){
    fits <- refitfforms(object, lapply(cands, function(cd) cd$fform), env, progress)
    for (i in seq_along(fits)){
      f <- fits[[i]]
      if (!inherits(f, "gcTMB")){
        rows[[i + 1]] <- c(Df=cands[[i]]$df, logLik=NA, AIC=NA, BIC=NA, BICc=NA, LR=NA, p=NA)
        conv <- c(conv, "no")
        reasons[[names(fits)[i]]] <- f
        next
      }
      rows[[i + 1]] <- drop1row(f, ll0, k0)
      cv <- converged(f)
      conv <- c(conv, if (isTRUE(cv)) "yes" else "no")
      if (!isTRUE(cv)) reasons[[names(fits)[i]]] <- attr(cv, "reasons")
    }
  }
  m <- do.call(rbind, rows)
  tab <- data.frame(Df=m[, "Df"], logLik=m[, "logLik"], AIC=m[, "AIC"], BIC=m[, "BIC"], BICc=m[, "BICc"],
                    LR=m[, "LR"], "Pr(>LR)"=m[, "p"], row.names=c("<none>", names(cands)), check.names=FALSE)
  if (any(tab$LR < -1e-6, na.rm=TRUE))
    warning("a refit without a term has a higher log-likelihood than the full model: the full model is not at its maximum; check its convergence, e.g. refit it with control = list(restart = TRUE).", call.=FALSE)

  heading <- c(paste("Single term deletions of the fixed effects of gcTMB model\n",
                     "fform: ", fformtext(object$fform), "\n", sep=""))
  boot <- NULL
  if (length(cands) == 0){
    heading <- c(heading, "No term can be dropped: no estimated parameter has covariates in fform.\n")
  } else if (test == "boot"){
    ok <- which(vapply(fits, inherits, logical(1), "gcTMB") & tab$Df[-1] > 0 & is.finite(tab$LR[-1]))
    pb <- rep(NA_real_, nrow(tab))
    if (length(ok) > 0){
      if (!is.null(seed)) set.seed(seed)
      smalls <- lapply(fits[ok], refitspec)
      jobs <- unlist(lapply(seq_along(ok), function(j){
        sims <- simulate(fits[[ok[j]]], nsim=nsim)
        lapply(as.list(sims), function(y) list(k=j, y=y))
      }), recursive=FALSE)
      r <- gcapply(jobs, drop1bootjob, smalls=smalls, large=refitspec(object), progress=progress, what="bootstrap fits",
                   partial=TRUE, ref=pairsecs(fits[[ok[1]]], object), failed=function(v) is.na(v[1]))
      # interrupted: only the fits that were finished
      fin <- if (is.null(attr(r, "done"))) rep(TRUE, length(jobs)) else attr(r, "done")
      lr <- rep(NA_real_, length(jobs))
      lr[fin] <- vapply(r[fin], function(v) as.numeric(v)[1], numeric(1))
      # the larger model cannot fit worse: negative values are optimisation tolerance
      lr <- pmax(lr, 0)
      kk <- vapply(jobs, function(j) j$k, numeric(1))
      boot <- lapply(seq_along(ok), function(j) unname(lr[kk == j & fin]))
      names(boot) <- names(fits)[ok]
      pb[ok + 1] <- vapply(seq_along(ok), function(j){
        b <- boot[[j]]
        b <- b[!is.na(b)]
        (1 + sum(b >= tab$LR[ok[j] + 1] - 1e-8)) / (1 + length(b))
      }, numeric(1))
      nok <- vapply(boot, function(b) sum(!is.na(b)), numeric(1))
    }
    tab[["Pr(boot)"]] <- pb
    heading <- c(heading, paste("Parametric bootstrap likelihood ratio tests, simulations from each smaller model: ", nsim,
                                if (length(ok) > 0 && any(nok < nsim)) paste(", with finite fits:", paste(nok, collapse=", ")), "\n", sep=""))
  } else {
    note <- smallsamplenote(object, what="the p-values of the likelihood ratio tests are", boot="drop1(test = \"boot\")")
    if (length(note) > 0) heading <- c(heading, paste(paste(strwrap(note), collapse="\n"), "\n", sep=""))
  }
  tab$converged <- conv
  if (any(conv == "no"))
    heading <- c(heading, paste("Not converged (", paste(names(reasons), collapse=", "),
                                "): their tests and criteria are not reliable; the reasons are in attr(, \"reasons\").\n", sep=""))
  fforms <- vapply(cands, function(cd) cd$text, character(1))
  structure(tab, heading=heading, fits=fits, reasons=reasons, boot=boot, fforms=fforms, class=c("gcTMBdrop1", "anova", "data.frame"))
}

# the refits of object with each fform of fforms (a named list of calls, see fformcall; NULL for none),
# started from its estimates, as refit(object, fform = ..., startfrom = "fit"), in parallel under the
# plan of future: a list named as fforms of the fits, or the error message of a fit that failed. env is
# where the call of object and its data are evaluated
refitfforms <- function(object, fforms, env, progress=TRUE, what="refits"){
  refitextras(object, lapply(fforms, function(ff) list(fform=ff)), env, progress, what)
}

# the refits of object with each list of changed arguments of extras (a named list of lists, e.g.
# list(fform = <call>, variance = <call>), as refit() takes them), started from its estimates, in
# parallel under the plan of future; see refitfforms
refitextras <- function(object, extras, env, progress=TRUE, what="refits", startfrom="fit"){
  calls <- lapply(extras, function(ex) refitcall(object, ex, startfrom, env))
  data <- eval(stats::getCall(object)$data, env)
  args <- lapply(calls, function(cl){
    a <- as.list(cl)[-1]
    a$data <- NULL
    a <- a[c("form", setdiff(names(a), "form"))]
    lapply(a, eval, envir=env)
  })
  res <- gcapply(args, fitmodeljob, data=data, strip=parallelplan(), progress=progress, what=what,
                 ref=fitsecs(object), failed=function(r) !is.null(r$error))
  fits <- lapply(seq_along(res), function(i){
    r <- res[[i]]
    if (!is.null(r$error)) return(r$error)
    fit <- rebuildfit(r)
    # the call of refit(), with the data by name, so that the fit prints, refits and updates as usual
    fit$call <- calls[[i]]
    attr(fit, "fitwarnings") <- r$warn
    fit
  })
  names(fits) <- names(extras)
  fits
}

# the terms of fform that drop1 can remove: for each parameter with estimated coefficients, the terms
# contained in no other term of its formula (drop.scope). A list named "bp: term" with the fform of the
# refit without the term (a call, see fformcall) and the number of coefficients removed (df)
drop1candidates <- function(object){
  rhs <- object$fform
  npi <- rep(1:5, vapply(object$Xs, ncol, integer(1)))
  out <- list()
  for (p in 1:5){
    # fixed parameters (also those the model does not use) have no effects to test
    if (all(object$fix[npi == p])) next
    tt <- terms(rhs[[p]])
    if (length(attr(tt, "term.labels")) == 0) next
    for (lab in stats::drop.scope(tt)){
      keep <- setdiff(attr(tt, "term.labels"), lab)
      new <- if (length(keep) == 0) ~ 1 else stats::reformulate(keep, intercept=attr(tt, "intercept") == 1)
      environment(new) <- environment(rhs[[p]])
      nr <- rhs
      nr[[p]] <- new
      ncol1 <- ncol(designmatrix(list(terms=terms(new)), object$data))
      out[[paste("b", p, ": ", lab, sep="")]] <- list(fform=fformcall(nr), text=fformcompact(nr), df=ncol(object$Xs[[p]]) - ncol1)
    }
  }
  out
}

# fform as a call from the right-hand side formulas of b1-b5 (as fit$fform): the parameters with the same
# formula share one, e.g. list(b1 + b2 ~ trt, b3 ~ x); NULL when all have only an intercept
fformcall <- function(rhs){
  key <- vapply(rhs, function(f) deparse1(f[[2]]), character(1))
  calls <- lapply(unique(key[key != "1"]), function(k){
    ps <- which(key == k)
    call("~", str2lang(paste("b", ps, sep="", collapse=" + ")), rhs[[ps[1]]][[2]])
  })
  if (length(calls) == 0) return(NULL)
  if (length(calls) == 1) return(calls[[1]])
  as.call(c(list(as.name("list")), calls))
}

# fform as text, for the heading of drop1
fformtext <- function(rhs){
  cl <- fformcall(rhs)
  if (is.null(cl)) "none" else paste(deparse(cl, width.cutoff=500L), collapse=" ")
}

# the right-hand side of a formula f in short: when the terms are hierarchical (every term with all the
# terms it contains), only the terms contained in no other, written with *, e.g. A*B + A*C + B*C for
# the two-way interactions of A, B and C; otherwise the terms as they are. "- 1" without intercept
rhscompact <- function(f){
  tt <- terms(f)
  labs <- attr(tt, "term.labels")
  int <- attr(tt, "intercept") == 1
  if (length(labs) == 0) return(if (int) "1" else "-1")
  fac <- attr(tt, "factors")
  vars <- lapply(labs, function(l) rownames(fac)[fac[, l] > 0])
  # the sets of variables of the terms; maximal: contained in no other term
  inside <- function(a, b) all(a %in% b)
  maximal <- vapply(seq_along(vars), function(i)
    !any(vapply(seq_along(vars), function(j) j != i && length(vars[[j]]) > length(vars[[i]]) && inside(vars[[i]], vars[[j]]), logical(1))),
    logical(1))
  # hierarchical: every non-empty subset of the variables of a maximal term is a term
  key <- function(v) paste(sort(v), collapse=":")
  have <- vapply(vars, key, character(1))
  hier <- all(vapply(vars[maximal], function(v){
    subs <- unlist(lapply(seq_along(v), function(k) apply(utils::combn(v, k), 2, key)))
    all(subs %in% have)
  }, logical(1)))
  if (!hier) return(paste0(paste(labs, collapse=" + "), if (!int) " - 1"))
  # in the order of the formula: a maximal term where its first term contained in it is
  first <- vapply(which(maximal), function(i) min(which(vapply(vars, inside, logical(1), b=vars[[i]]))), integer(1))
  parts <- gsub(":", "*", labs[which(maximal)[order(first)]], fixed=TRUE)
  paste0(paste(parts, collapse=" + "), if (!int) " - 1")
}

# fform in short (see rhscompact), as an argument of gcTMB, e.g. "b1 + b2 ~ A*B" or
# "list(b1 ~ A + B, b2 ~ A*B)"; "none" when all parameters have only an intercept
fformcompact <- function(rhs){
  key <- vapply(rhs, function(f) deparse1(f[[2]]), character(1))
  ks <- unique(key[key != "1"])
  if (length(ks) == 0) return("none")
  parts <- vapply(ks, function(k){
    ps <- which(key == k)
    paste(paste("b", ps, sep="", collapse=" + "), "~", rhscompact(rhs[[ps[1]]]))
  }, character(1), USE.NAMES=FALSE)
  if (length(parts) == 1) parts else paste0("list(", paste(parts, collapse=", "), ")")
}

# a row of the table of drop1 for the fit f against the full model with log-likelihood ll0 and k0
# parameters
drop1row <- function(f, ll0, k0){
  ll <- logLik(f)
  L <- as.numeric(ll)
  k <- attr(ll, "df")
  n <- nobs(f)
  df <- k0 - k
  lr <- 2*(as.numeric(ll0) - L)
  c(Df=if (df == 0) NA else df, logLik=L, AIC=-2*L + 2*k, BIC=-2*L + log(n)*k, BICc=-2*L + bicpenalty(f, k, n),
    LR=if (df == 0) NA else lr, p=if (df > 0) pchisq(max(lr, 0), df, lower.tail=FALSE) else NA)
}

# the likelihood ratio statistic of a bootstrap fit of drop1: the response job$y simulated from the
# refit smalls[[job$k]] (see refitspec), fitted by it and by the full model large
drop1bootjob <- function(job, smalls, large){
  anovajob(job$y, smalls[[job$k]], large)
}

#' @export
print.gcTMBdrop1 <- function(x, digits=max(getOption("digits") - 2L, 3L), signif.stars=getOption("show.signif.stars"), ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "print"))) return(eval.parent(cl))
  cat(attr(x, "heading"), sep="")
  cat("\n")
  out <- data.frame(row.names=rownames(x))
  pcols <- c("Pr(>LR)", "Pr(boot)")
  for (nm in names(x)){
    v <- x[[nm]]
    out[[nm]] <- if (nm %in% pcols){
      s <- format.pval(v, digits=max(1L, digits - 3L), eps=.Machine$double.eps)
      ifelse(is.na(v), "", s)
    } else if (is.numeric(v)){
      s <- if (nm == "Df") format(v) else format(v, digits=digits)
      ifelse(is.na(v), "", s)
    } else v
  }
  pv <- if ("Pr(boot)" %in% names(x)) x[["Pr(boot)"]] else x[["Pr(>LR)"]]
  stars <- isTRUE(signif.stars) && any(pv < 0.1, na.rm=TRUE)
  if (stars){
    out[[" "]] <- ifelse(is.na(pv), "", as.character(stats::symnum(pv, corr=FALSE, na=FALSE, cutpoints=c(0, 0.001, 0.01, 0.05, 0.1, 1),
                                                           symbols=c("***", "**", "*", ".", " "))))
  }
  print(out, right=TRUE)
  if (stars) cat("---\nSignif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n")
  fforms <- attr(x, "fforms")
  fforms <- fforms[names(fforms) %in% rownames(x)]
  if (length(fforms) > 0){
    cat("\nThe smaller models, fform of each refit:\n")
    w <- max(nchar(names(fforms)))
    cat(paste0("  ", formatC(names(fforms), width=-w), "  ", fforms, "\n"), sep="")
    cat(drop1suggestion(x, fforms), sep="\n")
  }
  invisible(x)
}

# the step of backward selection that drop1 suggests: among the refits that converged, the one with the
# lowest BIC, if it is lower than the BIC of the full model; otherwise to keep the model
drop1suggestion <- function(x, fforms){
  rn <- rownames(x)
  bic0 <- x$BIC[rn == "<none>"]
  ok <- rn %in% names(fforms) & is.finite(x$BIC) & x$converged == "yes"
  if (!any(ok) || length(bic0) != 1 || !is.finite(bic0)) return(character())
  i <- which(ok)[which.min(x$BIC[ok])]
  out <- if (x$BIC[i] < bic0){
    c("", strwrap(paste0("Lowest BIC: without ", rn[i], " (BIC ", format(x$BIC[i], digits=6), ", full model ",
                         format(bic0, digits=6), "). The suggested simpler model is the one without it:")),
      paste0("  fform = ", fforms[[rn[i]]]),
      paste0("fitted in attr(, \"fits\")[[\"", rn[i], "\"]]; call drop1() on it for the next step."))
  } else {
    c("", strwrap(paste0("No smaller model has a lower BIC than the full model (", format(bic0, digits=6),
                         "): no simpler model is suggested.")))
  }
  if (any(rn %in% names(fforms) & x$converged == "no"))
    out <- c(out, "The refits that did not converge are not considered.")
  out
}
