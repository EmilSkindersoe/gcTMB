#' Build a gcTMB model by a selection algorithm
#'
#' \code{createmodel} builds the fixed effects of a model from a fitted gcTMB model by a selection
#' algorithm, chosen by \code{method}: \code{"drop"}, backward elimination of the terms of \code{fform};
#' \code{"scm"}, stepwise covariate modelling, forward inclusion and backward elimination of candidate
#' parameter-covariate relations; and \code{"scm+"}, the faster variant SCM+ of it. The methods
#' \code{"samba"} and \code{"cossac"} are planned and stop with an error for now.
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
#' \code{method = "scm"} is stepwise covariate modelling (Jonsson & Karlsson 1998), for covariates
#' outside the design, whose relations with the parameters are not known in advance. The candidates are
#' the relations of \code{covariates}, a covariate (or an interaction) on a parameter, e.g. \code{b1:
#' Soil}. The forward search adds, in each step, the candidate whose likelihood ratio test against the
#' current model has the smallest p-value, if it is below \code{p.forward} (default 0.01), until none is;
#' the backward elimination then removes, in each step, the added relation with the largest p-value, if
#' it is above \code{p.backward} (default 0.001), until none is (the thresholds of Svensson & Jonsson
#' 2022, who do not name the test; here likelihood ratio tests). A factor enters a parameter as one
#' term, with all its levels, not as a yes/no covariate per level. The stricter backward threshold keeps
#' only the relations that hold up once all the others are in. The terms of \code{fform} of \code{fit}
#' form the base model and are never removed, unless they are among the candidates: a candidate already
#' in \code{fform} starts included, and can be removed in the backward elimination. An interaction is a
#' candidate only once the terms it contains are in the model on its parameter (in \code{fform} or added
#' before it), e.g. \code{b1: Soil:Treatment} after \code{b1: Soil} and \code{b1: Treatment}; none are
#' generated, only those listed in \code{covariates} are tried. In the backward elimination, marginality
#' holds as for \code{"drop"}. The relations of \code{exploratory} are searched only once the forward
#' search over the others (the structural ones) has ended; all may be removed in the backward elimination.
#'
#' \code{method = "scm+"} is SCM+ (Svensson & Jonsson 2022): SCM with adaptive scope reduction. The
#' first forward step tries all candidates, as SCM; from the second step on, the candidates not
#' significant at \code{p.forward} in an earlier step are set aside, and each step tries only the
#' others. When no candidate is left or none enters, the candidates set aside are tried again in one
#' step, all of them except those just tried against the same model; if one enters, those still set
#' aside are tried again, until none enters. The cheaper estimation settings of SCM+ (a cap on the
#' function evaluations relative to the base model) are not used: the refits start from the estimates
#' of the current model instead. Most steps then refit far fewer
#' candidates than SCM, which retries all of them in every step, with usually the same selection.
#'
#' The terms of \code{mechanistic} are never removed, e.g. \code{mechanistic = list(b1 ~ Genotype)}
#' keeps the genotype on the asymptote, whatever its test; a term given there keeps also the terms it
#' contains, by marginality (\code{b1 ~ Genotype:Soil} keeps \code{Genotype} and \code{Soil} on b1). The
#' terms must be in \code{fform} of the fit. With \code{"scm"} and \code{"scm+"} it matters only for
#' candidates already in \code{fform}, as the other terms of \code{fform} are never removed anyway.
#'
#' The refits of each round or step run in parallel after \code{future::plan(future::multisession)} (see
#' \link{gcTMB_parallel}), as in \code{drop1}, and start from the estimates of the current model. A refit
#' that fails, or does not pass \code{\link{converged}}, is not considered in its step: its term is not
#' dropped or added in that step (it may be in a later one, from another starting point), and the path
#' notes it. If the starting model does not pass \code{converged()}, a warning says so, as its
#' log-likelihood may not be the maximum and the tests against it are then not reliable.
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
#' same data, the dropped ones for their small effects and the added ones for their large effects, so the
#' p-values of the remaining terms are too small and their intervals too narrow (Ribbing & Jonsson 2004).
#' Treatment effects of interest belong in \code{fform}, pre-specified, not among the candidates.
#'
#' @param fit A gcTMB object, the result of \code{\link{gcTMB}}: the starting model. For \code{"drop"},
#'   with all candidate terms in \code{fform}; for \code{"scm"} and \code{"scm+"}, the base model.
#' @param method Character string. The algorithm: "drop" (default), backward elimination; "scm",
#'   stepwise covariate modelling; "scm+", SCM+. "samba" and "cossac" are not implemented yet.
#' @param criterion Character string. The rule of \code{method = "drop"}: "p" (default) drops the term with
#'   the largest likelihood ratio p-value above \code{p.drop}; "AIC", "BIC" or "BICc" (see
#'   \code{\link{criteria}}) the term whose removal lowers the criterion the most. \code{"scm"} and
#'   \code{"scm+"} use the p-values.
#' @param p.drop Numeric. With \code{method = "drop"} and \code{criterion = "p"}, a term is dropped only
#'   if its p-value is above \code{p.drop} (default 0.05).
#' @param mechanistic Formula, list of formulas or NULL. Terms that are never removed, by parameter, e.g.
#'   \code{list(b1 ~ Genotype, b2 ~ Treatment)}, or \code{b1 + b2 ~ Genotype} for both parameters.
#'   NULL (default): all terms of \code{fform} may be removed (with \code{"drop"}), all candidates in
#'   \code{fform} (with \code{"scm"} and \code{"scm+"}).
#' @param covariates Formula or list of formulas. For \code{"scm"} and \code{"scm+"}, the candidate
#'   relations: \code{~ Soil + Irrigation} for each covariate on every estimated parameter,
#'   \code{b1 + b2 ~ Soil} on the parameters named, or a list of such formulas, e.g.
#'   \code{list(b1 ~ Soil, b2 ~ Soil * Irrigation)}. Interactions are candidates only when listed, as
#'   \code{Soil:Irrigation} or by \code{*}.
#' @param exploratory Formula, list of formulas or NULL. For \code{"scm"} and \code{"scm+"}, the relations
#'   of \code{covariates} searched only after the others, in the same form, e.g. \code{b2 ~ Soil}.
#'   NULL (default): all are searched together.
#' @param p.forward,p.backward Numeric or NULL. For \code{"scm"} and \code{"scm+"}, the thresholds of the
#'   likelihood ratio tests: a relation is added if its p-value is below \code{p.forward} and removed if
#'   it is above \code{p.backward}. NULL (default): 0.01 and 0.001.
#' @param maxsteps Integer. The largest number of terms to drop (\code{"drop"}) or to add in the forward
#'   search (\code{"scm"}, \code{"scm+"}); default no limit.
#' @param progress Logical. Show a progress bar for the refits of each round.
#' @param trace Logical. Report each round by a message.
#' @param x,digits,... For \code{print}: the result and the number of significant digits; \code{...} is
#'   not used.
#'
#' @return An object of class \code{gcTMBcreatemodel}, a list with \code{fit}, the final model, and
#'   \code{path}, a data frame with a row for the starting model (\code{<start>}) and one for each
#'   round or step. For \code{"drop"}: the term dropped (as the rows of \code{drop1}, e.g.
#'   \code{"b1: Soil:Genotype"}), its number of coefficients (Df), likelihood ratio statistic (LR) and
#'   p-value (Pr(>LR)) against the model of the round before, the log-likelihood, AIC, BIC and BICc of the
#'   model after the round, and its \code{fform} in short; \code{drop1}, the \code{drop1} table of each
#'   round (with the refits in their attribute \code{"fits"}), including the last one, where nothing was
#'   dropped. For \code{"scm"} and \code{"scm+"}, the path has the columns \code{Step} (\code{"forward"},
#'   \code{"retest"} for a forward step that tried again the candidates set aside, or
#'   \code{"backward"}) and \code{Term}, the relation added or removed, before the same columns; and
#'   \code{steps} holds the table of each step, named e.g. \code{"forward 2"} or \code{"backward 1"}: the
#'   \code{drop1} tables of the backward steps, and in the forward steps a table of the candidates
#'   added one at a time, with the same columns (Df and LR of the added term) and the refits in its
#'   attribute \code{"fits"}. Also \code{notes}, the refits that failed or did not converge in each step;
#'   \code{method}, \code{criterion}, \code{p.drop} or \code{p.forward} and \code{p.backward},
#'   \code{mechanistic}, the candidate relations \code{covariates} and \code{exploratory}, and
#'   \code{stop}, why the search stopped. \code{print} shows the path as a table.
#' @references Jonsson EN, Karlsson MO (1998). Automated covariate model building within NONMEM.
#'   Pharmaceutical Research 15:1463-1468.
#'
#'   Svensson RJ, Jonsson EN (2022). Efficient and relevant stepwise covariate model building for
#'   pharmacometrics. CPT: Pharmacometrics & Systems Pharmacology 11:1210-1222.
#'
#'   Ribbing J, Jonsson EN (2004). Power, selection bias and predictive performance of the population
#'   pharmacokinetic covariate model. Journal of Pharmacokinetics and Pharmacodynamics 31:109-134.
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
#' # stepwise covariate modelling from the model without covariates
#' fit0 <- gcTMB(Height ~ DAS, data = FabaHeights25)
#' createmodel(fit0, method = "scm+", covariates = ~ trt)
#' \dontrun{
#' # a factorial design, the refits of each round in parallel
#' future::plan(future::multisession)
#' fitf <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype * Treatment * Soil,
#'               rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
#' createmodel(fitf, mechanistic = b1 + b2 ~ Genotype)
#' # the genotype as design, the soil and the irrigation as candidate covariates
#' fitg <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype,
#'               rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
#' createmodel(fitg, method = "scm+", covariates = b1 + b2 ~ Soil * Treatment)
#' future::plan(future::sequential)
#' }
#' @export
createmodel <- function(fit, method=c("drop", "scm", "scm+", "samba", "cossac"), criterion=c("p", "AIC", "BIC", "BICc"),
                        p.drop=0.05, mechanistic=NULL, covariates=NULL, exploratory=NULL, p.forward=NULL, p.backward=NULL,
                        maxsteps=Inf, progress=interactive(), trace=interactive(), ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "createmodel"))) return(eval.parent(cl))
  warnunused(match.call(expand.dots=FALSE)$..., "createmodel")
  method <- match.arg(method)
  if (method %in% c("samba", "cossac"))
    stop("method = \"", method, "\" is not implemented yet; the methods available are \"drop\", \"scm\" and \"scm+\".", call.=FALSE)
  if (!inherits(fit, "gcTMB")) stop("fit must be a gcTMB object, the result of gcTMB().", call.=FALSE)
  criterion <- match.arg(criterion)
  if (!is.numeric(maxsteps) || length(maxsteps) != 1 || is.na(maxsteps) || maxsteps < 0)
    stop("maxsteps must be a non-negative number.", call.=FALSE)
  if (isTRUE(fit$modified)) stop("the parameters of this model were set by update(), not estimated; createmodel() needs a fitted model.", call.=FALSE)
  env <- parent.frame()
  if (method != "drop"){
    if (criterion != "p") stop("method = \"", method, "\" selects by likelihood ratio tests; criterion is an argument of method = \"drop\".", call.=FALSE)
    if (!missing(p.drop)) stop("p.drop is an argument of method = \"drop\"; method = \"", method, "\" removes by p.backward.", call.=FALSE)
    return(createscm(fit, method, covariates, exploratory, mechanistic, p.forward, p.backward, maxsteps, progress, trace, env,
                     match.call()))
  }
  scmargs <- c("covariates", "exploratory", "p.forward", "p.backward")
  given <- scmargs[!vapply(list(covariates, exploratory, p.forward, p.backward), is.null, logical(1))]
  if (length(given) > 0)
    stop(paste(given, collapse=", "), if (length(given) == 1) " is an argument" else " are arguments",
         " of method = \"scm\" and \"scm+\", not of method = \"drop\".", call.=FALSE)
  if (!is.numeric(p.drop) || length(p.drop) != 1 || is.na(p.drop) || p.drop < 0 || p.drop >= 1)
    stop("p.drop must be a single number in [0, 1).", call.=FALSE)
  keep <- mechanisticterms(mechanistic, fit)
  startcheck(fit)

  b <- backwardelim(fit, function(n) !termkey(n) %in% keep, criterion, p.drop, "p.drop", maxsteps, progress, trace, env, "Round")
  stopwhy <- if (identical(b$code, "nothing")) "no term of fform can be dropped" else
    if (identical(b$code, "empty")) "no term left to drop (the others are mechanistic or contain them)" else b$stop
  path <- do.call(rbind, c(list(startrow(fit, list(Dropped="<start>"))), b$rows))
  rownames(path) <- NULL
  structure(list(fit=b$fit, path=path, drop1=b$tables, notes=b$notes, method=method, criterion=criterion,
                 p.drop=p.drop, mechanistic=mechanistic, stop=stopwhy, call=match.call()),
            class="gcTMBcreatemodel")
}

# the warning for a starting model that does not pass converged()
startcheck <- function(fit){
  if (!isTRUE(converged(fit)))
    warning("the starting model does not pass converged(): its log-likelihood may not be the maximum, and the tests against it are not reliable; refit it, e.g. with control = list(restart = TRUE).", call.=FALSE)
}

# the row of the path for the starting model, after the columns of first (a list)
startrow <- function(fit, first){
  ll <- logLik(fit)
  k <- attr(ll, "df")
  n <- nobs(fit)
  L <- as.numeric(ll)
  data.frame(first, Df=NA_real_, LR=NA_real_, "Pr(>LR)"=NA_real_, logLik=L, AIC=-2*L + 2*k, BIC=-2*L + log(n)*k,
             BICc=-2*L + bicpenalty(fit, k, n), fform=fformcompact(fit$fform), check.names=FALSE, stringsAsFactors=FALSE)
}

# backward elimination from the fit current by drop1(): in each round, the terms that drop1 can remove
# and for which allowed(names) is TRUE are refitted without, and one is dropped by criterion (with
# "p", the largest p-value above p.drop, whose name in messages is pname), until none is or maxsteps
# terms are dropped. label names the rounds in the messages and notes. A list with fit, the final
# model; rows, the rows of the path (column Dropped); tables, the drop1 tables; notes; stop, why it
# stopped, or code "nothing" (no term in fform can be dropped at all) or "empty" (none allowed)
backwardelim <- function(current, allowed, criterion, p.drop, pname, maxsteps, progress, trace, env, label){
  rows <- list()
  tables <- list()
  notes <- list()
  stopwhy <- NULL
  code <- NULL
  round <- 0
  repeat {
    all <- names(drop1candidates(current))
    cands <- all[allowed(all)]
    if (length(cands) == 0){
      code <- if (round == 0 && length(all) == 0) "nothing" else "empty"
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
      notes[[paste(tolower(label), round)]] <- bad
      if (trace) message(label, " ", round, ": not considered (refit failed or did not converge): ", paste(bad, collapse=", "))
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
      stopwhy <- if (!any(ok)) paste("no refit of the last", tolower(label), "converged") else if (criterion == "p")
        paste("all p-values are at most", pname, "=", p.drop) else paste("no removal lowers", criterion)
      if (trace) message(label, " ", round, ": nothing dropped (", stopwhy, ").")
      break
    }
    term <- tl[sel]
    current <- fits[[term]]
    rows[[length(rows) + 1]] <- data.frame(Dropped=term, Df=d$Df[sel + 1], LR=d$LR[sel + 1], "Pr(>LR)"=d[["Pr(>LR)"]][sel + 1],
                                           logLik=d$logLik[sel + 1], AIC=d$AIC[sel + 1], BIC=d$BIC[sel + 1], BICc=d$BICc[sel + 1],
                                           fform=attr(d, "fforms")[[term]], check.names=FALSE, stringsAsFactors=FALSE)
    if (trace) message(label, " ", round, ": dropped ", term, if (criterion == "p") paste0(" (p = ", format.pval(d[["Pr(>LR)"]][sel + 1], digits=3), ")")
                       else paste0(" (", criterion, " ", format(d[[criterion]][sel + 1], digits=6), ")"))
  }
  list(fit=current, rows=rows, tables=tables, notes=notes, stop=stopwhy, code=code)
}

# stepwise covariate modelling, method "scm" or "scm+" of createmodel: forward inclusion of the
# relations of covariates (exploratory ones after the others), with adaptive scope reduction for
# "scm+", then backward elimination of the relations of covariates in the model
createscm <- function(fit, method, covariates, exploratory, mechanistic, p.forward, p.backward, maxsteps, progress, trace, env, call){
  plus <- method == "scm+"
  if (is.null(p.forward)) p.forward <- 0.01
  if (is.null(p.backward)) p.backward <- 0.001
  for (a in c("p.forward", "p.backward")){
    v <- get(a)
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v <= 0 || v >= 1)
      stop(a, " must be a single number in (0, 1).", call.=FALSE)
  }
  if (is.null(covariates))
    stop("method = \"", method, "\" needs the candidate relations in covariates, e.g. covariates = ~ Soil + Treatment.", call.=FALSE)
  cov <- relationkeys(covariates, fit, "covariates")
  if (length(cov) == 0) stop("covariates gives no candidate relation.", call.=FALSE)
  expl <- relationkeys(exploratory, fit, "exploratory")
  bad <- setdiff(names(expl), names(cov))
  if (length(bad) > 0) stop("the exploratory relations ", paste(expl[bad], collapse=", "), " are not among covariates.", call.=FALSE)
  mech <- mechanisticterms(mechanistic, fit)
  # the covariates must be in the data of the fit
  data <- tryCatch(eval(stats::getCall(fit)$data, env), error=function(e) NULL)
  if (is.data.frame(data)){
    vars <- unique(unlist(lapply(sub("^b[1-5]: ", "", cov), function(l) all.vars(str2lang(l)))))
    miss <- setdiff(vars, names(data))
    if (length(miss) > 0) stop("the covariates ", paste(miss, collapse=", "), " are not in the data of the fit.", call.=FALSE)
  }
  start <- fformkeys(fit)
  never <- names(cov)[!vapply(names(cov), function(k) all(subterms(k) %in% c(start, names(cov))), logical(1))]
  if (length(never) > 0)
    warning("these interactions can never enter, as a term they contain is neither in fform nor among covariates: ",
            paste(cov[never], collapse=", "), ".", call.=FALSE)
  startcheck(fit)

  current <- fit
  rows <- list(startrow(fit, list(Step="<start>", Term="")))
  steps <- list()
  notes <- list()
  stopwhy <- character()
  structural <- setdiff(names(cov), names(expl))
  stages <- list(structural=structural, exploratory=names(expl))
  stages <- stages[vapply(stages, length, integer(1)) > 0]
  fstep <- 0
  added <- 0
  for (sname in names(stages)){
    stage <- stages[[sname]]
    setaside <- character()
    # the candidates already tried against the current model, whose tests are known
    tested <- character()
    retest <- FALSE
    why <- NULL
    repeat {
      cur <- fformkeys(current)
      pool <- stage[!stage %in% cur & vapply(stage, function(k) all(subterms(k) %in% cur), logical(1))]
      scope <- if (plus && !retest) setdiff(pool, setaside) else setdiff(pool, tested)
      if (length(scope) == 0){
        if (plus && !retest && length(setdiff(pool, tested)) > 0){
          retest <- TRUE
          next
        }
        why <- "no candidate left"
        break
      }
      if (added >= maxsteps){
        why <- paste("maxsteps =", maxsteps, "reached")
        break
      }
      fstep <- fstep + 1
      tab <- addtable(current, cov[scope], env, progress)
      attr(tab, "retest") <- retest
      steps[[paste("forward", fstep)]] <- tab
      tl <- rownames(tab)[-1]
      fits <- attr(tab, "fits")
      p <- tab[["Pr(>LR)"]][-1]
      ok <- tab$converged[-1] == "yes" & is.finite(p)
      if (any(tab$converged[-1] != "yes")){
        nb <- tl[tab$converged[-1] != "yes"]
        notes[[paste("forward step", fstep)]] <- nb
        if (trace) message("Forward step ", fstep, ": not considered (refit failed or did not converge): ", paste(nb, collapse=", "))
      }
      # SCM+: the candidates not significant in this step are set aside for the next ones
      if (plus) setaside <- union(setaside, scope[ok & p >= p.forward])
      sel <- NA_integer_
      if (any(ok)){
        i <- which(ok)[which.min(p[ok])]
        if (p[i] < p.forward) sel <- i
      }
      if (is.na(sel)){
        tested <- union(tested, scope)
        if (plus && !retest && length(setdiff(pool, tested)) > 0){
          if (trace) message("Forward step ", fstep, ": nothing added; the candidates set aside are tried again.")
          retest <- TRUE
          next
        }
        why <- if (!any(ok)) "no refit of the last forward step converged" else paste("no p-value below p.forward =", p.forward)
        if (trace) message("Forward step ", fstep, ": nothing added (", why, ").")
        break
      }
      term <- tl[sel]
      setaside <- setdiff(setaside, scope[sel])
      current <- fits[[term]]
      added <- added + 1
      rows[[length(rows) + 1]] <- data.frame(Step=if (retest) "retest" else "forward", Term=term, Df=tab$Df[sel + 1], LR=tab$LR[sel + 1],
                                             "Pr(>LR)"=p[sel], logLik=tab$logLik[sel + 1], AIC=tab$AIC[sel + 1], BIC=tab$BIC[sel + 1],
                                             BICc=tab$BICc[sel + 1], fform=attr(tab, "fforms")[[term]], check.names=FALSE, stringsAsFactors=FALSE)
      if (trace) message("Forward step ", fstep, ": added ", term, " (p = ", format.pval(p[sel], digits=3), ")",
                         if (plus && length(setaside) > 0) paste0("; set aside: ", length(setaside)))
      retest <- FALSE
      tested <- character()
    }
    stopwhy[[if (length(stages) > 1) paste0("forward (", sname, ")") else "forward"]] <- why
  }

  # backward elimination of the candidate relations in the model, mechanistic ones excepted
  removable <- setdiff(names(cov), mech)
  b <- backwardelim(current, function(n) termkey(n) %in% removable, "p", p.backward, "p.backward", Inf, progress, trace, env, "Backward step")
  stopwhy[["backward"]] <- if (!is.null(b$code)) "no candidate relation in the model can be removed" else b$stop
  for (r in b$rows){
    rows[[length(rows) + 1]] <- data.frame(Step="backward", Term=r$Dropped, r[-1], check.names=FALSE, stringsAsFactors=FALSE)
  }
  names(b$tables) <- if (length(b$tables) > 0) paste("backward", seq_along(b$tables))
  path <- do.call(rbind, rows)
  rownames(path) <- NULL
  structure(list(fit=b$fit, path=path, steps=c(steps, b$tables), notes=c(notes, b$notes), method=method, criterion="p",
                 p.forward=p.forward, p.backward=p.backward, mechanistic=mechanistic, covariates=unname(cov),
                 exploratory=unname(expl), stop=stopwhy, call=call),
            class="gcTMBcreatemodel")
}

# the table of a forward step of SCM: the fit object refitted with each relation of add (named
# "bp: term") added, with the columns of drop1 for the added term (Df and LR of the larger model
# against object), and the refits in the attribute "fits", their fform in short in "fforms"
addtable <- function(object, add, env, progress){
  rhs <- object$fform
  nrhs <- lapply(add, function(a){
    p <- as.integer(substr(a, 2, 2))
    tt <- terms(rhs[[p]])
    new <- stats::reformulate(c(attr(tt, "term.labels"), sub("^b[1-5]: ", "", a)), intercept=attr(tt, "intercept") == 1)
    environment(new) <- environment(rhs[[p]])
    nr <- rhs
    nr[[p]] <- new
    nr
  })
  names(nrhs) <- add
  fits <- refitfforms(object, lapply(nrhs, fformcall), env, progress)
  ll0 <- logLik(object)
  k0 <- attr(ll0, "df")
  rows <- list(drop1row(object, ll0, k0))
  conv <- if (isTRUE(converged(object))) "yes" else "no"
  reasons <- list()
  for (i in seq_along(fits)){
    f <- fits[[i]]
    if (!inherits(f, "gcTMB")){
      rows[[i + 1]] <- c(Df=NA, logLik=NA, AIC=NA, BIC=NA, BICc=NA, LR=NA, p=NA)
      conv <- c(conv, "no")
      reasons[[add[i]]] <- f
      next
    }
    r <- drop1row(f, ll0, k0)
    # the larger model against object: the signs of drop1 turned
    df <- attr(logLik(f), "df") - k0
    lr <- 2*(r[["logLik"]] - as.numeric(ll0))
    r[["Df"]] <- if (df > 0) df else NA
    r[["LR"]] <- if (df > 0) lr else NA
    r[["p"]] <- if (df > 0) pchisq(max(lr, 0), df, lower.tail=FALSE) else NA
    rows[[i + 1]] <- r
    cv <- converged(f)
    conv <- c(conv, if (isTRUE(cv)) "yes" else "no")
    if (!isTRUE(cv)) reasons[[add[i]]] <- attr(cv, "reasons")
  }
  m <- do.call(rbind, rows)
  tab <- data.frame(Df=m[, "Df"], logLik=m[, "logLik"], AIC=m[, "AIC"], BIC=m[, "BIC"], BICc=m[, "BICc"],
                    LR=m[, "LR"], "Pr(>LR)"=m[, "p"], converged=conv, row.names=c("<none>", add), check.names=FALSE)
  structure(tab, fits=fits, reasons=reasons, fforms=vapply(nrhs, fformcompact, character(1)))
}

# the candidate relations of a formula or list of formulas as covariates of createmodel (~ terms for
# every estimated parameter, b1 + b2 ~ terms for those named): a character vector "bp: term" named by
# termkey; what names the argument in errors
relationkeys <- function(spec, fit, what){
  if (is.null(spec)) return(character())
  if (inherits(spec, "formula")) spec <- list(spec)
  if (!is.list(spec) || !all(vapply(spec, inherits, logical(1), "formula")))
    stop(what, " must be a formula or a list of formulas, e.g. ~ Soil + Treatment or list(b1 ~ Soil, b2 ~ Treatment).", call.=FALSE)
  est <- paste0("b", estimatedparams(fit))
  out <- character()
  for (f in spec){
    if (length(f) == 3){
      ps <- all.vars(f[[2]])
      if (length(ps) == 0 || !all(ps %in% paste0("b", 1:5)))
        stop("the left-hand side of a formula of ", what, " must name parameters b1-b5, e.g. b1 + b2 ~ Soil.", call.=FALSE)
      fx <- setdiff(ps, est)
      if (length(fx) > 0)
        stop("the parameters ", paste(fx, collapse=", "), " in ", what, " are fixed (or not used by the model) and cannot take covariates.", call.=FALSE)
      rhs <- f[[3]]
    } else {
      ps <- est
      rhs <- f[[2]]
    }
    labs <- attr(terms(stats::as.formula(call("~", rhs))), "term.labels")
    for (p in ps) for (lab in labs){
      s <- paste0(p, ": ", lab)
      out[termkey(s)] <- s
    }
  }
  out
}

# the parameters (1-5) with estimated coefficients
estimatedparams <- function(fit){
  npi <- rep(1:5, vapply(fit$Xs, ncol, integer(1)))
  which(vapply(1:5, function(p) any(!fit$fix[npi == p]), logical(1)))
}

# the terms of fform of a fit as keys "bp: sorted:variables" (see termkey)
fformkeys <- function(fit){
  out <- character()
  for (p in 1:5){
    labs <- attr(terms(fit$fform[[p]]), "term.labels")
    if (length(labs) > 0) out <- c(out, termkey(paste0("b", p, ": ", labs)))
  }
  out
}

# the keys of the terms contained in the term with key k (its proper subsets of variables), e.g.
# "b1: A" and "b1: B" for "b1: A:B"; none for a main effect
subterms <- function(k){
  p <- sub(": .*$", "", k)
  v <- strsplit(sub("^b[1-5]: ", "", k), ":", fixed=TRUE)[[1]]
  if (length(v) < 2) return(character())
  unlist(lapply(seq_len(length(v) - 1), function(m) apply(utils::combn(v, m), 2, function(s) paste0(p, ": ", paste(sort(s), collapse=":")))))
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
  scm <- x$method %in% c("scm", "scm+")
  if (scm){
    cat("Model building by createmodel(), method = \"", x$method, "\": stepwise covariate modelling",
        if (x$method == "scm+") " (SCM+, with adaptive scope reduction)", "\n", sep="")
    cat("Forward inclusion at p < ", x$p.forward, ", backward elimination at p > ", x$p.backward,
        " (likelihood ratio tests)\n", sep="")
    ex <- x$exploratory
    st <- setdiff(x$covariates, ex)
    # wrapped between the relations, not within them
    wrap <- function(head, r) cat(gsub("\001", " ", strwrap(paste0(head, paste(gsub(" ", "\001", r), collapse=", ")), exdent=2), fixed=TRUE), sep="\n")
    wrap(paste0("Candidate relations", if (length(ex) > 0) " (structural)", ": "), st)
    if (length(ex) > 0) wrap("Exploratory, searched after them: ", ex)
  } else {
    cat("Model building by createmodel(), method = \"", x$method, "\": backward elimination\n", sep="")
    cat(if (x$criterion == "p") paste0("Dropping the term with the largest likelihood ratio p-value above ", x$p.drop)
        else paste0("Dropping the term whose removal lowers ", x$criterion, " the most"), "\n", sep="")
  }
  if (length(x$mechanistic) > 0){
    m <- if (inherits(x$mechanistic, "formula")) list(x$mechanistic) else x$mechanistic
    cat("Mechanistic terms, never ", if (scm) "removed" else "dropped", ": ", paste(vapply(m, deparse1, character(1)), collapse=", "), "\n", sep="")
  }
  cat("\nPath:\n")
  p <- x$path
  out <- if (scm) data.frame(Step=p$Step, Term=p$Term, check.names=FALSE) else data.frame(Dropped=p$Dropped, check.names=FALSE)
  out$Df <- ifelse(is.na(p$Df), "", format(p$Df))
  out$LR <- ifelse(is.na(p$LR), "", formatC(p$LR, format="f", digits=3))
  s <- format.pval(p[["Pr(>LR)"]], digits=max(1L, digits - 3L), eps=.Machine$double.eps)
  out[["Pr(>LR)"]] <- ifelse(is.na(p[["Pr(>LR)"]]), "", s)
  for (nm in c("logLik", "AIC", "BIC", "BICc")) out[[nm]] <- format(p[[nm]], digits=digits)
  print(out, right=TRUE, row.names=FALSE)
  cat("\nThe model after each step, fform:\n")
  lab <- if (scm) ifelse(p$Step == "<start>", "<start>", paste(ifelse(p$Step == "backward", "-", "+"), p$Term)) else p$Dropped
  w <- max(nchar(lab))
  cat(paste0("  ", formatC(lab, width=-w), "  ", p$fform, "\n"), sep="")
  if (length(x$notes) > 0){
    cat("\nNot considered, as their refit failed or did not converge:\n")
    cat(paste0("  ", names(x$notes), ": ", vapply(x$notes, paste, character(1), collapse=", "), "\n"), sep="")
  }
  if (scm){
    cat("\nStopped:\n")
    cat(paste0("  ", names(x$stop), ": ", unlist(x$stop), ".\n"), sep="")
  } else cat("\nStopped: ", x$stop, ".\n", sep="")
  cat("Final model: fform = ", p$fform[nrow(p)], " (in $fit).\n", sep="")
  cat(strwrap("Tests and intervals of the final model are optimistic, as its terms were selected on the same data."), sep="\n")
  invisible(x)
}
