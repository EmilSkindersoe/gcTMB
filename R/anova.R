#' Likelihood ratio tests for gcTMB models
#'
#' Compares two or more models fitted to the same data by likelihood ratio tests, e.g. a model with
#' and without covariates in \code{fform}, with and without random effects, or a poisson and a
#' negative binomial model. The test assumes nested models; the growth models (logistic, gompertz, hill,
#' weibull) are not nested, and are better compared by their AIC.
#'
#' The models are ordered by their number of parameters, and each model is compared with the
#' previous one: the likelihood ratio statistic is twice the difference of their log-likelihoods
#' (the Laplace approximation of the marginal log-likelihoods for models with random effects), with
#' the difference in the number of parameters as degrees of freedom. The test assumes that the
#' smaller model is nested in the larger one, which is not checked, except that models that differ in
#' \code{b1type} (see \code{\link{gcTMB}}) give a warning: with b1 the asymptote in one model and the
#' maximum growth rate in the other, the covariates and random effects of b1 act on different scales,
#' so that neither model is generally a special case of the other. For parameters on the boundary
#' of their range under the smaller model, e.g. a standard deviation of random effects of zero, or an
#' infinite size of the negative binomial for the poisson model, the chi-square distribution is
#' conservative: the p-value is approximately twice the correct value for a single standard
#' deviation.
#'
#' The tests are those of \code{anova} of nlme for models fitted with \code{method="ML"}, in the
#' layout of \code{anova} of lme4; as gcTMB fits by maximum likelihood, models with different fixed
#' effects can be compared (REML fits of nlme cannot).
#'
#' For gaussian and lognormal (on the log scale) models without random effects, \code{test="F"} gives F-tests, as nls does for
#' continuous responses: the reduction of the (weighted) residual sum of squares per additional
#' parameter, divided by the residual mean square of the largest model, with n - p residual degrees
#' of freedom for n observations with positive weights and p coefficients b1-b5. The F-test is exact for linear models and accounts for the
#' estimation of the residual variance, which the likelihood ratio test does not, so it is usually
#' preferable for small experiments.
#'
#' \code{test="boot"} gives parametric bootstrap likelihood ratio tests, as \code{PBmodcomp} of the
#' package pbkrtest: for each comparison, \code{nsim} responses are simulated from the smaller model,
#' with new random effects, both models are fitted to each of them, and the p-value \code{Pr(boot)} is
#' the proportion of the simulated likelihood ratio statistics at least as large as the observed one,
#' (1 + #\{LR* >= LR\}) / (1 + nsim). It does not rely on the chi-square distribution, which is only
#' approximate in small samples, for parameters on the boundary (standard deviations of random effects
#' of zero, the poisson model within the negative binomial), and for parameters that are not
#' identified under the smaller model (e.g. the correlation of random effects whose standard
#' deviation is zero under the smaller model). The chi-square p-value is shown for comparison. Each model is fitted
#' twice to each simulated response, starting at its estimates and at the starting values of
#' \code{\link{gcTMB}}, and the better fit is used; simulations without a finite log-likelihood of
#' both models are left out.
#'
#' @param object A gcTMB object, the result of \code{\link{gcTMB}}.
#' @param ... Further gcTMB objects, fitted to the same data.
#' @param test Character string. "LR" (default) for likelihood ratio tests, "F" for F-tests of gaussian or lognormal models
#'   without random effects, or "boot" for parametric bootstrap likelihood ratio tests. "Chisq", the name in
#'   earlier versions and in \code{stats::anova}, is accepted for "LR".
#' @param nsim Integer. Number of simulations for \code{test="boot"}; the refits run in parallel after \code{future::plan(future::multisession)}, see \link{gcTMB_parallel}
#' @param seed Integer or NULL. Seed for the random number generator, for \code{test="boot"}; NULL (default) sets no seed: the draws continue from the current state of the random number generator
#' @param progress Logical. Show a progress bar for \code{test="boot"}
#' @param ncores Whole number or NULL. The number of background workers for the bootstrap fits of
#'   \code{test="boot"}: 1 runs them one after another without asking, NULL (default) leaves it to the
#'   plan of future, the option \code{gcTMB.parallel} or the question; see \link{gcTMB_parallel}.
#'
#' @examples
#' FabaHeights25$trt <- factor(FabaHeights25$Treatment)
#' fit0 <- gcTMB(Height ~ DAS, data=FabaHeights25)
#' fit1 <- gcTMB(Height ~ DAS, fform=b1 ~ trt, data=FabaHeights25)
#' anova(fit0, fit1)
#' anova(fit0, fit1, test="F")
#' # random effects of the plants
#' fit2 <- gcTMB(Height ~ DAS, fform=b1 ~ trt, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
#' anova(fit1, fit2)
#'
#' @return a data frame of class anova with the number of parameters (npar), AIC, BIC, log-likelihood
#'   and deviance (minus twice the log-likelihood) of each model, and the likelihood ratio statistic
#'   (LR), its degrees of freedom (Df) and p-value (Pr(>LR)) for the comparison with the
#'   previous model. For \code{test="F"}, the residual degrees of freedom (Res.Df) and residual sum of
#'   squares (RSS) instead of the deviance, and the F statistic (F) and its p-value (Pr(>F)). For
#'   \code{test="boot"}, additionally the bootstrap p-value (Pr(boot)), with the simulated likelihood ratio
#'   statistics of each comparison in the attribute \code{"boot"}. For the likelihood ratio tests, the
#'   heading notes when a model has random effects with fewer than 10 groups, or, without random
#'   effects, fewer than 10 observations per parameter: the chi-square p-values are then asymptotic
#'   approximations that can be too liberal, and \code{test="boot"} is more reliable.
#' @export
anova.gcTMB <- function(object, ..., test=c("LR", "F", "boot"), nsim=1000, seed=NULL, progress=TRUE, ncores=NULL){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "anova"))) return(eval.parent(cl))
  if (identical(test, "Chisq")) test <- "LR"
  test <- match.arg(test)
  nsimunused(match.call(), "test", test)
  # the workers of the call (ncores), restored at its end
  restoreplan <- usencores(ncores)
  on.exit(restoreplan(), add=TRUE)
  fits <- c(list(object), list(...))
  if (!all(vapply(fits, inherits, logical(1), "gcTMB"))) stop("all arguments must be gcTMB objects.")
  if (length(fits) < 2) stop("anova needs at least two models fitted to the same data, e.g. anova(fit0, fit1).")
  mc <- as.list(match.call())[-1]
  nm <- vapply(mc[!(names(mc) %in% c("test", "nsim", "seed", "progress", "ncores"))], deparse1, character(1))

  # the same observations, trials and weights
  dat <- lapply(fits, function(f) f$obj$env$data[c("y", "bn", "w")])
  if (!all(vapply(dat[-1], identical, logical(1), dat[[1]]))) stop("the models are not all fitted to the same data.")
  # b1 the asymptote in some models and the maximum growth rate in others: the covariates and random
  # effects of b1 then act on different scales, so that the models are generally not nested
  rate <- vapply(fits, fitrate, logical(1))
  if (length(unique(rate)) > 1)
    warning("the models differ in b1type (b1 the asymptote in ", paste(nm[!rate], collapse=", "),
            ", the maximum growth rate in ", paste(nm[rate], collapse=", "),
            "), so they are generally not nested and the likelihood ratio tests do not hold; compare models with the same b1type, e.g. by refit(fit, b1type = \"rate\"), or the models by their AIC.", call.=FALSE)

  ll <- lapply(fits, logLik)
  np <- vapply(ll, function(l) attr(l, "df"), numeric(1))
  ord <- order(np)
  ll <- vapply(ll, as.numeric, numeric(1))[ord]
  np <- np[ord]
  chisq <- c(NA, 2*diff(ll))
  df <- c(NA, diff(np))
  if (any(chisq < -1e-6, na.rm=TRUE)) warning("a model with more parameters has a lower log-likelihood; check the convergence of the fits.", call.=FALSE)
  ic <- data.frame(npar=np, AIC=vapply(fits[ord], AIC, numeric(1)), BIC=vapply(fits[ord], BIC, numeric(1)), logLik=ll)

  if (test == "F"){
    fam <- unique(vapply(fits, function(f) f$family, character(1)))
    if (length(fam) != 1 || !(fam %in% c("gaussian", "lognormal")) || any(vapply(fits, function(f) length(f$reterms) > 0 || !is.null(f$correlation) || !is.null(f$variance), logical(1)))){
      stop("F-tests are only available for gaussian or lognormal models without random effects, without autocorrelation and without a variance function; use test=\"LR\".")
    }
    # weighted residual sums of squares (of log(y) for lognormal), residual degrees of freedom without the residual sd
    rss <- vapply(fits[ord], function(f){
      r <- if (fam == "lognormal") log(f$obj$env$data$y) - log(predict(f)) else residuals(f, type="response")
      sum(f$obj$env$data$w * r^2)
    }, numeric(1))
    # observations with positive weights, as in the residual degrees of freedom of the fit
    rdf <- sum(object$obj$env$data$w > 0) - (np - 1)
    k <- length(fits)
    fval <- c(NA, -diff(rss)/df[-1] / (rss[k]/rdf[k]))
    tab <- data.frame(ic, Res.Df=rdf, RSS=rss, F=fval, Df=df,
                      "Pr(>F)"=ifelse(!is.na(df) & df > 0, pf(pmax(fval, 0), df, rdf[k], lower.tail=FALSE), NA),
                      row.names=nm[ord], check.names=FALSE)
    return(structure(tab, heading="F-tests of gcTMB models\n", class=c("anova", "data.frame")))
  }

  pval <- ifelse(!is.na(df) & df > 0, pchisq(pmax(chisq, 0), df, lower.tail=FALSE), NA)
  tab <- data.frame(ic, deviance=-2*ll, LR=chisq, Df=df, "Pr(>LR)"=pval,
                    row.names=nm[ord], check.names=FALSE)
  if (test == "boot"){
    boot <- anovaboot(fits[ord], chisq, df, nsim, seed, progress)
    tab[["Pr(boot)"]] <- vapply(boot, function(b) if (is.null(b)) NA else b$p, numeric(1))
    nok <- vapply(boot[-1], function(b) if (is.null(b)) NA else sum(!is.na(b$lr)), numeric(1))
    heading <- paste("Parametric bootstrap likelihood ratio tests of gcTMB models\n",
                     "Simulations from the smaller model: ", nsim,
                     if (any(nok < nsim, na.rm=TRUE)) paste(", with finite fits:", paste(nok[!is.na(nok)], collapse=", ")),
                     "\n", sep="")
    lrs <- lapply(boot[-1], function(b) b$lr)
    names(lrs) <- paste(nm[ord][-length(ord)], nm[ord][-1], sep=" vs ")
    return(structure(tab, heading=heading, boot=lrs, class=c("anova", "data.frame")))
  }
  note <- unique(unlist(lapply(fits[ord], smallsamplenote, what="the p-values of the likelihood ratio tests are",
                               boot="anova(test = \"boot\")")))
  structure(tab, heading=c("Likelihood ratio tests of gcTMB models\n", if (length(note) > 0) paste(strwrap(note[1]), collapse="\n")),
            class=c("anova", "data.frame"))
}

# a note on asymptotic tests (Wald z tests, likelihood ratio tests) with few data: random effects with
# fewer than 10 groups, or, without random effects and without small-sample inference (t tests), fewer
# than 10 observations per parameter; NULL otherwise. what: the tests, e.g. "the z tests are"; boot:
# the bootstrap alternatives
smallsamplenote <- function(object, what, boot){
  ng <- vapply(object$reterms, function(tm) length(tm$levels), numeric(1))
  names(ng) <- vapply(object$reterms, function(tm) tm$group, character(1))
  ng <- ng[!duplicated(names(ng))]
  few <- ng[ng < 10]
  if (length(few) > 0)
    return(paste("Few groups (", paste(names(few), few, collapse=", "), "): ", what,
                 " asymptotic and can be too liberal; the parametric bootstrap is more reliable: ", boot, ".", sep=""))
  if (length(object$reterms) == 0 && is.null(waldrdf(object))){
    n <- nobs(object)
    p <- attr(logLik(object), "df")
    if (is.finite(n) && is.finite(p) && p > 0 && n/p < 10)
      return(paste("Few observations per parameter (", n, " for ", p, "): ", what,
                   " asymptotic and can be too liberal; the parametric bootstrap is more reliable: ", boot, ".", sep=""))
  }
  NULL
}

# parametric bootstrap of the likelihood ratio statistics chisq of the models fits (ordered by their
# number of parameters, df the differences): for each comparison with the previous model, responses
# simulated from the smaller model and both models fitted to them; a list with the simulated
# statistics (lr) and the p-value (p) for each model, NULL for the first one and without df
anovaboot <- function(fits, chisq, df, nsim, seed, progress){
  if (!is.null(seed)) set.seed(seed)
  specs <- lapply(fits, refitspec)
  # after an interrupt, the later comparisons are not started
  stopped <- FALSE
  c(list(NULL), lapply(seq_along(fits)[-1], function(i){
    if (is.na(df[i]) || df[i] <= 0 || stopped) return(NULL)
    sims <- simulate(fits[[i - 1]], nsim=nsim)
    r <- gcapply(as.list(sims), anovajob, small=specs[[i - 1]], large=specs[[i]], progress=progress,
                 what="bootstrap fits", partial=TRUE, ref=pairsecs(fits[[i - 1]], fits[[i]]), failed=function(v) is.na(v[1]))
    if (!is.null(attr(r, "done"))){
      r <- r[attr(r, "done")]
      stopped <<- TRUE
    }
    lr <- vapply(r, function(v) as.numeric(v)[1], numeric(1))
    # the larger model cannot fit worse: negative values are optimisation tolerance
    lr <- pmax(lr, 0)
    ok <- !is.na(lr)
    list(lr=unname(lr), p=(1 + sum(lr[ok] >= chisq[i] - 1e-8)) / (1 + sum(ok)))
  }))
}

# the expected seconds of a job of anovajob or drop1bootjob: each refits both models, from the
# estimates and from new starting values (see refitnll); NULL without the runtime of a fit
pairsecs <- function(small, large){
  s <- c(fitsecs(small), fitsecs(large))
  if (length(s) == 2) 2*sum(s) else NULL
}

# likelihood ratio statistic of the models of the specs small and large (see refitspec) for the
# response y simulated from the small model
anovajob <- function(y, small, large){
  2*(refitnll(small, y) - refitnll(large, y))
}
