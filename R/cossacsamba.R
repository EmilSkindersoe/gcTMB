# createmodel(), methods "cossac" (Ayral et al. 2021) and "samba" (Prague & Lavielle 2022): covariate
# model building from the random effects drawn from their conditional distribution given the data

# ---- shared by COSSAC and SAMBA ----

# a message of verbose, wrapped to the width of the console
vmessage <- function(...) message(paste(strwrap(paste0(...), exdent=2), collapse="\n"))

# why a refit f (a gcTMB object, or the error message of a failed refit) is not used: the error, or the
# reasons of converged(), shortened
failtext <- function(f){
  txt <- if (!inherits(f, "gcTMB")) paste("failed:", paste(as.character(f), collapse=" ")) else {
    r <- tryCatch(attr(converged(f), "reasons"), error=function(e) conditionMessage(e))
    paste("did not converge:", if (length(r) > 0) paste(r, collapse="; ") else "see converged()")
  }
  txt <- gsub("[[:space:]]+", " ", txt)
  if (nchar(txt) > 160) paste0(substr(txt, 1, 157), "...") else txt
}

# the outcome of a refit f for verbose: its criterion crit (e.g. "BICc"), or why it is not used
fitoutcome <- function(f, crit="BICc") if (fitok(f)) paste(crit, format(fitcriteria(f)[[crit]], digits=6)) else failtext(f)

# the random effects of fit drawn nsamples times from the Laplace approximation of their conditional
# distribution given the data at the estimates (normal, with the conditional modes as the mean and the
# Hessian of the negative log-likelihood in the random effects as the precision, as conddraw), and
# averaged: a vector in the order of u
condmeansample <- function(fit, nsamples){
  obj <- fit$obj
  r <- obj$env$random
  if (!is.finite(suppressWarnings(obj$fn(fit$opt$par))))
    stop("the model cannot be evaluated at its estimates, so its random effects cannot be drawn.", call.=FALSE)
  lp <- obj$env$last.par
  R <- chol(as.matrix(obj$env$spHess(lp, random=TRUE)))
  z <- matrix(stats::rnorm(length(r)*nsamples), nrow=length(r))
  lp[r] + rowMeans(backsolve(R, z))
}

# the parameters with a random intercept, as a list named "b1"-"b5": for each, the random effect term t
# (of several, the one with the most levels), the positions idx of its random effects in u, and the
# levels and grouping factor of the term
reparams <- function(fit){
  tms <- fit$reterms
  offs <- cumsum(c(0, vapply(tms, function(tm) length(tm$levels)*length(tm$pars), numeric(1))))
  out <- list()
  for (p in estimatedparams(fit)){
    best <- NULL
    for (t in seq_along(tms)){
      tm <- tms[[t]]
      k <- which(tm$pars == p & tm$cnms[tm$zcol] == "(Intercept)")
      if (length(k) == 0) next
      nl <- length(tm$levels)
      if (is.null(best) || nl > length(best$levels))
        best <- list(t=t, idx=offs[t] + (k[1] - 1)*nl + seq_len(nl), levels=tm$levels, group=tm$group)
    }
    if (!is.null(best)) out[[paste0("b", p)]] <- best
  }
  out
}

# the variables vars of the data of fit at the levels of random effect term t: the value of each level,
# the mean (numeric variables) or the most frequent value (others) where it varies within a level; the
# attribute "varying" names the variables that vary within a level
groupdata <- function(fit, t, levels, vars){
  d <- fit$data
  g <- factor(obsgroups(fit, t), levels=levels)
  varying <- character()
  out <- lapply(vars, function(v){
    x <- d[[v]]
    s <- split(x, g)
    if (any(vapply(s, function(z) length(unique(z[!is.na(z)])) > 1, logical(1)))) varying <<- c(varying, v)
    if (is.numeric(x)) return(vapply(s, function(z) mean(z, na.rm=TRUE), numeric(1)))
    lev <- if (is.factor(x)) levels(x) else sort(unique(as.character(x)))
    factor(vapply(s, function(z) lev[which.max(table(factor(as.character(z), levels=lev)))], character(1)), levels=lev)
  })
  names(out) <- vars
  structure(data.frame(out, check.names=FALSE, row.names=NULL), varying=varying)
}

# the linear predictor of parameter p of the observations of fit without random effects
fixedeta <- function(fit, p){
  npi <- rep(1:5, vapply(fit$Xs, ncol, integer(1)))
  b <- fit$start
  b[!fit$fix] <- fit$estimates[seq_len(sum(!fit$fix))]
  as.vector(as.matrix(fit$Xs[[p]]) %*% b[npi == p])
}

# for each parameter of rp (see reparams), a data frame with a row for each level of its term: the
# variables vars, .eta, the random effects of the level drawn nsamples times from their conditional
# distribution and averaged, and .psi, the individual parameter on the scale of its link (the mean
# linear predictor of the level without random effects, plus .eta)
paramdata <- function(fit, rp, vars, nsamples, u=NULL){
  if (is.null(u)) u <- condmeansample(fit, nsamples)
  out <- lapply(names(rp), function(pn){
    r <- rp[[pn]]
    d <- groupdata(fit, r$t, r$levels, vars)
    g <- factor(obsgroups(fit, r$t), levels=r$levels)
    fe <- as.vector(tapply(fixedeta(fit, as.integer(substr(pn, 2, 2))), g, mean))
    d$.eta <- u[r$idx]
    d$.psi <- fe + u[r$idx]
    d
  })
  names(out) <- names(rp)
  out
}

# the p-value of the F test of the terms add in the linear model of the column y of d on the terms
# base and add, against the model on base alone (NA if add brings no coefficient)
lmftest <- function(d, y, base, add){
  m0 <- stats::lm(stats::reformulate(if (length(base) > 0) base else "1", response=y), data=d)
  m1 <- stats::lm(stats::reformulate(c(base, add), response=y), data=d)
  if (m1$rank <= m0$rank) return(NA_real_)
  p <- stats::anova(m0, m1)[["Pr(>F)"]][2]
  if (is.null(p) || !is.finite(p)) NA_real_ else p
}

# the label of the relation with key k ("bp: A:B"), as a term, and its parameter "bp"
keylabel <- function(k) sub("^b[1-5]: ", "", k)
keyparam <- function(k) sub(": .*$", "", k)

# the variables of the candidate relations cov and of the terms of fform of fit on the parameters ps
relationvars <- function(cov, fit, ps){
  fv <- unlist(lapply(as.integer(substr(ps, 2, 2)), function(p) all.vars(fit$fform[[p]])))
  unique(c(unlist(lapply(keylabel(cov), function(l) all.vars(str2lang(l)))), fv))
}

# the covariates must be in the data of the fit (env: where its call is evaluated)
checkcovdata <- function(cov, fit, env){
  data <- tryCatch(eval(stats::getCall(fit)$data, env), error=function(e) NULL)
  if (!is.data.frame(data)) return(invisible())
  vars <- unique(unlist(lapply(keylabel(cov), function(l) all.vars(str2lang(l)))))
  miss <- setdiff(vars, names(data))
  if (length(miss) > 0) stop("the covariates ", paste(miss, collapse=", "), " are not in the data of the fit.", call.=FALSE)
}

# the right-hand sides of fform (as fit$fform) with the term lab added to parameter p
addrhs <- function(rhs, p, lab){
  tt <- terms(rhs[[p]])
  new <- stats::reformulate(c(attr(tt, "term.labels"), lab), intercept=attr(tt, "intercept") == 1)
  environment(new) <- environment(rhs[[p]])
  rhs[[p]] <- new
  rhs
}

# the right-hand sides of fform with the terms of parameter p replaced by labs
setrhs <- function(rhs, p, labs){
  tt <- terms(rhs[[p]])
  new <- if (length(labs) == 0) (if (attr(tt, "intercept") == 1) ~ 1 else ~ -1) else
    stats::reformulate(labs, intercept=attr(tt, "intercept") == 1)
  environment(new) <- environment(rhs[[p]])
  rhs[[p]] <- new
  rhs
}

# the keys of the terms labs of the parameter pn ("b1"), none for no terms
relkeys <- function(pn, labs) if (length(labs) == 0) character() else termkey(paste0(pn, ": ", labs))

# a key of the model with the right-hand sides rhs of fform that does not depend on the order of the
# terms or of the variables in them
modelkey <- function(rhs){
  k <- sort(fformkeys(list(fform=rhs)))
  int <- vapply(rhs, function(f) attr(terms(f), "intercept"), numeric(1))
  out <- paste(c(k, if (any(int == 0)) paste0("no intercept: ", paste(which(int == 0), collapse=","))), collapse="; ")
  if (out == "") "none" else out
}

# the likelihood ratio test of the fit small against the larger fit large: Df, LR and p-value
lrcompare <- function(small, large){
  l0 <- logLik(small)
  l1 <- logLik(large)
  df <- attr(l1, "df") - attr(l0, "df")
  lr <- 2*(as.numeric(l1) - as.numeric(l0))
  c(Df=df, LR=lr, p=if (df > 0) pchisq(max(lr, 0), df, lower.tail=FALSE) else NA_real_)
}

# the log-likelihood, AIC, BIC and BICc of a fit
fitcriteria <- function(f){
  ll <- logLik(f)
  drop1row(f, ll, attr(ll, "df"))[c("logLik", "AIC", "BIC", "BICc")]
}

# whether a refit of COSSAC or SAMBA counts: it passes converged(), or refitretry found it at the
# maximum (a second round from its own estimates changed its log-likelihood by less than 1e-6)
fitok <- function(f) inherits(f, "gcTMB") && (isTRUE(converged(f)) || isTRUE(attr(f, "atmaximum")))

# the refits of current with the changed arguments extras (see refitextras). One that does not pass
# converged() is fitted again from its own estimates: if that passes, it is taken; if the log-likelihood
# changed by less than 1e-6 with a gradient of at most 1, the fit is at the maximum, as converged()
# accepts after control restart, and is taken with the attribute "atmaximum". A refit that failed is
# fitted again from the starting values of the data, with control restart
refitretry <- function(current, extras, env, progress, what="refits"){
  fits <- refitextras(current, extras, env, progress, what)
  for (k in seq_along(fits)){
    f <- fits[[k]]
    if (inherits(f, "gcTMB") && isTRUE(converged(f))) next
    if (inherits(f, "gcTMB")){
      f2 <- refitextras(f, list(again=list()), env, FALSE, what)[[1]]
      if (inherits(f2, "gcTMB") && isTRUE(converged(f2))){
        fits[[k]] <- f2
        next
      }
      best <- if (inherits(f2, "gcTMB") && as.numeric(logLik(f2)) > as.numeric(logLik(f))) f2 else f
      gr <- tryCatch(max(abs(best$obj$gr(best$opt$par))), error=function(e) Inf)
      if (inherits(f2, "gcTMB") && abs(as.numeric(logLik(f2)) - as.numeric(logLik(f))) < 1e-6 && is.finite(gr) && gr <= 1){
        attr(best, "atmaximum") <- TRUE
        fits[[k]] <- best
      }
      next
    }
    ctl <- utils::modifyList(if (is.null(current$control)) list() else current$control, list(restart=TRUE))
    f2 <- refitextras(current, list(again=c(extras[[k]], list(control=ctl))), env, FALSE, what, startfrom="data")[[1]]
    if (fitok(f2)) fits[[k]] <- f2
  }
  fits
}

# a refit of current with the fform of the right-hand sides rhs (from the estimates of current), or the
# fit of the same model in cache, an environment keyed by modelkey; a list with fit (a gcTMB object
# or the error message of a failed refit) and cached
cachedrefit <- function(current, rhs, cache, env, progress){
  key <- modelkey(rhs)
  if (!is.null(cache[[key]])) return(list(fit=cache[[key]], cached=TRUE))
  ff <- list(fformcall(rhs))
  names(ff) <- fformcompact(rhs)
  f <- refitretry(current, lapply(ff, function(x) list(fform=x)), env, progress, what="refit")[[1]]
  assign(key, f, envir=cache)
  list(fit=f, cached=FALSE)
}

# the relations of cov (keys) on parameters without a random intercept, which COSSAC and SAMBA cannot
# screen, and the others
splitrelations <- function(cov, rp){
  onre <- keyparam(names(cov)) %in% names(rp)
  list(re=names(cov)[onre], other=names(cov)[!onre])
}

# warning for covariates that vary within the levels of the random effect terms
varyingwarn <- function(fit, rp, vars){
  vary <- unique(unlist(lapply(rp, function(r) attr(groupdata(fit, r$t, r$levels, vars), "varying"))))
  if (length(vary) > 0)
    warning("the variables ", paste(vary, collapse=", "), " vary within the levels of the random effect terms; ",
            "the tests on the random effects use their mean (numeric) or most frequent value (factors) in each level.", call.=FALSE)
}

# the optional follow-up of COSSAC and SAMBA: SCM or SCM+ (followup; nothing for NULL) from the fit
# current for the relations other (named by key) on parameters without random effects, which the
# draws cannot inform: a list with the rows of the path (Step "SCM forward" etc.), the tables of the
# steps and the notes (named "SCM ..." or "SCM+ ..."), why its stages stopped, and the final fit
scmrest <- function(current, other, mechanistic, p.forward, p.backward, followup, progress, verbose, env, call){
  none <- list(rows=list(), steps=list(), notes=list(), stop=character(), fit=current)
  if (is.null(followup)) return(none)
  lab <- toupper(followup)
  if (length(other) == 0){
    if (verbose) vmessage(lab, ": no candidate relation on parameters without random effects.")
    return(none)
  }
  if (verbose) vmessage(lab, " for the relations on parameters without random effects: ", paste(other, collapse=", "), ".")
  forms <- lapply(names(other), function(k) stats::as.formula(paste(keyparam(k), "~", keylabel(k)), env=environment(current$fform[[1]])))
  s <- createscm(current, followup, forms, NULL, mechanistic, p.forward, p.backward, Inf, progress, verbose, env, call, check=FALSE)
  sr <- s$path[-1, , drop=FALSE]
  sr$Step <- paste(lab, sr$Step)
  names(s$steps) <- paste(lab, names(s$steps))
  list(rows=if (nrow(sr) > 0) list(sr) else list(), steps=s$steps,
       notes=if (length(s$notes) > 0) stats::setNames(s$notes, paste(lab, names(s$notes))) else list(),
       stop=stats::setNames(unlist(s$stop), paste(lab, names(s$stop))), fit=s$fit)
}

# ---- COSSAC ----

# COSSAC (Ayral et al. 2021), method "cossac" of createmodel: alternating backward and forward steps,
# each trying the relations one at a time in the order of the p-values of the tests on the random
# effects drawn from their conditional distribution, and accepting the first that passes the
# likelihood ratio test (or lowers criterion); then SCM for the relations on parameters without random
# effects
createcossac <- function(fit, covariates, mechanistic, criterion, p.forward, p.backward, p.screen, nsamples, followup,
                         maxsteps, progress, verbose, env, call){
  if (is.null(p.forward)) p.forward <- 0.01
  if (is.null(p.backward)) p.backward <- 0.001
  if (is.null(p.screen)) p.screen <- c(0.3, 0.01)
  for (a in c("p.forward", "p.backward")){
    v <- get(a)
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v <= 0 || v >= 1) stop(a, " must be a single number in (0, 1).", call.=FALSE)
  }
  if (!is.numeric(p.screen) || length(p.screen) != 2 || anyNA(p.screen) || any(p.screen <= 0 | p.screen > 1))
    stop("p.screen must be two numbers in (0, 1], the thresholds of the tests on the random effects in the forward and the backward step, e.g. c(0.3, 0.01).", call.=FALSE)
  if (is.null(covariates))
    stop("method = \"cossac\" needs the candidate relations in covariates, e.g. covariates = ~ Soil + Treatment.", call.=FALSE)
  cov <- relationkeys(covariates, fit, "covariates")
  if (length(cov) == 0) stop("covariates gives no candidate relation.", call.=FALSE)
  mech <- mechanisticterms(mechanistic, fit)
  checkcovdata(cov, fit, env)
  rp <- reparams(fit)
  if (length(rp) == 0)
    stop("method = \"cossac\" tests the relations on the random effects, and the model has no random intercept on any parameter (rform); use method = \"scm\" or \"scm+\".", call.=FALSE)
  sp <- splitrelations(cov, rp)
  if (length(sp$re) == 0)
    stop("none of the candidate relations is on a parameter with a random intercept (", paste(names(rp), collapse=", "),
         "); use method = \"scm\" or \"scm+\".", call.=FALSE)
  if (length(sp$other) > 0 && is.null(followup))
    warning("COSSAC screens relations on the parameters with random effects; ", paste(cov[sp$other], collapse=", "),
            " (on parameters without) are left out; followup = \"scm+\" searches them by SCM+ from the model of COSSAC.", call.=FALSE)
  vars <- relationvars(cov[sp$re], fit, names(rp))
  varyingwarn(fit, rp, vars)
  startcheck(fit)
  if (verbose){
    vmessage("COSSAC: ", length(sp$re), " candidate relation", if (length(sp$re) != 1) "s", " on ", paste(unique(keyparam(sp$re)), collapse=", "),
            " (random effects of ", paste(unique(vapply(rp, function(r) r$group, character(1))), collapse=", "), ")",
            if (length(sp$other) > 0 && !is.null(followup)) paste0("; the ", length(sp$other), " on parameters without random effects are searched by ",
                                                                   toupper(followup), " afterwards"), ".")
  }

  cache <- new.env(parent=emptyenv())
  assign(modelkey(fit$fform), fit, envir=cache)
  # the models of the path: a move back to one of them is not tried (it was left for a better one), as
  # in the paper, which also keeps an addition and its removal from alternating for ever
  onpath <- modelkey(fit$fform)
  removable <- setdiff(sp$re, mech)
  current <- fit
  rows <- list(startrow(fit, list(Step="<start>", Term="")))
  steps <- list()
  notes <- list()
  first <- "backward"
  iter <- 0
  nacc <- 0
  nruns <- 0
  why <- NULL
  better <- function(new, cur, dir){
    if (criterion == "p"){
      t <- if (dir == "forward") lrcompare(cur, new) else lrcompare(new, cur)
      if (!is.finite(t[["p"]])) return(FALSE)
      if (dir == "forward") t[["p"]] < p.forward else t[["p"]] > p.backward
    } else fitcriteria(new)[[criterion]] < fitcriteria(cur)[[criterion]]
  }
  repeat {
    if (nacc >= maxsteps){
      why <- paste("maxsteps =", maxsteps, "reached")
      break
    }
    iter <- iter + 1
    pd <- paramdata(current, rp, vars, nsamples)
    cur <- fformkeys(current)
    # forward: the relations not in the model whose terms they contain are in it, by p-value of the
    # test of the relation on the random effects (Pearson correlation for a numeric covariate, one-way
    # ANOVA for a factor; for an interaction, the F test over the terms it contains)
    fk <- sp$re[!sp$re %in% cur & vapply(sp$re, function(k) all(subterms(k) %in% cur), logical(1))]
    fp <- vapply(fk, function(k) lmftest(pd[[keyparam(k)]], ".eta", keylabel(subterms(k)), keylabel(k)), numeric(1))
    # backward: the removable relations in the model (by marginality), by p-value of their t or F test
    # in the linear model of the individual parameters on all the terms of their parameter
    dc <- drop1candidates(current)
    dc <- dc[termkey(names(dc)) %in% removable]
    bk <- termkey(names(dc))
    bp <- vapply(seq_along(dc), function(i){
      p <- as.integer(substr(bk[i], 2, 2))
      labs <- attr(terms(current$fform[[p]]), "term.labels")
      lab <- sub("^b[1-5]: ", "", names(dc)[i])
      lmftest(pd[[keyparam(bk[i])]], ".psi", setdiff(labs, lab), lab)
    }, numeric(1))
    screen <- data.frame(Step=c(rep("forward", length(fk)), rep("backward", length(bk))),
                         Term=c(unname(cov[fk]), names(dc)), p=c(unname(fp), bp), check.names=FALSE, stringsAsFactors=FALSE)
    tries <- list()
    accepted <- NULL
    for (dir in if (first == "backward") c("backward", "forward") else c("forward", "backward")){
      if (dir == "backward"){
        ok <- is.finite(bp) & bp > p.screen[2]
        ord <- which(ok)[order(bp[ok], decreasing=TRUE)]
        if (verbose && length(ord) == 0) vmessage("Iteration ", iter, ", backward: no relation to try",
                                                 if (length(bk) > 0) paste0(" (all screening p-values at most ", p.screen[2], ")"), ".")
      } else {
        ok <- is.finite(fp) & fp < p.screen[1]
        ord <- which(ok)[order(fp[ok])]
        if (verbose && length(ord) == 0) vmessage("Iteration ", iter, ", forward: no relation to try",
                                                 if (length(fk) > 0) paste0(" (all screening p-values at least ", p.screen[1], ")"), ".")
      }
      for (i in ord){
        if (dir == "backward"){
          term <- names(dc)[i]
          rhs <- current$fform
          p <- as.integer(substr(bk[i], 2, 2))
          rhs <- setrhs(rhs, p, setdiff(attr(terms(rhs[[p]]), "term.labels"), sub("^b[1-5]: ", "", term)))
          ps <- bp[i]
        } else {
          term <- unname(cov[fk[i]])
          rhs <- addrhs(current$fform, as.integer(substr(fk[i], 2, 2)), keylabel(term))
          ps <- fp[i]
        }
        if (modelkey(rhs) %in% onpath){
          tries[[length(tries) + 1]] <- data.frame(Step=dir, Term=term, p.screen=ps, Df=NA_real_, LR=NA_real_, "Pr(>LR)"=NA_real_,
                                                   logLik=NA_real_, AIC=NA_real_, BIC=NA_real_, BICc=NA_real_, converged="",
                                                   run="on the path", accepted=FALSE, check.names=FALSE, stringsAsFactors=FALSE)
          if (verbose) vmessage("Iteration ", iter, ", ", dir, ": ", term, " not tried, as its model is already on the path.")
          next
        }
        r <- cachedrefit(current, rhs, cache, env, progress)
        f <- r$fit
        if (!r$cached) nruns <- nruns + 1
        conv <- fitok(f)
        t <- if (inherits(f, "gcTMB")) (if (dir == "forward") lrcompare(current, f) else lrcompare(f, current)) else c(Df=NA, LR=NA, p=NA)
        cr <- if (inherits(f, "gcTMB")) fitcriteria(f) else c(logLik=NA, AIC=NA, BIC=NA, BICc=NA)
        acc <- conv && better(f, current, dir)
        tries[[length(tries) + 1]] <- data.frame(Step=dir, Term=term, p.screen=ps, Df=t[["Df"]], LR=t[["LR"]], "Pr(>LR)"=t[["p"]],
                                                 logLik=cr[["logLik"]], AIC=cr[["AIC"]], BIC=cr[["BIC"]], BICc=cr[["BICc"]],
                                                 converged=if (!conv) "no" else if (isTRUE(attr(f, "atmaximum"))) "at maximum" else "yes",
                                                 run=if (r$cached) "earlier" else "new",
                                                 accepted=acc, check.names=FALSE, stringsAsFactors=FALSE)
        if (!conv){
          notes[[paste("iteration", iter)]] <- c(notes[[paste("iteration", iter)]], term)
          if (verbose) vmessage("Iteration ", iter, ", ", dir, ": ", term, " not considered, as its refit ", failtext(f))
          next
        }
        res <- if (criterion == "p") paste0("p = ", format.pval(t[["p"]], digits=3)) else paste0(criterion, " ", format(cr[[criterion]], digits=6))
        if (verbose) vmessage("Iteration ", iter, ", ", dir, ": ", term, if (acc) (if (dir == "forward") " added" else " removed")
                             else (if (dir == "forward") " not added" else " kept"),
                             " (", res, "; screening p = ", format.pval(ps, digits=3), if (r$cached) "; fitted before", ").")
        if (acc){
          accepted <- list(dir=dir, term=term, fit=f, t=t, cr=cr, rhs=rhs)
          break
        }
      }
      if (!is.null(accepted)) break
    }
    steps[[paste("iteration", iter)]] <- structure(if (length(tries) > 0) do.call(rbind, tries) else
      data.frame(Step=character(), Term=character(), p.screen=numeric(), check.names=FALSE), screen=screen)
    if (is.null(accepted)){
      why <- "no relation accepted in the backward or the forward step"
      break
    }
    current <- accepted$fit
    onpath <- c(onpath, modelkey(accepted$rhs))
    nacc <- nacc + 1
    rows[[length(rows) + 1]] <- data.frame(Step=accepted$dir, Term=accepted$term, Df=accepted$t[["Df"]], LR=accepted$t[["LR"]],
                                           "Pr(>LR)"=accepted$t[["p"]], logLik=accepted$cr[["logLik"]], AIC=accepted$cr[["AIC"]],
                                           BIC=accepted$cr[["BIC"]], BICc=accepted$cr[["BICc"]], fform=fformcompact(accepted$rhs),
                                           check.names=FALSE, stringsAsFactors=FALSE)
    first <- if (accepted$dir == "forward") "backward" else "forward"
  }
  if (verbose) vmessage("COSSAC stopped after ", iter, " iteration", if (iter != 1) "s", " and ", nruns, " refit", if (nruns != 1) "s", ": ", why, ".")
  stopwhy <- c(cossac=why)

  # the relations kept only if they hold up in likelihood ratio tests of refits, as in SCM (the moves
  # back to a model of the path are not tried in the iterations)
  if (criterion == "p"){
    fb <- finalbackward(current, removable, p.backward, progress, verbose, env)
    rows <- c(rows, fb$rows)
    steps <- c(steps, fb$steps)
    notes <- c(notes, fb$notes)
    stopwhy <- c(stopwhy, fb$stop)
    current <- fb$fit
  }
  identified <- current
  if (verbose) vmessage("Model identified by COSSAC alone: ", modeltext(identified), ".")
  sc <- scmrest(current, cov[sp$other], mechanistic, p.forward, p.backward, followup, progress, verbose, env, call)
  rows <- c(rows, sc$rows)
  steps <- c(steps, sc$steps)
  notes <- c(notes, sc$notes)
  stopwhy <- c(stopwhy, sc$stop)
  current <- sc$fit
  if (verbose && !is.null(followup)) vmessage("Model after ", toupper(followup), ": ", modeltext(current), ".")
  path <- do.call(rbind, rows)
  rownames(path) <- NULL
  structure(list(fit=current, identified=identified, path=path, steps=steps, notes=notes, method="cossac", criterion=criterion, followup=followup,
                 p.forward=p.forward, p.backward=p.backward, p.screen=p.screen, nsamples=nsamples, mechanistic=mechanistic,
                 covariates=unname(cov), scm=unname(cov[sp$other]), runs=nruns, stop=as.list(stopwhy), call=call),
            class="gcTMBcreatemodel")
}

# ---- SAMBA ----

# the hierarchical subset of the candidate terms cands that minimises -2 log-likelihood + the penalty
# of the linear model of the column y of d on the terms forced and the subset (hierarchical: an
# interaction only with the terms it contains, in forced or in the subset). The penalty of a term is
# pen(df), df its number of coefficients over the terms it contains (pen a number: pen * df); all
# subsets for at most 10 candidates, otherwise a stepwise search from the subset start. A list with
# best, the subset, and table, the subsets evaluated by criterion
lmselect <- function(d, y, forced, cands, pen, start=character()){
  penfun <- if (is.function(pen)) pen else function(df) pen*df
  vkey <- function(l) paste(sort(strsplit(l, ":", fixed=TRUE)[[1]]), collapse=":")
  vsubs <- function(k){
    v <- strsplit(k, ":", fixed=TRUE)[[1]]
    if (length(v) < 2) return(character())
    unlist(lapply(seq_len(length(v) - 1), function(m) apply(utils::combn(v, m), 2, function(z) paste(sort(z), collapse=":"))))
  }
  fk <- vapply(forced, vkey, character(1))
  ck <- vapply(cands, vkey, character(1))
  hier <- function(s) all(vapply(ck[s], function(k) all(vsubs(k) %in% c(fk, ck[s])), logical(1)))
  rank <- function(terms) stats::lm(stats::reformulate(if (length(terms) > 0) terms else "1", response=y), data=d)$rank
  # the coefficients of each candidate over the forced terms and the terms it contains
  labof <- function(k) c(forced, cands)[match(k, c(fk, ck))]
  dft <- vapply(seq_along(cands), function(j){
    base <- unique(c(forced, labof(vsubs(ck[j]))))
    base <- base[!is.na(base)]
    rank(c(base, cands[j])) - rank(base)
  }, numeric(1))
  m0 <- stats::lm(stats::reformulate(if (length(forced) > 0) forced else "1", response=y), data=d)
  memo <- list()
  crit <- function(s){
    key <- paste(sort(which(s)), collapse=",")
    if (!is.null(memo[[key]])) return(memo[[key]])
    m <- if (!any(s)) m0 else stats::lm(stats::reformulate(c(forced, cands[s]), response=y), data=d)
    v <- -2*as.numeric(logLik(m)) + sum(vapply(dft[s], function(k) if (k > 0) penfun(k) else 0, numeric(1)))
    memo[[key]] <<- v
    v
  }
  n <- length(cands)
  if (n == 0) return(list(best=character(), table=data.frame(terms="none", criterion=crit(logical(0)), stringsAsFactors=FALSE)))
  if (n <= 10){
    subsets <- lapply(seq_len(2^n) - 1, function(i) as.logical(bitwAnd(i, 2^(seq_len(n) - 1))))
    subsets <- subsets[vapply(subsets, hier, logical(1))]
    vals <- vapply(subsets, crit, numeric(1))
  } else {
    s <- cands %in% start
    if (!hier(s)) s <- rep(FALSE, n)
    cv <- crit(s)
    subsets <- list(s)
    vals <- cv
    repeat {
      moves <- lapply(seq_len(n), function(j){ z <- s; z[j] <- !z[j]; z })
      moves <- moves[vapply(moves, hier, logical(1))]
      mv <- vapply(moves, crit, numeric(1))
      subsets <- c(subsets, moves)
      vals <- c(vals, mv)
      if (length(mv) == 0 || min(mv) >= cv) break
      s <- moves[[which.min(mv)]]
      cv <- min(mv)
    }
    keep <- !duplicated(vapply(subsets, function(z) paste(which(z), collapse=","), character(1)))
    subsets <- subsets[keep]
    vals <- vals[keep]
  }
  o <- order(vals)
  tab <- data.frame(terms=vapply(subsets[o], function(z) if (any(z)) paste(cands[z], collapse=" + ") else "none", character(1)),
                    criterion=vals[o], stringsAsFactors=FALSE)
  list(best=cands[subsets[[o[1]]]], table=tab)
}

# the set partitions of the vector x, as lists of blocks
setpartitions <- function(x){
  if (length(x) <= 1) return(list(as.list(x)))
  out <- list()
  for (p in setpartitions(x[-1])){
    out[[length(out) + 1]] <- c(list(x[1]), p)
    for (i in seq_along(p)){
      q <- p
      q[[i]] <- c(x[1], q[[i]])
      out[[length(out) + 1]] <- q
    }
  }
  out
}

# blocks in a canonical order: the parameters of each block in order, the blocks by their first
canonblocks <- function(blocks){
  blocks <- lapply(blocks, function(b) b[order(as.integer(substr(b, 2, 2)))])
  blocks[order(vapply(blocks, function(b) as.integer(substr(b[1], 2, 2)), integer(1)))]
}
blockstext <- function(blocks) paste(vapply(canonblocks(blocks), function(b) paste0("(", paste(b, collapse=", "), ")"), character(1)), collapse=" ")

# the block structure of the covariance matrix of the columns of eta (one row per level, mean zero)
# that minimises -2 log-likelihood of the normal distribution with that block diagonal covariance at
# its maximum + pen * the number of covariances, among the blocks of at most maxsize parameters; a
# list with best and table, by criterion
blockselect <- function(eta, pen, maxsize){
  N <- nrow(eta)
  S <- crossprod(eta)/N
  parts <- setpartitions(colnames(eta))
  parts <- parts[vapply(parts, function(p) max(lengths(p)) <= maxsize, logical(1))]
  crit <- vapply(parts, function(p){
    m2ll <- sum(vapply(p, function(b){
      k <- length(b)
      N*(k*log(2*pi) + as.numeric(determinant(S[b, b, drop=FALSE])$modulus) + k)
    }, numeric(1)))
    m2ll + pen*sum(vapply(p, function(b) length(b)*(length(b) - 1)/2, numeric(1)))
  }, numeric(1))
  o <- order(crit)
  list(best=canonblocks(parts[[o[1]]]),
       table=data.frame(blocks=vapply(parts[o], blockstext, character(1)), criterion=crit[o], stringsAsFactors=FALSE))
}

# the residual models of SAMBA: variance functions (and the lognormal family) and correlation
# structures of the residuals
sambavars <- c("constant", "varPower", "varConstPower", "lognormal")
sambacors <- c("none", "corCAR1", "corExp (nugget)", "corGaus", "corGaus (nugget)")

# -2 log-likelihood (per draw) at its maximum of the residual model with variance function vt and
# correlation ct for the residuals E (n x R, one column per draw) at the means M of the drawn curves,
# with the times tt and the groups g of the observations (the correlation within each group); for
# "lognormal", E are the residuals of log y and ly the log responses. A list with m2ll, the number of
# parameters npar (with the standard deviation), and the estimates (variance and correlation)
errfit <- function(E, M, tt, g, vt, ct, ly=NULL){
  R <- ncol(E)
  n <- nrow(E)
  idx <- split(seq_len(n), g)
  dts <- lapply(idx, function(i) abs(outer(tt[i], tt[i], "-")))
  nv <- c(constant=0, varPower=1, varConstPower=2, lognormal=0)[[vt]]
  nc <- c(none=0, corCAR1=1, "corExp (nugget)"=2, corGaus=1, "corGaus (nugget)"=2)[[ct]]
  aM <- pmax(abs(M), 1e-8)
  mdt <- stats::median(unlist(lapply(dts, function(d) d[d > 0])))
  if (!is.finite(mdt)) mdt <- 1
  start <- c(switch(vt, varPower=0.5, varConstPower=c(0, 0.5), numeric(0)),
             switch(ct, corCAR1=0, "corExp (nugget)"=c(log(mdt), -2), corGaus=log(mdt), "corGaus (nugget)"=c(log(mdt), -2), numeric(0)))
  corfun <- function(d, th){
    switch(ct, corCAR1=stats::plogis(th[1])^d,
           "corExp (nugget)"=(1 - stats::plogis(th[2]))*exp(-d/exp(th[1])),
           corGaus=exp(-(d/exp(th[1]))^2),
           "corGaus (nugget)"=(1 - stats::plogis(th[2]))*exp(-(d/exp(th[1]))^2))
  }
  nll <- function(th){
    gv <- switch(vt, varPower=aM^th[1], varConstPower=exp(th[1]) + aM^th[2], matrix(1, n, R))
    W <- E/gv
    q <- 0
    ld <- 2*sum(log(gv))
    for (k in seq_along(idx)){
      i <- idx[[k]]
      if (nc == 0 || length(i) == 1){
        q <- q + sum(W[i, ]^2)
        next
      }
      Rm <- corfun(dts[[k]], th[nv + seq_len(nc)])
      diag(Rm) <- 1
      L <- tryCatch(chol(Rm), error=function(e) NULL)
      if (is.null(L)) return(1e15)
      Z <- backsolve(L, W[i, , drop=FALSE], transpose=TRUE)
      q <- q + sum(Z^2)
      ld <- ld + R*2*sum(log(diag(L)))
    }
    s2 <- q/(n*R)
    v <- (n*R*(log(2*pi*s2) + 1) + ld)/R
    if (!is.null(ly)) v <- v + 2*sum(ly)
    if (is.finite(v)) v else 1e15
  }
  if (length(start) == 0){
    th <- numeric(0)
    v <- nll(th)
  } else {
    o <- stats::optim(start, nll, method=if (length(start) == 1) "BFGS" else "Nelder-Mead", control=list(maxit=500))
    th <- o$par
    v <- o$value
  }
  list(m2ll=v, npar=1 + nv + nc, var=th[seq_len(nv)], cor=th[nv + seq_len(nc)])
}

# the means of the observations of fit at R draws of its random effects from their conditional
# distribution (as condmeansample): a list with U, the draws (one column each), and M, the means
drawnmeans <- function(fit, R){
  obj <- fit$obj
  r <- obj$env$random
  if (!is.finite(suppressWarnings(obj$fn(fit$opt$par))))
    stop("the model cannot be evaluated at its estimates, so its random effects cannot be drawn.", call.=FALSE)
  lp <- obj$env$last.par
  L <- chol(as.matrix(obj$env$spHess(lp, random=TRUE)))
  U <- lp[r] + backsolve(L, matrix(stats::rnorm(length(r)*R), nrow=length(r)))
  dat <- obj$env$data
  dat$simre <- 0
  o2 <- MakeADFun(dat, obj$env$parList(par=lp), map=obj$env$map, random="u", DLL=obj$env$DLL, silent=TRUE)
  M <- vapply(seq_len(R), function(k){
    p <- lp
    p[r] <- U[, k]
    o2$simulate(p)$fsim
  }, numeric(length(dat$y)))
  list(U=U, M=matrix(M, ncol=R), y=dat$y)
}

# the structure of a fit for SAMBA: blocks, the parameters of each random effect term when they are
# random intercepts on one grouping factor (NULL otherwise), and its group; var, the variance model
# (one of sambavars, or "other"); cor, the residual correlation (one of sambacors, or "other"); and
# the starting values of the variance function and the correlation (none)
sambastate <- function(fit){
  tms <- fit$reterms
  groups <- unique(vapply(tms, function(tm) tm$group, character(1)))
  simple <- length(tms) > 0 && length(groups) == 1 &&
    all(vapply(tms, function(tm) all(tm$cnms == "(Intercept)") && !grepl("/|:", tm$group), logical(1)))
  vt <- vartypeindex(fit$variance)
  var <- if (identical(fit$family, "lognormal")) (if (vt == 0) "lognormal" else "other") else
    if (vt == 0) "constant" else if (vt == 2) "varPower" else if (vt == 3) "varConstPower" else "other"
  cs <- fit$correlation
  ct <- cortypeindex(cs)
  nug <- corhasnugget(cs)
  cor <- if (ct == 0) "none" else if (ct == 2) "corCAR1" else if (ct == 3 && nug) "corExp (nugget)" else if (ct == 3) "corCAR1" else
    if (ct == 4) (if (nug) "corGaus (nugget)" else "corGaus") else "other"
  list(blocks=if (simple) canonblocks(lapply(tms, function(tm) paste0("b", tm$pars))), group=groups[1], var=var, cor=cor,
       varstart=numeric(0), corstart=numeric(0))
}

sambakey <- function(rhs, st) paste(modelkey(rhs), if (!is.null(st$blocks)) blockstext(st$blocks), st$var, st$cor, sep=" | ")

# the changed arguments of a refit from the structure old to new (see sambastate) and the fform rhs:
# a list of calls for refit(); tvar and group, the time variable and the grouping factor of the
# correlation
sambaextras <- function(cur, rhs, old, new, tvar){
  ex <- list()
  if (modelkey(rhs) != modelkey(cur$fform)) ex$fform <- fformcall(rhs)
  if (!is.null(new$blocks) && !identical(blockstext(new$blocks), blockstext(old$blocks))){
    # all uncorrelated: the double bar, b1 + b2 ~ 1 || group
    if (length(new$blocks) > 1 && all(lengths(new$blocks) == 1)){
      ex$rform <- str2lang(paste(paste(unlist(new$blocks), collapse=" + "), "~ 1 ||", new$group))
    } else {
      fs <- lapply(new$blocks, function(b) str2lang(paste(paste(b, collapse=" + "), "~ 1 |", new$group)))
      ex$rform <- if (length(fs) == 1) fs[[1]] else as.call(c(list(as.name("list")), fs))
    }
  }
  if (new$var != old$var){
    if (new$var == "lognormal"){
      ex$family <- "lognormal"
      ex["variance"] <- list(NULL)
    } else {
      if (old$var == "lognormal") ex$family <- "gaussian"
      fv <- str2lang("~ fitted(.)")
      ex["variance"] <- list(switch(new$var, constant=NULL,
                                    varPower=as.call(list(as.name("varPower"), value=new$varstart[1], form=fv)),
                                    varConstPower=as.call(list(as.name("varConstPower"), const=exp(new$varstart[1]), power=new$varstart[2], form=fv))))
    }
  }
  if (new$cor != old$cor){
    cf <- str2lang(paste("~", tvar, "|", new$group))
    th <- new$corstart
    ex["correlation"] <- list(switch(new$cor, none=NULL,
      corCAR1=as.call(list(as.name("corCAR1"), value=stats::plogis(th[1]), form=cf)),
      "corExp (nugget)"=as.call(list(as.name("corExp"), value=c(exp(th[1]), stats::plogis(th[2])), form=cf, nugget=TRUE)),
      corGaus=as.call(list(as.name("corGaus"), value=exp(th[1]), form=cf)),
      "corGaus (nugget)"=as.call(list(as.name("corGaus"), value=c(exp(th[1]), stats::plogis(th[2])), form=cf, nugget=TRUE))))
  }
  ex
}

# the components of a fit in one line, for the messages of COSSAC and SAMBA
modeltext <- function(fit){
  st <- sambastate(fit)
  rf <- fit$rform
  rft <- if (is.null(rf)) "none" else if (inherits(rf, "formula")) deparse1(rf) else
    paste0("list(", paste(vapply(rf, deparse1, character(1)), collapse=", "), ")")
  paste0("fform = ", fformcompact(fit$fform), "; rform = ", rft,
         "; residuals: ", if (st$var == "other") vartext(fit) else st$var,
         if (st$cor == "none") ", uncorrelated" else paste(",", if (st$cor == "other") cortext(fit) else st$cor))
}

# SAMBA (Prague & Lavielle 2022), method "samba" of createmodel: in each iteration, the random effects
# drawn from their conditional distribution under the current model select the covariate model of
# each parameter with random effects (a linear regression of the drawn individual parameters), the
# blocks of correlated random effects, and the variance function and the correlation of the residuals
# of the drawn curves; the model with these components is fitted, until the selection gives the
# current model again. Then a backward elimination of the relations by refits, and optionally SCM or
# SCM+ for the relations on parameters without random effects
createsamba <- function(fit, covariates, mechanistic, criterion, p.forward, p.backward, nsamples, components, followup,
                        maxsteps, progress, verbose, env, call){
  if (is.null(p.forward)) p.forward <- 0.01
  if (is.null(p.backward)) p.backward <- 0.001
  for (a in c("p.forward", "p.backward")){
    v <- get(a)
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v <= 0 || v >= 1) stop(a, " must be a single number in (0, 1).", call.=FALSE)
  }
  allcomp <- c("covariates", "ranef", "variance", "autocorrelation")
  if (is.null(components)) components <- if (is.null(covariates)) setdiff(allcomp, "covariates") else allcomp
  if (!is.character(components) || length(components) == 0 || !all(components %in% allcomp))
    stop("components must be some of \"covariates\", \"ranef\", \"variance\" and \"autocorrelation\".", call.=FALSE)
  if ("covariates" %in% components && is.null(covariates))
    stop("the component \"covariates\" of method = \"samba\" needs the candidate relations in covariates, e.g. covariates = ~ Soil + Treatment.", call.=FALSE)
  rp <- reparams(fit)
  if (length(rp) == 0)
    stop("method = \"samba\" works from the random effects, and the model has no random intercept on any parameter (rform); use method = \"scm\" or \"scm+\".", call.=FALSE)
  cov <- if (!is.null(covariates)) relationkeys(covariates, fit, "covariates") else character()
  if (!is.null(covariates) && length(cov) == 0) stop("covariates gives no candidate relation.", call.=FALSE)
  mech <- mechanisticterms(mechanistic, fit)
  if (length(cov) > 0) checkcovdata(cov, fit, env)
  sp <- splitrelations(cov, rp)
  if ("covariates" %in% components && length(sp$re) == 0)
    stop("none of the candidate relations is on a parameter with a random intercept (", paste(names(rp), collapse=", "),
         "); use method = \"scm\" or \"scm+\".", call.=FALSE)
  other <- cov[sp$other]
  if (length(other) > 0 && is.null(followup))
    warning("SAMBA selects relations on the parameters with random effects; ", paste(other, collapse=", "),
            " (on parameters without) are left out; followup = \"scm+\" searches them by SCM+ from the model of SAMBA.", call.=FALSE)
  cov <- cov[sp$re]
  st0 <- sambastate(fit)
  if ("ranef" %in% components && is.null(st0$blocks)){
    components <- setdiff(components, "ranef")
    if (verbose) vmessage("SAMBA: the correlations of the random effects are kept, as they are not random intercepts on one grouping factor.")
  }
  resid <- intersect(c("variance", "autocorrelation"), components)
  if (length(resid) > 0 && !(fit$family %in% c("gaussian", "lognormal"))){
    components <- setdiff(components, resid)
    if (verbose) vmessage("SAMBA: the variance function and the correlation of the residuals are selected only for the gaussian and lognormal families.")
  }
  ps <- unique(keyparam(names(cov)))
  vars <- relationvars(cov, fit, names(rp))
  if (length(cov) > 0) varyingwarn(fit, rp, vars)
  startcheck(fit)
  tvar <- deparse1(fit$formula[[3]])
  if (verbose)
    vmessage("SAMBA: selecting ", paste(c(covariates="the covariates", ranef="the correlations of the random effects", variance="the variance function",
                                         autocorrelation="the correlation of the residuals")[components], collapse=", "),
            if ("covariates" %in% components) paste0(" (", length(cov), " candidate relation", if (length(cov) != 1) "s", " on ", paste(ps, collapse=", "),
                                                     ", at p < ", p.forward, ")"),
            "; the structures by ", if (criterion == "p") "BICc" else criterion, ".")
  scrit <- if (criterion == "p") "BICc" else criterion
  # the number of residual models (from the residuals of the drawn curves) refitted in each iteration
  nrefit <- 3
  penfun <- if (criterion == "p") function(df) stats::qchisq(1 - p.forward, df) else NULL

  cache <- new.env(parent=emptyenv())
  current <- fit
  curst <- st0
  visited <- sambakey(fit$fform, st0)
  assign(visited, fit, envir=cache)
  fits <- list(fit)
  rows <- list(cbind(startrow(fit, list(Step="<start>", Term="")), structuretext(st0)))
  steps <- list()
  notes <- list()
  why <- NULL
  iter <- 0
  g <- obsgroups(fit, rp[[1]]$t)
  tt <- fit$data[[tvar]]
  repeat {
    if (iter >= maxsteps){
      why <- paste("maxsteps =", maxsteps, "reached")
      break
    }
    iter <- iter + 1
    # the random effect terms of the current model (the blocks change them)
    rp <- reparams(current)
    g <- obsgroups(current, rp[[1]]$t)
    dm <- drawnmeans(current, nsamples)
    pd <- paramdata(current, rp, vars, nsamples, u=rowMeans(dm$U))
    rhs <- current$fform
    sel <- list()
    # (1) the covariates of each parameter with random effects
    if ("covariates" %in% components) for (pn in ps){
      p <- as.integer(substr(pn, 2, 2))
      labs <- attr(terms(rhs[[p]]), "term.labels")
      keys <- relkeys(pn, labs)
      ck <- names(cov)[keyparam(names(cov)) == pn]
      forced <- labs[!keys %in% ck | keys %in% mech]
      cands <- keylabel(cov[setdiff(ck, mech)])
      pen <- if (!is.null(penfun)) penfun else if (criterion == "AIC") 2 else log(length(rp[[pn]]$levels))
      s <- lmselect(pd[[pn]], ".psi", forced, cands, pen, start=labs)
      sel[[pn]] <- s$table
      chosen <- c(forced, s$best)
      ckeys <- relkeys(pn, chosen)
      old <- labs[keys %in% ckeys]
      new <- chosen[!ckeys %in% keys]
      new <- new[order(lengths(strsplit(new, ":", fixed=TRUE)))]
      rhs <- setrhs(rhs, p, c(old, new))
    }
    newst <- curst
    # (2) the blocks of correlated random effects, from the random effects of the regressions
    if ("ranef" %in% components){
      reps <- names(rp)
      eta <- vapply(reps, function(pn){
        labs <- attr(terms(rhs[[as.integer(substr(pn, 2, 2))]]), "term.labels")
        stats::residuals(stats::lm(stats::reformulate(if (length(labs) > 0) labs else "1", response=".psi"), data=pd[[pn]]))
      }, numeric(length(rp[[1]]$levels)))
      eta <- matrix(eta, ncol=length(reps), dimnames=list(NULL, reps))
      maxsize <- min(iter + 1, length(reps))
      b <- blockselect(eta, if (scrit == "AIC") 2 else log(nrow(eta)), maxsize)
      sel[["random effects"]] <- b$table
      newst$blocks <- b$best
    }
    # (3) the variance function and the correlation of the residuals of the drawn curves: the best
    # residual models by criterion, confirmed by refits (with the current one)
    rcands <- list(list(var=curst$var, cor=curst$cor, varstart=numeric(0), corstart=numeric(0)))
    if (length(intersect(c("variance", "autocorrelation"), components)) > 0){
      vs <- if ("variance" %in% components) sambavars else curst$var
      if (any(dm$y <= 0) || any(dm$M <= 0)) vs <- setdiff(vs, "lognormal")
      cs <- if ("autocorrelation" %in% components) sambacors else curst$cor
      vs <- intersect(vs, sambavars)
      cs <- intersect(cs, sambacors)
      if (length(vs) > 0 && length(cs) > 0){
        Y <- matrix(dm$y, nrow=length(dm$y), ncol=nsamples)
        grid <- expand.grid(var=vs, cor=cs, stringsAsFactors=FALSE)
        pen <- if (scrit == "AIC") 2 else log(nobs(current))
        efs <- lapply(seq_len(nrow(grid)), function(k){
          lg <- grid$var[k] == "lognormal"
          errfit(if (lg) log(Y) - log(dm$M) else Y - dm$M, dm$M, tt, g, grid$var[k], grid$cor[k], ly=if (lg) log(dm$y))
        })
        cr <- vapply(efs, function(e) e$m2ll + pen*e$npar, numeric(1))
        o <- order(cr)
        sel[["residuals"]] <- data.frame(variance=grid$var[o], correlation=grid$cor[o], criterion=cr[o], stringsAsFactors=FALSE)
        top <- lapply(o[seq_len(min(nrefit, length(o)))], function(k) list(var=grid$var[k], cor=grid$cor[k], varstart=efs[[k]]$var, corstart=efs[[k]]$cor))
        rcands <- c(top, rcands)
      }
    }
    if (verbose){
      b0 <- fformkeys(current)
      a0 <- fformkeys(list(fform=rhs))
      prop <- c(if (length(setdiff(a0, b0)) > 0) paste("+", setdiff(a0, b0)), if (length(setdiff(b0, a0)) > 0) paste("-", setdiff(b0, a0)),
                if (!is.null(newst$blocks)) paste("random effects", blockstext(newst$blocks)),
                if (length(rcands) > 1) paste0("residuals ", rcands[[1]]$var, ", ", rcands[[1]]$cor))
      vmessage("Iteration ", iter, ": the draws select ", if (length(prop) > 0) paste(prop, collapse=", ") else "no change", ".")
    }
    # the candidate models: the selected covariates and blocks with each residual model
    cst <- lapply(rcands, function(rc){ ns <- newst; ns[names(rc)] <- rc; ns })
    ckey <- vapply(cst, function(ns) sambakey(rhs, ns), character(1))
    cst <- cst[!duplicated(ckey)]
    ckey <- ckey[!duplicated(ckey)]
    curkey <- sambakey(current$fform, curst)
    # refit those not fitted before (in parallel under a plan of future)
    new <- which(!ckey %in% c(curkey, ls(cache)))
    if (length(new) > 0){
      exs <- lapply(cst[new], function(ns) sambaextras(current, rhs, curst, ns, tvar))
      names(exs) <- ckey[new]
      if (verbose) vmessage("Iteration ", iter, ": refitting ", length(new), " candidate model", if (length(new) != 1) "s",
                            if (length(prop) > 0 && any(!startsWith(prop, "residuals"))) " with the selection above", ": ",
                            paste0("(", seq_along(new), ") ", vapply(cst[new], candtext, character(1), cur=curst), collapse="; "), ".")
      rf <- refitretry(current, exs, env, progress, what="refits")
      for (k in seq_along(new)) assign(ckey[new[k]], rf[[k]], envir=cache)
    }
    cfits <- lapply(ckey, function(k) if (k == curkey) current else cache[[k]])
    ok <- vapply(cfits, fitok, logical(1))
    if (verbose && length(cfits) > 1){
      vmessage("Iteration ", iter, ": the candidates: ",
               paste0(vapply(cst, candtext, character(1), cur=curst),
                      ifelse(ckey == curkey, " (the current model)",
                             ifelse(vapply(cst, function(ns) ns$var == curst$var && ns$cor == curst$cor, logical(1)),
                                    " (residuals as now)", "")),
                      ifelse(ckey != curkey & !(seq_along(ckey) %in% new), " (fitted before)", ""),
                      ", ", vapply(cfits, fitoutcome, character(1), crit=scrit), collapse="; "), ".")
    }
    ccr <- vapply(seq_along(cfits), function(k) if (ok[k]) fitcriteria(cfits[[k]])[[scrit]] else NA_real_, numeric(1))
    sel[["refits"]] <- data.frame(variance=vapply(cst, function(ns) ns$var, character(1)), correlation=vapply(cst, function(ns) ns$cor, character(1)),
                                  criterion=ccr, converged=ifelse(ok, "yes", "no"), stringsAsFactors=FALSE)
    steps[[paste("iteration", iter)]] <- sel
    if (!any(ok)){
      notes[[paste("iteration", iter)]] <- "all candidate refits"
      why <- "the refits of the selected models failed or did not converge"
      if (verbose) vmessage("Iteration ", iter, ": the refits failed or did not converge; SAMBA stops at the model before.")
      break
    }
    kb <- which(ok)[which.min(ccr[ok])]
    newst <- cst[[kb]]
    key <- ckey[kb]
    f <- cfits[[kb]]
    before <- fformkeys(current)
    after <- fformkeys(list(fform=rhs))
    ch <- c(if (length(setdiff(after, before)) > 0) paste("+", setdiff(after, before)),
            if (length(setdiff(before, after)) > 0) paste("-", setdiff(before, after)),
            if (!is.null(newst$blocks) && !identical(blockstext(newst$blocks), blockstext(curst$blocks))) paste("random effects", blockstext(newst$blocks)),
            if (newst$var != curst$var) paste("variance", newst$var),
            if (newst$cor != curst$cor) paste("correlation", newst$cor))
    if (length(ch) == 0){
      # the blocks may still grow in the next iterations
      if ("ranef" %in% components && iter + 1 < length(rp)){
        if (verbose) vmessage("Iteration ", iter, ": no change; blocks of up to ", iter + 2, " random effects are allowed next.")
        next
      }
      why <- "the selection gave the current model again"
      if (verbose) vmessage("Iteration ", iter, ": the selection gives the current model again.")
      break
    }
    if (key %in% visited){
      why <- "the selection returned to a model fitted before"
      if (verbose) vmessage("Iteration ", iter, ": the selection (", paste(ch, collapse=", "), ") returns to a model fitted before.")
      break
    }
    visited <- c(visited, key)
    fits[[length(fits) + 1]] <- f
    cr <- fitcriteria(f)
    rows[[length(rows) + 1]] <- cbind(data.frame(Step=paste("iteration", iter), Term=paste(ch, collapse=", "),
                                                 Df=attr(logLik(f), "df") - attr(logLik(current), "df"), LR=NA_real_, "Pr(>LR)"=NA_real_,
                                                 logLik=cr[["logLik"]], AIC=cr[["AIC"]], BIC=cr[["BIC"]], BICc=cr[["BICc"]],
                                                 fform=fformcompact(f$fform), check.names=FALSE, stringsAsFactors=FALSE), structuretext(newst))
    if (verbose) vmessage("Iteration ", iter, ": ", paste(ch, collapse=", "), "; ", scrit, " ", format(cr[[scrit]], digits=6), ".")
    current <- f
    curst <- sambastate(f)
  }
  # the model of the path with the smallest criterion (usually the last)
  crs <- vapply(rows, function(r) r[[scrit]], numeric(1))
  best <- which.min(crs)
  if (verbose) vmessage("SAMBA stopped after ", iter, " iteration", if (iter != 1) "s", ": ", why, "; the model with the smallest ",
                       scrit, " is ", if (best == 1) "the starting model" else rows[[best]]$Step, ".")
  identified <- fits[[best]]
  stopwhy <- c(samba=why)
  # the relations kept only if they hold up in likelihood ratio tests of refits, as in SCM
  if ("covariates" %in% components && criterion == "p"){
    fb <- finalbackward(identified, setdiff(names(cov), mech), p.backward, progress, verbose, env)
    rows <- c(rows, lapply(fb$rows, function(r) cbind(r, structuretext(sambastate(identified)))))
    steps <- c(steps, fb$steps)
    notes <- c(notes, fb$notes)
    stopwhy <- c(stopwhy, fb$stop)
    identified <- fb$fit
  }
  if (verbose) vmessage("Model identified by SAMBA alone: ", modeltext(identified), ".")
  sc <- scmrest(identified, other, mechanistic, p.forward, p.backward, followup, progress, verbose, env, call)
  rows <- c(rows, lapply(sc$rows, function(r) cbind(r, structuretext(sambastate(identified)))))
  if (verbose && !is.null(followup)) vmessage("Model after ", toupper(followup), ": ", modeltext(sc$fit), ".")
  path <- do.call(rbind, rows)
  rownames(path) <- NULL
  structure(list(fit=sc$fit, identified=identified, path=path, steps=c(steps, sc$steps), notes=c(notes, sc$notes), method="samba",
                 criterion=criterion, p.forward=p.forward, p.backward=p.backward, nsamples=nsamples, components=components,
                 followup=followup, mechanistic=mechanistic, covariates=unname(c(cov, other)), scm=unname(other), selected=best,
                 stop=as.list(c(stopwhy, sc$stop)), call=call),
            class="gcTMBcreatemodel")
}

# the columns of the path of SAMBA for the structure st: the random effects, the variance model and
# the correlation of the residuals
# a candidate model of SAMBA for verbose: its blocks of random effects (when they differ from those of
# cur) and its residual model
candtext <- function(st, cur){
  paste0(if (!is.null(st$blocks) && !identical(blockstext(st$blocks), blockstext(cur$blocks))) paste0("random effects ", blockstext(st$blocks), ", "),
         st$var, if (st$cor == "none") ", uncorrelated" else paste0(", ", st$cor))
}

structuretext <- function(st){
  data.frame(ranef=if (is.null(st$blocks)) "" else blockstext(st$blocks), variance=st$var, correlation=st$cor, stringsAsFactors=FALSE)
}

# the backward elimination at the end of COSSAC and SAMBA (criterion "p"): in each round, the relations
# removable (keys) that drop1 could remove (by marginality) are refitted without (refitretry), and the
# one with the largest likelihood ratio p-value above p.backward is removed, as in SCM; rows of the path
# (Step "final backward"), the table of each round, notes and why it stopped
finalbackward <- function(current, removable, p.backward, progress, verbose, env){
  rows <- list()
  tables <- list()
  notes <- list()
  stopwhy <- NULL
  round <- 0
  repeat {
    dc <- drop1candidates(current)
    dc <- dc[termkey(names(dc)) %in% removable]
    if (length(dc) == 0){
      stopwhy <- if (round == 0) "no candidate relation in the model can be removed" else "no candidate relation left to remove"
      break
    }
    round <- round + 1
    fits <- refitretry(current, lapply(dc, function(cd) list(fform=cd$fform)), env, progress, what="refits")
    ok <- vapply(fits, fitok, logical(1))
    tst <- lapply(seq_along(fits), function(k) if (ok[k]) lrcompare(fits[[k]], current) else c(Df=NA, LR=NA, p=NA))
    cr <- lapply(seq_along(fits), function(k) if (ok[k]) fitcriteria(fits[[k]]) else c(logLik=NA, AIC=NA, BIC=NA, BICc=NA))
    tab <- data.frame(Term=names(dc), Df=vapply(tst, `[[`, numeric(1), "Df"), LR=vapply(tst, `[[`, numeric(1), "LR"),
                      "Pr(>LR)"=vapply(tst, `[[`, numeric(1), "p"), logLik=vapply(cr, `[[`, numeric(1), "logLik"),
                      BICc=vapply(cr, `[[`, numeric(1), "BICc"), converged=ifelse(ok, "yes", "no"), check.names=FALSE, stringsAsFactors=FALSE)
    tables[[paste("final backward", round)]] <- structure(tab, fits=fits)
    if (any(!ok)){
      notes[[paste("final backward", round)]] <- names(dc)[!ok]
      if (verbose) vmessage("Final backward step ", round, ": not considered, as their refits failed or did not converge: ",
                            paste0(names(dc)[!ok], " (", vapply(fits[!ok], failtext, character(1)), ")", collapse=", "))
    }
    p <- tab[["Pr(>LR)"]]
    cand <- which(ok & is.finite(p))
    if (length(cand) == 0 || max(p[cand]) <= p.backward){
      stopwhy <- if (length(cand) == 0) "no refit of the last final backward step converged" else paste("all p-values are at most p.backward =", p.backward)
      if (verbose) vmessage("Final backward step ", round, ": nothing removed (", stopwhy, ").")
      break
    }
    i <- cand[which.max(p[cand])]
    f <- fits[[i]]
    c2 <- cr[[i]]
    rows[[length(rows) + 1]] <- data.frame(Step="final backward", Term=names(dc)[i], Df=tst[[i]][["Df"]], LR=tst[[i]][["LR"]],
                                           "Pr(>LR)"=tst[[i]][["p"]], logLik=c2[["logLik"]], AIC=c2[["AIC"]], BIC=c2[["BIC"]], BICc=c2[["BICc"]],
                                           fform=dc[[i]]$text, check.names=FALSE, stringsAsFactors=FALSE)
    if (verbose) vmessage("Final backward step ", round, ": removed ", names(dc)[i], " (p = ", format.pval(p[i], digits=3), ").")
    current <- f
  }
  list(fit=current, rows=rows, steps=tables, notes=notes, stop=c("final backward"=stopwhy))
}
