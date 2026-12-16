# createmodel(), methods "cossac" (Ayral et al. 2021) and "samba" (Prague & Lavielle 2022): covariate
# model building from the random effects drawn from their conditional distribution given the data

# ---- shared by COSSAC and SAMBA ----

# a message of verbose, wrapped to the width of the console
vmessage <- function(...) message(paste(strwrap(paste0(...), exdent=2), collapse="\n"))

# the main reason a refit f is not used, short, for grouping refits in verbose: the error, the
# optimiser's message (e.g. "false convergence (8)"), "Hessian not positive definite" or another reason of
# converged(); with attribute flat, the parameters of the flat directions of the Hessian
failkey <- function(f){
  if (!inherits(f, "gcTMB")) return(paste("error:", substr(gsub("[[:space:]]+", " ", paste(as.character(f), collapse=" ")), 1, 60)))
  r <- tryCatch(attr(converged(f), "reasons"), error=function(e) conditionMessage(e))
  if (length(r) == 0) return("did not converge")
  r1 <- gsub("[[:space:]]+", " ", r[1])
  if (startsWith(r1, "the fit failed: ")) return(paste("error:", substr(sub("^the fit failed: ", "", r1), 1, 60)))
  if (startsWith(r1, "the optimiser did not converge: ")) return(sub(":.*", "", sub("^the optimiser did not converge: ", "", r1)))
  if (startsWith(r1, "the Hessian is")){
    fd <- tryCatch(summary(f)$flatdirs, error=function(e) NULL)
    flat <- unique(unlist(lapply(fd, function(d) names(d$loadings))))
    return(structure(sub("^the Hessian is", "Hessian", sub(";.*", "", r1)), flat=flat))
  }
  if (startsWith(r1, "the largest absolute gradient")) return("large gradient")
  sub("^the ", "", sub("[:;].*", "", r1))
}

# verbose report of the refits fits (named by their terms labels) that failed or did not converge in a
# step (prefix, e.g. "Forward step 1"): how many, then one line per reason with the terms it hit, and
# for a Hessian not positive definite the parameters in the flat directions of every refit of the group
# (often a variance parameter that the data cannot inform)
vfailed <- function(prefix, fits, labels){
  keys <- lapply(fits, failkey)
  kt <- vapply(keys, function(k) as.character(k), character(1))
  lines <- vapply(unique(kt), function(k){
    i <- which(kt == k)
    flat <- Reduce(intersect, lapply(keys[i], function(x) attr(x, "flat")))
    head <- paste0(k, if (length(flat) > 0) paste0(" (flat in ", paste(flat, collapse=", "), ")"))
    paste(strwrap(paste0(head, ": ", paste(labels[i], collapse=", ")), indent=2, exdent=4), collapse="\n")
  }, character(1))
  message(prefix, ": ", length(fits), if (length(fits) == 1) " refit" else " refits", " not considered, as ",
          if (length(fits) == 1) "it" else "they", " failed or did not converge:\n", paste(lines, collapse="\n"))
}

# the outcome of a refit f for verbose: its criterion crit (e.g. "BICc"), or why it is not used
fitoutcome <- function(f, crit="BICc") if (fitok(f)) paste(crit, format(fitcriteria(f)[[crit]], digits=6)) else
  paste0(if (inherits(f, "gcTMB")) "did not converge (" else "failed (", failkey(f), ")")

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

# COSSAC and SAMBA assume a single level of random effects: one grouping factor, as the individuals of
# Lavielle's methods; an error for a model with several (e.g. plants and plots, or nested plots/plants)
singlelevel <- function(fit, method){
  groups <- unique(vapply(fit$reterms, function(tm) tm$group, character(1)))
  if (length(groups) <= 1) return(invisible())
  stop("method = \"", method, "\" assumes a single level of random effects (one grouping factor), and the model has random effects on ",
       paste(groups, collapse=", "), ". Select the covariates on a model with one grouping factor and add the other levels to the result, ",
       "or use method = \"scm\" or \"scm+\".", call.=FALSE)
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
  # the defaults of the paper (and Monolix): additions at p < 0.05, removals at p > 0.01
  if (is.null(p.forward)) p.forward <- 0.05
  if (is.null(p.backward)) p.backward <- 0.01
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
  singlelevel(fit, "cossac")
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
          if (verbose) vmessage("Iteration ", iter, ", ", dir, ": ", term, " not considered, as its refit failed or did not converge (", failkey(f), ")")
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

# the default error models of SAMBA, those of the paper (Prague & Lavielle 2022) that gcTMB has: constant
# (no variance function), proportional (standard deviation proportional to the curve), combined1 (a
# constant plus a term proportional to the curve) and exponential (a constant error on log y, the
# lognormal family); combined2, the root of the sum of the squares, is not among the variance functions
sambaerrormodels <- function(){
  list(list(label="constant", obj=NULL, lognormal=FALSE),
       list(label="proportional", obj=varPower(form=~ fitted(.), fixed=1), lognormal=FALSE),
       list(label="combined1", obj=varConstPower(form=~ fitted(.), fixed=list(power=1)), lognormal=FALSE),
       list(label="exponential", obj=NULL, lognormal=TRUE))
}

# the candidate residual structures of createmodel(method = "samba") given in variances or correlations
# (expr, the expression given, and value, its value): a list of candidates, each with its label (its
# name in the list, or the expression of the element), obj (the varFunc or corStruct object, or NULL)
# and, for variances, lognormal (TRUE for "lognormal", the exponential error model); cls the class of
# the objects
residcands <- function(expr, value, what, cls){
  if (is.null(value)) return(NULL)
  if (inherits(value, cls) || is.character(value)){
    value <- list(value)
    expr <- call("list", expr)
  }
  if (!is.list(value) || length(value) == 0)
    stop(what, " must be a list of ", if (cls == "varFunc") "variance functions, e.g. list(varPower(), varConstPower())" else
         "correlation structures, e.g. list(corCAR1(form = ~ DAS | Plant_ID))", ", with NULL for none.", call.=FALSE)
  literal <- is.call(expr) && identical(expr[[1]], as.name("list")) && length(expr) == length(value) + 1
  nm <- names(value)
  out <- lapply(seq_along(value), function(i){
    v <- value[[i]]
    lg <- cls == "varFunc" && identical(v, "lognormal")
    if (!is.null(v) && !lg && !inherits(v, cls))
      stop("element ", i, " of ", what, " is not a ", if (cls == "varFunc") "variance function (or \"lognormal\")" else "correlation structure",
           ", nor NULL.", call.=FALSE)
    lab <- if (!is.null(nm) && nzchar(nm[i])) nm[i] else if (is.null(v)) (if (cls == "varFunc") "constant" else "uncorrelated") else
      if (lg) "exponential" else if (literal) deparse1(expr[[i + 1]]) else paste0(what, "[[", i, "]]")
    # a grid of ARMA orders: a candidate for each order, ARMA(0, 0) the uncorrelated residuals
    if (armagrid(v)) return(lapply(armaorders(v), function(o)
      list(label=if (o$p + o$q == 0) "uncorrelated" else paste0("ARMA(", o$p, ", ", o$q, ")", if (!is.null(nm) && nzchar(nm[i])) paste0(" ", nm[i])),
           obj=armaone(v, o$p, o$q))))
    list(c(list(label=lab, obj=if (lg) NULL else v), if (cls == "varFunc") list(lognormal=lg)))
  })
  uniquecands(unlist(out, recursive=FALSE))
}

# candidates without repeated labels (the first kept)
uniquecands <- function(cands) cands[!duplicated(vapply(cands, `[[`, "", "label"))]

# -2 log-likelihood (per draw) at its maximum, the number of parameters (with the standard deviation)
# and the estimates (var and cor, on the unconstrained scale) of the residual model with the variance candidate vc and the correlation candidate cc
# (see residcands) for the responses y at the means M of the drawn curves (n x R, one column per draw);
# data the data of the fit, tvar its time variable, g the groups of the random effects (the default
# groups of the correlation)
resfitdraws <- function(y, M, data, vc, cc, tvar, g){
  n <- nrow(M)
  R <- ncol(M)
  lg <- isTRUE(vc$lognormal)
  if (lg && (any(y <= 0) || any(M <= 0))) stop("the exponential error model needs positive responses and curves.")
  E <- if (lg) log(y) - log(M) else y - M
  # the variance function: the multipliers of the standard deviation for the free parameters th
  if (is.null(vc$obj)){
    nv <- 0
    gfun <- function(th) matrix(1, n, R)
    vstart <- numeric(0)
  } else {
    s <- varsetup(vc$obj, data, y=y, x=data[[tvar]])
    free <- !is.na(s$map)
    nv <- sum(free)
    vstart <- s$var_par[free]
    norate <- function() stop("variance functions of rate(.) are not available for the draws of SAMBA.")
    gfun <- function(th){
      v <- s$var_par
      v[free] <- th
      vapply(seq_len(R), function(r) varmult(vc$obj, v, s$levels, data, M[, r], norate), numeric(n))
    }
  }
  # the correlation within groups, by the distance in time (the order of the observations for AR(1),
  # or without a time in the form)
  if (is.null(cc$obj)){
    nc <- 0
    idx <- NULL
    cstart <- numeric(0)
  } else {
    cs <- cc$obj
    ct <- cortypeindex(cs)
    nug <- corhasnugget(cs)
    cf <- corform(cs)
    if (!is.null(cf$time) && length(all.vars(cf$time)) > 1) stop("the draws of SAMBA take correlations in one time variable only.")
    # without a time in the form, the distance is in the order of the observations, as in the fit
    tt <- if (!is.null(cf$time)) eval(cf$time, data, environment(attr(cs, "formula")))
    grp <- if (!is.null(cf$group)) as.character(eval(cf$group, data, environment(attr(cs, "formula")))) else g
    idx <- split(seq_len(n), grp)
    dts <- lapply(idx, function(i) if (ct == 1 || is.null(tt)) abs(outer(seq_along(i), seq_along(i), "-")) else abs(outer(tt[i], tt[i], "-")))
    mdt <- stats::median(unlist(lapply(dts, function(d) d[d > 0])))
    if (!is.finite(mdt)) mdt <- 1
    if (ct == 5){
      # ARMA(p, q) on the unconstrained scale of nlme, at the lags (integer times or positions)
      ap <- attr(cs, "p")
      nc <- ap + attr(cs, "q")
      cstart <- rep(0, nc)
      corfun <- function(d, th) matrix(armaacf(armanatural(th, ap), max(d))[round(d) + 1], nrow(d))
    } else {
      nc <- 1 + nug
      cstart <- c(if (ct <= 2) 0 else log(mdt), if (nug) -2)
      corfun <- function(d, th){
        r <- switch(ct, stats::plogis(th[1])^d, stats::plogis(th[1])^d, exp(-d/exp(th[1])), exp(-(d/exp(th[1]))^2))
        if (nug) (1 - stats::plogis(th[2]))*r else r
      }
    }
  }
  nll <- function(th){
    gv <- gfun(th[seq_len(nv)])
    if (any(!is.finite(gv)) || any(gv <= 0)) return(1e15)
    W <- E/gv
    q <- 0
    ld <- 2*sum(log(gv))
    if (nc == 0) q <- sum(W^2) else for (k in seq_along(idx)){
      i <- idx[[k]]
      if (length(i) == 1){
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
    if (lg) v <- v + 2*sum(log(y))
    if (is.finite(v)) v else 1e15
  }
  start <- c(vstart, cstart)
  o <- if (length(start) == 0) list(par=numeric(0), value=nll(numeric(0))) else
    stats::optim(start, nll, method=if (length(start) == 1) "BFGS" else "Nelder-Mead", control=list(maxit=500))
  if (o$value >= 1e15) stop("the residual model could not be fitted to the draws.")
  list(m2ll=o$value, npar=1 + nv + nc, var=o$par[seq_len(nv)], cor=o$par[nv + seq_len(nc)])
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
# a list for refit(); the residual model as selected (new$vobj, new$cobj, new$lognormal)
sambaextras <- function(cur, rhs, old, new){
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
    lg <- isTRUE(new$lognormal)
    if (lg != identical(cur$family, "lognormal")) ex$family <- if (lg) "lognormal" else "gaussian"
    ex["variance"] <- list(new$vobj)
  }
  if (new$cor != old$cor) ex["correlation"] <- list(new$cobj)
  ex
}

# the components of a fit in one line, for the messages of COSSAC and SAMBA
modeltext <- function(fit){
  st <- sambastate(fit)
  rf <- fit$rform
  rft <- if (is.null(rf)) "none" else if (inherits(rf, "formula")) deparse1(rf) else
    paste0("list(", paste(vapply(rf, deparse1, character(1)), collapse=", "), ")")
  paste0("fform = ", fformcompact(fit$fform), "; rform = ", rft, "; residuals: ", restext(st, fit))
}

# the residual model of the structure st (see sambastate) in words: the variance function and the
# correlation; those SAMBA does not select ("other") described from the fit
restext <- function(st, fit){
  paste0(if (st$var == "other") vartext(fit) else st$var,
         if (st$cor == "none") ", uncorrelated" else paste(",", if (st$cor == "other") cortext(fit) else st$cor))
}

# SAMBA (Prague & Lavielle 2022), method "samba" of createmodel: in each iteration k, the random effects
# drawn from their conditional distribution under the current model select, by criterion (AIC, BIC or
# BICc), the covariate model of each parameter with random effects (a linear regression of the drawn
# individual parameters), the blocks of correlated random effects (of at most k random effects), and the
# residual model (variance function, or error model, and correlation of the residuals, from the
# candidates) fitted to the residuals of the drawn curves; the model with these components is fitted,
# and the search stops when the selection gives the current model again, which is the result. The
# extensions of the paper: interactions among the candidate relations, the correlation of the
# residuals, and optionally SCM or SCM+ for the relations on parameters without random effects
createsamba <- function(fit, covariates, mechanistic, criterion, p.forward, p.backward, nsamples, components, followup,
                        maxsteps, progress, verbose, env, call, variances=NULL, correlations=NULL){
  # the thresholds of the follow-up SCM (followup) only, those of Monolix
  if (is.null(p.forward)) p.forward <- 0.05
  if (is.null(p.backward)) p.backward <- 0.01
  for (a in c("p.forward", "p.backward")){
    v <- get(a)
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v <= 0 || v >= 1) stop(a, " must be a single number in (0, 1).", call.=FALSE)
  }
  allcomp <- c("covariates", "ranef", "variance", "autocorrelation")
  if (is.null(components))
    components <- c(if (!is.null(covariates)) "covariates", "ranef", "variance", "autocorrelation")
  if (!is.character(components) || length(components) == 0 || !all(components %in% allcomp))
    stop("components must be some of \"covariates\", \"ranef\", \"variance\" and \"autocorrelation\".", call.=FALSE)
  if ("covariates" %in% components && is.null(covariates))
    stop("the component \"covariates\" of method = \"samba\" needs the candidate relations in covariates, e.g. covariates = ~ Soil + Treatment.", call.=FALSE)
  if (!is.null(correlations) && !("autocorrelation" %in% components))
    stop("correlations is given, but components leaves out \"autocorrelation\".", call.=FALSE)
  if (is.null(variances)) variances <- sambaerrormodels()
  rp <- reparams(fit)
  if (length(rp) == 0)
    stop("method = \"samba\" works from the random effects, and the model has no random intercept on any parameter (rform); use method = \"scm\" or \"scm+\".", call.=FALSE)
  singlelevel(fit, "samba")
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
  # the residual model of the fit given, a candidate too: by its name when it is not one of the plain ones
  fitname <- if (is.name(call$fit)) as.character(call$fit) else "the starting model"
  lognormal <- identical(fit$family, "lognormal")
  vfit <- if (vartypeindex(fit$variance) == 0) NULL else fit$variance
  cfit <- if (cortypeindex(fit$correlation) == 0) NULL else fit$correlation
  curv <- list(label=if (is.null(vfit)) (if (lognormal) "exponential" else "constant") else paste("as", fitname), obj=vfit, lognormal=lognormal)
  curc <- list(label=if (is.null(cfit)) "uncorrelated" else paste("as", fitname), obj=cfit)
  vcands <- if ("variance" %in% components) uniquecands(c(list(curv), variances)) else list(curv)
  # by default the continuous-time AR(1) in the time variable within the grouping factor of the random
  # effects (one level only), unless the fit has it already
  if ("autocorrelation" %in% components && is.null(correlations)){
    car1 <- corCAR1(form=stats::as.formula(paste("~", tvar, "|", fit$reterms[[1]]$group), env=globalenv()))
    same <- !is.null(cfit) && cortypeindex(cfit) == cortypeindex(car1) && !corhasnugget(cfit) &&
      identical(lapply(corform(cfit), deparse1), lapply(corform(car1), deparse1))
    correlations <- if (same) list() else list(list(label=paste0("corCAR1(form = ", deparse1(attr(car1, "formula")), ")"), obj=car1))
  }
  ccands <- if ("autocorrelation" %in% components) uniquecands(c(list(curc, list(label="uncorrelated", obj=NULL)), correlations)) else list(curc)
  st0$var <- curv$label
  st0$cor <- curc$label
  scrit <- criterion
  if (verbose)
    vmessage("SAMBA: selecting ", paste(c(covariates="the covariates", ranef="the correlations of the random effects", variance="the variance function",
                                         autocorrelation="the correlation of the residuals")[components], collapse=", "),
            if ("covariates" %in% components) paste0(" (", length(cov), " candidate relation", if (length(cov) != 1) "s", " on ", paste(ps, collapse=", "), ")"),
            if ("variance" %in% components) paste0("; variance functions: ", paste(vapply(vcands, `[[`, "", "label"), collapse=", ")),
            if ("autocorrelation" %in% components) paste0("; correlations: ", paste(vapply(ccands, `[[`, "", "label"), collapse=", ")),
            "; by ", scrit, ".")

  current <- fit
  curst <- st0
  visited <- sambakey(fit$fform, st0)
  # the number of models on the path (the start and each refit)
  nfit <- 1L
  rows <- list(cbind(startrow(fit, list(Step="<start>", Term="")), structuretext(st0)))
  steps <- list()
  notes <- list()
  why <- NULL
  iter <- 0
  repeat {
    if (iter >= maxsteps){
      why <- paste("maxsteps =", maxsteps, "reached")
      break
    }
    iter <- iter + 1
    # the random effect terms of the current model (the blocks change them)
    rp <- reparams(current)
    N <- length(rp[[1]]$levels)
    dm <- if (length(resid) > 0) drawnmeans(current, nsamples)
    pd <- paramdata(current, rp, vars, nsamples, u=if (!is.null(dm)) rowMeans(dm$U))
    rhs <- current$fform
    sel <- list()
    # (1) the covariates of each parameter with random effects: penalty 2 (AIC) or log N per coefficient
    if ("covariates" %in% components) for (pn in ps){
      p <- as.integer(substr(pn, 2, 2))
      labs <- attr(terms(rhs[[p]]), "term.labels")
      keys <- relkeys(pn, labs)
      ck <- names(cov)[keyparam(names(cov)) == pn]
      forced <- labs[!keys %in% ck | keys %in% mech]
      cands <- keylabel(cov[setdiff(ck, mech)])
      s <- lmselect(pd[[pn]], ".psi", forced, cands, if (scrit == "AIC") 2 else log(N), start=labs)
      sel[[pn]] <- s$table
      chosen <- c(forced, s$best)
      ckeys <- relkeys(pn, chosen)
      old <- labs[keys %in% ckeys]
      new <- chosen[!ckeys %in% keys]
      new <- new[order(lengths(strsplit(new, ":", fixed=TRUE)))]
      rhs <- setrhs(rhs, p, c(old, new))
    }
    newst <- curst
    # (2) the blocks of correlated random effects, from the random effects of the regressions: blocks
    # of at most k random effects in iteration k (a diagonal matrix in the first), penalty 2 (AIC) or
    # log N per covariance
    if ("ranef" %in% components){
      reps <- names(rp)
      eta <- vapply(reps, function(pn){
        labs <- attr(terms(rhs[[as.integer(substr(pn, 2, 2))]]), "term.labels")
        stats::residuals(stats::lm(stats::reformulate(if (length(labs) > 0) labs else "1", response=".psi"), data=pd[[pn]]))
      }, numeric(N))
      eta <- matrix(eta, ncol=length(reps), dimnames=list(NULL, reps))
      b <- blockselect(eta, if (scrit == "AIC") 2 else log(N), min(iter, length(reps)))
      sel[["random effects"]] <- b$table
      newst$blocks <- b$best
    }
    # (3) the residual model, fitted to the residuals of the drawn curves: penalty 2 (AIC), log N (BIC)
    # or log of the number of observations (BICc) per parameter
    if (length(resid) > 0){
      grid <- expand.grid(v=seq_along(vcands), c=seq_along(ccands))
      g <- obsgroups(current, rp[[1]]$t)
      pen <- switch(scrit, AIC=2, BIC=log(N), BICc=log(length(dm$y)))
      rf <- lapply(seq_len(nrow(grid)), function(k)
        tryCatch(resfitdraws(dm$y, dm$M, current$data, vcands[[grid$v[k]]], ccands[[grid$c[k]]], tvar, g), error=function(e) conditionMessage(e)))
      cr <- vapply(rf, function(r) if (is.list(r)) r$m2ll + pen*r$npar else NA_real_, numeric(1))
      o <- order(cr)
      sel[["residuals"]] <- data.frame(variance=vapply(vcands[grid$v[o]], `[[`, "", "label"), correlation=vapply(ccands[grid$c[o]], `[[`, "", "label"),
                                       criterion=cr[o], note=vapply(rf[o], function(r) if (is.list(r)) "" else r, ""), stringsAsFactors=FALSE)
      if (any(is.finite(cr))){
        k <- o[1]
        vc <- vcands[[grid$v[k]]]
        cc <- ccands[[grid$c[k]]]
        newst$var <- vc$label
        newst$vobj <- vc$obj
        newst$lognormal <- isTRUE(vc$lognormal)
        newst$cor <- cc$label
        newst$cobj <- cc$obj
      }
    }
    steps[[paste("iteration", iter)]] <- sel
    key <- sambakey(rhs, newst)
    before <- fformkeys(current)
    after <- fformkeys(list(fform=rhs))
    ch <- c(if (length(setdiff(after, before)) > 0) paste("+", setdiff(after, before)),
            if (length(setdiff(before, after)) > 0) paste("-", setdiff(before, after)),
            if (!is.null(newst$blocks) && !identical(blockstext(newst$blocks), blockstext(curst$blocks))) paste("random effects", blockstext(newst$blocks)),
            if (newst$var != curst$var) paste("variance", newst$var),
            if (newst$cor != curst$cor) paste("correlation", newst$cor))
    if (length(ch) == 0){
      # the blocks may still grow in the next iterations
      if ("ranef" %in% components && iter < length(rp)){
        if (verbose) vmessage("Iteration ", iter, ": no change; blocks of up to ", iter + 1, " random effects are allowed next.")
        next
      }
      why <- "the selection gave the current model again"
      if (verbose) vmessage("Iteration ", iter, ": the draws select the current model again.")
      break
    }
    if (key %in% visited){
      why <- "the selection returned to a model fitted before"
      if (verbose) vmessage("Iteration ", iter, ": the draws select ", paste(ch, collapse=", "), ", which returns to a model fitted before.")
      break
    }
    if (verbose) vmessage("Iteration ", iter, ": the draws select ", paste(ch, collapse=", "), ".")
    f <- refitretry(current, list(sambaextras(current, rhs, curst, newst)), env, progress, what="refit")[[1]]
    if (!fitok(f)){
      notes[[paste("iteration", iter)]] <- "the refit of the selected model"
      why <- "the refit of the selected model failed or did not converge"
      if (verbose) vmessage("Iteration ", iter, ": the refit ", fitoutcome(f, scrit), "; SAMBA stops at the model before.")
      break
    }
    visited <- c(visited, key)
    nfit <- nfit + 1L
    cr <- fitcriteria(f)
    rows[[length(rows) + 1]] <- cbind(data.frame(Step=paste("iteration", iter), Term=paste(ch, collapse=", "),
                                                 Df=attr(logLik(f), "df") - attr(logLik(current), "df"), LR=NA_real_, "Pr(>LR)"=NA_real_,
                                                 logLik=cr[["logLik"]], AIC=cr[["AIC"]], BIC=cr[["BIC"]], BICc=cr[["BICc"]],
                                                 fform=fformcompact(f$fform), check.names=FALSE, stringsAsFactors=FALSE), structuretext(newst))
    if (verbose) vmessage("Iteration ", iter, ": refitted, ", scrit, " ", format(cr[[scrit]], digits=6), ".")
    current <- f
    # the blocks as fitted, the residual model as selected
    s <- sambastate(f)
    curst <- c(s[c("blocks", "group")], newst[setdiff(names(newst), c("blocks", "group"))])
  }
  # the result is the last model, as in the paper
  identified <- current
  if (verbose) vmessage("SAMBA stopped after ", iter, " iteration", if (iter != 1) "s", ": ", why, ".")
  stopwhy <- c(samba=why)
  if (verbose) vmessage("Model identified by SAMBA alone: ", modeltext(identified), ".")
  sc <- scmrest(identified, other, mechanistic, p.forward, p.backward, followup, progress, verbose, env, call)
  rows <- c(rows, lapply(sc$rows, function(r) cbind(r, structuretext(curst))))
  if (verbose && !is.null(followup)) vmessage("Model after ", toupper(followup), ": ", modeltext(sc$fit), ".")
  path <- do.call(rbind, rows)
  rownames(path) <- NULL
  structure(list(fit=sc$fit, identified=identified, path=path, steps=c(steps, sc$steps), notes=c(notes, sc$notes), method="samba",
                 criterion=criterion, p.forward=p.forward, p.backward=p.backward, nsamples=nsamples, components=components,
                 followup=followup, mechanistic=mechanistic, covariates=unname(c(cov, other)), scm=unname(other), selected=nfit,
                 stop=as.list(c(stopwhy, sc$stop)), call=call),
            class="gcTMBcreatemodel")
}

# the columns of the path of SAMBA for the structure st: the random effects, the variance model and
# the correlation of the residuals
structuretext <- function(st){
  data.frame(ranef=if (is.null(st$blocks)) "" else blockstext(st$blocks), variance=st$var, correlation=st$cor, stringsAsFactors=FALSE)
}
