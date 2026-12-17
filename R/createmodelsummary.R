# summary() of a createmodel() result: the history of the selection, every candidate model of each
# round, step or iteration with its test or criterion and what became of it (selected, discarded,
# failed, or not fitted), in colour where the console shows it

# the history of x, a gcTMBcreatemodel: a list with history, a data frame with a row for each candidate
# model of each step (Step, Component for the tables of a SAMBA iteration, Candidate, Df, LR, Pr(>LR),
# p.screen, criterion and Outcome), in the order of the decision within each step; results, what each
# step did; and notes, the remarks on the steps (the SCM+ steps that try the candidates set aside
# again). The candidate taken in a step of drop1 tables is found by matching the rows of the path in
# order, as each such step adds at most one row
cmhistory <- function(x){
  p <- x$path
  drop <- x$method == "drop"
  tcol <- if (drop) "Dropped" else "Term"
  pkind <- if (drop) rep("round", nrow(p)) else sub("retest$", "forward", p$Step)
  steps <- if (drop) stats::setNames(x$drop1, paste("round", seq_along(x$drop1))) else x$steps
  crit <- x$criterion
  fp <- function(v) format.pval(v, digits=3, eps=.Machine$double.eps)
  j <- 2L
  rows <- list()
  results <- character()
  taken <- logical()
  notes <- character()
  lastsamba <- utils::tail(grep("^iteration", names(steps), value=TRUE), 1)
  row <- function(s, comp, cand, Df=NA_real_, LR=NA_real_, pv=NA_real_, ps=NA_real_, cr=NA_real_, oc)
    data.frame(Step=s, Component=comp, Candidate=cand, Df=Df, LR=LR, "Pr(>LR)"=pv, p.screen=ps, criterion=cr, Outcome=oc,
               check.names=FALSE, stringsAsFactors=FALSE)
  for (s in names(steps)){
    tab <- steps[[s]]
    if (!is.data.frame(tab)){
      # SAMBA: the tables of the iteration, each by criterion, the first one selected
      for (cn in names(tab)){
        d <- tab[[cn]]
        if (nrow(d) == 0) next
        if (cn == "residuals"){
          cand <- paste0(d$variance, ", ", d$correlation)
          bad <- nzchar(d$note) | !is.finite(d$criterion)
          comp <- "residual model (variance, correlation)"
        } else {
          cand <- if (cn == "random effects") d$blocks else d$terms
          bad <- !is.finite(d$criterion)
          comp <- if (cn == "random effects") "blocks of correlated random effects" else paste("covariates of", cn)
        }
        oc <- ifelse(bad, "failed", "not selected")
        if (!bad[1]) oc[1] <- "selected"
        rows[[length(rows) + 1]] <- row(s, comp, cand, cr=d$criterion, oc=oc)
      }
      sc <- if (crit == "p") "BICc" else crit
      if (j <= nrow(p) && p$Step[j] == s){
        results[s] <- paste0("refitted with ", p$Term[j], "; ", sc, " ", format(round(p[[sc]][j], 2), nsmall=2))
        taken[s] <- TRUE
        j <- j + 1L
      } else {
        results[s] <- if (identical(s, lastsamba)) paste0("stopped: ", x$stop$samba) else
          "no change; blocks of more random effects are allowed in the next iteration"
        taken[s] <- FALSE
      }
    } else if ("accepted" %in% names(tab)){
      # COSSAC: the relations tried in order, the first that passes accepted, then the others of the
      # screening, not tried
      dir <- tab$Step
      acc <- tab$accepted
      oc <- ifelse(acc, ifelse(dir == "forward", "added", "removed"),
                   ifelse(tab$converged == "no", "failed", ifelse(tab$run == "on the path", "on the path",
                                                                  ifelse(dir == "forward", "not added", "kept"))))
      rows[[length(rows) + 1]] <- row(s, NA_character_, paste(ifelse(dir == "forward", "+", "-"), tab$Term), tab$Df, tab$LR,
                                      tab[["Pr(>LR)"]], tab$p.screen, if (crit != "p") tab[[crit]] else NA_real_, oc)
      scr <- attr(tab, "screen")
      if (!is.null(scr) && nrow(scr) > 0){
        rest <- scr[!paste(scr$Step, scr$Term) %in% paste(tab$Step, tab$Term), , drop=FALSE]
        if (nrow(rest) > 0){
          pass <- ifelse(rest$Step == "forward", rest$p < x$p.screen[1], rest$p > x$p.screen[2])
          o <- order(!pass, ifelse(rest$Step == "forward", rest$p, -rest$p))
          rest <- rest[o, , drop=FALSE]
          rows[[length(rows) + 1]] <- row(s, NA_character_, paste(ifelse(rest$Step == "forward", "+", "-"), rest$Term),
                                          ps=rest$p, oc=ifelse(pass[o] %in% TRUE, "not tried", "screened out"))
        }
      }
      if (any(acc)){
        i <- which(acc)[1]
        results[s] <- paste0(oc[i], " ", tab$Term[i], " (", if (crit == "p") paste0("p = ", fp(tab[["Pr(>LR)"]][i]))
                             else paste(crit, format(round(tab[[crit]][i], 2), nsmall=2)), ")")
        taken[s] <- TRUE
        j <- j + 1L
      } else {
        results[s] <- "no relation accepted"
        taken[s] <- FALSE
      }
    } else {
      # a drop1 table (backward elimination) or a table of candidates added one at a time (forward)
      kind <- if (drop) "round" else sub(" [0-9]+$", "", s)
      dir <- if (drop) "drop" else if (grepl("backward", kind)) "backward" else "forward"
      cands <- rownames(tab)[-1]
      t <- tab[-1, , drop=FALSE]
      if (length(cands) == 0) next
      sel <- NA_integer_
      if (j <= nrow(p) && pkind[j] == kind && p[[tcol]][j] %in% cands){
        i <- match(p[[tcol]][j], cands)
        if (isTRUE(all.equal(t$logLik[i], p$logLik[j], tolerance=1e-8))){
          sel <- i
          j <- j + 1L
        }
      }
      pv <- t[["Pr(>LR)"]]
      ok <- t$converged == "yes" & is.finite(pv)
      verb <- c(drop="dropped", backward="removed", forward="added")[[dir]]
      oc <- ifelse(!ok, "failed", if (dir == "forward") "not added" else "kept")
      if (!is.na(sel)) oc[sel] <- verb
      key <- if (crit == "p" || !drop) (if (dir == "forward") pv else -pv) else t[[crit]]
      o <- order(oc == "failed", oc != verb, key)
      rows[[length(rows) + 1]] <- row(s, NA_character_, cands[o], t$Df[o], t$LR[o], pv[o],
                                      cr=if (drop && crit != "p") t[[crit]][o] else NA_real_, oc=oc[o])
      if (isTRUE(attr(tab, "retest"))) notes[s] <- "the candidates set aside, tried again"
      if (!is.na(sel)){
        results[s] <- paste0(verb, " ", cands[sel], " (", if (drop && crit != "p") paste(crit, format(round(t[[crit]][sel], 2), nsmall=2))
                             else paste0("p = ", fp(pv[sel])), ")")
        taken[s] <- TRUE
      } else {
        results[s] <- paste0("nothing ", verb, if (drop && crit != "p" && is.finite(tab[[crit]][1]))
          paste0(" (", crit, " of the current model ", format(round(tab[[crit]][1], 2), nsmall=2), ")"))
        taken[s] <- FALSE
      }
    }
  }
  h <- if (length(rows) > 0) do.call(rbind, rows) else
    row(character(), character(), character(), numeric(), numeric(), numeric(), numeric(), numeric(), character())
  rownames(h) <- NULL
  list(history=h, results=results, taken=taken, notes=notes)
}

# "forward 2" as "Forward step 2", "SCM+ backward 1" as "SCM+ backward step 1", "iteration 1" as
# "Iteration 1"
cmsteplabel <- function(s){
  s <- sub("(forward|backward) ([0-9]+)$", "\\1 step \\2", s)
  paste0(toupper(substr(s, 1, 1)), substring(s, 2))
}

# the outcomes in the four groups of colours: the candidate taken, the ones discarded, the refits that
# failed, and the ones not fitted
cmoutcomes <- list(selected=c("added", "removed", "dropped", "selected"), discarded=c("not added", "kept", "not selected"),
                   failed="failed", notfitted=c("not tried", "screened out", "on the path"))

#' @rdname createmodel
#' @export
summary.gcTMBcreatemodel <- function(object, top=10, ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "summary"))) return(eval.parent(cl))
  if (!is.null(top) && (!is.numeric(top) || length(top) != 1 || is.na(top) || top < 1 || (is.finite(top) && top != round(top))))
    stop("top must be a whole number of at least 1, Inf or NULL (all the candidates).", call.=FALSE)
  h <- cmhistory(object)
  structure(c(list(object=object), h, list(top=if (is.null(top)) Inf else top)), class="summary.gcTMBcreatemodel")
}

#' @rdname createmodel
#' @export
print.summary.gcTMBcreatemodel <- function(x, digits=max(getOption("digits") - 2L, 3L), ...){
  if (!is.null(cl <- fixtypos(match.call(), sys.function(), "print"))) return(eval.parent(cl))
  m <- x$object
  h <- x$history
  colour <- usecolour("output")
  col <- progcolours(colour)
  paint <- c(selected=col$green, discarded=col$red, failed=col$yellow, notfitted=col$grey)
  group <- function(oc) vapply(oc, function(o) names(cmoutcomes)[vapply(cmoutcomes, function(g) o %in% g, logical(1))][1], "")
  cmheader(m)
  # wrapped as plain text, then the heading in bold
  hd <- wraptext("\nSelection history (", if (m$method == "drop") "rounds" else if (m$method %in% c("cossac", "samba")) "iterations" else "steps",
                 " in order; the candidate models of each, the one taken first)\n")
  cat(sub("Selection history", col$bold("Selection history"), hd, fixed=TRUE))
  if (colour) cat(col$green("taken"), ", ", col$red("discarded"), ", ", col$yellow("refit failed or did not converge"), ", ",
                  col$grey("not fitted"), "\n", sep="")
  crname <- if (m$method == "samba") "criterion" else m$criterion
  fnum <- function(v, f) ifelse(is.na(v), "", f(v))
  block <- function(d, indent){
    top <- x$top
    show <- d$Outcome %in% cmoutcomes$selected | seq_len(nrow(d)) <= top
    hidden <- d[!show, , drop=FALSE]
    d <- d[show, , drop=FALSE]
    cols <- list(Candidate=d$Candidate)
    if (any(!is.na(d$Df))) cols$Df <- fnum(d$Df, format)
    if (any(!is.na(d$LR))) cols$LR <- fnum(d$LR, function(v) formatC(v, format="f", digits=3))
    if (any(!is.na(d[["Pr(>LR)"]]))) cols[["Pr(>LR)"]] <- fnum(d[["Pr(>LR)"]], function(v) format.pval(v, digits=max(1L, digits - 3L), eps=.Machine$double.eps))
    if (any(!is.na(d$p.screen))) cols[["p.screen"]] <- fnum(d$p.screen, function(v) format.pval(v, digits=max(1L, digits - 3L), eps=.Machine$double.eps))
    if (any(!is.na(d$criterion))) cols[[crname]] <- fnum(d$criterion, function(v) format(round(v, 2), nsmall=2))
    cols$Outcome <- d$Outcome
    w <- vapply(names(cols), function(n) max(nchar(c(n, cols[[n]]), type="width")), numeric(1))
    # candidates too long for the width of the console are wrapped within their column, the other
    # columns on their first line
    avail <- getOption("width") - 1 - indent - sum(w[-1]) - 2*(length(w) - 1)
    cand <- if (w[["Candidate"]] > avail && avail >= 20) lapply(cols$Candidate, strwrap, width=avail, exdent=2) else as.list(cols$Candidate)
    cols$Candidate <- vapply(cand, `[`, "", 1)
    w[["Candidate"]] <- max(nchar(c("Candidate", unlist(cand)), type="width"))
    pad <- function(v, n) formatC(v, width=if (n %in% c("Candidate", "Outcome")) -w[[n]] else w[[n]])
    head <- paste0(strrep(" ", indent), paste(vapply(names(cols), function(n) pad(n, n), ""), collapse="  "))
    body <- paste0(strrep(" ", indent), do.call(paste, c(lapply(names(cols), function(n) pad(cols[[n]], n)), sep="  ")))
    body <- vapply(seq_along(body), function(i) paste(c(sub(" +$", "", body[i]), if (length(cand[[i]]) > 1)
      paste0(strrep(" ", indent), cand[[i]][-1])), collapse="\n"), "")
    g <- group(d$Outcome)
    body <- vapply(seq_along(body), function(i) if (is.na(g[i])) body[i] else paint[[g[i]]](body[i]), "")
    cat(head, body, sep="\n")
    if (nrow(hidden) > 0){
      tab <- table(factor(hidden$Outcome, levels=unique(hidden$Outcome)))
      cat(strrep(" ", indent), "... and ", nrow(hidden), " more (", paste(tab, names(tab), collapse=", "), "; top = ", top, ")\n", sep="")
    }
  }
  for (s in unique(h$Step)){
    d <- h[h$Step == s, , drop=FALSE]
    cat("\n", col$bold(cmsteplabel(s)), if (!is.na(x$notes[s])) paste0(" (", x$notes[s], ")"), "\n", sep="")
    if (all(is.na(d$Component))) block(d, 2) else for (cn in unique(d$Component)){
      dc <- d[d$Component %in% cn, , drop=FALSE]
      cat("  ", cn, ":\n", sep="")
      block(dc, 4)
    }
    res <- strwrap(paste("=>", x$results[[s]]), indent=2, exdent=5)
    cat(if (isTRUE(x$taken[[s]])) col$green(res) else res, sep="\n")
  }
  cmfooter(m)
  invisible(x)
}
