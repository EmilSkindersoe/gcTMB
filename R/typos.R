# Misspelled argument and option names, and British and American spellings.
#
# A name that a function or gcTMB does not know is matched to the names it does know:
#  - a British or American spelling of a known name (colour/color, optimiser/optimizer, ...) is
#    read as that name without a message;
#  - otherwise a name within a few letters of exactly one known name (1 edit for a name of 3 or
#    more letters, 2 edits, e.g. two letters swapped, from 4 letters) is read as that name, with a
#    message that says so;
#  - a name equally close to two or more known names is an error that lists them;
#  - a name close to none is left as it is (for warnunused(), or for the function it is passed on to).

# the spellings of a name in the other variety of English: one variant per rule, e.g. "colour"
# gives "color", "optimiser" gives "optimizer", "centre" gives "center", "grey" gives "gray"
spellingvariants <- function(n){
  rules <- list(c("colour", "color"), c("color", "colour"), c("ise", "ize"), c("ize", "ise"),
                c("isa", "iza"), c("iza", "isa"), c("yse", "yze"), c("yze", "yse"),
                c("our", "or"), c("centre", "center"), c("center", "centre"), c("grey", "gray"),
                c("gray", "grey"), c("ll", "l"), c("lling", "ling"), c("lled", "led"))
  out <- vapply(rules, function(r) gsub(r[1], r[2], n, fixed=TRUE), character(1))
  setdiff(unique(out), n)
}

# what a name is read as among the names known (and not given yet): a list of the name, whether it
# is a spelling variant (silent), or NULL if it is close to no known name; an error if it is equally
# close to several. what names the kind of name for the error, e.g. "argument" or "option"
closestname <- function(n, known, what="argument", where=""){
  known <- setdiff(known, c("...", ""))
  if (length(known) == 0 || n %in% known) return(NULL)
  sv <- intersect(spellingvariants(n), known)
  if (length(sv) == 1) return(list(name=sv, spelling=TRUE))
  d <- drop(utils::adist(n, known, ignore.case=TRUE))
  m <- min(d)
  if (m > 2 || nchar(n) < 3 || (m == 2 && nchar(n) < 4)) return(NULL)
  best <- known[d == m]
  if (length(best) > 1){
    stop(where, what, " ", n, " is not known; did you mean ", paste(best, collapse=" or "), "?", call.=FALSE)
  }
  list(name=best, spelling=FALSE)
}

# the names of a call or list renamed to the known names they are read as (see closestname), with a
# message for each typo; fun names the function for the message, e.g. "plot"
fixnames <- function(nm, known, fun, what="argument", protect=character(0)){
  if (is.null(nm)) return(nm)
  where <- if (nzchar(fun)) paste0(fun, "(): ") else ""
  for (i in seq_along(nm)){
    if (!nzchar(nm[i]) || nm[i] %in% protect) next
    r <- closestname(nm[i], setdiff(known, nm[-i]), what, where)
    if (is.null(r)) next
    if (!r$spelling) message(where, what, " ", nm[i], " was read as ", r$name)
    nm[i] <- r$name
  }
  nm
}

# the call of the function that calls it with misspelled argument names corrected (see fixnames),
# or NULL if no name changes; the function then returns eval.parent(call) of the corrected call:
#   if (!is.null(cl <- fixtypos(match.call(), sys.function(), "plot"))) return(eval.parent(cl))
# extra are the names that its ... passes on to other functions, e.g. the arguments of gcTMB() for
# refit(), which are known as well. The names in protect are never read as another name: by default
# the arguments of gcTMB() and update() that the function does not take, given by mistake to it (e.g.
# plot(fit, rform=...) for a misplaced parenthesis, or refit(fit, fixef=...) for update()), whose
# own messages say so, and in plot() the former argument name times. unused=TRUE, for a function whose
# ... takes nothing, warns about the arguments its ... got when no name changes (see warnunused)
fixtypos <- function(cl, fun, name, extra=character(0), protect=character(0), unused=FALSE){
  nm <- names(cl)
  if (is.null(nm) || length(nm) < 2) return(NULL)
  args <- nm[-1]
  known <- c(names(formals(fun)), extra)
  # gcTMB() and update.gcTMB() are missing only in the browser app of viewcurves(), which copies this file
  own <- unlist(lapply(c("gcTMB", "update.gcTMB"), function(f){
    f <- get0(f, mode="function")
    if (!is.null(f)) names(formals(f))
  }))
  protect <- c(protect, setdiff(own, known))
  fixed <- fixnames(args, setdiff(known, protect), name, protect=protect)
  if (identical(fixed, args)){
    # the arguments of ... in the call: those match.call() did not match to an argument of fun
    if (unused) warnunused(as.list(cl)[-1][!args %in% names(formals(fun))], name)
    return(NULL)
  }
  # the call keeps its function as called (e.g. plot, which dispatches again), so that a fit keeps
  # its call as written, e.g. gcTMB(...)
  names(cl)[-1] <- fixed
  cl
}

# the options of gcTMB, and the value of one of them: an option set under a misspelled name, or the
# other spelling of English (gcTMB.color), is read as the option it is closest to (see closestname),
# with a message once per session for a typo
gcTMBoptions <- c("gcTMB.colour", "gcTMB.palette", "gcTMB.palette.numeric", "gcTMB.parallel", "gcTMB.print.max")
optionnotes <- new.env(parent=emptyenv())
gcTMBoption <- function(name, default=NULL){
  v <- getOption(name)
  if (!is.null(v)) return(v)
  set <- names(options())
  set <- set[startsWith(tolower(set), "gctmb") & !(set %in% gcTMBoptions)]
  for (s in set){
    r <- tryCatch(closestname(s, gcTMBoptions, "option"), error=function(e) NULL)
    if (is.null(r) || r$name != name) next
    if (!r$spelling && is.null(optionnotes[[s]])){
      message("options(", s, ") was read as ", r$name)
      assign(s, TRUE, envir=optionnotes)
    }
    return(getOption(s))
  }
  default
}

# the error of R for arguments that a function does not have, for a function whose ... only catches
# misspelled argument names (see fixtypos)
unusedargs <- function(cl){
  dots <- match.call(sys.function(sys.parent()), cl, expand.dots=FALSE)$...
  if (length(dots) == 0) return(invisible(NULL))
  nm <- names(dots)
  if (is.null(nm)) nm <- rep("", length(dots))
  lab <- ifelse(nm == "", vapply(dots, deparse1, character(1)), paste(nm, "=", vapply(dots, deparse1, character(1))))
  stop(if (length(lab) == 1) "unused argument (" else "unused arguments (", paste(lab, collapse=", "), ")", call.=FALSE)
}

# a message when nsim, the number of bootstrap fits, is given to a function whose method (or test)
# does not bootstrap: arg is the name of that argument, e.g. "method", and value its value
nsimunused <- function(cl, arg, value){
  if (!("nsim" %in% names(cl)) || identical(value, "boot")) return(invisible(NULL))
  message("nsim is the number of bootstrap fits and is not used with ", arg, " = \"", value, "\"; did you mean ",
          arg, " = \"boot\"?")
  invisible(NULL)
}

# warning for arguments given in ... (dots, from match.call(expand.dots=FALSE)$...) to a method fun that
# does not use them, e.g. an argument of gcTMB() given to plot() by a misplaced parenthesis
warnunused <- function(dots, fun){
  if (length(dots) == 0) return(invisible(NULL))
  nm <- names(dots)
  if (is.null(nm)) nm <- rep("", length(dots))
  lab <- ifelse(nm == "", vapply(dots, function(d) deparse1(d, width.cutoff=40L), character(1)), nm)
  # gcTMB() is missing in the browser app of viewcurves(), which copies this file
  g <- get0("gcTMB", mode="function")
  fitarg <- nm[nm != "" & nm %in% if (!is.null(g)) names(formals(g))]
  warning(if (length(lab) == 1) "argument " else "arguments ", paste(lab, collapse=", "),
          if (length(lab) == 1) " is" else " are", " not used by ", fun, "()",
          if (length(fitarg) > 0) paste0("; ", paste(fitarg, collapse=", "), if (length(fitarg) == 1) " is an argument" else " are arguments",
                                         " of gcTMB(): check the parentheses"),
          call.=FALSE)
  invisible(NULL)
}
