# Small helpers for printing shared by the print and summary methods

# text wrapped to the width of the console (getOption("width")): the pieces of ... pasted together,
# each line of the result (split at "\n") wrapped on its own, its continuation lines indented by
# exdent; empty lines and a final newline are kept. wraptext returns the text, catwrap prints it as
# cat(..., sep="") would
wraptext <- function(..., exdent=0){
  s <- paste0(...)
  if (!nzchar(s)) return(s)
  lines <- strsplit(s, "\n", fixed=TRUE)[[1]]
  out <- unlist(lapply(lines, function(l)
    if (!nzchar(trimws(l))) "" else strwrap(l, width=getOption("width") - 1, exdent=exdent,
                                            indent=nchar(l) - nchar(sub("^ +", "", l)))))
  paste0(paste(out, collapse="\n"), if (grepl("\n$", s)) "\n")
}
catwrap <- function(..., exdent=0) cat(wraptext(..., exdent=exdent))
# a line of an aligned list, printed: the prefix as it is (e.g. a padded label), then text wrapped to
# the rest of the width, its continuation lines indented to the end of the prefix
catprefixed <- function(prefix, text){
  l <- strwrap(text, width=max(20, getOption("width") - 1 - nchar(prefix)))
  if (length(l) == 0) l <- ""
  cat(paste0(c(prefix, rep(strrep(" ", nchar(prefix)), length(l) - 1)), l), sep="\n")
}

# the number of rows the print methods show: n, or by default the option gcTMB.print.max (100 unless
# set), at most the total
printrows <- function(n, total){
  if (is.null(n)) n <- gcTMBoption("gcTMB.print.max", 100)
  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n < 0) stop("n must be a non-negative number, or Inf for all rows.")
  as.integer(min(total, floor(n)))
}

# the footer of a print method that left rows out: how many, and how to see or extract them all; get
# names the functions that return all of them, extra adds a note on the rows left out
printomitted <- function(shown, total, what="rows", get=NULL, extra=NULL){
  if (shown >= total) return(invisible())
  cat("\n... ", total - shown, " more ", what, " not shown (", shown, " of ", total, ")", extra, ".\n",
      "Use print(x, n = Inf) to show all of them, or options(gcTMB.print.max = Inf) for all printing",
      if (!is.null(get)) paste(";\n", get, sep=""), ".\n", sep="")
  invisible()
}

# variance components (standard deviations of the random effects, parameters of the variance function and
# the correlation structure) for printing: two decimals each, and two significant digits
# for those that would round to 0.00 without being zero (e.g. on a log link)
dec2text <- function(s){
  vapply(s, function(v){
    if (!is.finite(v)) return(format(v))
    if (v != 0 && abs(v) < 0.005) formatC(v, digits=2, format="g") else formatC(v, digits=2, format="f")
  }, character(1))
}
