# Renders the PDF versions of the vignettes, vignettes/<name>.pdf, which are committed so that they can
# be read on GitHub. Run from the package folder, with the current version of gcTMB installed
# (e.g. devtools::install()), whenever a vignette or the output it shows changes:
#   Rscript tools/render-vignette-pdfs.R            all vignettes
#   Rscript tools/render-vignette-pdfs.R simulation  only vignettes/simulation.Rmd
# Each vignette is rendered in its own R process, so that no object of one vignette leaks into another.
args <- commandArgs(trailingOnly=TRUE)
files <- list.files("vignettes", pattern="[.][Rr]md$", full.names=TRUE)
files <- files[!duplicated(tolower(files))]
if (length(args) > 0) files <- files[tools::file_path_sans_ext(basename(files)) %in% args]
if (length(files) == 0) stop("no vignette found; run from the package folder.")
installed <- as.character(utils::packageVersion("gcTMB"))
source <- read.dcf("DESCRIPTION", fields="Version")[1, 1]
if (installed != source) stop("gcTMB ", installed, " is installed but the source is ", source, "; install it first.")
# The printed output keeps the colours of gcTMB (options(gcTMB.colour = TRUE), as on the pkgdown
# website): each vignette is rendered to LaTeX, the ANSI colour codes of its output are turned into
# \textcolor and \textbf, and the LaTeX is then compiled to the PDF. The content is not changed.
ansicolours <- c("31"="0.80,0.00,0.00", "32"="0.00,0.55,0.00", "33"="0.70,0.55,0.00", "35"="0.65,0.00,0.65",
                 "36"="0.00,0.55,0.65", "90"="0.50,0.50,0.50", "38;5;208"="1.00,0.53,0.00")
ansi2latex <- function(tex){
  x <- readLines(tex, encoding="UTF-8")
  esc <- "\033\\[([0-9;]*)m"
  active <- character(0)   # the codes in effect, carried over to the next line of the same output
  open <- function(codes) paste0(vapply(codes, function(k) if (k == "1") "\\textbf{" else
    paste0("\\textcolor{ansi", gsub(";", "", k, fixed=TRUE), "}{"), ""), collapse="")
  for (i in seq_along(x)){
    if (!grepl("\033", x[i], fixed=TRUE)){
      if (!startsWith(x[i], "\\CommentTok{")) active <- character(0)
      next
    }
    # the line within its \CommentTok{...}: the colour of the line before goes on
    pre <- if (startsWith(x[i], "\\CommentTok{")) "\\CommentTok{" else ""
    body <- substring(x[i], nchar(pre) + 1)
    parts <- strsplit(body, esc, perl=TRUE)[[1]]
    codes <- regmatches(body, gregexpr(esc, body, perl=TRUE))[[1]]
    out <- paste0(pre, open(active), parts[1])
    for (j in seq_along(codes)){
      k <- sub(esc, "\\1", codes[j], perl=TRUE)
      if (k %in% c("", "0")){
        out <- paste0(out, strrep("}", length(active)))
        active <- character(0)
      } else {
        ks <- if (startsWith(k, "38;5;")) k else strsplit(k, ";", fixed=TRUE)[[1]]
        ks <- ks[ks %in% c("1", names(ansicolours))]
        out <- paste0(out, open(ks))
        active <- c(active, ks)
      }
      out <- paste0(out, if (j + 1 <= length(parts)) parts[j + 1] else "")
    }
    # closed before the closing brace of \CommentTok, reopened on the next line
    if (length(active) > 0) out <- if (nzchar(pre)) sub("\\}$", paste0(strrep("}", length(active)), "}"), out)
                                   else paste0(out, strrep("}", length(active)))
    x[i] <- out
  }
  if (any(grepl("\033", x, fixed=TRUE))) stop("ANSI codes left in ", tex)
  # the colours, defined before the document starts
  b <- grep("^\\\\begin\\{document\\}", x)[1]
  x <- append(x, paste0("\\definecolor{ansi", gsub(";", "", names(ansicolours), fixed=TRUE), "}{rgb}{", ansicolours, "}"), b - 1)
  writeLines(x, tex, useBytes=TRUE)
}
render1 <- function(f, ansi2latex, ansicolours){
  options(gcTMB.colour=TRUE)
  opts <- rmarkdown::default_output_format(f)$options
  fmt <- do.call(rmarkdown::latex_document, opts[setdiff(names(opts), "keep_tex")])
  tex <- rmarkdown::render(f, output_format=fmt, output_dir=dirname(f), quiet=TRUE, envir=new.env())
  figs <- file.path(dirname(tex), paste0(tools::file_path_sans_ext(basename(tex)), "_files"))
  on.exit(unlink(c(tex, figs), recursive=TRUE), add=TRUE)
  environment(ansi2latex) <- environment()
  ansi2latex(tex)
  xfun::in_dir(dirname(tex), tinytex::latexmk(basename(tex), engine=fmt$pandoc$latex_engine))
}
for (f in files){
  message("Rendering ", f)
  t0 <- Sys.time()
  callr::r(render1, args=list(f=normalizePath(f), ansi2latex=ansi2latex, ansicolours=ansicolours), show=TRUE)
  message("  done in ", format(round(Sys.time() - t0)))
}
