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
for (f in files){
  message("Rendering ", f)
  t0 <- Sys.time()
  callr::r(function(f) rmarkdown::render(f, output_format="pdf_document", output_dir="vignettes", quiet=TRUE,
                                         envir=new.env()), args=list(f=normalizePath(f)), show=TRUE)
  message("  done in ", format(round(Sys.time() - t0)))
}
