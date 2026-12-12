# The viewcurves() app of the website article "Exploring observed curves", run in the browser by
# Shinylive (webR). export.R puts the source of viewcurves() (R/viewcurves.R), of its colours and theme
# (R/palette.R), of its handling of arguments and options (R/typos.R) and the data next to this
# file, since gcTMB, with its compiled TMB model, cannot be installed in the browser; viewcurves()
# itself needs only shiny and ggplot2.
library(shiny)
library(ggplot2)
source("palette.R", local=TRUE)
# the guessing of misspelled arguments and the options of gcTMB
source("typos.R", local=TRUE)
source("viewcurves.R", local=TRUE)
load("FabaHeights26.rda")

viewcurves(FabaHeights26, x=DAS, y=Height, id=Plant_ID, covariates=c(Genotype, Soil),
           output="html")
