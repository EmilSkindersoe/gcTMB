# The two model searches of the vignette model-building.Rmd, SCM+ and SAMBA on FabaHeights26, which
# take hours: run once with the current version of gcTMB installed, and the vignette reads the results.
#   Rscript tools/model-building-fits.R scm [ncores]
#   Rscript tools/model-building-fits.R samba
# Each result is saved in vignettes/model-building-<method>.rds, with the fits without their TMB
# objects (external pointers do not survive saveRDS) and what is needed to build them again
# (gcTMB:::rebuildfit), as fitmodels() does with the fits of parallel workers.
library(gcTMB)
args <- commandArgs(trailingOnly=TRUE)
method <- match.arg(args[1], c("scm", "samba"))
ncores <- if (length(args) > 1) as.integer(args[2]) else 8L

# the candidate relations: the full factorial of the design on the three parameters with random effects
covs <- b1 + b2 + b5 ~ Genotype * Treatment * Soil

# a fit without its TMB object, with the spec to build it again
stripfit <- function(fit){
  if (is.null(fit)) return(NULL)
  spec <- gcTMB:::refitspec(fit)
  fit$obj <- NULL
  if (!is.null(fit$sdrl)) fit$sdrl$env <- NULL
  list(fit=fit, spec=spec)
}

t0 <- Sys.time()
if (method == "scm"){
  # SCM+: the residual structures and the correlated random effects are assumed, only the
  # covariates are searched
  base <- gcTMB(Height ~ DAS, data=FabaHeights26, fix=c(b5=FALSE),
                rform=b1 + b2 + b5 ~ 1 | Plant_ID,
                variance=varIdent(form=~ 1 | DAS), correlation=corCAR1(form=~ DAS | Plant_ID),
                control=gcTMBcontrol(restart=TRUE))
  cm <- createmodel(base, method="scm+", covariates=covs, ncores=ncores, progress=FALSE)
} else {
  # SAMBA: from uncorrelated random effects and residuals of constant variance; it selects the
  # covariates, the correlations of the random effects, the variance function and the
  # autocorrelation of the residuals
  base <- gcTMB(Height ~ DAS, data=FabaHeights26, fix=c(b5=FALSE),
                rform=list(b1 ~ 1 | Plant_ID, b2 ~ 1 | Plant_ID, b5 ~ 1 | Plant_ID),
                control=gcTMBcontrol(restart=TRUE))
  set.seed(2026)
  cm <- createmodel(base, method="samba", covariates=covs,
                    variances=list(ident=varIdent(form=~ 1 | DAS), power=varPower(), exp=varExp()),
                    correlations=list(CAR1=corCAR1(form=~ DAS | Plant_ID),
                                      exp.nugget=corExp(form=~ DAS | Plant_ID, nugget=TRUE)),
                    progress=FALSE)
}
runtime <- difftime(Sys.time(), t0, units="mins")
print(cm)

cm$fit <- stripfit(cm$fit)
if (!is.null(cm$identified)) cm$identified <- stripfit(cm$identified)
out <- list(result=cm, base=stripfit(base), runtime=runtime, version=as.character(packageVersion("gcTMB")),
            date=Sys.Date())
saveRDS(out, file.path("vignettes", paste0("model-building-", method, ".rds")))
cat("Saved after", format(runtime), "\n")
