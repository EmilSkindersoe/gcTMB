# Package index

## Fitting growth curves

- [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
  : Fit a growth curve
- [`gcTMBcontrol()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md)
  : Set control parameters for gcTMB
- [`gcTMBstart()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)
  : Starting values for a gcTMB model
- [`corAR1()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  [`corCAR1()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  [`corExp()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  [`corGaus()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  [`corARMA()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  : Autocorrelation of the residuals within groups
- [`varIdent()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
  [`varPower()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
  [`varConstPower()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
  [`varExp()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
  [`varPoly()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
  [`varComb()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
  : Variance functions for heteroscedastic residuals
- [`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
  : Refit a gcTMB model with other components
- [`update(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/update.gcTMB.md)
  : Set the parameters of a gcTMB fit
- [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
  : Convergence of a gcTMB fit

## Methods and extractors

- [`print(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  [`summary(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  [`print(`*`<summary.gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  [`logLik(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  [`nobs(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  [`df.residual(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  [`fitted(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  [`residuals(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  [`predict(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  [`coef(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  [`vcov(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  [`simulate(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  : gcTMB Methods
- [`fixef()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  [`ranef()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  [`VarCorr()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  [`sigma(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  [`corpars()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  [`varpars()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  : Extract the components of a gcTMB fit
- [`plot(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/plot.gcTMB.md)
  : Plots of gcTMB models: validation, fitted curves, variance function
  and correlation structure
- [`ACF()`](https://emilskindersoe.github.io/gcTMB/reference/ACF.md)
  [`print(`*`<gcTMBACF>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/ACF.md)
  [`plot(`*`<gcTMBACF>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/ACF.md)
  : Autocorrelation function of the residuals
- [`gcTMBpalette()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBpalette.md)
  [`scale_colour_gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBpalette.md)
  [`scale_color_gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBpalette.md)
  [`scale_fill_gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBpalette.md)
  [`theme_gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBpalette.md)
  : Colours and theme of the gcTMB plots
- [`criteria()`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md)
  : Model selection criteria
- [`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
  [`print(`*`<gcTMBmodels>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
  [`` `[`( ``*`<gcTMBmodels>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
  : Fit and compare several growth models
- [`plot(`*`<gcTMBmodels>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/plot.gcTMBmodels.md)
  : Plot of the curves of several growth models

## Exploring data

- [`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md)
  : Viewer of observed growth curves
- [`viewfit()`](https://emilskindersoe.github.io/gcTMB/reference/viewfit.md)
  : Explore the parameters of a fitted growth curve

## Inference

- [`anova(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md)
  : Likelihood ratio tests for gcTMB models
- [`drop1(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/drop1.gcTMB.md)
  : Drop single fixed-effect terms from a gcTMB model
- [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  [`print(`*`<gcTMBcreatemodel>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  [`summary(`*`<gcTMBcreatemodel>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  [`print(`*`<summary.gcTMBcreatemodel>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  : Build a gcTMB model by a selection algorithm
- [`confint(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/confint.gcTMB.md)
  [`confint(`*`<timetoTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/confint.gcTMB.md)
  : Confidence intervals for gcTMB models and times to reach a level of
  the asymptote
- [`profile(`*`<gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/profile.gcTMB.md)
  [`confint(`*`<profile.gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/profile.gcTMB.md)
  [`plot(`*`<profile.gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/profile.gcTMB.md)
  : Likelihood profiles of a gcTMB model
- [`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md)
  [`print(`*`<bootstrap.gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md)
  [`confint(`*`<bootstrap.gcTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md)
  : Parametric bootstrap of a gcTMB model
- [`gcTMB-parallel`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md)
  [`gcTMB_parallel`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md)
  : Parallel computation in gcTMB
- [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  [`print(`*`<partestTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  : Tests of the differences of a parameter between growth curves
- [`toLatex(`*`<partestTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/toLatex.partestTMB.md)
  : LaTeX table of the comparisons of partest
- [`summary(`*`<partestTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/summary.partestTMB.md)
  [`print(`*`<summary.partestTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/summary.partestTMB.md)
  : Summary of the comparisons of partest
- [`emmeans-gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/emmeans-gcTMB.md)
  [`recover_data.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/emmeans-gcTMB.md)
  [`emm_basis.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/emmeans-gcTMB.md)
  [`recover_data.estimatesTMB`](https://emilskindersoe.github.io/gcTMB/reference/emmeans-gcTMB.md)
  [`emm_basis.estimatesTMB`](https://emilskindersoe.github.io/gcTMB/reference/emmeans-gcTMB.md)
  : Estimated marginal means of a parameter with emmeans
- [`setvcov()`](https://emilskindersoe.github.io/gcTMB/reference/setvcov.md)
  : Set the covariance of the estimates of a fit

## Timing, maximum growth rates and areas under the curves

- [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  : Time to reach a level of the asymptote
- [`print(`*`<timetoTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/timetoTMB-methods.md)
  : timetoTMB Methods
- [`profile(`*`<timetoTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/profile.timetoTMB.md)
  : Likelihood profiles of times to reach a level of the asymptote
- [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  : Maximum growth rate and its timing
- [`print(`*`<maxrateTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/maxrateTMB-methods.md)
  : maxrateTMB Methods
- [`confint(`*`<maxrateTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/confint.maxrateTMB.md)
  : Confidence intervals for the maximum growth rate and its timing
- [`profile(`*`<maxrateTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/profile.maxrateTMB.md)
  : Profile likelihood of the maximum growth rate and its timing
- [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md) :
  Area under the growth curve between two times
- [`print(`*`<aucTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/aucTMB-methods.md)
  : aucTMB Methods
- [`confint(`*`<aucTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/confint.aucTMB.md)
  : Confidence intervals for the area under the curve
- [`profile(`*`<aucTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/profile.aucTMB.md)
  : Profile likelihood of the area under the curve
- [`coef(`*`<estimatesTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/estimatesTMB-methods.md)
  [`vcov(`*`<estimatesTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/estimatesTMB-methods.md)
  : Estimates and covariance of the results of maxrate, timeto and auc
- [`summary(`*`<maxrateTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/estimates-summary.md)
  [`summary(`*`<timetoTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/estimates-summary.md)
  [`summary(`*`<aucTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/estimates-summary.md)
  [`print(`*`<summary.estimatesTMB>`*`)`](https://emilskindersoe.github.io/gcTMB/reference/estimates-summary.md)
  : Summaries of the maximum growth rate, times to reach levels and
  areas under the curves

## Data

- [`FabaHeights25`](https://emilskindersoe.github.io/gcTMB/reference/FabaHeights25.md)
  : Heights of faba bean plants
- [`FabaHeights26`](https://emilskindersoe.github.io/gcTMB/reference/FabaHeights26.md)
  : Heights of faba bean plants in a field trial
- [`FabaFlowers26`](https://emilskindersoe.github.io/gcTMB/reference/FabaFlowers26.md)
  : Flower and pod counts of faba bean plants in a field trial
- [`FabaNodes26`](https://emilskindersoe.github.io/gcTMB/reference/FabaNodes26.md)
  : Flowers and pods per node of faba bean plants in a field trial
- [`FabaCounts23`](https://emilskindersoe.github.io/gcTMB/reference/FabaCounts23.md)
  : Flower and pod counts of faba bean plants
- [`BerkeleyGrowth`](https://emilskindersoe.github.io/gcTMB/reference/BerkeleyGrowth.md)
  : Heights and weights of children in the Berkeley Child Guidance Study
- [`PineHeightDiameter`](https://emilskindersoe.github.io/gcTMB/reference/PineHeightDiameter.md)
  : Heights and diameters of Scots pine trees
- [`SorghumMaize`](https://emilskindersoe.github.io/gcTMB/reference/SorghumMaize.md)
  : Biomass of sorghum and maize
- [`TumourGrowth`](https://emilskindersoe.github.io/gcTMB/reference/TumourGrowth.md)
  : Growth of breast tumours in mice

## Package

- [`gcTMB-package`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-package.md)
  : gcTMB: Fitting Growth Curves Using the Template Model Builder
