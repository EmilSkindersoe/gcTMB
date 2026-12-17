# Changelog

## gcTMB 0.2.17

- New [`summary()`](https://rdrr.io/r/base/summary.html) of a
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  result: the history of the selection. For each round, step or
  iteration, it lists the candidate models with their test, screening
  p-value or criterion, and what became of each one: taken (dropped,
  added, removed or selected), discarded, refit failed, or not fitted
  (not tried, screened out, or already on the path). In a console that
  shows colours, these are green, red, yellow and grey. `top` limits the
  candidates shown per step (10 by default), and the table of all of
  them is in `$history`.
- [`emmeans::emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html)
  and
  [`emmeans::ref_grid()`](https://rvlenth.github.io/emmeans/reference/ref_grid.html)
  take a `gcTMB` fit, one parameter of the curve at a time:
  `emmeans(fit, ~ Genotype, parm = "b1")` gives the asymptote of each
  genotype, with random effects at zero, as in
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md).
  [`pairs()`](https://rdrr.io/r/graphics/pairs.html),
  [`contrast()`](https://rvlenth.github.io/emmeans/reference/contrast.html)
  and the rest of emmeans work on it, and `type = "response"` undoes the
  link of the parameter (including “logm1”). Tukey contrasts of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  correspond to [`pairs()`](https://rdrr.io/r/graphics/pairs.html), and
  `contrasts = "rest"` to `contrast(..., "del.eff")`, with the same
  estimates and standard errors. See
  [`?"emmeans-gcTMB"`](https://emilskindersoe.github.io/gcTMB/reference/emmeans-gcTMB.md).
  emmeans is suggested, not required.
- [`emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html)
  also takes the results of
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  and
  [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md):
  the estimates of their curves with their covariance, with the levels,
  quantities or intervals as a factor of the grid, e.g.
  `emmeans(auc(fit), ~ Genotype | Soil)`. The averages and contrasts are
  those of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  for these objects.
- [`print()`](https://rdrr.io/r/base/print.html) of a
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  result gives AIC, BIC and BICc on the path as their change from the
  step before (`dAIC`, `dBIC`, `dBICc`, negative when the step lowered
  the criterion); `$path` keeps the values.
- With `cld = TRUE`, [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  list the curves from the largest estimate to the smallest, so that the
  letter “a” comes first, as `cld()` of multcomp.
  [`summary()`](https://rdrr.io/r/base/summary.html) now shows the
  letters too, in the table of the curves compared.
- The titles, notes and footnotes of the printed results
  ([`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  and its [`summary()`](https://rdrr.io/r/base/summary.html),
  [`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md),
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  and its [`summary()`](https://rdrr.io/r/base/summary.html),
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
  [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md) and
  their summaries, [`summary()`](https://rdrr.io/r/base/summary.html) of
  a fit) wrap to the width of the console (`getOption("width")`) instead
  of running past it. The long candidates of
  [`summary()`](https://rdrr.io/r/base/summary.html) of a
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  result wrap within their column.
- New vignettes: *Building a model: SCM and SAMBA*
  ([`vignette("model-building")`](https://emilskindersoe.github.io/gcTMB/articles/model-building.md)),
  which compares SCM+ and SAMBA on `FabaHeights26`, and *Comparing
  curves with emmeans*
  ([`vignette("emmeans")`](https://emilskindersoe.github.io/gcTMB/articles/emmeans.md)).

## gcTMB 0.2.16

- New correlation structure `corARMA(p, q)`, the autoregressive-moving
  average process of nlme at integer times (or positions), with the same
  parameterisation through partial autocorrelations (nlme’s `corARMA`
  objects are accepted too). Its coefficients are in
  [`corpars()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  as `Phi1`, …, `Theta1`, …, and `update(fit, corpar = )` takes them.
- [`corARMA()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  with vectors `p` and `q`, e.g. `p = 0:2, q = 0:1`, makes
  [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
  fit the model once for each combination of the orders and return their
  comparison, a `gcTMBmodels` object as from
  [`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md),
  with ARMA(0, 0) as the fit without correlation. Each combination is
  fitted once, orders with more parameters than the largest lag within
  the groups are left out, and a fit whose autoregressive and moving
  average roots nearly cancel is marked redundant and not ranked. A grid
  is expensive and can be unstable on large models; keep it small.
- [`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
  takes a list of correlation structures, one for each model.
- New
  [`ACF()`](https://emilskindersoe.github.io/gcTMB/reference/ACF.md):
  the autocorrelation and partial autocorrelation functions of the
  residuals within groups, at integer lags (times or positions), with
  the autocorrelations of the fitted structure, and a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method. It
  also works as a method of nlme’s
  [`ACF()`](https://emilskindersoe.github.io/gcTMB/reference/ACF.md).
- SAMBA (`createmodel(method = "samba")`) takes a grid of ARMA orders
  among the candidate `correlations`, e.g.
  `correlations = list(corARMA(form = ~ 1 | Plant_ID, p = 0:2, q = 0:1))`.
- The help of [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  now says that the degrees of freedom of the Bonferroni outlier test
  count all the estimated parameters, as the code does.

## gcTMB 0.2.15

- The verbose messages of
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  (and of [`drop1()`](https://rdrr.io/r/stats/add1.html) rounds in
  `method = "drop"`) about refits that failed or did not converge are
  grouped: how many, then one line per reason
  (e.g. `false convergence (8)`, `Hessian not positive definite`, with
  the parameters in the flat directions shared by the refits of the
  line) listing the terms it hit, instead of the full reasons of every
  refit. The full reasons stay in the attribute `"reasons"` of the step
  tables.

- `createmodel(method = "cossac")` and `method = "samba"` assume a
  single level of random effects, one grouping factor, as the methods
  do. A model with several, e.g. random effects of plants and of plots,
  or `| Plot_ID/Plant_ID`, is an error: before, they screened only the
  term with the most levels and left out the others, so that the effects
  of plot covariates, carried by the plot random effects, could be
  missed. Select the covariates on a model with one grouping factor and
  add the other levels to the result, or use `method = "scm"` or
  `"scm+"`.

- `createmodel(method = "samba")` follows Prague & Lavielle (2022), with
  two extensions: interactions among the candidate relations, and the
  correlation of the residuals. All components are selected by
  `criterion`, BICc by default (or AIC or BIC); `criterion = "p"` and
  the final backward elimination by refits are gone. Each iteration
  draws the random effects, selects the covariates, the blocks of
  correlated random effects (none in the first iteration, at most k
  random effects in iteration k) and the residual model from the draws,
  and fits the selected model once (no more refits of the three best
  residual models). The search stops when the draws select the current
  model again, and the result is the last model, not the one with the
  smallest criterion on the path. The residual error models are by
  default those of the paper that gcTMB has (constant, proportional,
  combined1 and exponential; combined2 is not available), and the
  residual model of the fit given is always a candidate. New arguments
  `variances` and `correlations` give your own candidates, e.g.
  `variances = list(varPower(), varIdent(form = ~ 1 | DAS))`. The
  correlation of the residuals is selected among uncorrelated residuals,
  the correlation of the fit given, and by default `corCAR1` in the time
  variable within the grouping factor of the random effects (e.g.
  `corCAR1(form = ~ DAS | Plant_ID)`), or the candidates of
  `correlations`. Without a time in its form, a correlation is measured
  in the order of the observations in the draws too, as in the fit.
  `p.forward` and `p.backward` are now only the thresholds of
  `followup`, 0.05 and 0.01 by default. This changes the models SAMBA
  selects.

- `createmodel(method = "cossac")` uses the thresholds of Ayral et al.

  2021. and Monolix, additions at p \< 0.05 and removals at p \> 0.01
        (before 0.01 and 0.001), and no longer ends with a final
        backward elimination by refits. This changes the models COSSAC
        selects.

- BICc follows Delattre, Lavielle and Poursat (2014): log N for every
  free coefficient of a parameter with random effects and for each
  variance of the random effects, log n for the rest. Before, a
  coefficient of a covariate that varies within the individuals counted
  log n. For models with several grouping factors the rule is applied
  per parameter, with N the levels of its random effect term with the
  fewest.

- [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  no longer keeps the refits of its steps in the attribute `"fits"` of
  the step tables (`$drop1` and `$steps`), which made its result large
  and the search slower. The tables keep the `fform` of each refit in
  the attribute `"fforms"`, and the path its `fform`;
  [`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
  gives back any model,
  e.g. `refit(fit, fform = eval(str2lang(cm$path$fform[2])))`. The
  result keeps the final model (`$fit`) and, for COSSAC and SAMBA, the
  model they identified (`$identified`).
  [`drop1()`](https://rdrr.io/r/stats/add1.html) itself still returns
  its refits.

- The results of
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md)
  share the class `estimatesTMB`, with one
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  method for all three (help page
  [`?"estimatesTMB-methods"`](https://emilskindersoe.github.io/gcTMB/reference/estimatesTMB-methods.md));
  they work as before.

## gcTMB 0.2.14

- The argument `covariates` of
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  also takes a character vector of terms, each a candidate on every
  estimated parameter, e.g.
  `c("Genotype", "Soil", "Treatment", "Soil:Treatment", "Genotype:Treatment")`
  for all but the Genotype:Soil interaction; `"b1: Soil"` is a candidate
  on that parameter only. `exploratory` takes the same form.
- A term of `mechanistic` that is not in `fform` of the model no longer
  gives an error:
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  adds it to the base model, with the terms it contains, by a refit from
  the estimates, warns, and starts the selection from that model. A
  mechanistic term on a fixed parameter is an error.
- `progress` defaults to TRUE instead of
  [`interactive()`](https://rdrr.io/r/base/interactive.html) in all
  functions that have it
  ([`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md),
  [`drop1()`](https://rdrr.io/r/stats/add1.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md),
  [`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
  and the [`profile()`](https://rdrr.io/r/stats/profile.html) methods),
  and so does `verbose` of
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md):
  the progress is reported also when the code is run as a script, and
  `FALSE` turns it off. No progress bar is drawn while a document is
  knitted, where it could not redraw itself.
- New argument `ncores` of
  [`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md),
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`drop1()`](https://rdrr.io/r/stats/add1.html) and
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md):
  the number of background workers for the fits of the call, whatever
  the plan of future and the option `gcTMB.parallel`; `ncores = 1` runs
  them one after another without asking. In
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  the workers are started once and kept for all its rounds of refits.
  Without `ncores`,
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  still asks for each round that would take more than a minute, judged
  from the current model, so that parallel refits are offered once the
  model has grown slow to fit. `confint(method = "boot")` and the other
  functions with a `boot` argument take
  `boot = bootstrap(fit, ncores = 8)`.
- After the question whether to run long series of fits in parallel was
  answered no, gcTMB does not ask again in the session (before, only “n
  always” did); `ncores` or `options(gcTMB.parallel = ...)` still run
  fits in parallel.
- In SCM, an interaction among the first-stage candidates that contains
  an `exploratory` term is now searched with the exploratory relations;
  before, it could never enter.
- `verbose` of
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  says why a refit is not used (its error, or the reasons of
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)),
  and SAMBA lists its candidate models before refitting them and the
  outcome of each (its BICc, or why it failed).
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) with
  `type = "validation1"` (the default) draws only its three residual
  graphs, in a row (`ncol` changes that), no longer the curves, which
  `type = "curves"` draws. The help page explains how to read the
  semivariograms of `type = "correlation"`, and the role of the
  normalized residuals there.
- SAMBA writes uncorrelated random effects with the double bar, e.g.
  `b1 + b2 ~ 1 || Plant_ID`, instead of a list of formulas.
- The vignette *Building a model: SCM and SAMBA* runs SCM+ and SAMBA on
  the same data and compares them, explains `covariates` as the scope of
  the search, and shows how SAMBA builds the random effects and the
  residual structure, which candidates it tries, and how to build them
  by hand.

## gcTMB 0.2.13

- [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  gains `method = "cossac"` (Ayral et al. 2021) and `method = "samba"`
  (Prague & Lavielle 2022), for models with random effects. Both draw
  the random effects from their conditional distribution (averaged over
  `nsamples` draws, default 10), which takes no refit. The draws are
  random: use [`set.seed()`](https://rdrr.io/r/base/Random.html) for a
  reproducible path.
  - COSSAC alternates backward and forward steps, trying the relations
    of `covariates` one at a time in the order of their tests on the
    random effects (thresholds `p.screen`, default 0.3 forward and 0.01
    backward), and accepting the first that passes the likelihood ratio
    test or lowers `criterion`.
  - SAMBA selects in each iteration, from the draws, the covariates of
    each parameter with random effects (by a linear regression of the
    drawn individual parameters, with the hierarchy of interactions),
    the blocks of correlated random effects, and the variance function
    (constant, `varPower`, `varConstPower`, lognormal) with the
    correlation of the residuals (none, `corCAR1`, `corExp` or `corGaus`
    with or without a nugget); the best residual models are confirmed by
    refits. It stops when the selection repeats. The new argument
    `components` chooses what it selects.
  - Both are as conservative as SCM: relations enter at p \< 0.01 (for
    SAMBA, the penalty of the regression is the quantile of that test)
    and a final backward elimination by refits removes those with p \>
    0.001; the structures, not all nested, are chosen by BICc.
  - The relations on parameters without random effects cannot be
    informed by the draws and are left out, with a warning;
    `followup = "scm+"` (or `"scm"`) searches them by SCM+ from the
    model that COSSAC or SAMBA identified. `$identified` keeps that
    model, and `verbose` reports it.
- The argument `trace` of
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  is now called `verbose`; `trace` still works, with a warning.
- The print of a SAMBA result lists the changes of each iteration below
  the path, which no longer becomes too wide for the console. The long
  lines of the print of
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  and the messages of `verbose` for COSSAC and SAMBA are wrapped to the
  width of the console.
- A variance function that is 0 at some observations, or can become 0
  there (e.g. `varPower(form = ~ fitted(.))` where a truncated curve is
  0, at its start `b4`), gives a warning at the starting values or at
  the estimates. The fit is not stopped: the optimiser is left to try,
  and may still find an informative fit. `varPower` and `varConstPower`
  now give `|v|^power` of 0 (1 for the power 0) where `v = 0`, with
  finite derivatives, instead of NaN. SAMBA no longer leaves out
  `varPower` when the curve is 0 at some observations.
- New vignette *Building a model: SCM and SAMBA*
  ([`vignette("model-building")`](https://emilskindersoe.github.io/gcTMB/articles/model-building.md)):
  SCM and SCM+ for a model with fixed effects (`SorghumMaize`) and SAMBA
  for a mixed model (a subset of `FabaHeights26`).
- The app of
  [`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md)
  can step through the values of an `id` column with fewer values than
  there are individuals, e.g. the plots of `id = c(Plot_ID, Plant_ID)`:
  “Step through” chooses the level, and the selected plot shows all its
  plants together, each still a curve of its own, with their growth
  rates. Changing the level keeps the place (a plant moves to its plot,
  a plot to its first plant). The default stays the individuals.

## gcTMB 0.2.12

- [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  gains `method = "scm"` and `method = "scm+"`, stepwise covariate
  modelling: forward inclusion of the candidate parameter-covariate
  relations of the new argument `covariates`
  (e.g. `covariates = ~ Soil + Treatment`, or `b1 + b2 ~ Soil`), the one
  with the smallest likelihood ratio p-value below `p.forward` in each
  step, then backward elimination of the added relations with a p-value
  above `p.backward` (by default 0.01 and 0.001, as Svensson & Jonsson
  2022). `"scm+"` adds their adaptive scope reduction: from the second
  forward step on, the candidates not significant in an earlier step are
  set aside and tried again together once the search ends, which saves
  refits. The relations of the new argument `exploratory` are searched
  after the others. An interaction is tried only once the terms it
  contains are in the model on its parameter. The terms of `fform` form
  the base model and stay, apart from candidates already in `fform`,
  which can be removed. The path shows each step (`forward`, `retest` or
  `backward`), and `$steps` holds the table of each step.

## gcTMB 0.2.11

- Misspelled argument names are read as the argument they are closest
  to, with a message, e.g. `gcTMB(..., modle = "hill")` as `model` and
  `plot(fit, tpye = "curves")` as `type`: a name one letter from an
  argument (two letters, e.g. two letters swapped, for names of four or
  more letters). A name equally close to two arguments is an error that
  names both, and a name close to none is reported as before. This holds
  for
  [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md),
  its `control` list,
  [`gcTMBcontrol()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md),
  [`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md)
  and the methods of gcTMB,
  e.g. [`summary()`](https://rdrr.io/r/base/summary.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`drop1()`](https://rdrr.io/r/stats/add1.html),
  [`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
  and
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md).
  Before, a misspelled argument of
  [`drop1()`](https://rdrr.io/r/stats/add1.html),
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  or a print method was ignored without a word. An argument of
  [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
  or [`update()`](https://rdrr.io/r/stats/update.html) given to another
  function, e.g. `plot(fit, rform = ...)` from a misplaced parenthesis,
  is never read as another argument, and still gets its own message.
- British and American spellings are both accepted, without a message:
  `viewcurves(color = )`, `gcTMBcontrol(optimizer = )` and
  `options(gcTMB.color = )`.
- Options of gcTMB set under a misspelled name, e.g.
  `options(gcTMB.paralel = TRUE)`, are read as the option they are
  closest to, with a message once per session.
- The progress bar of series of fits says “original fit took” for the
  time of the fit that is refitted, instead of “fit:”.
- [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`anova()`](https://rdrr.io/r/stats/anova.html) and
  [`drop1()`](https://rdrr.io/r/stats/add1.html) ask whether `"boot"`
  was meant when `nsim`, the number of bootstrap fits, is given with a
  method or test that does not bootstrap.

## gcTMB 0.2.10

- `viewcurves(output = "jpeg")` gains `rows` and `cols`, which split the
  graphs of the curves and growth rates into panels by a covariate, e.g.
  `rows = Treatment, cols = Soil`, and `means`, which draws the mean
  curve of each colour group in each panel over the fainter individual
  curves (`means = TRUE`) or alone (`means = "only"`). A mean is taken
  at the times at which at least half of the individuals of its group
  are observed. The app (`output = "html"`) is unchanged, as it shows
  one individual at a time.

## gcTMB 0.2.9

- [`anova()`](https://rdrr.io/r/stats/anova.html) warns when the models
  differ in `b1type`, e.g. a fit with `b1type = "rate"` against one with
  b1 the asymptote: the covariates and random effects of b1 then act on
  different scales, so the models are generally not nested and the
  likelihood ratio test does not hold. Compare models with the same
  `b1type`, e.g. after `refit(fit, b1type = "rate")`, or by their AIC.
- `verbose` shows a stop without convergence at a finite likelihood,
  e.g. false convergence (8) or the iteration limit, in orange instead
  of red: it is a warning, and the fit may well be at the maximum. Red
  is kept for a fit that failed or whose likelihood is not finite.
- With `control = list(restart = TRUE)`, `verbose` says when the restart
  barely changed the log-likelihood (by less than `lltol` of
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md),
  with a gradient of at most its `restartgradtol`): the optimum seems to
  have been found, and
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
  accepts the fit.
- Long series of fits
  ([`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md),
  [`anova()`](https://rdrr.io/r/stats/anova.html) and
  [`drop1()`](https://rdrr.io/r/stats/add1.html) with `test = "boot"`,
  [`drop1()`](https://rdrr.io/r/stats/add1.html),
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md))
  without a parallel plan now offer to run in parallel: when the first
  fit shows that all of them would take more than a minute, an
  interactive session asks whether to run the rest on the number of
  cores less one, on a given number of workers, or one after another,
  optionally for the rest of the session. The option `gcTMB.parallel`
  (`TRUE`, `FALSE` or a number of workers) answers in advance, also in
  scripts. gcTMB starts these workers and closes them afterwards. See
  [`?gcTMB_parallel`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md).
- Stopping long series of fits (Esc, or the Stop button of RStudio) is
  safe in parallel: the fits go to the workers a few at a time and the
  session waits for them in R, so an interrupt lands at once, the
  running fits are cancelled and gcTMB’s own workers are closed.
  [`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md)
  and `test = "boot"` of [`anova()`](https://rdrr.io/r/stats/anova.html)
  and [`drop1()`](https://rdrr.io/r/stats/add1.html) then return their
  results from the fits that were finished, with a warning; the other
  functions stop with an error.
- A fit keeps its runtime in `fit$runtime` (seconds in all, and of the
  optimisation alone).
  [`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md),
  `anova(test = "boot")` and
  [`drop1()`](https://rdrr.io/r/stats/add1.html) use it to offer
  parallel fits before the first fit.
- A new progress bar for long series of fits, in parallel too: the fits
  done, the time per fit against the fit refitted, the time left and the
  number of failed fits. It is coloured by the share of failed fits
  (green, orange from 5%, red from 25%), and the time per fit by how
  much slower the refits are than the original fit. It no longer needs
  progressr; future.apply and progressr are no longer suggested
  packages, and parallel fits need only future.

## gcTMB 0.2.8

- [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  gains `subset`, a logical expression that selects the curves compared
  among the default ones, e.g.
  `subset = Soil == "Loamy" & Genotype %in% c("Lynx", "Melodie")`
  instead of a `newdata` built with
  [`expand.grid()`](https://rdrr.io/r/base/expand.grid.html).
- `newdata` is now the last argument of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md).
- [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  with `contrasts = "rest"` warns when the curves of a family differ in
  more than one covariate, e.g. genotype and treatment: the mean of the
  other curves then mixes the levels of all of them.

## gcTMB 0.2.7

- [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  gains `interaction = TRUE`: interaction contrasts, the contrasts of
  the curves within each group of `by` compared between the groups,
  e.g. whether the drought changes one genotype differently from the
  others (`contrasts = "rest"`, `ref = as.list(1:4)`,
  `by = "Treatment"`). With Dunnett’s contrasts they are the interaction
  coefficients of the fit.
- `ref` of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  takes an unnamed list of several references, whose contrasts form one
  family for the adjustment, e.g. each curve against the mean of the
  others. A named list is still one reference given by covariate.
- The argument `interaction` of
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md)
  is renamed `pinteractions` (p for print), as `interaction` of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  now means interaction contrasts.
- `contrasts` is now the second argument of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md),
  right after the object, before `newdata`: a call that gave `newdata`
  by position must name it.
- Fixed: a
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  result without `by` could have its groups read from the attribute
  `bynames` (partial matching of attribute names).

## gcTMB 0.2.6

- [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md)
  gain `interaction = FALSE`. For the default curves of two or more
  categorical covariates, the interactions of the times, rates and areas
  are still estimated, but
  [`summary()`](https://rdrr.io/r/base/summary.html) no longer shows or
  tests them, and
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  compares the main effects: the levels of each covariate averaged over
  the others, each covariate a family of its own. `interaction = TRUE`
  shows the two-way interactions in
  [`summary()`](https://rdrr.io/r/base/summary.html) and makes
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  compare all the curves and test the two-way interactions.
- The help page of
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  explains why the interactions of `tmax` are exactly zero, with NA
  tests, in a model without interactions on b2.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html):
  `outliers = TRUE` labels the observations that a Bonferroni outlier
  test flags (t distribution for the gaussian and lognormal families,
  normal otherwise), `outliers = FALSE` none. Models without random
  effects now label their outliers too, by row name.
- `plot(type = "validation2")` labels the levels with the largest random
  effects in each QQ plot, as many as `outliers` (one for `TRUE`).
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the
  covariate with the fewest levels now sets the line types and point
  shapes (the first alphabetically on a tie), and the others the
  colours.
- [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  formats the numbers of each block of its table separately.
- [`predict()`](https://rdrr.io/r/stats/predict.html) computes the
  standard errors and confidence intervals of the curves and growth
  rates (`deriv`) in one evaluation of the template instead of one pass
  over the whole likelihood per prediction, with the same results:
  `plot(type = "curves")` of a FabaHeights26 fit with random effects
  takes about 3 s instead of 140 s.
- [`viewfit()`](https://emilskindersoe.github.io/gcTMB/reference/viewfit.md):
  the lists of the estimates of each parameter fold away under its
  slider, and the graphs stay in view while the parameters are scrolled.

## gcTMB 0.2.5

- New function
  [`viewfit()`](https://emilskindersoe.github.io/gcTMB/reference/viewfit.md):
  an app to change the parameters b1-b5 of a fit by hand and see the
  curve and its growth rate, to judge whether an effect matters in
  practice on top of being significant. Each parameter has a slider and
  the values the model estimates for it (one for each combination of its
  covariates), which set the slider; parameters fixed in the model are
  marked. “Keep as comparison” keeps the current curve, dashed, with a
  table of the two curves and their difference.
- [`predict()`](https://rdrr.io/r/stats/predict.html) has the argument
  `deriv`: 1 for the growth rates of the curves (the derivative of the
  mean in time) and 2 for the derivative of the growth rate, exact by
  automatic differentiation in the TMB template, with standard errors
  and Wald confidence intervals by the delta method (`se.fit`,
  `interval = "confidence"`), for the population curves or the curves of
  the fitted groups (`random`), or from a bootstrap sample (`boot`).
  `interval = "prediction"` gives an error, as new observations have no
  growth rate.
- `plot(type = "curves")` draws the growth rates and their confidence
  band with `predict(deriv = 1)`, instead of by numerical differences.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) with several
  types draws each type on a page of its own: a new window on a screen
  device, a new page of the plot pane in RStudio and Positron, and a new
  page of a file device such as
  [`pdf()`](https://rdrr.io/r/grDevices/pdf.html).
- The graphs in the list returned by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) are named
  `fitted_plot`, `time_plot`, `qq_plot`, `ranef_plot`, `variance_plot`,
  `correlation_plot` and `curves_plot` (before `fitted`, `time`, …
  `curves`).
- In the curves and variance plots with several covariates, the colour
  is set by the covariate with the most values and the point shapes (and
  the line types of the curves) by the others, so that fewer colours are
  needed: e.g. four colours for the genotypes instead of sixteen for
  each combination of genotype, treatment and soil. The lines of the
  variance function are drawn as before.
- [`summary()`](https://rdrr.io/r/base/summary.html) of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  gives the curves compared on the scale of the response, as the printed
  table gives the reference, also with a log link (without the standard
  error then, which is on the link scale); `summary(x)$curves` has them
  as `response`, `response.lower` and `response.upper`.
- [`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md):
  no longer warns “invalid subscript type ‘list’” from the table of
  observations when the selected individual has no observations left, a
  moment after a filter changes.
- [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
  stops with an error when `fix` is not a logical vector, e.g.
  `fix = list(b5 = 1.5)`, which gave a fit whose predictions did not use
  the fixed value; the values of fixed parameters go in `start`.
- The argument `curves` of
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md)
  is moved to the end of their arguments, as an advanced argument: code
  that gave it by position must now name it,
  e.g. `maxrate(fit, curves = L)`. Its help describes what it is for
  (curves that no row of `newdata` gives, such as a curve averaged over
  the levels of a factor) and that an averaged curve is the curve of the
  averaged parameters, whose time, rate or area is not the average of
  those of the separate curves;
  [`?timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  has an example.
- The printed table of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  (and its [`toLatex()`](https://rdrr.io/r/utils/toLatex.html) table)
  gives the p-value in the right-most column, after the confidence
  limits.
- With Dunnett’s contrasts, the line naming the reference in the printed
  table of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  (and the note of its
  [`toLatex()`](https://rdrr.io/r/utils/toLatex.html) table) gives the
  estimate of the reference curve with its unadjusted confidence limits,
  on the scale of the response,
  e.g. `Reference: trt=0.1 (estimate 115.5, 95% CI 106.4 to 124.6)`, so
  that the differences can be read against it. It is not a test and is
  not counted among the comparisons of the adjustment.
- [`summary()`](https://rdrr.io/r/base/summary.html) of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  separates the families of comparisons (the parameters, quantities or
  groups of `by`) by a full line, as the summary of a fit separates its
  parameters.
- The printed [`summary()`](https://rdrr.io/r/base/summary.html) of
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md)
  has no significance stars, and gives the intercepts, contrasts and
  two-way interactions only: interactions of three or more covariates
  are left out of the table, with a line saying how many, and stay in
  `summary(x)$coefficients`.

## gcTMB 0.2.4

- The printed output keeps its colours on the pkgdown website: the
  coefficient table of
  [`summary()`](https://rdrr.io/r/base/summary.html) and the other
  coloured summaries show their colours in the examples of the reference
  pages and in the articles, where pkgdown turns them into HTML. The PDF
  vignettes, other knitr documents and
  [`capture.output()`](https://rdrr.io/r/utils/capture.output.html) stay
  without colours.

## gcTMB 0.2.3 (2026-12-08)

- [`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md),
  [`fixef()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md),
  [`ranef()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  and
  [`VarCorr()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  called on an object that is not a fit,
  e.g. [`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
  on a formula by mistake for
  [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md),
  stop with an error that says so, instead of recursing until R reports
  “C stack usage is too close to the limit”. Objects with a method in
  lme4 or nlme (e.g. `lmer()` and `lme()` fits) are still passed on.
- [`VarCorr()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  of an lme4 fit, with gcTMB loaded, gives the variances of lme4 again:
  it passed `sigma = 1` on to lme4, whose default is the residual
  standard deviation of the fit, so that the variances were on the wrong
  scale.
- [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
  no longer notes large Wald statistics, and its argument `ztol` is
  removed: in growth curves a large z mostly means a large, precisely
  estimated effect, and it flagged every level of a formula without an
  intercept, e.g. `b1 ~ 0 + Genotype`. Standard errors that are too
  small because of a nearly singular Hessian are still found by the
  check of the Hessian.
- The note of large coefficients on a log or logit scale (`coeftol`)
  treats the levels of a formula without an intercept as intercepts,
  which depend on the units of the data and are not checked, as
  `(Intercept)` already was.
- The coefficient table of the printed
  [`summary()`](https://rdrr.io/r/base/summary.html) has a line between
  the coefficients of different parameters (b1, b2, …), and in a console
  that shows colours (a terminal, RStudio or Positron) colours its rows
  in the colours of the progress of `verbose`, whose shades the
  console’s theme sets: yellow for intercepts, cyan for contrasts and
  magenta for interactions. The colours are left out in knitr documents
  and [`capture.output()`](https://rdrr.io/r/utils/capture.output.html);
  `options(gcTMB.colour = FALSE)` turns them off, as for `verbose`,
  which is the first thing
  [`?summary.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)
  says. The summary has a new element `coeftype` with the kind of each
  coefficient (`"intercept"`, `"contrast"` or `"interaction"`).
- New [`summary()`](https://rdrr.io/r/base/summary.html) methods for the
  results of
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md).
  For the default curves (every combination of the levels of the
  categorical covariates) they give the estimates of each quantity as
  the coefficients of [`summary()`](https://rdrr.io/r/base/summary.html)
  of a fit: an intercept, the curve of the reference levels, the
  contrasts of the other levels to it, and the interactions, with Wald
  tests, the same lines between quantities and the same colours. This is
  an exact reparametrisation of the estimates of the curves; as the
  quantities are nonlinear in b1-b5, the interactions are always given,
  also when the model has none. For curves given by `newdata` or
  `curves`, or with `random = TRUE`, the summary is the table of the
  estimates of the curves as they are.
- The default curves of
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
  [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md) and
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md),
  and the panels of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of
  [`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md),
  have the numeric covariates at their medians in the data, instead of
  their means.
- The title of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  of a
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  result with `parm` names only the quantities compared,
  e.g. “Differences to the reference of the maximum growth rate (rate)”,
  instead of all three.
- `partest(contrasts = "tukey")` compares each later curve with each
  earlier one, later minus earlier (e.g. `trt=0.3 - trt=0.1`): the
  change from the earlier curve, as `Tukey` of multcomp, Dunnett’s
  comparisons and the coefficients of
  [`summary()`](https://rdrr.io/r/base/summary.html) of a fit. Before,
  it was earlier minus later, as
  [`pairs()`](https://rdrr.io/r/graphics/pairs.html) of emmeans: the
  estimates, statistics and confidence limits of the pairs change sign;
  their standard errors, p-values and the compact letter display do not.
- New [`summary()`](https://rdrr.io/r/base/summary.html) method for
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md):
  the full report of the comparisons, as
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html) of multcomp. For
  each family of comparisons (each group of `by`, level or quantity) it
  gives the estimates of the curves compared with unadjusted confidence
  limits and the reference marked, the comparisons with both their
  unadjusted and adjusted p-values, and the simultaneous confidence
  limits with the critical value of the family; above them the fitted
  call, the scale and the tests. The comparisons are coloured as the
  contrasts of [`summary()`](https://rdrr.io/r/base/summary.html) of a
  fit, and the reference as an intercept.
- [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  takes the reference of `ref` as a level of each covariate, e.g.
  `ref = c("Stella", "NotIrrigated", "Sandy")`, named
  (`ref = c(Genotype = "Stella", ...)`), by position
  (`ref = c(2, 1, 1)`), or mixed in a list; the covariates of `by` can
  be left out. A single position or curve name works as before.
- The printed table of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md),
  and its LaTeX table, name the reference curve above the comparisons
  (in the notes for LaTeX). With curves of several covariates, the
  comparisons show the values of the covariates only, under a heading
  that names them, and Dunnett’s comparisons only the curve compared
  with the reference, e.g. `Melodie,Irrigated,Loamy` instead of
  `Genotype=Melodie,Treatment=Irrigated,Soil=Loamy - Genotype=Lynx,...`.
  The row names of the result are unchanged.
- The help pages of [`drop1()`](https://rdrr.io/r/stats/add1.html) and
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)
  suggest `control = list(sdreport = FALSE)` to speed up their refits,
  at the cost of the check of the Hessian of the refits.

## gcTMB 0.2.2 (2026-12-07)

- New function
  [`createmodel()`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md),
  which builds a model from a fitted one by a selection algorithm. This
  first version has `method = "drop"`, backward elimination by
  [`drop1()`](https://rdrr.io/r/stats/add1.html): each round drops the
  term with the largest likelihood ratio p-value above `p.drop` (0.05 by
  default), or, with `criterion = "AIC"`, `"BIC"` or `"BICc"`, the term
  whose removal lowers the criterion the most, until none can go.
  Marginality holds at every round, each parameter is handled
  separately, and the terms of `mechanistic` (e.g.
  `mechanistic = list(b1 ~ Genotype)`) are never offered for removal.
  The refits of each round run in parallel under the `future` plan;
  refits that fail or do not pass
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
  are not dropped in their round, with a note. The result holds the
  final model (`$fit`), the path (the dropped term of each round with
  its test and the criteria of the model after it, printed as a table)
  and the [`drop1()`](https://rdrr.io/r/stats/add1.html) table of each
  round. The methods `"scm"`, `"scm+"`, `"samba"` and `"cossac"` are
  planned and stop with an error for now.

## gcTMB 0.2.1 (2026-12-07)

- [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  has a compact letter display, `cld = TRUE`: the estimates of the
  curves (or their marginal means, with `average`) with their standard
  errors, unadjusted confidence limits and letters, such that curves
  sharing a letter do not differ significantly at the level `1 - level`
  (0.05 by default), from the p-values of the table; with the
  single-step adjustment, two curves share a letter exactly when the
  simultaneous interval of their difference covers 0. The letters are
  made within each family of the adjustment (each group of `by`, each
  parameter, and each level, quantity or interval of
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  and
  [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md)),
  by the insert-and-absorb algorithm of Piepho (2004), with “a” for the
  largest estimate, and printed aligned in columns before the
  comparisons, with a note on what they mean. They need all the pairs,
  so `contrasts = "tukey"` is the default with `cld = TRUE`, and
  `"dunnett"` or `"rest"` are an error. The result is still the table of
  the comparisons; the means with the letters (column `group`) are its
  attribute `"means"`, e.g.
  `partest(fit, parm = "b1", average = c("Treatment", "Soil"), cld = TRUE)`.
- [`toLatex()`](https://rdrr.io/r/utils/toLatex.html) of a
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  result (and `print(latex = TRUE)`) has the new argument `means`: the
  table of the means, with the letters of `cld = TRUE`, above the
  comparisons. It is the default with `cld = TRUE`.
- The column of the attribute `"means"` of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  that names the level, quantity or parameter of a mean is now called
  `family` (it was `group`, the name of the letters now). With
  `ratio = TRUE` for the times, rates and areas of
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  and
  [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md),
  the marginal means of `average` are now on the log scale, as the
  comparisons, with `exp.mean`, `exp.lower` and `exp.upper` on the
  original scale, as for a parameter with the log link.

## gcTMB 0.2.0 (2026-12-07)

- The first version numbered for its publication on R-universe
  (<https://emilskindersoe.r-universe.dev/gcTMB>), installed with
  `install.packages("gcTMB", repos = c("https://emilskindersoe.r-universe.dev", "https://cloud.r-project.org"))`.
  It works as 0.1.0.9048; the versions below are the development
  versions that led to it.

## gcTMB 0.1.0.9048 (2026-12-07)

- The refits of [`drop1()`](https://rdrr.io/r/stats/add1.html) and the
  fits of
  [`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
  no longer show the progress messages of `verbose`, which flooded the
  console (also from the workers of a parallel plan), even when the
  model was fitted with `verbose = TRUE` or `verbose = 5`. The calls of
  the refits keep `verbose`, so a
  [`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
  of one of them by the user shows them, as does a
  [`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
  of the original fit.
  [`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md),
  `anova(test = "boot")`, `drop1(test = "boot")`,
  [`profile()`](https://rdrr.io/r/stats/profile.html) and the profile
  and bootstrap intervals were already quiet.
- The help page on parallel computation can be opened with
  [`?gcTMB_parallel`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md):
  `?gcTMB-parallel`, which the hints of
  [`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md),
  [`anova()`](https://rdrr.io/r/stats/anova.html),
  [`drop1()`](https://rdrr.io/r/stats/add1.html) and
  [`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
  suggested, failed, as R reads it as a subtraction. The hints and the
  links of the help pages and vignettes now name `gcTMB_parallel`
  ([`help("gcTMB-parallel")`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md)
  still works).
- [`drop1()`](https://rdrr.io/r/stats/add1.html) prints, under its
  table, the `fform` of each smaller model in short,
  e.g. `b1 ~ Genotype*Treatment + Genotype*Soil + Treatment*Soil` for
  the model without `Genotype:Treatment:Soil`, and suggests the next
  step of backward selection by BIC: among the refits that converged,
  the smaller model with the lowest BIC, if it is lower than the BIC of
  the full model, with its `fform`. The short formulas are in the new
  attribute `"fforms"`.

## gcTMB 0.1.0.9047 (2026-12-06)

- [`drop1()`](https://rdrr.io/r/stats/add1.html) has a method for gcTMB
  fits: for each fixed-effect term of `fform` that can be removed under
  marginality (a term contained in no other term of its parameter), the
  model is fitted again without it, by
  [`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
  starting from the fit, in parallel with a progress bar, and compared
  with the full model by a likelihood ratio test, AIC, BIC and BICc.
  Each parameter is handled separately: a formula shared by several
  parameters is split, so that a term can be dropped from b1 while it
  stays on b2 (rows such as `"b1: Genotype:Treatment"`). A column flags
  fits that fail
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md),
  `test = "boot"` adds parametric bootstrap p-values as
  `anova(test = "boot")`, `scope` restricts the terms, and the refits
  are kept in the attribute `"fits"`. Fixed effects only.
- [`summary()`](https://rdrr.io/r/base/summary.html) states that the
  optimiser did not converge, or that the log-likelihood is not finite,
  in one short line, and gives the fix on a line of its own (the
  explanation of the optimiser’s message stays in
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
  and
  [`?converged`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)).

## gcTMB 0.1.0.9046 (2026-12-06)

- [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  has `contrasts = "rest"`: the reference curve (`ref`) against the mean
  of all the other curves, with equal weights, a single comparison (per
  group of `by`), e.g. whether the genotype with the largest asymptote
  exceeds the others on average. It works for fits and for
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  and [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md)
  results, with `by`, `average` and `ratio` (then the ratio to the
  geometric mean of the others). For times, rates and areas it compares
  with the mean of the other curves’ quantities, not with the quantity
  of one curve fitted to the pooled data of the other groups.

## gcTMB 0.1.0.9045 (2026-12-06)

- `random` of [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) can name
  grouping factors of the random effects, for the intermediate levels of
  nested random effects (as `level` of nlme): with plants nested in
  plots (`rform = b1 ~ 1 | Plot_ID/Plant_ID`), `random = "Plot_ID"`
  gives the curves of the plots and `random = c("Plot_ID", "Plant_ID")`
  those of the plants; with crossed factors, the curves without the
  effects of the others. A random effect term is used when all its
  grouping factors are named; the other terms count as new groups for
  prediction intervals. The curves plot draws the curves of the named
  groups, and with `random = FALSE` now only the population curves.
- [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
  notes (attribute `notes`, only when there are any) the further
  diagnostics of glmmTMB’s `diagnose()`: large coefficients on the scale
  of a log or logit link (`coeftol`), an asymptote of the population
  curves beyond 100 times the largest observation, large Wald statistics
  of the effects of covariates (`ztol`), and covariates on very
  different scales (`scaletol`). The notes do not change whether a fit
  counts as converged.
- [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`anova()`](https://rdrr.io/r/stats/anova.html) note asymptotic tests
  with few data: random effects with fewer than 10 groups, or, without
  random effects and without t tests, fewer than 10 observations per
  parameter, and point to the parametric bootstrap
  (`confint(method = "boot")`, `anova(test = "boot")`,
  [`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md)).
- Removed: the linear combinations of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  (a named vector of weights, or a list of them, as `parm`, added in
  0.1.0.9042), to keep
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  simpler. `parm` is again the parameters of a fit, or the levels,
  quantities or intervals of
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  and [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md)
  results; a named vector of weights is an error. The comparisons
  between curves (`contrasts`, `by`, `newdata`, `average`, `ratio`) are
  unchanged.

## gcTMB 0.1.0.9044 (2026-12-06)

- New
  [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md):
  the area under the fitted growth curves between two times (`from`,
  `to`; by default the range of the data), e.g. the AUDPC, a tumour
  burden or a cumulative biomass, with the interface of
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  (`curves`, `newdata`, `random`). The integral is a Gauss-Legendre
  quadrature split at the kinks of the curve (the threshold b4 of a
  truncated curve, the start and end of the beta curve, time 0), with
  the intercept b4 of the chapmanrichards and korf curves included; its
  gradient is by automatic differentiation in a new TMB template, for
  standard errors by the delta method.
  [`confint()`](https://rdrr.io/r/stats/confint.html) gives Wald,
  profile (by b1, in which the area is linear) and bootstrap intervals,
  and
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  compares the areas between curves, with `by`, `newdata`, `average`,
  `ratio` and linear combinations.
- The standard errors of
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  use derivatives by automatic differentiation, in a new TMB template,
  instead of central finite differences. Where the inflection point is
  the root of an equation (the gompertz, weibull, normal and gamma
  curves with an asymmetry b5), the root is still found numerically and
  Newton steps on the tape give the exact derivatives of the implicit
  function. The standard errors change by less than 1e-8 relative; the
  finite differences were accurate to about 4e-8.
- [`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
  counts the cores with
  [`parallelly::availableCores()`](https://parallelly.futureverse.org/reference/availableCores.html),
  as its help page says, instead of
  [`future::availableCores()`](https://parallelly.futureverse.org/reference/availableCores.html),
  which is deprecated and gave a warning.
- Help pages brought in line with the code: Wald intervals are the
  default of [`confint()`](https://rdrr.io/r/stats/confint.html) (the
  page of `confint.gcTMB` said profile intervals);
  `predict(type = "parameters")` returns all the parameters the model
  uses (not only b1-b3), with the asymptote for `b1type = "rate"`; and
  `n` of the print of
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  counts curves (rows of the table).

## gcTMB 0.1.0.9043 (2026-12-05)

- [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  has an argument `average`: the curves are compared by their marginal
  means, averaged over the covariates it names with equal weights,
  e.g. `partest(fit, parm = "b1", average = "Soil")` compares the
  genotypes on average over the soils. The means are printed first, with
  their confidence limits. For a fit the means are exact (the parameter
  is linear in the coefficients on its link scale); for
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  the times or rates are averaged, with covariance A V A’. It combines
  with `by`.
- The print of
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  is a table with a row for each curve, a column for each covariate, and
  the estimates and standard errors side by side (`n` now counts
  curves), with a note on what the standard errors describe.

## gcTMB 0.1.0.9042 (2026-12-05)

- [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  have `random = FALSE` as default: the population curves of the
  covariates, with the precision of their estimates. Grouping variables
  in `newdata` are then not used, with a warning. `random = TRUE` gives
  individual curves: the curves of fitted groups, with their predicted
  random effects, and for new groups (a new or missing level, or no
  grouping variable) the population curve, with a standard error
  approximated from the variance of the random effects (first-order
  delta method), now in
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  as well as
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md).
  Before, `random = TRUE` was the default. With nested random effects, a
  row with only the outer group (e.g. the plot) has the curve of that
  group and the variance of a new inner group.

- [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  no longer has the argument `residual` (the standard error of the time
  at which a single observation reaches the level, a first-order
  approximation through the slope of the curve).

- New
  [`fitmodels()`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
  fits the same data with several growth models and compares them: a
  table ranked by an information criterion (`rank`, AIC by default) with
  the difference to the best model, BIC, and the marginal and
  conditional concordance correlations, RMSE and mean errors, a line of
  the model each criterion selects, and how each model was fitted.
  `fform`, `fix`, `link` and `start` can be given for each model as
  lists, e.g. to estimate the start of growth b4 of the sigmoid curves
  beside `"beta_capped"`, or the asymmetry b5 of any model; a model can
  be fitted more than once under other labels, e.g. the logistic curve
  with and without b5 estimated. The fits run in parallel, in background
  sessions of their own when no plan of future is set.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  population curves of all the models over the data, and
  [`criteria()`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md)
  takes the result.

- Fits that run one after another
  ([`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md),
  `anova(test = "boot")`, `fitmodels(parallel = FALSE)`) give a message
  when they are expected to take more than a minute, pointing to a
  parallel plan.

- [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  has a `by` argument: the curves are compared within each group of
  these covariates, e.g. the genotypes on each soil with `by = "Soil"`,
  with a part of the printed and LaTeX table and its own adjustment for
  each group, as emmeans does. For
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  results, within each level or quantity. A note says when the
  differences are the same in every group (no interaction in the model).

- `parm` of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  for a fit can name several parameters, e.g. `c("b1", "b2")`, or be
  `NULL` for all the parameters with covariates: the comparisons of each
  are a part of the table, as the levels of
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and the quantities of
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md).
  The default is still `"b1"`.

- `parm` of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  can be a named vector of weights, or a list of them, for Wald tests of
  linear combinations of the coefficients (of a fit) or of the estimates
  (of
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)),
  adjusted together, e.g.
  `parm = c("b1:SoilSandy" = 1, "b1:TreatmentNotIrrigated" = -1)` tests
  whether two effects on b1 are equal.

- [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  results keep the covariate values of their curves (`curvedata`), and
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  of these results takes `newdata`: the times or rates of other curves,
  with the levels and settings of the object, so that
  `partest(maxrate(fit), newdata = nd)` compares the curves of `nd`.

- Every problem of a fit comes with a suggested fix: the red lines of
  the progress of `verbose` (a likelihood that is not finite, an
  optimiser that did not converge) are followed by a line `fix:` (or
  `next:`, when a refinement or restart follows by itself), and the
  warnings of the fit,
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
  end with `Fix:`.

- [`summary()`](https://rdrr.io/r/base/summary.html) names the weakest
  direction of the Hessian (`weakdir`) when the optimiser ends with
  singular (7) or false convergence (8) but the Hessian passes, and
  flags correlations of the random effects close to -1 or 1
  (`boundcor`).

## gcTMB 0.1.0.9041 (2026-12-04)

- [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  without `curves` and `newdata` give the curves of every combination of
  the levels of the categorical covariates (of `fform` and of random
  slopes), with the numeric covariates at their means in the fitted
  data. Before, models with covariates needed `curves` or `newdata`.
- [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  is a generic with methods for gcTMB fits and for the results of
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md):
  - on a fit, `newdata` is optional: without it, the curves of every
    combination of the levels of the categorical covariates of `parm`,
    with its numeric covariates at their means;
  - on
    [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
    and
    [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
    results, it compares the curves within each level or quantity
    (`parm` chooses them), each with its own adjustment for the number
    of comparisons, as differences or, with `ratio = TRUE`, as ratios.
    The standard errors leave out the variance of the random effects of
    new groups and of the residual.
- The print of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  is a table in the style of emmeans, one block per level or quantity,
  with the ratio and its confidence limits for the log link, and
  footnotes on the tests and adjustments. Its class is renamed from
  `partest.gcTMB` to `partestTMB`.
- [`toLatex()`](https://rdrr.io/r/utils/toLatex.html), or
  `print(x, latex = TRUE)`, writes the table of
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  as a LaTeX table (booktabs), set as a `sidewaystable` (rotating) when
  it is wider than the text (`textwidth`, 345 pt by default; `sideways`
  overrides the choice), or to a file with `file`.

## gcTMB 0.1.0.9040 (2026-12-04)

- `plot(type = "curves")` shapes the points by the covariate that sets
  the line types (the one with the fewest values, when there are two or
  more), in one legend with the line types.
- The palette Bloom has a tenth colour, navy (`#23395D`), after ash;
  more than ten groups get interpolated colours. Plots with up to nine
  groups are unchanged.

## gcTMB 0.1.0.9039 (2026-12-03)

- [`VarCorr()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  gives the coefficients of variation of the random effects as the
  attribute `cv` of each matrix: the standard deviation of each
  parameter between curves on its original scale (delta method through
  the link) divided by the parameter of the population curve, averaged
  over the levels of the grouping factor. Being scale-free, they compare
  the sizes of the random effects of different parameters. NA for random
  slopes.
- [`criteria()`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md)
  has a new `BICc`, the BIC of mixed models of Delattre, Lavielle &
  Poursat (2014), extended to nested random effects: each parameter is
  penalised by the log of the number of units that inform it (the
  variances of a term by its number of levels, a coefficient by the
  coarsest level whose random effects span its column, the residual
  parameters and the other coefficients by the number of observations).
- The small-sample corrections of
  [`criteria()`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md)
  are renamed with the suffix sc (sample-size correction): `AICc`,
  `BICc` and `HQICc` become `AICsc`, `BICsc` and `HQICsc`. `BICc` is now
  the mixed-model BIC above.
- [`bootstrap()`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md)
  and `anova(test = "boot")` (and so `confint(method = "boot")`) run
  their refits in parallel when a parallel plan of the package future is
  set, e.g. `future::plan(future::multisession)`; without a plan they
  run one after another, as before, with the same results for the same
  `seed`. With the package progressr installed, the progress bar also
  counts the fits done on the workers. See
  [`?"gcTMB-parallel"`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md).

## gcTMB 0.1.0.9038 (2026-12-03)

- New data set `TumourGrowth`: volumes of human breast tumours
  (LM2-4LUC+) in 66 mice, from Mastri, Tracz and Ebos (2019, Zenodo, CC
  BY 4.0), as used by Vaghi et al. (2020). The vignette *Simulation* now
  simulates from the lognormal Gompertz curve fitted to it, instead of
  from `SorghumMaize`.

## gcTMB 0.1.0.9037 (2026-12-03)

- The legend of the point sizes in the semivariogram plot
  (`plot(type = "correlation")`) is titled “Pairs of residuals” instead
  of “Pairs”: the number of pairs of residuals each point averages.

## gcTMB 0.1.0.9036 (2026-12-02)

- [`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md)
  takes the columns unquoted, as the aesthetics of
  [`aes()`](https://ggplot2.tidyverse.org/reference/aes.html) in
  ggplot2:
  `x = DAS, y = Height, id = Plant_ID, covariates = c(Genotype, Soil)`.
  Character strings, e.g. `x = "DAS"`, now give an error that shows the
  unquoted form.

## gcTMB 0.1.0.9035 (2026-12-02)

- A fit whose optimiser did not converge explains the message of nlminb
  in its warning, in [`summary()`](https://rdrr.io/r/base/summary.html)
  and in
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md),
  e.g. what “false convergence (8)” means and what to try. The new
  section “Messages of the optimiser” of
  [`?converged`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
  describes all the codes, from 3 to 10.
- The fit keeps its starting values in `fit$startvalues`, a start list
  with the coefficients (`fixef`), the covariance matrices of the random
  effects (`VarCorr`) and `sigma`, whether they come from `start`, the
  grid search or the data, and, as a record, the starting parameters of
  the correlation structure (`correlation`) and of the variance function
  (`variance`), on the scales of
  [`corpars()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  and
  [`varpars()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md).
  It can be given as `start` to another fit, which ignores `correlation`
  and `variance`: these start from the `value` of the structure.
- With `verbose`, a grid search of the starting values says that it
  checks the likelihood at the grid points, and every 10 (or n) points
  gives the lowest negative log-likelihood so far; the fit starts from
  the best point, kept in `fit$startvalues`.
- The elapsed time of a progress line of `verbose` (every n iterations
  of the optimiser, or n points of the grid search) is coloured by the
  time since the previous line: green below 10 s, yellow below a minute,
  magenta above, so that the colour shows whether the fit slows down.
- `plot(type = "curves")` draws its panel titles in smaller text,
  wrapped over two lines when long, so that “Growth rate: population
  (…)” fits narrow panels. With a numeric covariate, a subtitle says
  that the population curves are at its 10%, 50% and 90% quantiles in
  the observations, which
  [`?plot.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/plot.gcTMB.md)
  now explains in a paragraph of its own.
- `Treatment` of `FabaHeights25` is now a factor, with the levels 0.1,
  0.3, 0.5, 0.6 and 0.8, so that `fform = b1 ~ Treatment` gives an
  effect for each treatment; `factor(FabaHeights25$Treatment)` still
  works as before.
- The argument `times` of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) is renamed
  `xgrid`, the values of x at which the curves are drawn, in line with
  the x and y of the rest of the package; `times` still works, with a
  warning.
- `plot(type = "variance")` draws the residual standard deviation of the
  variance function, sigma g, against x at the values of `xgrid`, for
  the population curves of each group (for `fitted(.)` and `rate(.)`, of
  the curve and the growth rate at x), with the empirical standard
  deviations of the residuals at each time as points; without a variance
  function, the constant sigma, so that the plot also shows whether a
  fit needs one.
- `plot(type = "correlation")` draws the empirical semivariogram of the
  Pearson residuals, as `Variogram()` of nlme, with the semivariogram
  1 - cor(d) of the correlation structure of the fit and, in a second
  panel, that of the normalized residuals, flat at 1 when the structure
  describes the correlation. The new argument `form`,
  e.g. `~ X + Y | Plot`, gives the distances for a fit without a
  correlation structure, to see whether it needs one.

## gcTMB 0.1.0.9034 (2026-12-02)

- The palette Bloom has berry as its second colour, before amber, as it
  contrasts better with the first colour, lake: lake, berry, amber,
  moss, iris, rose, clay, sky, ash. Two groups are now drawn in lake and
  berry.

## gcTMB 0.1.0.9033 (2026-12-01)

- A Hessian that passed as positive definite but is nearly singular (a
  scaled eigenvalue below 1e-6), which rounding can make of a singular
  one depending on the platform, gives the warning “the Hessian is
  nearly singular” in [`summary()`](https://rdrr.io/r/base/summary.html)
  and
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md),
  with the directions of the parameters that the data cannot separate
  (`nearsingular` in the summary).
- [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
  accepts a restarted fit (`control = list(restart = TRUE)`) as at the
  maximum only if the restart changed the log-likelihood by less than
  `lltol` in either direction and left a largest absolute gradient of at
  most the new argument `restartgradtol` (default 1). Before, a restart
  that made the fit worse, or that stalled twice at a point with a large
  gradient, counted as confirming the maximum.
- The starting values of `chapmanrichards` and `korf` keep the asymptote
  `b1` at most twice the largest mean response, as pooled over groups
  the least squares may have no finite asymptote and `b1` drifted to
  values the fit with random effects could not recover from.

## gcTMB 0.1.0.9032 (2026-12-01)

- When the Hessian of the parameters is not positive definite,
  [`summary()`](https://rdrr.io/r/base/summary.html) names the
  parameters that the data cannot separate: the directions in which the
  likelihood is flat or not at a maximum (eigenvectors of the scaled
  Hessian with an eigenvalue near zero), with the loadings of the
  parameters. They are printed below the warning, returned as
  `flatdirs`, and included in the reasons of
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md).
- The progress messages of `verbose` are coloured in the console of
  RStudio or Positron and in terminals: green for a good start, a
  converged optimiser and a small gradient, red for problems, and the
  times by their size (green below 10 s, yellow below a minute, magenta
  above, shown in minutes and seconds). A new first line of each
  optimisation says whether it started from a finite likelihood.
  `options(gcTMB.colour = FALSE)` (or the environment variable
  `NO_COLOR`) turns the colours off.
- `plot(type = "curves")` has a further panel with the growth rates of
  the population curves over time, with their 95% pointwise confidence
  intervals by the delta method (also without random effects). With two
  or more covariates, the one with the fewest values sets the line type
  and the others the colour, as in
  [`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md).
- A palette and theme of its own for all plots of gcTMB
  ([`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md),
  the plot of [`profile()`](https://rdrr.io/r/stats/profile.html)):
  groups in the colours *Bloom* (lake, amber, moss, iris, rose, clay,
  berry, sky, ash), numeric covariates in the gradient *Ember* (sand to
  aubergine), single curves in lake, and
  [`theme_bw()`](https://ggplot2.tidyverse.org/reference/ggtheme.html)
  with light beige facet strips. The new
  [`gcTMBpalette()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBpalette.md),
  [`scale_colour_gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBpalette.md),
  [`scale_fill_gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBpalette.md)
  and
  [`theme_gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBpalette.md)
  give them for other graphs, and the options `gcTMB.palette` and
  `gcTMB.palette.numeric` set other colours for all gcTMB plots. New hex
  sticker in the palette.
- In the validation plots, the labelled outliers are black points with a
  crimson ring, and the points are more transparent the more of them a
  graph has, so that the density of overlapping points shows.
- With `control = list(restart = TRUE)`, the warnings of the first round
  of fitting that the restart did not give again are named in a last
  warning, so that it shows when the restart removed them.
- Covariates in `fform` of a parameter that is fixed by name (e.g.
  `fix = c(b3 = TRUE)`) or by default (`b4`, `b5`) give a warning that
  they are ignored, and their coefficients are fixed at zero. Before,
  they were silently fixed at the value that a `start` named by
  parameter gave the intercept.

## gcTMB 0.1.0.9031 (2026-11-30)

- The grid search arguments `gsl`, `gsu` and `gsn` of
  [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
  and
  [`gcTMBstart()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)
  take the forms of `start`: a coefficient vector by position, named by
  parameter (e.g. `gsl = c(b2 = 20)`) or by coefficient, as the output
  of
  [`gcTMBstart()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)
  (so `gsl = 0.8 * s, gsu = 1.2 * s` gives a grid around the starting
  values `s`), or a list with `fixef`, `VarCorr` (the variances of the
  random effects) and `sigma`. The grid can thereby include the
  variances of the random effects and the residual standard deviation or
  dispersion, e.g.
  `gsl = list(VarCorr = 1, sigma = 0.5), gsu = list(VarCorr = 100, sigma = 10)`;
  these need both bounds and are searched on a log scale. A grid that
  includes them in a model with random effects is evaluated on the
  Laplace likelihood of that model (much slower), otherwise without
  random effects as before. `gsn` is a single number for all the
  searched parameters, a coefficient vector, or such a list.
- [`gcTMBstart()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)
  has a new argument `rform`, and returns a start list (`fixef`,
  `VarCorr`, `sigma`) for
  [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
  when the grid includes variances or sigma. Its help page now explains
  step by step which parameters are searched and how `gsl`, `gsu` and
  `gsn` combine.
- [`gcTMBstart()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)
  warns when `gsl`, `gsu` or `gsn` are given with `method = "lm"`, which
  ignores them.
- Bug fix:
  [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
  refused a `start` named by coefficient, such as the output of
  [`gcTMBstart()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md);
  it is now taken by position.

## gcTMB 0.1.0.9030 (2026-11-30)

- New
  [`setvcov()`](https://emilskindersoe.github.io/gcTMB/reference/setvcov.md):
  the fit with the sandwich (cluster-robust) covariance of its
  estimates, `setvcov(fit, cluster = ~ Plot_ID)`, or back with the
  model-based covariance, `setvcov(fit, "model")`. All Wald standard
  errors, tests and intervals of the returned fit use it
  ([`summary()`](https://rdrr.io/r/base/summary.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md),
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md));
  the likelihood, likelihood ratio tests, profile intervals and
  simulations are unchanged. The clusters are by default the groups of
  the random effects (the outermost of nested groups) or the series of
  the correlation structure, and otherwise the observations; the
  small-sample adjustment `adjust = "HC1"` is the default. With random
  effects, the score of a cluster is the gradient of the Laplace
  approximation of its marginal likelihood.
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`print()`](https://rdrr.io/r/base/print.html) name the covariance and
  the clusters.

## gcTMB 0.1.0.9029 (2026-11-30)

- New argument `verbose` of
  [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)
  to follow a long fit: `TRUE` prints a line at each stage (starting
  values, building the TMB objective, fitting, the refinement at the
  threshold b4, the restart of `restart = TRUE` and the covariance of
  the estimates) with the time it took, and, during the optimisation,
  the negative log-likelihood, the largest absolute gradient and the
  elapsed time every 10 iterations; `verbose = n` every n iterations.
  The messages can be suppressed with
  [`suppressMessages()`](https://rdrr.io/r/base/message.html), and
  [`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
  reuses the argument. The fit itself is unchanged.

## gcTMB 0.1.0.9028 (2026-11-29)

- [`df.residual()`](https://rdrr.io/r/stats/df.residual.html) returns
  `Inf` instead of `NULL` for fits with asymptotic
  26. inference: count and proportion families, random effects,
      correlation structures, variance functions and
      `smallsample = FALSE`. Gaussian and lognormal fits with
      small-sample inference still return n - p. `Inf` can be passed on
      as the `df` of a t distribution, e.g. to
      [`multcomp::glht()`](https://rdrr.io/pkg/multcomp/man/glht.html),
      where it gives normal quantiles.
- With `control = list(restart = TRUE)`, warnings of the optimiser
  during the fit, e.g. “NA/NaN function evaluation”, start with “first
  round of fitting” or “second round of fitting” (the restart), so it is
  clear whether the restart was needed or itself ran into problems. The
  warnings about the convergence of the final fit are unchanged.
- The methods that do not use their `...`
  (e.g. [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html),
  [`ranef()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md))
  warn about arguments given there, instead of ignoring them silently;
  for an argument of
  [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md),
  e.g. `plot(gcTMB(...), rform = ...)`, the warning points to the
  parentheses.
- Bug fix: `anova(test = "F")` counted observations with zero weights in
  the residual degrees of freedom; it now counts only those with
  positive weights, as the fit does.

## gcTMB 0.1.0.9027 (2026-11-27)

- New variance functions:
  - [`varExp()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
    g = exp(t v), as in nlme.
  - [`varPoly()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
    a polynomial standard deviation of a chosen `degree` (default 2), g
    = 1 + d1 (v - m) + … + dk (v - m)^k, centred at the mean m of v in
    the data. The likelihood is zero where the polynomial is 0 or below
    at an observation, and
    [`predict()`](https://rdrr.io/r/stats/predict.html) and
    [`simulate()`](https://rdrr.io/r/stats/simulate.html) give an error
    where it is 0 or below at new values.
  - [`varComb()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
    the product of the g of two or more variance functions, as in nlme,
    e.g. `varComb(varPower(), varExp())` for a standard deviation
    largest in the middle of growth. Its parameters are named `A.`,
    `B.`, and so on.
- `korf`: the coefficient `b2` has the log link by default. It grows
  with t^(b3 - 1), often to 1e8 or more, where the optimiser stopped
  with “singular convergence”; on the log scale the fits converge. The
  coefficients of `b2` are now on the log scale, and random effects of
  `b2` act on log `b2`; `link = c(b2 = "identity")` gives the old
  parameterisation.
- [`simulate()`](https://rdrr.io/r/stats/simulate.html): a warning about
  non-finite simulated values suggests the log link of `b1` for count
  models: a simulated random asymptote below zero on the identity scale
  gives a negative mean.
- [`simulate()`](https://rdrr.io/r/stats/simulate.html): the argument
  `random` is replaced by `re`, as `random` meant the opposite of its
  meaning in [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) and
  [`predict()`](https://rdrr.io/r/stats/predict.html). `re = "new"`
  (default, the old `random = TRUE`) draws new random effects,
  `re = "fitted"` (the old `random = FALSE`) keeps the fitted ones, and
  the new `re = "none"` simulates around the population curve. Scripts
  with `simulate(random = )` must be updated; they now give an error
  naming the replacement.
- [`predict()`](https://rdrr.io/r/stats/predict.html) without `newdata`
  failed for times stored as integers (e.g. `DAS` of the package
  datasets).

## gcTMB 0.1.0.9026 (2026-11-27)

### Starting values

- A coefficient of a covariate in `fform` without a starting value
  (`NA`) is now computed from starting values found separately for each
  combination of the covariates. Given values are kept, so `0` for the
  contrasts gives the previous pooled start.
- `start` can be a list with the components `fixef`, `VarCorr` and
  `sigma`, to start the random effects and the residual standard
  deviation as well.
- Preece-Baines models have a more robust start.
- [`corCAR1()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md):
  by default, rho starts where the correlation is 0.2 at the median
  spacing of the times (before: rho = 0.2).

### `update()` and `refit()`

- [`update()`](https://rdrr.io/r/stats/update.html) now only sets
  parameters of a fit: `fixef`, `VarCorr`, `sigma`, `corpar` and
  `varpar`. The argument `rho` is renamed `corpar`, and `rho` is no
  longer accepted.
- New
  [`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
  fits the model again with other components (e.g. `fform`, `rform`,
  `correlation`, `variance`, `model`, `family`) and reuses the other
  arguments. `startfrom = "fit"` starts from the estimates of the fit
  where they carry over; `startfrom = "data"` (default) uses the usual
  starting values.

### Output

- Print methods show at most 100 rows by default (`n` in
  [`print()`](https://rdrr.io/r/base/print.html), or
  `options(gcTMB.print.max = )`), with a note on what was left out and
  how to get it.
- Variance components, variance-function parameters and correlation
  parameters are printed with two decimals.
- `plot(type = "validation2")` has one row per grouping factor, in the
  order of `rform`, and one column per parameter.
- [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  warns about missing or unfitted levels of the grouping variables in
  `newdata`, as
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  does.

## gcTMB 0.1.0.9025 (2026-11-26)

- [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md):
  rows of `newdata` with a fitted level of a grouping variable give the
  curve of that group, with its predicted random effects, as in
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md);
  new argument `random`. Levels that are not in the fit give the
  population curve with a warning (before, the grouping column was
  silently ignored).
- [`confint()`](https://rdrr.io/r/stats/confint.html) for fits,
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  gives Wald intervals by default; `method = "profile"` or `"boot"` for
  the others.
- `plot(type = "curves")` draws 95% confidence bands of the population
  curves.
- [`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md)
  shows numbers with the number of decimals of the data.

## gcTMB 0.1.0.9024 (2026-11-26)

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the
  `outliers` observations are drawn in red, with red labels, in the
  validation graphs.
- New website article “Exploring observed curves”, with the
  [`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md)
  app running in the browser.

## gcTMB 0.1.0.9023 (2026-11-26)

- [`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md):
  the argument `highlight` is renamed `outliers`, as in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), and the
  returned `$highlighted` is now `$outliers`.

## gcTMB 0.1.0.9022 (2026-11-26)

- New
  [`viewcurves()`](https://emilskindersoe.github.io/gcTMB/reference/viewcurves.md):
  a Shiny app to step through the observed curves of a data set, with
  filters, colours and line types by covariates, and growth rates; or
  plots of all individuals with the steepest increases and decreases
  marked (`output = "jpeg"`). shiny is in Suggests.
- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `type` is
  now `"validation1"` (residuals, QQ plot and curves), `"validation2"`
  (QQ plots of the random effects) or `"curves"`. The observations with
  the largest absolute residuals (`outliers`, default 1) are labelled by
  their individual in models with random effects.

## gcTMB 0.1.0.9021 (2026-11-25)

- New variance functions for the `variance` argument of
  [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md):
  [`varIdent()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
  [`varPower()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
  and
  [`varConstPower()`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
  with the arguments and parameterisation of nlme, for the gaussian and
  lognormal families. The covariate can be a variable of the data,
  `fitted(.)` or the growth rate `rate(.)` of the fitted curve.
- New
  [`varpars()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md);
  `update(varpar = )`; print, summary,
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html), residuals,
  simulation, prediction intervals and `timeto(residual = TRUE)` use the
  variance function.
- The default residuals are normalized residuals for the gaussian and
  lognormal families, and quantile residuals otherwise.
- New vignette “Variance functions”.

## gcTMB 0.1.0.9020 (2026-11-25)

- New spatial correlation structures
  [`corExp()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  and
  [`corGaus()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md),
  with an optional nugget and several position variables
  (`form = ~ x + y | group`) and euclidean, maximum or manhattan
  distance.
- [`corpars()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`update()`](https://rdrr.io/r/stats/update.html),
  [`simulate()`](https://rdrr.io/r/stats/simulate.html) and normalized
  residuals support the new structures.
- `PineHeightDiameter` gains the tree positions `X` and `Y`.
- The vignette “Autocorrelation and simulation” is split into
  “Correlation structures” and “Simulation”.

## gcTMB 0.1.0.9019 (2026-11-25)

- [`summary()`](https://rdrr.io/r/base/summary.html) shows the
  unadjusted Wald test of each coefficient again;
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  gives tests of the differences between curves, adjusted for their
  number.

## gcTMB 0.1.0.9018 (2026-11-24)

- `plot(type = "validation")` adds the data with the fitted curves to
  the page; `type = "curves"` draws two panels: the individual curves
  with the data, and the population curves.

## gcTMB 0.1.0.9017 (2026-11-24)

- All column names of the package datasets start with a capital letter
  (e.g. `FabaHeights25$Height`, `BerkeleyGrowth$Age`). The values are
  unchanged; scripts using the old names must be updated.

## gcTMB 0.1.0.9016 (2026-11-24)

- `gcTMBcontrol(onerror = "warning")` returns a fit that fails with a
  warning instead of an error, e.g. in a loop over models; the error is
  kept in `fit$fiterror` and reported by print, summary and
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md).
- [`summary()`](https://rdrr.io/r/base/summary.html) repeats the
  convergence warnings of the fit.
- `correlation` is now the 7th argument of
  [`gcTMB()`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md),
  after `fix`, and `weights` comes after `b1type`. Calls that pass these
  arguments by position must be updated.

## gcTMB 0.1.0.9015 (2026-11-24)

- `pairwise()` is renamed
  [`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md).
  New argument `contrasts`: `"dunnett"` (default, each row of `newdata`
  against a reference) or `"tukey"` (all pairs), with
  `adjust = "single-step"`.
- [`summary()`](https://rdrr.io/r/base/summary.html) shows estimates and
  standard errors without tests, and no longer the Pearson dispersion
  statistic.

## gcTMB 0.1.0.9014 (2026-11-24)

- The shape `b3` of the Weibull, gamma and Korf models has the new
  default link `"logm1"`, `log(b3 - 1)`, which keeps it above 1. Its
  coefficients are now on that scale; `link = c(b3 = "identity")` gives
  the old parameterisation.

## gcTMB 0.1.0.9013 (2026-11-22)

- `chapmanrichards` is now `b4 + b1 (1 - exp(-b2 t))^b3` (Richards
  1959), with the rate `b2` and the shape `b3`.
- The `wykoff` model is replaced by `korf`,
  `b4 + b1 exp(b2/((1 - b3) t^(b3 - 1)))` (Kuzelka and Marusak 2015).
  Scripts fitting `model = "wykoff"` or `"chapmanrichards"` must be
  updated.
- The intercept `b4` of both forestry models is fixed by default at the
  breast height 1.3.

## gcTMB 0.1.0.9012 (2026-11-22)

- New datasets `FabaFlowers26` (flowers and pods per plant and date) and
  `FabaNodes26` (flowers and pods per node) from the 2026 field trial.

## gcTMB 0.1.0.9011 (2026-11-21)

- The additive parameter `b6` of 0.1.0.9010 is removed again; the models
  have the parameters `b1` to `b5`.
- New models: Wykoff (replaced by Korf in 0.1.0.9013), the beta growth
  function of Yin et al. (2003) as `"beta"` and `"beta_capped"`, and
  Preece-Baines model 1 of human growth, whose peak height velocity
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  gives in closed form.
- `plot(type = "curves")` shows a single numeric covariate on a
  continuous colour scale.

## gcTMB 0.1.0.9010 (2026-11-20)

- New Chapman-Richards and beta growth models.
- New datasets `BerkeleyGrowth`, `PineHeightDiameter` and
  `SorghumMaize`.
- The x-axis need not be time; the residual plot is labelled with the x
  variable.

## gcTMB 0.1.0.9009 (2026-11-20)

- No user-visible changes from 0.1.0.9005 (2026-11-19) to 0.1.0.9009: R
  CMD check fixes on Linux, macOS, Windows and R 4.2, and checks on
  earlier versions of R.

## gcTMB 0.1.0.9004 (2026-11-19)

- Package website at <https://emilskindersoe.github.io/gcTMB/>.

## gcTMB 0.1.0.9003 (2026-11-18)

- `control = list(restart = TRUE)` optimises a fit once more from its
  estimates when it did not converge, and keeps the better optimum.
- [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
  accepts a restarted fit that the restart improved by less than
  `lltol`.

## gcTMB 0.1.0.9002 (2026-11-18)

- Autocorrelated residuals with
  [`corAR1()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  and
  [`corCAR1()`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md),
  whose parameter is called rho.
- Independent random effects with `||` in `rform`.
- Likelihood ratio tests are named `LR` in
  [`anova()`](https://rdrr.io/r/stats/anova.html).

## gcTMB 0.1.0.9001 (2026-11-16)

- Extractors,
  [`criteria()`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md),
  [`update()`](https://rdrr.io/r/stats/update.html),
  [`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md),
  and simulation with new data.
- `control` option to skip the Hessian and the standard errors for
  faster fits.
- Plot types,
  [`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  and
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
  `b1` as the maximum growth rate, and pairwise comparisons of curves.

## gcTMB 0.1.0.9000 (2026-11-16)

- First version of gcTMB, developed from drcTMB to fit growth curves
  only: sigmoid growth models with asymmetry and default truncation,
  [`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
  the gaussian, lognormal, binomial, beta-binomial, beta, Poisson and
  negative binomial families, random effects, and bootstrap intervals.
