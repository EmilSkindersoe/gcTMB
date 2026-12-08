# Convergence of a gcTMB fit

Whether the fit converged to a maximum of the likelihood. A fit that
failed with an error and was returned by
`control=list(onerror="warning")` (see
[`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md))
has not converged, with its error as the reason. Otherwise: the negative
log-likelihood is finite, the optimiser reports convergence, the Hessian
of the parameters is positive definite (not checked for fits with
`control=list(sdreport=FALSE)`, see
[`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md)),
and the largest absolute gradient is below `gradtol`. By default, fits
with standard deviations of the random effects close to zero count as
converged; with `singular=TRUE` such singular fits do not (a standard
deviation below `sdtol`, or with a standard error of its log that is not
finite or above 100, as in `summary`). Note that the Hessian of a
singular fit is often not positive definite. The reason for a Hessian
that is not positive definite names the parameters that the data cannot
separate (`flatdirs` of `summary`, see
[`gcTMB-methods`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)).

## Usage

``` r
converged(
  object,
  gradtol = 0.001,
  singular = FALSE,
  sdtol = 1e-08,
  lltol = 1e-06,
  restartgradtol = 1,
  coeftol = 10,
  scaletol = 10000
)
```

## Arguments

- object:

  A gcTMB object, the result of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).

- gradtol:

  Numeric. The largest acceptable absolute gradient of the negative
  log-likelihood, projected on the bounds of the coefficients.

- singular:

  Logical. If TRUE, singular fits, with a standard deviation of the
  random effects close to zero, count as not converged; FALSE (default)
  accepts them.

- sdtol:

  Numeric. With singular=TRUE, standard deviations of the random effects
  below sdtol make the fit singular.

- lltol:

  Numeric. For a fit restarted by `control=list(restart=TRUE)`: if the
  restart changed the log-likelihood by less than lltol (and the
  gradient is at most restartgradtol), the optimiser message and the
  gradient are not checked against gradtol.

- restartgradtol:

  Numeric. For a fit restarted by `control=list(restart=TRUE)`: the
  largest absolute gradient that a restart which hardly changed the
  log-likelihood can accept; a larger gradient is reported, as the
  optimiser then stalled twice at a point that is not a maximum.

- coeftol:

  Numeric. Coefficients on the scale of a log or logit link (the effects
  of covariates, and the intercepts of logit links) larger than coeftol
  in absolute value are noted, as a sign of a parameter running off to
  the edge of its range, e.g. a complete separation. The intercepts of
  log links are not checked, as they depend on the units of the data; in
  a formula without an intercept, e.g. `b1 ~ 0 + Genotype`, the
  coefficients of the first factor are the intercepts of its levels and
  are not checked either.

- scaletol:

  Numeric. Columns of the design matrices of the fixed effects whose
  standard deviations differ by a factor larger than scaletol are noted,
  a cause of false convergence.

## Value

TRUE or FALSE, with the attribute `reasons`, a character vector of the
failed checks (empty for a converged fit), and, when there are any, the
attribute `notes`, the diagnostics above. NA for a model with parameters
set by
[`update.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/update.gcTMB.md).

## Details

A fit with `control=list(restart=TRUE)` (see
[`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md))
that was optimised a second time from its estimates, whose
log-likelihood the restart changed by less than `lltol` (in either
direction), and whose largest absolute gradient is at most
`restartgradtol`, is at the maximum: the convergence message of the
optimiser and the gradient are then not checked against gradtol. With
few groups and several correlated random effects, the likelihood is
often too flat in some directions for nlminb to report convergence or
reach a gradient below gradtol, although the maximum is reached. A
restart that made the log-likelihood worse (the first fit is then kept),
or that leaves a gradient above restartgradtol, does not confirm the
maximum.

The notes (attribute `notes`, only when there are any) are the further
diagnostics of `diagnose()` of glmmTMB: large coefficients on a log or
logit scale, an asymptote b1 of the population curves beyond 100 times
the largest observation, and covariates on very different scales. Large
Wald statistics are not noted: in growth curves they mostly mean large,
precisely estimated effects, and standard errors that are too small
because of a nearly singular Hessian are found by the check of the
Hessian itself. They do not decide the convergence: a fit with notes can
have converged, but its estimates or standard errors deserve a closer
look.

## Messages of the optimiser

The optimiser, [`nlminb`](https://rdrr.io/r/stats/nlminb.html) (the PORT
routines), ends with a message and its code in brackets, shown by
`summary` (`Optimiser:`) and kept in `fit$opt$message`. The codes 3 to 6
are convergence (`fit$opt$convergence` is 0), the others are not:

- X-convergence (3):

  the parameters changed by less than their relative tolerance in the
  last steps.

- relative convergence (4):

  the negative log-likelihood can decrease by less than its relative
  tolerance, the usual message of a converged fit.

- both X-convergence and relative convergence (5):

  both of 3 and 4.

- absolute function convergence (6):

  the negative log-likelihood is close to zero.

- singular convergence (7):

  the Hessian is (nearly) singular at the point where the optimiser
  stopped: the likelihood is flat in some direction, so that some
  parameters, or combinations of them, are not determined by the data,
  e.g. a variance of random effects close to zero, more random effects
  than the groups can support, or parameters that can trade off against
  each other. `summary` names these directions (`flatdirs`).

- false convergence (8):

  the steps became so small that the optimiser could not continue,
  although the gradient is not close enough to zero for convergence: the
  likelihood decreased less than the optimiser predicted from its
  gradient and Hessian. Usual causes are a likelihood that is very flat
  in some direction (as for code 7), a likelihood that is not smooth
  (e.g. the threshold b4 of a truncated curve at an observation time),
  parameters on very different scales, or a likelihood that cannot be
  evaluated precisely (e.g. a Laplace approximation with extreme random
  effects). The fit is often at, or close to, the maximum nonetheless.

- function evaluation limit reached without convergence (9):

  more evaluations are needed: raise `eval.max` of
  [`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md).

- iteration limit reached without convergence (10):

  more iterations are needed: raise `iter.max` of
  [`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md).

For the codes 7 and 8: optimise once more from the estimates with
`control=list(restart=TRUE)` (see
[`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md));
a restart that hardly changes the log-likelihood shows that the fit is
at the maximum, which `converged` then accepts. Otherwise, look at the
flat directions of `summary`, try other starting values (`start`, or a
grid search with `gsl`, `gsu` and `gsn` of
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)), a
log link for a parameter on a large scale, or a simpler model, e.g.
fewer or uncorrelated random effects.

## Examples

``` r
fit <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
converged(fit)
#> [1] TRUE
```
