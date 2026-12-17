# Build a gcTMB model by a selection algorithm

`createmodel` builds the fixed effects of a model from a fitted gcTMB
model by a selection algorithm, chosen by `method`: `"drop"`, backward
elimination of the terms of `fform`; `"scm"`, stepwise covariate
modelling, forward inclusion and backward elimination of candidate
parameter-covariate relations; `"scm+"`, the faster variant SCM+ of it;
`"cossac"`, which chooses the relations to try from the random effects
drawn from their conditional distribution, and needs far fewer refits;
and `"samba"`, which selects from such draws the covariates, the
correlations of the random effects, the variance function and the
correlation of the residuals.

## Usage

``` r
createmodel(
  fit,
  method = c("drop", "scm", "scm+", "cossac", "samba"),
  criterion = c("p", "AIC", "BIC", "BICc"),
  p.drop = 0.05,
  mechanistic = NULL,
  covariates = NULL,
  exploratory = NULL,
  p.forward = NULL,
  p.backward = NULL,
  p.screen = NULL,
  nsamples = NULL,
  components = NULL,
  variances = NULL,
  correlations = NULL,
  followup = NULL,
  maxsteps = Inf,
  progress = TRUE,
  verbose = TRUE,
  ncores = NULL,
  ...
)

# S3 method for class 'gcTMBcreatemodel'
print(x, digits = max(getOption("digits") - 2L, 3L), ...)

# S3 method for class 'gcTMBcreatemodel'
summary(object, top = 10, ...)

# S3 method for class 'summary.gcTMBcreatemodel'
print(x, digits = max(getOption("digits") - 2L, 3L), ...)
```

## Arguments

- fit:

  A gcTMB object, the result of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md):
  the starting model. For `"drop"`, with all candidate terms in `fform`;
  for the other methods, the base model, with random effects for
  `"cossac"` and `"samba"`.

- method:

  Character string. The algorithm: "drop" (default), backward
  elimination; "scm", stepwise covariate modelling; "scm+", SCM+;
  "cossac", COSSAC; "samba", SAMBA.

- criterion:

  Character string. For `method = "drop"`: "p" (default) drops the term
  with the largest likelihood ratio p-value above `p.drop`; "AIC", "BIC"
  or "BICc" (see
  [`criteria`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md))
  the term whose removal lowers the criterion the most. For `"cossac"`:
  "p" (default) accepts by likelihood ratio tests, the others if the
  criterion decreases. For `"samba"`: "BICc" (default), "AIC" or "BIC"
  selects all components by that criterion, as in the paper; "p" is not
  available. `"scm"` and `"scm+"` use the p-values.

- p.drop:

  Numeric. With `method = "drop"` and `criterion = "p"`, a term is
  dropped only if its p-value is above `p.drop` (default 0.05).

- mechanistic:

  Formula, list of formulas or NULL. Terms that are never removed, by
  parameter, e.g. `list(b1 ~ Genotype, b2 ~ Treatment)`, or
  `b1 + b2 ~ Genotype` for both parameters, together with the terms they
  contain. A mechanistic term that is not in `fform` of `fit` is added
  to the base model, with the terms it contains, by a refit from the
  estimates of `fit`, and a warning says so; the selection starts from
  that model. NULL (default): all terms of `fform` may be removed (with
  `"drop"`), all candidates in `fform` (with the other methods).

- covariates:

  Character vector, formula, list of formulas or NULL. For all methods
  but `"drop"`, the candidate relations: the scope of the search, the
  largest model that each parameter can reach on top of the terms of
  `fform`; the selection searches between the base model and the base
  model with all of them. A character vector of terms puts each on every
  estimated parameter, e.g.
  `c("Genotype", "Soil", "Treatment", "Soil:Treatment", "Genotype:Treatment")`
  for the three covariates and two of their interactions (not
  Genotype:Soil); a term written `"b1: Soil"` is a candidate on that
  parameter only. In the same way, `~ Soil + Irrigation` puts each
  covariate on every estimated parameter, `b1 + b2 ~ Soil` on the
  parameters named, and a list of such formulas combines them, e.g.
  `list(b1 ~ Soil, b2 ~ Soil * Irrigation)`. Interactions are candidates
  only when listed, as `Soil:Irrigation` or by `*`, and enter only once
  the terms they contain are in the model on their parameter.

- exploratory:

  Character vector, formula, list of formulas or NULL. For `"scm"` and
  `"scm+"`, the relations of `covariates` searched only after the
  others, in the same form, e.g. `"b2: Soil"` or `b2 ~ Soil`. An
  interaction among the other candidates that contains an exploratory
  term is searched with the exploratory relations, as it could not enter
  before. NULL (default): all are searched together.

- p.forward, p.backward:

  Numeric or NULL. The thresholds of the likelihood ratio tests: a
  relation is added if its p-value is below `p.forward` and removed if
  it is above `p.backward` (also those of `followup`; for `"samba"`,
  only those of `followup`). NULL (default): 0.01 and 0.001 for `"scm"`
  and `"scm+"`, 0.05 and 0.01 for `"cossac"` and `"samba"`, as in the
  paper and Monolix.

- p.screen:

  Numeric vector of length 2 or NULL. For `"cossac"`, the thresholds of
  the tests on the random effects: a relation is tried in the forward
  step if its p-value is below `p.screen[1]`, in the backward step if it
  is above `p.screen[2]`. NULL (default): c(0.3, 0.01).

- nsamples:

  Integer or NULL. For `"cossac"` and `"samba"`, the number of draws of
  the random effects from their conditional distribution, averaged for
  the tests and the selection. NULL (default): 10.

- components:

  Character vector or NULL. For `"samba"`, the components to select,
  some of "covariates", "ranef" (the correlations of the random
  effects), "variance" (the variance function) and "autocorrelation"
  (the correlation of the residuals). NULL (default): "covariates" when
  `covariates` is given, "ranef", "variance" and "autocorrelation".

- variances, correlations:

  Lists or NULL. For `"samba"`, the candidate variance functions and
  correlation structures of the residuals, as for
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md),
  e.g. `variances = list(varPower(), varIdent(form = ~ 1 | DAS))` and
  `correlations = list(corCAR1(form = ~ DAS | Plant_ID))`; `NULL` in
  `variances` is a constant variance, `"lognormal"` the exponential
  error model; names label them, e.g. `list(power = varPower())`. They
  are fitted to the residuals of the drawn curves (variance functions of
  `rate(.)` are not available there). `variances = NULL` (default): the
  error models of the paper (see Details); `correlations = NULL`
  (default): uncorrelated residuals, the correlation of `fit` if it has
  one, and `corCAR1` in the time variable of the model within the
  grouping factor of the random effects.

- followup:

  Character string or NULL. For `"cossac"` and `"samba"`: "scm+" (or
  "scm") searches the candidate relations on the parameters without
  random effects by SCM+ (or SCM) from the model they identified, to
  examine covariate effects outside the parameters with random effects;
  NULL or "none" (default): none, and those relations are left out.

- maxsteps:

  Integer. The largest number of terms to drop (`"drop"`), to add in the
  forward search (`"scm"`, `"scm+"`), of relations accepted (`"cossac"`)
  or of iterations (`"samba"`); default no limit.

- progress:

  Logical. Show a progress bar for the refits of each round (TRUE, the
  default; never while a document is knitted, where the bar cannot
  redraw itself).

- verbose:

  Logical. Report each round, step or iteration by a message: what was
  tried, its test or criterion, and what was dropped, added or kept
  (TRUE, the default; FALSE for none). It was called `trace` up to
  version 0.2.12, which still works, with a warning.

- ncores:

  Whole number or NULL. The number of background workers for the refits,
  started once and kept for all the rounds: 1 runs them one after
  another without asking, NULL (default) leaves it to the plan of
  future, the option `gcTMB.parallel` or the question, asked for each
  round that would take more than a minute; see
  [gcTMB_parallel](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md).

- x, digits, ...:

  For `print`: the result (or its summary) and the number of significant
  digits; `...` is not used.

- object:

  For `summary`: the result of `createmodel`.

- top:

  Whole number, Inf or NULL. For `summary`: the largest number of
  candidate models shown for each step (and, for `"samba"`, for each of
  its tables), the one taken always among them; the others are counted
  below the table. Default 10; Inf or NULL for all of them.

## Value

An object of class `gcTMBcreatemodel`, a list with `fit`, the final
model, and `path`, a data frame with a row for the starting model
(`<start>`) and one for each round or step. For `"drop"`: the term
dropped (as the rows of `drop1`, e.g. `"b1: Soil:Genotype"`), its number
of coefficients (Df), likelihood ratio statistic (LR) and p-value
(Pr(\>LR)) against the model of the round before, the log-likelihood,
AIC, BIC and BICc of the model after the round, and its `fform` in
short; `drop1`, the `drop1` table of each round, including the last one,
where nothing was dropped. For `"scm"` and `"scm+"`, the path has the
columns `Step` (`"forward"`, `"retest"` for a forward step that tried
again the candidates set aside, or `"backward"`) and `Term`, the
relation added or removed, before the same columns; and `steps` holds
the table of each step, named e.g. `"forward 2"` or `"backward 1"`: the
`drop1` tables of the backward steps, and in the forward steps a table
of the candidates added one at a time, with the same columns (Df and LR
of the added term). The refits of the steps are not kept, only their
`fform` in short, in the attribute `"fforms"` of each table and in the
column `fform` of the path:
[`refit()`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
gives back any model of the path. Also `notes`, the refits that failed
or did not converge in each step; `method`, `criterion`, `p.drop` or
`p.forward` and `p.backward`, `mechanistic`, the candidate relations
`covariates` and `exploratory`, and `stop`, why the search stopped. For
`"cossac"`, the path has the accepted relations (`Step` `"forward"` or
`"backward"`, and e.g. `"SCM+ forward"` for `followup`); `steps` holds,
for each iteration, the relations tried in order, with the p-value of
their test on the random effects (`p.screen`), their likelihood ratio
test and criteria, and whether the fit was new or fitted before, and the
tests of all relations in its attribute `"screen"`; also `runs`, the
number of refits. For `"samba"`, the path has a row for each iteration
with what it changed (`Term`), and the columns `ranef` (the blocks of
correlated random effects), `variance` and `correlation`; `steps` holds
for each iteration the covariate models evaluated for each parameter,
the blocks, and the residual models, by criterion; `selected` is the row
of the path of the model SAMBA chose; `components`. For both,
`identified` is the model identified by COSSAC or SAMBA alone (before
`followup`), `scm` the relations on parameters without random effects,
and `followup`. `print` shows the path as a table.

`summary` gives the history of the selection, an object of class
`summary.gcTMBcreatemodel`: for each round, step or iteration in order,
the candidate models with their test (Df, LR, Pr(\>LR)), screening
p-value (`"cossac"`) or criterion, and what became of them (`Outcome`):
taken (`"dropped"`, `"added"`, `"removed"`, or for SAMBA `"selected"`),
discarded (`"kept"`, `"not added"`, `"not selected"`), `"failed"` (the
refit failed or did not converge), or not fitted (`"not tried"`, as
COSSAC accepted a relation before it; `"screened out"` by its test on
the random effects; `"on the path"`, a model fitted before). The one
taken comes first in each step, then the others in the order of the
decision. Each step ends with what it did, after `=>`. In a console that
shows colours, the models taken are green, the discarded ones red,
failed refits yellow and models not fitted grey. The table of all the
candidates is in `$history` (columns `Step`, `Component` for the tables
of a SAMBA iteration, `Candidate`, `Df`, `LR`, `Pr(>LR)`, `p.screen`,
`criterion` and `Outcome`), and what each step did in `$results`.

## Details

`method = "drop"` is backward elimination by
[`drop1.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/drop1.gcTMB.md):
in each round, the model is fitted again without each term of `fform`
that can be removed, and one term is dropped, until no more can be. With
`criterion = "p"` (default) it is the term with the largest p-value of
the likelihood ratio test, if that p-value is above `p.drop`; with
`criterion = "AIC"`, `"BIC"` or `"BICc"` the term whose removal lowers
the criterion the most, if it lowers it at all. As in `drop1`, the terms
follow the principle of marginality at every round (a term goes only
once no other term of its parameter contains it, e.g. the main effects
only after their interactions), and each parameter b1-b5 is handled
separately, so that a term can be dropped from b1 and stay on b2. It is
the natural method for a pre-specified model of a factorial design, e.g.
`fform = b1 + b2 ~ Genotype*Treatment*Soil`.

`method = "scm"` is stepwise covariate modelling (Jonsson & Karlsson
1998), for covariates outside the design, whose relations with the
parameters are not known in advance. The candidates are the relations of
`covariates`, a covariate (or an interaction) on a parameter, e.g.
`b1: Soil`. The forward search adds, in each step, the candidate whose
likelihood ratio test against the current model has the smallest
p-value, if it is below `p.forward` (default 0.01), until none is; the
backward elimination then removes, in each step, the added relation with
the largest p-value, if it is above `p.backward` (default 0.001), until
none is (the thresholds of Svensson & Jonsson 2022, who do not name the
test; here likelihood ratio tests). A factor enters a parameter as one
term, with all its levels, not as a yes/no covariate per level. The
stricter backward threshold keeps only the relations that hold up once
all the others are in. The terms of `fform` of `fit` form the base model
and are never removed, unless they are among the candidates: a candidate
already in `fform` starts included, and can be removed in the backward
elimination. An interaction is a candidate only once the terms it
contains are in the model on its parameter (in `fform` or added before
it), e.g. `b1: Soil:Treatment` after `b1: Soil` and `b1: Treatment`;
none are generated, only those listed in `covariates` are tried. In the
backward elimination, marginality holds as for `"drop"`. The relations
of `exploratory` are searched only once the forward search over the
others (the structural ones) has ended; all may be removed in the
backward elimination.

`method = "scm+"` is SCM+ (Svensson & Jonsson 2022): SCM with adaptive
scope reduction. The first forward step tries all candidates, as SCM;
from the second step on, the candidates not significant at `p.forward`
in an earlier step are set aside, and each step tries only the others.
When no candidate is left or none enters, the candidates set aside are
tried again in one step, all of them except those just tried against the
same model; if one enters, those still set aside are tried again, until
none enters. The cheaper estimation settings of SCM+ (a cap on the
function evaluations relative to the base model) are not used: the
refits start from the estimates of the current model instead. Most steps
then refit far fewer candidates than SCM, which retries all of them in
every step, with usually the same selection.

`method = "cossac"` is COSSAC (Ayral et al. 2021). It alternates
backward and forward steps, and tries the relations one at a time, in
the order of tests on the random effects of the current model, which
take no refit: the random effects are drawn `nsamples` times from their
conditional distribution given the data and averaged. A forward step
tries the relations not in the model whose test p-value is below
`p.screen[1]` (default 0.3), the smallest first: a Pearson correlation
test between the random effects of the parameter and a numeric
covariate, a one-way ANOVA for a factor (for an interaction, the F test
of the interaction over the terms it contains). A backward step tries
the candidate relations in the model whose p-value is above
`p.screen[2]` (default 0.01), the largest first: the t or F test of the
relation in the linear regression of the individual parameters (on the
scale of the link) on all the terms of their parameter. Each relation
tried is refitted, and the first one that passes the likelihood ratio
test (added at p \< `p.forward`, removed at p \> `p.backward`) or, with
`criterion = "AIC"`, `"BIC"` or `"BICc"`, lowers the criterion, is
accepted, and the next iteration starts from the new model with the step
opposite to the one accepted (the first with the backward step). A model
fitted before is not fitted again, and a move back to a model of the
path is not tried (as in the example of the paper). The search stops
when neither step accepts a relation. The thresholds are those of the
paper (and Monolix), 0.05 and 0.01. The one extension of the paper is
the interactions among the candidate relations.

`method = "samba"` is SAMBA (Prague & Lavielle 2022). In each iteration
k, the random effects are drawn `nsamples` times from their conditional
distribution under the current model and averaged, and the components of
the next model are selected from the draws, without refits
(`components`), by `criterion` (BICc by default, AIC or BIC): the
covariates, by a linear regression of the individual parameters (on the
scale of the link) of each parameter with a random intercept on the
candidate relations, among all hierarchical subsets (an interaction only
with the terms it contains) for at most 10 candidates on a parameter, a
stepwise search otherwise (penalty 2, or log N for N individuals, per
coefficient); the correlations of the random effects, as the blocks of
correlated random effects (`rform = b1 + b2 ~ 1 | ID` for a block,
separate terms for uncorrelated ones) that fit the random effects of
these regressions best, with blocks of at most k random effects in
iteration k, so none in the first (penalty 2 or log N per covariance);
and the residual model, fitted to the residuals of the drawn curves
(penalty 2, log N for BIC or log n for BICc, with n observations, per
parameter): the variance function among `variances`, by default the
error models of the paper that gcTMB has, constant, proportional
(`varPower(fixed = 1)`), combined1
(`varConstPower(fixed = list(power = 1))`) and exponential (the
lognormal family); the paper's combined2 is not available. The residual
model of `fit` is a candidate too. The model with the selected
components is fitted, once, and the next iteration starts from it; the
search stops when the selection gives the current model again, which is
the result, as in the paper (or when it returns to a model fitted
before, where the paper's procedure would cycle; the result is then the
last model). The extensions of the paper: the interactions among the
candidate relations, and the correlation of the residuals, selected
jointly with the variance function among `correlations` (with
uncorrelated residuals and the correlation of `fit`), by default a
continuous-time AR(1) in the time variable within the grouping factor of
the random effects, e.g. `corCAR1(form = ~ DAS | Plant_ID)`. The
residual model is selected for the gaussian and lognormal families only,
and the blocks only for random intercepts on one grouping factor; the
other structures of the starting model are kept.

For `"cossac"` and `"samba"`, the starting model needs random effects
(`rform`) on a single grouping factor, the individuals of the methods
(e.g. `rform = b1 + b2 ~ 1 | Plant_ID`); a model with several levels of
random effects, such as plants and plots or `| Plot_ID/Plant_ID`, is an
error. Select the covariates on a model with one grouping factor and add
the other levels to the result by
[`refit`](https://emilskindersoe.github.io/gcTMB/reference/refit.md), or
use `"scm"` or `"scm+"`, which refit every candidate. The random effects
of a parameter are those of its random intercept, and the covariates are
taken at the levels of the grouping factor (their mean, or the most
frequent level of a factor, if they vary within a level, with a
warning). The draws use the Laplace approximation of the conditional
distribution (normal, at the conditional modes), and are random: use
[`set.seed()`](https://rdrr.io/r/base/Random.html) for a reproducible
path. The refits run one at a time, as each depends on the one before.

The relations on parameters without random effects (e.g. b3 of most
models) cannot be informed by the draws, and COSSAC and SAMBA leave them
out, with a warning. To examine covariate effects on these parameters as
well, set `followup = "scm+"` (or `"scm"`): from the model that COSSAC
or SAMBA identified, SCM+ then searches the candidate relations on the
parameters without random effects by refits, with `p.forward` and
`p.backward`, as in the Monolix implementation of COSSAC. The result
keeps the model identified by COSSAC or SAMBA alone in `identified`, and
`verbose` reports both.

The terms of `mechanistic` are never removed, e.g.
`mechanistic = list(b1 ~ Genotype)` keeps the genotype on the asymptote,
whatever its test; a term given there keeps also the terms it contains,
by marginality (`b1 ~ Genotype:Soil` keeps `Genotype` and `Soil` on b1).
The terms must be in `fform` of the fit. With the other methods it
matters only for candidates already in `fform`, as the other terms of
`fform` are never removed anyway.

The refits of each round or step of `"drop"`, `"scm"` and `"scm+"` run
in parallel after `future::plan(future::multisession)` (see
[gcTMB_parallel](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md)),
as in `drop1`, and start from the estimates of the current model. A
refit that fails, or does not pass
[`converged`](https://emilskindersoe.github.io/gcTMB/reference/converged.md),
is not considered in its step: its term is not dropped or added in that
step (it may be in a later one, from another starting point), and the
path notes it. If the starting model does not pass
[`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md),
a warning says so, as its log-likelihood may not be the maximum and the
tests against it are then not reliable.

The selection needs only the log-likelihoods of the refits, not their
standard errors. To speed it up, fit the starting model with
`control = list(sdreport = FALSE)` (see
[`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md)):
all refits of all rounds inherit it and skip the covariance matrix of
the estimates, which saves about a quarter of the time of each fit with
random effects. The cost is a weaker check of the intermediate models:
[`converged`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)
cannot check that the Hessian is positive definite, so a refit at a flat
or non-identifiable optimum may be accepted in its round. The final
model then has no standard errors either; refit it with them, e.g.
`refit(res$fit, control = modifyList(res$fit$control, list(sdreport = TRUE)), startfrom = "fit")`,
and check it with
[`converged()`](https://emilskindersoe.github.io/gcTMB/reference/converged.md).

The tests and confidence intervals of the final model are optimistic:
the terms were selected on the same data, the dropped ones for their
small effects and the added ones for their large effects, so the
p-values of the remaining terms are too small and their intervals too
narrow (Ribbing & Jonsson 2004). Treatment effects of interest belong in
`fform`, pre-specified, not among the candidates.

## References

Jonsson EN, Karlsson MO (1998). Automated covariate model building
within NONMEM. Pharmaceutical Research 15:1463-1468.

Svensson RJ, Jonsson EN (2022). Efficient and relevant stepwise
covariate model building for pharmacometrics. CPT: Pharmacometrics &
Systems Pharmacology 11:1210-1222.

Ayral G, Si Abdallah J-F, Magnard C, Chauvin J (2021). A novel method
based on unbiased correlations tests for covariate selection in
nonlinear mixed effects models: the COSSAC approach. CPT:
Pharmacometrics & Systems Pharmacology 10:318-329.

Prague M, Lavielle M (2022). SAMBA: a novel method for fast automatic
model building in nonlinear mixed-effects models. CPT: Pharmacometrics &
Systems Pharmacology 11:161-172.

Ribbing J, Jonsson EN (2004). Power, selection bias and predictive
performance of the population pharmacokinetic covariate model. Journal
of Pharmacokinetics and Pharmacodynamics 31:109-134.

## See also

[`drop1.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/drop1.gcTMB.md)
for a single round,
[`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md)
to compare two fits.

## Examples

``` r
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fit <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ trt, data = FabaHeights25)
cm <- createmodel(fit)
#> 
[==========>         ] 1/2  50%  0.04 s per fit (original fit took 0.03 s)  <1 s left
[====================] 2/2 100%  0.03 s per fit (original fit took 0.03 s)           
#> Round 1: dropped b2: trt (p = 0.661)
#> Round 2: nothing dropped (all p-values are at most p.drop = 0.05).
cm
#> Model building by createmodel(), method = "drop": backward elimination
#> Dropping the term with the largest likelihood ratio p-value above 0.05
#> 
#> Path:
#>  Dropped Df    LR Pr(>LR) logLik  dAIC   dBIC  dBICc
#>  <start>                  -688.9                    
#>  b2: trt  4 2.410    0.66 -690.1 -5.59 -18.78 -18.78
#> dAIC, dBIC, dBICc: the change of the criterion from the step before (negative
#> when the step lowered it); x$path has the values.
#> 
#> The model after each step, fform:
#>   <start>  b1 + b2 ~ trt
#>   b2: trt  b1 ~ trt
#> 
#> Stopped: all p-values are at most p.drop = 0.05.
#> Final model: fform = b1 ~ trt (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
# every candidate model of each round, which one was dropped, and which were kept
summary(cm)
#> Model building by createmodel(), method = "drop": backward elimination
#> Dropping the term with the largest likelihood ratio p-value above 0.05
#> 
#> Selection history (rounds in order; the candidate models of each, the one
#> taken first)
#> taken, discarded, refit failed or did not converge, not fitted
#> 
#> Round 1
#>   Candidate  Df      LR  Pr(>LR)  Outcome
#>   b2: trt     4   2.410    0.661  dropped
#>   b1: trt     4  11.811    0.019  kept
#>   => dropped b2: trt (p = 0.661)
#> 
#> Round 2
#>   Candidate  Df      LR  Pr(>LR)  Outcome
#>   b1: trt     4  18.262   0.0011  kept
#>   => nothing dropped
#> 
#> Stopped: all p-values are at most p.drop = 0.05.
#> Final model: fform = b1 ~ trt (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
cm$fit
#> Call:
#> gcTMB(form = Height ~ DAS, fform = b1 ~ trt, data = FabaHeights25, 
#>     start = list(fixef = c(115.480940716385, -1.7965761712211, 
#>     10.1843931579462, 11.1921923593777, 8.71522385762561, 30.4324014303267, 
#>     12.9539661274891, 0, 1), sigma = 7.58033099035625))
#> 
#> Model:  logistic, truncated at b4 = 0
#> Family: gaussian, identity link for all parameters
#> 
#> Coefficients:
#> b1:(Intercept)       b1:trt0.3       b1:trt0.5       b1:trt0.6       b1:trt0.8  
#>       116.0913          0.8687          8.9564          8.8057          5.8536  
#> b2:(Intercept)  b3:(Intercept)  
#>        30.7636         12.9275  
#> 
#> Residual standard deviation: 7.763
# by BIC, keeping the treatment on b1
createmodel(fit, criterion = "BIC", mechanistic = b1 ~ trt)
#> Round 1: dropped b2: trt (BIC 1422.59)
#> Model building by createmodel(), method = "drop": backward elimination
#> Dropping the term whose removal lowers BIC the most
#> Mechanistic terms, never dropped: b1 ~ trt
#> 
#> Path:
#>  Dropped Df    LR Pr(>LR) logLik  dAIC   dBIC  dBICc
#>  <start>                  -688.9                    
#>  b2: trt  4 2.410    0.66 -690.1 -5.59 -18.78 -18.78
#> dAIC, dBIC, dBICc: the change of the criterion from the step before (negative
#> when the step lowered it); x$path has the values.
#> 
#> The model after each step, fform:
#>   <start>  b1 + b2 ~ trt
#>   b2: trt  b1 ~ trt
#> 
#> Stopped: no term left to drop (the others are mechanistic or contain them).
#> Final model: fform = b1 ~ trt (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
# stepwise covariate modelling from the model without covariates
fit0 <- gcTMB(Height ~ DAS, data = FabaHeights25)
createmodel(fit0, method = "scm+", covariates = ~ trt)
#> 
[======>             ] 1/3  33%  0.05 s per fit (original fit took 0.02 s)  <1 s left
[=============>      ] 2/3  67%  0.04 s per fit (original fit took 0.02 s)  <1 s left
[====================] 3/3 100%  0.04 s per fit (original fit took 0.02 s)           
#> Forward step 1: added b1: trt (p = 0.0011); set aside: 1
#> Forward step 2: nothing added; the candidates set aside are tried again.
#> Forward step 3: nothing added (no p-value below p.forward = 0.01).
#> Backward step 1: dropped b1: trt (p = 0.0011)
#> Model building by createmodel(), method = "scm+": stepwise covariate
#>   modelling (SCM+, with adaptive scope reduction)
#> Forward inclusion at p < 0.01, backward elimination at p > 0.001
#>   (likelihood ratio tests)
#> Candidate relations: b1: trt, b2: trt, b3: trt
#> 
#> Path:
#>      Step    Term Df     LR Pr(>LR)  logLik   dAIC  dBIC dBICc
#>   <start>                           -699.23                   
#>   forward b1: trt  4 18.262  0.0011 -690.10 -10.26  2.93  2.93
#>  backward b1: trt  4 18.262  0.0011 -699.23  10.26 -2.93 -2.93
#> dAIC, dBIC, dBICc: the change of the criterion from the step before (negative
#> when the step lowered it); x$path has the values.
#> 
#> The model after each step, fform:
#>   <start>    none
#>   + b1: trt  b1 ~ trt
#>   - b1: trt  none
#> 
#> Stopped:
#>   forward: no p-value below p.forward = 0.01.
#>   backward: no candidate relation in the model can be removed.
#> Final model: fform = none (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
if (FALSE) { # \dontrun{
# a factorial design, the refits of each round in parallel
future::plan(future::multisession)
fitf <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype * Treatment * Soil,
              rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
createmodel(fitf, mechanistic = b1 + b2 ~ Genotype)
# the genotype as design, the soil and the irrigation as candidate covariates
fitg <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype,
              rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
createmodel(fitg, method = "scm+", covariates = b1 + b2 ~ Soil * Treatment)
# the same as terms: all of them on every estimated parameter, and Genotype:Treatment, but not
# Genotype:Soil; the genotype stays on b1 and b2
createmodel(fitg, method = "scm+", mechanistic = b1 + b2 ~ Genotype,
            covariates = c("Soil", "Treatment", "Soil:Treatment", "Genotype:Treatment"))
future::plan(future::sequential)
# from the random effects: COSSAC and SAMBA
set.seed(1)
createmodel(fitg, method = "cossac", covariates = b1 + b2 ~ Soil * Treatment)
createmodel(fitg, method = "samba", covariates = b1 + b2 ~ Soil * Treatment)
# covariates on b3 (no random effects) as well, by SCM+ from the model of COSSAC
createmodel(fitg, method = "cossac", covariates = ~ Soil * Treatment, followup = "scm+")
} # }
```
