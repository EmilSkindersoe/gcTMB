# Build a gcTMB model by a selection algorithm

`createmodel` builds the fixed effects of a model from a fitted gcTMB
model by a selection algorithm, chosen by `method`: `"drop"`, backward
elimination of the terms of `fform`; `"scm"`, stepwise covariate
modelling, forward inclusion and backward elimination of candidate
parameter-covariate relations; and `"scm+"`, the faster variant SCM+ of
it. The methods `"samba"` and `"cossac"` are planned and stop with an
error for now.

## Usage

``` r
createmodel(
  fit,
  method = c("drop", "scm", "scm+", "samba", "cossac"),
  criterion = c("p", "AIC", "BIC", "BICc"),
  p.drop = 0.05,
  mechanistic = NULL,
  covariates = NULL,
  exploratory = NULL,
  p.forward = NULL,
  p.backward = NULL,
  maxsteps = Inf,
  progress = interactive(),
  trace = interactive(),
  ...
)

# S3 method for class 'gcTMBcreatemodel'
print(x, digits = max(getOption("digits") - 2L, 3L), ...)
```

## Arguments

- fit:

  A gcTMB object, the result of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md):
  the starting model. For `"drop"`, with all candidate terms in `fform`;
  for `"scm"` and `"scm+"`, the base model.

- method:

  Character string. The algorithm: "drop" (default), backward
  elimination; "scm", stepwise covariate modelling; "scm+", SCM+.
  "samba" and "cossac" are not implemented yet.

- criterion:

  Character string. The rule of `method = "drop"`: "p" (default) drops
  the term with the largest likelihood ratio p-value above `p.drop`;
  "AIC", "BIC" or "BICc" (see
  [`criteria`](https://emilskindersoe.github.io/gcTMB/reference/criteria.md))
  the term whose removal lowers the criterion the most. `"scm"` and
  `"scm+"` use the p-values.

- p.drop:

  Numeric. With `method = "drop"` and `criterion = "p"`, a term is
  dropped only if its p-value is above `p.drop` (default 0.05).

- mechanistic:

  Formula, list of formulas or NULL. Terms that are never removed, by
  parameter, e.g. `list(b1 ~ Genotype, b2 ~ Treatment)`, or
  `b1 + b2 ~ Genotype` for both parameters. NULL (default): all terms of
  `fform` may be removed (with `"drop"`), all candidates in `fform`
  (with `"scm"` and `"scm+"`).

- covariates:

  Formula or list of formulas. For `"scm"` and `"scm+"`, the candidate
  relations: `~ Soil + Irrigation` for each covariate on every estimated
  parameter, `b1 + b2 ~ Soil` on the parameters named, or a list of such
  formulas, e.g. `list(b1 ~ Soil, b2 ~ Soil * Irrigation)`. Interactions
  are candidates only when listed, as `Soil:Irrigation` or by `*`.

- exploratory:

  Formula, list of formulas or NULL. For `"scm"` and `"scm+"`, the
  relations of `covariates` searched only after the others, in the same
  form, e.g. `b2 ~ Soil`. NULL (default): all are searched together.

- p.forward, p.backward:

  Numeric or NULL. For `"scm"` and `"scm+"`, the thresholds of the
  likelihood ratio tests: a relation is added if its p-value is below
  `p.forward` and removed if it is above `p.backward`. NULL (default):
  0.01 and 0.001.

- maxsteps:

  Integer. The largest number of terms to drop (`"drop"`) or to add in
  the forward search (`"scm"`, `"scm+"`); default no limit.

- progress:

  Logical. Show a progress bar for the refits of each round.

- trace:

  Logical. Report each round by a message.

- x, digits, ...:

  For `print`: the result and the number of significant digits; `...` is
  not used.

## Value

An object of class `gcTMBcreatemodel`, a list with `fit`, the final
model, and `path`, a data frame with a row for the starting model
(`<start>`) and one for each round or step. For `"drop"`: the term
dropped (as the rows of `drop1`, e.g. `"b1: Soil:Genotype"`), its number
of coefficients (Df), likelihood ratio statistic (LR) and p-value
(Pr(\>LR)) against the model of the round before, the log-likelihood,
AIC, BIC and BICc of the model after the round, and its `fform` in
short; `drop1`, the `drop1` table of each round (with the refits in
their attribute `"fits"`), including the last one, where nothing was
dropped. For `"scm"` and `"scm+"`, the path has the columns `Step`
(`"forward"`, `"retest"` for a forward step that tried again the
candidates set aside, or `"backward"`) and `Term`, the relation added or
removed, before the same columns; and `steps` holds the table of each
step, named e.g. `"forward 2"` or `"backward 1"`: the `drop1` tables of
the backward steps, and in the forward steps a table of the candidates
added one at a time, with the same columns (Df and LR of the added term)
and the refits in its attribute `"fits"`. Also `notes`, the refits that
failed or did not converge in each step; `method`, `criterion`, `p.drop`
or `p.forward` and `p.backward`, `mechanistic`, the candidate relations
`covariates` and `exploratory`, and `stop`, why the search stopped.
`print` shows the path as a table.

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

The terms of `mechanistic` are never removed, e.g.
`mechanistic = list(b1 ~ Genotype)` keeps the genotype on the asymptote,
whatever its test; a term given there keeps also the terms it contains,
by marginality (`b1 ~ Genotype:Soil` keeps `Genotype` and `Soil` on b1).
The terms must be in `fform` of the fit. With `"scm"` and `"scm+"` it
matters only for candidates already in `fform`, as the other terms of
`fform` are never removed anyway.

The refits of each round or step run in parallel after
`future::plan(future::multisession)` (see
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
cm
#> Model building by createmodel(), method = "drop": backward elimination
#> Dropping the term with the largest likelihood ratio p-value above 0.05
#> 
#> Path:
#>  Dropped Df    LR Pr(>LR) logLik    AIC    BIC   BICc
#>  <start>                  -688.9 1401.8 1441.4 1441.4
#>  b2: trt  4 2.410    0.66 -690.1 1396.2 1422.6 1422.6
#> 
#> The model after each step, fform:
#>   <start>  b1 + b2 ~ trt
#>   b2: trt  b1 ~ trt
#> 
#> Stopped: all p-values are at most p.drop = 0.05.
#> Final model: fform = b1 ~ trt (in $fit).
#> Tests and intervals of the final model are optimistic, as its terms
#> were selected on the same data.
cm$fit
#> Call:
#> gcTMB(form = Height ~ DAS, fform = b1 ~ trt, data = FabaHeights25, 
#>     start = list(fixef = c(115.480940716385, -1.79657617122111, 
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
#> Model building by createmodel(), method = "drop": backward elimination
#> Dropping the term whose removal lowers BIC the most
#> Mechanistic terms, never dropped: b1 ~ trt
#> 
#> Path:
#>  Dropped Df    LR Pr(>LR) logLik    AIC    BIC   BICc
#>  <start>                  -688.9 1401.8 1441.4 1441.4
#>  b2: trt  4 2.410    0.66 -690.1 1396.2 1422.6 1422.6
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
#> Model building by createmodel(), method = "scm+": stepwise covariate modelling (SCM+, with adaptive scope reduction)
#> Forward inclusion at p < 0.01, backward elimination at p > 0.001 (likelihood ratio tests)
#> Candidate relations: b1: trt, b2: trt, b3: trt
#> 
#> Path:
#>      Step    Term Df     LR Pr(>LR)  logLik    AIC    BIC   BICc
#>   <start>                           -699.23 1406.5 1419.7 1419.7
#>   forward b1: trt  4 18.262  0.0011 -690.10 1396.2 1422.6 1422.6
#>  backward b1: trt  4 18.262  0.0011 -699.23 1406.5 1419.7 1419.7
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
future::plan(future::sequential)
} # }
```
