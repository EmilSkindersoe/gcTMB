# Fit a growth curve

Fits a nonlinear growth curve over time by maximum likelihood with the
Template Model Builder (TMB), optionally with covariates on the
parameters and random effects, which are integrated out by the Laplace
approximation.

## Usage

``` r
gcTMB(
  form,
  fform = NULL,
  rform = NULL,
  data,
  start = NULL,
  fix = NULL,
  correlation = NULL,
  variance = NULL,
  lower = -Inf,
  upper = Inf,
  family = "gaussian",
  model = "logistic",
  truncated = TRUE,
  link = NULL,
  b1type = c("asymptote", "rate"),
  weights = NULL,
  gsl = NULL,
  gsu = NULL,
  gsn = NULL,
  control = list(),
  verbose = FALSE,
  ...
)
```

## Arguments

- form:

  Formula, with the names of the response and the explanatory variable
  x, e.g. `weight ~ day`. x is usually time, but can be any variable
  along which the response grows towards an asymptote, e.g. the diameter
  of trees in a height-diameter model `height ~ dbh`.

- fform:

  Formula, list of formulas, or NULL. Fixed effects for the model
  parameters: a formula of the form b1 + b2 ~ Treatment, or a list of
  such formulas, e.g. list(b1 ~ Treatment, b2 ~ Treatment + Site).
  Parameters not listed have a single intercept (~ 1); NULL (default)
  gives every parameter a single intercept, one curve for all the data.
  A list of five right-hand side formulas, one for each of b1-b5 (X1 = ~
  1, ..., X5 = ~ 1), is also accepted.

- rform:

  Formula, list of formulas, or NULL. Random effects: a formula of the
  form b1 + b2 ~ 1 \| ID for random intercepts, or b1 ~ x \| ID for
  random intercepts and slopes in a covariate x, or a list of such
  formulas, e.g. list(b1 + b2 ~ 1 \| ID, b1 ~ 1 \| site). The random
  effects within a formula are correlated across the listed parameters
  and their intercepts and slopes; different formulas and the levels of
  nested factors (1 \| site/ID) are independent terms. With a double
  bar, all the random coefficients of the formula are independent,
  across the parameters as well as their intercepts and slopes: b1 + b2
  ~ 1 \|\| ID is list(b1 ~ 1 \| ID, b2 ~ 1 \| ID), a diagonal covariance
  matrix as random=pdDiag(b1 + b2 ~ 1) in nlme. A list of formulas
  combines the two into a block-diagonal covariance matrix: list(b1 + b2
  ~ 1 \| ID, b3 ~ 1 \| ID) gives correlated random effects of b1 and b2,
  and a random effect of b3 independent of both, as
  random=pdBlocked(list(pdSymm(b1 + b2 ~ 1), pdSymm(b3 ~ 1))) in nlme.
  The random slopes of a parameter usually go with a fixed effect of the
  covariate in fform. NULL (default) for no random effects.

- data:

  Data frame. Observations with missing values in the variables of the
  model or in the weights are left out.

- start:

  Numeric vector, list or NULL. Starting values for each model
  coefficient. NA entries are replaced by the starting values of
  [`gcTMBstart`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md),
  and NULL (default) uses them for all coefficients; with covariates in
  fform, the coefficients of the covariates without a starting value are
  computed from starting values within each combination of the
  covariates (see
  [`gcTMBstart`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)),
  and 0 for them gives the pooled starting values of all the data.
  Alternatively, a vector named by parameter, e.g. c(b1=10), gives the
  same starting value to all coefficients of each named parameter. A
  list gives starting values of the other parameters too, with the
  components `fixef` (the coefficients, as the numeric vector above),
  `VarCorr` (covariance matrices of the random effects, named by the
  terms as returned by
  [`VarCorr`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md),
  or a single matrix for one term; nested random effects, e.g.
  `rform=b1 ~ 1 | Block/Plant`, are two terms with a matrix each,
  `VarCorr=list("Plant:Block"=..., Block=...)`; NA entries, and the
  correlations of a matrix with NA entries, start from the data) and
  `sigma` (the residual standard deviation, or the dispersion of the
  other families), e.g. `start=list(fixef=c(b1=100), sigma=2)`; the
  components not given start from the data. A start list has only these
  three components: the components `correlation` and `variance` of
  `fit$startvalues` are ignored, as the correlation structure and the
  variance function start from their `value` (see
  [`corAR1`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  and
  [`varFunc`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)).
  [`update.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/update.gcTMB.md)
  with `startfrom="fit"` gives such a list from a fit.

- fix:

  Logical vector or NULL. One entry for each model coefficient. If TRUE,
  a model coefficient is fixed to its value in start. Alternatively, a
  vector named by parameter, e.g. c(b1=TRUE), fixes all coefficients of
  the named parameters; their values must then be given in start, e.g.
  start=c(b1=10). NULL (default) fixes only the parameters that are
  fixed by default. The threshold (start of growth) b4 and the asymmetry
  b5 are fixed by default, at b4 = 0 (the curve starts at zero at t = 0)
  and b5 = 1 (the symmetric curve) unless given in start; so is the
  intercept b4 of the chapmanrichards and korf models, at the breast
  height of 1.3, while the rates b4 and b5 of the preecebaines model are
  estimated; fix=c(b4=FALSE) or fix=c(b5=FALSE), or an unnamed fix
  vector, estimates them. Without truncation, b4 is not used and always
  fixed, at 0 unless given in start. Covariates in fform of a parameter
  fixed by name or by default are ignored, with a warning: the
  coefficients of the covariates are fixed at zero (not at the value
  that a start named by parameter gives the intercept), so that all
  curves share the fixed value.

- correlation:

  A correlation structure or NULL. The autocorrelation of the residuals
  within groups over time,
  [`corAR1`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md),
  [`corCAR1`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md),
  [`corExp`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md),
  [`corGaus`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  or
  [`corARMA`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  (or the same structures of the package nlme), e.g.
  `corCAR1(form=~ time | ID)`, for the gaussian and lognormal (on the
  log scale) families. NULL (default) for independent residuals. See
  [`corStruct`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md);
  with a correlation structure, the weights are precision weights, with
  residual variance sigma^2/w. `corARMA` with several orders p or q fits
  the model for each combination and returns their comparison, a
  `gcTMBmodels` object (see
  [`fitmodels`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
  and
  [`corStruct`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)).

- variance:

  A variance function or NULL. Heteroscedastic residuals with the
  standard deviation sigma g,
  [`varIdent`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
  [`varPower`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
  [`varConstPower`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
  [`varExp`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
  the polynomial
  [`varPoly`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
  or the product
  [`varComb`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
  of these (or the same functions of the package nlme), e.g.
  `varIdent(form=~ 1 | Treatment)` for a variance for each treatment, or
  `varConstPower(form=~ rate(.))` for a standard deviation that grows
  with the growth rate of the curve, for the gaussian and lognormal (on
  the log scale) families. NULL (default) for a constant variance. See
  [`varFunc`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md).

- lower:

  Numeric, a single value or a vector. Lower bounds for the model
  coefficients b1-b5, a single value or a vector with the same length as
  start. Bounds of fixed coefficients are ignored; variance parameters
  are unbounded.

- upper:

  Numeric, a single value or a vector. Upper bounds for the model
  coefficients b1-b5, a single value or a vector with the same length as
  start.

- family:

  Character string. The distribution of the response, one of "gaussian",
  "lognormal", "binomial", "betabinomial", "beta", "poisson", "nbinom2",
  and "nbinom1". For the lognormal family, log(y) is normal with mean
  log f(t) and standard deviation sigma: the curve f is the median of a
  positive response, with a constant coefficient of variation; the mean
  is f(t) exp(sigma^2/2). The negative binomial families are for
  overdispersed counts, with variance mu (1 + mu/theta) for nbinom2 and
  mu (1 + phi) for nbinom1, and the beta-binomial family for
  overdispersed binomial counts, with variance n mu (1 - mu) (1 + (n -
  1)/(phi + 1)) for n trials, as in glmmTMB.

- model:

  Character string. The growth model: "logistic" (default), "gompertz",
  "hill", "weibull", "normal" or "gamma", each with an asymmetry
  parameter b5, "beta" or "beta_capped" for determinate growth,
  "chapmanrichards" or "korf" for height-diameter models in forestry,
  "preecebaines" for human growth in height, or "linear" for a straight
  line, see Details.

- truncated:

  Logical. If TRUE (default), the curve is truncated at a threshold time
  b4, by default fixed at 0: the response is zero up to b4 and then
  grows, see Details. FALSE for the curves without truncation. The beta,
  beta_capped, chapmanrichards, korf and preecebaines curves are never
  truncated.

- link:

  Named character vector or NULL. Links of the parameters b1-b5: NULL
  for the defaults, or links named by parameter, e.g.
  `link=c(b1="log", b3="inverse")`. The default is the identity link for
  all parameters, except the shape b3 of the weibull, gamma and korf
  models, which must be larger than 1 and has the link "logm1", log(b3 -
  1), by default (`link=c(b3="identity")` gives the shape itself), and
  the coefficient b2 of korf, which must be positive and has the log
  link by default, as it grows with t^(b3 - 1) to values the optimiser
  cannot handle on its own scale (`link=c(b2="identity")` gives b2
  itself). The links available for each parameter depend on its role in
  the model:

  - the asymptote b1: "identity", "log" or "logit" (for proportions);
    the slope b1 of the linear model: "identity" or "log";

  - the time b2 (inflection point, half the asymptote, middle of
    puberty), the rate b2 of chapmanrichards: "identity" or "log"; the
    coefficient b2 of korf: "log" or "identity"; the intercept b2 of the
    linear model: "identity";

  - a scale b3 (logistic, gompertz, normal): "identity", "inverse", with
    which its coefficients are the growth rate 1/b3, or "log"; the shape
    b3 of weibull, gamma and korf: "logm1", "identity" or "log"; any
    other b3 (the slope of hill, the shape of chapmanrichards, the end
    of growth of beta, the height of preecebaines): "identity" or "log";

  - b4 (the threshold or start of growth, the intercept of
    chapmanrichards and korf, the rate of preecebaines) and the
    asymmetry b5: "identity" or "log".

  A link that a model does not allow gives an error naming the allowed
  ones. The coefficients, and start, fix, lower, upper and curves of
  [`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
  are on the scale of the links, see Details.

- b1type:

  Character string. The meaning of b1: "asymptote" (default), or "rate"
  for the maximum growth rate of the curve, see Details. With "rate",
  covariates and random effects on b1 are effects on the maximum growth
  rate, which
  [`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md)
  and
  [`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
  can test.

- weights:

  Numeric vector or NULL. Weights, one for each row of data; NULL
  (default) for a weight of 1 for every row. Unlike the `weights` of
  nlme, which are variance functions (`varFunc`), these are numeric case
  weights of the log-likelihood; with a correlation structure, they are
  precision weights, as `weights=varFixed(~ 1/w)` in nlme.

- gsl:

  Numeric vector, list or NULL. Lower bounds of a grid search for the
  starting values, in the form of start: the coefficients, or a list
  with `fixef`, `VarCorr` (the variances of the random effects) and
  `sigma`, e.g. `gsl=list(VarCorr=1, sigma=0.5)`; NA for no bound. If
  gsl, gsu and gsn are all NULL (default), no grid search is performed
  and the starting values come from linear models (method "lm" of
  gcTMBstart); if any of them is given, the grid search runs, with NULL
  for the others meaning no bounds (the default ranges of b2 and b3) and
  10 grid points. A parameter is searched only with a range: both
  bounds, or the default ranges of b2 and b3. A grid with variances of
  the random effects or sigma is evaluated on the likelihood of the
  model with its random effects (much slower), otherwise without random
  effects. The grid search evaluates the likelihood at every point of
  the grid, without optimising, and the fit is a single optimisation
  from the best point. See
  [`gcTMBstart`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)
  for how gsl, gsu and gsn combine.

- gsu:

  Numeric vector, list or NULL. Upper bounds of a grid search, in the
  same form as gsl, e.g. `gsu=list(VarCorr=100, sigma=10)`; see gsl for
  NULL.

- gsn:

  Integer or NULL. Number of grid points: a single number for all the
  searched parameters, a vector for the coefficients in the form of
  start, or a list with `fixef`, `VarCorr` and `sigma`, e.g.
  `gsn=list(fixef=1, VarCorr=5, sigma=5)`; NA for 10 points, and 1 for a
  parameter that is not searched. `gsn=10` alone runs a grid search over
  the default ranges of b2 and b3; see gsl for NULL.

- control:

  List. Control parameters, the arguments of
  [`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md),
  e.g. `list(iter.max=2000)`. See
  [`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md)
  for details. A misspelled name, e.g. `restrat`, is read as the closest
  argument, with a message.

- verbose:

  Logical or integer. Progress messages to follow a long fit: FALSE
  (default) for none; TRUE for a line at each stage of the fit (starting
  values, building the TMB objective, fitting, the refinement at the
  threshold b4, the restart of `control=list(restart=TRUE)` and the
  covariance of the estimates, sdreport) with the time it took, and,
  during the optimisation, the negative log-likelihood, the largest
  absolute gradient and the elapsed time every 10 iterations; a whole
  number n for these lines every n iterations. The iterations are
  counted by the gradient evaluations of nlminb, one per iteration. At
  the first iteration a line says whether the optimisation *started*
  from a finite likelihood and gradient. A grid search of the starting
  values (gsl, gsu, gsn) says that it checks the likelihood at the grid
  points, and every 10 (or n) points the lowest negative log-likelihood
  so far; the fit starts from the best point, kept in `fit$startvalues`.
  In the console of RStudio or Positron and in terminals the messages
  are coloured: green for a good start, a converged optimiser and a
  largest absolute gradient below 1e-3 (the gradtol of
  [`converged`](https://emilskindersoe.github.io/gcTMB/reference/converged.md)),
  red for a likelihood that is not finite and an optimiser that did not
  converge, and the times green below 10 s, yellow below a minute and
  magenta above: the time of a stage by its duration, and the elapsed
  time of a progress line by the time since the previous line (e.g. the
  last 10 iterations), so that a colour other than green shows at a
  glance that the optimiser or the grid search slows down.
  `options(gcTMB.colour = FALSE)` turns the colours off, here and in the
  coefficient table of the printed summary (as does the environment
  variable NO_COLOR), `TRUE` on. The messages can be suppressed by
  [`suppressMessages`](https://rdrr.io/r/base/message.html), and
  [`refit`](https://emilskindersoe.github.io/gcTMB/reference/refit.md)
  reuses the argument as any other.

- ...:

  Only for misspelled argument names: a name within one or two letters
  of exactly one argument is read as that argument, with a message, e.g.
  `modle` as `model`, and the British or American spelling of an
  argument (e.g. `optimizer` for `optimiser` in `control`) without one;
  any other argument is an error, as for a function without `...`. The
  methods of gcTMB read misspelled arguments in the same way.

## Value

A gcTMB object, with methods for `print`, `summary`, `coef`, `vcov`,
`predict`, `confint`, `anova`, `plot` and others, see
[`gcTMB-methods`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md).
The time the fit took is kept in `fit$runtime`, in seconds: `total`, and
`fitting` for the optimisation alone (without the starting values, the
building of the TMB objective and the covariance of the estimates); the
bootstrap and other refits use it to offer parallel fits and to colour
their progress bar (see
[gcTMB_parallel](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-parallel.md)).
The starting values of the fit are kept in `fit$startvalues`, a start
list: the coefficients (`fixef`), the covariance matrices of the random
effects (`VarCorr`) and `sigma` (the residual standard deviation, or the
dispersion parameter of the family; absent for poisson and binomial),
whether they come from `start`, the grid search or the data, and, as a
record, the parameters of the correlation structure (`correlation`) and
of the variance function (`variance`) on their natural scales, as
[`corpars`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
and
[`varpars`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md).
It can be given as `start` to another fit, which ignores `correlation`
and `variance`.

## Details

The logistic, gompertz, hill, weibull, normal and gamma curves are
sigmoid growth curves, often used in agronomy and ecology; they increase
from 0 towards the asymptote b1:

- logistic: f(t) = b1 / (1 + exp(-(t - b2)/b3)), symmetric around b2,
  where the curve reaches half of its asymptote;

- gompertz: f(t) = b1 exp(-exp(-(t - b2)/b3)); it reaches exp(-1), about
  37\\ asymptote at b2 and approaches the asymptote more slowly than it
  leaves zero;

- hill: f(t) = b1 / (1 + (b2/t)^b3), a logistic curve in log t
  (log-logistic), b1 / (1 + exp(-b3 (log t - log b2))); b2 is the time
  at which the curve reaches half of its asymptote, and b3 the slope on
  the log time axis;

- weibull: f(t) = b1 (1 - exp(-(b3 - 1)/b3 (t/b2)^b3)); b2 is the
  inflection point and b3 \> 1 the shape;

- normal: f(t) = b1 Phi((t - b2)/b3), with the standard normal
  distribution function Phi; symmetric around b2, where the curve
  reaches half of its asymptote;

- gamma: f(t) = b1 F(t), with F the cumulative distribution function
  (CDF) of the gamma distribution with shape b3 \> 1 and scale b2/(b3 -
  1), whose density has its mode at b2: b2 is the inflection point and
  b3 the shape;

- linear: f(t) = b1 t + b2, a straight line with slope b1 and intercept
  b2, for comparison with the growth curves. It has no asymptote, does
  not use b3-b5 and is not truncated;
  [`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
  gives the times at which it reaches given responses
  (`type="absolute"`), and
  [`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  its constant rate b1.

Five more curves are never truncated: the beta curves of determinate
growth, the height-diameter models chapmanrichards and korf, common in
forestry, and the preecebaines model of human growth:

- chapmanrichards: f(t) = b4 + b1 (1 - exp(-b2 t))^b3, the
  Chapman-Richards curve of Richards (1959) in its usual form for
  height-diameter models, zero above the intercept b4 up to t = 0: b1 is
  the asymptote, b2 the rate, b3 the shape and b4 the intercept, fixed
  by default at the breast height of 1.3 m (`start=c(b4=0)` for a curve
  from zero, `fix=c(b4=FALSE)` to estimate it). For b3 \> 1 the
  inflection point is at log(b3)/b2, where the curve reaches (1 -
  1/b3)^b3 of its asymptote; for b3 \<= 1 it grows fastest at t = 0;

- beta: the beta growth function of Yin et al. (2003), eqn 8 (with b4 =
  0 there), f(t) = b1 (1 + (b3 - t)/(b3 - b2)) ((t - b4)/(b3 -
  b4))^((b3 - b4)/(b3 - b2)) for b4 \< t \< 2 b3 - b2, and zero
  otherwise: b1 is the maximum w_max, b2 the time t_m of the maximum
  growth rate, b3 the end of growth t_e, where the curve reaches b1, and
  b4 the start of growth t_b, b4 \< b2 \< b3. After b3 the curve falls
  back to zero at 2 b3 - b2, for responses that decline after their
  maximum, e.g. biomass lost after maturity;

- beta_capped: the same curve up to b3, and b1 from b3 on, the beta
  sigmoid growth function of Yin et al. for determinate growth that
  stops at its maximum;

- korf: f(t) = b4 + b1 exp(b2/((1 - b3) t^(b3 - 1))) for t \> 0, and b4
  up to t = 0, the Korf curve: b1 is the asymptote above the intercept
  b4, b2 \> 0 a coefficient, b3 \> 1 the shape, and b4 the intercept as
  for chapmanrichards. The inflection point is at t = (b2/b3)^(1/(b3 -
  1)), where the curve reaches exp(-b3/(b3 - 1)) of its asymptote;

- preecebaines: model 1 of Preece and Baines (1978) for human growth in
  height, f(t) = b1 - 2 (b1 - b3)/(exp(b4 (t - b2)) + exp(b5 (t - b2))):
  the adult height b1, the age b2 in the middle of puberty, the height
  b3 at b2, and the rates b4 \< b5 of growth before and during puberty,
  which are estimated by default.
  [`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  gives the peak of the pubertal growth spurt (the peak height
  velocity); `b1type="rate"` is not available.

**Relation to nlme.** Parts of the interface follow the package nlme
(Pinheiro and Bates, 2000), so that models can be moved between
[`nlme::nlme`](https://rdrr.io/pkg/nlme/man/nlme.html)/[`nlme::gnls`](https://rdrr.io/pkg/nlme/man/gnls.html)
and gcTMB:

- the fixed and random effects are formulas for the parameters, as the
  arguments `fixed` and `random` of
  [`nlme::nlme`](https://rdrr.io/pkg/nlme/man/nlme.html):
  `fform=b1 + b2 ~ trt` or `fform=list(b1 ~ trt, b2 ~ 1)`, and
  `rform=b1 + b2 ~ 1 | ID`. The random effects of a formula have an
  unstructured covariance matrix, as `pdSymm`; uncorrelated random
  effects, as `pdDiag`, are separate terms, e.g.
  `rform=list(b1 ~ 1 | ID, b2 ~ 1 | ID)` or `b1 ~ x || ID`. Nested
  factors (`1 | site/ID`) and the double bar use the syntax of lme4;

- the correlation structures
  [`corAR1`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md),
  [`corCAR1`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md),
  [`corExp`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  and
  [`corGaus`](https://emilskindersoe.github.io/gcTMB/reference/corStruct.md)
  have the arguments and the parameterisation of nlme, whose objects are
  accepted as well, and `residuals(fit, type="normalized")` gives the
  normalized residuals of nlme;

- the variance functions
  [`varIdent`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
  [`varPower`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
  [`varConstPower`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md),
  [`varExp`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
  and
  [`varComb`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md)
  go in the argument `variance` (the argument `weights` of nlme), with
  the arguments and parameterisation of nlme, plus the growth rate
  `rate(.)` as a covariate and the polynomial
  [`varPoly`](https://emilskindersoe.github.io/gcTMB/reference/varFunc.md);

- [`fixef`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md),
  [`ranef`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  and
  [`VarCorr`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-extract.md)
  are generics with the names of those of nlme, and work for gcTMB, nlme
  and lme4 fits whichever package is attached last;

- `predict` and `fitted` with `random=FALSE` correspond to `level=0` of
  nlme (the population curves), and with `random=TRUE` to the innermost
  level.

The differences: gcTMB fits by maximum likelihood (the Laplace
approximation with random effects), so its log-likelihoods, AIC and
likelihood ratio tests compare with nlme fits with `method="ML"`, not
with the default REML of
[`nlme::lme`](https://rdrr.io/pkg/nlme/man/lme.html) and
[`nlme::gls`](https://rdrr.io/pkg/nlme/man/gls.html); the integration
over the random effects is exact for gaussian responses with random
effects that enter the curve linearly, e.g. random asymptotes, where
nlme's linearisation can stop slightly short of the maximum. `coef`
returns the estimated coefficients and variance parameters, not the
coefficients of each group as `coef` of nlme (use
`predict(fit, type="parameters")` for those); `weights` are numeric
weights, not variance functions; and the results of `ranef` and
`VarCorr` have the format of lme4 (a list of data frames, and of
covariance matrices).
[`confint.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.gcTMB.md)
gives the intervals of `intervals` of nlme.

The asymmetry b5, the truncation at the threshold b4, the maximum growth
rates and inflection points, the rate 1/b3 and the small-sample
inference are described in the vignette,
[`vignette("gcTMB")`](https://emilskindersoe.github.io/gcTMB/articles/gcTMB.md);
the links in the argument `link`.

With `b1type="rate"`, b1 is the maximum growth rate of the curve, the
slope at its inflection point (see
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)),
instead of the asymptote; the asymptote is b1 divided by the maximum
growth rate of the curve with asymptote 1, which depends on b2-b5. The
model is the same as with the asymptote, unless b1 has random effects,
which are then random maximum growth rates. `predict(type="parameters")`
gives the asymptote as well. The maximum growth rate has a closed form
for all the models with b5 = 1, and for the logistic (Richards) and hill
curves also with an asymmetry b5; the gompertz, weibull, normal and
gamma models need b5 fixed at 1. The hill curve has a maximum growth
rate at a positive time only for b3 b5 \> 1. For the linear model, b1 is
the rate anyway.

## References

Pinheiro, J.C. and Bates, D.M. (2000). Mixed-Effects Models in S and
S-PLUS. Springer, New York.

Preece, M.A. and Baines, M.J. (1978). A new family of mathematical
models describing the human growth curve. Annals of Human Biology 5,
1-24.

Richards, F.J. (1959). A flexible growth function for empirical use.
Journal of Experimental Botany 10, 290-300.

Yin, X., Goudriaan, J., Lantinga, E.A., Vos, J. and Spiertz, H.J.
(2003). A flexible sigmoid function of determinate growth. Annals of
Botany 91, 361-371.

## See also

[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
for the maximum growth rate and its timing,
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
for the times to reach a level of the asymptote,
[`gcTMBstart`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBstart.md)
for the starting values.

## Examples

``` r
# logistic growth of the faba bean plants
fit <- gcTMB(Height ~ DAS, data=FabaHeights25, model="logistic")
summary(fit)
#> Call:
#> gcTMB(form = Height ~ DAS, data = FabaHeights25, model = "logistic")
#> 
#> Model:  logistic, truncated at b4 = 0
#> Family: gaussian, identity link for all parameters
#> 
#> Number of observations: 200
#> Log-likelihood: -699.2 (df = 4), AIC: 1406, BIC: 1420
#> 
#> Coefficients:
#>                Estimate Std. Error t value Pr(>|t|)    
#> b1:(Intercept) 120.7851     3.6524   33.07   <2e-16 ***
#> -------------------------------------------------------
#> b2:(Intercept)  30.7300     0.6822   45.05   <2e-16 ***
#> -------------------------------------------------------
#> b3:(Intercept)  12.8808     0.9769   13.19   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Residual standard deviation: 8.043 on 197 degrees of freedom
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 3.4e-08

# the other models, compared by AIC
fitg <- gcTMB(Height ~ DAS, data=FabaHeights25, model="gompertz")
fith <- gcTMB(Height ~ DAS, data=FabaHeights25, model="hill")
fitw <- gcTMB(Height ~ DAS, data=FabaHeights25, model="weibull")
fitn <- gcTMB(Height ~ DAS, data=FabaHeights25, model="normal")
fitgam <- gcTMB(Height ~ DAS, data=FabaHeights25, model="gamma")
fitlin <- gcTMB(Height ~ DAS, data=FabaHeights25, model="linear")
# the forestry models from zero instead of their default intercept, the breast height of 1.3 m
fitcr <- gcTMB(Height ~ DAS, data=FabaHeights25, model="chapmanrichards", start=c(b4=0))
fitb <- gcTMB(Height ~ DAS, data=FabaHeights25, model="beta_capped")
fitk <- gcTMB(Height ~ DAS, data=FabaHeights25, model="korf", start=c(b4=0))
AIC(fit, fitg, fith, fitw, fitn, fitgam, fitlin, fitcr, fitb, fitk)
#>        df      AIC
#> fit     4 1406.470
#> fitg    4 1407.658
#> fith    4 1409.892
#> fitw    4 1407.757
#> fitn    4 1406.412
#> fitgam  4 1409.685
#> fitlin  3 1443.592
#> fitcr   4 1410.100
#> fitb    4 1406.751
#> fitk    4 1415.341

# a height-diameter model from the breast height of 1.3 m, the default intercept b4
gcTMB(Height ~ DBH, data=PineHeightDiameter, model="chapmanrichards")
#> Call:
#> gcTMB(form = Height ~ DBH, data = PineHeightDiameter, model = "chapmanrichards")
#> 
#> Model:  chapmanrichards
#> Family: gaussian, identity link for all parameters
#> 
#> Coefficients:
#> b1:(Intercept)  b2:(Intercept)  b3:(Intercept)  
#>       45.71868         0.01965         1.05978  
#> Fixed: b4:(Intercept) = 1.3
#> 
#> Residual standard deviation: 2.434

# the Richards curve: the logistic model with an estimated asymmetry b5
fitr5 <- gcTMB(Height ~ DAS, data=FabaHeights25, fix=c(b5=FALSE))
coef(fitr5)
#> b1:(Intercept) b2:(Intercept) b3:(Intercept) b5:(Intercept)      log_sigma 
#>    120.9525457     30.6657471     12.9844198      0.9728521      2.0772341 

# the rate 1/b3 instead of the scale b3
gcTMB(Height ~ DAS, data=FabaHeights25, link=c(b3="inverse"))
#> Call:
#> gcTMB(form = Height ~ DAS, data = FabaHeights25, link = c(b3 = "inverse"))
#> 
#> Model:  logistic, truncated at b4 = 0
#> Family: gaussian, inverse link for b3, identity link for the other parameters
#> 
#> Coefficients:
#> b1:(Intercept)  b2:(Intercept)  b3:(Intercept)  
#>      120.78512        30.72998         0.07764  
#> 
#> Residual standard deviation: 8.043

# treatment effects on the asymptote as ratios, with the log link
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fitl <- gcTMB(Height ~ DAS, fform=b1 ~ trt, data=FabaHeights25, link=c(b1="log"))
exp(coef(fitl)[2:5])
#> b1:trt0.3 b1:trt0.5 b1:trt0.6 b1:trt0.8 
#>  1.007483  1.077149  1.075851  1.050422 

# treatment effects on the asymptote and random effects of the plants
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fitre <- gcTMB(Height ~ DAS, fform=b1 ~ trt, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25)
summary(fitre)
#> Call:
#> gcTMB(form = Height ~ DAS, fform = b1 ~ trt, rform = b1 + b2 ~ 
#>     1 | Plant_ID, data = FabaHeights25)
#> 
#> Model:  logistic, truncated at b4 = 0
#> Family: gaussian, identity link for all parameters
#> 
#> Number of observations: 200, groups: Plant_ID 25
#> Log-likelihood: -509.5 (df = 11), AIC: 1041, BIC: 1077
#> 
#> Coefficients:
#>                Estimate Std. Error z value Pr(>|z|)    
#> b1:(Intercept) 115.7419     4.0576  28.525   <2e-16 ***
#> b1:trt0.3       -3.1567     5.6806  -0.556   0.5784    
#> b1:trt0.5        9.8496     5.5933   1.761   0.0782 .  
#> b1:trt0.6       11.1367     5.6175   1.982   0.0474 *  
#> b1:trt0.8        8.9827     5.6351   1.594   0.1109    
#> -------------------------------------------------------
#> b2:(Intercept)  30.8745     0.5402  57.151   <2e-16 ***
#> -------------------------------------------------------
#> b3:(Intercept)  12.8441     0.2498  51.418   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> Unadjusted Wald tests; tests of the differences between curves adjusted for
#> their number: partest().
#> 
#> Random effects:
#>  Groups   Name Std.Dev. Corr 
#>  Plant_ID b1   8.84          
#>           b2   2.55     -0.33
#> 
#> Residual standard deviation: 2.075
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 1.5e-05

# treatment effects on the maximum growth rate, b1 with b1type = "rate", tested by a likelihood
# ratio test and compared with the first treatment
fitr <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25, b1type="rate")
fitr0 <- gcTMB(Height ~ DAS, fform=b2 ~ trt, data=FabaHeights25, b1type="rate")
anova(fitr0, fitr)
#> Likelihood ratio tests of gcTMB models
#> 
#>       npar    AIC    BIC  logLik deviance     LR Df  Pr(>LR)   
#> fitr0    8 1409.4 1435.8 -696.71   1393.4                      
#> fitr    12 1401.8 1441.4 -688.90   1377.8 15.619  4 0.003576 **
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
partest(fitr, newdata=data.frame(trt=levels(FabaHeights25$trt)))
#> Differences to the reference of b1 (maximum growth rate):
#> 
#> Reference: trt=0.1 (estimate 2.441, 95% CI 2.241 to 2.642)
#>  contrast          estimate     SE t.ratio lower.CL upper.CL p.value
#>  trt=0.3 - trt=0.1  -0.0149 0.0776  -0.193 -0.20635    0.176  0.9991
#>  trt=0.5 - trt=0.1   0.2053 0.0822   2.498  0.00247    0.408  0.0462
#>  trt=0.6 - trt=0.1   0.2180 0.0835   2.611  0.01197    0.424  0.0344
#>  trt=0.8 - trt=0.1   0.1624 0.0839   1.937 -0.04457    0.369  0.1705
#> 
#> Wald t tests on 189 degrees of freedom.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 4 comparisons.
#> P value adjustment: single-step (Dunnett) method for 4 tests.

# residuals of each plant correlated over time, continuous-time AR(1)
fitc <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25,
              correlation=corCAR1(form=~ DAS | Plant_ID))
corpars(fitc)
#>      rho 
#> 0.953607 

# progress of the fit: its stages, and every 5 iterations of the optimiser
fitv <- gcTMB(Height ~ DAS, rform=b1 + b2 ~ 1 | Plant_ID, data=FabaHeights25, verbose=5)
#> gcTMB: starting values (linear models) ... 
#> 0.0 s
#> gcTMB: building the TMB objective ... 
#> 0.1 s
#> gcTMB: fitting
#>   started: -logLik 550.96207 at the starting values
#>   iter    5  -logLik 519.76669  max|grad| 2.00e+01  0.1 s
#>   iter   10  -logLik 515.64564  max|grad| 3.87e+00  0.2 s
#>   iter   15  -logLik 514.09977  max|grad| 1.40e+00  0.2 s
#>   iter   20  -logLik 513.68304  max|grad| 5.57e-01  0.2 s
#>   iter   25  -logLik 513.67481  max|grad| 8.42e-05  0.3 s
#>   25 iterations, -logLik 513.67481, 0.2 s: relative convergence (4)
#> gcTMB: covariance of the estimates (sdreport) ... 
#> 0.1 s
#> gcTMB: fitted in 0.3 s

# pod counts with a poisson distribution
gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson")
#> Call:
#> gcTMB(form = Pods ~ DAS, data = FabaCounts23, family = "poisson")
#> 
#> Model:  logistic, truncated at b4 = 0
#> Family: poisson, identity link for all parameters
#> 
#> Coefficients:
#> b1:(Intercept)  b2:(Intercept)  b3:(Intercept)  
#>         16.361          71.947           1.569  

# no pods before a threshold b4, after which the count grows
fitt <- gcTMB(Pods ~ DAS, data=FabaCounts23, family="poisson", fix=c(b4=FALSE))
coef(fitt)
#> b1:(Intercept) b2:(Intercept) b3:(Intercept) b4:(Intercept) 
#>      17.690093      72.296815       2.117993      65.000000 
```
