# Tests of the differences of a parameter between growth curves

Compares a parameter of the population curves (random effects at zero)
between the rows of `newdata`, e.g. the treatment levels: every row
against a reference row (`contrasts="dunnett"`, the default), or every
pair of rows (`contrasts="tukey"`), with the tests adjusted for the
number of comparisons; the summary of the fit
([`summary.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md))
gives unadjusted tests of the coefficients. For each comparison it gives
the difference of the parameter on the scale of its link, its standard
error from the covariance of the fixed effects, a Wald test of no
difference, and a confidence interval. With `b1type="rate"` in
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md), b1
is the maximum growth rate, and
`partest(fit, newdata=newdata, parm="b1")` compares the maximum growth
rates.

## Usage

``` r
partest(x, ...)

# S3 method for class 'gcTMB'
partest(
  x,
  contrasts = c("dunnett", "tukey", "rest"),
  parm = "b1",
  ref = 1,
  adjust = "single-step",
  level = 0.95,
  nsim = 1e+05,
  by = NULL,
  average = NULL,
  cld = FALSE,
  interaction = FALSE,
  subset = NULL,
  newdata = NULL,
  ...
)

# S3 method for class 'timetoTMB'
partest(
  x,
  contrasts = c("dunnett", "tukey", "rest"),
  parm = NULL,
  ref = 1,
  adjust = "single-step",
  level = 0.95,
  nsim = 1e+05,
  ratio = FALSE,
  by = NULL,
  average = NULL,
  cld = FALSE,
  interaction = FALSE,
  subset = NULL,
  newdata = NULL,
  ...
)

# S3 method for class 'maxrateTMB'
partest(
  x,
  contrasts = c("dunnett", "tukey", "rest"),
  parm = NULL,
  ref = 1,
  adjust = "single-step",
  level = 0.95,
  nsim = 1e+05,
  ratio = FALSE,
  by = NULL,
  average = NULL,
  cld = FALSE,
  interaction = FALSE,
  subset = NULL,
  newdata = NULL,
  ...
)

# S3 method for class 'aucTMB'
partest(
  x,
  contrasts = c("dunnett", "tukey", "rest"),
  parm = NULL,
  ref = 1,
  adjust = "single-step",
  level = 0.95,
  nsim = 1e+05,
  ratio = FALSE,
  by = NULL,
  average = NULL,
  cld = FALSE,
  interaction = FALSE,
  subset = NULL,
  newdata = NULL,
  ...
)

# S3 method for class 'partestTMB'
print(x, digits = 3, n = NULL, latex = FALSE, ...)
```

## Arguments

- x:

  A gcTMB object, the result of
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md);
  a timetoTMB, maxrateTMB or aucTMB object, the result of
  [`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
  [`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
  or [`auc`](https://emilskindersoe.github.io/gcTMB/reference/auc.md);
  or for print, a partestTMB object.

- ...:

  Not used by partest. For print with `latex=TRUE`, the arguments of
  [`toLatex.partestTMB`](https://emilskindersoe.github.io/gcTMB/reference/toLatex.partestTMB.md).

- contrasts:

  Character string. The comparisons: "dunnett" (default) for each curve
  against the reference curve `ref` (each curve minus the reference),
  "tukey" for all the pairs of curves (each later curve minus each
  earlier one, the change from the earlier, as `Tukey` of multcomp and
  the coefficients of
  [`summary.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md);
  the reverse of [`pairs()`](https://rdrr.io/r/graphics/pairs.html) of
  emmeans), or "rest" for the reference curve against the mean of all
  the other curves (with equal weights; within each group of `by`), a
  single comparison, e.g. whether the genotype with the largest
  asymptote exceeds the others on average, see Details

- parm:

  Character string. For a gcTMB object, the parameter to compare, "b1"
  to "b5". For a timetoTMB object, the levels to compare, e.g. `50` or
  `"50%"` (or `"y=10"` for absolute levels), for a maxrateTMB object the
  quantities, "tmax", "rate" or "fraction", and for an aucTMB object the
  intervals, e.g. `"[0,60]"`; NULL (default) for all of them. For a
  gcTMB object, several parameters, e.g. `c("b1", "b2")`, or NULL for
  all the parameters with covariates in fform, are compared in a part of
  the table each, every one with its own adjustment for the number of
  comparisons.

- ref:

  Integer, character string, a vector or named list with an entry for
  each covariate, or an unnamed list of several of these. The reference
  curve for `contrasts="dunnett"` and `contrasts="rest"`: its position
  (within each group of `by`), or its name as in the row names of the
  result; the first curve by default. With several covariates, the
  reference level of each, in the order of the covariates in the names
  of the curves or named by them, as a level or its position among the
  levels of the curves, e.g. `ref=c(2, 1, 1)`,
  `ref=c(Genotype="Stella", Treatment="Irrigated", Soil="Loamy")`, or
  `ref=list(Genotype="Stella", Soil=2)` to mix levels and positions (a
  named list); an unnamed list gives several references, e.g.
  `ref=list(1, 3)` or
  `ref=list(c(Genotype="Lynx"), c(Genotype="Stella"))`: the contrasts of
  each, in one family for the adjustment (a contrast that two references
  share is given once); with `contrasts="rest"` and every curve as a
  reference, `ref=as.list(1:4)` for four curves, each curve against the
  mean of the others; the covariates of `by` can be left out (and are
  not used if named), as they are the same within each group. The
  printed table names the reference above the comparisons; with
  Dunnett's contrasts, with the estimate of the reference curve and its
  unadjusted confidence limits, on the scale of the response (through
  the inverse link), so that the differences can be read against it.
  That estimate is not tested and is not one of the comparisons of the
  adjustment. Not used for `contrasts="tukey"`

- adjust:

  Character string. Adjustment for the number of comparisons:
  "single-step" (default) for the single-step adjustment of the p-values
  and simultaneous confidence intervals (Tukey's or Dunnett's method, by
  `contrasts`), a method of
  [`p.adjust`](https://rdrr.io/r/stats/p.adjust.html) for adjusted
  p-values only, e.g. "holm", or "none"

- level:

  Numeric between 0 and 1. The level of the confidence intervals

- nsim:

  Integer. Number of simulations of the largest absolute test statistic
  for `adjust="single-step"`

- by:

  Character vector or NULL. Covariates whose groups the comparisons are
  made within, e.g. `by=c("Treatment", "Soil")` to compare the genotypes
  within each combination of treatment and soil, with a part of the
  table for each group, see Details. NULL (default) for no groups.

- average:

  Character vector or NULL. Covariates to average over, with equal
  weights: the curves are compared by their marginal means, e.g.
  `average=c("Soil", "Treatment")` to compare the genotypes on average
  over the soils and treatments, see Details. NULL (default) for no
  averaging.

- cld:

  Logical. If TRUE, a compact letter display of the curves: their
  estimates (or marginal means) with letters, such that curves sharing a
  letter do not differ significantly at the level `1 - level`, in the
  attribute `"means"` and printed before the comparisons, see Details.
  It needs all the pairs, `contrasts="tukey"`, the default with cld.
  FALSE (default) for none.

- interaction:

  Logical. If TRUE, interaction contrasts: the contrasts of the curves
  within each group of `by` (as `contrasts` and `ref` give them),
  compared between the groups, each group minus the first (all the pairs
  of groups with `contrasts="tukey"`), e.g. with `by="Treatment"`,
  `contrasts="rest"` and `ref=as.list(1:4)`, for each genotype its
  difference from the mean of the others under NotIrrigated minus that
  under Irrigated: whether the treatment changes the genotype
  differently from the others. They are one family for the adjustment
  (within each level, quantity or interval for timetoTMB, maxrateTMB and
  aucTMB objects), and need `by`, with the same curves in each of its
  groups. With Dunnett's contrasts of a model with treatment contrasts,
  they are its interaction coefficients, see the examples. FALSE
  (default): the contrasts within each group, as described above.

- subset:

  A logical expression in the covariates of the curves, or NULL. The
  curves compared are those for which it is TRUE, as
  [`subset()`](https://rdrr.io/r/base/subset.html) of base R, among the
  default curves (every combination of the levels, see Details), the
  curves of newdata, or those of a timetoTMB, maxrateTMB or aucTMB
  object; e.g.
  `subset = Soil == "Loamy" & Genotype %in% c("Lynx", "Melodie")`
  instead of a newdata with these levels. Variables that are not
  covariates of the curves are taken from the calling environment. The
  selection is made before `average`, so the means are over the curves
  selected. NULL (default) for all the curves.

- newdata:

  Data frame or NULL. The values of the covariates in fform, one row for
  each curve to compare; the rows are named as in
  [`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md).
  NULL (default) for every combination of the levels of the categorical
  covariates of `parm`, see Details. For a timetoTMB, maxrateTMB or
  aucTMB object, the curves to compare instead of those of the object:
  the times, rates or areas are computed again for the rows of newdata,
  with the levels (intervals) and the other settings of the object (e.g.
  `random`, `type`); NULL (default) for the curves of the object. Mostly
  not needed: `subset` selects among the default curves.

- ratio:

  Logical. For timetoTMB, maxrateTMB and aucTMB objects: if TRUE, the
  differences of the logs of the estimates, with the ratios and their
  confidence limits; the estimates must be positive. FALSE (default) for
  the differences on the scale of the estimates.

- digits:

  Integer. Number of significant digits

- n:

  Integer or NULL. The maximum number of comparisons printed; NULL
  (default) for the option `gcTMB.print.max`, 100 unless set, e.g.
  `options(gcTMB.print.max = 200)`; `Inf` for all. When comparisons are
  left out, a note at the end says how many, and how to show or extract
  all of them

- latex:

  Logical. If TRUE, print the table as a LaTeX table instead, see
  [`toLatex.partestTMB`](https://emilskindersoe.github.io/gcTMB/reference/toLatex.partestTMB.md),
  with all the comparisons; the arguments in `...` (e.g. `caption`,
  `label`, `sideways`, `file`) are passed to it. FALSE (default) for the
  table in the console.

## Value

A data frame of class partestTMB with a row for each comparison, named
"a - b" (with `interaction=TRUE` "(a - b) x (g2 - g1)" for the groups g1
and g2 of `by`; preceded by the level, quantity or interval for
timetoTMB, maxrateTMB and aucTMB objects, e.g. "rate: a - b"): the
estimated difference a - b, its standard error, the test statistic, the
p-value and the confidence limits, with the ratio and its limits for the
log link or `ratio=TRUE`. With `average` or `cld=TRUE`, the attribute
`"means"` is a data frame of the estimates of the curves (marginal means
with average): their family (the group of `by`, the parameter, level,
quantity or interval), curve, mean, SE and unadjusted confidence limits,
with `exp.mean`, `exp.lower` and `exp.upper` on the original scale for
the log scale, and with cld the letters in `group`.

## Details

The tests use t quantiles with small-sample inference
([`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md)),
and normal quantiles otherwise. The contrasts and the adjustment for the
number of comparisons are separate choices, as in the multcomp package
(Hothorn, Bretz and Westfall, 2008): the contrasts say which differences
are tested, and the adjustment how their p-values and confidence
intervals account for the number of them.

By default (`adjust="single-step"`), the p-values and the confidence
intervals are adjusted by the single-step method, the default adjustment
of `summary.glht` in multcomp: they use the distribution of the largest
absolute test statistic of all the comparisons, given the correlations
of the differences, so that the intervals cover all the differences
simultaneously with probability `level`. For the comparisons with a
reference, this is Dunnett's test, and for all the pairs, Tukey's
honestly significant differences, both generalised to any covariance of
the estimates. Dunnett's test controls the familywise error rate of the
comparisons with the reference only, so its critical value is smaller
than Tukey's for the same rows. The distribution is simulated, with
`nsim` draws, which gives the adjusted p-values to about 0.002 for the
default; the simulation has its own seed and leaves the random number
generator as it was. The other methods of
[`p.adjust`](https://rdrr.io/r/stats/p.adjust.html), e.g. "holm", adjust
the p-values only, and the confidence intervals are then not adjusted;
"none" gives the unadjusted Wald tests.

With `contrasts="rest"`, the reference curve is compared with the mean
of all the other curves, each with the same weight however many
observations it has: the difference of the reference from that mean (the
row "ref - rest"), one test per group of `by`, so that no adjustment is
needed within a group. It says whether the reference is larger or
smaller than the others on average, not that it differs from each of
them, which the comparisons with `contrasts="dunnett"` test. On the log
scale (the log link, or `ratio=TRUE`), the mean of the others is their
geometric mean.

For a parameter with the log link, the differences are log ratios, and
the ratios with their confidence limits are given as well. Whether all
the curves have the same value of the parameter is tested by a
likelihood ratio test of the models with and without the covariates of
the parameter, see
[`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md).
With treatment contrasts in fform and the levels in newdata in the order
of the factor, the differences to the first level are the coefficients
of the parameter in the summary of the fit, and `adjust="none"` gives
their unadjusted tests of the summary.

`partest` also compares the estimates of
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
and
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
between their curves: the times to reach each level, or the time, value
and fraction of the asymptote at the maximum growth rate, as differences
on their own scale, or as ratios with `ratio=TRUE`. The comparisons are
made within each level (timeto) or quantity (maxrate), each with its own
adjustment for the number of comparisons, as the `by` groups of emmeans.
The standard errors are those of the estimates: for the curves of new
groups of a model with random effects (`random=TRUE` in timeto and
maxrate), the variance of the random effects is left out, as the curves
differ by the covariates only. These comparisons are exploratory: with
`b1type="rate"` in
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md),
the maximum growth rate is a parameter of the model, with likelihood
ratio tests in
[`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md),
random effects and covariates of its own, and profile intervals.

Without `newdata`, the curves are those of every combination of the
levels of the categorical covariates of `parm`, with its numeric
covariates at their medians, as the default of
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md);
the other covariates of fform do not change the parameter.

For a timetoTMB, maxrateTMB or aucTMB object of the default curves (no
curves and no newdata) of two or more categorical covariates, and
without `by` and `average`, the comparisons depend on its argument
`pinteractions`. FALSE (default): the main effects, the levels of each
covariate averaged over the levels of the others with equal weights (as
`average`), each covariate a family of its own for the adjustment within
each level, quantity or interval. TRUE: the curves of all the
combinations of the levels, and in a family of their own the two-way
interactions with treatment contrasts, the difference of the contrast of
a level of one covariate between a level of another and its reference,
as in
[`summary.maxrateTMB`](https://emilskindersoe.github.io/gcTMB/reference/estimates-summary.md).
A `ref` with an entry for each covariate sets the reference level of
each main effect.

With `by`, the curves are grouped by the values of these covariates, and
the curves are compared within each group only, by the covariates that
differ between them, as the `by` groups of emmeans: e.g. with
`by="Soil"`, the genotypes on each soil. Each group is a family of its
own for the adjustment, as in emmeans, and a part of the printed table;
for timetoTMB, maxrateTMB and aucTMB objects, within each level,
quantity or interval. Without `newdata`, the covariates of `by` vary in
the curves of a gcTMB object even if they do not change `parm`; for
timetoTMB, maxrateTMB and aucTMB objects, they must be covariates of the
curves, from their `newdata` or its default. When the differences are
the same in every group, e.g. the genotype differences of b1 on each
soil without an interaction of genotype and soil on b1, a note below the
table says so. The differences of times and rates can differ between
groups without an interaction, as they depend on the parameters
nonlinearly.

With `average`, the curves are first averaged over the covariates it
names, with equal weights (each combination of their levels counts the
same, however many observations it has), as the marginal means of
emmeans: e.g. the asymptote of each genotype averaged over the soils and
treatments. The comparisons are then of these marginal means, and the
printed result shows the means first, with unadjusted confidence limits.
For a gcTMB object the parameter is linear in the coefficients on the
scale of its link, so the mean is the parameter of the averaged design
(on the log scale for the log link, a geometric mean on the original
scale), exactly. For timetoTMB, maxrateTMB and aucTMB objects the
estimates (times, rates or areas) are averaged, within each level,
quantity or interval, and the covariance of the averages is A V A', with
A the weights and V the covariance of the estimates; the average is
linear in the estimates, so this adds no approximation to their delta
method. With interactions, the marginal means average differences that
change between the levels averaged over, and should be read with them.
Without newdata, the covariates of `average` vary in the curves of a
gcTMB object; for timetoTMB, maxrateTMB and aucTMB objects they must be
covariates of the curves. `average` and `by` can be combined, e.g. the
genotypes on each soil, averaged over the treatments.

With `cld=TRUE`, the result has a compact letter display of the curves
(Piepho, 2004): the estimates of the curves (or their marginal means,
with `average`) with their standard errors and unadjusted confidence
limits, in the attribute `"means"`, with a column `group` of letters,
such that two curves share a letter when their difference is not
significant at the level `1 - level` (0.05 by default), by the p-values
of the table. The letters need all the pairs, so `contrasts` is
`"tukey"` by default with `cld=TRUE`, and other contrasts are an error.
With the single-step adjustment, two curves share a letter exactly when
the simultaneous confidence interval of their difference covers 0; with
`adjust="none"` the letters come from unadjusted p-values, which a note
says. The letters are made within each family of the adjustment: each
group of `by`, each parameter, and each level, quantity or interval for
timetoTMB, maxrateTMB and aucTMB objects. "a" goes to the largest
estimate, and the next letters follow the estimates down; for the log
link or `ratio=TRUE`, the means are on the log scale, and given on the
original scale as well. The letters are found by the insert-and-absorb
algorithm of Piepho (2004), with its sweep of redundant letters, and
printed aligned in columns, as in emmeans. They should be read with
care: "not significantly different" does not mean "equal" (a curve with
a large standard error may share a letter with curves that differ much),
and they need not be transitive: a curve with "ab" does not differ
significantly from the curves with "a" nor from those with "b", although
these differ from each other. The comparisons and their confidence
intervals say more.

The printed table can be written as a LaTeX table by `toLatex`, with the
rules of the booktabs package. A table wider than the text, estimated
from the number of characters of its columns, is set as a
`sidewaystable` of the rotating package, turned by 90 degrees on its
page.

## References

Dunnett, C. W. (1955). A multiple comparison procedure for comparing
several treatments with a control. Journal of the American Statistical
Association 50, 1096-1121.

Hothorn, T., Bretz, F. and Westfall, P. (2008). Simultaneous inference
in general parametric models. Biometrical Journal 50, 346-363.

Piepho, H.-P. (2004). An algorithm for a letter-based representation of
all-pairwise comparisons. Journal of Computational and Graphical
Statistics 13, 456-466.

## See also

[`toLatex.partestTMB`](https://emilskindersoe.github.io/gcTMB/reference/toLatex.partestTMB.md)
for a LaTeX table of the comparisons

## Examples

``` r
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
# b1 as the maximum growth rate, on the log scale: differences of log rates
fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25, b1type="rate", link=c(b1="log"))
# each treatment against the first level, by Dunnett's method
partest(fit, parm="b1")
#> Differences to the reference of b1 (maximum growth rate) on the scale of its log link:
#> 
#> Reference: trt=0.1 (estimate 2.441, 95% CI 2.249 to 2.65)
#>  contrast          estimate     SE t.ratio ratio lower.CL upper.CL p.value
#>  trt=0.3 - trt=0.1 -0.00614 0.0319  -0.193 0.994    0.919     1.07  0.9990
#>  trt=0.5 - trt=0.1  0.08075 0.0323   2.502 1.084    1.001     1.17  0.0451
#>  trt=0.6 - trt=0.1  0.08555 0.0327   2.617 1.089    1.005     1.18  0.0335
#>  trt=0.8 - trt=0.1  0.06441 0.0332   1.940 1.067    0.983     1.16  0.1662
#> 
#> Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios.
#> Wald t tests on 189 degrees of freedom.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 4 comparisons.
#> P value adjustment: single-step (Dunnett) method for 4 tests.
# all the pairs, by Tukey's method, for the curves given in newdata
nd <- data.frame(trt=levels(FabaHeights25$trt))
partest(fit, newdata=nd, parm="b1", contrasts="tukey")
#> Pairwise differences of b1 (maximum growth rate) on the scale of its log link:
#> 
#>  contrast          estimate     SE t.ratio ratio lower.CL upper.CL p.value
#>  trt=0.3 - trt=0.1 -0.00614 0.0319  -0.193 0.994    0.910     1.09  0.9997
#>  trt=0.5 - trt=0.1  0.08075 0.0323   2.502 1.084    0.992     1.19  0.0946
#>  trt=0.6 - trt=0.1  0.08555 0.0327   2.617 1.089    0.995     1.19  0.0719
#>  trt=0.8 - trt=0.1  0.06441 0.0332   1.940 1.067    0.973     1.17  0.3000
#>  trt=0.5 - trt=0.3  0.08689 0.0312   2.787 1.091    1.001     1.19  0.0460
#>  trt=0.6 - trt=0.3  0.09168 0.0316   2.900 1.096    1.004     1.20  0.0334
#>  trt=0.8 - trt=0.3  0.07054 0.0322   2.194 1.073    0.982     1.17  0.1867
#>  trt=0.6 - trt=0.5  0.00479 0.0320   0.150 1.005    0.920     1.10  0.9999
#>  trt=0.8 - trt=0.5 -0.01634 0.0325  -0.502 0.984    0.899     1.08  0.9871
#>  trt=0.8 - trt=0.6 -0.02114 0.0329  -0.642 0.979    0.894     1.07  0.9681
#> 
#> Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios.
#> Wald t tests on 189 degrees of freedom.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Tukey) method for 10 comparisons.
#> P value adjustment: single-step (Tukey) method for 10 tests.
# the last treatment against the mean of the others
partest(fit, newdata=nd, parm="b1", contrasts="rest", ref=nlevels(FabaHeights25$trt))
#> Differences of the reference from the mean of the other curves of b1 (maximum growth rate) on the scale of its log link:
#> 
#> Reference: trt=0.8
#>  contrast       estimate     SE t.ratio ratio lower.CL upper.CL p.value
#>  trt=0.8 - rest   0.0244 0.0262    0.93  1.02    0.973     1.08  0.3557
#> 
#> rest: the mean of the other curves, with equal weights; the ratio is to their geometric mean.
#> Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios.
#> Wald t tests on 189 degrees of freedom.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step method for 1 comparisons.
#> P value adjustment: single-step method for 1 tests.
# a compact letter display: treatments sharing a letter do not differ significantly
partest(fit, newdata=nd, parm="b1", cld=TRUE)
#> Estimates of b1 (maximum growth rate), with a compact letter display:
#> 
#>  curve    mean     SE lower.CL upper.CL exp(mean) exp.lower exp.upper group
#>  trt=0.1 0.893 0.0416    0.810    0.975      2.44      2.25      2.65    ab
#>  trt=0.3 0.886 0.0411    0.805    0.967      2.43      2.24      2.63     b
#>  trt=0.5 0.973 0.0406    0.893    1.053      2.65      2.44      2.87    a 
#>  trt=0.6 0.978 0.0406    0.898    1.058      2.66      2.45      2.88    a 
#>  trt=0.8 0.957 0.0410    0.876    1.038      2.60      2.40      2.82    ab
#> 
#> Confidence limits of the means: unadjusted, 0.95.
#> Means on the log scale, with exp(mean) and its limits on the original scale.
#> Curves sharing a letter do not differ significantly at the 0.05 level (single-step (Tukey) method for 10 comparisons).
#> 
#> Pairwise differences of b1 (maximum growth rate) on the scale of its log link:
#> 
#>  contrast          estimate     SE t.ratio ratio lower.CL upper.CL p.value
#>  trt=0.3 - trt=0.1 -0.00614 0.0319  -0.193 0.994    0.910     1.09  0.9997
#>  trt=0.5 - trt=0.1  0.08075 0.0323   2.502 1.084    0.992     1.19  0.0946
#>  trt=0.6 - trt=0.1  0.08555 0.0327   2.617 1.089    0.995     1.19  0.0719
#>  trt=0.8 - trt=0.1  0.06441 0.0332   1.940 1.067    0.973     1.17  0.3000
#>  trt=0.5 - trt=0.3  0.08689 0.0312   2.787 1.091    1.001     1.19  0.0460
#>  trt=0.6 - trt=0.3  0.09168 0.0316   2.900 1.096    1.004     1.20  0.0334
#>  trt=0.8 - trt=0.3  0.07054 0.0322   2.194 1.073    0.982     1.17  0.1867
#>  trt=0.6 - trt=0.5  0.00479 0.0320   0.150 1.005    0.920     1.10  0.9999
#>  trt=0.8 - trt=0.5 -0.01634 0.0325  -0.502 0.984    0.899     1.08  0.9871
#>  trt=0.8 - trt=0.6 -0.02114 0.0329  -0.642 0.979    0.894     1.07  0.9681
#> 
#> Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios.
#> Wald t tests on 189 degrees of freedom.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Tukey) method for 10 comparisons.
#> P value adjustment: single-step (Tukey) method for 10 tests.

# the times to 50% and 90% of the asymptote, and the maximum growth rates, as ratios
fit2 <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
partest(timeto(fit2, level=c(50, 90)))
#> Differences to the reference of the times to reach the levels of the asymptote:
#> 
#> level = 50%:
#> Reference: trt=0.1 (estimate 32.7, 95% CI 29.95 to 35.44)
#>  contrast          estimate   SE t.ratio lower.CL upper.CL p.value
#>  trt=0.3 - trt=0.1   -1.126 1.69  -0.668    -5.28     3.03  0.9047
#>  trt=0.5 - trt=0.1    0.481 1.66   0.290    -3.61     4.57  0.9950
#>  trt=0.6 - trt=0.1    0.908 1.67   0.544    -3.20     5.02  0.9518
#>  trt=0.8 - trt=0.1    1.100 1.69   0.652    -3.05     5.25  0.9118
#> 
#> level = 90%:
#> Reference: trt=0.1 (estimate 60.2, 95% CI 54.48 to 65.93)
#>  contrast          estimate   SE t.ratio lower.CL upper.CL p.value
#>  trt=0.3 - trt=0.1   -1.217 1.82  -0.668    -5.70     3.27  0.9053
#>  trt=0.5 - trt=0.1    0.518 1.78   0.290    -3.88     4.91  0.9950
#>  trt=0.6 - trt=0.1    0.975 1.79   0.544    -3.44     5.39  0.9521
#>  trt=0.8 - trt=0.1    1.180 1.81   0.652    -3.28     5.64  0.9119
#> 
#> Wald t tests on 189 degrees of freedom.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 4 comparisons per level.
#> P value adjustment: single-step (Dunnett) method for 4 tests per level.
pr <- partest(maxrate(fit2), parm="rate", ratio=TRUE)
pr
#> Differences to the reference of the maximum growth rate (rate):
#> 
#> quantity = rate:
#> Reference: trt=0.1 (estimate 2.441, 95% CI 2.241 to 2.642)
#>  contrast          estimate     SE t.ratio ratio lower.CL upper.CL p.value
#>  trt=0.3 - trt=0.1 -0.00614 0.0319  -0.193 0.994    0.919     1.08  0.9990
#>  trt=0.5 - trt=0.1  0.08075 0.0323   2.502 1.084    1.001     1.17  0.0456
#>  trt=0.6 - trt=0.1  0.08555 0.0327   2.617 1.089    1.005     1.18  0.0337
#>  trt=0.8 - trt=0.1  0.06441 0.0332   1.940 1.067    0.983     1.16  0.1640
#> 
#> Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios.
#> Wald t tests on 189 degrees of freedom.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 4 comparisons per quantity.
#> P value adjustment: single-step (Dunnett) method for 4 tests per quantity.
# as a LaTeX table
print(pr, latex=TRUE, caption="Maximum growth rates of the treatments.")
#> % needs \usepackage{booktabs} and \usepackage{rotating}
#> \begin{sidewaystable}
#> \centering
#> \caption{Maximum growth rates of the treatments.}
#> \begin{tabular}{lrrrrrrr}
#> \toprule
#> Contrast & Estimate & SE & $t$ & Ratio & Lower & Upper & $p$ \\
#> \midrule
#> \multicolumn{8}{l}{\textit{quantity = rate}} \\
#> trt=0.3 $-$ trt=0.1 & $-$0.00614 & 0.0319 & $-$0.193 & 0.994 & 0.919 & 1.08 & 0.9990 \\
#> trt=0.5 $-$ trt=0.1 & 0.08075 & 0.0323 & 2.502 & 1.084 & 1.001 & 1.17 & 0.0456 \\
#> trt=0.6 $-$ trt=0.1 & 0.08555 & 0.0327 & 2.617 & 1.089 & 1.005 & 1.18 & 0.0337 \\
#> trt=0.8 $-$ trt=0.1 & 0.06441 & 0.0332 & 1.940 & 1.067 & 0.983 & 1.16 & 0.1640 \\
#> \bottomrule
#> \end{tabular}
#> 
#> \par\smallskip{\footnotesize Reference: trt=0.1 (estimate 2.441, 95\% CI 2.241 to 2.642). Estimates are differences on the log scale (log ratios); the confidence limits are those of the ratios. Wald t tests on 189 degrees of freedom. Confidence level used: 0.95. Conf-level adjustment: single-step (Dunnett) method for 4 comparisons per quantity. P value adjustment: single-step (Dunnett) method for 4 tests per quantity.}
#> \end{sidewaystable}

# interaction contrasts: does the drought change the asymptote of a genotype differently from the
# others? Each genotype against the mean of the others, NotIrrigated minus Irrigated
# \donttest{
fit3 <- gcTMB(Height ~ DAS, fform=list(b1 ~ Genotype * Treatment + Soil, b2 ~ Genotype),
              data=FabaHeights26)
partest(fit3, parm="b1", contrasts="rest", ref=as.list(1:4), by="Treatment", interaction=TRUE,
        average="Soil")
#> Interaction contrasts: the reference minus the mean of the other curves, compared between the groups of Treatment of b1 (asymptote):
#> 
#>  contrast                                                                  
#>  (Genotype=Lynx - rest) x (Treatment=NotIrrigated - Treatment=Irrigated)   
#>  (Genotype=Melodie - rest) x (Treatment=NotIrrigated - Treatment=Irrigated)
#>  (Genotype=Navarra - rest) x (Treatment=NotIrrigated - Treatment=Irrigated)
#>  (Genotype=Stella - rest) x (Treatment=NotIrrigated - Treatment=Irrigated) 
#>  estimate    SE t.ratio lower.CL upper.CL p.value
#>    -2.117 0.785  -2.699    -4.06   -0.177  0.0267
#>    -1.644 0.772  -2.129    -3.55    0.266  0.1168
#>    -0.463 0.786  -0.589    -2.41    1.481  0.9246
#>     4.224 0.770   5.489     2.32    6.128  <.0001
#> 
#> rest: the mean of the other curves, with equal weights.
#> Wald t tests on 4301 degrees of freedom.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step method for 4 comparisons.
#> P value adjustment: single-step method for 4 tests.
# with Dunnett's contrasts, the interaction coefficients of the fit
partest(fit3, parm="b1", by="Treatment", interaction=TRUE, average="Soil")
#> Interaction contrasts: the differences to the reference, compared between the groups of Treatment of b1 (asymptote):
#> 
#>  contrast                                                                           
#>  (Genotype=Melodie - Genotype=Lynx) x (Treatment=NotIrrigated - Treatment=Irrigated)
#>  (Genotype=Navarra - Genotype=Lynx) x (Treatment=NotIrrigated - Treatment=Irrigated)
#>  (Genotype=Stella - Genotype=Lynx) x (Treatment=NotIrrigated - Treatment=Irrigated) 
#>  estimate    SE t.ratio lower.CL upper.CL p.value
#>     0.355 0.954   0.372    -1.89     2.60  0.9664
#>     1.241 0.966   1.285    -1.04     3.52  0.4297
#>     4.756 0.951   5.001     2.51     7.00  <.0001
#> 
#> Wald t tests on 4301 degrees of freedom.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 3 comparisons.
#> P value adjustment: single-step (Dunnett) method for 3 tests.
# }
```
