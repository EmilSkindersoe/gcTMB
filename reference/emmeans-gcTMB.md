# Estimated marginal means of a parameter with emmeans

With the emmeans package installed,
[`emmeans::emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html)
and
[`emmeans::ref_grid()`](https://rvlenth.github.io/emmeans/reference/ref_grid.html)
take a `gcTMB` fit, for one parameter of the growth curve at a time:
`emmeans(fit, ~ Genotype, parm="b1")` gives the asymptote of each
genotype, and everything emmeans does with such means is available:
[`pairs()`](https://rdrr.io/r/graphics/pairs.html), `contrast()`,
`joint_tests()`, `cld()` from multcomp, `regrid()` and the plots of
emmeans.

## Details

The means are those of the population curves, with the random effects at
zero, as in
[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md):
the linear predictor of the parameter from its formula in `fform`, with
the estimated coefficients and their covariance
([`vcov.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md)).
Coefficients that are held fixed (`fix` in
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md))
count with their values and no variance. The degrees of freedom are
those of the fit with small-sample inference
([`gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md)),
and infinite otherwise, as are those of the sandwich covariance of
[`setvcov`](https://emilskindersoe.github.io/gcTMB/reference/setvcov.md).

The means are on the scale of the link of the parameter. For a link
other than the identity, emmeans knows it: `type="response"` in
`emmeans()`, [`summary()`](https://rdrr.io/r/base/summary.html) or
`regrid()` gives the parameter itself, e.g. the ratios of two asymptotes
with the log link. The link "logm1" of a shape, log(b3 - 1), is given to
emmeans as a transformation of its own.

The comparisons of `partest` can be made with emmeans as well, with the
same estimates and standard errors: `contrasts="tukey"` is
[`pairs()`](https://rdrr.io/r/graphics/pairs.html) (with the reversed
sign of emmeans, first level minus second), `contrasts="dunnett"` is
`contrast(..., "trt.vs.ctrl")`, and `contrasts="rest"` is the row of the
reference in `contrast(..., "del.eff", adjust="none")`: each level minus
the mean of the others with equal weights. The adjustments for the
number of comparisons differ in their computation: the single-step
adjustment of `partest` is simulated (with `nsim` draws), and
`adjust="mvt"` of emmeans computes the same multivariate t probabilities
numerically, while the default `adjust="tukey"` of
[`pairs()`](https://rdrr.io/r/graphics/pairs.html) uses the studentized
range, exact only for balanced designs. With a numerical covariate,
emmeans takes its mean in the reference grid, where `partest` takes its
median.

The results of
[`timeto`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
[`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
and [`auc`](https://emilskindersoe.github.io/gcTMB/reference/auc.md) can
be given to `emmeans()` as well: `emmeans(auc(fit), ~ Genotype | Soil)`
gives the areas under the curves of the genotypes on each soil, averaged
over the other covariates. emmeans then works with the estimates of
these curves and their covariance (from the delta method, without the
variance of new groups, as
[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)):
the reference grid is the curves the object was computed for, with their
covariates as factors, and a further factor for the levels of timeto
(`level`), the quantities of maxrate (`quantity`) or the intervals of
auc (`interval`), e.g. `~ Genotype | interval`. A combination of the
levels without a curve (from `newdata` that is not every combination) is
not estimable. The averages over a covariate are the means of the
estimates of its curves, as `average` in `partest`, not the estimate of
an averaged curve, and new curves need the object to be computed again
with `newdata`.

## Arguments for emmeans

- `parm`:

  The parameter of the growth curve: "b1" (the default), "b2", "b3",
  "b4" or "b5", as in
  [`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md).
  Its meaning depends on the model, see
  [`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md).
  For a fit only; the results of timeto, maxrate and auc have their
  levels, quantities or intervals in the grid instead.

## See also

[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
for the comparisons of a parameter between curves in gcTMB itself, and
[`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md)
for likelihood ratio tests of its covariates.

## Examples

``` r
# \donttest{
if (requireNamespace("emmeans", quietly=TRUE)){
  fit <- gcTMB(Height ~ DAS, data=FabaHeights26, model="logistic",
               fform=list(b1 ~ Genotype + Soil))
  emm <- emmeans::emmeans(fit, ~ Genotype, parm="b1")
  emm
  # all the pairs of genotypes, as partest(fit, contrasts="tukey", average="Soil")
  pairs(emm, adjust="mvt")
  # each genotype against the mean of the others, as contrasts="rest"
  emmeans::contrast(emm, "del.eff", adjust="none")
  # the areas under the curves of the genotypes on each soil
  ea <- emmeans::emmeans(auc(fit, from=28, to=122), ~ Genotype | Soil)
  emmeans::contrast(ea, "trt.vs.ctrl")
}
#> Soil = Loamy:
#>  contrast       estimate   SE   df t.ratio p.value
#>  Melodie - Lynx      407 35.5 4308  11.442 <0.0001
#>  Navarra - Lynx      506 35.5 4308  14.249 <0.0001
#>  Stella - Lynx       322 35.5 4308   9.050 <0.0001
#> 
#> Soil = Sandy:
#>  contrast       estimate   SE   df t.ratio p.value
#>  Melodie - Lynx      407 35.5 4308  11.442 <0.0001
#>  Navarra - Lynx      506 35.5 4308  14.249 <0.0001
#>  Stella - Lynx       322 35.5 4308   9.050 <0.0001
#> 
#> P value adjustment: dunnettx method for 3 tests 
# }
```
