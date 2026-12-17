# Comparing curves with emmeans

[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
is gcTMB’s own function for comparing the growth curves: a parameter of
the curves, or the areas under them, the times to reach a level and the
maximum growth rates, between the levels of the covariates, with the
tests adjusted for their number. Many users know the emmeans package
(Lenth, 2026) from other models, and
[`emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html)
takes gcTMB objects too, so that the familiar tools can be used on them.
This vignette makes each comparison first with
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md),
and then the same one with emmeans: all the pairs, each curve against a
reference, the differences of these differences between groups, and each
curve against the rest, for a parameter and for the areas under the
curves.
[`?"emmeans-gcTMB"`](https://emilskindersoe.github.io/gcTMB/reference/emmeans-gcTMB.md)
has the details.

## The model

The asymptote b1 and the timing b2 of the faba bean heights depend on
the genotype, the soil and their interaction, and on the irrigation,
with random effects of the plants:

``` r

library(gcTMB)
library(emmeans)
fit <- gcTMB(Height ~ DAS, fform = b1 + b2 ~ Genotype * Soil + Treatment,
             rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
```

## All the pairs, and the means of the curves

[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
with `contrasts = "tukey"` compares all the pairs of curves, here of the
asymptote b1 (`parm = "b1"`) of the genotypes, each averaged over the
soils and the irrigations with equal weights (`average`). `cld = TRUE`
adds a compact letter display, which needs all the pairs and so makes
`"tukey"` the default. Its
[`summary()`](https://rdrr.io/r/base/summary.html) is the full report of
the comparisons, as [`summary()`](https://rdrr.io/r/base/summary.html)
of multcomp: the curves compared, with their standard errors, unadjusted
confidence limits and letters; all the pairwise differences, with their
unadjusted and adjusted p-values; and the simultaneous confidence
intervals of the differences, with the critical value of the family:

``` r

pt <- partest(fit, parm = "b1", average = c("Soil", "Treatment"), cld = TRUE)
summary(pt)
#> 
#>   Simultaneous Tests for General Linear Hypotheses
#> 
#> Pairwise differences of b1 (asymptote): Tukey contrasts, each later curve
#> minus each earlier one
#> Fit: gcTMB(form = Height ~ DAS, fform = b1 + b2 ~ Genotype * Soil + Treatment,
#>   rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
#> Wald z tests.
#> 
#> Curves compared (unadjusted 95% confidence limits):
#>                  Estimate Std. Error lower upper group
#> Genotype=Navarra    73.79      1.081 71.67 75.91   a  
#> Genotype=Melodie    70.48      1.080 68.36 72.59   ab 
#> Genotype=Stella     68.75      1.080 66.64 70.87    bc
#> Genotype=Lynx       65.41      1.081 63.29 67.52     c
#> 
#> Linear Hypotheses:
#>                                     Estimate Std. Error z value Unadj. p
#> Genotype=Melodie - Genotype=Lynx       5.070      1.527   3.320    0.001
#> Genotype=Navarra - Genotype=Lynx       8.387      1.528   5.490    0.000
#> Genotype=Stella - Genotype=Lynx        3.346      1.527   2.191    0.028
#> Genotype=Navarra - Genotype=Melodie    3.317      1.527   2.172    0.030
#> Genotype=Stella - Genotype=Melodie    -1.724      1.527  -1.129    0.259
#> Genotype=Stella - Genotype=Navarra    -5.041      1.527  -3.301    0.001
#>                                     Pr(>|z|)    
#> Genotype=Melodie - Genotype=Lynx     0.00500 ** 
#> Genotype=Navarra - Genotype=Lynx     < 2e-16 ***
#> Genotype=Stella - Genotype=Lynx      0.12595    
#> Genotype=Navarra - Genotype=Melodie  0.13118    
#> Genotype=Stella - Genotype=Melodie   0.67083    
#> Genotype=Stella - Genotype=Navarra   0.00522 ** 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> (Adjusted p values reported -- single-step (Tukey) method; Unadj. p without adjustment)
#> 
#> Simultaneous Confidence Intervals
#> Quantile = 2.574
#> 95% family-wise confidence level, 6 comparisons
#> 
#>                                     Estimate     lwr    upr
#> Genotype=Melodie - Genotype=Lynx       5.070  1.1386  9.001
#> Genotype=Navarra - Genotype=Lynx       8.387  4.4544 12.319
#> Genotype=Stella - Genotype=Lynx        3.346 -0.5849  7.277
#> Genotype=Navarra - Genotype=Melodie    3.317 -0.6143  7.249
#> Genotype=Stella - Genotype=Melodie    -1.724 -5.6536  2.206
#> Genotype=Stella - Genotype=Navarra    -5.041 -8.9721 -1.110
```

The population curves are those with the random effects at zero. The
adjustment is the single-step method of multcomp: the distribution of
the largest of the six test statistics, given their correlations. Two
genotypes that share a letter do not differ significantly by the
adjusted p-values, and “a” marks the largest asymptote: Navarra (a) has
a larger asymptote than Lynx (c) and Stella (bc), and Melodie (ab) than
Lynx.

In emmeans, the curves compared are the estimated marginal means of the
parameter, chosen by `parm`, also averaged with equal weights:

``` r

emm <- emmeans(fit, ~ Genotype, parm = "b1")
#> NOTE: Results may be misleading due to involvement in interactions
emm
#>  Genotype emmean   SE  df asymp.LCL asymp.UCL
#>  Lynx       65.4 1.08 Inf      63.3      67.5
#>  Melodie    70.5 1.08 Inf      68.4      72.6
#>  Navarra    73.8 1.08 Inf      71.7      75.9
#>  Stella     68.8 1.08 Inf      66.6      70.9
#> 
#> Results are averaged over the levels of: Soil, Treatment 
#> Confidence level used: 0.95
```

and [`pairs()`](https://rdrr.io/r/graphics/pairs.html) compares them.
emmeans writes the pairs as first level minus second, and partest as
second minus first; `reverse = TRUE` gives the differences of partest,
in another order:

``` r

pairs(emm, reverse = TRUE)
#>  contrast          estimate   SE  df z.ratio p.value
#>  Melodie - Lynx        5.07 1.53 Inf   3.320  0.0050
#>  Navarra - Lynx        8.39 1.53 Inf   5.490 <0.0001
#>  Navarra - Melodie     3.32 1.53 Inf   2.172  0.1311
#>  Stella - Lynx         3.35 1.53 Inf   2.191  0.1256
#>  Stella - Melodie     -1.72 1.53 Inf  -1.129  0.6716
#>  Stella - Navarra     -5.04 1.53 Inf  -3.301  0.0053
#> 
#> Results are averaged over the levels of: Soil, Treatment 
#> P value adjustment: tukey method for comparing a family of 4 estimates
```

The letters come from `cld()` of multcomp, which emmeans extends (it
needs the package multcompView). `Letters = letters` gives lower case
letters, and `reversed = TRUE` sorts the largest first, so that “a”
marks the largest mean as in
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md):

``` r

multcomp::cld(emm, Letters = letters, reversed = TRUE, adjust = "mvt")
#>  Genotype emmean   SE  df asymp.LCL asymp.UCL .group
#>  Navarra    73.8 1.08 Inf      71.1      76.5  a    
#>  Melodie    70.5 1.08 Inf      67.8      73.2  ab   
#>  Stella     68.8 1.08 Inf      66.1      71.4   bc  
#>  Lynx       65.4 1.08 Inf      62.7      68.1    c  
#> 
#> Results are averaged over the levels of: Soil, Treatment 
#> Confidence level used: 0.95 
#> Conf-level adjustment: mvt method for 4 estimates 
#> P value adjustment: mvt method for 6 tests 
#> significance level used: alpha = 0.05 
#> NOTE: If two or more means share the same grouping symbol,
#>       then we cannot show them to be different.
#>       But we also did not show them to be the same.
```

Both are linear functions of the estimated coefficients of b1 with their
covariance, so the estimates and standard errors are the same. The tests
are z tests (`df` is `Inf`), or t tests on the residual degrees of
freedom of the fit with small-sample inference
([`?gcTMBcontrol`](https://emilskindersoe.github.io/gcTMB/reference/gcTMBcontrol.md)),
in both. The p-values are adjusted by slightly different methods: the
single-step method of
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
is `adjust = "mvt"` in emmeans, while
[`pairs()`](https://rdrr.io/r/graphics/pairs.html) uses Tukey’s
studentized range by default. The note of emmeans is a reminder that the
genotypes interact with the soil in b1: the mean of a genotype over the
soils hides how its asymptote differs between them, which the
comparisons within each soil below show.

## Against a reference, and differences of differences

With `contrasts = "dunnett"`,
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares every curve with a reference curve, by default the first, Lynx.
`by` makes the comparisons within the groups of another covariate: here
the genotypes on each soil, averaged over the irrigations, each soil a
family of its own for the adjustment:

``` r

partest(fit, parm = "b1", contrasts = "dunnett", by = "Soil", average = "Treatment")
#> Marginal means of b1 (asymptote), averaged over Treatment with equal weights:
#> 
#>  curve                       mean   SE lower.CL upper.CL
#>  Genotype=Lynx,Soil=Loamy    73.1 1.53     70.1     76.1
#>  Genotype=Melodie,Soil=Loamy 80.7 1.53     77.7     83.7
#>  Genotype=Navarra,Soil=Loamy 82.5 1.53     79.5     85.5
#>  Genotype=Stella,Soil=Loamy  77.9 1.53     74.9     80.8
#>  Genotype=Lynx,Soil=Sandy    57.7 1.53     54.7     60.7
#>  Genotype=Melodie,Soil=Sandy 60.2 1.53     57.2     63.2
#>  Genotype=Navarra,Soil=Sandy 65.1 1.53     62.1     68.1
#>  Genotype=Stella,Soil=Sandy  59.7 1.53     56.7     62.6
#> 
#> Confidence limits of the means: unadjusted, 0.95.
#> 
#> Differences to the reference of b1 (asymptote):
#> 
#> Soil = Loamy:
#> Reference: Genotype=Lynx (estimate 73.09, 95% CI 70.09 to 76.08)
#>  contrast                         estimate   SE z.ratio lower.CL upper.CL
#>  Genotype=Melodie - Genotype=Lynx     7.64 2.16    3.54    2.550    12.74
#>  Genotype=Navarra - Genotype=Lynx     9.38 2.16    4.34    4.286    14.47
#>  Genotype=Stella - Genotype=Lynx      4.77 2.16    2.21   -0.325     9.86
#>  p.value
#>   0.0012
#>   <.0001
#>   0.0732
#> 
#> Soil = Sandy:
#> Reference: Genotype=Lynx (estimate 57.73, 95% CI 54.74 to 60.72)
#>  contrast                         estimate   SE z.ratio lower.CL upper.CL
#>  Genotype=Melodie - Genotype=Lynx     2.50 2.16   1.157    -2.60     7.59
#>  Genotype=Navarra - Genotype=Lynx     7.39 2.16   3.425     2.30    12.49
#>  Genotype=Stella - Genotype=Lynx      1.93 2.16   0.892    -3.17     7.02
#>  p.value
#>   0.5154
#>   0.0019
#>   0.7002
#> 
#> Wald z tests.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 3 comparisons per
#> group.
#> P value adjustment: single-step (Dunnett) method for 3 tests per group.
```

In emmeans, the groups are given by `|`, and the Dunnett contrasts are
`"trt.vs.ctrl"`, each level minus the first:

``` r

emms <- emmeans(fit, ~ Genotype | Soil, parm = "b1")
contrast(emms, "trt.vs.ctrl", adjust = "mvt")
#> Soil = Loamy:
#>  contrast       estimate   SE  df z.ratio p.value
#>  Melodie - Lynx     7.64 2.16 Inf   3.536  0.0011
#>  Navarra - Lynx     9.38 2.16 Inf   4.338 <0.0001
#>  Stella - Lynx      4.77 2.16 Inf   2.205  0.0715
#> 
#> Soil = Sandy:
#>  contrast       estimate   SE  df z.ratio p.value
#>  Melodie - Lynx     2.50 2.16 Inf   1.157  0.5148
#>  Navarra - Lynx     7.39 2.16 Inf   3.425  0.0017
#>  Stella - Lynx      1.93 2.16 Inf   0.892  0.6999
#> 
#> Results are averaged over the levels of: Treatment 
#> P value adjustment: mvt method for 3 tests
```

Each row is a difference between two genotypes on one soil, e.g. Melodie
minus Lynx on loamy soil. Whether that difference is the same on both
soils is a question about the interaction of genotype and soil. With
`interaction = TRUE`,
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
takes the contrasts within each group of `by`, as above, and compares
each of them between the groups, each group minus the first: (Melodie
minus Lynx on sandy soil) minus (Melodie minus Lynx on loamy soil), and
so on for each genotype, a difference of differences. A row far from
zero marks a genotype whose advantage over Lynx depends on the soil:

``` r

summary(partest(fit, parm = "b1", contrasts = "dunnett", by = "Soil",
                average = "Treatment", interaction = TRUE))
#> 
#>   Simultaneous Tests for General Linear Hypotheses
#> 
#> Interaction contrasts: the differences to the reference, compared between the
#> groups of Soil of b1 (asymptote): Dunnett contrasts, each curve minus the
#> reference
#> Fit: gcTMB(form = Height ~ DAS, fform = b1 + b2 ~ Genotype * Soil + Treatment,
#>   rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
#> Wald z tests.
#> 
#> 
#> Linear Hypotheses:
#>                                                                Estimate
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)  -5.1463
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)  -1.9869
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)   -2.8418
#>                                                                Std. Error
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)     3.0543
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)     3.0553
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)      3.0541
#>                                                                z value Unadj. p
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy) -1.6850    0.092
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy) -0.6503    0.515
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)  -0.9305    0.352
#>                                                                Pr(>|z|)
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)    0.220
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)    0.852
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)     0.673
#> (Adjusted p values reported -- single-step (Dunnett) method; Unadj. p without adjustment)
#> 
#> Simultaneous Confidence Intervals
#> Quantile = 2.362
#> 95% family-wise confidence level, 3 comparisons
#> 
#>                                                                Estimate     lwr
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)   -5.146 -12.360
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)   -1.987  -9.203
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)    -2.842 -10.055
#>                                                                  upr
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy) 2.067
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy) 5.229
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)  4.372
```

In emmeans, these are the interaction contrasts: a contrast for each
factor, here `"trt.vs.ctrl"` for the genotypes (each minus Lynx) and for
the soils (sandy minus loamy), multiplied together:

``` r

emmgs <- emmeans(fit, ~ Genotype * Soil, parm = "b1")
contrast(emmgs, interaction = c(Genotype = "trt.vs.ctrl", Soil = "trt.vs.ctrl"),
         adjust = "mvt")
#>  Genotype_trt.vs.ctrl Soil_trt.vs.ctrl estimate   SE  df z.ratio p.value
#>  Melodie - Lynx       Sandy - Loamy       -5.15 3.05 Inf  -1.685  0.2193
#>  Navarra - Lynx       Sandy - Loamy       -1.99 3.06 Inf  -0.650  0.8532
#>  Stella - Lynx        Sandy - Loamy       -2.84 3.05 Inf  -0.930  0.6732
#> 
#> Results are averaged over the levels of: Treatment 
#> P value adjustment: mvt method for 3 tests
```

The estimates and standard errors are those of
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md).
With `contrasts = "tukey"` and `interaction = TRUE`,
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares every pair between the soils, which is
`interaction = c(Genotype = "revpairwise", Soil = "trt.vs.ctrl")` in
emmeans; and with `contrasts = "rest"` and `ref = as.list(1:4)`, each
genotype minus the mean of the others, `"del.eff"` for the genotypes.

## Each curve against the rest

`contrasts = "rest"` of
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares a reference curve with the mean of all the other curves, each
with the same weight: does this genotype grow taller or shorter than the
others on average? `ref = 1` makes the one comparison of the first
genotype, which needs no adjustment; every genotype as a reference,
`ref = as.list(1:4)`, gives the four comparisons in one family, adjusted
by the single-step method:

``` r

summary(partest(fit, parm = "b1", contrasts = "rest", ref = as.list(1:4),
                average = c("Soil", "Treatment")))
#> 
#>   Simultaneous Tests for General Linear Hypotheses
#> 
#> Differences of the reference from the mean of the other curves of b1
#> (asymptote): the reference minus the mean of the other curves
#> Fit: gcTMB(form = Height ~ DAS, fform = b1 + b2 ~ Genotype * Soil + Treatment,
#>   rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
#> Wald z tests.
#> 
#> Curves compared (unadjusted 95% confidence limits):
#>                              Estimate Std. Error lower upper
#> Genotype=Lynx (reference)       65.41      1.081 63.29 67.52
#> Genotype=Melodie (reference)    70.48      1.080 68.36 72.59
#> Genotype=Navarra (reference)    73.79      1.081 71.67 75.91
#> Genotype=Stella (reference)     68.75      1.080 66.64 70.87
#> 
#> Linear Hypotheses:
#>                         Estimate Std. Error z value Unadj. p Pr(>|z|)    
#> Genotype=Lynx - rest     -5.6008     1.2471 -4.4910    0.000    3e-05 ***
#> Genotype=Melodie - rest   1.1587     1.2467  0.9294    0.353    0.755    
#> Genotype=Navarra - rest   5.5816     1.2473  4.4750    0.000    3e-05 ***
#> Genotype=Stella - rest   -1.1395     1.2466 -0.9141    0.361    0.765    
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> (Adjusted p values reported -- single-step method; Unadj. p without adjustment)
#> 
#> Simultaneous Confidence Intervals
#> Quantile = 2.474
#> 95% family-wise confidence level, 4 comparisons
#> 
#>                         Estimate    lwr    upr
#> Genotype=Lynx - rest      -5.601 -8.686 -2.515
#> Genotype=Melodie - rest    1.159 -1.926  4.243
#> Genotype=Navarra - rest    5.582  2.496  8.668
#> Genotype=Stella - rest    -1.140 -4.224  1.945
```

In emmeans, this is the contrast `"del.eff"`: each level minus the mean
of the other levels, one comparison per level, adjusted by default for
their number (with the false discovery rate); `adjust = "mvt"` gives the
adjustment of
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md):

``` r

contrast(emm, "del.eff", adjust = "mvt")
#>  contrast       estimate   SE  df z.ratio p.value
#>  Lynx effect       -5.60 1.25 Inf  -4.491 <0.0001
#>  Melodie effect     1.16 1.25 Inf   0.929  0.7557
#>  Navarra effect     5.58 1.25 Inf   4.475 <0.0001
#>  Stella effect     -1.14 1.25 Inf  -0.914  0.7650
#> 
#> Results are averaged over the levels of: Soil, Treatment 
#> P value adjustment: mvt method for 4 tests
```

The same contrast can be written by hand in emmeans, as a list of
weights on the levels, here the first genotype against the mean of the
other three:

``` r

contrast(emm, list("Lynx - rest" = c(1, -1/3, -1/3, -1/3)))
#>  contrast    estimate   SE  df z.ratio p.value
#>  Lynx - rest     -5.6 1.25 Inf  -4.491 <0.0001
#> 
#> Results are averaged over the levels of: Soil, Treatment
```

## Areas under the curves, times and maximum growth rates

[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
compares the estimates of
[`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md),
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
and
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
between their curves in the same way. These quantities are not linear in
the coefficients: each is computed from the parameters of its curve,
with its standard error, and the covariance between the curves, by the
delta method. The area under each curve from 28 to 122 days after
sowing, the genotypes against Lynx on each soil, averaged over the
irrigations, and the differences of these differences between the soils:

``` r

a <- auc(fit, from = 28, to = 122)
partest(a, contrasts = "dunnett", by = "Soil", average = "Treatment")
#> Marginal means of the areas under the curves between the times [from,to],
#> averaged over Treatment with equal weights:
#> 
#> [28,122]:
#>  curve                       mean   SE lower.CL upper.CL
#>  Genotype=Lynx,Soil=Loamy    4453 84.4     4288     4619
#>  Genotype=Melodie,Soil=Loamy 5093 86.8     4922     5263
#>  Genotype=Navarra,Soil=Loamy 5002 83.1     4839     5165
#>  Genotype=Stella,Soil=Loamy  4977 88.3     4803     5150
#>  Genotype=Lynx,Soil=Sandy    3687 90.4     3510     3864
#>  Genotype=Melodie,Soil=Sandy 4012 94.2     3827     4197
#>  Genotype=Navarra,Soil=Sandy 4112 88.4     3939     4286
#>  Genotype=Stella,Soil=Sandy  3948 93.6     3765     4132
#> 
#> Confidence limits of the means: unadjusted, 0.95.
#> 
#> Differences to the reference of the areas under the curves between the times
#> [from,to]:
#> 
#> interval = [28,122], Soil = Loamy:
#> Reference: Genotype=Lynx (estimate 4453, 95% CI 4288 to 4619)
#>  contrast                         estimate  SE z.ratio lower.CL upper.CL
#>  Genotype=Melodie - Genotype=Lynx      639 121    5.28      353      925
#>  Genotype=Navarra - Genotype=Lynx      549 118    4.63      269      828
#>  Genotype=Stella - Genotype=Lynx       523 122    4.28      235      812
#>  p.value
#>   <.0001
#>   <.0001
#>   <.0001
#> 
#> interval = [28,122], Soil = Sandy:
#> Reference: Genotype=Lynx (estimate 3687, 95% CI 3510 to 3864)
#>  contrast                         estimate  SE z.ratio lower.CL upper.CL
#>  Genotype=Melodie - Genotype=Lynx      325 130    2.49     17.5      633
#>  Genotype=Navarra - Genotype=Lynx      426 126    3.37    127.6      723
#>  Genotype=Stella - Genotype=Lynx       261 130    2.01    -45.3      568
#>  p.value
#>   0.0347
#>   0.0022
#>   0.1144
#> 
#> Wald z tests.
#> Confidence level used: 0.95.
#> Conf-level adjustment: single-step (Dunnett) method for 3 comparisons per
#> group.
#> P value adjustment: single-step (Dunnett) method for 3 tests per group.
summary(partest(a, contrasts = "dunnett", by = "Soil", average = "Treatment",
                interaction = TRUE))
#> 
#>   Simultaneous Tests for General Linear Hypotheses
#> 
#> Interaction contrasts: the differences to the reference, compared between the
#> groups of Soil of the areas under the curves between the times [from,to]:
#> Dunnett contrasts, each curve minus the reference
#> Fit: gcTMB(form = Height ~ DAS, fform = b1 + b2 ~ Genotype * Soil + Treatment,
#>   rform = b1 + b2 ~ 1 | Plant_ID, data = FabaHeights26)
#> Wald z tests.
#> 
#> interval = [28,122]:
#> 
#> Linear Hypotheses:
#>                                                                 Estimate
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy) -314.0458
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy) -123.2529
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)  -261.8041
#>                                                                Std. Error
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)   177.9909
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)   173.1904
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)    178.4144
#>                                                                  z value
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)   -1.7644
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)   -0.7117
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)    -1.4674
#>                                                                Unadj. p
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)    0.078
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)    0.477
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)     0.142
#>                                                                Pr(>|z|)
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)    0.190
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)    0.820
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)     0.326
#> (Adjusted p values reported -- single-step (Dunnett) method; Unadj. p without adjustment)
#> 
#> Simultaneous Confidence Intervals
#> Quantile = 2.361
#> 95% family-wise confidence level, 3 comparisons
#> 
#>                                                                Estimate    lwr
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)   -314.0 -734.3
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)   -123.3 -532.2
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)    -261.8 -683.1
#>                                                                  upr
#> (Genotype=Melodie - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy) 106.2
#> (Genotype=Navarra - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy) 285.7
#> (Genotype=Stella - Genotype=Lynx) x (Soil=Sandy - Soil=Loamy)  159.5
```

The average over the irrigations is the mean of the areas of the curves
of the two irrigations, not the area under an averaged curve.

[`emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html)
takes these objects as well. It works with their estimates as they are:
the reference grid is the curves the object was computed for, with their
covariates, and every mean or contrast that emmeans forms is a linear
combination of the estimates, with its standard error from their
covariance, as in
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md):

``` r

ea <- emmeans(a, ~ Genotype | Soil)
ea
#> Soil = Loamy:
#>  Genotype emmean   SE  df asymp.LCL asymp.UCL
#>  Lynx       4453 84.4 Inf      4288      4619
#>  Melodie    5093 86.8 Inf      4922      5263
#>  Navarra    5002 83.1 Inf      4839      5165
#>  Stella     4977 88.3 Inf      4803      5150
#> 
#> Soil = Sandy:
#>  Genotype emmean   SE  df asymp.LCL asymp.UCL
#>  Lynx       3687 90.4 Inf      3510      3864
#>  Melodie    4012 94.2 Inf      3827      4197
#>  Navarra    4112 88.4 Inf      3939      4286
#>  Stella     3948 93.6 Inf      3765      4132
#> 
#> Results are averaged over the levels of: Treatment 
#> Confidence level used: 0.95
contrast(ea, "trt.vs.ctrl", adjust = "mvt")
#> Soil = Loamy:
#>  contrast       estimate  SE  df z.ratio p.value
#>  Melodie - Lynx      639 121 Inf   5.280 <0.0001
#>  Navarra - Lynx      549 118 Inf   4.634 <0.0001
#>  Stella - Lynx       523 122 Inf   4.283 <0.0001
#> 
#> Soil = Sandy:
#>  contrast       estimate  SE  df z.ratio p.value
#>  Melodie - Lynx      325 130 Inf   2.492  0.0343
#>  Navarra - Lynx      426 126 Inf   3.367  0.0022
#>  Stella - Lynx       261 130 Inf   2.009  0.1132
#> 
#> Results are averaged over the levels of: Treatment 
#> P value adjustment: mvt method for 3 tests
contrast(emmeans(a, ~ Genotype * Soil),
         interaction = c(Genotype = "trt.vs.ctrl", Soil = "trt.vs.ctrl"), adjust = "mvt")
#>  Genotype_trt.vs.ctrl Soil_trt.vs.ctrl estimate  SE  df z.ratio p.value
#>  Melodie - Lynx       Sandy - Loamy        -314 178 Inf  -1.764  0.1890
#>  Navarra - Lynx       Sandy - Loamy        -123 173 Inf  -0.712  0.8196
#>  Stella - Lynx        Sandy - Loamy        -262 178 Inf  -1.467  0.3248
#> 
#> Results are averaged over the levels of: Treatment 
#> P value adjustment: mvt method for 3 tests
```

With several intervals of
[`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md),
levels of
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md)
or quantities of
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md),
these are a factor of the grid, named `interval`, `level` or `quantity`,
to keep them apart with `|`:
e.g. `emmeans(auc(fit, from = c(28, 28), to = c(70, 122)), ~ Genotype | interval)`.
emmeans cannot compute the estimates of other curves than those of the
object; for these, compute the object again with `newdata`.

## Summary

[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
and emmeans give the same estimates and standard errors.
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
is the function of gcTMB for these comparisons: it labels the parameter
by its meaning and the curves by their covariates, gives the ratios for
a parameter with the log link and, with `ratio = TRUE`, of the estimates
of
[`timeto()`](https://emilskindersoe.github.io/gcTMB/reference/timeto.md),
[`maxrate()`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md)
and [`auc()`](https://emilskindersoe.github.io/gcTMB/reference/auc.md),
labels the differences of differences by the curves compared, and gives
the compact letter display with `cld = TRUE`. emmeans is there for those
who know it, and adds its own tools:
[`joint_tests()`](https://rvlenth.github.io/emmeans/reference/joint_tests.html),
[`regrid()`](https://rvlenth.github.io/emmeans/reference/regrid.html),
custom contrasts, contrasts of contrasts, its plots, and
`type = "response"` to undo the link of the parameter (including the
link “logm1” of a shape). The adjustments match with `adjust = "mvt"` in
emmeans, and with a numerical covariate in the formula of the parameter,
emmeans takes the curves at its mean,
[`partest()`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
at its median.

Both test differences on the scale of the parameter’s link, by Wald
tests; whether a parameter depends on a covariate at all is better
tested by a likelihood ratio test
([`anova()`](https://rdrr.io/r/stats/anova.html),
[`drop1()`](https://rdrr.io/r/stats/add1.html)).

## References

Lenth RV (2026). emmeans: Estimated marginal means, aka least-squares
means. R package, <https://CRAN.R-project.org/package=emmeans>.

Hothorn T, Bretz F, Westfall P (2008). Simultaneous inference in general
parametric models. Biometrical Journal 50:346-363.
