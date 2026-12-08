# Summary of the comparisons of partest

**Colours:** `options(gcTMB.colour = FALSE)` turns off the colours of
the printed summary (`TRUE` turns them on), as does the environment
variable `NO_COLOR`; they are those of
[`summary.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB-methods.md):
the comparisons in cyan, as contrasts, and the reference curve in
yellow, as an intercept.

The full report of the comparisons of
[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md),
as `summary` of multcomp: where the printed table gives the comparisons
alone, the summary gives, for each family of comparisons (each group of
`by`, level or quantity), the estimates of the curves compared with
their standard errors and unadjusted confidence limits, the reference
marked; the comparisons with both their unadjusted and adjusted
p-values; and the simultaneous confidence limits with the critical value
of the family (the quantile of multcomp). Above them, the fitted call,
the parameter or quantity, the scale, and the tests: t tests with their
degrees of freedom or z tests.

## Usage

``` r
# S3 method for class 'partestTMB'
summary(object, ...)

# S3 method for class 'summary.partestTMB'
print(x, digits = max(3L, getOption("digits") - 3L), ...)
```

## Arguments

- object:

  A partestTMB object, the result of
  [`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md).

- ...:

  Not used.

- x:

  A summary.partestTMB object.

- digits:

  Integer. Number of significant digits.

## Value

A summary.partestTMB object: a list with `coefficients`, a matrix with a
row for each comparison (Estimate, Std. Error, the statistic, the
unadjusted p-value `p.unadjusted`, the adjusted one `p.adjusted`, and
the confidence limits `lower` and `upper`, with the ratio and its limits
for ratios); `family`, the family of each row; `curves`, a data frame of
the estimates of the curves compared in each family, with their standard
errors, unadjusted confidence limits and whether each is the reference,
on the scale of the link, and `response`, `response.lower` and
`response.upper`, the estimate and limits on the scale of the response
(the same with the identity link); the print shows these, without the
standard error when a link other than the identity is used; `families`,
a data frame with the heading, reference, number of comparisons and
critical value of each family; and the call of the fit and the settings
of the comparisons.

## Details

The comparisons are those of the printed table: with Dunnett's contrasts
each curve minus the reference, with Tukey's contrasts each later curve
minus each earlier one, as `Dunnett` and `Tukey` of multcomp, and with
"rest" the reference minus the mean of the other curves. The adjusted
p-values and the simultaneous confidence limits are those of `partest`:
by the single-step method, from simulated draws of the largest absolute
statistic (`nsim`), which agree with the exact values of multcomp to
about two decimals; with another `adjust`, the p-values are adjusted by
[`p.adjust`](https://rdrr.io/r/stats/p.adjust.html) and the confidence
limits are unadjusted.

## See also

[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
