# Plot of the curves of several growth models

The population curves (random effects at zero) of the fits of
[`fitmodels`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
over the data, one colour for each model. With categorical covariates in
fform, a panel for each combination of their levels; numeric covariates
at their medians.

## Usage

``` r
# S3 method for class 'gcTMBmodels'
plot(x, models = NULL, npoints = 200, ...)
```

## Arguments

- x:

  A gcTMBmodels object, the result of
  [`fitmodels`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md).

- models:

  Character vector or NULL. The labels of the models to plot; NULL
  (default) for all the fits that did not fail.

- npoints:

  Integer. Number of time points of the curves.

- ...:

  Not used.

## Value

A ggplot object.

## Examples

``` r
fits <- fitmodels(Height ~ DAS, data=FabaHeights25, models=c("logistic", "gompertz", "hill"))
plot(fits)
```
