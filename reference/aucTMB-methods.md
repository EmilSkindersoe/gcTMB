# aucTMB Methods

aucTMB Methods

## Usage

``` r
# S3 method for class 'aucTMB'
print(x, n = NULL, ...)

# S3 method for class 'aucTMB'
coef(object, ...)

# S3 method for class 'aucTMB'
vcov(object, ...)
```

## Arguments

- x, object:

  An aucTMB object, the result of
  [`auc`](https://emilskindersoe.github.io/gcTMB/reference/auc.md).

- n:

  Integer or NULL. The maximum number of curves printed; NULL (default)
  for the option `gcTMB.print.max`, 100 unless set; `Inf` for all.

- ...:

  Not used; the methods other than print warn about arguments given
  here.

## Value

The estimated areas under the curves, and their covariance matrix
