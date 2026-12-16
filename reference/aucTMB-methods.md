# aucTMB Methods

aucTMB Methods

## Usage

``` r
# S3 method for class 'aucTMB'
print(x, n = NULL, ...)
```

## Arguments

- x:

  An aucTMB object, the result of
  [`auc`](https://emilskindersoe.github.io/gcTMB/reference/auc.md).

- n:

  Integer or NULL. The maximum number of curves printed; NULL (default)
  for the option `gcTMB.print.max`, 100 unless set; `Inf` for all.

- ...:

  Not used.

## Value

The object x, invisibly; its estimates and their covariance are given by
`coef` and `vcov`, see
[`estimatesTMB-methods`](https://emilskindersoe.github.io/gcTMB/reference/estimatesTMB-methods.md)
