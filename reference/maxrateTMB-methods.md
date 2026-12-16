# maxrateTMB Methods

maxrateTMB Methods

## Usage

``` r
# S3 method for class 'maxrateTMB'
print(x, n = NULL, ...)
```

## Arguments

- x:

  A maxrateTMB object, the result of
  [`maxrate`](https://emilskindersoe.github.io/gcTMB/reference/maxrate.md).

- n:

  Integer or NULL. The maximum number of curves printed (rows of the
  table); NULL (default) for the option `gcTMB.print.max`, 100 unless
  set, e.g. `options(gcTMB.print.max = 200)`; `Inf` for all. When curves
  are left out, a note at the end says how many, and how to show or
  extract all of them

- ...:

  Not used.

## Value

The object x, invisibly; its estimates and their covariance are given by
`coef` and `vcov`, see
[`estimatesTMB-methods`](https://emilskindersoe.github.io/gcTMB/reference/estimatesTMB-methods.md)
