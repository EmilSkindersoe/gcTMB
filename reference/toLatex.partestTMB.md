# LaTeX table of the comparisons of partest

Writes the table of
[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)
as a LaTeX table, with the rules of the booktabs package, the
comparisons of each level or quantity under its own heading, and the
footnotes of the printed table below it. With the compact letter display
(`cld=TRUE`), the means with their letters are a tabular above the
comparisons, in the same table.

## Usage

``` r
# S3 method for class 'partestTMB'
toLatex(
  object,
  digits = 3,
  caption = NULL,
  label = NULL,
  sideways = NULL,
  textwidth = 345,
  placement = "htbp",
  file = NULL,
  means = NULL,
  ...
)
```

## Arguments

- object:

  A partestTMB object, the result of
  [`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md).

- digits:

  Integer. Number of significant digits

- caption:

  Character string or NULL. The caption of the table; NULL (default) for
  the title of the printed table. Written as given, so it may contain
  LaTeX

- label:

  Character string or NULL. The label of the table, for `\ref`

- sideways:

  Logical or NULL. TRUE for a `sidewaystable`, FALSE for a `table`; NULL
  (default) to choose by the width of the table, see Details

- textwidth:

  Numeric. The width of the text in pt, `\the\textwidth` in LaTeX; the
  default 345 is that of the article class with a 10 pt font

- placement:

  Character string. The placement of a `table`, e.g. "htbp"

- file:

  Character string or NULL. A file to write the table to; NULL (default)
  to write none

- means:

  Logical or NULL. If TRUE, the table of the means (the estimates of the
  curves, or their marginal means with `average`) above the comparisons,
  with the letters of the compact letter display (`cld=TRUE` in
  [`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md))
  in the column Group; NULL (default) for TRUE with cld, FALSE otherwise

- ...:

  Not used.

## Value

A character vector of class Latex with the lines of the table, invisibly
when written to a file. Its preamble needs `\usepackage{booktabs}`, and
`\usepackage{rotating}` for a sidewaystable.

## Details

A table wider than the text is set as a `sidewaystable` of the rotating
package, turned by 90 degrees on its page. The width is estimated from
the number of characters of the widest cell of each column, at 5 pt per
character (the width of a digit in a 10 pt font) plus 12 pt of space
between the columns, and compared with `textwidth`.

## See also

[`partest`](https://emilskindersoe.github.io/gcTMB/reference/partest.md)

## Examples

``` r
FabaHeights25$trt <- factor(FabaHeights25$Treatment)
fit <- gcTMB(Height ~ DAS, fform=b1 + b2 ~ trt, data=FabaHeights25)
pt <- partest(fit, parm="b1", contrasts="tukey")
toLatex(pt, caption="Differences of the asymptotes between the treatments.", label="tab:asymptotes")
#> % needs \usepackage{booktabs}
#> \begin{table}[htbp]
#> \centering
#> \caption{Differences of the asymptotes between the treatments.}
#> \label{tab:asymptotes}
#> \begin{tabular}{lrrrrrr}
#> \toprule
#> Contrast & Estimate & SE & $t$ & $p$ & Lower & Upper \\
#> \midrule
#> trt=0.1 $-$ trt=0.3 & 1.80 & 4.88 & 0.368 & 0.9961 & $-$11.7 & 15.26 \\
#> trt=0.1 $-$ trt=0.5 & $-$10.18 & 5.11 & $-$1.995 & 0.2722 & $-$24.3 & 3.90 \\
#> trt=0.1 $-$ trt=0.6 & $-$11.19 & 5.18 & $-$2.159 & 0.1995 & $-$25.5 & 3.11 \\
#> trt=0.1 $-$ trt=0.8 & $-$8.72 & 5.19 & $-$1.678 & 0.4507 & $-$23.0 & 5.61 \\
#> trt=0.3 $-$ trt=0.5 & $-$11.98 & 5.01 & $-$2.393 & 0.1216 & $-$25.8 & 1.83 \\
#> trt=0.3 $-$ trt=0.6 & $-$12.99 & 5.09 & $-$2.550 & 0.0838 & $-$27.0 & 1.06 \\
#> trt=0.3 $-$ trt=0.8 & $-$10.51 & 5.10 & $-$2.060 & 0.2418 & $-$24.6 & 3.56 \\
#> trt=0.5 $-$ trt=0.6 & $-$1.01 & 5.24 & $-$0.192 & 0.9997 & $-$15.5 & 13.44 \\
#> trt=0.5 $-$ trt=0.8 & 1.47 & 5.25 & 0.280 & 0.9987 & $-$13.0 & 15.95 \\
#> trt=0.6 $-$ trt=0.8 & 2.48 & 5.31 & 0.466 & 0.9904 & $-$12.2 & 17.13 \\
#> \bottomrule
#> \end{tabular}
#> 
#> \par\smallskip{\footnotesize Wald t tests on 189 degrees of freedom. Confidence level used: 0.95. Conf-level adjustment: single-step (Tukey) method for 10 comparisons. P value adjustment: single-step (Tukey) method for 10 tests.}
#> \end{table}
```
