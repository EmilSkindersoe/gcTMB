# Growth of breast tumours in mice

Volumes of human breast tumours in mice: cells of LM2-4LUC+, a
metastatic variant of the triple-negative breast carcinoma MDA-MB-231,
were implanted into the mammary fat pad of 66 female immunodeficient
(SCID) mice, and the tumours were measured with calipers from day 7 to
day 38 after the implantation, up to a volume of 2 cm^3. The mice are
the vehicle-treated controls of eight experiments, measured 5 to 15
times each.

## Usage

``` r
TumourGrowth
```

## Format

A data frame with 583 rows and 3 variables:

- ID:

  the mouse, 0-65

- Day:

  day after the implantation

- Volume:

  tumour volume in mm^3, computed as pi/6 w^2 L from the largest
  diameter L and the smallest diameter w; two volumes are 0

## Source

The file LM2-4LUC.txt of Mastri, M., Tracz, A. and Ebos, J.M.L. (2019).
Tumor growth kinetics of human LM2-4LUC+ triple negative breast
carcinoma cells. Zenodo,
[doi:10.5281/zenodo.3574531](https://doi.org/10.5281/zenodo.3574531) ,
licence CC BY 4.0, with the columns renamed. The script that converts it
is in the directory data-raw of the source package.

## References

Vaghi, C., Rodallec, A., Fanciullino, R., Ciccolini, J., Mochel, J.P.,
Mastri, M., Poignard, C., Ebos, J.M.L. and Benzekry, S. (2020).
Population modeling of tumor growth curves and the reduced Gompertz
model improve prediction of the age of experimental tumors. PLoS
Computational Biology, 16, e1007178.
[doi:10.1371/journal.pcbi.1007178](https://doi.org/10.1371/journal.pcbi.1007178)

Benzekry, S., Lamont, C., Beheshti, A., Tracz, A., Ebos, J.M.L., Hlatky,
L. and Hahnfeldt, P. (2014). Classical mathematical models for
description and prediction of experimental tumor growth. PLoS
Computational Biology, 10, e1003800.
[doi:10.1371/journal.pcbi.1003800](https://doi.org/10.1371/journal.pcbi.1003800)

## Examples

``` r
# the Gompertz curve with a lognormal response, whose residuals are relative deviations from the
# curve, and a random asymptote (on the log scale) and time of the fastest growth of each mouse;
# the two volumes of 0 are left out
fit <- gcTMB(Volume ~ Day, rform=b1 + b2 ~ 1 | ID, data=subset(TumourGrowth, Volume > 0),
             model="gompertz", family="lognormal", link=c(b1="log"))
summary(fit)
#> Call:
#> gcTMB(form = Volume ~ Day, rform = b1 + b2 ~ 1 | ID, data = subset(TumourGrowth, 
#>     Volume > 0), family = "lognormal", model = "gompertz", link = c(b1 = "log"))
#> 
#> Model:  gompertz, truncated at b4 = 0
#> Family: lognormal, log link for b1, identity link for the other parameters
#> 
#> Number of observations: 581, groups: ID 66
#> Log-likelihood: -3584 (df = 7), AIC: 7183, BIC: 7214
#> 
#> Coefficients:
#>                Estimate Std. Error z value Pr(>|z|)    
#> b1:(Intercept)   8.0617     0.1010   79.80   <2e-16 ***
#> -------------------------------------------------------
#> b2:(Intercept)  29.9356     1.2934   23.14   <2e-16 ***
#> -------------------------------------------------------
#> b3:(Intercept)  14.6361     0.7684   19.05   <2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> The coefficients of b1 are on the log scale.
#> 
#> Random effects:
#>  Groups Name Std.Dev. Corr
#>  ID     b1   0.31         
#>         b2   3.34     0.62
#> 
#> Residual standard deviation of log(y): 0.1811
#> 
#> Optimiser: relative convergence (4), maximum absolute gradient 0.00033
```
