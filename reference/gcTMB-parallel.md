# Parallel computation in gcTMB

The functions of gcTMB that fit a model many times,
[`bootstrap`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md),
[`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md)
with `test = "boot"` and
[`drop1.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/drop1.gcTMB.md)
(and the functions that compute a bootstrap sample, e.g.
[`confint.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.gcTMB.md)
with `method = "boot"`), can run their fits in parallel, through the
package future. Except for
[`fitmodels`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md),
which starts background R sessions of its own when no plan is set
(`parallel=TRUE`), gcTMB does not choose how: without the packages
future and future.apply, or with the default plan of future,
`future::plan(future::sequential)`, the fits run one after another, with
a message when they are expected to take more than a minute; after
`future::plan(future::multisession)` they are spread over background R
sessions, as many as
[`parallelly::availableCores()`](https://parallelly.futureverse.org/reference/availableCores.html)
(which respects the CPU limits of containers, cloud machines and job
schedulers such as Slurm), or the number given by `workers`. The plan
holds for the R session until it is changed, and other plans of future
(e.g. on a cluster through future.batchtools or future.mirai) work the
same way.

## Details

The fits do not depend on the plan: the simulated data are drawn before
the fits are sent out, so the results are the same for the same `seed`,
in parallel or not. The workers load the installed version of gcTMB, so
after `devtools::load_all()` parallel fits use the installed version,
not the loaded one. Starting the workers and sending them the data takes
a few seconds, so a few quick fits can be faster without a plan.

With `progress = TRUE`, a progress bar shows the number of fits done,
also from the workers if the package progressr is installed; without
progressr, the progress bar is shown only when the fits run one after
another.

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
future::plan(future::multisession, workers=4)
b <- bootstrap(fit, nsim=1000, seed=1)
future::plan(future::sequential)
} # }
```
