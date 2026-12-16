# Parallel computation in gcTMB

The functions of gcTMB that fit a model many times,
[`bootstrap`](https://emilskindersoe.github.io/gcTMB/reference/bootstrap.md),
[`anova.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/anova.gcTMB.md)
with `test = "boot"` and
[`drop1.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/drop1.gcTMB.md)
(and the functions that compute a bootstrap sample, e.g.
[`confint.gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/confint.gcTMB.md)
with `method = "boot"`, and
[`createmodel`](https://emilskindersoe.github.io/gcTMB/reference/createmodel.md)),
can run their fits in parallel, through the package future.

## Details

**How the fits are run.** With a plan of future set by the user, e.g.
`future::plan(future::multisession)`, the fits are spread over its
workers (background R sessions, as many as
[`parallelly::availableCores()`](https://parallelly.futureverse.org/reference/availableCores.html),
which respects the CPU limits of containers, cloud machines and job
schedulers such as Slurm, or the number given by `workers`). The plan
holds for the R session until it is changed, and other plans of future
(e.g. on a cluster through future.batchtools or future.mirai) work the
same way. Without a plan (the default of future,
`future::plan(future::sequential)`), the first fit runs in the session
itself, which shows how long all of them would take one after another.
If that is more than a minute, gcTMB offers to run the rest in parallel,
in an interactive session:

    gcTMB: the 500 bootstrap fits take about 12 min one after another.
    Run the remaining 499 in parallel? [Y/n/number of workers, default 31; add 'always' to keep the answer]:

Enter (or y) uses the number of cores less one, a number that many
workers, and n runs them one after another; after a no, gcTMB does not
ask again in the session (`ncores` or the option below still run fits in
parallel). With "always" (e.g. `8 always` or `n always`) the answer
holds for the rest of the session, as the option `gcTMB.parallel`, which
can also be set beforehand: `options(gcTMB.parallel = 8)` runs long
series of fits on 8 workers without asking (also in scripts and with
Rscript), `TRUE` on the number of cores less one, and `FALSE` one after
another without asking. gcTMB starts these workers itself and closes
them when the fits are done. Outside an interactive session, and without
the option, the fits run one after another, with a message when they
take more than a minute.
[`fitmodels`](https://emilskindersoe.github.io/gcTMB/reference/fitmodels.md)
starts workers of its own with `parallel = TRUE` (its default) and never
asks.

**ncores.** `bootstrap`, `anova`, `drop1` and `createmodel` have an
argument `ncores` that sets the workers of the call, whatever the plan
and the option: `ncores = 1` runs the fits one after another without
asking, and `ncores = 8` on 8 background workers, started at the start
of the call and closed at its end, so that the rounds of refits of
`createmodel` share them. NULL (the default) leaves the decision to the
plan, the option and the question above. In `createmodel` without
`ncores`, the question is asked for each round of refits that would take
more than a minute, judged from the fitting time of the current model,
so that it comes up when the model has grown slow to fit even if the
first rounds ran one after another; the workers then serve that round
only. Functions that compute a bootstrap sample themselves, e.g.
`confint(method = "boot")`, take one through their argument `boot`:
`confint(fit, method = "boot", boot = bootstrap(fit, ncores = 8))`.

**Stopping.** The fits are sent to the workers a few at a time, and the
session waits for them in R, so that the Stop button of RStudio or Esc
interrupts it at once. The fits still running are cancelled (on Windows
their workers are ended, and future starts new ones when they are next
needed, which takes a few seconds), and the workers gcTMB started are
closed. `bootstrap`, `anova(test = "boot")` and `drop1(test = "boot")`
then return their results from the fits that were finished, with a
warning; the other functions stop with an error, as their results need
every fit.

The fits do not depend on the plan: the simulated data are drawn before
the fits are sent out, so the results are the same for the same `seed`,
in parallel or not. The workers load the installed version of gcTMB, so
after `devtools::load_all()` parallel fits use the installed version,
not the loaded one. Starting the workers and sending them the data takes
a few seconds, so a few quick fits can be faster without a plan.

**When it asks.** `bootstrap`, `anova(test = "boot")` and `drop1` expect
their fits to take about as long as the optimisation of the fit they
refit (`fit$runtime`, see
[`gcTMB`](https://emilskindersoe.github.io/gcTMB/reference/gcTMB.md)),
and ask before the first fit; fits made before gcTMB 0.2.9 have no
runtime, and the first fit is then timed first.

**Progress bar.** With `progress = TRUE`, in parallel or not:

    [=============>          ] 312/500  62%  0.8 s per fit (original fit took 0.6 s)  ~2 min left  4 failed

The bar is green while fewer than 5\\ red from 25\\ stopping and
checking the model. The time per fit is compared with the fitting time
of the original fit, shown as "original fit took": green below twice
that time, yellow below five times, magenta above, as much slower refits
point to simulated data that are hard to fit. The time per fit is the
elapsed time divided by the fits done, so in parallel it includes
starting the workers. The colours follow those of `verbose` and are left
out in the same cases, e.g. in knitr or with
`options(gcTMB.colour = FALSE)`.

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- gcTMB(Height ~ DAS, rform=b1 ~ 1 | Plant_ID, data=FabaHeights25)
future::plan(future::multisession, workers=4)
b <- bootstrap(fit, nsim=1000, seed=1)
future::plan(future::sequential)
# or: long series of fits on 8 workers started by gcTMB, without asking
options(gcTMB.parallel=8)
b <- bootstrap(fit, nsim=1000, seed=1)
} # }
```
