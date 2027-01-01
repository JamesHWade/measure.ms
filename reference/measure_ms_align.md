# Put the retention times of several runs on one axis

Retention times drift from run to run. This function pairs features of
the same m/z between each run and a reference run, fits a smooth curve
through the differences in time, and uses the curve to place every
feature on the time axis of the reference.

## Usage

``` r
measure_ms_align(
  features,
  reference = NULL,
  ...,
  tolerance,
  tolerance_unit = c("mz", "ppm"),
  max_shift,
  span = 0.5,
  min_pairs = 10
)
```

## Arguments

- features:

  The `features` tables of
  [`measure_ms_features()`](https://jameshwade.github.io/measure.ms/reference/measure_ms_features.md)
  for two or more runs, combined with
  [`rbind()`](https://rdrr.io/r/base/cbind.html). The columns `run_id`,
  `feature_id`, `mz` and `location` are needed, and `polarity` is used
  if it is there.

- reference:

  The `run_id` whose times the others are moved to. `NULL` takes the run
  with the most features.

- ...:

  Not used. Name the arguments that follow.

- tolerance:

  How far apart in m/z two features of one ion may be.

- tolerance_unit:

  `"mz"`, or `"ppm"` of the reference m/z.

- max_shift:

  The largest drift to look for, in the time unit of `location`. Pairs
  further apart in time are not considered. Choose at least twice the
  drift you expect.

- span:

  The share of pairs that shape each point of the curve, from 0 to 1. A
  smaller value follows faster changes in drift but also more of the
  scatter.

- min_pairs:

  Stop if a run has fewer usable pairs than this.

## Value

A list with:

- `features`, the input with the column `predicted_location` added or
  replaced. It is the time on the axis of the reference run. `location`
  and the peak limits still refer to the original run.

- `runs`, with one row per run: the number of `features` and `pairs`,
  how many pairs were `used`, how many are `close` to the curve and how
  many would be `close_by_chance`, the `median_shift` and
  `largest_shift` applied to the features, and the median distance in
  time between paired features `before` and `after` alignment. `before`
  and `after` cover the pairs used for the fit, so they are a little
  optimistic.

- `pairs`, with one row per pair. `shift` is the value of the curve and
  `residual` is what it leaves. `used` is `FALSE` for pairs that were
  left out.

- `processing`, a list with the settings.

## Details

A pair counts only if it is the one possible match for both features
within `tolerance` and `max_shift`. Isomers that elute close together
therefore don't count, and neither does an ion that is present all the
time. If few pairs are left, a smaller `max_shift` can help.

The curve is a robust local regression,
[`stats::lowess()`](https://rdrr.io/r/stats/lowess.html). Pairs more
than four standard deviations from it are left out, and it is fitted
again until the choice of pairs is stable. The standard deviation is
estimated from the median distance. Before the first pair and after the
last one, the shift stays the same as at that pair. The curve never
reverses the order in which a run's features elute.

Two unrelated runs also give pairs by chance. To see how many, the
function moves all times of a run by 20 different amounts beyond
`max_shift`, with the end of the run continuing at its start, and
repeats the fit each time. It stops unless the real run has more than
twice as many pairs close to the curve as the best of these. Close means
within a tenth of `max_shift`. This needs runs at least five times as
long as `max_shift`.

Alignment moves whole stretches of a run. It can't correct ions that
drift differently from others eluting at the same time.

## See also

[`measure::measure_correspondence()`](https://jameshwade.github.io/measure/reference/measure_correspondence.html),
which tracks features across runs. It compares the aligned times in
`predicted_location` when both features have one, so you can pass it
`features` as returned.

## Examples

``` r
# Two simulated runs of the same 40 ions. The second drifts by up to 6 s.
set.seed(1)
ions <- data.frame(mz = runif(40, 100, 900), time = sort(runif(40, 30, 570)))
drift <- function(time) 6 * sin(time / 300)
features <- rbind(
  data.frame(run_id = "a", mz = ions$mz, location = ions$time),
  data.frame(run_id = "b", mz = ions$mz, location = ions$time + drift(ions$time))
)
features$feature_id <- rep(sprintf("F%04d", 1:40), 2)
features$location <- features$location + rnorm(80, sd = 0.3)

aligned <- measure_ms_align(
  features,
  reference = "a",
  tolerance = 0.005,
  max_shift = 15
)
aligned$runs
#> # A tibble: 2 × 11
#>   run_id reference features pairs  used close close_by_chance median_shift
#>   <chr>  <lgl>        <int> <int> <int> <int>           <int>        <dbl>
#> 1 a      TRUE            40    NA    NA    NA              NA         0   
#> 2 b      FALSE           40    40    40    40               0        -4.83
#> # ℹ 3 more variables: largest_shift <dbl>, before <dbl>, after <dbl>

plot(
  aligned$pairs$location,
  aligned$pairs$reference_location - aligned$pairs$location,
  xlab = "Retention time in run b (s)",
  ylab = "Shift to run a (s)",
  main = "Simulated drift, with the fitted curve"
)
lines(aligned$pairs$location, aligned$pairs$shift, col = "red")


# Track the ions. The aligned times in `predicted_location` are compared.
tracked <- measure::measure_correspondence(
  transform(
    aligned$features,
    ms_spectrum = I(lapply(mz, function(mz) data.frame(mz = mz, intensity = 1)))
  ),
  rt_sigma = 1,
  rt_max_diff = 3,
  min_ms_cosine = 0.9,
  mz_tol = 0.005
)
nrow(tracked$tracks)
#> [1] 40
```
