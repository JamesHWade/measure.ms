# input that can't be aligned is refused with a reason

    Code
      align(x[-3])
    Condition
      Error in `measure_ms_align()`:
      ! `features` must be a data frame with the columns run_id, feature_id, mz, and location.
    Code
      align(transform(x, mz = NA_real_))
    Condition
      Error in `measure_ms_align()`:
      ! run_id, feature_id, mz, and location must be complete, and mz and location must be numbers.
    Code
      align(rbind(x, x))
    Condition
      Error in `measure_ms_align()`:
      ! Each feature_id must occur once in its run.
    Code
      align(x[x$run_id == "a", ])
    Condition
      Error in `measure_ms_align()`:
      ! `features` must cover at least two runs.
    Code
      align(x, reference = "c")
    Condition
      Error in `measure_ms_align()`:
      ! `reference` must be one of the runs: "a" and "b".
    Code
      align(x, max_shift = 200)
    Condition
      Error in `measure_ms_align()`:
      ! The features of run "b" must cover at least five times `max_shift`.
    Code
      align(x, min_pairs = 60)
    Condition
      Error in `measure_ms_align()`:
      ! Run "b" has too few pairs with the reference: 40 of at least 60.
      i Check `tolerance` and `max_shift`, or choose another `reference`.
    Code
      align(x, min_pairs = 2)
    Condition
      Error in `measure_ms_align()`:
      ! `min_pairs` must be one number that is at least 4.
    Code
      align(x, span = 2)
    Condition
      Error in `measure_ms_align()`:
      ! `span` must be one number above 0 and at most 1.
    Code
      align(x, tolerance = 0)
    Condition
      Error in `measure_ms_align()`:
      ! `tolerance` must be one number above 0.

