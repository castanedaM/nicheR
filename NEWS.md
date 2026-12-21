# nicheR 0.2.0

## Breaking changes

* `build_ellipsoid()`: the `range` argument is now `ranges`, and the default
  `cl` is now 0.95. It was 0.99, so code that relied on the default builds a
  smaller ellipsoid now.

* `sample_data()` and `sample_biased_data()`: the `n_occ` argument is now `n`.

* `prepare_bias()`: with no `effect_direction`, every layer is now `"direct"`.
  Before, two layers were taken as direct and inverse. The names of the layers
  now say `standardized` (they said `standarized`).

* `ranges_from_stats()` now needs named vectors, and matches `sd` to `mean` by
  name.

* `new_nicheR_community()` is no longer exported.

* `virtual_data()`: the `effect` argument is now `sampling`, and its values
  `"direct"` and `"inverse"` are now `"centroid"` and `"edge"`, the words
  `sample_data()` already uses. `"uniform"` is unchanged. Code that passes
  `effect` needs to be updated.

* `sample_data()`: the `sampling` value `"random"` is now `"uniform"`, so
  `sample_data()` and `virtual_data()` take the same three values. Code that
  passes `sampling = "random"` needs to be updated.

* `apply_bias()` now weights the prediction the same way `sample_data()`
  does. The `effect_direction` argument is removed and two arguments replace
  it: `sampling` (`"centroid"`, `"edge"`, or `"uniform"`) and `method`
  (`"suitability"` or `"mahalanobis"`). The weight multiplied by the bias
  surface is the suitability for `"centroid"`, 1 - suitability for `"edge"`,
  and 1 for `"uniform"`. The old `"inverse"` option, which reflected the layer as
  (max + min) - x, is removed. Code that passes `effect_direction` to
  `apply_bias()` needs to be updated. `prepare_bias()` keeps its own
  `effect_direction` argument.

    - A Mahalanobis distance layer now needs `method = "mahalanobis"`. With
      the old default it was multiplied by the bias as is, which favors the
      niche edge. The new default, `sampling = "centroid"`, favors the
      centroid.
    - Outputs are now named `<layer>_<sampling>_biased`, for example
      `suitability_centroid_biased`, for both the list element and the raster
      layer. They were `<layer>_biased` and `<layer>_biased_<direction>`.
    - New argument `NA_out`. By default (`FALSE`), the output is 0 outside a
      truncated niche. With `TRUE`, cells where suitability is zero are `NA`.

* `sample_data()` and `apply_bias()` with `method = "mahalanobis"` now convert
  the distance to suitability, exp(-D^2 / 2), before weighting. This is the
  same equation `predict()` uses, so both methods give the same weights.
  Before, the weights were 1 / D^2 for `"centroid"`, which put most of the
  weight on the few cells closest to the centroid, and D^2 for `"edge"`. Data
  points drawn from a Mahalanobis distance layer will be different. A cell
  exactly at the centroid (D^2 = 0) is no longer removed.

* `seed` is now `NULL` by default in `sample_data()`, `sample_biased_data()`,
  `virtual_data()`, `random_ellipses()`, and `conserved_ellipses()`, so every
  run gives different results. It was 1, which gave the same results every
  time without saying so. Code that relied on the default needs `seed = 1` to
  get the same results as before.

* `sample_data()` and `apply_bias()` now stop when `method` disagrees with
  the layer name, for example `method = "mahalanobis"` on a layer called
  `suitability_trunc`. They warn when `method = "mahalanobis"` is used on a
  layer whose name gives no hint and whose values all fall in [0, 1].

## New features

* `nicheR_gui()` launches a Shiny interface to the package workflow. The
  application covers building ellipsoids from environmental ranges, predicting
  suitability, preparing and applying sampling bias, and generating virtual
  data points. Sessions can be saved and reloaded, and several ellipsoids can
  be carried through the workflow at once for comparison.

* `update_ellipsoid_centroid()` translates an ellipsoid through environmental
  space, leaving its shape, size, and orientation unchanged. Use it to ask
  what a species with the same tolerance breadth would look like centered on
  different conditions.

* `sample_data()` and `sample_biased_data()` have a new argument, `replace`.
  With `TRUE`, a cell can be drawn more than once. The default is `FALSE`, the
  same as before. The Shiny app has the same option.

* `prepare_bias()` has a new argument, `floor`, the lowest value allowed in the
  composite. It keeps cells with little sampling effort from getting a weight
  of zero.

* `predict()` for communities has the argument `adjust_truncation_level`.

* `plot_ellipsoid()` takes `xlim` and `ylim` with a background or a prediction,
  and transparency works on points colored by a layer.

* `ellipsoid_boundary_2d()`, `map_to_pal()`, and `safe_lims()` are now exported.

* `sample_data()` and `apply_bias()` give a warning when `sampling = "edge"` is
  used on a layer that is not truncated.

* `prepare_bias()` now gives a warning when a layer has the same value
  everywhere. If the value is in [0, 1] it is used as it is. Before, it was
  always changed to 1.

* `ranges_from_stats()` now gives a warning when the niche built from its
  ranges will have a different SD from the one given.

## Bug fixes

* `sample_data()` and `sample_biased_data()`: a sampling mask with 0 or `FALSE`
  now leaves those cells out. Before, only `NA` cells were left out.

* `prepare_bias()`: with `mask_na = FALSE`, the order of the layers no longer
  changes which cells are kept.

* `random_ellipses()` and `conserved_ellipses()` stop with a clear message when
  the niche does not have 2 variables, and `seed = NULL` works.

* `update_covariance()` stops when it gets an unnamed vector. It was ignored.

* `plot_ellipsoid_pairs()` takes a matrix as background.

## Documentation

* New vignettes: `shiny_app_vignette`, about the interface, and `concepts`, about
  the ideas behind the functions. `generating_occurrence` is now `generating_data`.

* `citation("nicheR")` gives the reference for the package.

# nicheR 0.1.0

* Initial CRAN submission.
