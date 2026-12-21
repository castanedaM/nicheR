# Sample data points from a bias-weighted prediction surface

Samples `n` virtual data points using the bias-weighted prediction
values directly as sampling probabilities. Unlike
[`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md),
there is no sampling strategy argument. The prediction layer values
themselves define where points are drawn from, making this function
suited for simulating realistically biased data points.

## Usage

``` r
sample_biased_data(n, prediction, prediction_layer = NULL,
                          sampling_mask = NULL, seed = NULL, verbose = TRUE,
                          strict = NULL, replace = FALSE)
```

## Arguments

- n:

  Integer. Number of data points to sample.

- prediction:

  A `SpatRaster` or data frame containing the bias-weighted prediction
  surface to sample from.

- prediction_layer:

  Character. Name of the layer or column to use as sampling weights.
  Required when `prediction` contains multiple layers or columns.

- sampling_mask:

  A `SpatRaster` or `SpatVector` used to restrict sampling to a
  geographic area. With a `SpatRaster`, cells that are `NA`, 0, or
  `FALSE` are left out. Only supported when `prediction` is a
  `SpatRaster`.

- seed:

  Integer or `NULL`. Random seed. With `NULL` (default), every run gives
  different results. Set a number to get the same results again.

- verbose:

  Logical. If `TRUE` (default), prints progress messages.

- strict:

  Logical or `NULL`. If `TRUE`, removes `NA` and zero-valued cells
  before sampling. If `NULL` (default), auto-detected from the layer
  name and the proportion of zeros and `NA`s in the prediction values.

- replace:

  Logical. If `FALSE` (default), a cell or row can be drawn only once.
  If `TRUE`, it can be drawn more than once, and `n` can be larger than
  the number of cells or rows.

## Value

A data frame with one row per data point. If `prediction` is a table, it
has the same columns as the table. If it is a `SpatRaster`, it has the
coordinates `x` and `y`, and the value of the layer used.

## Details

Prediction values are used directly as sampling weights, so they must be
non-negative. Higher values correspond to higher sampling probability,
reflecting areas of greater bias (e.g., higher detectability or observer
effort). This is in contrast to
[`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md),
which transforms prediction values according to a `sampling` and
`method` argument.

Auto-detection of `strict` follows the same logic as
[`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md):
it is set to `TRUE` if the layer name contains `"trunc"` or if the
proportion of zeros or `NA`s exceeds 25%.

## See also

[`sample_data`](https://castanedam.github.io/nicheR/reference/sample_data.md)
for unbiased sampling with explicit strategy and method control,
[`apply_bias`](https://castanedam.github.io/nicheR/reference/apply_bias.md)
for generating the bias-weighted prediction surface used as input here.

## Examples

``` r
biased_pred <- terra::rast(system.file("extdata/applied_bias_rast.tif",
                                     package = "nicheR"))

# Sample points from bias surface (not probability surface)
pts_biased <- sample_biased_data(n = 100,
                                 prediction = biased_pred,
                                 prediction_layer = "suitability_centroid_biased")
#> Starting: sample_biased_data()
#> Done: sampled 100 points from biased prediction layer

head(pts_biased)
#>               x         y suitability_centroid_biased
#> 19012 -91.41667 16.750000                  0.06260554
#> 22869 -88.58333 14.083333                  0.27235219
#> 18482 -99.75000 17.083333                  0.15133646
#> 34307 -62.25000  6.250000                  0.20623276
#> 16106 -95.75000 18.750000                  0.10646901
#> 34550 -61.75000  6.083333                  0.25604942
```
