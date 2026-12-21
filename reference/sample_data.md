# Sample data points from a prediction surface

Samples `n` virtual data points from a suitability or Mahalanobis
distance prediction surface. Supports centroid, edge, and uniform
sampling strategies, and accepts both raster (`SpatRaster`) and data
frame inputs.

## Usage

``` r
sample_data(n, prediction, prediction_layer = NULL,
                   sampling = "centroid", method = "suitability",
                   sampling_mask = NULL, seed = NULL, strict = NULL,
                   replace = FALSE, verbose = TRUE)
```

## Arguments

- n:

  Integer. Number of data points to sample.

- prediction:

  A `SpatRaster` or data frame containing the prediction surface to
  sample from.

- prediction_layer:

  Character. Name of the layer or column to use as the prediction
  values. Required when `prediction` contains multiple layers or
  columns.

- sampling:

  Character. Sampling strategy. One of `"centroid"` (default), `"edge"`,
  or `"uniform"`. Controls where within the niche points are
  preferentially drawn from.

- method:

  Character. Weighting method. One of `"suitability"` (default) or
  `"mahalanobis"`. Must match the type of values in `prediction_layer`:
  suitability values must be in `[0, 1]`, Mahalanobis values must be
  non-negative.

- sampling_mask:

  A `SpatRaster` or `SpatVector` used to restrict sampling to a
  geographic area. With a `SpatRaster`, cells that are `NA`, 0, or
  `FALSE` are left out. Only supported when `prediction` is a
  `SpatRaster`.

- seed:

  Integer or `NULL`. Random seed. With `NULL` (default), every run gives
  different results. Set a number to get the same results again.

- strict:

  Logical or `NULL`. If `TRUE`, removes `NA` and zero-suitability cells
  before sampling (recommended with truncated prediction layers). A
  Mahalanobis distance of zero is the centroid, so it is kept. If `NULL`
  (default), auto-detected from the layer name and the proportion of
  zeros and `NA`s in the prediction values.

- replace:

  Logical. If `FALSE` (default), a cell or row can be drawn only once.
  If `TRUE`, it can be drawn more than once, and `n` can be larger than
  the number of cells or rows.

- verbose:

  Logical. If `TRUE` (default), prints progress messages.

## Value

A data frame with one row per data point. If `prediction` is a table, it
has the same columns as the table. If it is a `SpatRaster`, it has the
coordinates `x` and `y`, and the value of the layer used.

## Details

The `sampling` and `method` arguments interact to define the weights
used when drawing points:

- `sampling = "centroid"`: weights proportional to suitability, higher
  near the niche center.

- `sampling = "edge"`: weights proportional to \\1 -
  \text{suitability}\\, higher near the niche boundary.

- `sampling = "uniform"`: equal weights for every available cell or row.

With `method = "mahalanobis"`, the distance \\D^2\\ is first converted
to suitability with \\\exp(-D^2 / 2)\\, the same equation used by
[`predict`](https://castanedam.github.io/nicheR/reference/predict.md)
(Nunez-Penichet et al. 2021). Both methods give the same weights, so
`method` only says which kind of layer is used.

Weights apply to cells (or rows of a data frame), so `"uniform"` gives
every available cell the same chance of being drawn. In environmental
space the sampled points then follow the conditions that are most common
on the surface. To spread points evenly through the niche volume, use
[`virtual_data`](https://castanedam.github.io/nicheR/reference/virtual_data.md)
with `sampling = "uniform"`.

The function stops when `method` disagrees with the layer name, for
example `method = "mahalanobis"` on a layer called
`"suitability_trunc"`, since the wrong pairing samples the wrong part of
the niche. It warns when `method = "mahalanobis"` is used on a layer
whose name gives no hint and whose values all fall in `[0, 1]`.

With `sampling = "edge"`, use a truncated layer to keep the points
inside the niche. The edge weights are highest past the boundary, so
with a layer that is not truncated most points can fall outside. The
function gives a warning when the layer name does not contain `"trunc"`.

When `strict = NULL`, the function auto-detects truncation by checking
whether the layer name contains `"trunc"` or whether the proportion of
zeros or `NA`s exceeds 25%.

## References

Nunez-Penichet C, Cobos ME, Soberon J (2021). Non-overlapping climatic
niches and biogeographic barriers explain disjunct distributions of
continental *Urania* moths. Frontiers of Biogeography, 13(2).
[doi:10.21425/F5FBG52142](https://doi.org/10.21425/F5FBG52142)

## Examples

``` r
pred_df <- utils::read.csv(system.file("extdata/predictions_virt.csv",
                                     package = "nicheR"))

# Centroid strategy: samples cluster near the niche center
pts_centroid <- sample_data(n = 100,
                            prediction = pred_df,
                            prediction_layer = "suitability_trunc",
                            sampling = "centroid",
                            method = "suitability",
                            strict = TRUE)
#> Starting: sample_data()
#> Warning: 'prediction' is a data.frame, and it is missing 'x' and 'y', results wont show geographical connections.
#> Done: sampled 100 points.
head(pts_centroid)
#>        bio_1   bio_12 Mahalanobis suitability suitability_trunc
#> 377 22.22717 1782.212  1.25840786   0.5330160         0.5330160
#> 157 22.97197 2000.007  1.01370130   0.6023897         0.6023897
#> 405 24.29820 1645.946  0.50548263   0.7766688         0.7766688
#> 624 23.37286 2190.898  3.38867833   0.1837206         0.1837206
#> 539 23.21393 1900.556  0.36437126   0.8334466         0.8334466
#> 34  23.77375 1736.549  0.05585992   0.9724565         0.9724565

# Edge strategy: samples spread toward the niche boundary
pts_edge <- sample_data(n = 100,
                        prediction = pred_df,
                        prediction_layer = "suitability_trunc",
                        sampling = "edge",
                        method = "suitability",
                        strict = TRUE)
#> Starting: sample_data()
#> Warning: 'prediction' is a data.frame, and it is missing 'x' and 'y', results wont show geographical connections.
#> Done: sampled 100 points.

# Uniform strategy: samples distributed uniformly across suitable area
pts_uniform <- sample_data(n = 100,
                           prediction = pred_df,
                           prediction_layer = "suitability_trunc",
                           sampling = "uniform")
#> Starting: sample_data()
#> Warning: 'prediction' is a data.frame, and it is missing 'x' and 'y', results wont show geographical connections.
#> Step: auto-detected a likely truncated prediction surface. Setting 'strict = TRUE' and removing NA and zero values. You can override this behavior with the 'strict' argument...
#> Done: sampled 100 points.
```
