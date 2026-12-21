# Apply sampling bias to prediction surfaces

Combines a prepared composite sampling bias surface with a prediction
layer. The prediction is first turned into a sampling weight, following
the same `sampling` and `method` rules as
[`sample_data`](https://castanedam.github.io/nicheR/reference/sample_data.md),
and that weight is multiplied by the bias surface. The bias surface is
aligned to the prediction grid when needed and the result is cropped and
masked to the prediction domain. The output is a relative sampling
weight and is no longer interpretable as a probability.

## Usage

``` r
apply_bias(prepared_bias, prediction, prediction_layer = NULL,
                  sampling = "centroid", method = "suitability",
                  NA_out = FALSE, verbose = TRUE)
```

## Arguments

- prepared_bias:

  A single-layer `SpatRaster` composite bias surface, or the list output
  from
  [`prepare_bias`](https://castanedam.github.io/nicheR/reference/prepare_bias.md)
  containing a `composite_surface` element.

- prediction:

  A `SpatRaster` containing one or more prediction layers, for example
  suitability or Mahalanobis distance.

- prediction_layer:

  Character. Name of the layer to use from `prediction`. Required when
  `prediction` contains multiple layers. If `NULL` (default) and
  `prediction` has a single layer, that layer is used.

- sampling:

  Character. Sampling strategy. One of `"centroid"` (default), `"edge"`,
  or `"uniform"`. Controls where within the niche the weight is highest.

- method:

  Character. Weighting method. One of `"suitability"` (default) or
  `"mahalanobis"`. Must match the type of values in `prediction_layer`:
  suitability values must be in `[0, 1]`, Mahalanobis distances must be
  non-negative.

- NA_out:

  Logical. What to return outside the ellipsoid. If `FALSE` (default),
  cells outside a truncated niche are 0. If `TRUE`, all cells where
  suitability is zero are `NA`.

- verbose:

  Logical. If `TRUE` (default), prints progress messages.

## Value

A named list of class `"nicheR_biased_surface"` containing:

- One single-layer `SpatRaster` named `"<layer>_<sampling>_biased"`
  (e.g., `"suitability_centroid_biased"`). The raster layer carries the
  same name.

- `combination_formula`: a character string describing the operation
  applied: `"suitability * bias"`, `"(1 - suitability) * bias"`,
  `"exp(-Mahalanobis / 2) * bias"`,
  `"(1 - exp(-Mahalanobis / 2)) * bias"`, or `"bias"` for
  `sampling = "uniform"`.

## Details

The `sampling` and `method` arguments define the weight that is
multiplied by the bias surface, the same way they define the sampling
weights in
[`sample_data`](https://castanedam.github.io/nicheR/reference/sample_data.md):

- `sampling = "centroid"`: the suitability itself, higher near the niche
  center.

- `sampling = "edge"`: \\1 - \text{suitability}\\, higher near the niche
  boundary.

- `sampling = "uniform"`: a weight of 1 in every cell that has a
  prediction, so the output is the bias surface limited to those cells.

With `method = "mahalanobis"`, the distance \\D^2\\ is first converted
to suitability with \\\exp(-D^2 / 2)\\, the same equation used by
[`predict`](https://castanedam.github.io/nicheR/reference/predict.md)
(Nunez-Penichet et al. 2021). Both methods give the same weights, so
`method` only says which kind of layer is used.

In a truncated suitability layer the zeros are the cells outside the
niche, and their weight is 0 for the three `sampling` options. The
function knows that a layer is truncated when its name contains
`"trunc"`. In any other layer a zero is a real value (conditions very
far from the centroid), and it is treated like the rest. With
`NA_out = TRUE`, the zeros are `NA` in both cases.

A cell with a weight of 0 is never drawn by
[`sample_biased_data`](https://castanedam.github.io/nicheR/reference/sample_biased_data.md),
the same as a cell with `NA`. Cells where the prediction or the bias is
`NA` are always `NA` in the output. This includes the cells outside the
niche in a truncated Mahalanobis distance layer.

The function stops when `method` disagrees with the layer name, for
example `method = "mahalanobis"` on a layer called
`"suitability_trunc"`. The two kinds of layer run in opposite
directions, so the wrong pairing weights the wrong part of the niche. It
warns when `method = "mahalanobis"` is used on an unnamed layer whose
values all fall in `[0, 1]`.

With `sampling = "edge"`, use a truncated layer to keep the weights
inside the niche. The function gives a warning when the layer name does
not contain `"trunc"`.

The function performs the following steps:

1.  Extracts the composite bias surface from `prepared_bias`.

2.  Verifies the bias values are within `[0, 1]` and that the prediction
    values agree with `method`.

3.  Aligns the bias surface to the prediction grid if geometries differ,
    using
    [`terra::resample()`](https://rspatial.github.io/terra/reference/resample.html)
    with nearest-neighbor interpolation.

4.  Turns the prediction into a weight according to `sampling` and
    `method`.

5.  Gives a weight of 0 to the cells outside a truncated niche, or `NA`
    with `NA_out = TRUE`.

6.  Multiplies the weight by the bias surface.

7.  Crops and masks the output to the prediction domain.

## References

Nunez-Penichet C, Cobos ME, Soberon J (2021). Non-overlapping climatic
niches and biogeographic barriers explain disjunct distributions of
continental *Urania* moths. Frontiers of Biogeography, 13(2).
[doi:10.21425/F5FBG52142](https://doi.org/10.21425/F5FBG52142)

## See also

[`prepare_bias`](https://castanedam.github.io/nicheR/reference/prepare_bias.md)
to build the composite bias surface,
[`sample_biased_data`](https://castanedam.github.io/nicheR/reference/sample_biased_data.md)
to sample data points from the output,
[`sample_data`](https://castanedam.github.io/nicheR/reference/sample_data.md)
for the same weights without a bias surface.

## Examples

``` r
pred_rast <- terra::rast(system.file("extdata/predictions_rast.tif",
                                     package = "nicheR"))

bias_rast <- terra::rast(system.file("extdata/ma_biases.tif",
                                     package = "nicheR"))

# 1. Prepare and standardize bias layers
bias <- prepare_bias(bias_surface = bias_rast[[1]],
                     effect_direction = "direct")
#> Starting: prepare_bias()
#> Step: splitting SpatRaster into layers...
#> Step: bias_surface is a SpatRaster. Using first layer as template surface...
#> Step: mask_na = FALSE. Expanding template to union extent (keeping finest resolution).
#> Step: standardizing (min/max) and applying direction of effect to 1 bias layer/s...
#> Step: building standardized (min/max) directional composite bias surface (mask_na = FALSE)...
#> Done: prepare_bias()

# 2. Apply bias to the suitability layer, weighting toward the centroid
biased_pred <- apply_bias(prepared_bias = bias,
                          prediction = pred_rast,
                          prediction_layer = "suitability")
#> Starting: apply_bias()
#> Step: applying bias to "suitability" with sampling = 'centroid' and method = 'suitability'...
#> Done: apply_bias(). Note: values are no longer probabilities

terra::plot(biased_pred$suitability_centroid_biased)


# 3. Weight toward the niche edge instead, using Mahalanobis distance
biased_edge <- apply_bias(prepared_bias = bias,
                          prediction = pred_rast,
                          prediction_layer = "Mahalanobis_trunc",
                          sampling = "edge",
                          method = "mahalanobis")
#> Starting: apply_bias()
#> Step: applying bias to "Mahalanobis_trunc" with sampling = 'edge' and method = 'mahalanobis'...
#> Done: apply_bias(). Note: values are no longer probabilities

biased_edge$combination_formula
#> [1] "(1 - exp(-Mahalanobis_trunc / 2)) * standardized_composite_bias_surface"
```
