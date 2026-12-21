# Bias surface

## Summary

- [Description](#description)
- [Getting ready](#getting-ready)
- [Loading example data](#loading-example-data)
- [Preparing the bias surface](#preparing-the-bias-surface)
  - [Effect of the direction](#effect-of-the-direction)
  - [Effect of the floor argument](#effect-of-the-floor-argument)
- [Applying bias to a prediction](#applying-bias-to-a-prediction)
  - [Keeping the weights inside the
    niche](#keeping-the-weights-inside-the-niche)
  - [Effect of the sampling argument](#effect-of-the-sampling-argument)
  - [Effect of the method argument](#effect-of-the-method-argument)
- [Save and import](#save-and-import)

------------------------------------------------------------------------

## Description

This vignette shows how to add sampling bias to a prediction using
functions in the `nicheR` package. Real data are rarely collected
evenly. Sites near roads, cities, or well-studied areas are visited more
often, so the data show where people looked as well as where conditions
are suitable. In `nicheR`, this uneven effort is represented with a bias
surface that is combined with the prediction of a niche.

The main functions used in this vignette are:

- [`prepare_bias()`](https://castanedam.github.io/nicheR/reference/prepare_bias.md):
  standardizes one or more layers that represent sampling effort and
  combines them into one bias surface.
- [`apply_bias()`](https://castanedam.github.io/nicheR/reference/apply_bias.md):
  turns a prediction into a sampling weight and multiplies it by the
  bias surface.

Sampling effort changes from place to place, so these functions work
only with raster layers (spatial mode). For the ideas behind this step,
see [Sampling
bias](https://castanedam.github.io/nicheR/articles/concepts.html#sampling-bias)
in the Concepts vignette.

  

## Getting ready

If `nicheR` has not been installed yet, please do so. See the [Main
guide](https://castanedam.github.io/nicheR/index.html) for installation
instructions.

Use the following lines of code to load `nicheR` and other packages
needed for this vignette, and to set a working directory (if necessary).

*Note*: We will display functions from other packages as
`package::function()`.

``` r

# Load packages
library(nicheR)
library(terra)

# Current directory
getwd()

# Define new directory
#setwd("YOUR/DIRECTORY")  # modify if setting a new directory

# Saving original plotting parameters
original_par <- par(no.readonly = TRUE)
```

  

## Loading example data

The lines of code below load the data used in this vignette. The data
are included in the `nicheR` package and consist of a prediction of the
reference niche for part of the Americas, and two raster layers that we
will use to represent sampling effort. The reference niche is defined by
two environmental variables (bio1: Mean Annual Temperature and bio12:
Annual Precipitation). It was built with `cl = 0.99` instead of the
default 0.95, so its boundary reaches the ranges it was built from (see
[The niche as an
ellipsoid](https://castanedam.github.io/nicheR/articles/concepts.html#the-niche-as-an-ellipsoid)).
For details on how the prediction was obtained, see the vignette [2.
Make a
prediction](https://castanedam.github.io/nicheR/articles/predict.html).

``` r

# Prediction of the reference niche
pred_rast <- terra::rast(system.file("extdata", "predictions_rast.tif",
                                     package = "nicheR"))

# Layers that represent sampling effort
bias_layers <- terra::rast(system.file("extdata", "ma_biases.tif",
                                       package = "nicheR"))
```

  

Let’s take a look at both objects to get familiar with them.

``` r

# Layers in the prediction
names(pred_rast)
#> [1] "bio_1"             "bio_12"            "Mahalanobis"      
#> [4] "suitability"       "Mahalanobis_trunc" "suitability_trunc"

# Check the bias layers
bias_layers
#> class       : SpatRaster
#> size        : 150, 240, 2  (nrow, ncol, nlyr)
#> resolution  : 0.1666667, 0.1666667  (x, y)
#> extent      : -100, -60, 5, 30  (xmin, xmax, ymin, ymax)
#> coord. ref. : lon/lat WGS 84 (EPSG:4326)
#> source      : ma_biases.tif
#> names       : sp_richness, nighttime
#> min values  :          54,         0
#> max values  :        1367,  4.693089
```

  

The prediction has the two environmental variables and the four outputs
of
[`predict()`](https://castanedam.github.io/nicheR/reference/predict.md).
The bias layers are the number of species recorded (`sp_richness`) and
the brightness of lights at night (`nighttime`). Let’s plot them.

``` r

# Plotting area parameters
par(mfrow = c(1, 2), cex = 0.7)
marsr <- c(0.5, 0.5, 2, 4)

# Plots
terra::plot(bias_layers[["sp_richness"]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Species Richness")

terra::plot(bias_layers[["nighttime"]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Nighttime Lights")
```

![](bias_files/figure-html/data_plot-1.png)

  

## Preparing the bias surface

The two layers come in different units and scales. The
[`prepare_bias()`](https://castanedam.github.io/nicheR/reference/prepare_bias.md)
function puts them on a common scale and combines them. For each layer,
the function:

1.  Aligns the layer to a common grid.
2.  Standardizes its values to go from 0 to 1.
3.  Applies the direction of its effect. With `"direct"`, higher values
    mean more sampling effort. With `"inverse"`, higher values mean less
    effort, so the values are flipped as 1 minus the standardized value.

The layers are then multiplied to obtain one composite surface.

In our example, we will assume that sites with more recorded species
have been visited more often, so richness has a direct effect. We will
also assume that collectors stay away from the brightest sites, so
nighttime lights have an inverse effect.

``` r

# Preparing the bias surface
bias_prep <- prepare_bias(bias_surface = bias_layers,
                          effect_direction = c("direct", "inverse"))
#> Starting: prepare_bias()
#> Step: splitting SpatRaster into layers...
#> Step: bias_surface is a SpatRaster. Using first layer as template surface...
#> Step: mask_na = FALSE. Expanding template to union extent (keeping finest resolution).
#> Step: standardizing (min/max) and applying direction of effect to 2 bias layer/s...
#> Step: building standardized (min/max) directional composite bias surface (mask_na = FALSE)...
#> Done: prepare_bias()

# Elements in the result
names(bias_prep)
#> [1] "combination_formula" "composite_surface"

# How the layers were combined
bias_prep$combination_formula
#> [1] "sp_richness * (1-nighttime)"
```

  

The result is a list. The element `composite_surface` is the bias
surface, a `SpatRaster` with values from 0 to 1, and
`combination_formula` keeps a record of how it was calculated. Let’s
plot the bias surface.

``` r

# Plotting the bias surface
par(cex = 0.7)

terra::plot(bias_prep$composite_surface,
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Composite Bias Surface")
```

![](bias_files/figure-html/prepare_plot-1.png)

  

Sites with high values are the ones most likely to be sampled. In our
example, those are sites with many recorded species and little light at
night, most of them in the south of the region. A value of 0 means that
a site is never sampled.

  

### Effect of the direction

To see what the direction does to each layer, we can ask
[`prepare_bias()`](https://castanedam.github.io/nicheR/reference/prepare_bias.md)
to also return the layers after they were standardized. This is done
with the argument `include_processed_layers`.

``` r

# Preparing the bias surface and keeping the standardized layers
bias_steps <- prepare_bias(bias_surface = bias_layers,
                           effect_direction = c("direct", "inverse"),
                           include_processed_layers = TRUE,
                           verbose = FALSE)

# Names of the standardized layers
names(bias_steps$processed_layers)
#> [1] "standardized_sp_richness_direct" "standardized_nighttime_inverse"
```

  

Let’s plot the two standardized layers.

``` r

# Plotting area parameters
par(mfrow = c(1, 2), cex = 0.7)

# Plots
terra::plot(bias_steps$processed_layers[[1]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Richness (direct)")

terra::plot(bias_steps$processed_layers[[2]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Nighttime Lights (inverse)")
```

![](bias_files/figure-html/direction_plot-1.png)

  

Richness keeps its pattern, now on a scale from 0 to 1. Nighttime lights
are flipped. Most of the region is dark at night, so it stays close to
1, and only the brightest sites drop toward 0. The composite surface
shown before is the product of these two layers.

Play with the values of `effect_direction` to see how the composite
surface changes. Keep in mind that one direction is needed for each
layer, in the same order as the layers. If only one direction is given,
it is used for all the layers.

  

### Effect of the floor argument

In the composite surface, a few sites have values of 0 or close to it,
and those sites will almost never be sampled. The argument `floor` sets
a minimum value for the bias surface, so every site keeps at least a
small chance of being sampled.

``` r

# Preparing the bias surface with a minimum value
bias_floor <- prepare_bias(bias_surface = bias_layers,
                           effect_direction = c("direct", "inverse"),
                           floor = 0.05,
                           verbose = FALSE)

# Range of values without a floor
terra::global(bias_prep$composite_surface, fun = c("min", "max"),
              na.rm = TRUE)
#>                                     min max
#> standardized_composite_bias_surface   0   1

# Range of values with a floor
terra::global(bias_floor$composite_surface, fun = c("min", "max"),
              na.rm = TRUE)
#>                                      min max
#> standardized_composite_bias_surface 0.05   1
```

  

As you can see, the lowest value is now the one we set with `floor`. All
the values that were above it stay the same.

The
[`prepare_bias()`](https://castanedam.github.io/nicheR/reference/prepare_bias.md)
function has other arguments that control the grid used to align the
layers (`template_layer`) and how cells with missing values are treated
(`mask_na`). See
[`?prepare_bias`](https://castanedam.github.io/nicheR/reference/prepare_bias.md)
for details.

  

## Applying bias to a prediction

The
[`apply_bias()`](https://castanedam.github.io/nicheR/reference/apply_bias.md)
function combines the bias surface with a prediction in two steps.
First, the prediction is turned into a sampling weight, the same way it
is done in
[`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md).
Second, that weight is multiplied by the bias surface. The result is a
surface of relative weights. It tells us which sites are more likely to
be sampled than others, and its values are no longer suitability.

Three arguments define the weight:

- `prediction_layer`: the layer of the prediction to use.
- `sampling`: where in the niche the weight is the highest. With
  `"centroid"` the weight is higher near the centroid, with `"edge"` it
  is higher near the boundary, and with `"uniform"` it is the same for
  every cell.
- `method`: the kind of layer used, `"suitability"` or `"mahalanobis"`.

Let’s start with the most common case, which is suitability with more
weight near the centroid.

``` r

# Applying the bias surface to suitability
biased <- apply_bias(prepared_bias = bias_prep,
                     prediction = pred_rast,
                     prediction_layer = "suitability",
                     sampling = "centroid",
                     method = "suitability",
                     verbose = FALSE)

# Elements in the result
names(biased)
#> [1] "suitability_centroid_biased" "combination_formula"

# How the surface was calculated
biased$combination_formula
#> [1] "suitability * standardized_composite_bias_surface"
```

  

The result is also a list. The first element is the biased surface, and
its name tells us the layer and the sampling that were used. Let’s
compare the prediction with the biased surface.

``` r

# Plotting area parameters
par(mfrow = c(1, 2), cex = 0.7)

# Plots
terra::plot(pred_rast[["suitability"]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Suitability")

terra::plot(biased[[1]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Suitability and Bias")
```

![](bias_files/figure-html/apply_plot-1.png)

  

The suitable area is in the same place, but the weights changed. Sites
with suitable conditions and little sampling effort lost most of their
weight. The highest values are now in sites that are both suitable and
well sampled, and the suitable sites in the north, where fewer species
have been recorded, have low values.

A surface obtained this way is included in the package as
`applied_bias_rast.tif`. We will draw data points from it in the
vignette [4. Generate
data](https://castanedam.github.io/nicheR/articles/generating_data.html).

  

### Keeping the weights inside the niche

The layer `suitability` has values far from the niche too. They are
tiny, but a data point could still be drawn there. To limit the surface
to the niche, we use a truncated layer. In a truncated layer the cells
outside the niche are zero, and
[`apply_bias()`](https://castanedam.github.io/nicheR/reference/apply_bias.md)
gives them a weight of 0, so they can’t be sampled. If you prefer to
have `NA` outside the niche, use `NA_out = TRUE`.

``` r

# Applying the bias surface to truncated suitability
biased_cent <- apply_bias(prepared_bias = bias_prep,
                          prediction = pred_rast,
                          prediction_layer = "suitability_trunc",
                          sampling = "centroid",
                          method = "suitability",
                          verbose = FALSE)

names(biased_cent)
#> [1] "suitability_trunc_centroid_biased" "combination_formula"
```

  

### Effect of the sampling argument

Now let’s compare the three options for `sampling`. We will use the
truncated layer for all of them. This matters for `"edge"` and
`"uniform"`. Without a boundary, the cells far outside the niche would
get the highest weight with `"edge"`, and the same weight as any other
cell with `"uniform"`.

``` r

# More weight near the boundary of the niche
biased_edge <- apply_bias(prepared_bias = bias_prep,
                          prediction = pred_rast,
                          prediction_layer = "suitability_trunc",
                          sampling = "edge",
                          method = "suitability",
                          verbose = FALSE)

# The same weight for every cell in the niche
biased_unif <- apply_bias(prepared_bias = bias_prep,
                          prediction = pred_rast,
                          prediction_layer = "suitability_trunc",
                          sampling = "uniform",
                          method = "suitability",
                          verbose = FALSE)

# How each surface was calculated
biased_cent$combination_formula
#> [1] "suitability_trunc * standardized_composite_bias_surface"
biased_edge$combination_formula
#> [1] "(1 - suitability_trunc) * standardized_composite_bias_surface"
biased_unif$combination_formula
#> [1] "standardized_composite_bias_surface"
```

  

Let’s check how the three surfaces look next to the prediction.

``` r

# Plotting area parameters
par(mfrow = c(2, 2), cex = 0.6)

# Plots
terra::plot(pred_rast[["suitability_trunc"]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Truncated Suitability")

terra::plot(biased_cent[[1]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Bias with Centroid Sampling")

terra::plot(biased_edge[[1]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Bias with Edge Sampling")

terra::plot(biased_unif[[1]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Bias with Uniform Sampling")
```

![](bias_files/figure-html/sampling_plot-1.png)

  

As shown in the plots, the three surfaces have a weight of 0 outside the
niche, but the highest weights inside it are in different places. With
`"centroid"`, they are in well-sampled sites with conditions close to
the centroid. With `"edge"`, they move to well-sampled sites near the
boundary of the niche. With `"uniform"`, suitability makes no difference
inside the niche, so the surface is the bias itself.

  

### Effect of the method argument

A Mahalanobis distance layer can be used in place of suitability. The
function converts the distance to suitability first, with the same
equation used by
[`predict()`](https://castanedam.github.io/nicheR/reference/predict.md),
and then calculates the weight. The argument `method` tells the function
which kind of layer it is receiving.

``` r

# Applying the bias surface to truncated Mahalanobis distance
biased_maha <- apply_bias(prepared_bias = bias_prep,
                          prediction = pred_rast,
                          prediction_layer = "Mahalanobis_trunc",
                          sampling = "centroid",
                          method = "mahalanobis",
                          verbose = FALSE)

# How the surface was calculated
biased_maha$combination_formula
#> [1] "exp(-Mahalanobis_trunc / 2) * standardized_composite_bias_surface"
```

  

The method has to agree with the layer. The function checks the name of
the layer, and it stops if the name says one kind of layer and `method`
says the other, because the weight would end up in the wrong part of the
niche.

``` r

# A suitability layer with the method for Mahalanobis distance
biased_wrong <- apply_bias(prepared_bias = bias_prep,
                           prediction = pred_rast,
                           prediction_layer = "suitability_trunc",
                           sampling = "centroid",
                           method = "mahalanobis",
                           verbose = FALSE)
#> Error in `check_method_layer()`:
#> ! Layer 'suitability_trunc' looks like a suitability layer, but method = 'mahalanobis'. Use method = 'suitability', or rename the layer if it holds Mahalanobis distances.
```

  

Let’s compare the surfaces obtained with the two methods, both with
`"centroid"`.

``` r

# Values of the two surfaces
values_suit <- terra::values(biased_cent[[1]])[, 1]
values_maha <- terra::values(biased_maha[[1]])[, 1]

# Comparing the cells inside the niche
inside <- !is.na(values_maha)
all.equal(values_suit[inside], values_maha[inside], tolerance = 1e-6)
#> [1] TRUE
```

  

The two surfaces are the same inside the niche. Outside, the first one
is 0 and the second one is `NA`, because the truncated distance layer
has no values there. Mahalanobis distance and suitability describe the
same niche, so the choice of layer doesn’t change the weights. To learn
why, see [The two methods give the same
weights](https://castanedam.github.io/nicheR/articles/concepts.html#the-two-methods-give-the-same-weights)
in the Concepts vignette.

  

``` r

# Reset plotting parameters
par(original_par)
```

  

## Save and import

The biased surfaces are `SpatRaster` objects. They can be saved with
[`terra::writeRaster()`](https://rspatial.github.io/terra/reference/writeRaster.html)
and imported with
[`terra::rast()`](https://rspatial.github.io/terra/reference/rast.html).

``` r

# file name (in a temporary directory for demonstration purposes)
temp_raster <- file.path(tempdir(), "applied_bias_rast.tif")

# Save the biased surface to a local directory
terra::writeRaster(biased[[1]], filename = temp_raster, overwrite = TRUE)

# Import the biased surface from a local directory
biased_imported <- terra::rast(temp_raster)
```

  

The next step is to draw data points from these surfaces. See the
vignette [4. Generate
data](https://castanedam.github.io/nicheR/articles/generating_data.html).
