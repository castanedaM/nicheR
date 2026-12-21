# Generate data

## Summary

- [Description](#description)
- [Getting ready](#getting-ready)
- [Loading example data](#loading-example-data)
- [Generating virtual data](#generating-virtual-data)
  - [Effect of the truncate argument](#effect-of-the-truncate-argument)
  - [Effect of the sampling argument in virtual
    data](#effect-of-the-sampling-argument-in-virtual-data)
- [Generating data from a
  prediction](#generating-data-from-a-prediction)
  - [Effect of the sampling argument](#effect-of-the-sampling-argument)
  - [Effect of the method argument](#effect-of-the-method-argument)
  - [Effect of the strict argument](#effect-of-the-strict-argument)
  - [Effect of the replace argument](#effect-of-the-replace-argument)
  - [Generating data from a table](#generating-data-from-a-table)
- [Generating biased data](#generating-biased-data)
- [Save and import](#save-and-import)

------------------------------------------------------------------------

## Description

This vignette shows how to generate data points from a niche using
functions in the `nicheR` package. The data points represent the sites
or conditions where a virtual species was observed, and the way to
generate them depends on the data available:

- [`virtual_data()`](https://castanedam.github.io/nicheR/reference/virtual_data.md):
  draws points directly from the ellipsoid. No environmental data are
  needed (virtual mode).
- [`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md):
  draws points from a prediction of the niche, which can be a raster or
  a table (spatial and tabular modes).
- [`sample_biased_data()`](https://castanedam.github.io/nicheR/reference/sample_biased_data.md):
  draws points from a prediction that was combined with sampling bias
  (spatial mode).

For the ideas behind this step, see [Generating
data](https://castanedam.github.io/nicheR/articles/concepts.html#generating-data)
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
are included in the `nicheR` package and were obtained in the previous
vignettes:

- The reference niche, defined by two environmental variables (bio1:
  Mean Annual Temperature and bio12: Annual Precipitation). It was built
  with `cl = 0.99` instead of the default 0.95, so its boundary reaches
  the ranges it was built from (see [The niche as an
  ellipsoid](https://castanedam.github.io/nicheR/articles/concepts.html#the-niche-as-an-ellipsoid)).
  See [1. Build
  ellipsoid](https://castanedam.github.io/nicheR/articles/creating_ellipsoid_based_niches.html).
- The environmental conditions in part of the Americas, as a table, to
  represent the background.
- A prediction of the reference niche for the same region. See [2. Make
  a
  prediction](https://castanedam.github.io/nicheR/articles/predict.html).
- The same prediction combined with sampling bias. See [3. Working with
  bias](https://castanedam.github.io/nicheR/articles/bias.html).

``` r

# Reference niche
data("ref_ellipse", package = "nicheR")

# Background data
data("back_data", package = "nicheR")

# Prediction of the reference niche
pred_rast <- terra::rast(system.file("extdata", "predictions_rast.tif",
                                     package = "nicheR"))

# Prediction combined with sampling bias
biased_rast <- terra::rast(system.file("extdata", "applied_bias_rast.tif",
                                       package = "nicheR"))
```

  

Let’s check the layers in the two rasters. We will use their names to
tell the functions which layer to sample from.

``` r

# Layers in the prediction
names(pred_rast)
#> [1] "bio_1"             "bio_12"            "Mahalanobis"      
#> [4] "suitability"       "Mahalanobis_trunc" "suitability_trunc"

# Layer in the biased prediction
names(biased_rast)
#> [1] "suitability_centroid_biased"
```

  

## Generating virtual data

The
[`virtual_data()`](https://castanedam.github.io/nicheR/reference/virtual_data.md)
function generates points using only the ellipsoid. The points are drawn
from the multivariate normal distribution defined by the centroid and
the covariance matrix of the niche. Below we show a general example of
how to use this function.

``` r

# Generating virtual data
virt_data <- virtual_data(object = ref_ellipse, n = 1000, seed = 1)

# Check the first points
head(virt_data)
#>         bio_1   bio_12
#> [1,] 22.50672 1593.385
#> [2,] 22.20792 1795.909
#> [3,] 24.78859 1541.094
#> [4,] 22.63092 2148.820
#> [5,] 23.29214 1832.377
#> [6,] 25.65037 1544.886
```

  

The argument `seed` makes the draw repeatable. With a number, the
function gives the same points every time. By default it is `NULL`, and
every run gives different points. The other functions that generate data
work the same way, and we set `seed` in all the examples so the results
don’t change.

The result has one row per point and one column per variable of the
niche. The points have environmental values only. They have no
coordinates, because no geography is involved.

Now let’s plot the points with the reference niche. We will use
[`plot_ellipsoid()`](https://castanedam.github.io/nicheR/reference/plot_ellipsoid.md)
to plot the ellipsoid and
[`add_data()`](https://castanedam.github.io/nicheR/reference/add_data.md)
to add the points.

``` r

# Variables and axis limits for the plots
vars <- c("bio_1", "bio_12")
xlim_v <- c(18.5, 28.5)
ylim_v <- c(700, 2800)

# Plotting the virtual data
mars <- c(4, 4, 2, 1)
par(mar = mars)  # adjust margins for better visualization

plot_ellipsoid(ref_ellipse, lwd = 2,
               xlim = xlim_v, ylim = ylim_v,
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)",
               main = "Virtual Data from the Reference Niche")

add_data(virt_data, x = "bio_1", y = "bio_12",
         pts_col = "#0004d5", pch = 16, cex = 0.5)
```

![](generating_data_files/figure-html/virtual_plot-1.png)

  

As you can see, there are more points near the centroid, and they become
fewer toward the boundary of the ellipsoid.

  

### Effect of the truncate argument

In the plot above, a few points are outside the ellipsoid. The normal
distribution has no limits, and the boundary of this niche encloses 99%
of it, so about 1% of the points are expected outside. The argument
`truncate` controls whether those points are kept.

``` r

# Points are generated only inside the ellipsoid
virt_trunc <- virtual_data(object = ref_ellipse, n = 1000, truncate = TRUE,
                           seed = 1)
```

  

Let’s plot the two sets of points to visualize the effect of the
argument `truncate`.

``` r

# Plotting the virtual data
par(mfrow = c(1, 2), cex = 0.6, mar = mars)  # set up the plotting area

## Not truncated
plot_ellipsoid(ref_ellipse, lwd = 2,
               xlim = xlim_v, ylim = ylim_v,
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)",
               main = "truncate = FALSE")

add_data(virt_data, x = "bio_1", y = "bio_12",
         pts_col = "#0004d5", pch = 16, cex = 0.5)

## Truncated
plot_ellipsoid(ref_ellipse, lwd = 2,
               xlim = xlim_v, ylim = ylim_v,
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)",
               main = "truncate = TRUE")

add_data(virt_trunc, x = "bio_1", y = "bio_12",
         pts_col = "#0004d5", pch = 16, cex = 0.5)
```

![](generating_data_files/figure-html/truncate_plot-1.png)

  

With `truncate = TRUE`, all the points are inside the ellipsoid. Use
this option when the boundary is meant to be a hard limit for the
species.

  

### Effect of the sampling argument in virtual data

The argument `sampling` controls how the points are distributed inside
the ellipsoid. There are three options:

- `"centroid"`: more points near the centroid. This is the default.
- `"edge"`: more points near the boundary.
- `"uniform"`: points spread evenly through the ellipsoid.

The options `"edge"` and `"uniform"` need a boundary to work with, so
they can only be used with `truncate = TRUE`.

``` r

# More points near the centroid
virt_cent <- virtual_data(object = ref_ellipse, n = 500, truncate = TRUE,
                          sampling = "centroid", seed = 1)

# More points near the boundary
virt_edge <- virtual_data(object = ref_ellipse, n = 500, truncate = TRUE,
                          sampling = "edge", seed = 1)

# Points spread evenly
virt_unif <- virtual_data(object = ref_ellipse, n = 500, truncate = TRUE,
                          sampling = "uniform", seed = 1)
```

  

Let’s check the three sets of points with a plot.

``` r

# Plotting the virtual data
par(mfrow = c(1, 3), cex = 0.75, mar = c(3.5, 3.5, 2, 0.5))

## Centroid
plot_ellipsoid(ref_ellipse, lwd = 2, xlim = xlim_v, ylim = ylim_v,
               xlab = "Bio1", ylab = "Bio12", main = "centroid")

add_data(virt_cent, x = "bio_1", y = "bio_12",
         pts_col = "#0004d5", pch = 16, cex = 0.4)

## Edge
plot_ellipsoid(ref_ellipse, lwd = 2, xlim = xlim_v, ylim = ylim_v,
               xlab = "Bio1", ylab = "Bio12", main = "edge")

add_data(virt_edge, x = "bio_1", y = "bio_12",
         pts_col = "#0004d5", pch = 16, cex = 0.4)

## Uniform
plot_ellipsoid(ref_ellipse, lwd = 2, xlim = xlim_v, ylim = ylim_v,
               xlab = "Bio1", ylab = "Bio12", main = "uniform")

add_data(virt_unif, x = "bio_1", y = "bio_12",
         pts_col = "#0004d5", pch = 16, cex = 0.4)
```

![](generating_data_files/figure-html/virtual_sampling_plot-1.png)

  

As shown in the plots, `"centroid"` puts most of the points in the
middle of the niche, `"edge"` leaves the middle almost empty, and
`"uniform"` covers the whole ellipsoid evenly.

  

## Generating data from a prediction

When environmental data are available, the niche is first predicted onto
them, and the data points are then drawn from the prediction with
[`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md).
In this case, the points can only come from conditions that exist in the
region. If the prediction is a raster, each point is a cell of the
raster, so it has coordinates.

Below we show a general example of how to use this function. We will
draw 100 points from the truncated suitability layer of our prediction.

``` r

# Generating data from the prediction
pts_basic <- sample_data(n = 100,
                         prediction = pred_rast,
                         prediction_layer = "suitability_trunc", seed = 1)
#> Starting: sample_data()
#> Step: auto-detected a likely truncated prediction surface. Setting 'strict = TRUE' and removing NA and zero values. You can override this behavior with the 'strict' argument...
#> Done: sampled 100 points.

# Check the first points
head(pts_basic)
#>               x         y suitability_trunc
#> 17241 -66.58333 18.083333        0.62185341
#> 35276 -60.75000  5.583333        0.49879888
#> 5157  -80.58333 26.416667        0.33389843
#> 16508 -68.75000 18.583333        0.06775954
#> 17243 -66.25000 18.083333        0.70887381
#> 29233 -67.91667  9.750000        0.07488302
```

  

The result is a table with the coordinates of each point and its value
in the layer we used. The function also told us that it detected a
truncated layer and set `strict = TRUE`. We will come back to that
argument below.

To see the points in environmental space (E-space), we need their
environmental values. We can get them from the layers of the prediction
using the coordinates.

``` r

# Environmental values of the points
env_basic <- terra::extract(pred_rast[[vars]], pts_basic[, c("x", "y")])

head(env_basic)
#>   ID    bio_1 bio_12
#> 1  1 23.96872   1507
#> 2  2 23.31646   2038
#> 3  3 23.37783   1412
#> 4  4 25.94353   1336
#> 5  5 23.57950   1550
#> 6  6 25.40930   1238
```

  

Now let’s plot the points in geographic space (G-space) and in E-space.

``` r

# Plotting area parameters and axis limits for E-space
par(mfrow = c(1, 2), cex = 0.7)
marsr <- c(0.5, 0.5, 2, 4)
lims <- list(xlim = c(15, 30), ylim = c(300, 3500))

# Points in G-space
terra::plot(pred_rast[["suitability_trunc"]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Data Points in G-space")

points(pts_basic[, c("x", "y")], pch = 16, cex = 0.6, col = "#e10000")

# Points in E-space
par(mar = mars)

plot_ellipsoid(ref_ellipse, background = back_data[, vars],
               pch = ".", col_bg = "#9a9797", lwd = 2,
               fixed_lims = lims,
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)",
               main = "Data Points in E-space")

add_data(env_basic, x = "bio_1", y = "bio_12",
         pts_col = "#e10000", pch = 16, cex = 0.6)
```

![](generating_data_files/figure-html/sample_plot-1.png)

  

The same 100 points are shown in the two spaces. In E-space they are
inside the ellipsoid, with more of them near the centroid. In G-space
they are spread over the sites where those conditions are found.

  

### Effect of the sampling argument

As in
[`virtual_data()`](https://castanedam.github.io/nicheR/reference/virtual_data.md),
the argument `sampling` controls where in the niche the points are more
likely to be drawn: near the centroid with `"centroid"`, near the
boundary with `"edge"`, or with the same chance for every cell with
`"uniform"`.

``` r

# More points near the centroid
pts_cent <- sample_data(n = 100, prediction = pred_rast,
                        prediction_layer = "suitability_trunc",
                        sampling = "centroid", verbose = FALSE, seed = 1)

# More points near the boundary
pts_edge <- sample_data(n = 100, prediction = pred_rast,
                        prediction_layer = "suitability_trunc",
                        sampling = "edge", verbose = FALSE, seed = 1)

# The same chance for every cell
pts_unif <- sample_data(n = 100, prediction = pred_rast,
                        prediction_layer = "suitability_trunc",
                        sampling = "uniform", verbose = FALSE, seed = 1)

# Environmental values of the points
env_cent <- terra::extract(pred_rast[[vars]], pts_cent[, c("x", "y")])
env_edge <- terra::extract(pred_rast[[vars]], pts_edge[, c("x", "y")])
env_unif <- terra::extract(pred_rast[[vars]], pts_unif[, c("x", "y")])
```

  

Let’s check the three sets of points in E-space.

``` r

# Plotting the data points
par(mfrow = c(1, 3), cex = 0.75, mar = c(3.5, 3.5, 2, 0.5))

## Centroid
plot_ellipsoid(ref_ellipse, background = back_data[, vars],
               pch = ".", col_bg = "#9a9797", lwd = 2, fixed_lims = lims,
               xlab = "Bio1", ylab = "Bio12", main = "centroid")

add_data(env_cent, x = "bio_1", y = "bio_12",
         pts_col = "#e10000", pch = 16, cex = 0.5)

## Edge
plot_ellipsoid(ref_ellipse, background = back_data[, vars],
               pch = ".", col_bg = "#9a9797", lwd = 2, fixed_lims = lims,
               xlab = "Bio1", ylab = "Bio12", main = "edge")

add_data(env_edge, x = "bio_1", y = "bio_12",
         pts_col = "#e10000", pch = 16, cex = 0.5)

## Uniform
plot_ellipsoid(ref_ellipse, background = back_data[, vars],
               pch = ".", col_bg = "#9a9797", lwd = 2, fixed_lims = lims,
               xlab = "Bio1", ylab = "Bio12", main = "uniform")

add_data(env_unif, x = "bio_1", y = "bio_12",
         pts_col = "#e10000", pch = 16, cex = 0.5)
```

![](generating_data_files/figure-html/sampling_plot-1.png)

  

The patterns are similar to the ones we saw with virtual data, with one
difference. Here the points are drawn from the cells of the raster, and
the gray points show that those cells don’t fill the ellipsoid evenly.
With `"uniform"`, every cell has the same chance, so there are more
points in the part of the niche that has more cells.

  

### Effect of the method argument

The points can also be drawn from a Mahalanobis distance layer. The
argument `method` tells the function which kind of layer it is
receiving, `"suitability"` (the default) or `"mahalanobis"`, and it has
to agree with the layer.

``` r

# Points drawn from the truncated Mahalanobis distance layer
pts_maha <- sample_data(n = 100, prediction = pred_rast,
                        prediction_layer = "Mahalanobis_trunc",
                        sampling = "centroid", method = "mahalanobis",
                        verbose = FALSE, seed = 1)
```

  

Let’s compare these points with the ones we drew from suitability, both
with `sampling = "centroid"`.

``` r

# Checking if the points are in the same cells
identical(pts_cent[, c("x", "y")], pts_maha[, c("x", "y")])
#> [1] TRUE
```

  

The points are the same. The function converts the distance to
suitability before calculating the weights, so both layers give the same
sample when the seed is the same. See [The two methods give the same
weights](https://castanedam.github.io/nicheR/articles/concepts.html#the-two-methods-give-the-same-weights)
in the Concepts vignette for an explanation.

  

### Effect of the strict argument

In a truncated layer, the cells outside the niche have a value of 0
(suitability) or `NA` (Mahalanobis distance). The argument `strict`
controls what happens with those cells. With `strict = TRUE`, they are
removed before the points are drawn, so all the points are inside the
niche.

If `strict` is not set, the function decides on its own. It uses
`strict = TRUE` when the name of the layer contains “trunc”, or when at
least a quarter of the values are zero or missing. That is what happened
in the examples above.

To see why this argument matters, let’s draw points near the boundary of
the niche without removing those cells.

``` r

# Points near the boundary, keeping the cells outside the niche
pts_loose <- sample_data(n = 100, prediction = pred_rast,
                         prediction_layer = "suitability_trunc",
                         sampling = "edge", strict = FALSE,
                         verbose = FALSE, seed = 1)

# Environmental values of the points
env_loose <- terra::extract(pred_rast[[vars]], pts_loose[, c("x", "y")])
```

  

Let’s compare these points with the ones we drew before with
`sampling = "edge"`, where `strict` was set to `TRUE` by the function.

``` r

# Plotting the data points, with wider axis limits to show the whole region
par(mfrow = c(1, 2), cex = 0.6, mar = mars)  # set up the plotting area
lims_wide <- list(xlim = c(3, 30), ylim = c(200, 7200))

## Cells outside the niche removed
plot_ellipsoid(ref_ellipse, background = back_data[, vars],
               pch = ".", col_bg = "#9a9797", lwd = 2, fixed_lims = lims_wide,
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)",
               main = "strict = TRUE")

add_data(env_edge, x = "bio_1", y = "bio_12",
         pts_col = "#e10000", pch = 16, cex = 0.7)

## Cells outside the niche kept
plot_ellipsoid(ref_ellipse, background = back_data[, vars],
               pch = ".", col_bg = "#9a9797", lwd = 2, fixed_lims = lims_wide,
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)",
               main = "strict = FALSE")

add_data(env_loose, x = "bio_1", y = "bio_12",
         pts_col = "#e10000", pch = 16, cex = 0.7)
```

![](generating_data_files/figure-html/strict_plot-1.png)

  

With `strict = FALSE`, most of the points are outside the niche. With
`"edge"`, a cell with low suitability gets a high chance of being drawn,
and the cells outside the niche have a suitability of 0, the lowest
possible. To keep the points inside the niche, use a truncated layer and
`strict = TRUE`. This is most important with `"edge"` and `"uniform"`.

  

### Effect of the replace argument

By default a cell can be drawn only once, so there is one data point per
cell at most. With `replace = TRUE`, a cell can be drawn more than once.
This is what happens when a species is recorded many times in the same
place.

``` r

# Each cell can be drawn only once
pts_once <- sample_data(n = 1000, prediction = pred_rast,
                        prediction_layer = "suitability_trunc",
                        sampling = "centroid", replace = FALSE,
                        verbose = FALSE, seed = 1)

# Each cell can be drawn more than once
pts_repl <- sample_data(n = 1000, prediction = pred_rast,
                        prediction_layer = "suitability_trunc",
                        sampling = "centroid", replace = TRUE,
                        verbose = FALSE, seed = 1)

# Number of different cells in each set of points
nrow(unique(pts_once[, c("x", "y")]))
#> [1] 1000
nrow(unique(pts_repl[, c("x", "y")]))
#> [1] 752
```

  

Both sets have 1000 points, but the second one uses fewer cells, because
the most suitable cells were drawn several times. The difference is
larger when `n` is large compared to the number of cells. The two
options answer different questions, so when describing a simulation,
report which one was used. The function
[`sample_biased_data()`](https://castanedam.github.io/nicheR/reference/sample_biased_data.md)
has the same argument.

  

### Generating data from a table

[`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md)
also works when the prediction is a table. This is useful when the
environmental data are a list of sites. As an example, we will predict
the reference niche onto the background table and draw points from the
result.

``` r

# Prediction of the reference niche for the background table
pred_table <- predict(ref_ellipse, newdata = back_data,
                      suitability_truncated = TRUE, verbose = FALSE)

# Generating data from the table
pts_table <- sample_data(n = 100, prediction = pred_table,
                         prediction_layer = "suitability_trunc",
                         verbose = FALSE, seed = 1)

# Check the first points
head(pts_table)
#>               x         y    bio_1 bio_12 Mahalanobis suitability
#> 17241 -66.58333 18.083333 23.96872   1507   0.9501017  0.62185344
#> 35276 -60.75000  5.583333 23.31646   2038   1.3911046  0.49879888
#> 5157  -80.58333 26.416667 23.37783   1412   2.1938369  0.33389843
#> 16508 -68.75000 18.583333 25.94353   1336   5.3835802  0.06775953
#> 17243 -66.25000 18.083333 23.57950   1550   0.6881555  0.70887380
#> 29233 -67.91667  9.750000 25.40930   1238   5.1836561  0.07488302
#>       suitability_trunc
#> 17241        0.62185344
#> 35276        0.49879888
#> 5157         0.33389843
#> 16508        0.06775953
#> 17243        0.70887380
#> 29233        0.07488302
```

  

Each data point is a row of the table, with all its columns, so the
environmental values come with the points and there is no need to
extract them. Our table has the columns `x` and `y`, and they were kept
as coordinates. A table without coordinates can also be used. In that
case the points can only be shown in E-space, and the function gives a
warning to let us know.

  

## Generating biased data

The last option is to draw the points from a prediction that was
combined with sampling bias. The surface we loaded at the beginning was
obtained with
[`apply_bias()`](https://castanedam.github.io/nicheR/reference/apply_bias.md)
from the suitability of the reference niche and a bias surface. Its
values are the weights used to draw the points, so the
[`sample_biased_data()`](https://castanedam.github.io/nicheR/reference/sample_biased_data.md)
function only needs the surface and the number of points.

``` r

# Generating data from the biased surface
pts_bias <- sample_biased_data(n = 100,
                               prediction = biased_rast,
                               prediction_layer = "suitability_centroid_biased",
                               seed = 1)
#> Starting: sample_biased_data()
#> Done: sampled 100 points from biased prediction layer

# Check the first points
head(pts_bias)
#>               x         y suitability_centroid_biased
#> 19213 -97.91667 16.583333                  0.24909042
#> 18992 -94.75000 16.750000                  0.18878806
#> 32385 -62.58333  7.583333                  0.10493482
#> 14064 -76.08333 20.250000                  0.01927959
#> 22166 -85.75000 14.583333                  0.27968505
#> 13757 -87.25000 20.416667                  0.02156421
```

  

This function has no `sampling` or `method` arguments. Those choices
were made in
[`apply_bias()`](https://castanedam.github.io/nicheR/reference/apply_bias.md),
when the surface was created.

To see the effect of the bias, we will compare these points with points
drawn from the same suitability layer without bias.

``` r

# Generating data from suitability, without bias
pts_nobias <- sample_data(n = 100, prediction = pred_rast,
                          prediction_layer = "suitability",
                          sampling = "centroid", verbose = FALSE, seed = 1)

# Environmental values of the two sets of points
env_bias <- terra::extract(pred_rast[[vars]], pts_bias[, c("x", "y")])
env_nobias <- terra::extract(pred_rast[[vars]], pts_nobias[, c("x", "y")])
```

  

Let’s plot the two sets of points in G-space and in E-space.

``` r

# Plotting area parameters
par(mfrow = c(2, 2), cex = 0.6)

# Points without bias in G-space
terra::plot(pred_rast[["suitability"]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "Without Bias in G-space")

points(pts_nobias[, c("x", "y")], pch = 16, cex = 0.6, col = "#e10000")

# Points with bias in G-space
terra::plot(biased_rast[["suitability_centroid_biased"]],
            axes = FALSE, box = TRUE, mar = marsr,
            main = "With Bias in G-space")

points(pts_bias[, c("x", "y")], pch = 16, cex = 0.6, col = "#e10000")

# Points without bias in E-space
par(mar = mars)

plot_ellipsoid(ref_ellipse, background = back_data[, vars],
               pch = ".", col_bg = "#9a9797", lwd = 2, fixed_lims = lims,
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)",
               main = "Without Bias in E-space")

add_data(env_nobias, x = "bio_1", y = "bio_12",
         pts_col = "#e10000", pch = 16, cex = 0.7)

# Points with bias in E-space
plot_ellipsoid(ref_ellipse, background = back_data[, vars],
               pch = ".", col_bg = "#9a9797", lwd = 2, fixed_lims = lims,
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)",
               main = "With Bias in E-space")

add_data(env_bias, x = "bio_1", y = "bio_12",
         pts_col = "#e10000", pch = 16, cex = 0.7)
```

![](generating_data_files/figure-html/biased_plot-1.png)

  

The clearest change is in G-space. Without bias, the points follow
suitability, and many of them are in the north of the region. With bias,
more of the points are in the south, where sampling effort is higher in
our bias surface. In E-space the two sets look alike in this example,
because the sites with more sampling effort have conditions similar to
the rest of the niche. This is not always the case. When sampling effort
is concentrated in sites with particular conditions, the bias also
changes how the niche looks in E-space.

A few points can fall outside the ellipsoid in these plots. The layer
`suitability` is not truncated, so the cells outside the niche keep a
small chance of being drawn. To keep all the points inside the niche,
create the biased surface from a truncated layer, as shown in [3.
Working with
bias](https://castanedam.github.io/nicheR/articles/bias.html#keeping-the-weights-inside-the-niche).

  

``` r

# Reset plotting parameters
par(original_par)
```

  

## Save and import

The data points are tables, so they can be saved with
[`write.csv()`](https://rdrr.io/r/utils/write.table.html) and imported
with [`read.csv()`](https://rdrr.io/r/utils/read.table.html). The points
drawn from a raster can be saved together with their environmental
values.

``` r

# file names (in a temporary directory for demonstration purposes)
temp_virtual <- file.path(tempdir(), "virtual_data.csv")
temp_points <- file.path(tempdir(), "data_points.csv")

# Save virtual data
write.csv(virt_data, file = temp_virtual, row.names = FALSE)

# Save data points with their environmental values
write.csv(cbind(pts_basic, env_basic[, vars]), file = temp_points,
          row.names = FALSE)

# Import the data
virt_data_imported <- read.csv(temp_virtual)
pts_basic_imported <- read.csv(temp_points)
```
