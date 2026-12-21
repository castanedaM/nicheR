# Creating Ellipsoid Based Niches

## Summary

- [Description](#description)
- [Getting ready](#getting-ready)
- [Loading example data](#loading-example-data)
- [Defining the ranges](#defining-the-ranges)
  - [Ranges from data](#ranges-from-data)
  - [Ranges from statistics](#ranges-from-statistics)
- [Building an ellipsoid](#building-an-ellipsoid)
  - [Understanding the ellipsoid
    object](#understanding-the-ellipsoid-object)
  - [Effect of the confidence level](#effect-of-the-confidence-level)
- [Visualizing an ellipsoid](#visualizing-an-ellipsoid)
- [Modifying an ellipsoid](#modifying-an-ellipsoid)
  - [Adjusting the covariance](#adjusting-the-covariance)
  - [Moving the centroid](#moving-the-centroid)
- [Comparing multiple species
  niches](#comparing-multiple-species-niches)
- [Save and import](#save-and-import)
- [Working in more than 2
  dimensions](#working-in-more-than-2-dimensions)

------------------------------------------------------------------------

## Description

This vignette introduces the core workflow for defining species
ecological niches as ellipsoids in environmental space using the
`nicheR` package. Ellipsoids are well-suited to this task because they
are a straightforward and interpretable way of capturing the shape,
size, and orientation of a species’ niche, including correlations
between environmental variables.

The main functions covered in this vignette are:

- [`ranges_from_data()`](https://castanedam.github.io/nicheR/reference/range_utilities.md)
  /
  [`ranges_from_stats()`](https://castanedam.github.io/nicheR/reference/range_utilities.md):
  obtain the environmental ranges of a niche from data or from summary
  statistics.
- [`build_ellipsoid()`](https://castanedam.github.io/nicheR/reference/build_ellipsoid.md):
  constructs a `nicheR_ellipsoid` object from user-defined environmental
  ranges.
- [`update_ellipsoid_covariance()`](https://castanedam.github.io/nicheR/reference/update_ellipsoid_covariance.md):
  modifies the covariance structure of an existing ellipsoid to
  introduce correlations between environmental variables.
- [`update_ellipsoid_centroid()`](https://castanedam.github.io/nicheR/reference/update_ellipsoid_centroid.md):
  moves an existing ellipsoid to a new position in environmental space.
- [`plot_ellipsoid()`](https://castanedam.github.io/nicheR/reference/plot_ellipsoid.md):
  visualizes an ellipsoid in two-dimensional environmental space,
  optionally alongside background data.
- [`add_ellipsoid()`](https://castanedam.github.io/nicheR/reference/add_ellipsoid.md):
  adds an additional ellipsoid to an existing plot for visual
  comparison.
- [`add_data()`](https://castanedam.github.io/nicheR/reference/add_data.md):
  overlays additional data points (centroids, other background data,
  generated points) onto an existing ellipsoid plot.
- [`plot_ellipsoid_pairs()`](https://castanedam.github.io/nicheR/reference/plot_ellipsoid_pairs.md):
  plots all pairwise projections of a multidimensional ellipsoid at
  once.
- [`save_nicheR()`](https://castanedam.github.io/nicheR/reference/save_nicheR.md)
  /
  [`read_nicheR()`](https://castanedam.github.io/nicheR/reference/read_nicheR.md):
  saves and reloads `nicheR` objects to and from disk.

For the ideas behind this step, see [The niche as an
ellipsoid](https://castanedam.github.io/nicheR/articles/concepts.html#the-niche-as-an-ellipsoid)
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

The lines of code below load the environmental raster data included in
the `nicheR` package. These layers are 8 of the 19 WorldClim bioclimatic
variables for part of the Americas and will be used as background data
to provide environmental context when visualizing ellipsoids.

``` r

# Load raster layers
bios <- terra::rast(system.file("extdata", "ma_bios.tif",
                                package = "nicheR"))
```

  

For the examples in this vignette we will work with three variables:
mean annual temperature (bio_1), annual precipitation (bio_12), and
precipitation seasonality (bio_15). We extract these layers and convert
them to a data frame for use in plotting and background comparisons.

``` r

# Subset to the three variables used in this vignette
bios <- bios[[c("bio_1", "bio_12", "bio_15")]]

# Convert raster to data frame (retaining xy coordinates)
bios_df <- as.data.frame(bios, xy = TRUE)

# Quick look at each variable
terra::plot(bios,
            main = c("Bio 1 - Mean Annual Temperature",
                     "Bio 12 - Annual Precipitation",
                     "Bio 15 - Precipitation Seasonality"))
```

![](creating_ellipsoid_based_niches_files/figure-html/data_prep-1.png)

  

## Defining the ranges

A niche in `nicheR` starts with a range for each environmental variable,
that is, the lowest and the highest value that the species tolerates.
The ranges are given as a data frame with one column per variable and
two rows.

In the example below, we define a species tolerating mean annual
temperatures between 20 and 27 degrees and annual precipitation between
1000 and 2500 mm. We will use this species throughout the vignette.

``` r

# Define environmental ranges for the species
ref_ranges <- data.frame(bio_1 = c(20, 27),
                         bio_12 = c(1000, 2500))

ref_ranges
#>   bio_1 bio_12
#> 1    20   1000
#> 2    27   2500
```

  

The ranges can be written by hand, as we just did, or they can be
obtained with the two functions shown below. Background data are not
needed in any of these cases. The variables can have any name, so a
niche can be defined in a purely theoretical space. Avoid hyphens in the
names, because they are used to name the pairs of variables when setting
covariances.

  

### Ranges from data

If we have the environmental conditions of the sites where a species was
observed,
[`ranges_from_data()`](https://castanedam.github.io/nicheR/reference/range_utilities.md)
takes the minimum and the maximum of each variable. The arguments
`expand_min` and `expand_max` widen a range by a percentage of its
width, which is useful when the observations are few and likely to miss
the limits of the species.

``` r

# Environmental conditions in six sites where a species was observed
obs_env <- data.frame(bio_1 = c(21.5, 23.0, 24.2, 25.8, 22.4, 26.1),
                      bio_12 = c(1200, 1650, 1800, 1400, 2300, 1100))

# Ranges from the data
ranges_from_data(obs_env)
#>     bio_1 bio_12
#> min  21.5   1100
#> max  26.1   2300

# Ranges from the data, expanding both limits of bio_1 by 10%
ranges_from_data(obs_env,
                 expand_min = list(bio_1 = 10),
                 expand_max = list(bio_1 = 10))
#>     bio_1 bio_12
#> min 21.04   1100
#> max 26.56   2300
```

  

### Ranges from statistics

If what we have is the mean and the standard deviation of each variable,
for instance from a publication,
[`ranges_from_stats()`](https://castanedam.github.io/nicheR/reference/range_utilities.md)
returns the interval that contains a given proportion of a normal
distribution with those values. The proportion is set with the argument
`cl`.

``` r

# Ranges from means and standard deviations
ranges_from_stats(mean = c(bio_1 = 23.5, bio_12 = 1750),
                  sd = c(bio_1 = 1.2, bio_12 = 250),
                  cl = 0.95)
#> Warning: These ranges are a statistical estimate. The SD of the niche will be
#> about 65% of the SD you gave.
#>        bio_1   bio_12
#> min 21.14804 1260.009
#> max 25.85196 2239.991
```

  

These ranges are a statistical estimate, and the warning tells us what
to expect from them. `cl = 0.95` gives the mean ± 1.96 standard
deviations, and
[`build_ellipsoid()`](https://castanedam.github.io/nicheR/reference/build_ellipsoid.md)
reads the ranges as ± 3 standard deviations, so the niche will be
narrower than the values we gave. To keep the same standard deviation,
use `cl = 0.9973`.

  

## Building an ellipsoid

The function
[`build_ellipsoid()`](https://castanedam.github.io/nicheR/reference/build_ellipsoid.md)
constructs a niche ellipsoid from the ranges. The centroid is placed at
the midpoint of each range, and no correlation between variables is
assumed. The size of the ellipsoid along each axis is determined by the
range provided.

``` r

# Build the ellipsoid
ell <- build_ellipsoid(ranges = ref_ranges, cl = 0.99)
#> Starting: building ellipsoidal niche from ranges...
#> Step: computing covariance matrix...
#> Step: computing additional ellipsoidal niche metrics...
#> Done: created ellipsoidal niche.
```

  

### Understanding the ellipsoid object

Printing the ellipsoid object provides a summary of its key properties.

``` r

print(ell)
#> nicheR Ellipsoid Object
#> -----------------------
#> Dimensions:        2D
#> Chi-square cutoff: 9.21
#> Centroid (mu):     23.5, 1750
#> 
#> Covariance matrix:
#>        bio_1 bio_12
#> bio_1  1.361      0
#> bio_12 0.000  62500
#> 
#> Covariance Limits:
#>                   min     max
#> bio_1-bio_12 -291.667 291.667
#> 
#> Ellipsoid semi-axis lengths:
#>   758.714, 3.541
#> 
#> Ellipsoid axis endpoints:
#>  Axis 1:
#>          bio_1   bio_12
#> vertex_a  23.5  991.286
#> vertex_b  23.5 2508.714
#> 
#>  Axis 2:
#>           bio_1 bio_12
#> vertex_a 27.041   1750
#> vertex_b 19.959   1750
#> 
#> Ellipsoid volume:  8439.415
```

  

Each component of the printed output describes a different aspect of the
ellipsoid:

- **Dimensions** is the number of environmental variables the ellipsoid
  is defined in. Here we are working in two dimensions (bio_1 and
  bio_12).
- **Chi-square cutoff** is the value of Mahalanobis distance that
  defines the boundary of the ellipsoid. Any point in environmental
  space with a distance from the centroid less than or equal to this
  value is inside the niche. It depends on the number of dimensions and
  on the confidence level, `cl`.
- **Centroid** is the center of the ellipsoid, placed at the midpoint of
  each range. For our species this is bio_1 = 23.5 and bio_12 = 1750.
- **Covariance matrix** describes the shape and orientation of the
  ellipsoid. The diagonal values are the variances along each
  environmental axis. The off-diagonal values are the covariances
  between variables. We have not set any yet, so they are zero and the
  axes of the ellipsoid are aligned with the axes of the plot.
- **Covariance limits** are the lowest and highest covariance that can
  be set for each pair of variables.
- **Ellipsoid semi-axis lengths** are the half-lengths of the ellipsoid
  along each of its axes, in the units of the variables. The first one
  (758.7) runs along bio_12 and the second one (3.54) runs along bio_1,
  because the precipitation range is much wider in absolute terms than
  the temperature range.
- **Ellipsoid axis endpoints** are the coordinates where each axis ends.
  They are the centroid plus and minus the semi-axis length.
- **Ellipsoid volume** is a single number that summarizes how much
  environmental space the niche occupies. It is useful for comparing
  niche breadth across species.

All these values are stored in the object and can be accessed by name,
for example `ell$centroid` or `ell$volume`.

  

### Effect of the confidence level

The argument `cl` sets how far from the centroid the boundary of the
ellipsoid is placed. A higher value gives a larger ellipsoid for the
same ranges. The default is `cl = 0.95`. In the example above we used
`cl = 0.99`, and below we build the same niche with the default to
compare them.

``` r

# The same niche with the default confidence level
ell_95 <- build_ellipsoid(ranges = ref_ranges, cl = 0.95, verbose = FALSE)

# Chi-square cutoff of each ellipsoid
ell$chi2_cutoff
#> [1] 9.21034
ell_95$chi2_cutoff
#> [1] 5.991465
```

  

Let’s plot the two ellipsoids together with the ranges we defined, shown
as a dotted rectangle. The ellipsoids are plotted with
[`plot_ellipsoid()`](https://castanedam.github.io/nicheR/reference/plot_ellipsoid.md)
and
[`add_ellipsoid()`](https://castanedam.github.io/nicheR/reference/add_ellipsoid.md),
which we will see in more detail in the next section.

``` r

mars <- c(4, 4, 2, 1)
par(mar = mars)  # adjust margins for better visualization

# Ellipsoid with cl = 0.99
plot_ellipsoid(ell, lwd = 2,
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)",
               main = "Effect of the Confidence Level")

# Ellipsoid with cl = 0.95
add_ellipsoid(ell_95, lwd = 2, lty = 2, col_ell = "#0004d5")

# The ranges
rect(xleft = ref_ranges$bio_1[1], ybottom = ref_ranges$bio_12[1],
     xright = ref_ranges$bio_1[2], ytop = ref_ranges$bio_12[2],
     lty = 3, border = "gray40")

legend("topright", legend = c("cl = 0.99", "cl = 0.95", "Ranges"),
       col = c("#000000", "#0004d5", "gray40"), lty = c(1, 2, 3),
       lwd = c(2, 2, 1), bty = "n", cex = 0.8)
```

![](creating_ellipsoid_based_niches_files/figure-html/cl_plot-1.png)

  

With `cl = 0.99` the ellipsoid reaches the limits of the ranges. With
`cl = 0.95` it is smaller and stays inside them. We will keep using
`cl = 0.99`, so the niche covers the ranges we defined. For more details
on what the confidence level means, see [The niche as an
ellipsoid](https://castanedam.github.io/nicheR/articles/concepts.html#the-niche-as-an-ellipsoid).

  

## Visualizing an ellipsoid

The ellipsoid can be quickly visualized using
[`plot_ellipsoid()`](https://castanedam.github.io/nicheR/reference/plot_ellipsoid.md).
On its own, this shows the ellipsoid boundary in the selected pair of
dimensions.

``` r

par(mar = mars)

plot_ellipsoid(ell)
```

![](creating_ellipsoid_based_niches_files/figure-html/plot_basic-1.png)

  

Overlaying background environmental data places the ellipsoid in the
context of what is actually available in the study region. This helps
evaluate whether the defined niche is ecologically realistic and how
much of the available environmental space the species may be predicted
to occupy.

``` r

par(mar = mars)

plot_ellipsoid(ell, background = bios_df, dim = c(1, 2))
```

![](creating_ellipsoid_based_niches_files/figure-html/plot_bg-1.png)

  

The appearance of both the background points and the ellipsoid boundary
can be adjusted using familiar base R graphical parameters: point style
and size for the background are controlled via `pch`, `cex_bg`, and
`col_bg`, while the ellipsoid line style and color are set with `lty`,
`lwd`, and `col_ell`. The axis limits of the plot can be fixed using the
`fixed_lims` argument (when background data are plotted), and the number
of background points rendered can be reduced with `bg_sample` to improve
plotting speed when working with dense environmental data.

The
[`add_data()`](https://castanedam.github.io/nicheR/reference/add_data.md)
function can be used to overlay additional information onto the plot,
such as the ellipsoid centroid, species data points, or a second set of
background points. In the example below we add the centroid of the
ellipsoid as a reference point.

``` r

par(mar = mars)

plot_ellipsoid(ell, background = bios_df, dim = c(1, 2), bg_sample = 5000,
               pch = ".", cex_bg = 1.5, col_bg = "gray50", lwd = 2,
               fixed_lims = list(xlim = c(5, 32), ylim = c(200, 7500)),
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)")

add_data(as.data.frame(t(ell$centroid)),
         x = "bio_1", y = "bio_12",
         pts_col = "red", cex = 1, pch = 18)
```

![](creating_ellipsoid_based_niches_files/figure-html/plot_styled-1.png)

  

## Modifying an ellipsoid

Once an ellipsoid is built, its shape and its position can be changed
without building it again.

  

### Adjusting the covariance

An important property of an ellipsoidal niche is covariance between
environmental variables. Covariance captures the idea that a species may
not independently tolerate the full range of each variable; instead, its
tolerance along one axis may depend on conditions along another. For
example, a species might tolerate high temperatures only when
precipitation is low, creating a negative covariance between temperature
and precipitation.

When an ellipsoid is first created with
[`build_ellipsoid()`](https://castanedam.github.io/nicheR/reference/build_ellipsoid.md),
all covariances are set to zero. Each ellipsoid object contains a
`cov_limits` element that reports the minimum and maximum covariance
values that are valid for that ellipsoid given its shape and size.

``` r

# Inspect the allowable covariance range
ell$cov_limits
#>                    min      max
#> bio_1-bio_12 -291.6667 291.6667
```

  

The
[`update_ellipsoid_covariance()`](https://castanedam.github.io/nicheR/reference/update_ellipsoid_covariance.md)
function applies a new covariance value to an existing ellipsoid. All
properties of the object (covariance matrix, ellipsoid boundary, volume)
are recalculated to reflect the updated shape. Applying a covariance
value introduces a tilt in the ellipsoid, reflecting the correlation
between the two variables.

``` r

# Apply a negative covariance between bio_1 and bio_12
ref_ellipse <- update_ellipsoid_covariance(ell, c("bio_1-bio_12" = -100))
#> Starting: updating covariance values...
#> Step: computing ellipsoid metrics...
#> Done: updated ellipsoidal niche metrics

ref_ellipse
#> nicheR Ellipsoid Object
#> -----------------------
#> Dimensions:        2D
#> Chi-square cutoff: 9.21
#> Centroid (mu):     23.5, 1750
#> 
#> Covariance matrix:
#>           bio_1 bio_12
#> bio_1     1.361   -100
#> bio_12 -100.000  62500
#> 
#> Covariance Limits:
#>                   min     max
#> bio_1-bio_12 -291.667 291.667
#> 
#> Ellipsoid semi-axis lengths:
#>   758.715, 3.326
#> 
#> Ellipsoid axis endpoints:
#>  Axis 1:
#>           bio_1   bio_12
#> vertex_a 24.714  991.286
#> vertex_b 22.286 2508.714
#> 
#>  Axis 2:
#>           bio_1   bio_12
#> vertex_a 26.826 1750.005
#> vertex_b 20.174 1749.995
#> 
#> Ellipsoid volume:  7927.882
```

  

This is the reference niche used in the other vignettes. It is included
in the package and can be loaded with
`data("ref_ellipse", package = "nicheR")`.

Attempting to set a covariance value outside the allowable range returns
an error, so an invalid ellipsoid is never produced.

``` r

ell_fail <- update_ellipsoid_covariance(ell, c("bio_1-bio_12" = 10000))
#> Starting: updating covariance values...
#> Error in `update_covariance()`:
#> ! Provided covariance values result in a non-positive definite matrix.
```

  

We can use
[`add_ellipsoid()`](https://castanedam.github.io/nicheR/reference/add_ellipsoid.md)
to overlay the updated ellipsoid on the same plot as the original,
allowing a direct visual comparison of the two shapes. The updated
ellipsoid (green) shows a clear tilt relative to the original (purple),
reflecting the introduced covariance.

``` r

par(mar = mars)

plot_ellipsoid(ell, background = bios_df, dim = c(1, 2), bg_sample = 5000,
               pch = ".", cex_bg = 1.5, col_bg = "gray50", lwd = 3,
               col_ell = "purple", lty = 6,
               fixed_lims = list(xlim = c(15, 30), ylim = c(300, 3500)),
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)")

add_ellipsoid(ref_ellipse, lwd = 3, col_ell = "forestgreen", lty = 6)

add_data(as.data.frame(t(ref_ellipse$centroid)),
         x = "bio_1", y = "bio_12",
         pts_col = "forestgreen", cex = 1.5, pch = 18)
```

![](creating_ellipsoid_based_niches_files/figure-html/plot_cov-1.png)

  

### Moving the centroid

The
[`update_ellipsoid_centroid()`](https://castanedam.github.io/nicheR/reference/update_ellipsoid_centroid.md)
function moves an ellipsoid to a new position. The new centroid is given
as a named vector with one value per variable. The size, shape, and
orientation of the ellipsoid stay the same, and the ranges stored in the
object are shifted by the same amount.

``` r

# Move the niche toward warmer and wetter conditions
ell_moved <- update_ellipsoid_centroid(ref_ellipse,
                                       new_centroid = c(bio_1 = 25,
                                                        bio_12 = 2200))

# Centroid and ranges after moving the niche
ell_moved$centroid
#>  bio_1 bio_12 
#>     25   2200
ell_moved$ranges
#>     bio_1 bio_12
#> min  21.5   1450
#> max  28.5   2950
```

  

Let’s plot the niche before (green) and after (orange) moving it.

``` r

par(mar = mars)

plot_ellipsoid(ref_ellipse, background = bios_df, dim = c(1, 2),
               bg_sample = 5000, pch = ".", cex_bg = 1.5, col_bg = "gray50",
               lwd = 3, col_ell = "forestgreen", lty = 6,
               fixed_lims = list(xlim = c(15, 30), ylim = c(300, 3500)),
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)")

add_data(as.data.frame(t(ref_ellipse$centroid)),
         x = "bio_1", y = "bio_12",
         pts_col = "forestgreen", cex = 1.5, pch = 18)

add_ellipsoid(ell_moved, lwd = 3, col_ell = "orange", lty = 6)

add_data(as.data.frame(t(ell_moved$centroid)),
         x = "bio_1", y = "bio_12",
         pts_col = "orange", cex = 1.5, pch = 18)
```

![](creating_ellipsoid_based_niches_files/figure-html/plot_centroid-1.png)

  

## Comparing multiple species niches

To illustrate how different niches can be represented and compared, we
will build three additional species and add them to the same
environmental space. This demonstrates both the range of niche shapes
that can be parameterized and the use of
[`add_ellipsoid()`](https://castanedam.github.io/nicheR/reference/add_ellipsoid.md)
for visual comparison.

``` r

# Species 1: warm conditions and a wide range of precipitation
ranges_1 <- data.frame(bio_1 = c(20, 32),
                       bio_12 = c(750, 4000))
sp_1 <- build_ellipsoid(ranges = ranges_1, cl = 0.99, verbose = FALSE)
sp_1 <- update_ellipsoid_covariance(sp_1, c("bio_1-bio_12" = 750),
                                    verbose = FALSE)

# Species 2: cooler and wetter conditions
ranges_2 <- data.frame(bio_1 = c(12, 24),
                       bio_12 = c(1400, 4500))
sp_2 <- build_ellipsoid(ranges = ranges_2, cl = 0.99, verbose = FALSE)
sp_2 <- update_ellipsoid_covariance(sp_2, c("bio_1-bio_12" = 500),
                                    verbose = FALSE)

# Species 3: warm and dry conditions
ranges_3 <- data.frame(bio_1 = c(18, 30),
                       bio_12 = c(200, 1100))
sp_3 <- build_ellipsoid(ranges = ranges_3, cl = 0.99, verbose = FALSE)
sp_3 <- update_ellipsoid_covariance(sp_3, c("bio_1-bio_12" = 120),
                                    verbose = FALSE)
```

  

Let’s plot the three species together to see how they appear in the
available environmental space.

``` r

par(mar = mars)

plot_ellipsoid(sp_1, background = bios_df, dim = c(1, 2), bg_sample = 5000,
               pch = ".", cex_bg = 1.5, col_bg = "gray50", lwd = 3,
               col_ell = "forestgreen", lty = 6,
               fixed_lims = list(xlim = c(6, 32), ylim = c(200, 5000)),
               xlab = "Bio1 (Mean Annual Temperature)",
               ylab = "Bio12 (Annual Precipitation)")

add_data(as.data.frame(t(sp_1$centroid)),
         x = "bio_1", y = "bio_12",
         pts_col = "forestgreen", cex = 2, pch = 18)

add_ellipsoid(sp_2, lwd = 3, col_ell = "brown", lty = 6)

add_data(as.data.frame(t(sp_2$centroid)),
         x = "bio_1", y = "bio_12",
         pts_col = "brown", cex = 2, pch = 18)

add_ellipsoid(sp_3, lwd = 3, col_ell = "orange", lty = 6)

add_data(as.data.frame(t(sp_3$centroid)),
         x = "bio_1", y = "bio_12",
         pts_col = "orange", cex = 2, pch = 18)
```

![](creating_ellipsoid_based_niches_files/figure-html/plot_species-1.png)

  

Species 1 (green) occupies a broad warm-climate niche with wide
precipitation tolerance, avoiding only the warmest and driest conditions
due to the covariance between those variables. Species 2 (brown) is
shifted toward cooler, wetter environments with a similar covariance
structure, but its niche falls in a region that is less represented in
our background data, meaning that despite a similar niche volume, this
species is more limited within the actual environment of our study
region.

Species 3 (orange) has a very different ecological character. While the
first two species follow a broadly wet-warm axis, this species is
specialized toward the warm, dry corner of the environmental space. Its
thermal tolerances are still relatively wide, but its niche volume is
smaller and its covariance is much lower than in the other two species
(showing as a less extreme tilt).

These three niches are included in the package as `example_sp_1`,
`example_sp_2`, and `example_sp_3`.

  

## Save and import

To facilitate saving `nicheR` objects between sessions, this package
provides the
[`save_nicheR()`](https://castanedam.github.io/nicheR/reference/save_nicheR.md)
and
[`read_nicheR()`](https://castanedam.github.io/nicheR/reference/read_nicheR.md)
functions. These work with any `nicheR_ellipsoid` object and allow
previously defined niches to be saved and reloaded without repeating the
parameterization workflow. The object is saved as an RDS file, and the
extension `.rds` is added to the file name if it is missing.

``` r

# file name (in a temporary directory for demonstration purposes)
temp_file <- file.path(tempdir(), "ref_ellipse.rds")

# Save the ellipsoid object to a local directory
save_nicheR(ref_ellipse, file = temp_file, overwrite = TRUE)

# Import the ellipsoid object from a local directory
ref_imported <- read_nicheR(temp_file)

# The imported niche is the same as the one we saved
all.equal(ref_ellipse, ref_imported)
#> [1] TRUE
```

  

## Working in more than 2 dimensions

All examples so far have defined niches in two-dimensional environmental
space. However, `nicheR` supports ellipsoid niches in any number of
dimensions. The workflow is the same, with the only addition being more
variables included in the ranges. Here we add bio_15, precipitation
seasonality, as an additional dimension.

``` r

# Define ranges across three environmental variables
ranges_4 <- data.frame(bio_1 = c(22, 32),
                       bio_12 = c(800, 4200),
                       bio_15 = c(45, 115))

sp_4 <- build_ellipsoid(ranges = ranges_4, cl = 0.99)
#> Starting: building ellipsoidal niche from ranges...
#> Step: computing covariance matrix...
#> Step: computing additional ellipsoidal niche metrics...
#> Done: created ellipsoidal niche.
```

  

With three variables, the `cov_limits` element now reports allowable
covariance ranges for each of the three variable pairs. The number of
covariance parameters grows with the number of dimensions, so it is
important to review these limits before making adjustments.

``` r

sp_4$cov_limits
#>                        min     max
#> bio_1-bio_12   -472.222222  935.00
#> bio_1-bio_15     -9.722222   19.25
#> bio_12-bio_15 -3305.555555 6545.00
```

  

Multiple covariances can be updated simultaneously using
[`update_ellipsoid_covariance()`](https://castanedam.github.io/nicheR/reference/update_ellipsoid_covariance.md).
Here we introduce a positive covariance between bio_1 and bio_12, no
covariance between bio_1 and bio_15, and a negative covariance between
bio_12 and bio_15.

``` r

sp_4 <- update_ellipsoid_covariance(sp_4, c("bio_1-bio_12" = 200,
                                            "bio_1-bio_15" = 0,
                                            "bio_12-bio_15" = -5000))
#> Starting: updating covariance values...
#> Step: computing ellipsoid metrics...
#> Done: updated ellipsoidal niche metrics
```

  

A multidimensional ellipsoid can’t be shown in a single flat plot, so we
look at it two variables at a time. A two-dimensional projection can be
plotted with
[`plot_ellipsoid()`](https://castanedam.github.io/nicheR/reference/plot_ellipsoid.md)
by specifying the pair of variables in the `dim` argument.

``` r

par(mar = mars)

# Annual precipitation and precipitation seasonality
plot_ellipsoid(sp_4, background = bios_df, dim = c(2, 3), bg_sample = 5000,
               pch = ".", cex_bg = 1.5, col_bg = "gray50", lwd = 3,
               col_ell = "blue", lty = 6,
               fixed_lims = list(xlim = c(200, 5000), ylim = c(20, 120)),
               xlab = "Bio12 (Annual Precipitation)",
               ylab = "Bio15 (Precipitation Seasonality)")
```

![](creating_ellipsoid_based_niches_files/figure-html/plot_3d-1.png)

  

Alternatively,
[`plot_ellipsoid_pairs()`](https://castanedam.github.io/nicheR/reference/plot_ellipsoid_pairs.md)
produces all pairwise projections at once. This function offers fewer
customization options than
[`plot_ellipsoid()`](https://castanedam.github.io/nicheR/reference/plot_ellipsoid.md)
([`add_data()`](https://castanedam.github.io/nicheR/reference/add_data.md)
and
[`add_ellipsoid()`](https://castanedam.github.io/nicheR/reference/add_ellipsoid.md)
don’t work with it) and is intended primarily for quick exploratory
visualization.

``` r

plot_ellipsoid_pairs(sp_4, background = bios_df, pch = ".", cex_bg = 1.5,
                     col_bg = "gray50", lwd = 3, lty = 6, col_ell = "blue")
```

![](creating_ellipsoid_based_niches_files/figure-html/plot_pairs-1.png)

  

This three-dimensional species shares the wide thermal and precipitation
tolerances of Species 1, including an avoidance of the warmest and
driest environments. The addition of bio_15 characterizes the species in
terms of precipitation seasonality: the strong negative covariance
between bio_12 and bio_15 means the species tolerates less seasonal
precipitation regimes only where total precipitation is high, but
depends on strongly seasonal rainfall where precipitation is comparably
lower. This niche is included in the package as `example_sp_4`.

Ellipsoids with three variables can also be explored in an interactive
3D plot with
[`plot_ellipsoid_3d()`](https://castanedam.github.io/nicheR/reference/plot_ellipsoid_3d.md).
This function needs the package `rgl`, and the plot opens in a separate
viewer, so we only show the code here.

``` r

# Interactive 3D plot of the ellipsoid with the background
plot_ellipsoid_3d(sp_4, background = bios_df, bg_sample = 5000)
```

  

``` r

# Reset plotting parameters
par(original_par)
```

  

This concludes the basics for defining ellipsoid-based tolerances for
species in E-space. To learn how to make predictions from these
ellipsoid niches and visualize them in geographic space (G-space), see
the next vignette: [2. Make a
prediction](https://castanedam.github.io/nicheR/articles/predict.html).
