# Move the centroid of an ellipsoidal niche

Translates a \`nicheR_ellipsoid\` through environmental space, leaving
its shape, size, and orientation unchanged.

## Usage

``` r
update_ellipsoid_centroid(ell, new_centroid, verbose = FALSE)
```

## Arguments

- ell:

  A \`nicheR_ellipsoid\` object, as returned by \[build_ellipsoid()\].

- new_centroid:

  A named numeric vector giving the new centroid position. Names must
  include every entry of \`ell\$var_names\`; extra names are ignored and
  the order does not matter.

- verbose:

  Logical. If \`TRUE\`, prints progress messages. Default is \`FALSE\`.

## Value

A \`nicheR_ellipsoid\` object with \`centroid\` and \`ranges\` shifted
by the difference between \`new_centroid\` and the original centroid.
All other components are unchanged.

## Details

The covariance matrix is not touched, so the semi-axis lengths, the
niche volume, and the chi-square cutoff are identical before and after.
Only the position changes. The ranges are shifted by the same amount as
the centroid, so they continue to describe the extent of the ellipsoid
rather than the extent it was originally built from.

Use this to ask what a species with the same tolerance breadth would
look like centered on different conditions, for example a congener
occupying a cooler part of the same environmental space. To change the
breadth or the orientation instead, rebuild with \[build_ellipsoid()\]
or rotate with \[update_ellipsoid_covariance()\].

Nothing prevents moving a centroid outside the range of the available
environmental data. The resulting ellipsoid is valid, but predicting it
onto that data may return little or no suitable area.

## See also

\[build_ellipsoid()\], \[update_ellipsoid_covariance()\]

## Examples

``` r
range_df <- data.frame(bio_1 = c(22, 28),
                       bio_12 = c(1000, 3500))
ell <- build_ellipsoid(ranges = range_df)
#> Starting: building ellipsoidal niche from ranges...
#> Step: computing covariance matrix...
#> Step: computing additional ellipsoidal niche metrics...
#> Done: created ellipsoidal niche.
ell$centroid
#>  bio_1 bio_12 
#>     25   2250 
ell$ranges
#>      bio_1 bio_12
#> [1,]    22   1000
#> [2,]    28   3500
rownames(ell$ranges) <- c("min", "max")

# Same niche breadth, shifted to cooler and wetter conditions
ell_shifted <- update_ellipsoid_centroid(
  ell,
  new_centroid = c(bio_1 = 19, bio_12 = 2800)
)

ell_shifted$centroid
#>  bio_1 bio_12 
#>     19   2800 
ell_shifted$ranges
#>     bio_1 bio_12
#> min    16   1550
#> max    22   4050

# The shape is untouched
identical(ell$cov_matrix, ell_shifted$cov_matrix)
#> [1] TRUE

# Both niches in the same environmental space
ma_bios <- terra::rast(
  system.file("extdata/ma_bios.tif", package = "nicheR"))
back_df <- as.data.frame(ma_bios[[c("bio_1", "bio_12")]])

plot_ellipsoid(object = ell, background = back_df)
add_ellipsoid(object = ell_shifted, col = "red")

```
