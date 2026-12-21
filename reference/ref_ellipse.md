# Reference ellipse for examples

A pre-calculated `nicheR_ellipsoid` object representing a hypothetical
species niche based on Annual Mean Temperature (bio_1) and Annual
Precipitation (bio_12). It is the example niche used across the
vignettes and help pages.

## Usage

``` r
ref_ellipse
```

## Format

An object of class `nicheR_ellipsoid` (which is a `list`) with 15
elements:

- ranges:

  Matrix. The minimum and maximum of each variable used to build the
  niche.

- dimensions:

  Integer. Number of dimensions (2).

- var_names:

  Character vector. Names of variables (`"bio_1"`, `"bio_12"`).

- centroid:

  Named numeric vector. The center of the niche (\\\mu\\).

- cov_matrix:

  Matrix. The \\2 \times 2\\ covariance matrix (\\\Sigma\\).

- Sigma_inv:

  Matrix. The precision matrix (inverse covariance).

- chol_Sigma:

  Matrix. Cholesky decomposition of the covariance.

- eigen:

  List. Eigenvectors and eigenvalues of the covariance.

- cl:

  Numeric. Confidence level used, 0.99.

- chi2_cutoff:

  Numeric. The chi-square quantile for the given `cl`.

- semi_axes_lengths:

  Numeric vector. Radii of the ellipsoid axes.

- axes_coordinates:

  List. Vertices (endpoints) for each ellipsoid axis.

- volume:

  Numeric. The hyper-volume of the ellipsoid.

- cov_limits:

  Data frame. Minimum and maximum covariance allowed for each pair of
  variables.

- cov_limits_remaining:

  Data frame. Covariance limits still available after the covariance was
  updated.

## Details

This object was generated using
[`build_ellipsoid`](https://castanedam.github.io/nicheR/reference/build_ellipsoid.md)
with `cl = 0.99` instead of the default 0.95, so its boundary reaches
the ranges it was built from. The ranges were 20 to 27 for Annual Mean
Temperature and 1000 to 2500 for Annual Precipitation, which places the
centroid at (23.5, 1750). A covariance of -100 between the two variables
was then set with
[`update_ellipsoid_covariance`](https://castanedam.github.io/nicheR/reference/update_ellipsoid_covariance.md).
It also serves as the template for community simulation functions like
[`conserved_ellipses`](https://castanedam.github.io/nicheR/reference/conserved_ellipses.md).

## Examples

``` r
data(ref_ellipse)
print(ref_ellipse)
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
#> 

# Access the volume
ref_ellipse$volume
#> [1] 7927.882
```
