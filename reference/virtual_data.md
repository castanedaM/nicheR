# Generate data based on a ellipsoidal niche

Simulates `n` random points from a multivariate normal distribution
defined by the centroid and covariance matrix of a `nicheR_ellipsoid`
object.

## Usage

``` r
virtual_data(object, n = 100, truncate = FALSE, sampling = "centroid",
             seed = NULL)
```

## Arguments

- object:

  A `nicheR_ellipsoid` object containing at least `centroid` and
  `cov_matrix`.

- n:

  Integer. The number of virtual points to generate. Default = 100.

- truncate:

  Logical. If `TRUE`, points are constrained within the confidence limit
  (`cl`) defined in the object.

- sampling:

  Character. The distribution pattern of points. `"centroid"` (default)
  creates a concentration near the centroid. `"edge"` creates higher
  density towards the edges. `"uniform"` distributes points evenly
  throughout the ellipsoid volume. Note: `"edge"` and `"uniform"`
  require `truncate = TRUE`.

- seed:

  Integer or `NULL`. Random seed. With `NULL` (default), every run gives
  different results. Set a number to get the same results again.

## Value

A matrix with `n` rows and columns corresponding to the environmental
variables (dimensions) of the input `object`.

## Details

When `truncate = FALSE`, the function generates points from a standard
multivariate normal distribution defined by the ellipsoid's centroid and
covariance matrix, without any constraints on their location. The
function uses eigen-decomposition to transform standard normal variables
into the coordinate system defined by the ellipsoid's covariance
structure.

When `truncate = TRUE`, every point falls inside the ellipsoid, that is,
where the squared Mahalanobis distance \\Md \le\\ `chi2_cutoff`. How the
points are distributed inside it depends on the `sampling` argument:

- `"centroid"`: Points follow the multivariate normal density
  (\\\exp(-0.5 \times Md)\\) truncated at the ellipsoid boundary, which
  clusters them near the centroid. They are drawn from the normal
  distribution itself, and the draws that fall outside are discarded.

- `"edge"`: Points follow the complement of the normal density (\\1 -
  \exp(-0.5 \times Md)\\), which pushes them toward the edges.
  Candidates are drawn uniformly inside the ellipsoid and each one is
  kept with a probability proportional to that weight.

- `"uniform"`: All locations within the ellipsoid are equally likely,
  resulting in a uniform distribution through its volume.

For `"edge"` and `"uniform"`, candidates are drawn uniformly within a
bounding box around the ellipsoid, the centroid plus and minus
\\\sqrt{diag(\Sigma) \times}\\ `chi2_cutoff`, and those outside the
ellipsoid are removed.

## Examples

``` r
# Loading data
## Reference niche
data("ref_ellipse", package = "nicheR")

# Generate virtual data from the reference niche
vdata_centroid <- virtual_data(ref_ellipse, n = 100, sampling = "centroid")
vdata_edge <- virtual_data(ref_ellipse, n = 100,
                           sampling = "edge", truncate = TRUE)

# Check a sample of the generated data
head(vdata_centroid)
#>         bio_1   bio_12
#> [1,] 22.19251 2289.688
#> [2,] 23.73222 1927.429
#> [3,] 23.33924 1941.746
#> [4,] 22.27891 1672.945
#> [5,] 22.73030 2003.000
#> [6,] 24.24802 1520.238
head(vdata_edge)
#>         bio_1   bio_12
#> [1,] 20.60516 2198.483
#> [2,] 25.21810 2035.450
#> [3,] 22.76831 1505.183
#> [4,] 25.43340 1895.187
#> [5,] 20.11595 1896.475
#> [6,] 25.73078 1255.533
```
