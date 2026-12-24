# Concepts behind nicheR

## Summary

- [Environmental space and geographic
  space](#environmental-space-and-geographic-space)
- [Virtual, tabular, and spatial
  modes](#virtual-tabular-and-spatial-modes)
- [The niche as an ellipsoid](#the-niche-as-an-ellipsoid)
- [Mahalanobis distance and
  suitability](#mahalanobis-distance-and-suitability)
  - [Mahalanobis distance](#mahalanobis-distance)
  - [From distance to suitability](#from-distance-to-suitability)
  - [The boundary and truncation](#the-boundary-and-truncation)
- [Sampling bias](#sampling-bias)
- [Generating data](#generating-data)
  - [Virtual mode](#virtual-mode)
  - [Tabular and spatial modes](#tabular-and-spatial-modes)
  - [Centroid, edge, and uniform](#centroid-edge-and-uniform)
  - [The two methods give the same
    weights](#the-two-methods-give-the-same-weights)
  - [Cells outside the niche](#cells-outside-the-niche)
- [References](#references)

------------------------------------------------------------------------

This vignette explains the ideas behind the functions in `nicheR`, in
the order of the workflow shown in the [Main
guide](https://castanedam.github.io/nicheR/index.html). The figures use
the example data included in `nicheR`: a reference niche defined by two
environmental variables (bio1: Mean Annual Temperature and bio12: Annual
Precipitation) and background environmental data for part of the
Americas.

  

## Environmental space and geographic space

A key distinction in ecological niche modeling is between environmental
space (E-space; Qiao et al., 2016) and geographic space (G-space).
E-space is the space defined by environmental variables, such as
temperature and precipitation. Each axis is one variable and each point
is one combination of environmental conditions. G-space is the familiar
map, where each point is a location.

The two spaces are connected, and the connection is known as
Hutchinson’s duality (Colwell & Rangel, 2009). It works differently in
each direction:

- **From G-space to E-space it is one to one.** A location has one set
  of environmental conditions, so each cell of a map is exactly one
  point in E-space.
- **From E-space to G-space it is one to many.** The same conditions can
  be found in many locations, or in none.

The figure below shows both directions for the example region.

![](concepts_files/figure-html/spaces-1.png)

  

The orange arrow starts at one cell of the map and ends at the only
point in E-space with the conditions of that cell. The blue arrows start
at one point in E-space, about 25 °C and 1,500 mm, and end at the 6
cells of the map that have almost those conditions.

Because of this connection, a niche defined in E-space can be projected
onto a map to show which locations fall within the tolerances of the
species. In `nicheR`, a niche is always defined in E-space. In the
figure, the ellipse is the reference niche and the green cells are the
locations with conditions inside it.

  

## Virtual, tabular, and spatial modes

The example above uses environmental layers for a real region, but a
niche does not need them. The input data set the mode, and the mode
determines which outputs are available at each step.

| Mode | Input | Prediction | Bias | Data points |
|----|----|----|----|----|
| Virtual | Variable names and ranges | Skipped | Not available | [`virtual_data()`](https://castanedam.github.io/nicheR/reference/virtual_data.md) |
| Tabular | A table of environmental conditions | A table | Not available | [`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md) |
| Spatial | Raster layers | A raster, shown as a map | [`prepare_bias()`](https://castanedam.github.io/nicheR/reference/prepare_bias.md), [`apply_bias()`](https://castanedam.github.io/nicheR/reference/apply_bias.md) | [`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md), [`sample_biased_data()`](https://castanedam.github.io/nicheR/reference/sample_biased_data.md) |

**Virtual mode** needs no environmental data and works in E-space only.
The variables are defined by the user, so a niche can be built for any
set of variables by giving each one a name and a range. There is no
background and no map, so the prediction step is skipped. Data points
are drawn directly from the ellipsoid. This mode suits theoretical
questions, where the conditions available in a real region should play
no part.

**Tabular mode** starts from a table with one column per variable and
one row per site. The rows are the background, that is, the conditions
that exist. The niche is predicted onto the table and data points are
drawn from its rows. If the table has `x` and `y` columns they are kept
as coordinates, but nothing is mapped.

**Spatial mode** starts from raster layers and works in E-space and
G-space. Everything in tabular mode is available, plus maps and sampling
bias, which needs raster layers of its own.

The sections on the niche apply to the three modes in the same way. The
sections on predictions, bias, and sampled data need background data, so
they apply to tabular or spatial mode.

  

## The niche as an ellipsoid

`nicheR` follows Hutchinson (1957), who described the niche as an
n-dimensional hypervolume in which each axis is a condition the species
requires. The package represents that volume as an ellipsoid in E-space
(Qiao et al., 2016). An ellipsoid is consistent with performance being
highest near a central set of conditions and declining toward the
margins (Soberón & Peterson, 2020).

The ellipsoid is a fundamental niche: everything inside it is considered
part of the niche. Some of those conditions might not exist in the
region of interest. In the figure above, the gray points cover only part
of the ellipse.

An ellipsoid is described by three things:

1.  The **centroid** ($`\boldsymbol{\mu}`$) is the center of the niche,
    where conditions are the most favorable.
2.  The **covariance matrix** ($`\boldsymbol{\Sigma}`$) sets how wide
    the niche is along each variable and whether the variables are
    related. A covariance different from zero rotates the ellipsoid. For
    example, a species might tolerate high temperatures only when
    precipitation is also high.
3.  The **confidence level** (`cl`) sets where the boundary falls. The
    default is 0.95, and the reference niche uses 0.99.

[`build_ellipsoid()`](https://castanedam.github.io/nicheR/reference/build_ellipsoid.md)
creates an ellipsoid from a range for each variable. It places the
centroid at the midpoint of each range and sets each standard deviation
to one sixth of the range, so the range spans three standard deviations
on either side of the centroid. The reference niche was built from a
temperature range of 20 to 27 and a precipitation range of 1000 to 2500,
so its centroid is at 23.5 and 1750.

Note that the ranges set the location and scale of the niche, and the
confidence level sets where its boundary falls. With two variables and
no covariance, the boundary reaches 2.45 standard deviations from the
centroid along each axis at `cl = 0.95` and 3.03 at `cl = 0.99`. Only
the second coincides with the supplied ranges.

> The [Build
> ellipsoid](https://castanedam.github.io/nicheR/articles/creating_ellipsoid_based_niches.html)
> vignette shows how to build an ellipsoid, change its covariance, and
> compare several niches.

  

## Mahalanobis distance and suitability

[`predict()`](https://castanedam.github.io/nicheR/reference/predict.md)
calculates two values for every set of environmental conditions: a
Mahalanobis distance and a suitability. These two quantities are
mathematically connected, and understanding that connection helps to
interpret what the model is telling you.

  

### Mahalanobis distance

Every prediction starts with the **Mahalanobis distance** ($`D^2`$),
which measures how far any environmental point $`\mathbf{x}`$ is from
the niche centroid $`\boldsymbol{\mu}`$:

``` math
D^2(\mathbf{x}) = (\mathbf{x} - \boldsymbol{\mu})^{\top} \boldsymbol{\Sigma}^{-1} (\mathbf{x} - \boldsymbol{\mu})
```

where $`\boldsymbol{\Sigma}^{-1}`$ is the inverse of the covariance
matrix. In simpler terms, $`D^2`$ measures how far a set of conditions
is from the centroid in standard deviations, accounting for differences
in variable scale and for correlations among variables (Farber & Kadmon,
2003). Unlike Euclidean distance, it stretches and rotates with the
shape of the niche.

A smaller $`D^2`$ means environmental conditions are similar to those at
the niche center. A larger $`D^2`$ means they are increasingly
different. $`D^2`$ is not bounded between 0 and 1: it is a distance, not
a probability.

  

### From distance to suitability

`nicheR` converts $`D^2`$ to **suitability** using the multivariate
normal (MVN) kernel:

``` math
S(\mathbf{x}) = \exp\!\left(-\frac{1}{2} D^2(\mathbf{x})\right)
```

This transformation is not arbitrary. The exponent in the MVN
probability density function is exactly $`-\frac{1}{2} D^2`$, so
suitability is the MVN density defined by $`\boldsymbol{\mu}`$ and
$`\boldsymbol{\Sigma}`$, rescaled so that it equals one at the centroid.
In other words, we are treating the niche as a multivariate Gaussian
centered at $`\boldsymbol{\mu}`$ with covariance
$`\boldsymbol{\Sigma}`$. Suitability declines toward the margins, so it
can be used directly as a sampling weight. Nuñez-Penichet et al. (2021)
used the same equation to obtain suitability from ellipsoid niches.

  

### The boundary and truncation

The connection to the MVN also determines the ellipsoid boundary. The
squared Mahalanobis distance of a multivariate normal variable follows a
**chi-square distribution** with $`n`$ degrees of freedom, where $`n`$
is the number of environmental variables (Etherington, 2019). The
ellipsoid is the set of points where $`D^2`$ equals $`c^2`$, the
chi-square quantile for $`n`$ variables at the confidence level `cl`.
This contour encloses a stated proportion of the niche’s probability
density.

``` r

# Reference niche included in nicheR
data("ref_ellipse", package = "nicheR")

# Chi-square quantile for the reference niche
qchisq(ref_ellipse$cl, df = ref_ellipse$dimensions)
#> [1] 9.21034

# The same value is stored in the niche
ref_ellipse$chi2_cutoff
#> [1] 9.21034
```

  

The boundary of the reference niche is at $`D^2 =`$ 9.21, where
suitability is 0.01. Suitability is small at the boundary, but it is not
zero.

Without truncation, every point receives a $`D^2`$ and a suitability,
including points far outside the ellipsoid. The truncated outputs apply
the boundary:

- `suitability_trunc`: $`S`$ inside the ellipsoid and 0 outside.
- `Mahalanobis_trunc`: $`D^2`$ inside the ellipsoid and `NA` outside.

The two treatments differ on purpose. Zero keeps the suitability layer
complete and usable as a weight that excludes unsuitable conditions.
`NA` marks distances outside the niche as undefined.

The figure below brings these ideas together. The top row shows the
E-space scatter colored by $`D^2`$ and the histogram of $`D^2`$ values
across the background. The bottom row shows the same for suitability.
The vertical dashed lines in the histograms mark chi-square quantiles at
three confidence levels, showing where the ellipsoid boundary falls for
each one.

![](concepts_files/figure-html/concept_figure-1.png)

  

The color gradients in the scatter plots are reversed between the two
metrics, reflecting their mathematical relationship. $`D^2`$ increases
as you move away from the centroid, so darker colors near the center
indicate lower distance. Suitability decreases with distance, so
brighter colors near the center indicate higher suitability.

The same three thresholds appear in both histograms, showing the
suitability value that matches each boundary. This makes it clear that
the choice of `cl` has a direct effect on what suitability value marks
the edge of the niche.

> The [Make a
> prediction](https://castanedam.github.io/nicheR/articles/predict.html)
> vignette shows how to obtain each of these outputs and how to plot
> them in E-space and G-space.

  

## Sampling bias

Real data carry biases that derive from sampling. Data accumulate near
roads, cities, and protected areas, and effort is uneven across a region
(Phillips et al., 2009). In `nicheR`, bias is a property of the
observation process and not of the species. The niche determines where a
species can occur, and the bias surface determines where it is likely to
be recorded.

[`prepare_bias()`](https://castanedam.github.io/nicheR/reference/prepare_bias.md)
builds this surface from any number of raster layers representing
drivers of sampling effort, such as nighttime lights or distance to
roads. Each layer is aligned to a common grid, rescaled to values
between 0 and 1, and given a direction. A `"direct"` effect keeps the
layer as it is, so high values increase the chance of a data point. An
`"inverse"` effect replaces it with $`1 - x`$, so high values decrease
it. The composite surface is the product of the layers, so a location
must score well on every driver to be sampled heavily.

Rescaling leaves at least one cell of each layer at exactly zero, which
removes that cell from the sampling pool. The `floor` argument avoids
this by raising every value below a chosen minimum to that minimum.

[`apply_bias()`](https://castanedam.github.io/nicheR/reference/apply_bias.md)
then turns a prediction into a sampling weight, as explained in
[Generating data](#generating-data), and multiplies it by the composite:

``` math
\text{biased weight} = \text{weight} \times \text{bias}
```

The result is a relative sampling weight and can no longer be read as
suitability.

> The [Working with
> bias](https://castanedam.github.io/nicheR/articles/bias.html) vignette
> shows how to prepare a bias surface and apply it to a prediction.

  

## Generating data

`nicheR` generates data points in a different way for each mode.

  

### Virtual mode

In virtual mode,
[`virtual_data()`](https://castanedam.github.io/nicheR/reference/virtual_data.md)
draws points directly from the ellipsoid, with no geography. Without
truncation, the points follow the multivariate normal defined by
$`\boldsymbol{\mu}`$ and $`\boldsymbol{\Sigma}`$, and some of them fall
outside the boundary. With truncation, they stay inside the ellipsoid
and the `sampling` argument sets how they are distributed. They
concentrate near the centroid with `"centroid"` or toward the edge with
`"edge"`, and they fill the ellipsoid evenly with `"uniform"`.

  

### Tabular and spatial modes

In tabular and spatial modes,
[`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md)
draws data points from a suitability or Mahalanobis prediction by
weighted sampling. Every cell gets a weight, and at each draw the chance
of choosing a cell is its weight divided by the sum of the weights of
all the cells available. By default the sampling is without replacement,
so a cell that was drawn is no longer available and has one data point
at most. With `replace = TRUE`, a cell can be drawn many times, and very
suitable cells can have several data points. Only the relative size of
the weights matters.

In spatial mode,
[`sample_biased_data()`](https://castanedam.github.io/nicheR/reference/sample_biased_data.md)
uses the values of a biased surface directly as weights, so the data
points are shaped jointly by the niche and the observation process. It
has no `sampling` or `method` argument. Those choices were made in
[`apply_bias()`](https://castanedam.github.io/nicheR/reference/apply_bias.md).

In all cases sampling is over the cells of the supplied surface, so
conditions that are common in the study area are more likely to be drawn
than equally suitable conditions that are rare (Jiménez & Soberón,
2022). In other words, `"uniform"` in
[`virtual_data()`](https://castanedam.github.io/nicheR/reference/virtual_data.md)
is even across the niche, and `"uniform"` in
[`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md)
is even across the cells.

  

### Centroid, edge, and uniform

In
[`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md)
and
[`apply_bias()`](https://castanedam.github.io/nicheR/reference/apply_bias.md),
the `sampling` argument sets where in the niche the weights are the
highest. The `method` argument states whether the layer holds
suitability or Mahalanobis distance.

| `sampling`   | Weight    |
|--------------|-----------|
| `"centroid"` | $`S`$     |
| `"edge"`     | $`1 - S`$ |
| `"uniform"`  | 1         |

Suitability is the highest at the centroid, so it is used as it is for
`"centroid"` and it is flipped as $`1 - S`$ for `"edge"`.

Centroid sampling reproduces the expectation that abundance is highest
near the center of the niche (Brown, 1984; Martínez-Meyer et al., 2013).
Empirical support for this pattern is mixed (Dallas et al., 2017), so
two other designs are provided. Edge sampling represents the opposite
case, in which data points concentrate near the limits of tolerance, as
can happen in populations at the margins of a range (Sexton et al.,
2009). Uniform sampling gives every cell the same weight and serves as
the reference for the other two.

  

### The two methods give the same weights

With `method = "mahalanobis"`, the distance is converted to suitability
before the weights are calculated, with the same equation used by
[`predict()`](https://castanedam.github.io/nicheR/reference/predict.md):
$`S = \exp(-\frac{1}{2} D^2)`$. The two layers describe the same niche
on different scales, so they give the same weights and answer the same
question. The `method` argument only tells the function which kind of
layer it is receiving.

The figure below shows the weight given to one cell at each distance
from the centroid, from the centroid at 0 to the boundary of the niche
at 9.21.

![](concepts_files/figure-html/weights-1.png)

  

A weight has no units. Sampling only uses the size of a weight relative
to the other weights.

The next figure shows what those shapes do to a sample. Each panel has
100 data points drawn from the reference niche with
[`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md).
The gray points are the cells of the niche, and data points can only be
drawn where there are cells.

![](concepts_files/figure-html/sampled_points-1.png)

  

- With `"centroid"`, $`S`$ decreases at a steady rate, so the points
  form a cloud around the centroid that thins out toward the boundary.
- With `"edge"`, $`1 - S`$ is 0 at the centroid and levels off before
  the boundary, so the points leave the center almost empty and cover
  the rest of the niche.

  

### Cells outside the niche

In a truncated prediction, the cells outside the niche are 0 or `NA`.
With `"edge"`, a suitability of 0 becomes a weight of 1, the highest
possible, and with `"uniform"` every cell has the same weight. To keep
the data points inside the niche, those cells are dropped before
sampling.

In
[`sample_data()`](https://castanedam.github.io/nicheR/reference/sample_data.md)
this is controlled by the `strict` argument. It is set automatically
when the layer name contains “trunc”, or when at least a quarter of the
cells are zero or at least a quarter are missing. It should be set
explicitly when a truncated layer is used.
[`apply_bias()`](https://castanedam.github.io/nicheR/reference/apply_bias.md)
gives a weight of 0 to the cells outside a truncated niche, or `NA` with
`NA_out = TRUE`. Neither can be sampled. In a layer that is not
truncated, a zero is a real value and it is kept.

> The [Generate
> data](https://castanedam.github.io/nicheR/articles/generating_data.html)
> vignette shows both ways of generating data points and the effect of
> the `sampling`, `method`, and `strict` arguments.

  

## References

Brown, J. H. (1984). On the relationship between abundance and
distribution of species. *The American Naturalist*, 124(2), 255-279.
<https://doi.org/10.1086/284267>

Colwell, R. K., & Rangel, T. F. (2009). Hutchinson’s duality: The once
and future niche. *Proceedings of the National Academy of Sciences*,
106, 19651-19658. <https://doi.org/10.1073/pnas.0901650106>

Dallas, T., Decker, R. R., & Hastings, A. (2017). Species are not most
abundant in the centre of their geographic range or climatic niche.
*Ecology Letters*, 20(12), 1526-1533.
<https://doi.org/10.1111/ele.12860>

Etherington, T. R. (2019). Mahalanobis distances and ecological niche
modelling: Correcting a chi-squared probability error. *PeerJ*, 7,
e6678. <https://doi.org/10.7717/peerj.6678>

Farber, O., & Kadmon, R. (2003). Assessment of alternative approaches
for bioclimatic modeling with special emphasis on the Mahalanobis
distance. *Ecological Modelling*, 160(1-2), 115-130.
<https://doi.org/10.1016/S0304-3800%2802%2900327-7>

Hutchinson, G. E. (1957). Concluding remarks. *Cold Spring Harbor
Symposia on Quantitative Biology*, 22, 415-427.
<https://doi.org/10.1101/SQB.1957.022.01.039>

Jiménez, L., & Soberón, J. (2022). Estimating the fundamental niche:
Accounting for the uneven availability of existing climates in the
calibration area. *Ecological Modelling*, 464, 109823.
<https://doi.org/10.1016/j.ecolmodel.2021.109823>

Martínez-Meyer, E., Díaz-Porras, D., Peterson, A. T., & Yáñez-Arenas, C.
(2013). Ecological niche structure and rangewide abundance patterns of
species. *Biology Letters*, 9(1), 20120637.
<https://doi.org/10.1098/rsbl.2012.0637>

Nuñez-Penichet, C., Cobos, M. E., & Soberón, J. (2021). Non-overlapping
climatic niches and biogeographic barriers explain disjunct
distributions of continental *Urania* moths. *Frontiers of
Biogeography*, 13(2). <https://doi.org/10.21425/F5FBG52142>

Phillips, S. J., Dudík, M., Elith, J., Graham, C. H., Lehmann, A.,
Leathwick, J., & Ferrier, S. (2009). Sample selection bias and
presence-only distribution models: Implications for background and
pseudo-absence data. *Ecological Applications*, 19(1), 181-197.
<https://doi.org/10.1890/07-2153.1>

Qiao, H., Peterson, A. T., Campbell, L. P., Soberón, J., Ji, L., &
Escobar, L. E. (2016). NicheA: Creating virtual species and ecological
niches in multivariate environmental scenarios. *Ecography*, 39(8),
805-813. <https://doi.org/10.1111/ecog.01961>

Sexton, J. P., McIntyre, P. J., Angert, A. L., & Rice, K. J. (2009).
Evolution and ecology of species range limits. *Annual Review of
Ecology, Evolution, and Systematics*, 40(1), 415-436.
<https://doi.org/10.1146/annurev.ecolsys.110308.120317>

Soberón, J., & Peterson, A. T. (2020). What is the shape of the
fundamental Grinnellian niche? *Theoretical Ecology*, 13(1), 105-115.
<https://doi.org/10.1007/s12080-019-0432-5>
