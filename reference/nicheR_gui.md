# Launch the nicheR Shiny application

Opens a graphical interface to the nicheR workflow: building ellipsoids
from environmental ranges, predicting suitability across a study area,
preparing and applying sampling bias, and generating virtual data.

## Usage

``` r
nicheR_gui( )
```

## Value

Invisibly returns \`NULL\`. Called for its side effect of running the
application.

## Details

The app is an interface to the package functions, not a separate
implementation. Every control maps onto a call that can be made directly
from the console, and sessions can be saved and reloaded as \`.rds\`
files. Environmental data can be supplied as rasters or as a table, or
defined directly in environmental space with no geographic component.

The app runs in the current R session and blocks the console until it is
closed.

Uploaded rasters and tables are held in memory for the duration of the
session and are not written to disk unless a session or a figure is
explicitly saved. For a walkthrough of the interface, see
\`vignette("shiny_app_vignette", package = "nicheR")\`.

## See also

\[build_ellipsoid()\], \[predict()\], \[prepare_bias()\],
\[sample_data()\]

## Examples

``` r
if (FALSE) { # \dontrun{
nicheR_gui()
} # }
```
