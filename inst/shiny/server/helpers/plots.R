# Title: Plot helpers

# Description: Axes, limits, colors, and legends shared by the plots of the tabs.

# Date last updated: 12/21/2026


# AXES AND LIMITS ---------------------------------------------------------

#' Keep two axis selectors mutually exclusive
#'
#' Stops the same variable being chosen on both axes of a 2D plot. Reads
#' `input` and `session` from the server environment.
#'
#' @param x_id Input id of the x-axis selector.
#' @param y_id Input id of the y-axis selector.
#' @param vars Character vector of available variables.
#'
#' @returns Invisibly NULL. Called for the update side effect.
#'
#' @noRd
update_axis_selectors <- function(x_id, y_id, vars){

  x_sel <- input[[x_id]]
  y_sel <- input[[y_id]]

  if(is.null(x_sel) || !x_sel %in% vars) x_sel <- vars[1]

  y_choices <- setdiff(vars, x_sel)
  if(is.null(y_sel) || !y_sel %in% y_choices) y_sel <- y_choices[1]

  x_choices <- setdiff(vars, y_sel)

  updateSelectInput(session, x_id, choices = x_choices, selected = x_sel)
  updateSelectInput(session, y_id, choices = y_choices, selected = y_sel)
}


compute_lims <- function(v1, v2, s){

  ell_valid <- s$has_ell &&
    !is.null(s$ell$cov_matrix) &&
    all(is.finite(s$ell$cov_matrix))

  if(s$zoom_mode_espace == "ellipsoid" && ell_valid){
    idx <- match(c(v1, v2), s$ell$var_names)
    if(any(is.na(idx))) return(list(xlim = c(0, 1), ylim = c(0, 1), asp = NA))
    ell_pts <- ellipsoid_boundary_2d(s$ell, n_segments = 100, dim = idx)
    pad_x <- diff(range(ell_pts[, 1])) * 0.1
    pad_y <- diff(range(ell_pts[, 2])) * 0.1
    xlim <- range(ell_pts[, 1]) + c(-pad_x, pad_x)
    ylim <- range(ell_pts[, 2]) + c(-pad_y, pad_y)
    return(list(xlim = xlim, ylim = ylim, asp = diff(ylim) / diff(xlim)))
  }

  bg <- session_data$bg_df
  ranges <- s$show_lines$ranges

  # All data frames keyed by v1/v2 so rbind works correctly
  pts_xy <- if(!is.null(bg)){
    bg[, c(v1, v2)]
  } else if(!is.null(ranges)){
    df <- data.frame(x = c(ranges$mins[[v1]], ranges$maxs[[v1]]),
                     y = c(ranges$mins[[v2]], ranges$maxs[[v2]]))
    names(df) <- c(v1, v2)
    df
  } else {
    df <- data.frame(x = c(0, 1), y = c(0, 1))
    names(df) <- c(v1, v2)
    df
  }

  # Range line positions keyed by v1/v2 to match pts_xy
  range_pts <- if(!is.null(ranges) &&
                  !is.null(ranges$mins[[v1]]) &&
                  !is.null(ranges$maxs[[v1]])){
    df <- data.frame(x = c(ranges$mins[[v1]], ranges$maxs[[v1]]),
                     y = c(ranges$mins[[v2]], ranges$maxs[[v2]]))
    names(df) <- c(v1, v2)
    df
  } else {
    NULL
  }

  if(ell_valid){
    idx <- match(c(v1, v2), s$ell$var_names)
    if(!any(is.na(idx))){
      ell_pts <- ellipsoid_boundary_2d(s$ell, n_segments = 100, dim = idx)
      all_pts <- if(!is.null(range_pts)) rbind(pts_xy, range_pts) else pts_xy

      # With no background (virtual mode) nothing holds the axes still, so
      # the limits were refit to the ellipsoid on every centroid step and the
      # range lines slid across the plot even though their values never
      # changed. A fixed frame stands in for the background: the ranges
      # widened by the ellipsoid's half-width on each side, which is how far
      # the boundary reaches when the centroid sits on a range line. The
      # half-width does not change when the ellipsoid is moved or rotated, so
      # the frame stays put. The limits still grow if the ellipsoid leaves it.
      if(is.null(bg) && !is.null(range_pts)){
        half_w <- c(diff(range(ell_pts[, 1])), diff(range(ell_pts[, 2]))) / 2
        frame <- range_pts
        frame[[v1]] <- frame[[v1]] + c(-half_w[1], half_w[1])
        frame[[v2]] <- frame[[v2]] + c(-half_w[2], half_w[2])
        all_pts <- rbind(all_pts, frame)
      }

      lims <- safe_lims(all_pts, ell_pts)
      return(c(lims, list(asp = NA)))
    }
  }

  # No ellipsoid: expand bg limits to include range lines
  all_x <- c(pts_xy[, 1], if(!is.null(range_pts)) range_pts[[v1]])
  all_y <- c(pts_xy[, 2], if(!is.null(range_pts)) range_pts[[v2]])

  list(xlim = range(all_x, na.rm = TRUE),
       ylim = range(all_y, na.rm = TRUE),
       asp = NA)
}


# COLORS AND LEGENDS ------------------------------------------------------

#' Continuous palette for prediction layers
#'
#' Uses base R's hcl.colors, so no extra dependency is needed. An unknown
#' palette name falls back to viridis rather than erroring, which matters
#' when loading a session saved under a different R version.
#'
#' @param name Palette name, as listed by hcl.pals().
#' @param reverse Logical, reverse the ramp.
#' @param n Number of colors.
#'
#' @returns A character vector of colors.
#'
#' @noRd
pred_palette <- function(name = "viridis", reverse = FALSE, n = 100){
  if(!name %in% hcl.pals()) name <- "viridis"
  cols <- grDevices::hcl.colors(n, palette = name)
  if(isTRUE(reverse)) rev(cols) else cols
}


#' Map numeric values onto palette colors
#'
#' @param vals Numeric vector.
#' @param pal Character vector of colors.
#' @param rng Optional range to scale against, so several panels can share
#'   one scale. Defaults to the range of `vals`.
#'
#' @returns A character vector of colors the same length as `vals`.
#'
#' @noRd
pred_colors <- function(vals, pal, rng = NULL){
  if(is.null(rng)) rng <- range(vals, na.rm = TRUE)
  if(!all(is.finite(rng)) || diff(rng) == 0) return(rep(pal[1], length(vals)))
  idx <- cut(vals, breaks = seq(rng[1], rng[2], length.out = length(pal) + 1),
             labels = FALSE, include.lowest = TRUE)
  pal[idx]
}


#' Value range for an overlay layer
#'
#' @param vals_df Data frame of extracted prediction values.
#' @param layer Layer name.
#'
#' @returns A length-two numeric range, or NULL when unavailable.
#'
#' @noRd
pred_layer_range <- function(vals_df, layer){
  if(is.null(vals_df) || is.null(layer)) return(NULL)
  if(!layer %in% names(vals_df)) return(NULL)
  rng <- range(vals_df[[layer]], na.rm = TRUE)
  if(!all(is.finite(rng))) return(NULL)
  rng
}


#' Draw a shared color bar in its own panel
#'
#' Called after a plot grid so every panel shares one legend.
#'
#' @param rng Length-two numeric range the bar spans.
#' @param pal Character vector of colors.
#' @param label Optional title above the bar.
#'
#' @returns Invisibly NULL. Called for the plotting side effect.
#'
#' @noRd
pred_legend_panel <- function(rng, pal, label = ""){

  if(is.null(rng) || !all(is.finite(rng))) return(invisible(NULL))

  old_mar <- par("mar")
  on.exit(par(mar = old_mar))
  par(mar = c(2.5, 4, 0.5, 4))

  plot(NA, NA, xlim = c(0, 1), ylim = c(0, 1),
       axes = FALSE, xlab = "", ylab = "")

  xs <- seq(0.15, 0.85, length.out = length(pal) + 1)
  rect(xs[-length(xs)], 0.45, xs[-1], 0.8, col = pal, border = NA)
  rect(0.15, 0.45, 0.85, 0.8, border = "#888", lwd = 0.5)

  ticks <- seq(0.15, 0.85, length.out = 5)
  vals <- seq(rng[1], rng[2], length.out = 5)
  segments(ticks, 0.45, ticks, 0.38, col = "#888", lwd = 0.5)
  text(ticks, 0.32, format(round(vals, 2)), cex = 0.65, adj = c(0.5, 1))

  if(nzchar(label)) text(0.5, 0.9, label, cex = 0.75, adj = c(0.5, 0))
}


# PANELS ------------------------------------------------------------------

#' Fill a 2x2 block with panel ids
#'
#' Spans cells when there are fewer than four panels: one fills the block,
#' two give two rows, three or four give a 2x2. Used to lay out each half of
#' a combined plot.
#'
#' @param ids Integer vector of up to four layout panel numbers.
#'
#' @returns A 2x2 integer matrix for layout().
#'
#' @noRd
plot_panel_block <- function(ids){

  n <- length(ids)

  if(n <= 0) return(matrix(0L, 2, 2))
  if(n == 1) return(matrix(ids[1], 2, 2))
  if(n == 2) return(matrix(c(ids[1], ids[1],
                             ids[2], ids[2]), 2, 2, byrow = TRUE))
  if(n == 3) return(matrix(c(ids[1], ids[2],
                             ids[3], 0L), 2, 2, byrow = TRUE))

  matrix(ids[1:4], 2, 2, byrow = TRUE)
}
