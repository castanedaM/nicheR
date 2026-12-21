#' Generate 2D ellipsoid boundary points for plotting
#'
#' Computes ordered boundary points for a two-dimensional projection of a
#' \code{nicheR_ellipsoid}, suitable for plotting with \code{lines()} or
#' \code{plot(type = "l")}. The boundary is derived from the selected
#' covariance submatrix and the stored chi-square cutoff.
#'
#' @usage ellipsoid_boundary_2d(object, n_segments = 50, dim = c(1, 2))
#'
#' @param object A \code{nicheR_ellipsoid} object.
#' @param n_segments Integer. Number of boundary points to generate
#' (must be >= 4).
#' @param dim Integer vector of length 2 indicating which dimensions
#' (indices of the original variables) to use for the 2D projection.
#'
#' @return A \code{data.frame} with \code{n_segments} ordered boundary points
#'  in the selected dimensions.
#'
#' @examples
#' data("example_sp_4", package = "nicheR")
#' boundary_plot <- ellipsoid_boundary_2d(example_sp_4)
#'
#' @keywords internal
#' @export
ellipsoid_boundary_2d <- function(object,
                                  n_segments = 50,
                                  dim = c(1, 2)) {

  if (!inherits(object, "nicheR_ellipsoid")) stop("'object' must be a nicheR_ellipsoid.")
  if (!is.numeric(n_segments) || length(n_segments) != 1L || !is.finite(n_segments) || n_segments < 4) {
    stop("'n_segments' must be a single number >= 4.")
  }

  n_segments <- as.integer(n_segments)

  mu2 <- object$centroid[dim]
  Sigma2 <- object$cov_matrix[dim, dim, drop = FALSE]
  chi2_cutoff <- object$chi2_cutoff

  eig2 <- eigen(Sigma2, symmetric = TRUE)
  vals2 <- pmax(eig2$values, 0)
  a2 <- sqrt(vals2 * chi2_cutoff)
  rot2 <- eig2$vectors

  t <- seq(0, 2 * pi, length.out = n_segments)
  unit <- rbind(a2[1] * cos(t), a2[2] * sin(t))

  pts <- t(rot2 %*% unit)
  pts <- sweep(pts, 2, mu2, "+")
  pts <- as.data.frame(pts)

  # name columns by variable names
  if (!is.null(object$var_names) && length(object$var_names) >= max(dim)) {
    colnames(pts) <- object$var_names[dim]
  } else {
    colnames(pts) <- paste0("dim", dim)
  }

  pts
}


# Helper: map a numeric vector to palette indices via linear min-max scaling
#
#' Map numeric values to palette indices
#'
#' Rescales a numeric vector linearly from its observed range onto integer
#' indices in \code{[1, pal_len]} for use in palette lookups. When all values
#' are identical, returns the middle index for every element.
#'
#' @param vals Numeric vector of values to map.
#' @param pal_len Integer. Length of the target palette.
#'
#' @return Integer vector of the same length as \code{vals}, with values in
#' \code{[1, pal_len]}.
#'
#' @keywords internal
#' @export
map_to_pal <- function(vals, pal_len) {
  vmin <- min(vals, na.rm = TRUE)
  vmax <- max(vals, na.rm = TRUE)
  if (vmax == vmin) {
    return(rep(ceiling(pal_len / 2L), length(vals)))
  }
  as.integer(ceiling((vals - vmin) / (vmax - vmin) * (pal_len - 1L))) + 1L
}


# Helper: compute xlim/ylim that covers both a data matrix and ell_points
#
#' Compute safe axis limits covering data and ellipsoid boundary
#'
#' Returns x and y ranges that span both a matrix of data points and a
#' data frame of ellipsoid boundary points, so the ellipsoid boundary is
#' never clipped by the data extent when passed to \code{plot()}.
#'
#' @param pts_xy A data frame or matrix with at least two columns. The first
#'  column is used for x, the second for y.
#' @param ell_xy A data frame or matrix of ellipsoid boundary points with the
#'  same column structure as \code{pts_xy}.
#'
#' @return A named list with elements \code{xlim} and \code{ylim}, each a
#'  numeric vector of length 2.
#'
#' @keywords internal
#' @export
safe_lims <- function(pts_xy, ell_xy) {
  all_x <- c(pts_xy[, 1], ell_xy[, 1])
  all_y <- c(pts_xy[, 2], ell_xy[, 2])
  list(
    xlim = range(all_x, na.rm = TRUE),
    ylim = range(all_y, na.rm = TRUE)
  )
}
