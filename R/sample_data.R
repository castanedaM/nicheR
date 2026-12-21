#' Sample data points from a prediction surface
#'
#' @description
#' Samples \code{n} virtual data points from a suitability or
#' Mahalanobis distance prediction surface. Supports centroid, edge, and
#' uniform sampling strategies, and accepts both raster (\code{SpatRaster})
#' and data frame inputs.
#'
#' @usage sample_data(n, prediction, prediction_layer = NULL,
#'                    sampling = "centroid", method = "suitability",
#'                    sampling_mask = NULL, seed = NULL, strict = NULL,
#'                    replace = FALSE, verbose = TRUE)
#'
#' @param n Integer. Number of data points to sample.
#' @param prediction A \code{SpatRaster} or data frame containing the
#'   prediction surface to sample from.
#' @param prediction_layer Character. Name of the layer or column to use as
#'   the prediction values. Required when \code{prediction} contains multiple
#'   layers or columns.
#' @param sampling Character. Sampling strategy. One of \code{"centroid"}
#'   (default), \code{"edge"}, or \code{"uniform"}. Controls where within the
#'   niche points are preferentially drawn from.
#' @param method Character. Weighting method. One of \code{"suitability"}
#'   (default) or \code{"mahalanobis"}. Must match the type of values in
#'   \code{prediction_layer}: suitability values must be in \code{[0, 1]},
#'   Mahalanobis values must be non-negative.
#' @param sampling_mask A \code{SpatRaster} or \code{SpatVector} used to
#'   restrict sampling to a geographic area. With a \code{SpatRaster}, cells
#'   that are \code{NA}, 0, or \code{FALSE} are left out. Only supported when
#'   \code{prediction} is a \code{SpatRaster}.
#' @param seed Integer or \code{NULL}. Random seed. With \code{NULL} (default),
#'   every run gives different results. Set a number to get the same results
#'   again.
#' @param strict Logical or \code{NULL}. If \code{TRUE}, removes \code{NA} and
#'   zero-suitability cells before sampling (recommended with truncated
#'   prediction layers). A Mahalanobis distance of zero is the centroid, so it
#'   is kept. If \code{NULL} (default), auto-detected from the layer name and
#'   the proportion of zeros and \code{NA}s in the prediction values.
#' @param replace Logical. If \code{FALSE} (default), a cell or row can be
#'   drawn only once. If \code{TRUE}, it can be drawn more than once, and
#'   \code{n} can be larger than the number of cells or rows.
#' @param verbose Logical. If \code{TRUE} (default), prints progress messages.
#'
#' @details
#' The \code{sampling} and \code{method} arguments interact to define the
#' weights used when drawing points:
#' \itemize{
#'   \item \code{sampling = "centroid"}: weights proportional to suitability,
#'   higher near the niche center.
#'   \item \code{sampling = "edge"}: weights proportional to
#'   \eqn{1 - \text{suitability}}, higher near the niche boundary.
#'   \item \code{sampling = "uniform"}: equal weights for every available
#'   cell or row.
#' }
#'
#' With \code{method = "mahalanobis"}, the distance \eqn{D^2} is first
#' converted to suitability with \eqn{\exp(-D^2 / 2)}, the same equation used
#' by \code{\link{predict}} (Nunez-Penichet et al. 2021). Both methods give
#' the same weights, so \code{method} only says which kind of layer is used.
#'
#' Weights apply to cells (or rows of a data frame), so \code{"uniform"}
#' gives every available cell the same chance of being drawn. In environmental
#' space the sampled points then follow the conditions that are most common on
#' the surface. To spread points evenly through the niche volume, use
#' \code{\link{virtual_data}} with \code{sampling = "uniform"}.
#'
#' The function stops when \code{method} disagrees with the layer name, for
#' example \code{method = "mahalanobis"} on a layer called
#' \code{"suitability_trunc"}, since the wrong pairing samples the wrong part
#' of the niche. It warns when \code{method = "mahalanobis"} is used on a
#' layer whose name gives no hint and whose values all fall in \code{[0, 1]}.
#'
#' With \code{sampling = "edge"}, use a truncated layer to keep the points inside
#' the niche. The edge weights are highest past the boundary, so with a layer
#' that is not truncated most points can fall outside. The function gives a
#' warning when the layer name does not contain \code{"trunc"}.
#'
#' When \code{strict = NULL}, the function auto-detects truncation by checking
#' whether the layer name contains \code{"trunc"} or whether the proportion of
#' zeros or \code{NA}s exceeds 25\%.
#'
#' @references
#' Nunez-Penichet C, Cobos ME, Soberon J (2021). Non-overlapping climatic
#' niches and biogeographic barriers explain disjunct distributions of
#' continental \emph{Urania} moths. Frontiers of Biogeography, 13(2).
#' \doi{10.21425/F5FBG52142}
#'
#' @return
#' A data frame with one row per data point. If \code{prediction} is a table,
#' it has the same columns as the table. If it is a \code{SpatRaster}, it has
#' the coordinates \code{x} and \code{y}, and the value of the layer used.
#'
#' @examples
#' pred_df <- utils::read.csv(system.file("extdata/predictions_virt.csv",
#'                                      package = "nicheR"))
#'
#' # Centroid strategy: samples cluster near the niche center
#' pts_centroid <- sample_data(n = 100,
#'                             prediction = pred_df,
#'                             prediction_layer = "suitability_trunc",
#'                             sampling = "centroid",
#'                             method = "suitability",
#'                             strict = TRUE)
#' head(pts_centroid)
#'
#' # Edge strategy: samples spread toward the niche boundary
#' pts_edge <- sample_data(n = 100,
#'                         prediction = pred_df,
#'                         prediction_layer = "suitability_trunc",
#'                         sampling = "edge",
#'                         method = "suitability",
#'                         strict = TRUE)
#'
#' # Uniform strategy: samples distributed uniformly across suitable area
#' pts_uniform <- sample_data(n = 100,
#'                            prediction = pred_df,
#'                            prediction_layer = "suitability_trunc",
#'                            sampling = "uniform")
#'
#' @export
sample_data <- function(n,
                        prediction,
                        prediction_layer = NULL,
                        sampling = "centroid",
                        method = "suitability",
                        sampling_mask = NULL,
                        seed = NULL,
                        strict = NULL,
                        replace = FALSE,
                        verbose = TRUE){

  verbose_message(verbose, "Starting: sample_data()\n")

  sampling <- match.arg(tolower(sampling),
                        choices = c("centroid", "edge", "uniform"),
                        several.ok = FALSE)

  method <- match.arg(tolower(method),
                      choices = c("suitability", "mahalanobis"),
                      several.ok = FALSE)

  if(!is.numeric(n) || length(n) != 1L || is.na(n) || n <= 0){
    stop("'n' must be a single positive number.")
  }
  n <- as.integer(n)

  if(!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || is.na(seed))){
    stop("'seed' must be a single number or NULL.")
  }

  if(!is.logical(verbose) || length(verbose) != 1L){
    stop("'verbose' must be TRUE or FALSE.")
  }

  if(!is.null(strict) && (!is.logical(strict) || length(strict) != 1L || is.na(strict))){
    stop("'strict' must be TRUE, FALSE, or NULL.")
  }

  if(!is.logical(replace) || length(replace) != 1L || is.na(replace)){
    stop("'replace' must be TRUE or FALSE.")
  }

  eps <- 1e-8
  tol <- 1e-8

  # thresholds for auto-detection of truncation
  zero_prop_threshold <- 0.25
  na_prop_threshold <- 0.25

  # Resolve prediction input --------------------------------------------------

  resolved <- resolve_prediction(prediction, prediction_layer)

  # Enforce sampling_mask rules ----------------------------------------------

  if(!is.null(sampling_mask) && resolved$type != "SpatRaster"){
    stop("'sampling_mask' is only supported when 'prediction' resolves to a SpatRaster.")
  }

  # Apply sampling mask and extract data -------------------------------------

  if(resolved$type == "SpatRaster"){
    r <- resolved$rast

    if(!is.null(sampling_mask)){
      if(inherits(sampling_mask, "SpatRaster")){
        # Cells that are NA, 0, or FALSE in the mask are left out
        r <- terra::mask(r, sampling_mask, maskvalues = c(NA, 0))
      } else if(inherits(sampling_mask, "SpatVector")){
        r <- terra::mask(r, sampling_mask)
      } else {
        stop("'sampling_mask' must be a SpatRaster or SpatVector.")
      }
    }

    df <- terra::as.data.frame(r, xy = TRUE, na.rm = TRUE)

    if(nrow(df) == 0L){
      stop("No cells available after extracting the prediction surface.")
    }

    pred_name <- names(r)
    df$pred <- df[[pred_name]]

  } else {

    df <- resolved$df
    pred_name <- resolved$pred_name
    df$pred <- df[[pred_name]]

    if(nrow(df) == 0L){
      stop("No prediction values available for sampling.")
    }
  }

  # Auto-detect strict if needed ---------------------------------------------

  if(is.null(strict)){

    layer_name_flag <- FALSE
    if(!is.null(prediction_layer)){
      layer_name_flag <- grepl("trunc", prediction_layer, ignore.case = TRUE)
    }
    if(!is.null(pred_name) && nzchar(pred_name)){
      layer_name_flag <- layer_name_flag || grepl("trunc", pred_name, ignore.case = TRUE)
    }

    na_prop <- mean(is.na(df$pred))
    zero_prop <- mean(!is.na(df$pred) & df$pred == 0)

    strict <- isTRUE(layer_name_flag) ||
      isTRUE(na_prop >= na_prop_threshold) ||
      isTRUE(zero_prop >= zero_prop_threshold)

    if(isTRUE(strict)){
      verbose_message(verbose,
                      paste0(
                        "Step: auto-detected a likely truncated prediction surface. ",
                        "Setting 'strict = TRUE' and removing NA and zero values. ",
                        "You can override this behavior with the 'strict' argument...\n"
                      ))
    } else {
      strict <- FALSE
    }
  }

  # Filter prediction values --------------------------------------------------

  if(isTRUE(strict)){
    df <- df[is.finite(df$pred), , drop = FALSE]

    # A suitability of zero is outside the niche, but a distance of zero is
    # the centroid.
    if(method == "suitability"){
      df <- df[df$pred != 0, , drop = FALSE]
    }
  } else {
    df <- df[is.finite(df$pred), , drop = FALSE]
  }

  if(nrow(df) == 0L){
    stop("No valid prediction values available for sampling after filtering.")
  }

  # Method-specific value checks ---------------------------------------------

  # The layer name and the method have to describe the same kind of layer
  check_method_layer(method, pred_name, max_value = max(df$pred, na.rm = TRUE))

  if(method == "suitability"){
    rng <- range(df$pred, na.rm = TRUE)
    if(rng[1] < (0 - tol) || rng[2] > (1 + tol)){
      stop(
        "method = 'suitability' requires prediction values in [0, 1]. ",
        "Found range [", format(rng[1]), ", ", format(rng[2]), "]. ",
        "Either rescale your prediction to [0,1] or set method = 'mahalanobis'."
      )
    }

    # clamp tiny numeric drift
    df$pred[df$pred < 0] <- 0
    df$pred[df$pred > 1] <- 1

  } else {
    if(any(df$pred < 0, na.rm = TRUE)){
      stop("method = 'mahalanobis' requires non-negative prediction values. Found values < 0.")
    }

    # Distance to suitability, the same equation as predict()
    df$pred <- exp(-0.5 * df$pred)
  }

  # Ensure sample size possible ----------------------------------------------

  if(!replace && n > nrow(df)){
    stop("'n' is larger than the number of available samples. ",
         "Use replace = TRUE to draw a cell more than once.")
  }

  # Edge weights are highest outside the niche, so warn if the layer is not
  # truncated.
  if(sampling == "edge" && !grepl("trunc", pred_name, ignore.case = TRUE)){
    warning("This layer doesn't look truncated, so edge sampling will also pick ",
            "points outside the niche. Use a truncated layer to stay inside.")
  }

  # Weights -------------------------------------------------------------------

  if(sampling == "uniform"){

    w <- rep(1, nrow(df))

  } else if(sampling == "centroid"){

    w <- df$pred + eps

  } else { # edge

    w <- (1 - df$pred) + eps
  }

  w[!is.finite(w)] <- 0

  if(sum(w) <= 0){
    stop("Sampling weights are all zero. Check your inputs.")
  }

  # Sample --------------------------------------------------------------------

  if(!is.null(seed)){
    set.seed(seed)
  }
  idx <- sample.int(nrow(df), size = n, replace = replace, prob = w)

  # Return sampled points
  df$pred <- NULL
  out <- df[idx, , drop = FALSE]

  verbose_message(verbose, "Done: sampled ", nrow(out), " points.\n")

  out
}
