#' Apply sampling bias to prediction surfaces
#'
#' @description
#' Combines a prepared composite sampling bias surface with a prediction
#' layer. The prediction is first turned into a sampling weight, following
#' the same \code{sampling} and \code{method} rules as
#' \code{\link{sample_data}}, and that weight is multiplied by the bias
#' surface. The bias surface is aligned to the prediction grid when needed
#' and the result is cropped and masked to the prediction domain. The output
#' is a relative sampling weight and is no longer interpretable as a
#' probability.
#'
#' @usage apply_bias(prepared_bias, prediction, prediction_layer = NULL,
#'                   sampling = "centroid", method = "suitability",
#'                   NA_out = FALSE, verbose = TRUE)
#'
#' @param prepared_bias A single-layer \code{SpatRaster} composite bias
#'   surface, or the list output from \code{\link{prepare_bias}} containing
#'   a \code{composite_surface} element.
#' @param prediction A \code{SpatRaster} containing one or more prediction
#'   layers, for example suitability or Mahalanobis distance.
#' @param prediction_layer Character. Name of the layer to use from
#'   \code{prediction}. Required when \code{prediction} contains multiple
#'   layers. If \code{NULL} (default) and \code{prediction} has a single
#'   layer, that layer is used.
#' @param sampling Character. Sampling strategy. One of \code{"centroid"}
#'   (default), \code{"edge"}, or \code{"uniform"}. Controls where within the
#'   niche the weight is highest.
#' @param method Character. Weighting method. One of \code{"suitability"}
#'   (default) or \code{"mahalanobis"}. Must match the type of values in
#'   \code{prediction_layer}: suitability values must be in \code{[0, 1]},
#'   Mahalanobis distances must be non-negative.
#' @param NA_out Logical. What to return outside the ellipsoid. If \code{FALSE}
#'   (default), cells outside a truncated niche are 0. If \code{TRUE}, all
#'   cells where suitability is zero are \code{NA}.
#' @param verbose Logical. If \code{TRUE} (default), prints progress messages.
#'
#' @details
#' The \code{sampling} and \code{method} arguments define the weight that is
#' multiplied by the bias surface, the same way they define the sampling
#' weights in \code{\link{sample_data}}:
#' \itemize{
#'   \item \code{sampling = "centroid"}: the suitability itself, higher near
#'   the niche center.
#'   \item \code{sampling = "edge"}: \eqn{1 - \text{suitability}}, higher
#'   near the niche boundary.
#'   \item \code{sampling = "uniform"}: a weight of 1 in every cell that has a
#'   prediction, so the output is the bias surface limited to those cells.
#' }
#'
#' With \code{method = "mahalanobis"}, the distance \eqn{D^2} is first
#' converted to suitability with \eqn{\exp(-D^2 / 2)}, the same equation used
#' by \code{\link{predict}} (Nunez-Penichet et al. 2021). Both methods give
#' the same weights, so \code{method} only says which kind of layer is used.
#'
#' In a truncated suitability layer the zeros are the cells outside the niche,
#' and their weight is 0 for the three \code{sampling} options. The function
#' knows that a layer is truncated when its name contains \code{"trunc"}. In any
#' other layer a zero is a real value (conditions very far from the centroid),
#' and it is treated like the rest. With \code{NA_out = TRUE}, the zeros are
#' \code{NA} in both cases.
#'
#' A cell with a weight of 0 is never drawn by \code{\link{sample_biased_data}},
#' the same as a cell with \code{NA}. Cells where the prediction or the bias is
#' \code{NA} are always \code{NA} in the output. This includes the cells outside
#' the niche in a truncated Mahalanobis distance layer.
#'
#' The function stops when \code{method} disagrees with the layer name, for
#' example \code{method = "mahalanobis"} on a layer called
#' \code{"suitability_trunc"}. The two kinds of layer run in opposite
#' directions, so the wrong pairing weights the wrong part of the niche. It
#' warns when \code{method = "mahalanobis"} is used on an unnamed layer whose
#' values all fall in \code{[0, 1]}.
#'
#' With \code{sampling = "edge"}, use a truncated layer to keep the weights inside
#' the niche. The function gives a warning when the layer name does not contain
#' \code{"trunc"}.
#'
#' The function performs the following steps:
#' \enumerate{
#'   \item Extracts the composite bias surface from \code{prepared_bias}.
#'   \item Verifies the bias values are within \code{[0, 1]} and that the
#'   prediction values agree with \code{method}.
#'   \item Aligns the bias surface to the prediction grid if geometries
#'   differ, using \code{terra::resample()} with nearest-neighbor
#'   interpolation.
#'   \item Turns the prediction into a weight according to \code{sampling}
#'   and \code{method}.
#'   \item Gives a weight of 0 to the cells outside a truncated niche, or
#'   \code{NA} with \code{NA_out = TRUE}.
#'   \item Multiplies the weight by the bias surface.
#'   \item Crops and masks the output to the prediction domain.
#' }
#'
#' @return
#' A named list of class \code{"nicheR_biased_surface"} containing:
#' \itemize{
#'   \item One single-layer \code{SpatRaster} named
#'   \code{"<layer>_<sampling>_biased"} (e.g.,
#'   \code{"suitability_centroid_biased"}). The raster layer carries the
#'   same name.
#'   \item \code{combination_formula}: a character string describing the
#'   operation applied: \code{"suitability * bias"},
#'   \code{"(1 - suitability) * bias"}, \code{"exp(-Mahalanobis / 2) * bias"},
#'   \code{"(1 - exp(-Mahalanobis / 2)) * bias"}, or \code{"bias"} for
#'   \code{sampling = "uniform"}.
#' }
#'
#' @references
#' Nunez-Penichet C, Cobos ME, Soberon J (2021). Non-overlapping climatic
#' niches and biogeographic barriers explain disjunct distributions of
#' continental \emph{Urania} moths. Frontiers of Biogeography, 13(2).
#' \doi{10.21425/F5FBG52142}
#'
#' @seealso \code{\link{prepare_bias}} to build the composite bias surface,
#'   \code{\link{sample_biased_data}} to sample data points from the output,
#'   \code{\link{sample_data}} for the same weights without a bias surface.
#'
#' @importFrom terra compareGeom resample crop global nlyr ifel clamp
#'
#' @examples
#' pred_rast <- terra::rast(system.file("extdata/predictions_rast.tif",
#'                                      package = "nicheR"))
#'
#' bias_rast <- terra::rast(system.file("extdata/ma_biases.tif",
#'                                      package = "nicheR"))
#'
#' # 1. Prepare and standardize bias layers
#' bias <- prepare_bias(bias_surface = bias_rast[[1]],
#'                      effect_direction = "direct")
#'
#' # 2. Apply bias to the suitability layer, weighting toward the centroid
#' biased_pred <- apply_bias(prepared_bias = bias,
#'                           prediction = pred_rast,
#'                           prediction_layer = "suitability")
#'
#' terra::plot(biased_pred$suitability_centroid_biased)
#'
#' # 3. Weight toward the niche edge instead, using Mahalanobis distance
#' biased_edge <- apply_bias(prepared_bias = bias,
#'                           prediction = pred_rast,
#'                           prediction_layer = "Mahalanobis_trunc",
#'                           sampling = "edge",
#'                           method = "mahalanobis")
#'
#' biased_edge$combination_formula
#'
#' @export
apply_bias <- function(prepared_bias,
                       prediction,
                       prediction_layer = NULL,
                       sampling = "centroid",
                       method = "suitability",
                       NA_out = FALSE,
                       verbose = TRUE){

  verbose_message(verbose, "Starting: apply_bias()\n")

  # Basic Input checks --------------------------------------------------------

  if(missing(prepared_bias) || is.null(prepared_bias)){
    stop("'prepared_bias' must be provided.")
  }

  if(missing(prediction) || is.null(prediction)){
    stop("'prediction' must be provided.")
  }

  if(!inherits(prediction, "SpatRaster")){
    stop("'prediction' must be a terra::SpatRaster.")
  }

  sampling <- match.arg(tolower(sampling),
                        choices = c("centroid", "edge", "uniform"),
                        several.ok = FALSE)

  method <- match.arg(tolower(method),
                      choices = c("suitability", "mahalanobis"),
                      several.ok = FALSE)

  if(!is.logical(NA_out) || length(NA_out) != 1L || is.na(NA_out)){
    stop("'NA_out' must be TRUE or FALSE.")
  }

  tol <- 1e-8

  # Always a single layer after this
  s <- resolve_prediction(prediction, prediction_layer)$rast

  # Safe prediction name
  pred_name <- names(s)
  if(is.null(pred_name) || length(pred_name) == 0L || !nzchar(pred_name[1]) || pred_name[1] == "lyr.1"){
    pred_name <- "prediction"
  }else{
    pred_name <- pred_name[1]
  }

  # 1. Extract composite bias surface ----------------------------------------

  if(inherits(prepared_bias, "SpatRaster")){
    bias_rast <- prepared_bias

  }else if(is.list(prepared_bias)){

    if(!is.null(prepared_bias$composite_surface) &&
       inherits(prepared_bias$composite_surface, "SpatRaster")){
      bias_rast <- prepared_bias$composite_surface

    }else{
      # fallback: allow a named SpatRaster layer if user passed it directly
      stop("If 'prepared_bias' is a list, it must contain a SpatRaster named 'composite_surface'.")
    }

  }else{
    stop("'prepared_bias' must be a SpatRaster or the list output from prepare_bias().")
  }

  if(terra::nlyr(bias_rast) != 1){
    stop("'prepared_bias' must contain exactly 1 layer (a composite bias surface).")
  }

  # Safe bias name
  bias_name <- names(bias_rast)
  if(is.null(bias_name) || length(bias_name) == 0L || !nzchar(bias_name[1]) || bias_name[1] == "lyr.1"){
    bias_name <- "bias"
  }else{
    bias_name <- bias_name[1]
  }

  # 2. Check bias range [0, 1] ----------------------------------------------

  bias_rng <- terra::global(bias_rast,
                            fun = c("min", "max"),
                            na.rm = TRUE)

  bias_min <- as.numeric(bias_rng[1, "min"])
  bias_max <- as.numeric(bias_rng[1, "max"])

  if(is.finite(bias_min) && bias_min < 0){
    stop("'prepared_bias' has values < 0. Bias must be standardized to [0, 1].")
  }

  if(is.finite(bias_max) && bias_max > 1){
    stop("'prepared_bias' has values > 1. Bias must be standardized to [0, 1].")
  }

  # 3. Check the prediction against the method -------------------------------

  pred_rng <- terra::global(s,
                            fun = c("min", "max"),
                            na.rm = TRUE)

  pred_min <- as.numeric(pred_rng[1, "min"])
  pred_max <- as.numeric(pred_rng[1, "max"])

  if(!is.finite(pred_min) || !is.finite(pred_max)){
    stop("Layer '", pred_name, "' has no finite values to apply bias to.")
  }

  # The layer name and the method have to describe the same kind of layer
  check_method_layer(method, pred_name, max_value = pred_max)

  if(method == "suitability"){

    if(pred_min < (0 - tol) || pred_max > (1 + tol)){
      stop(
        "method = 'suitability' requires prediction values in [0, 1]. ",
        "Found range [", format(pred_min), ", ", format(pred_max), "]. ",
        "Either rescale your prediction to [0,1] or set method = 'mahalanobis'."
      )
    }

    # clamp tiny numeric drift
    s <- terra::clamp(s, lower = 0, upper = 1, values = TRUE)

  }else{

    if(pred_min < 0){
      stop("method = 'mahalanobis' requires non-negative prediction values. Found values < 0.")
    }
  }

  # 4. Align bias to prediction grid -----------------------------------------

  same_grid <- terra::compareGeom(bias_rast,
                                  s,
                                  stopOnError = FALSE)

  if(!isTRUE(same_grid)){
    verbose_message(verbose, "Step: resampling prepared bias to match prediction grid...\n")
    bias_rast <- terra::resample(bias_rast,
                                 s,
                                 method = "near")
  }

  # 5. Zeros in the prediction -----------------------------------------------

  # In a truncated layer the zeros are the cells outside the niche. In any
  # other layer a zero is a real value, so it is kept. A distance of zero is
  # the centroid, so this is only for suitability.
  outside <- NULL

  if(method == "suitability" && pred_min <= 0){
    if(NA_out){
      s <- terra::ifel(s == 0, NA, s)
    }else if(grepl("trunc", pred_name, ignore.case = TRUE)){
      outside <- s == 0
    }else if(sampling == "uniform"){
      warning("This layer has zeros and they get the same weight as the other cells. ",
              "Use NA_out = TRUE to leave them out.")
    }
  }

  # Edge weights are highest outside the niche, so warn if the layer is not
  # truncated.
  if(sampling == "edge" && !grepl("trunc", pred_name, ignore.case = TRUE)){
    warning("This layer doesn't look truncated, so edge sampling will also pick ",
            "points outside the niche. Use a truncated layer to stay inside.")
  }

  # 6. Turn the prediction into a sampling weight ----------------------------

  verbose_message(verbose, "Step: applying bias to \"", pred_name,
                  "\" with sampling = '", sampling,
                  "' and method = '", method, "'...\n")

  # Distance to suitability, the same equation as predict()
  suit_name <- pred_name
  if(method == "mahalanobis"){
    s <- exp(-0.5 * s)
    suit_name <- paste0("exp(-", pred_name, " / 2)")
  }

  # Same weights as sample_data()
  if(sampling == "uniform"){

    # Every cell with a prediction gets the same weight
    weight <- (s * 0) + 1
    formula_entry <- bias_name

  }else if(sampling == "centroid"){

    weight <- s
    formula_entry <- paste0(suit_name, " * ", bias_name)

  }else{ # edge

    weight <- 1 - s
    formula_entry <- paste0("(1 - ", suit_name, ") * ", bias_name)
  }

  # Nothing is weighted outside the niche
  if(!is.null(outside)){
    weight <- terra::ifel(outside, 0, weight)
  }

  # 7. Multiply by the bias surface ------------------------------------------

  out_r <- weight * bias_rast
  out_r <- terra::crop(out_r, s, mask = TRUE)

  # The list element and the raster layer carry the same name
  out_name <- paste0(pred_name, "_", sampling, "_biased")
  names(out_r) <- out_name

  out_list <- list(out_r)
  names(out_list) <- out_name

  # 8. Attach message / metadata ---------------------------------------------
  out_list$combination_formula <- formula_entry

  class(out_list) <- "nicheR_biased_surface"

  verbose_message(verbose, "Done: apply_bias(). Note: values are no longer probabilities\n")

  out_list
}
