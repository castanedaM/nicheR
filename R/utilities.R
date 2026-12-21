#' Print message if verbose is TRUE
#'
#' Internal helper used to conditionally print progress messages.
#'
#' @param verbose Logical; whether to print the message.
#' @param ... Objects passed to \code{message()}.
#'
#' @return Invisibly \code{NULL}.
#' @noRd
#' @keywords internal
verbose_message <- function(verbose, ...) {
  if (isTRUE(verbose)) message(...)
  invisible(NULL)
}

#' Resolve prediction input to a canonical form
#'
#' @description
#' Internal helper that normalizes the \code{prediction} argument accepted by
#' sampling functions into a consistent list with a type tag, a resolved data
#' frame or raster, and the name of the prediction column or layer. Handles
#' \code{data.frame}, single- and multi-layer \code{SpatRaster}, and list
#' inputs.
#'
#' @param prediction A \code{SpatRaster}, \code{data.frame}, or list containing
#'   the prediction surface.
#' @param prediction_layer Character. Name of the column or layer to extract.
#'   Required when \code{prediction} contains multiple layers or columns.
#'
#' @return A named list with three elements:
#' \itemize{
#'   \item \code{type}: Character. One of \code{"data.frame"} or
#'   \code{"SpatRaster"}.
#'   \item \code{df} or \code{rast}: The resolved data frame or single-layer
#'   \code{SpatRaster}.
#'   \item \code{pred_name}: Character. The name of the resolved prediction
#'   column or layer.
#' }
#'
#' @keywords internal
#' @noRd
resolve_prediction <- function(prediction, prediction_layer){

  # ---- Case 1: prediction is a data.frame -----------------------------------
  if(is.data.frame(prediction)){

    if(is.null(prediction_layer) || !nzchar(prediction_layer)){
      stop("If 'prediction' is a data.frame, 'prediction_layer' must be provided (column name).")
    }

    if(!all(c("x", "y") %in% names(prediction))){
      warning("'prediction' is a data.frame, and it is missing 'x' and 'y', results wont show geographical connections.")
    }

    if(!(prediction_layer %in% names(prediction))){
      stop("Column '", prediction_layer, "' not found in data.frame prediction.")
    }

    return(list(type = "data.frame",
                df = prediction,
                pred_name = prediction_layer))
  }

  # ---- Case 2: prediction is a SpatRaster -----------------------------------
  if(inherits(prediction, "SpatRaster")){

    if(terra::nlyr(prediction) == 1L){

      if(!is.null(prediction_layer) && nzchar(prediction_layer)){
        if(is.null(names(prediction)) || !(prediction_layer %in% names(prediction))){
          stop("Layer '", prediction_layer, "' not found in SpatRaster prediction.")
        }
        prediction <- prediction[[prediction_layer]]
      }

      return(list(type = "SpatRaster", rast = prediction, pred_name = names(prediction)[1]))
    }

    # multi-layer raster: require layer name
    if(is.null(prediction_layer) || !nzchar(prediction_layer)){
      stop("If 'prediction' is a multi-layer SpatRaster, 'prediction_layer' must be provided (layer name).")
    }

    if(is.null(names(prediction)) || !(prediction_layer %in% names(prediction))){
      stop("Layer '", prediction_layer, "' not found in SpatRaster prediction. Available: ",
           paste(names(prediction), collapse = ", "))
    }

    r <- prediction[[prediction_layer]]
    return(list(type = "SpatRaster", rast = r, pred_name = prediction_layer))
  }

  # ---- Case 3: prediction is a list -----------------------------------------
  if(is.list(prediction)){

    if(length(prediction) == 0L){
      stop("'prediction' is an empty list.")
    }

    # If list has one element: repeat rules above
    if(length(prediction) == 1L){
      return(resolve_prediction(prediction[[1]], prediction_layer))
    }

    # list has multiple elements: require prediction_layer
    if(is.null(prediction_layer) || !nzchar(prediction_layer)){
      stop("If 'prediction' is a list with multiple elements, 'prediction_layer' must be provided.")
    }

    # (A) First: check if prediction_layer matches list names
    if(!is.null(names(prediction)) && prediction_layer %in% names(prediction)){
      return(resolve_prediction(prediction[[prediction_layer]], prediction_layer))
    }

    # (B) Otherwise: go element-by-element to find prediction_layer
    for(i in seq_along(prediction)){
      obj <- prediction[[i]]
      if(is.data.frame(obj)){
        if(prediction_layer %in% names(obj)){
          return(list(type = "data.frame",
                      df = obj,
                      pred_name = prediction_layer))
        }
      }

      if(inherits(obj, "SpatRaster")){
        if(!is.null(names(obj)) && prediction_layer %in% names(obj)){
          return(list(type = "SpatRaster",
                      rast = obj[[prediction_layer]],
                      pred_name = prediction_layer))
        }
      }
    }

    stop("Could not find 'prediction_layer' in list names or within any list element.")
  }

  stop("'prediction' must be a SpatRaster, a data.frame, or a list.")
}

#' Check that a weighting method agrees with its prediction layer
#'
#' @description
#' Internal helper shared by \code{sample_data()} and \code{apply_bias()}.
#' Suitability is highest at the niche centroid and Mahalanobis distance is
#' lowest there, so pairing a layer with the wrong \code{method} weights the
#' wrong part of the niche without raising any other error. This stops when
#' the layer name says one kind of layer and \code{method} says the other,
#' and warns when \code{method = "mahalanobis"} is used on a layer whose name
#' gives no hint and whose values all fall in \code{[0, 1]}.
#'
#' @param method Character. \code{"suitability"} or \code{"mahalanobis"}.
#' @param layer_name Character. Name of the prediction layer or column.
#' @param max_value Numeric. Largest value in the layer, or \code{NULL} to
#'   skip the value check.
#'
#' @return Invisibly \code{TRUE}. Called for its checks.
#'
#' @keywords internal
#' @noRd
check_method_layer <- function(method, layer_name, max_value = NULL){

  shown <- ""
  if(!is.null(layer_name) && length(layer_name) > 0L && !is.na(layer_name[1])){
    shown <- as.character(layer_name[1])
  }

  nm <- tolower(shown)
  looks_suit <- grepl("suit", nm, fixed = TRUE)
  looks_mahal <- grepl("mahal", nm, fixed = TRUE)

  if(method == "mahalanobis" && looks_suit && !looks_mahal){
    stop(
      "Layer '", shown, "' looks like a suitability layer, but ",
      "method = 'mahalanobis'. Use method = 'suitability', or rename the ",
      "layer if it holds Mahalanobis distances."
    )
  }

  if(method == "suitability" && looks_mahal && !looks_suit){
    stop(
      "Layer '", shown, "' looks like a Mahalanobis distance layer, but ",
      "method = 'suitability'. Use method = 'mahalanobis', or rename the ",
      "layer if it holds suitability values."
    )
  }

  if(method == "mahalanobis" && !looks_mahal && !is.null(max_value) &&
     is.finite(max_value) && max_value <= 1){
    warning(
      "method = 'mahalanobis', but every value in layer '", shown,
      "' is in [0, 1], which is what a suitability layer looks like. ",
      "Check that this layer holds Mahalanobis distances."
    )
  }

  invisible(TRUE)
}
