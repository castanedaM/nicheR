# Title: Bias helpers

# Description: Applying the bias to the prediction layers.

# Date last updated: 12/21/2026


# APPLY BIAS --------------------------------------------------------------

#' Whether biased layers were made with NA outside the niche
#'
#' The layer name does not carry this, so it is recorded in bias_settings when
#' the bias is applied. Reads session_data from the server environment.
#'
#' @param ell_id Ellipsoid id.
#' @param layers Names of the biased layers.
#'
#' @returns A logical vector, one value per layer.
#'
#' @noRd
bias_na_out <- function(ell_id, layers){
  stored <- session_data$bias_settings$NA_out
  vapply(layers, function(l) isTRUE(stored[[paste(ell_id, l, sep = "::")]]),
         logical(1), USE.NAMES = FALSE)
}


#' Apply bias to one layer and merge the result into the biased list
#'
#' If ell_id already exists, the new layer is appended to the existing
#' SpatRaster stack. If the layer is already in the stack, it is skipped.
#'
#' @param biased_list Named list of SpatRasters keyed by ellipsoid id.
#' @param ell_id Ellipsoid id to merge into.
#' @param pred_rast The unbiased prediction SpatRaster.
#' @param layer Name of the prediction layer to bias.
#' @param prepared_bias Output of prepare_bias().
#' @param sampling One of "centroid", "edge", or "uniform".
#' @param NA_out Logical. NA outside a truncated niche, instead of 0.
#'
#' @details The method is derived from the layer name, the same way
#'   generate_occ_for_ell() does it for sample_data().
#'
#' @returns The biased list with the new layer merged in, unchanged on failure.
#'
#' @noRd
apply_bias_to_list <- function(biased_list, ell_id, pred_rast,
                               layer, prepared_bias, sampling = "centroid",
                               NA_out = FALSE){

  method <- if(grepl("mahalanobis", layer, ignore.case = TRUE)){
    "mahalanobis"
  } else {
    "suitability"
  }

  result <- tryCatch(
    withCallingHandlers(
      apply_bias(prepared_bias = prepared_bias,
                 prediction = pred_rast,
                 prediction_layer = layer,
                 sampling = sampling,
                 method = method,
                 NA_out = NA_out,
                 verbose = FALSE),
      warning = notify_warning),
    error = function(e){
      message("Apply bias failed for ", ell_id, " (", layer, "): ", e$message)
      NULL
    }
  )

  if(is.null(result)) return(biased_list)

  # Extract the SpatRaster from the result, dropping combination_formula
  new_rast <- result[[paste0(layer, "_", sampling, "_biased")]]
  if(is.null(new_rast) || !inherits(new_rast, "SpatRaster")) return(biased_list)

  if(!ell_id %in% names(biased_list)){
    biased_list[[ell_id]] <- new_rast
  } else {
    existing <- biased_list[[ell_id]]
    new_lyr_nm <- names(new_rast)

    if(new_lyr_nm %in% names(existing)){
      message("Layer '", new_lyr_nm, "' already exists for ", ell_id, ". Skipping.")
    } else {
      biased_list[[ell_id]] <- c(existing, new_rast)
    }
  }

  biased_list
}
