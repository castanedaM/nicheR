# Title: Point set helpers

# Description: Settings and labels of the point sets, which ones are shown, and
# the functions that generate them.

# Date last updated: 12/21/2026


# SETTINGS ----------------------------------------------------------------

#' Parameters that define a point set
#'
#' Two sets are the same set only if all of these match.
#'
#' @noRd
occ_set_fields <- c("mode", "layer", "n_occ", "seed", "sampling",
                    "strict", "replace", "mask", "truncate")


#' Read one metadata attribute from a point set
#'
#' @param df A point set data frame.
#' @param field Attribute name, normally one of occ_set_fields.
#' @param default Value returned when the attribute is absent.
#'
#' @returns The attribute value, or `default`.
#'
#' @noRd
occ_meta <- function(df, field, default = NA){
  val <- attr(df, field, exact = TRUE)
  if(is.null(val)) default else val
}


#' Sampling label for sets drawn from a biased surface
#'
#' The surface values are the weights, so no centroid or edge strategy
#' applies. The direction used when the bias was applied is already part of
#' the layer name, so it is not repeated here.
#'
#' @noRd
occ_sampling_biased <- "bias weighted"


#' Sampling label for a point set
#'
#' Returns the stored value when there is one. Virtual sets store the value
#' passed to virtual_data() as sampling. Sets generated before biased sets
#' recorded a sampling value fall back to the "biased" attribute.
#'
#' @param df A point set data frame.
#'
#' @returns A single character label, or NA when nothing is recorded.
#'
#' @noRd
occ_sampling <- function(df){

  val <- occ_meta(df, "sampling")
  if(!is.na(val)) return(as.character(val))

  if(isTRUE(attr(df, "biased", exact = TRUE))) return(occ_sampling_biased)

  NA_character_
}


#' Canonical key for a point set
#'
#' Never shown to the user, only used for identity. Any parameter change
#' produces a different key, so sets accumulate rather than overwrite.
#'
#' @param attrs Named list covering every entry in occ_set_fields.
#'
#' @returns A single character signature.
#'
#' @noRd
occ_set_signature <- function(attrs){
  paste(vapply(occ_set_fields,
               function(f) paste0(f, "=", as.character(attrs[[f]])),
               character(1)),
        collapse = "|")
}


# LABELS ------------------------------------------------------------------

#' Short display labels for a list of point sets
#'
#' Always names the layer, then adds only the fields that vary across the
#' sets present, so a run differing only by seed reads
#' "suitability_trunc, seed 123" rather than repeating shared parameters.
#'
#' Virtual sets also always show sampling and truncation. Their layer is
#' just "virtual", so unlike a raster layer name it says nothing about how
#' the points were drawn. Sets drawn with replacement always say so.
#'
#' @param occ_list Named list of point set data frames.
#'
#' @returns A named character vector: names are labels, values are keys.
#'
#' @noRd
occ_set_labels <- function(occ_list){

  if(length(occ_list) == 0) return(character(0))

  meta <- lapply(occ_list, function(df){
    m <- setNames(lapply(occ_set_fields,
                         function(f) as.character(occ_meta(df, f, "NA"))),
                  occ_set_fields)

    # Same label the downloads use, including the fallback for older sets
    samp <- occ_sampling(df)
    m$sampling <- if(is.na(samp)) "NA" else samp
    m
  })

  varies <- vapply(occ_set_fields, function(f){
    length(unique(vapply(meta, function(m) m[[f]], character(1)))) > 1
  }, logical(1))

  show <- unique(c("layer", occ_set_fields[varies]))

  labs <- vapply(meta, function(m){

    show_set <- if(identical(m$mode, "virtual")){
      unique(c("layer", "sampling", "truncate", show))
    } else {
      show
    }

    if(identical(m$replace, "TRUE")) show_set <- unique(c(show_set, "replace"))

    parts <- vapply(show_set, function(f){
      v <- m[[f]]
      switch(f,
             "layer" = v,
             "n_occ" = paste0("n = ", v),
             "seed" = paste0("seed ", v),
             "sampling" = v,
             "strict" = if(identical(v, "TRUE")) "strict" else "not strict",
             "replace" = if(identical(v, "TRUE")) "with repl." else "no repl.",
             "mask" = if(identical(v, "none")) "no mask" else paste0("mask: ", v),
             "truncate" = if(identical(v, "TRUE")){
               "truncated"
             } else if(identical(v, "FALSE")){
               "not truncated"
             } else {
               v
             },
             v)
    }, character(1))

    # The name of a biased layer already ends in _biased, so the label is not
    # repeated
    parts <- parts[parts != occ_sampling_biased]
    paste(parts, collapse = ", ")
  }, character(1))


  # Names are what the user sees, values are the keys
  setNames(names(occ_list), labs)
}


# VISIBILITY --------------------------------------------------------------

# Point sets currently drawn in the plots. Keys are prefixed with the
# ellipsoid id, since two ellipsoids can produce sets with identical
# parameter signatures.
occ_visible <- reactiveVal(character(0))


# Builds a visibility key. Kept as a function so the separator lives in
# one place.
occ_vis_key <- function(ell_id, set) paste0(ell_id, "::", set)


# Panels stay readable up to a 2x2 grid
OCC_MAX_VISIBLE <- 4L


# GENERATE ----------------------------------------------------------------

#' Sample data points for one ellipsoid across several layers
#'
#' Each layer is pulled from either the prediction or the biased prediction.
#' Biased layers go to sample_biased_data(), which already carries the
#' sampling weights in the surface itself and so takes no sampling strategy
#' or method. Unbiased layers go to sample_data().
#'
#' @param ell_id Ellipsoid id.
#' @param pred_list Named list of unbiased prediction SpatRasters.
#' @param biased_list Named list of biased prediction SpatRasters.
#' @param layers Character vector of layer names to sample from.
#' @param n_occ Number of data points to draw per layer.
#' @param sampling One of "centroid", "edge", or "uniform". Unbiased only.
#' @param strict Logical, or NULL to let the function auto-detect.
#' @param sampling_mask Optional SpatRaster restricting where points fall.
#'   Raster predictions only.
#' @param seed Integer random seed.
#' @param replace Logical. Whether a cell can be drawn more than once.
#' @param var_names The ellipsoid's variable names. Used for table
#'   predictions, to pick the environmental columns kept in the result.
#'
#' @details A session built on a table that could not be turned into a raster
#'   predicts onto that table, so its prediction is a data frame. sample_data()
#'   takes those as well. The points then carry the environmental values, plus
#'   the coordinate columns when the table has them, and no mask applies.
#'
#' @returns A named list of data frames, one per layer that succeeded. Each
#'   carries a "biased" attribute recording which function produced it.
#'   Raster predictions give x and y, table predictions give the
#'   environmental values.
#'
#' @noRd
generate_occ_for_ell <- function(ell_id, pred_list, biased_list,
                                 layers, n_occ, sampling,
                                 strict, sampling_mask, seed = 123L,
                                 replace = FALSE, var_names = NULL){

  results <- list()

  for(layer in layers){

    pred <- pred_list[[ell_id]]
    bias <- biased_list[[ell_id]]

    # Biased list checked first, since a biased layer name never appears
    # in the unbiased stack
    is_biased <- !is.null(bias) && inherits(bias, "SpatRaster") &&
      layer %in% names(bias)

    source_rast <- if(is_biased){
      bias
    } else if(!is.null(pred) && inherits(pred, "SpatRaster") &&
              layer %in% names(pred)){
      pred
    } else {
      NULL
    }

    # Table prediction, sampled row by row. pred_as_df() puts
    # back the coordinate columns when the background table has them.
    is_table <- !is_biased && is.data.frame(pred) && layer %in% names(pred)

    if(is.null(source_rast) && !is_table){
      message("Layer '", layer, "' not found for ", ell_id, ". Skipping.")
      next
    }

    occ <- if(is_biased){

      tryCatch(
        sample_biased_data(n = n_occ,
                           prediction = source_rast,
                           prediction_layer = layer,
                           sampling_mask = sampling_mask,
                           seed = seed,
                           strict = strict,
                           replace = replace,
                           verbose = FALSE),
        error = function(e){
          message("Biased generate failed for ", ell_id, " (", layer, "): ", e$message)
          NULL
        }
      )

    } else {

      method <- if(grepl("mahalanobis", layer, ignore.case = TRUE)){
        "mahalanobis"
      } else {
        "suitability"
      }

      tryCatch(
        withCallingHandlers(
          sample_data(n = n_occ,
                      prediction = if(is_table) pred_as_df(pred) else source_rast,
                      prediction_layer = layer,
                      sampling = sampling,
                      method = method,
                      sampling_mask = if(is_table) NULL else sampling_mask,
                      seed = seed,
                      strict = strict,
                      replace = replace,
                      verbose = FALSE),
          warning = notify_warning
        ),
        error = function(e){
          message("Generate failed for ", ell_id, " (", layer, "): ", e$message)
          NULL
        }
      )
    }

    if(!is.null(occ)){

      out <- if(is_table){
        keep <- intersect(c(pred_xy_cols(names(occ)), var_names), names(occ))
        occ[, keep, drop = FALSE]
      } else {
        occ[, c("x", "y"), drop = FALSE]
      }

      attr(out, "biased") <- is_biased
      results[[layer]] <- out
    }
  }

  results
}


#' Sample virtual data points directly from an ellipsoid
#'
#' Virtual mode has no prediction surface and no geography, so points come
#' from virtual_data(), which draws from the multivariate normal defined by
#' the ellipsoid's centroid and covariance. The result is environmental
#' values only, with no coordinates.
#'
#' @param ell A nicheR_ellipsoid object.
#' @param n Number of points to generate.
#' @param truncate Logical, constrain points within the confidence limit.
#' @param sampling One of "centroid", "edge", or "uniform". The latter two
#'   require truncate = TRUE.
#' @param seed Integer random seed.
#'
#' @returns A data frame of environmental values, or NULL on failure.
#'
#' @noRd
generate_virtual_for_ell <- function(ell, n, truncate, sampling, seed = 123L){

  # virtual_data enforces this too, but failing here gives a clearer message
  if(sampling %in% c("edge", "uniform") && !isTRUE(truncate)){
    message("Sampling '", sampling, "' requires truncation.")
    return(NULL)
  }

  res <- tryCatch(
    virtual_data(object = ell,
                 n = n,
                 truncate = truncate,
                 sampling = sampling,
                 seed = seed),
    error = function(e){
      message("Virtual generate failed: ", e$message)
      NULL
    }
  )

  if(is.null(res)) return(NULL)

  as.data.frame(res)
}
