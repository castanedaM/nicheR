# Title: Prediction helpers

# Description: Names of the prediction layers, and predictions as tables.

# Date last updated: 12/21/2026


# LAYERS ------------------------------------------------------------------

# Coordinate columns, matched with the same patterns the data tab uses
pred_xy_cols <- function(nms){
  nms[grepl(X_COL_PATTERN, nms, ignore.case = TRUE) |
        grepl(Y_COL_PATTERN, nms, ignore.case = TRUE)]
}


# Prediction layers, meaning everything predict() added. The environmental
# variables and coordinates that keep_data carries along are left out.
pred_layer_names <- function(pred, ell){
  nms <- names(pred)
  setdiff(nms, c(ell$var_names, pred_xy_cols(nms)))
}


#' Output layers present in a stored prediction
#'
#' Coordinates and predictor variables are dropped, leaving only what predict()
#' added. With keep_data = TRUE the predictors are stacked in front of the
#' outputs, so this filter is what separates the two.
#'
#' @param pred A stored prediction, SpatRaster or data frame.
#' @param ell The ellipsoid it belongs to.
#'
#' @returns A character vector.
#'
#' @noRd
report_pred_layer_names <- function(pred, ell){
  if(is.null(pred)) return(character(0))
  nms <- if(inherits(pred, "SpatRaster")) names(pred) else colnames(pred)
  setdiff(nms, c("x", "y", ell$var_names))
}


# TABLES ------------------------------------------------------------------

# The prediction as a data frame with x and y always first. A raster
# prediction gets its cell coordinates. A data frame prediction came from
# bg_df without coordinates, so they are taken back from bg_df by row.
pred_as_df <- function(pred){

  if(inherits(pred, "SpatRaster")){
    # na.rm = NA drops only cells that are NA in every layer, so the
    # truncated layers keep their NAs inside the background
    return(terra::as.data.frame(pred, xy = TRUE, na.rm = NA))
  }

  df <- as.data.frame(pred)
  if(length(pred_xy_cols(names(df))) >= 2) return(df)

  bg <- session_data$bg_df
  x_col <- names(bg)[grepl(X_COL_PATTERN, names(bg), ignore.case = TRUE)][1]
  y_col <- names(bg)[grepl(Y_COL_PATTERN, names(bg), ignore.case = TRUE)][1]

  if(!is.na(x_col) && !is.na(y_col) && nrow(bg) == nrow(df)){
    df <- cbind(bg[, c(x_col, y_col), drop = FALSE], df)
  }

  df
}
