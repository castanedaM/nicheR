# Title: File helpers

# Description: Reading uploaded files and opening the device for plot exports.

# Date last updated: 12/21/2026


# READ --------------------------------------------------------------------

#' Read a raster file and return a SpatRaster
#'
#' @param path File path to read from.
#' @param ext Lowercase file extension, one of tif, tiff, or rds.
#'
#' @returns A SpatRaster.
#'
#' @noRd
load_raster_file <- function(path, ext){

  obj <- switch(ext,
                "tif" = terra::rast(path),
                "tiff" = terra::rast(path),
                "rds" = readRDS(path),
                stop("Unsupported file type: ", ext))

  if(!inherits(obj, c("SpatRaster", "RasterStack", "RasterBrick", "RasterLayer"))){
    stop("File does not contain a raster object. Found class: ",
         paste(class(obj), collapse = ", "))
  }

  # Convert raster package objects to terra if needed
  if(inherits(obj, c("RasterStack", "RasterBrick", "RasterLayer"))){
    obj <- terra::rast(obj)
  }

  obj
}


#' Read a tabular file and return a data frame
#'
#' @param path File path to read from.
#' @param ext Lowercase file extension, one of csv or rds.
#'
#' @returns A data frame.
#'
#' @noRd
load_df_file <- function(path, ext){

  obj <- switch(ext,
                "csv" = read.csv(path),
                "rds" = readRDS(path),
                stop("Unsupported file type: ", ext))

  if(!inherits(obj, c("data.frame", "tbl_df", "tbl"))){
    stop("File does not contain a data frame. Found class: ",
         paste(class(obj), collapse = ", "))
  }

  obj <- as.data.frame(obj)

  # write.csv() saves the row names by default, and they come back as a first
  # column named X. With another x column in the table, that one would be
  # taken as the longitude, so it is dropped.
  first <- obj[[1]]
  other_x <- grepl(X_COL_PATTERN, names(obj)[-1], ignore.case = TRUE)

  if(identical(names(obj)[1], "X") && any(other_x) && is.numeric(first) &&
     !anyNA(first) && all(first == round(first)) && !anyDuplicated(first)){
    obj <- obj[, -1, drop = FALSE]
  }

  obj
}


# EXPORT ------------------------------------------------------------------

#' Open a graphics device for a figure export
#'
#' Shared by every tab's export handler. The caller is responsible for
#' closing the device, normally with on.exit(dev.off()).
#'
#' @param file Output path supplied by downloadHandler.
#' @param ext One of "png", "pdf", or "svg".
#' @param w_val Width in `unit`.
#' @param h_val Height in `unit`.
#' @param unit One of "mm", "in", or "px".
#' @param res Resolution in dpi, used for png and for px conversion.
#' @param cex_val Base text scaling applied to every cex parameter.
#'
#' @returns Invisibly NULL. Called for the device side effect.
#'
#' @noRd
plot_open_device <- function(file, ext, w_val, h_val, unit, res, cex_val){

  if(is.null(unit)) unit <- "mm"
  if(is.null(w_val)) w_val <- 166
  if(is.null(h_val)) h_val <- 166
  if(is.null(res)) res <- 300
  if(is.null(cex_val)) cex_val <- 1

  to_inches <- function(val){
    switch(unit, "mm" = val / 25.4, "in" = val, "px" = val / res)
  }
  to_px <- function(val){
    switch(unit,
           "mm" = round(val / 25.4 * res),
           "in" = round(val * res),
           "px" = round(val))
  }

  if(ext == "png"){
    png(file, width = to_px(w_val), height = to_px(h_val), res = res)
  } else if(ext == "pdf"){
    pdf(file, width = to_inches(w_val), height = to_inches(h_val))
  } else if(ext == "svg"){
    svg(file, width = to_inches(w_val), height = to_inches(h_val))
  }

  # Set every cex parameter so individual plot calls do not override them
  par(cex = cex_val,
      cex.axis = cex_val,
      cex.lab = cex_val,
      cex.main = cex_val * 1.1,
      cex.sub = cex_val * 0.9)
}
