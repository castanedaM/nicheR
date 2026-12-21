# Title: Ellipsoid helpers

# Description: Ids, lineage, the ellipsoid in use, and the starting values for
# the ranges and covariances.

# Date last updated: 12/21/2026


# IDENTITY ----------------------------------------------------------------

#' Session-level ellipsoid counter
#'
#' Incremented every time an ellipsoid is tagged. Saved and restored with
#' the session so ids never collide after a reload.
#'
#' @noRd
ell_id_counter <- reactiveVal(0L)


#' Generate the next ellipsoid id
#'
#' Increments the session counter as a side effect.
#'
#' @returns A character id of the form "E3_060826".
#'
#' @noRd
make_ell_id <- function(){
  n <- ell_id_counter() + 1L
  ell_id_counter(n)
  paste0("E", n, "_", format(Sys.time(), "%d%m%y"))
}


#' Give an ellipsoid a fresh id and name
#'
#' The default name is read after make_ell_id() has already incremented the
#' counter, so the number in the name matches the number in the id.
#'
#' @param ell A nicheR_ellipsoid object.
#' @param name Optional name. Defaults to "ellipsoid_<n>".
#'
#' @returns The ellipsoid with ell_id and ell_name set.
#'
#' @noRd
tag_ellipsoid <- function(ell, name = NULL){
  ell$ell_id <- make_ell_id()
  ell$ell_name <- if(is.null(name)) paste0("ellipsoid_", ell_id_counter()) else name
  ell
}


# LINEAGE -----------------------------------------------------------------

#' Resolve an ellipsoid's parent
#'
#' Reads session_data from the server environment. Note that list[[NULL]]
#' errors, so parent_id has to be checked before indexing.
#'
#' @param ell A nicheR_ellipsoid object, or NULL.
#'
#' @returns The parent ellipsoid, or NULL if it has none or the parent has
#'   been deleted.
#'
#' @noRd
ell_parent <- function(ell){

  if(is.null(ell)) return(NULL)

  pid <- ell$parent_id
  if(is.null(pid) || !nzchar(pid)) return(NULL)
  if(!pid %in% names(session_data$ellipsoid_list)) return(NULL)

  session_data$ellipsoid_list[[pid]]
}


#' Find the state a reset returns to
#'
#' A copy resets to its parent; an ellipsoid with no parent resets to what
#' its own ranges produce, which is zero covariance and the centroid at the
#' range midpoint. Reads session_data from the server environment.
#'
#' @param ell A nicheR_ellipsoid object.
#'
#' @returns A nicheR_ellipsoid object, or NULL if neither source is available.
#'
#' @noRd
ell_reset_target <- function(ell){

  parent <- ell_parent(ell)
  if(!is.null(parent)) return(parent)

  inputs <- ell$range_inputs
  if(is.null(inputs)) return(NULL)

  range_df <- as.data.frame(rbind(unlist(inputs$min), unlist(inputs$max)),
                            row.names = c("min", "max"))

  tryCatch(build_ellipsoid(ranges = range_df, cl = ell$cl, verbose = FALSE),
           error = function(e) NULL)
}


#' Label for the centroid reset link
#'
#' @param ell A nicheR_ellipsoid object.
#'
#' @returns A character label naming the parent, or a generic fallback.
#'
#' @noRd
ell_reset_label <- function(ell){
  parent <- ell_parent(ell)
  if(!is.null(parent)) paste0("Reset to ", parent$ell_name) else "Reset to original"
}


#' Lineage label shown in the ellipsoid library
#'
#' @param ell A nicheR_ellipsoid object.
#'
#' @returns "from <parent name>", or "root" when it has no parent.
#'
#' @noRd
ell_lineage_label <- function(ell){
  parent <- ell_parent(ell)
  if(!is.null(parent)) paste0("from ", parent$ell_name) else "root"
}


# ELLIPSOID IN USE --------------------------------------------------------

# Bumped whenever a different ellipsoid enters the working slot. The panels
# below depend on this instead of current_ellipsoid, so editing a slider
# does not tear down the panel holding that slider.
ell_slot <- reactiveVal(0L)


# Puts an ellipsoid into the working slot. Lineage lives on the ellipsoid
# itself as parent_id, so nothing else needs to be tracked here.
# Bumping ell_slot is what makes the isolated panels rebuild.
set_working_ellipsoid <- function(ell, mode = "edit"){

  session_data$current_ellipsoid <- ell
  ell_mode(mode)

  ell_slot(ell_slot() + 1L)

  covariance_set(FALSE)
  centroid_set(FALSE)
}


# Empties the working slot. Separate from the above so every caller goes
# through one of the two and ell_slot can never be missed.
clear_working_ellipsoid <- function(){

  session_data$current_ellipsoid <- NULL
  ell_mode("edit")

  ell_slot(ell_slot() + 1L)

  covariance_set(FALSE)
  centroid_set(FALSE)
}


# RANGES AND COVARIANCES --------------------------------------------------

#' Default values for the range panel
#'
#' Prefers the stored range inputs of the working ellipsoid, then quartiles
#' of the background data, then a plain 0 to 1 scale for virtual mode. Reads
#' session_data from the server environment.
#'
#' @param vars Character vector of variable names.
#' @param has_bg_df Logical, whether background data is available.
#'
#' @returns A list with min, max, mean, sd, expand_min, and expand_max, each
#'   a named list over `vars`.
#'
#' @noRd
build_range_defaults <- function(vars, has_bg_df){

  if(!is.null(session_data$session_range)){
    return(session_data$session_range)
  }

  zeros <- setNames(as.list(rep(0, length(vars))), vars)
  ones <- setNames(as.list(rep(1, length(vars))), vars)

  if(has_bg_df){
    q <- round(apply(session_data$bg_df[, vars, drop = FALSE], 2,
                     quantile, na.rm = TRUE), 2)

    return(list(min = as.list(q[2, ]),
                max = as.list(q[4, ]),
                mean = as.list((q[2, ] + q[4, ]) / 2),
                sd = as.list((q[4, ] - q[2, ]) / 4),
                expand_min = zeros,
                expand_max = zeros))
  }

  list(min = zeros,
       max = ones,
       mean = zeros,
       sd = ones,
       expand_min = zeros,
       expand_max = zeros)
}


#' Pairwise covariances as a flat named vector
#'
#' Values are ordered to match the covariance sliders.
#'
#' @param ell A nicheR_ellipsoid object, or NULL.
#'
#' @returns A named numeric vector of upper-triangle covariances, or NULL.
#'
#' @noRd
cov_upper <- function(ell){
  if(is.null(ell)) return(NULL)
  pairs <- t(combn(ell$var_names, 2))
  setNames(sapply(seq_len(nrow(pairs)),
                  function(i) ell$cov_matrix[pairs[i, 1], pairs[i, 2]]),
           apply(pairs, 1, paste, collapse = "-"))
}
