# Title: General helpers

# Description: Reading inputs and showing package warnings. Used by every tab.

# Date last updated: 12/21/2026


# INPUTS ------------------------------------------------------------------

#' Read a plot input with a NULL-safe default
#'
#' Reads `input` from the server environment.
#'
#' @param id Input id.
#' @param default Value returned when the input has not reported yet.
#'
#' @returns The input value, or `default`.
#'
#' @noRd
get_input <- function(id, default){
  if(!is.null(input[[id]])){
    input[[id]]
  } else {
    default
  }
}


# WARNINGS ----------------------------------------------------------------

#' Show a package warning as a notification
#'
#' A normal R warning only reaches the console, so the user of the app would
#' not see it. The id keeps the same message from showing more than once.
#'
#' @param w A warning condition.
#'
#' @noRd
notify_warning <- function(w){
  msg <- conditionMessage(w)

  # Expected in a session built on a table with no coordinates
  if(!grepl("missing 'x' and 'y'", msg, fixed = TRUE)){
    showNotification(msg, type = "warning", duration = 10,
                     id = gsub("[^A-Za-z0-9]", "", msg))
  }

  invokeRestart("muffleWarning")
}
