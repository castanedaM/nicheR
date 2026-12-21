# Title: Build Tab Server Script

# Description: This script includes the code for the range, confidence level,
# covariance, and centroid mover logic, plus the ellipsoid library and the
# export of single ellipsoids. Functions from nicheR: build_ellipsoid(),
# ellipsoid_calculator(), update_ellipsoid_covariance(),
# update_ellipsoid_centroid(), ranges_from_data(), ranges_from_stats(),
# save_nicheR()

# Author: Mariana Castaneda-Guzman

# Date last updated: 10/06/2026


# DEBUG -------------------------------------------------------------------

# Which ellipsoid the covariance sliders currently on screen belong to.
# Set when they render, checked before any slider value is applied.
cov_owner <- reactiveVal(NULL)

# Step of each covariance slider, set when they render. Half a step is the
# tolerance for "the user moved this one", since the slider snaps its value
# to the step grid and reports something slightly off the stored value.
cov_steps <- reactiveVal(NULL)

# Which ellipsoid the centroid sliders currently on screen belong to
centroid_owner <- reactiveVal(NULL)

# Same as cov_steps, for the centroid sliders
centroid_steps <- reactiveVal(NULL)

# Which ellipsoid the confidence level box currently on screen belongs to
cl_owner <- reactiveVal(NULL)

# cov_upper(), the pairwise covariances in slider order, lives in helpers.R

# REACTIVE VALUES ---------------------------------------------------------

covariance_set <- reactiveVal(FALSE)
centroid_set <- reactiveVal(FALSE)
ell_mode <- reactiveVal("edit")

# Set by the session loader when it changes vars, so the observer that
# empties the slot on a change of variables lets that one change through
vars_reset_skip <- reactiveVal(FALSE)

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

# TRUE when the working ellipsoid is not in the library, or differs from the
# copy stored there (edited but not updated)
ell_has_unsaved <- function(ell){
  if(is.null(ell)) return(FALSE)
  saved <- session_data$ellipsoid_list[[ell$ell_id]]
  is.null(saved) || !identical(saved, ell)
}

# Puts the value, min and max of a slider on multiples of step, so the slider
# has nothing to snap and reports back what it was drawn with
snap_down <- function(x, step) floor(x / step + 1e-9) * step
snap_up <- function(x, step) ceiling(x / step - 1e-9) * step
snap_near <- function(x, step) round(x / step) * step

carry_ell_meta <- function(new_ell, old_ell){
  new_ell$ell_id <- old_ell$ell_id
  new_ell$ell_name <- old_ell$ell_name
  new_ell$parent_id <- old_ell$parent_id
  new_ell$range_method <- old_ell$range_method
  new_ell$range_inputs <- old_ell$range_inputs
  new_ell
}

# RANGES ------------------------------------------------------------------

output$build_range_method_choice_ui <- renderUI({

  req(session_data$vars)

  ell_slot()

  ell <- isolate(session_data$current_ellipsoid)
  is_view <- identical(ell_mode(), "view")

  # Read-only range table, shared by view mode and edit mode. Ranges are only
  # editable while the slot is empty, changing them later goes through
  # Create new ellipsoid in the library.
  #
  # The values are the ranges the ellipsoid was built from, the same ones the
  # range lines on the plot show. ell$ranges is only the fallback, for an
  # ellipsoid that carries no range_inputs: update_ellipsoid_centroid() shifts
  # it with the centroid, so after a move it no longer says what the
  # ellipsoid was built from.
  built_range <- function(v, row){
    val <- ell$range_inputs[[row]][[v]]
    if(is.null(val)) val <- ell$ranges[row, v]
    round(val, 2)
  }

  range_rows <- if(is.null(ell)){
    NULL
  } else {
    lapply(ell$var_names, function(v){
      fluidRow(
        column(width = 4, tags$span(v, class = "text-widget-inner")),
        column(width = 4, tags$span(built_range(v, "min"),
                                    class = "text-widget-inner text-center")),
        column(width = 4, tags$span(built_range(v, "max"),
                                    class = "text-widget-inner text-center"))
      )
    })
  }

  range_header <- fluidRow(
    column(width = 4, tags$span("Variable", class = "text-widget-title text-center")),
    column(width = 4, tags$span("Min", class = "text-widget-title text-center")),
    column(width = 4, tags$span("Max", class = "text-widget-title text-center"))
  )

  # View mode, ranges and cl are read-only
  if(is_view && !is.null(ell)){

    return(
      box(title = tags$span("Ranges", class = "text-section-header"),
          width = 12,
          collapsible = TRUE,
          collapsed = TRUE,
          p(instructions$build_view_only, class = "text-instruction"),
          range_header,
          range_rows,
          tags$hr(style = "margin: 8px 0;"),
          fluidRow(
            column(width = 5, tags$span("Ellipsoid confidence level",
                                        class = "text-widget-title")),
            column(width = 4, tags$span(ell$cl,
                                        class = "text-widget-inner text-center"))
          )
      )
    )
  }

  # cl belongs to the ellipsoid, not to a range method, so it lives here
  # rather than inside build_range_method_ui. That panel only exists once a
  # method is picked, and the radio comes back unselected every time a new
  # ellipsoid enters the slot.
  cl_owner(if(is.null(ell)) NULL else ell$ell_id)

  cl_row <- fluidRow(
    column(width = 5,
           tags$div(class = "tooltip-label-row",
                    tags$span("Ellipsoid confidence level",
                              class = "text-widget-title"),
                    tags$span(icon("circle-info"),
                              title = instructions$build_cl_ell_tooltip,
                              class = "tooltip-icon"))),
    column(width = 4,
           numericInput(inputId = "build_cl_ell",
                        label = NULL,
                        value = if(is.null(ell)) 0.95 else ell$cl,
                        min = 0.5, max = 0.999,
                        step = 0.01))
  )

  # Edit mode with an ellipsoid in the slot. The ranges are fixed, the way out
  # is Create new ellipsoid in the library. Open by default, since cl is now
  # the only thing in here the user can still change.
  if(!is.null(ell)){

    return(
      box(title = tags$span("Ranges", class = "text-section-header"),
          width = 12,
          collapsible = TRUE,
          collapsed = FALSE,
          p(instructions$build_range_locked, class = "text-instruction"),
          range_header,
          range_rows,
          tags$hr(style = "margin: 8px 0;"),
          cl_row
      )
    )
  }

  # Empty slot, pick a method and build. Open, so after Create new ellipsoid
  # the user starts right here.
  box(title = tags$span("Ranges", class = "text-section-header"),
      width = 12,
      collapsible = TRUE,
      collapsed = FALSE,
      p(instructions$build_range_intro, class = "text-instruction"),
      tags$hr(style = "margin: 8px 0;"),
      cl_row,
      br(),
      p(instructions$build_range_choice, class = "text-instruction"),
      radioButtons("build_range_method_choice",
                   label = tagList(tags$span("Select how to define the ranges for your ellipsoid ",
                                             class = "text-widget-title"),
                                   tags$span(icon("circle-info"),
                                             title = paste0("Manual: ",
                                                            instructions$build_range_manual_tooltip, "\n",
                                                            "Stats: ",
                                                            instructions$build_range_stats_tooltip, "\n",
                                                            "Data: ",
                                                            instructions$build_range_data_tooltip),
                                             class = "tooltip-icon")),
                   choiceNames = list(tags$span("Manual", class = "text-widget-inner"),
                                      tags$span("From Data", class = "text-widget-inner"),
                                      tags$span("From Stats", class = "text-widget-inner")),
                   choiceValues = c("man", "df", "stats"),
                   selected = character(0)),
      uiOutput("build_range_method_ui")
  )
})

output$build_range_method_ui <- renderUI({

  req(input$build_range_method_choice, session_data$vars)

  vars <- session_data$vars

  # No background data in virtual mode, defaults fall back to a standard scale
  has_bg_df <- !is.null(session_data$bg_df)

  # This panel only renders when the slot is empty, so the button is always
  # the first build. Rebuilding in place is gone, ranges change through
  # Create new ellipsoid.
  build_label <- "Initialize Ellipsoid"

  build_btn <- fluidRow(
    column(width = 12,
           div(class = "action-btn-row",
               actionButton("build_init_ell_btn",
                            build_label,
                            class = "btn-continue"))
    )
  )

  reset_btn <- fluidRow(
    column(width = 12,
           actionLink("build_reset_ranges_link",
                      label = tagList(icon("rotate-left"), "Reset to defaults")))
  )

  dft_values <- build_range_defaults(vars, has_bg_df)

  switch(input$build_range_method_choice,

         "man" = {
           header <- fluidRow(
             column(width = 12,
                    p(instructions$build_range_manual,
                      class = "text-instruction")),
             column(width = 4,
                    tags$span("Variable", class = "text-widget-title text-center")),
             column(width = 4,
                    tags$span("Min", class = "text-widget-title text-center")),
             column(width = 4,
                    tags$span("Max", class = "text-widget-title text-center"))
           )

           var_rows <- lapply(vars, function(v){
             fluidRow(
               column(width = 4,
                      class = "var-label",
                      tags$span(v, class = "text-widget-inner")),
               column(width = 4,
                      numericInput(inputId = paste0("build_min_", v),
                                   label = NULL,
                                   value = dft_values$min[[v]],
                                   step = 0.5)),
               column(width = 4,
                      numericInput(inputId = paste0("build_max_", v),
                                   label = NULL,
                                   value = dft_values$max[[v]],
                                   step = 0.5))
             )
           })

           column(width = 12, header, var_rows, reset_btn, br(), build_btn)
         },

         "df" = {

           upload_row <- fluidRow(
             column(width = 12,
                    p(instructions$build_range_data, class = "text-instruction")),
             column(width = 12,
                    fileInput(inputId = "build_df_range_file",
                              label = tags$span("Choose CSV file with range data",
                                                class = "text-widget-title"),
                              multiple = FALSE,
                              accept = c("text/csv",
                                         "text/comma-separated-values",
                                         "text/plain",
                                         ".csv", ".rds")))
           )

           # The file is parsed by its own observer, this only reads the result
           obs_ranges <- NULL
           shared_vars <- character(0)

           if(!is.null(session_data$df_range)){
             shared_vars <- intersect(vars, colnames(session_data$df_range))
             obs_ranges <- lapply(shared_vars, function(v){
               list(min = round(min(session_data$df_range[, v], na.rm = TRUE), 2),
                    max = round(max(session_data$df_range[, v], na.rm = TRUE), 2))
             })
             names(obs_ranges) <- shared_vars
           }

           header1 <- fluidRow(
             column(width = 4,
                    tags$span("Variable", class = "text-widget-title text-center")),
             column(width = 4,
                    tags$span("Observed min", class = "text-widget-title text-center")),
             column(width = 4,
                    tags$span("Observed max", class = "text-widget-title text-center"))
           )

           header2 <- fluidRow(
             column(width = 4,
                    tags$span("Variable", class = "text-widget-title text-center")),
             column(width = 4,
                    tags$div(class = "tooltip-label-row",
                             tags$span("Expand min (%)",
                                       class = "text-widget-title text-center"),
                             tags$span(icon("circle-info"),
                                       title = instructions$build_expand_range_tooltip,
                                       class = "tooltip-icon"))),
             column(width = 4,
                    tags$div(class = "tooltip-label-row",
                             tags$span("Expand max (%)",
                                       class = "text-widget-title text-center"),
                             tags$span(icon("circle-info"),
                                       title = instructions$build_expand_range_tooltip,
                                       class = "tooltip-icon")))
           )

           rows1 <- lapply(shared_vars, function(v){
             fluidRow(
               column(width = 4, class = "var-label",
                      tags$span(v, class = "text-widget-inner")),
               column(width = 4,
                      tags$span(format(obs_ranges[[v]]$min, nsmall = 2),
                                class = "text-widget-inner text-center")),
               column(width = 4,
                      tags$span(format(obs_ranges[[v]]$max, nsmall = 2),
                                class = "text-widget-inner text-center")))
           })

           rows2 <- lapply(shared_vars, function(v){
             fluidRow(
               column(width = 4, class = "var-label",
                      tags$span(v, class = "text-widget-inner")),
               column(width = 4,
                      numericInput(inputId = paste0("build_expand_min_df_", v),
                                   label = NULL,
                                   value = dft_values$expand_min[[v]],
                                   step = 5)),
               column(width = 4,
                      numericInput(inputId = paste0("build_expand_max_df_", v),
                                   label = NULL,
                                   value = dft_values$expand_max[[v]],
                                   step = 5))
             )
           })

           range_rows <- if(length(shared_vars) > 0){
             tagList(header1, rows1, br(), header2, rows2)
           } else {
             NULL
           }

           column(width = 12, upload_row, range_rows, reset_btn, br(), build_btn)
         },

         "stats" = {

           # Stats needs its own cl. This one is the normal interval that
           # becomes the ranges, it is not the ellipsoid cutoff, and editing
           # it is a range edit like any other.
           cl_row <- fluidRow(
             column(width = 5,
                    tags$div(class = "tooltip-label-row",
                             tags$span("Confidence level for ranges",
                                       class = "text-widget-title text-center"),
                             tags$span(icon("circle-info"),
                                       title = instructions$build_cl_interval_tooltip,
                                       class = "tooltip-icon"))),
             column(width = 4,
                    numericInput(inputId = "build_range_cl_stats",
                                 label = NULL,
                                 value = 0.95,
                                 min = 0, max = 1,
                                 step = 0.05))
           )

           header1 <- fluidRow(
             column(width = 12,
                    p(instructions$build_range_stats, class = "text-instruction")),
             column(width = 4,
                    tags$span("Variable", class = "text-widget-title text-center")),
             column(width = 4,
                    tags$span("Mean", class = "text-widget-title text-center")),
             column(width = 4,
                    tags$span("SD", class = "text-widget-title text-center"))
           )

           header2 <- fluidRow(
             column(width = 4,
                    tags$span("Variable", class = "text-widget-title text-center")),
             column(width = 4,
                    tags$div(class = "tooltip-label-row",
                             tags$span("Expand min (%)",
                                       class = "text-widget-title text-center"),
                             tags$span(icon("circle-info"),
                                       title = instructions$build_expand_range_tooltip,
                                       class = "tooltip-icon"))),
             column(width = 4,
                    tags$div(class = "tooltip-label-row",
                             tags$span("Expand max (%)",
                                       class = "text-widget-title text-center"),
                             tags$span(icon("circle-info"),
                                       title = instructions$build_expand_range_tooltip,
                                       class = "tooltip-icon")))
           )

           var_rows1 <- lapply(vars, function(v){
             fluidRow(
               column(width = 4, class = "var-label",
                      tags$span(v, class = "text-widget-inner")),
               column(width = 4,
                      numericInput(inputId = paste0("build_mean_", v),
                                   label = NULL,
                                   value = dft_values$mean[[v]],
                                   step = 0.5)),
               column(width = 4,
                      numericInput(inputId = paste0("build_sd_", v),
                                   label = NULL,
                                   value = dft_values$sd[[v]],
                                   step = 0.5))
             )
           })

           var_rows2 <- lapply(vars, function(v){
             fluidRow(
               column(width = 4, class = "var-label",
                      tags$span(v, class = "text-widget-inner")),
               column(width = 4,
                      numericInput(inputId = paste0("build_expand_min_stats_", v),
                                   label = NULL,
                                   value = dft_values$expand_min[[v]],
                                   step = 5)),
               column(width = 4,
                      numericInput(inputId = paste0("build_expand_max_stats_", v),
                                   label = NULL,
                                   value = dft_values$expand_max[[v]],
                                   step = 5))
             )
           })

           column(width = 12, header1, var_rows1, header2, var_rows2,
                  cl_row, reset_btn, br(), build_btn)
         }
  )
})

# Parses the uploaded range CSV once, outside any render function
observeEvent(input$build_df_range_file, {

  req(session_data$vars)

  ext <- tolower(tools::file_ext(input$build_df_range_file$name))

  df_range <- tryCatch(
    load_df_file(input$build_df_range_file$datapath, ext),
    error = function(e) NULL
  )

  if(is.null(df_range)){
    session_data$df_range <- NULL
    showNotification(instructions$build_range_file_unreadable,
                     type = "error", duration = 6)
    return()
  }

  shared_vars <- intersect(session_data$vars, colnames(df_range))

  if(length(shared_vars) != length(session_data$vars)){
    session_data$df_range <- NULL
    showNotification(instructions$build_range_file_mismatch,
                     type = "warning", duration = 8)
    return()
  }

  session_data$df_range <- df_range
})

# Collects the current range inputs and turns them into min/max bounds.
# Returns both the computed bounds and the raw inputs, so the raw inputs
# can be stored on the ellipsoid and restored when it is loaded again.
range_preview <- reactive({

  if(is.null(input$build_range_method_choice) || is.null(session_data$vars)){
    return(NULL)
  }

  vars <- session_data$vars
  zeros <- setNames(as.list(rep(0, length(vars))), vars)

  switch(input$build_range_method_choice,

         "man" = {
           mins <- setNames(sapply(vars, function(v) input[[paste0("build_min_", v)]]), vars)
           maxs <- setNames(sapply(vars, function(v) input[[paste0("build_max_", v)]]), vars)

           # Inputs may not have rendered yet, bail out instead of comparing
           # incompatible types
           if(!is.numeric(mins) || !is.numeric(maxs)) return(NULL)
           if(length(mins) != length(vars) || length(maxs) != length(vars)) return(NULL)
           if(any(is.na(mins)) || any(is.na(maxs))) return(NULL)
           if(any(maxs <= mins)) return(NULL)

           list(mins = mins,
                maxs = maxs,
                inputs = list(method = "man",
                              min = as.list(mins),
                              max = as.list(maxs),
                              mean = zeros,
                              sd = zeros,
                              expand_min = zeros,
                              expand_max = zeros))
         },

         "df" = {

           df_range <- session_data$df_range
           if(is.null(df_range)) return(NULL)

           expand_min <- setNames(sapply(vars, function(v){
             val <- input[[paste0("build_expand_min_df_", v)]]
             if(is.null(val) || is.na(val)) 0 else val
           }), vars)

           expand_max <- setNames(sapply(vars, function(v){
             val <- input[[paste0("build_expand_max_df_", v)]]
             if(is.null(val) || is.na(val)) 0 else val
           }), vars)

           ranges_df <- ranges_from_data(data = df_range[, vars, drop = FALSE],
                                         expand_min = as.list(expand_min),
                                         expand_max = as.list(expand_max))

           list(mins = ranges_df["min", ],
                maxs = ranges_df["max", ],
                inputs = list(method = "df",
                              min = as.list(ranges_df["min", ]),
                              max = as.list(ranges_df["max", ]),
                              mean = zeros,
                              sd = zeros,
                              expand_min = as.list(expand_min),
                              expand_max = as.list(expand_max)))
         },

         "stats" = {

           means <- setNames(sapply(vars, function(v) input[[paste0("build_mean_", v)]]), vars)
           sds <- setNames(sapply(vars, function(v) input[[paste0("build_sd_", v)]]), vars)

           if(!is.numeric(means) || !is.numeric(sds)) return(NULL)
           if(any(is.na(means)) || any(is.na(sds))) return(NULL)
           if(any(sds <= 0)) return(NULL)

           expand_min <- setNames(sapply(vars, function(v){
             val <- input[[paste0("build_expand_min_stats_", v)]]
             if(is.null(val) || is.na(val)) 0 else val
           }), vars)

           expand_max <- setNames(sapply(vars, function(v){
             val <- input[[paste0("build_expand_max_stats_", v)]]
             if(is.null(val) || is.na(val)) 0 else val
           }), vars)

           cl <- if(!is.null(input$build_range_cl_stats)) input$build_range_cl_stats else 0.95

           # This runs on every edit, so the warning is kept and shown once,
           # when the ellipsoid is built
           note <- NULL
           range_stats <- withCallingHandlers(
             ranges_from_stats(mean = means, sd = sds, cl = cl,
                               expand_min = as.list(expand_min),
                               expand_max = as.list(expand_max)),
             warning = function(w){
               note <<- conditionMessage(w)
               invokeRestart("muffleWarning")
             })

           list(mins = range_stats["min", ],
                maxs = range_stats["max", ],
                note = note,
                inputs = list(method = "stats",
                              min = as.list(range_stats["min", ]),
                              max = as.list(range_stats["max", ]),
                              mean = as.list(means),
                              sd = as.list(sds),
                              expand_min = as.list(expand_min),
                              expand_max = as.list(expand_max),
                              cl = cl))
         }
  )
})

observeEvent(input$build_reset_ranges_link, {

  req(input$build_range_method_choice, session_data$vars)

  vars <- session_data$vars

  dft_values <- build_range_defaults(vars, !is.null(session_data$bg_df))

  switch(input$build_range_method_choice,

         "man" = {
           lapply(vars, function(v){
             updateNumericInput(session, paste0("build_min_", v),
                                value = dft_values$min[[v]])
             updateNumericInput(session, paste0("build_max_", v),
                                value = dft_values$max[[v]])
           })
         },

         "df" = {
           lapply(vars, function(v){
             updateNumericInput(session, paste0("build_expand_min_df_", v),
                                value = dft_values$expand_min[[v]])
             updateNumericInput(session, paste0("build_expand_max_df_", v),
                                value = dft_values$expand_max[[v]])
           })
         },

         "stats" = {
           lapply(vars, function(v){
             updateNumericInput(session, paste0("build_mean_", v),
                                value = dft_values$mean[[v]])
             updateNumericInput(session, paste0("build_sd_", v),
                                value = dft_values$sd[[v]])
             updateNumericInput(session, paste0("build_expand_min_stats_", v),
                                value = dft_values$expand_min[[v]])
             updateNumericInput(session, paste0("build_expand_max_stats_", v),
                                value = dft_values$expand_max[[v]])
           })
         }
  )

  # Only the interval cl is reset here. The ellipsoid cl is not a range
  # input, so Reset to defaults leaves it alone.
  updateNumericInput(session, "build_range_cl_stats", value = 0.95)
})

# NEW ELLIPSOID -----------------------------------------------------------

# Empties the slot and sends the user to Ranges. Ranges and the library stay
# open, and the library shows that the new ellipsoid is not initialized yet.
start_new_ellipsoid <- function(){

  ell <- session_data$current_ellipsoid

  # An unsaved ellipsoid becomes unreachable the moment the slot is cleared,
  # so anything keyed to its id goes with it. A saved one keeps its entries,
  # the library still points at it.
  if(!is.null(ell) && !(ell$ell_id %in% names(session_data$ellipsoid_list))){
    session_data$ellipsoid_prediction_list[[ell$ell_id]] <- NULL
    session_data$ellipsoid_prediction_list_biased[[ell$ell_id]] <- NULL
  }

  clear_working_ellipsoid()

  session_data$session_range <- NULL
  session_data$df_range <- NULL

  # Scrolls to the Ranges box
  shinyjs::runjs("
    var box = document.getElementById('build_range_method_choice_ui');
    if(box) box.scrollIntoView({behavior: 'smooth', block: 'start'});
  ")

  showNotification("Define the ranges for the new ellipsoid, then click Initialize Ellipsoid.",
                   type = "message", duration = 5)
}

# Only asks first when something would be lost
observeEvent(input$build_new_ell_btn, {

  ell <- session_data$current_ellipsoid

  if(!ell_has_unsaved(ell)){
    start_new_ellipsoid()
    return()
  }

  is_saved <- ell$ell_id %in% names(session_data$ellipsoid_list)

  showModal(modalDialog(
    title = "Create new ellipsoid?",
    p(instructions$build_start_over, class = "text-instruction"),
    if(is_saved){
      p(paste0(ell$ell_name, " has changes that were not updated. ",
               "The library keeps the last updated version."),
        class = "text-muted-small")
    } else {
      p(paste0(ell$ell_name, " has not been saved, so it will be lost."),
        class = "text-muted-small")
    },
    footer = tagList(
      modalButton("Cancel"),
      actionButton("build_confirm_new_ell_btn",
                   "Yes, create new",
                   class = "btn-cancel")
    ),
    easyClose = FALSE
  ))
})

observeEvent(input$build_confirm_new_ell_btn, {
  removeModal()
  start_new_ellipsoid()
})

# Any change to the variable set (confirm, edit, switching input type) empties
# the slot through the one helper that bumps ell_slot. The data tab sets
# current_ellipsoid to NULL directly, which left the covariance and centroid
# panels showing the old ellipsoid, since they only redraw on ell_slot.
observeEvent(session_data$vars, {

  # Loading a session changes vars and then fills the slot itself, see
  # save_load_session.R. This runs right after, and without the flag it
  # would empty the slot that was just filled.
  if(isTRUE(vars_reset_skip())){
    vars_reset_skip(FALSE)
    return()
  }

  clear_working_ellipsoid()
}, ignoreNULL = FALSE, ignoreInit = TRUE)

# CONFIDENCE LEVEL --------------------------------------------------------

# cl only rescales the boundary. Sigma and the centroid go straight back to
# ellipsoid_calculator(), which is why this is applied live and never marks
# the ranges dirty.
observeEvent(input$build_cl_ell, {

  ell <- session_data$current_ellipsoid
  req(ell)
  req(!identical(ell_mode(), "view"))

  # The box on screen still belongs to a previous ellipsoid
  if(!identical(cl_owner(), ell$ell_id)){
    return()
  }

  cl <- input$build_cl_ell

  if(is.null(cl) || is.na(cl) || cl <= 0 || cl >= 1){
    return()
  }

  if(abs(cl - ell$cl) < 1e-8){
    return()
  }

  updated_ell <- tryCatch(
    ellipsoid_calculator(cov_matrix = ell$cov_matrix,
                         centroid = ell$centroid,
                         cl = cl,
                         verbose = FALSE),
    error = function(e){
      showNotification(paste("Confidence level update failed:", e$message),
                       type = "error", duration = 5)
      NULL
    }
  )

  req(updated_ell)

  # ellipsoid_calculator() does not carry ranges, build_ellipsoid() assigns
  # them afterwards. sigma is (max - min) / 6 and does not depend on cl, so
  # the ranges this ellipsoid was built from are still the right ones.
  updated_ell$ranges <- ell$ranges

  session_data$current_ellipsoid <- carry_ell_meta(updated_ell, ell)

}, ignoreNULL = TRUE, ignoreInit = TRUE)


# ELLIPSOID BUILD ---------------------------------------------------------

observeEvent(input$build_init_ell_btn, {

  req(session_data$vars)

  ranges <- range_preview()

  if(is.null(ranges)){
    showNotification(instructions$build_range_invalid,
                     type = "error", duration = 5)
    return()
  }

  vars <- session_data$vars
  range_df <- as.data.frame(rbind(unlist(ranges$mins), unlist(ranges$maxs)),
                            row.names = c("min", "max"))
  colnames(range_df) <- vars

  # The cl box is always on screen, so whatever it shows is what gets built.
  # A rebuild keeps the cl the user last set instead of dropping back to a
  # default, because the box is redrawn from the working ellipsoid.
  cl <- input$build_cl_ell

  if(is.null(cl) || is.na(cl) || cl <= 0 || cl >= 1){
    cl <- 0.95
  }

  new_ell <- tryCatch(
    build_ellipsoid(ranges = range_df, cl = cl, verbose = FALSE),
    error = function(e){
      showNotification(paste("Error building ellipsoid:", e$message),
                       type = "error", duration = 6)
      NULL
    }
  )

  req(new_ell)

  # Every build starts a new ellipsoid now. Rebuilding in place is gone,
  # ranges only change by starting over, and that empties the slot first.
  new_ell <- tag_ellipsoid(new_ell)

  # Store the range inputs so this ellipsoid can be reloaded and edited later
  new_ell$range_method <- ranges$inputs$method
  new_ell$range_inputs <- ranges$inputs

  session_data$session_range <- ranges$inputs

  # New ranges mean new geometry, so any inherited lineage no longer
  # describes this ellipsoid. It becomes its own root.
  new_ell$parent_id <- NULL

  set_working_ellipsoid(new_ell, mode = "edit")

  showNotification("Ellipsoid built successfully.",
                   type = "message", duration = 4)

  if(!is.null(ranges$note)){
    showNotification(ranges$note, type = "warning", duration = 10)
  }
})


# ELLIPSOID LIBRARY -------------------------------------------------------

output$build_ellipsoid_library_ui <- renderUI({

  cur_ell <- session_data$current_ellipsoid
  versions <- session_data$ellipsoid_list
  ids <- names(versions)

  # Shown once the variables are set, so it stays on screen after Create new
  # ellipsoid even when nothing has been saved yet
  req(session_data$vars)

  is_view <- identical(ell_mode(), "view")
  is_saved <- !is.null(cur_ell) && !is.null(cur_ell$ell_id) &&
    cur_ell$ell_id %in% ids

  # Working slot, the ellipsoid every plot and every downstream tab uses.
  # When the slot is empty, the same green band says the new ellipsoid still
  # has to be initialized in Ranges, with no buttons.
  working_row <- if(is.null(cur_ell)){
    fluidRow(
      class = "ell-row",
      style = "background: #f0f7f0; border-radius: 4px; margin-bottom: 6px; padding: 4px 0;",
      column(width = 12,
             tags$span(icon("pen"),
                       tags$span(paste0(" ", instructions$build_library_new),
                                 class = "text-widget-inner",
                                 style = "color: #097a21; font-weight: 500;")))
    )
  } else {
    fluidRow(
      class = "ell-row",
      style = "background: #f0f7f0; border-radius: 4px; margin-bottom: 6px; padding: 4px 0;",
      column(width = 4,
             tags$span(icon(if(is_view) "eye" else "pen"),
                       tags$span(paste0(" ", cur_ell$ell_name),
                                 class = "text-widget-inner",
                                 style = "color: #097a21; font-weight: 500;"),
                       tags$span(if(is_view) "(viewing)" else "(editing)",
                                 style = "font-size: 11px; color: #aaa;"))),
      column(width = 4,
             tags$span(ell_lineage_label(cur_ell),
                       style = "font-size: 11px; color: #aaa;")),
      column(width = 4,
             if(is_view){
               actionButton("build_exit_view_btn",
                            "Edit",
                            class = "btn-continue")
             } else if(is_saved){
               actionButton("build_update_ell_btn",
                            "Update",
                            class = "btn-continue")
             } else {
               actionButton("build_save_ell_btn",
                            "Save",
                            class = "btn-continue")
             })
    )
  }

  rows <- lapply(ids, function(id){

    ell <- versions[[id]]

    fluidRow(
      class = "ell-row",
      style = "padding: 2px 0;",
      column(width = 4,
             tags$span(ell$ell_name, class = "text-widget-inner"),
             tags$br(),
             tags$span(id, style = "font-size: 10px; color: #bbb;")),
      column(width = 4,
             tags$span(ell_lineage_label(ell),
                       style = "font-size: 11px; color: #aaa;")),
      column(width = 4,
             class = "ell-actions",
             tags$a(href = "#",
                    onclick = sprintf("Shiny.setInputValue('build_ell_view', '%s', {priority: 'event'}); return false;", id),
                    title = paste0("View ", ell$ell_name, " (read-only)"),
                    icon("eye")),
             tags$a(href = "#",
                    onclick = sprintf("Shiny.setInputValue('build_ell_edit', '%s', {priority: 'event'}); return false;", id),
                    title = paste0("Edit ", ell$ell_name),
                    icon("pen-to-square")),
             tags$a(href = "#",
                    onclick = sprintf("Shiny.setInputValue('build_ell_add', '%s', {priority: 'event'}); return false;", id),
                    title = paste0("New copy from ", ell$ell_name),
                    icon("plus")),
             tags$a(href = "#",
                    onclick = sprintf("Shiny.setInputValue('build_ell_export', '%s', {priority: 'event'}); return false;", id),
                    title = paste0("Export ", ell$ell_name),
                    icon("download")),
             tags$a(href = "#",
                    class = "ell-action-danger",
                    onclick = sprintf("Shiny.setInputValue('build_ell_delete', '%s', {priority: 'event'}); return false;", id),
                    title = paste0("Delete ", ell$ell_name),
                    icon("trash-can")))
    )
  })

  # Sits under the last ellipsoid, right above Continue. Hidden while the
  # slot is already empty, since the Ranges box is the way in then.
  new_ell_row <- if(!is.null(cur_ell)){
    tagList(
      tags$hr(style = "margin: 8px 0;"),
      fluidRow(
        column(width = 12, class = "btn-spaced",
               actionLink("build_new_ell_btn",
                          label = tagList(icon("plus"),
                                          "Create new ellipsoid")))
      )
    )
  }

  box(title = tags$span("Ellipsoid library", class = "text-section-header"),
      width = 12,
      collapsible = TRUE,
      collapsed = FALSE,
      p(instructions$build_library, class = "text-instruction"),

      working_row,
      tags$hr(style = "margin: 8px 0;"),

      if(length(ids) > 0){
        tagList(
          fluidRow(
            class = "ell-row",
            style = "padding: 2px 0;",
            column(width = 4, tags$span("Name", class = "text-widget-title text-center")),
            column(width = 4, tags$span("Details", class = "text-widget-title text-center")),
            column(width = 4, tags$span("Actions", class = "text-widget-title text-center"))
          ),
          tagList(rows)
        )
      } else {
        p(instructions$build_library_empty, class = "text-muted-small")
      },

      new_ell_row
  )
})

# View, read-only
observeEvent(input$build_ell_view, {

  ell <- session_data$ellipsoid_list[[input$build_ell_view]]
  req(ell)

  set_working_ellipsoid(ell, mode = "view")

  showNotification(paste0("Viewing ", ell$ell_name, ". Editing is locked."),
                   type = "message", duration = 3)
})

observeEvent(input$build_exit_view_btn, {

  req(session_data$current_ellipsoid)

  ell_mode("edit")
  ell_slot(ell_slot() + 1L)

  showNotification("Editing unlocked.", type = "message", duration = 3)
})

# Edit, loads a saved version back into the working slot
observeEvent(input$build_ell_edit, {

  ell <- session_data$ellipsoid_list[[input$build_ell_edit]]
  req(ell)

  # Range panel is restored before the slot changes, so the re-render
  # triggered by ell_slot already sees the right values
  if(!is.null(ell$range_inputs)){
    session_data$session_range <- ell$range_inputs
  }

  set_working_ellipsoid(ell, mode = "edit")

  showNotification(paste0(ell$ell_name, " loaded for editing."),
                   type = "message", duration = 3)
})

# Add, creates a new unsaved copy from any existing version
observeEvent(input$build_ell_add, {

  ell <- session_data$ellipsoid_list[[input$build_ell_add]]
  req(ell)

  new_ell <- tag_ellipsoid(ell)
  new_ell$parent_id <- ell$ell_id

  if(!is.null(ell$range_inputs)){
    session_data$session_range <- ell$range_inputs
  }

  set_working_ellipsoid(new_ell, mode = "edit")

  showNotification(paste0("New copy created from ", ell$ell_name, "."),
                   type = "message", duration = 3)
})

# Delete, asks first
observeEvent(input$build_ell_delete, {

  ell <- session_data$ellipsoid_list[[input$build_ell_delete]]
  req(ell)

  session_data$pending_ell_delete <- input$build_ell_delete

  n_children <- sum(vapply(session_data$ellipsoid_list, function(e){
    identical(e$parent_id, ell$ell_id)
  }, logical(1)))

  showModal(modalDialog(
    title = paste0("Delete ", ell$ell_name, "?"),
    p(instructions$build_delete_ell, class = "text-instruction"),
    if(n_children > 0){
      p(paste0(n_children, " ellipsoid(s) were copied from this one. ",
               "They will be kept, but will no longer have a parent."),
        class = "text-muted-small")
    },
    footer = tagList(
      modalButton("Cancel"),
      actionButton("build_confirm_ell_delete_btn",
                   "Yes, delete",
                   class = "btn-cancel")
    ),
    easyClose = FALSE
  ))
})

observeEvent(input$build_confirm_ell_delete_btn, {

  id <- session_data$pending_ell_delete
  req(id)

  nm <- session_data$ellipsoid_list[[id]]$ell_name

  removeModal()

  # Everything keyed to this ellipsoid goes with it, the same list the
  # Predict and Generate tabs clear
  session_data$ellipsoid_list[[id]] <- NULL
  session_data$ellipsoid_prediction_list[[id]] <- NULL
  session_data$prediction_settings[[id]] <- NULL
  session_data$ellipsoid_prediction_list_biased[[id]] <- NULL
  session_data$ellipsoid_point_sets_list[[id]] <- NULL
  session_data$pending_ell_delete <- NULL

  # Its point sets also leave the list of sets shown in the plots
  # (occ_visible is defined in generate_tab.R)
  occ_visible(grep(paste0("^", id, "::"), occ_visible(),
                   value = TRUE, invert = TRUE))

  # Copies of the deleted ellipsoid, captured before reparenting so the
  # message reports only what this delete changed
  orphaned <- names(session_data$ellipsoid_list)[
    vapply(session_data$ellipsoid_list,
           function(e) identical(e$parent_id, id), logical(1))]

  # orphans to say root
  session_data$ellipsoid_list <- lapply(session_data$ellipsoid_list, function(e){
    if(identical(e$parent_id, id)) e$parent_id <- NULL
    e
  })

  cur <- session_data$current_ellipsoid


  if(identical(cur$ell_id, id)){
    clear_working_ellipsoid()
    showNotification(paste0(nm, " deleted. Set ranges to build a new ellipsoid."),
                     type = "message", duration = 4)
    return()
  }

  if(identical(cur$parent_id, id)){
    cur$parent_id <- NULL
    session_data$current_ellipsoid <- cur
  }

  showNotification(paste0(nm, " deleted."),
                   type = "message", duration = 3)
})

# Save, names a new version
observeEvent(input$build_save_ell_btn, {

  req(session_data$current_ellipsoid)

  default_name <- session_data$current_ellipsoid$ell_name

  showModal(modalDialog(
    title = "Save ellipsoid version",
    p(instructions$build_save_ell_modal, class = "text-instruction"),
    textInput("build_ell_save_name",
              label = NULL,
              value = default_name,
              placeholder = default_name),
    tags$small("Max 30 characters.", class = "text-muted-small"),
    footer = tagList(
      modalButton("Cancel"),
      actionButton("build_confirm_save_ell_btn",
                   "Save",
                   class = "btn-save")
    ),
    easyClose = FALSE
  ))
})

# Saves the working ellipsoid to the library under a cleaned name. Shared by
# the Save modal and Save and continue. Returns the name used.
save_working_ellipsoid <- function(raw_name){

  ell_to_save <- session_data$current_ellipsoid

  if(is.null(raw_name) || !nzchar(trimws(raw_name))){
    raw_name <- ell_to_save$ell_name
  }

  clean_name <- gsub("\\s+", "_", trimws(raw_name))
  clean_name <- substr(clean_name, 1, 30)

  ell_to_save$ell_name <- clean_name

  session_data$ellipsoid_list[[ell_to_save$ell_id]] <- ell_to_save
  session_data$current_ellipsoid <- ell_to_save

  clean_name
}

observeEvent(input$build_confirm_save_ell_btn, {

  req(session_data$current_ellipsoid)

  clean_name <- save_working_ellipsoid(input$build_ell_save_name)

  removeModal()

  # Short message in the corner, no second modal to close
  showNotification(paste0(clean_name, " saved."),
                   type = "message", duration = 3)
})

# TRUE when updating would leave results that describe the old geometry.
# That takes both a change in the working ellipsoid's centroid, covariance or
# level from its saved copy, and a prediction, biased layer or point set
# made from that copy. Name and lineage are left out, they change nothing
# downstream.
ell_update_is_stale <- function(ell){

  id <- ell$ell_id
  saved <- session_data$ellipsoid_list[[id]]
  if(is.null(saved)) return(FALSE)

  changed <- !identical(saved$centroid, ell$centroid) ||
    !identical(saved$cov_matrix, ell$cov_matrix) ||
    !identical(saved$cl, ell$cl)

  has_results <- !is.null(session_data$ellipsoid_prediction_list[[id]]) ||
    !is.null(session_data$ellipsoid_prediction_list_biased[[id]]) ||
    length(session_data$ellipsoid_point_sets_list[[id]]) > 0

  changed && has_results
}

# Overwrites the saved copy with the working ellipsoid. Predictions, biased
# layers and point sets made from the old geometry are removed, since
# they no longer describe this ellipsoid. Shared by Update and Save and
# continue. Returns a sentence for the notification, empty when nothing was
# removed.
update_saved_ellipsoid <- function(ell){

  id <- ell$ell_id
  stale <- ell_update_is_stale(ell)

  session_data$ellipsoid_list[[id]] <- ell

  if(!stale) return("")

  session_data$ellipsoid_prediction_list[[id]] <- NULL
  session_data$prediction_settings[[id]] <- NULL
  session_data$ellipsoid_prediction_list_biased[[id]] <- NULL
  session_data$ellipsoid_point_sets_list[[id]] <- NULL

  occ_visible(grep(paste0("^", id, "::"), occ_visible(),
                   value = TRUE, invert = TRUE))

  paste0(" Its predictions, biased layers, and point sets came from ",
         "the previous version and were removed.")
}

# Update, overwrites a version already in the library. Asks first when that
# would remove results made from the previous version.
observeEvent(input$build_update_ell_btn, {

  ell <- session_data$current_ellipsoid
  req(ell)

  if(ell_update_is_stale(ell)){
    showModal(modalDialog(
      title = paste0("Update ", ell$ell_name, "?"),
      p(instructions$build_update_stale, class = "text-instruction"),
      footer = tagList(
        modalButton("Cancel"),
        actionButton("build_confirm_update_ell_btn",
                     "Yes, update",
                     class = "btn-cancel")
      ),
      easyClose = FALSE
    ))
    return()
  }

  update_saved_ellipsoid(ell)

  showNotification(paste0(ell$ell_name, " updated."),
                   type = "message", duration = 4)
})

observeEvent(input$build_confirm_update_ell_btn, {

  ell <- session_data$current_ellipsoid
  req(ell)

  removeModal()

  note <- update_saved_ellipsoid(ell)

  showNotification(paste0(ell$ell_name, " updated.", note),
                   type = "message", duration = 6)
})

# Button and UI to move to the next step
output$build_next_step_ui <- renderUI({

  req(length(session_data$ellipsoid_list) > 0)

  div(class = "action-btn-row",
      actionButton(inputId = "build_next_step_btn",
                   label = tagList("Continue",
                                   icon("arrow-right")),
                   class = "btn-save")
  )
})

go_to_next_tab <- function(){
  target <- if(identical(session_data$input_mode, "virtual")){
    "generate_tab"
  } else {
    "predict_tab"
  }

  updateTabItems(session, "sidebar_menu", selected = target)
}

# The next tabs read from the library, so the working ellipsoid only carries
# over if it was saved, or updated after its last edit
observeEvent(input$build_next_step_btn, {

  ell <- session_data$current_ellipsoid

  if(!ell_has_unsaved(ell)){
    go_to_next_tab()
    return()
  }

  is_saved <- ell$ell_id %in% names(session_data$ellipsoid_list)

  # A saved ellipsoid is updated under its own name. An unsaved one needs a
  # name, so the modal asks for it the same way the Save modal does.
  body <- if(is_saved){
    tagList(
      p(paste0(ell$ell_name, " has changes that were not updated. ",
               "If you continue without saving, those changes are discarded and ",
               "the last updated version is used."),
        class = "text-instruction"),
      if(ell_update_is_stale(ell)){
        p(instructions$build_update_stale, class = "text-muted-small")
      }
    )
  } else {
    tagList(
      p(paste0(ell$ell_name, " has not been saved. If you continue without ",
               "saving, it is discarded."),
        class = "text-instruction"),
      textInput("build_continue_save_name",
                label = NULL,
                value = ell$ell_name,
                placeholder = ell$ell_name),
      tags$small("Max 30 characters.", class = "text-muted-small")
    )
  }

  showModal(modalDialog(
    title = "Save before continuing?",
    body,
    footer = tagList(
      modalButton("Cancel"),
      actionButton("build_nosave_continue_btn",
                   "Don't save, continue",
                   class = "btn-cancel"),
      actionButton("build_save_continue_btn",
                   "Save and continue",
                   class = "btn-save")
    ),
    easyClose = FALSE
  ))
})

observeEvent(input$build_nosave_continue_btn, {

  ell <- session_data$current_ellipsoid
  lib <- session_data$ellipsoid_list

  # Downstream tabs read the working slot, so the unsaved version has to leave
  # it. A saved ellipsoid goes back to its library copy. An unsaved one is
  # dropped along with anything keyed to its id, and the slot falls back to
  # its parent, or to the last ellipsoid saved.
  if(!is.null(ell) && ell$ell_id %in% names(lib)){
    fallback <- lib[[ell$ell_id]]
  } else {
    if(!is.null(ell)){
      session_data$ellipsoid_prediction_list[[ell$ell_id]] <- NULL
      session_data$ellipsoid_prediction_list_biased[[ell$ell_id]] <- NULL
    }
    fallback <- if(!is.null(ell$parent_id) && ell$parent_id %in% names(lib)){
      lib[[ell$parent_id]]
    } else {
      lib[[length(lib)]]
    }
  }

  set_working_ellipsoid(fallback, mode = "edit")

  removeModal()
  showNotification(paste0("Changes discarded. Continuing with ",
                          fallback$ell_name, "."),
                   type = "message", duration = 4)
  go_to_next_tab()
})

observeEvent(input$build_save_continue_btn, {

  ell <- session_data$current_ellipsoid
  req(ell)

  if(ell$ell_id %in% names(session_data$ellipsoid_list)){
    msg <- paste0(ell$ell_name, " updated.", update_saved_ellipsoid(ell))
  } else {
    msg <- paste0(save_working_ellipsoid(input$build_continue_save_name), " saved.")
  }

  removeModal()
  showNotification(msg, type = "message", duration = 5)
  go_to_next_tab()
})


# ELLIPSOID EXPORT --------------------------------------------------------

# Default file name is the internal id plus today, so an exported file can
# always be traced back to the library entry it came from. The user can
# overwrite it in the modal.
ell_export_name <- function(ell){
  paste0(ell$ell_id, "_", format(Sys.Date(), "%Y%m%d"))
}

# The working ellipsoid may not be in the library yet, so fall back to it
ell_export_target <- function(id){
  ell <- session_data$ellipsoid_list[[id]]
  cur <- session_data$current_ellipsoid
  if(is.null(ell) && !is.null(cur) && identical(cur$ell_id, id)){
    ell <- cur
  }
  ell
}

observeEvent(input$build_ell_export, {

  ell <- ell_export_target(input$build_ell_export)
  req(ell)

  session_data$pending_ell_export <- input$build_ell_export

  showModal(modalDialog(
    title = paste0("Export ", ell$ell_name),
    p(instructions$build_export_ell, class = "text-instruction"),
    textInput("build_ell_export_name",
              label = NULL,
              value = ell_export_name(ell),
              placeholder = ell_export_name(ell)),
    tags$small("Saved as .rds. Letters, numbers, dashes and underscores only.",
               class = "text-muted-small"),
    footer = tagList(
      modalButton("Close"),
      downloadButton("build_ell_export_dl", "Download", class = "btn-save")
    ),
    easyClose = FALSE
  ))
})

output$build_ell_export_dl <- downloadHandler(

  filename = function(){
    ell <- ell_export_target(session_data$pending_ell_export)
    nm <- input$build_ell_export_name
    if(is.null(nm) || !nzchar(trimws(nm))){
      nm <- ell_export_name(ell)
    }
    nm <- gsub("\\s+", "_", trimws(nm))
    nm <- gsub("[^A-Za-z0-9._-]", "", nm)
    nm <- sub("\\.rds$", "", nm, ignore.case = TRUE)
    paste0(substr(nm, 1, 50), ".rds")
  },

  content = function(file){

    ell <- ell_export_target(session_data$pending_ell_export)

    if(is.null(ell)){
      stop("No ellipsoid available to export.")
    }

    # save_nicheR() appends .rds when the path does not end in it, and the
    # temp path Shiny provides has no extension. Writing straight to file
    # would leave the download empty, so write beside it and rename.
    tmp <- paste0(file, ".rds")
    save_nicheR(object = ell, file = tmp, overwrite = TRUE)
    file.rename(tmp, file)
  }
)


# SLIDER HELPERS ----------------------------------------------------------

# Min, max, value and step for one slider, all on the same step grid. With
# inward = TRUE the ends are pulled in to the nearest grid point, so the
# slider never offers a value past the admissible limit (covariances). With
# inward = FALSE they are pushed out (centroid). keep holds values that must
# fall inside the slider, like the current value or the reset target.
slider_spec <- function(lo, hi, cur, step = NULL, inward = TRUE, keep = NULL){

  lo <- suppressWarnings(as.numeric(lo)[1])
  hi <- suppressWarnings(as.numeric(hi)[1])

  # Bad limits should give a usable slider around the value, not crash the panel
  if(!isTRUE(is.finite(lo) && is.finite(hi) && hi > lo)){
    spread <- max(abs(cur), 1)
    lo <- cur - spread
    hi <- cur + spread
  }

  if(is.null(step)) step <- signif((hi - lo) / 100, 2)
  if(length(step) != 1 || !isTRUE(is.finite(step) && step > 0)) step <- 1e-4

  value <- snap_near(cur, step)
  keep <- snap_near(c(value, keep), step)

  s_min <- if(inward) snap_up(lo, step) else snap_down(lo, step)
  s_max <- if(inward) snap_down(hi, step) else snap_up(hi, step)

  list(min = min(s_min, keep),
       max = max(s_max, keep),
       value = value,
       step = step)
}


# COVARIANCE --------------------------------------------------------------

# Admissible range for the covariance between v1 and v2, holding every other
# entry of Sigma at its current value. cov_limits_remaining from nicheR only
# covers pairs that were not passed in, and the app passes all of them, so it
# cannot be used here.
# Changing one pair by x is a rank-2 update of Sigma. With P = solve(Sigma),
# det(Sigma + xE) / det(Sigma) = (1 + x P12)^2 - x^2 P11 P22, and Sigma stays
# positive definite between its two roots. The ends are pulled in by shrink
# (a share of the width) so the slider never sits on a singular matrix.
cov_pair_limits <- function(ell, v1, v2, shrink = 0.01){

  S <- ell$cov_matrix
  P <- tryCatch(solve(S), error = function(e) NULL)

  if(is.null(P)){
    return(c(min = NA_real_, max = NA_real_))
  }

  r <- sqrt(P[v1, v1] * P[v2, v2])
  up <- 1 / (r - P[v1, v2])
  down <- -1 / (r + P[v1, v2])
  width <- up - down
  cur <- S[v1, v2]

  c(min = cur + down + shrink * width,
    max = cur + up - shrink * width)
}

# The sliders are drawn in this panel, not in a nested uiOutput. A nested
# output keeps its last HTML on the client, and when the panel came back
# (Edit covariances) Shiny redrew the sliders from that cached HTML, holding
# the values from when the ellipsoid was loaded. Those old values were then
# applied as if the user had moved them. Drawn here, every redraw reads the
# current ellipsoid.
output$build_covariance_ui <- renderUI({

  ell_slot()
  is_set <- covariance_set()

  ell <- isolate(session_data$current_ellipsoid)
  req(ell)

  pairs <- t(combn(ell$var_names, 2))
  pair_names <- apply(pairs, 1, function(p) paste(p, collapse = "-"))

  # View mode, show the matrix without controls
  if(identical(ell_mode(), "view")){

    cov_rows <- lapply(seq_along(pair_names), function(i){
      fluidRow(
        column(width = 6,
               tags$span(pair_names[i], class = "text-widget-inner")),
        column(width = 6,
               tags$span(round(ell$cov_matrix[pairs[i, 1], pairs[i, 2]], 4),
                         class = "text-widget-inner text-center"))
      )
    })

    return(
      box(title = tags$span("Covariances", class = "text-section-header"),
          width = 12,
          collapsible = TRUE,
          collapsed = TRUE,
          p(instructions$build_view_only, class = "text-instruction"),
          cov_rows
      )
    )
  }

  if(isTRUE(is_set)){
    return(
      box(title = tags$span("Covariances", class = "text-section-header"),
          width = 12,
          collapsible = TRUE,
          collapsed = TRUE,
          p(instructions$build_cov_set, class = "text-instruction"),
          fluidRow(
            column(width = 12,
                   actionLink("build_edit_cov_link",
                              label = tagList(icon("pen"), "Edit covariances")))
          )
      )
    )
  }

  cov_owner(ell$ell_id)

  cur_cov <- cov_upper(ell)

  specs <- lapply(seq_along(pair_names), function(i){
    pn <- pair_names[i]
    lim <- cov_pair_limits(ell, pairs[i, 1], pairs[i, 2])
    slider_spec(lim[["min"]], lim[["max"]], cur_cov[[pn]], inward = TRUE)
  })

  cov_steps(vapply(specs, function(s) s$step, numeric(1)))

  sliders <- lapply(seq_along(pair_names), function(i){
    fluidRow(
      column(width = 10,
             sliderInput(inputId = paste0("build_cov_", i),
                         label = pair_names[i],
                         min = specs[[i]]$min,
                         max = specs[[i]]$max,
                         value = specs[[i]]$value,
                         step = specs[[i]]$step)),
      column(width = 2,
             tags$a(href = "#",
                    onclick = sprintf("Shiny.setInputValue('build_cov_reset_pair', %d, {priority: 'event'}); return false;", i),
                    tags$span(icon("rotate-left"),
                              title = instructions$build_covariance_reset_tooltip,
                              class = "tooltip-icon")))
    )
  })

  reset_all_btn <- fluidRow(
    column(width = 12,
           tags$a(href = "#",
                  onclick = "Shiny.setInputValue('build_cov_reset_all', Math.random(), {priority: 'event'}); return false;",
                  tagList(icon("rotate-left"), "Reset all to zero")))
  )

  box(title = tags$span("Covariances", class = "text-section-header"),
      width = 12,
      collapsible = TRUE,
      collapsed = FALSE,
      p(instructions$build_covariance, class = "text-instruction"),
      sliders,
      reset_all_btn,
      br(),
      fluidRow(
        column(width = 12,
               div(class = "action-btn-row",
                   actionButton("build_set_cov_btn",
                                "Set Covariances",
                                class = "btn-continue")))
      )
  )
})

# Puts the sliders back on the stored covariances, used when an update fails
# so the sliders never show a value the ellipsoid does not have
cov_sliders_to_ell <- function(ell){
  cur_cov <- cov_upper(ell)
  steps <- cov_steps()
  lapply(seq_along(cur_cov), function(i){
    updateSliderInput(session,
                      inputId = paste0("build_cov_", i),
                      value = snap_near(cur_cov[[i]], steps[i]))
  })
}

# Applies slider changes to the working ellipsoid
observeEvent({
  req(session_data$vars)
  n_pairs <- ncol(combn(length(session_data$vars), 2))
  lapply(seq_len(n_pairs), function(i) input[[paste0("build_cov_", i)]])
}, {

  ell <- session_data$current_ellipsoid
  req(ell)
  req(!identical(ell_mode(), "view"))

  # The sliders on screen still belong to a previous ellipsoid. Their
  # values describe that one, not this one, so applying them would
  # overwrite the copy we just made.
  if(!identical(cov_owner(), ell$ell_id)){
    return()
  }

  pairs <- t(combn(ell$var_names, 2))
  pair_names <- apply(pairs, 1, function(p) paste(p, collapse = "-"))

  # Sliders for a newly loaded ellipsoid may not have rendered yet
  cov_list <- lapply(seq_along(pair_names),
                     function(i) input[[paste0("build_cov_", i)]])

  if(any(vapply(cov_list, is.null, logical(1)))) return()

  steps <- cov_steps()
  if(length(steps) != length(pair_names)) return()

  cov_vals <- setNames(unlist(cov_list), pair_names)
  current_cov <- cov_upper(ell)

  # A slider nobody touched sits within half a step of the stored value
  changed <- abs(cov_vals - current_cov) > steps / 2

  if(!any(changed)) return()

  # Only the moved pairs come from the sliders, the rest keep full precision
  new_cov <- current_cov
  new_cov[changed] <- cov_vals[changed]

  updated_ell <- tryCatch(
    update_ellipsoid_covariance(object = ell,
                                covariance = new_cov,
                                verbose = FALSE),
    error = function(e){
      showNotification(paste("Covariance update failed:", e$message),
                       type = "error", duration = 5)
      NULL
    }
  )

  if(is.null(updated_ell)){
    cov_sliders_to_ell(ell)
    return()
  }

  session_data$current_ellipsoid <- carry_ell_meta(updated_ell, ell)

  # Rotating one pair narrows or widens what the others can take. Only the
  # limits change, the stored values are already inside them.
  new_vals <- cov_upper(updated_ell)

  lapply(seq_along(pair_names), function(i){
    pn <- pair_names[i]
    lim <- cov_pair_limits(updated_ell, pairs[i, 1], pairs[i, 2])

    spec <- slider_spec(lim[["min"]], lim[["max"]], new_vals[[pn]],
                        step = steps[i], inward = TRUE)

    updateSliderInput(session,
                      inputId = paste0("build_cov_", i),
                      min = spec$min,
                      max = spec$max)
  })
}, ignoreNULL = TRUE, ignoreInit = TRUE)

# Resets one covariance pair to zero, index arrives as the input value
observeEvent(input$build_cov_reset_pair, {

  ell <- session_data$current_ellipsoid
  req(ell)

  i <- as.integer(input$build_cov_reset_pair)
  pair_names <- apply(t(combn(ell$var_names, 2)), 1,
                      function(p) paste(p, collapse = "-"))
  req(i >= 1, i <= length(pair_names))

  lims <- ell$cov_limits
  rownames(lims) <- pair_names

  spec <- slider_spec(lims[pair_names[i], "min"], lims[pair_names[i], "max"],
                      0, step = cov_steps()[i], inward = TRUE)

  # Restore the full limits as well as the value, since earlier rotations
  # narrowed this slider
  updateSliderInput(session,
                    inputId = paste0("build_cov_", i),
                    min = spec$min,
                    max = spec$max,
                    value = 0)
})

# Resets every covariance pair to zero
observeEvent(input$build_cov_reset_all, {

  ell <- session_data$current_ellipsoid
  req(ell)

  pair_names <- apply(t(combn(ell$var_names, 2)), 1,
                      function(p) paste(p, collapse = "-"))

  lims <- ell$cov_limits
  rownames(lims) <- pair_names
  steps <- cov_steps()

  lapply(seq_along(pair_names), function(i){
    spec <- slider_spec(lims[pair_names[i], "min"], lims[pair_names[i], "max"],
                        0, step = steps[i], inward = TRUE)
    updateSliderInput(session,
                      inputId = paste0("build_cov_", i),
                      min = spec$min,
                      max = spec$max,
                      value = 0)
  })
})

observeEvent(input$build_set_cov_btn, {
  covariance_set(TRUE)
})

observeEvent(input$build_edit_cov_link, {
  covariance_set(FALSE)
})

# CENTROID ----------------------------------------------------------------

# Sliders are drawn in this panel for the same reason as the covariances.
# This panel also redraws when Set Covariances is clicked (it opens), which
# with the nested output brought back stale centroid values.
output$build_centroid_mover_ui <- renderUI({

  ell_slot()
  is_set <- centroid_set()
  cov_done <- covariance_set()

  ell <- isolate(session_data$current_ellipsoid)
  req(ell)

  # View mode, show the centroid without controls
  if(identical(ell_mode(), "view")){

    centroid_rows <- lapply(ell$var_names, function(v){
      fluidRow(
        column(width = 6, tags$span(v, class = "text-widget-inner")),
        column(width = 6, tags$span(round(ell$centroid[v], 3),
                                    class = "text-widget-inner text-center"))
      )
    })

    return(
      box(title = tags$span("Centroid Mover", class = "text-section-header"),
          width = 12,
          collapsible = TRUE,
          collapsed = TRUE,
          p(instructions$build_view_only, class = "text-instruction"),
          centroid_rows
      )
    )
  }

  if(isTRUE(is_set)){
    return(
      box(title = tags$span("Centroid Mover", class = "text-section-header"),
          width = 12,
          collapsible = TRUE,
          collapsed = TRUE,
          p(instructions$build_centroid_set, class = "text-instruction"),
          fluidRow(
            column(width = 12,
                   actionLink("build_edit_centroid_link",
                              label = tagList(icon("pen"), "Edit centroid")))
          )
      )
    )
  }

  centroid_owner(ell$ell_id)

  vars <- ell$var_names
  centroid <- ell$centroid
  bg_df <- isolate(session_data$bg_df)

  # The reset target has to sit inside the slider range or it gets clamped
  target <- isolate(ell_reset_target(ell))
  target_centroid <- if(!is.null(target)) target$centroid else centroid

  specs <- lapply(vars, function(v){

    # Background data gives the widest sensible range. In virtual mode there
    # is none, so fall back to the ellipsoid's own spread along this variable.
    if(!is.null(bg_df)){
      spread <- 3 * sd(bg_df[, v], na.rm = TRUE)
      lo <- min(bg_df[, v], na.rm = TRUE) - spread
      hi <- max(bg_df[, v], na.rm = TRUE) + spread
    } else {
      spread <- 3 * sqrt(ell$cov_matrix[v, v])
      lo <- centroid[[v]] - spread
      hi <- centroid[[v]] + spread
    }

    slider_spec(lo, hi, centroid[[v]], inward = FALSE,
                keep = target_centroid[[v]])
  })

  centroid_steps(vapply(specs, function(s) s$step, numeric(1)))

  sliders <- lapply(seq_along(vars), function(j){
    fluidRow(
      column(width = 12,
             sliderInput(inputId = paste0("build_centroid_", j),
                         label = vars[j],
                         min = specs[[j]]$min,
                         max = specs[[j]]$max,
                         value = specs[[j]]$value,
                         step = specs[[j]]$step))
    )
  })

  reset_all_btn <- fluidRow(
    column(width = 12,
           tags$a(href = "#",
                  onclick = "Shiny.setInputValue('build_centroid_reset_all', Math.random(), {priority: 'event'}); return false;",
                  tagList(icon("rotate-left"), ell_reset_label(ell))))
  )

  box(title = tags$span("Centroid Mover", class = "text-section-header"),
      width = 12,
      collapsible = TRUE,
      collapsed = !isTRUE(cov_done),
      p(instructions$build_centroid_mover, class = "text-instruction"),
      sliders,
      br(),
      reset_all_btn,
      br(),
      fluidRow(
        column(width = 12,
               div(class = "action-btn-row",
                   actionButton("build_set_centroid_btn",
                                "Set Centroid",
                                class = "btn-continue"))
        )
      )
  )
})

# Puts the sliders back on the stored centroid
centroid_sliders_to_ell <- function(ell){
  steps <- centroid_steps()
  lapply(seq_along(ell$var_names), function(j){
    v <- ell$var_names[j]
    updateSliderInput(session,
                      inputId = paste0("build_centroid_", j),
                      value = snap_near(ell$centroid[[v]], steps[j]))
  })
}

# Applies slider changes to the working ellipsoid
observeEvent({
  req(session_data$vars)
  lapply(seq_along(session_data$vars),
         function(j) input[[paste0("build_centroid_", j)]])
}, {

  ell <- session_data$current_ellipsoid
  req(ell)
  req(!identical(ell_mode(), "view"))

  # The sliders on screen still belong to a previous ellipsoid, so their
  # values describe that one and must not be applied to this one
  if(!identical(centroid_owner(), ell$ell_id)){
    return()
  }

  vars <- ell$var_names

  centroid_list <- lapply(seq_along(vars),
                          function(j) input[[paste0("build_centroid_", j)]])

  if(any(vapply(centroid_list, is.null, logical(1)))) return()

  steps <- centroid_steps()
  if(length(steps) != length(vars)) return()

  centroid_vals <- setNames(unlist(centroid_list), vars)
  current_centroid <- setNames(sapply(vars, function(v) ell$centroid[[v]]), vars)

  # A slider nobody touched sits within half a step of the stored value
  changed <- abs(centroid_vals - current_centroid) > steps / 2

  if(!any(changed)) return()

  # Only the variables the user moved are taken from the sliders, the rest
  # keep full precision
  new_centroid <- current_centroid
  new_centroid[changed] <- centroid_vals[changed]

  updated_ell <- tryCatch(
    update_ellipsoid_centroid(ell,
                              new_centroid = new_centroid,
                              verbose = FALSE),
    error = function(e){
      showNotification(paste("Centroid update failed:", e$message),
                       type = "error", duration = 5)
      NULL
    }
  )

  if(is.null(updated_ell)){
    centroid_sliders_to_ell(ell)
    return()
  }

  # range_inputs is deliberately left alone. It records the ranges this
  # ellipsoid was built from, which is what a reset with no parent
  # rebuilds against.
  session_data$current_ellipsoid <- carry_ell_meta(updated_ell, ell)

}, ignoreNULL = TRUE, ignoreInit = TRUE)

observeEvent(input$build_set_centroid_btn, {
  centroid_set(TRUE)
})

observeEvent(input$build_edit_centroid_link, {
  centroid_set(FALSE)
}, ignoreInit = TRUE)

# Resets the centroid to the parent ellipsoid, or to what this ellipsoid's
# own ranges produce when it has no parent. The exact target goes straight
# onto the ellipsoid, the sliders only follow, so the reset is not rounded
# to the slider step.
observeEvent(input$build_centroid_reset_all, {

  ell <- session_data$current_ellipsoid
  req(ell)
  req(!identical(ell_mode(), "view"))

  target <- ell_reset_target(ell)

  if(is.null(target)){
    showNotification("No reset target available for this ellipsoid.",
                     type = "warning", duration = 4)
    return()
  }

  vars <- ell$var_names
  new_centroid <- setNames(sapply(vars, function(v) target$centroid[[v]]), vars)

  updated_ell <- tryCatch(
    update_ellipsoid_centroid(ell,
                              new_centroid = new_centroid,
                              verbose = FALSE),
    error = function(e){
      showNotification(paste("Centroid reset failed:", e$message),
                       type = "error", duration = 5)
      NULL
    }
  )

  req(updated_ell)

  updated_ell <- carry_ell_meta(updated_ell, ell)
  session_data$current_ellipsoid <- updated_ell

  centroid_sliders_to_ell(updated_ell)
})
