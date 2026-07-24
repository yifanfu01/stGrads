# Package-level constants and internal helpers.

.stgrads_version <- "2.0.0"

utils::globalVariables(c(
  ".stg_cell", ".stg_group", ".stg_prop", ".stg_value", ".stg_x", ".stg_y",
  "boundary_depth_norm", "count_label", "distance", "expression", "group",
  "label", "pvalue", "rho", "ring", "strength", "type_x", "type_y", "value",
  "x", "x_plot", "y", "y_plot"
))

.stg_abort <- function(...) {
  stop(..., call. = FALSE)
}

.stg_require <- function(package, reason = NULL) {
  if (!requireNamespace(package, quietly = TRUE)) {
    message <- paste0("Package '", package, "' is required")
    if (!is.null(reason)) {
      message <- paste0(message, " ", reason)
    }
    .stg_abort(message, ".")
  }
  invisible(TRUE)
}

.stg_match_arg <- function(arg, choices) {
  match.arg(arg, choices)
}

.stg_check_columns <- function(x, columns, object_name = deparse(substitute(x))) {
  missing <- setdiff(columns, colnames(x))
  if (length(missing)) {
    .stg_abort(
      object_name,
      " is missing required columns: ",
      paste(missing, collapse = ", ")
    )
  }
  invisible(TRUE)
}
