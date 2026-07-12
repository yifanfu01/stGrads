#' Read assay data across Seurat versions
#'
#' This wrapper first uses the Seurat v5 layer API and then falls back to the
#' Seurat v4 slot API. It is intended for previously saved RDS objects.
#'
#' @param object A Seurat object.
#' @param assay Assay name.
#' @param layer Layer or legacy slot name.
#' @return An expression matrix.
#' @export
stg_layer_data <- function(object, assay = NULL, layer = "counts") {
  .stg_require("SeuratObject", "to read Seurat assay data")
  if (is.null(assay)) {
    assay <- SeuratObject::DefaultAssay(object)
  }
  tryCatch(
    SeuratObject::LayerData(
      object = object,
      assay = assay,
      layer = layer
    ),
    error = function(e) {
      SeuratObject::GetAssayData(
        object = object,
        assay = assay,
        slot = layer
      )
    }
  )
}

.stg_image_names <- function(object) {
  if (!inherits(object, "Seurat")) return(character())
  names(object@images)
}

.stg_pick_image <- function(object, image = NULL) {
  images <- .stg_image_names(object)
  if (!length(images)) {
    .stg_abort("The Seurat object does not contain a spatial image.")
  }
  if (is.null(image)) return(images[[1]])
  if (!image %in% images) {
    .stg_abort(
      "Image '", image, "' was not found. Available images: ",
      paste(images, collapse = ", ")
    )
  }
  image
}

.stg_coordinates_from_image <- function(image_object) {
  # Seurat v4 Visium objects usually store a coordinates data frame.
  coordinates <- tryCatch(
    methods::slot(image_object, "coordinates"),
    error = function(e) NULL
  )
  if (!is.null(coordinates) && nrow(coordinates)) {
    numeric_columns <- names(coordinates)[vapply(
      coordinates,
      is.numeric,
      logical(1)
    )]
    preferred <- c(
      "imagecol", "imagerow", "col", "row",
      "x", "y", "pxl_col_in_fullres", "pxl_row_in_fullres"
    )
    ordered <- c(
      intersect(preferred, names(coordinates)),
      setdiff(numeric_columns, preferred)
    )
    ordered <- unique(ordered)
    if (length(ordered) >= 2L) {
      return(data.frame(
        CellID = rownames(coordinates),
        x = as.numeric(coordinates[[ordered[[1]]]]),
        y = as.numeric(coordinates[[ordered[[2]]]]),
        stringsAsFactors = FALSE
      ))
    }
  }

  # Seurat v5 VisiumV2 objects store centroid coordinates in boundaries.
  boundaries <- tryCatch(
    methods::slot(image_object, "boundaries"),
    error = function(e) NULL
  )
  if (!is.null(boundaries) && length(boundaries)) {
    preferred_names <- c("centroids", "centroid", "cells", "segmentation")
    boundary_name <- c(
      intersect(preferred_names, names(boundaries)),
      names(boundaries)
    )[[1]]
    boundary <- boundaries[[boundary_name]]
    coords <- tryCatch(
      methods::slot(boundary, "coords"),
      error = function(e) NULL
    )
    if (!is.null(coords) && ncol(coords) >= 2L) {
      cell_ids <- rownames(coords)
      if (is.null(cell_ids)) {
        cell_ids <- tryCatch(
          methods::slot(boundary, "cells"),
          error = function(e) NULL
        )
      }
      return(data.frame(
        CellID = as.character(cell_ids),
        x = as.numeric(coords[, 1]),
        y = as.numeric(coords[, 2]),
        stringsAsFactors = FALSE
      ))
    }
  }
  NULL
}

#' Extract coordinates from legacy and current Seurat spatial objects
#'
#' Coordinate sources are tried in the following order: metadata columns,
#' `GetTissueCoordinates()`, legacy image coordinates, and VisiumV2 centroid
#' boundaries.
#'
#' @param object A Seurat object or coordinate table.
#' @param image Optional image name.
#' @param x_col,y_col Coordinate columns for tabular input or metadata.
#' @param cell_col Optional identifier column.
#' @param scale Coordinate scale. Use `"native"` to preserve stored units,
#'   `"micron"` to use metadata micron coordinates when available, or a numeric
#'   multiplier.
#' @return A data frame with `CellID`, `x`, and `y`.
#' @export
stg_get_coordinates <- function(
    object,
    image = NULL,
    x_col = NULL,
    y_col = NULL,
    cell_col = NULL,
    scale = "native") {
  if (!inherits(object, "Seurat")) {
    coordinates <- as.data.frame(object)
    if (is.null(x_col)) x_col <- "x"
    if (is.null(y_col)) y_col <- "y"
    .stg_check_columns(coordinates, c(x_col, y_col), "object")
    ids <- if (!is.null(cell_col)) {
      .stg_check_columns(coordinates, cell_col, "object")
      as.character(coordinates[[cell_col]])
    } else {
      rownames(coordinates)
    }
    if (is.null(ids)) {
      .stg_abort("Supply cell_col or row names for coordinate input.")
    }
    out <- data.frame(
      CellID = ids,
      x = as.numeric(coordinates[[x_col]]),
      y = as.numeric(coordinates[[y_col]]),
      stringsAsFactors = FALSE
    )
  } else {
    metadata <- object[[]]

    # Prefer explicit metadata coordinates, especially micron-scale morphology.
    coordinate_candidates <- if (
      identical(scale, "micron")
    ) {
      list(
        c("centroid_x_um_cell", "centroid_y_um_cell"),
        c("x_um", "y_um"),
        c("x", "y")
      )
    } else {
      list(
        c(x_col, y_col),
        c("x", "y"),
        c("imagecol", "imagerow"),
        c("centroid_x_um_cell", "centroid_y_um_cell")
      )
    }
    coordinate_candidates <- coordinate_candidates[
      vapply(
        coordinate_candidates,
        function(z) length(z) == 2L && all(!is.na(z)),
        logical(1)
      )
    ]
    selected <- NULL
    for (candidate in coordinate_candidates) {
      if (all(candidate %in% names(metadata))) {
        selected <- candidate
        break
      }
    }
    if (!is.null(selected)) {
      out <- data.frame(
        CellID = rownames(metadata),
        x = as.numeric(metadata[[selected[[1]]]]),
        y = as.numeric(metadata[[selected[[2]]]]),
        stringsAsFactors = FALSE
      )
    } else {
      out <- tryCatch({
        .stg_require("Seurat", "to call GetTissueCoordinates()")
        coordinates <- Seurat::GetTissueCoordinates(
          object,
          image = image
        )
        numeric_columns <- names(coordinates)[vapply(
          coordinates,
          is.numeric,
          logical(1)
        )]
        if (all(c("x", "y") %in% names(coordinates))) {
          xy_names <- c("x", "y")
        } else if (length(numeric_columns) >= 2L) {
          xy_names <- numeric_columns[1:2]
        } else {
          stop("No coordinate columns")
        }
        data.frame(
          CellID = if ("cell" %in% names(coordinates)) {
            as.character(coordinates$cell)
          } else {
            rownames(coordinates)
          },
          x = as.numeric(coordinates[[xy_names[[1]]]]),
          y = as.numeric(coordinates[[xy_names[[2]]]]),
          stringsAsFactors = FALSE
        )
      }, error = function(e) NULL)
      if (is.null(out)) {
        image_name <- .stg_pick_image(object, image)
        out <- .stg_coordinates_from_image(object@images[[image_name]])
      }
    }
    if (is.null(out)) {
      .stg_abort(
        "Coordinates could not be extracted from this Seurat object. ",
        "Supply metadata x_col/y_col explicitly."
      )
    }
    out <- out[match(colnames(object), out$CellID), , drop = FALSE]
  }

  if (is.numeric(scale) && length(scale) == 1L) {
    out$x <- out$x * scale
    out$y <- out$y * scale
  }
  rownames(out) <- out$CellID
  out
}

#' Upgrade an existing spatial Seurat object for stGrads 2.0
#'
#' The function preserves assays, reductions, images, and metadata. It only
#' adds standardized coordinate columns and optionally canonical RCTD fields.
#'
#' @param object A previously saved Seurat object.
#' @param image Optional image name.
#' @param coordinate_scale Coordinate scale passed to [stg_get_coordinates()].
#' @param add_rctd Whether to standardize RCTD metadata when the required
#'   columns exist.
#' @param copy Deprecated compatibility argument. R uses copy-on-modify
#'   semantics; only newly added metadata columns are written.
#' @return A compatible Seurat object.
#' @export
stg_upgrade_object <- function(
    object,
    image = NULL,
    coordinate_scale = "native",
    add_rctd = TRUE,
    copy = TRUE) {
  if (!inherits(object, "Seurat")) {
    .stg_abort("object must be a Seurat object.")
  }
  .stg_require("SeuratObject", "to update Seurat metadata")
  upgraded <- object
  coordinates <- stg_get_coordinates(
    upgraded,
    image = image,
    scale = coordinate_scale
  )
  coordinates <- coordinates[colnames(upgraded), , drop = FALSE]
  upgraded <- SeuratObject::AddMetaData(
    upgraded,
    metadata = data.frame(
      stg_x = coordinates$x,
      stg_y = coordinates$y,
      row.names = coordinates$CellID
    )
  )

  metadata <- upgraded[[]]
  required_rctd <- c("spot_class", "first_type", "second_type")
  if (add_rctd && all(required_rctd %in% names(metadata))) {
    upgraded <- stg_annotate_rctd(upgraded)
  }
  upgraded@misc$stGrads <- utils::modifyList(
    upgraded@misc$stGrads %||% list(),
    list(
      version = .stgrads_version,
      upgraded_at = as.character(Sys.time()),
      coordinate_columns = c("stg_x", "stg_y"),
      source_class = class(object)
    )
  )
  upgraded
}

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L) y else x
}
