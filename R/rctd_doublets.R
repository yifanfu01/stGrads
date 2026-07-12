#' Create an undirected canonical cell-type pair
#'
#' @param type_a,type_b Character vectors of cell-type labels.
#' @param sep Pair separator.
#' @return A character vector with alphabetically ordered pairs.
#' @export
stg_canonical_pair <- function(type_a, type_b, sep = "__") {
  type_a <- as.character(type_a)
  type_b <- as.character(type_b)
  ifelse(
    is.na(type_a) | is.na(type_b),
    NA_character_,
    ifelse(
      type_a <= type_b,
      paste(type_a, type_b, sep = sep),
      paste(type_b, type_a, sep = sep)
    )
  )
}

#' Standardize RCTD singlet and doublet metadata
#'
#' @param metadata A data frame or Seurat object.
#' @param spot_class_col RCTD class column.
#' @param first_type_col Primary RCTD cell-type column.
#' @param second_type_col Secondary RCTD cell-type column.
#' @param certain_class Label identifying confident doublets.
#' @param singlet_class Label identifying singlets.
#' @param pair_col Output canonical pair column.
#' @return The input object with standardized doublet metadata.
#' @export
stg_annotate_rctd <- function(
    metadata,
    spot_class_col = "spot_class",
    first_type_col = "first_type",
    second_type_col = "second_type",
    certain_class = "doublet_certain",
    singlet_class = "singlet",
    pair_col = "doublet_pair") {
  is_seurat <- inherits(metadata, "Seurat")
  md <- if (is_seurat) metadata[[]] else as.data.frame(metadata)
  .stg_check_columns(
    md,
    c(spot_class_col, first_type_col, second_type_col),
    "metadata"
  )

  md$is_singlet <- md[[spot_class_col]] == singlet_class
  md$is_doublet <- md[[spot_class_col]] == certain_class
  md[[pair_col]] <- ifelse(
    md$is_doublet,
    stg_canonical_pair(
      md[[first_type_col]],
      md[[second_type_col]]
    ),
    NA_character_
  )

  if (is_seurat) {
    additions <- md[, c("is_singlet", "is_doublet", pair_col), drop = FALSE]
    metadata <- SeuratObject::AddMetaData(metadata, additions)
    return(metadata)
  }
  md
}

#' Extract cell coordinates from a table or Seurat object
#'
#' @param object A data frame, matrix, or Seurat object.
#' @param x_col,y_col Coordinate columns for tabular input.
#' @param cell_col Optional cell identifier column. Row names are used when
#'   `NULL`.
#' @return A data frame with `CellID`, `x`, and `y`.
#' @export
stg_coordinates <- function(
    object,
    x_col = "x",
    y_col = "y",
    cell_col = NULL) {
  if (inherits(object, "Seurat")) {
    .stg_require("Seurat", "to extract tissue coordinates")
    coordinates <- Seurat::GetTissueCoordinates(object)
    if (!all(c("x", "y") %in% colnames(coordinates))) {
      numeric_columns <- names(coordinates)[vapply(
        coordinates,
        is.numeric,
        logical(1)
      )]
      if (length(numeric_columns) < 2L) {
        .stg_abort("Could not identify x/y tissue coordinates.")
      }
      names(coordinates)[match(numeric_columns[1:2], names(coordinates))] <-
        c("x", "y")
    }
    cell_ids <- if ("cell" %in% names(coordinates)) {
      as.character(coordinates$cell)
    } else {
      rownames(coordinates)
    }
    return(data.frame(
      CellID = cell_ids,
      x = coordinates$x,
      y = coordinates$y,
      stringsAsFactors = FALSE
    ))
  }

  coordinates <- as.data.frame(object)
  .stg_check_columns(coordinates, c(x_col, y_col), "object")
  cell_ids <- if (!is.null(cell_col)) {
    .stg_check_columns(coordinates, cell_col, "object")
    as.character(coordinates[[cell_col]])
  } else {
    rownames(coordinates)
  }
  if (is.null(cell_ids)) {
    .stg_abort("Supply cell_col or row names for coordinate input.")
  }
  data.frame(
    CellID = cell_ids,
    x = as.numeric(coordinates[[x_col]]),
    y = as.numeric(coordinates[[y_col]]),
    stringsAsFactors = FALSE
  )
}

#' Test local spatial support for RCTD doublets
#'
#' A doublet is spatially supported when singlets matching both constituent
#' types occur within `radius` of the mixed unit. This is evidence for local
#' compatibility, not direct proof of physical contact.
#'
#' @param metadata A data frame containing one row per spatial unit.
#' @param coordinates Coordinates accepted by [stg_coordinates()].
#' @param radius Support radius in the same units as the coordinates.
#' @param sample_col Optional sample or ROI column. Samples are processed
#'   independently to prevent cross-section support.
#' @param cell_id_col Metadata cell identifier column. Row names are used when
#'   `NULL`.
#' @param spot_class_col,first_type_col,second_type_col RCTD columns.
#' @param certain_class,singlet_class RCTD class labels.
#' @param x_col,y_col,coordinate_cell_col Coordinate table columns.
#' @return One row per confident doublet with nearest constituent distances,
#'   support indicators, and `contact_evidence`.
#' @export
stg_doublet_spatial_support <- function(
    metadata,
    coordinates,
    radius = 30,
    sample_col = NULL,
    cell_id_col = NULL,
    spot_class_col = "spot_class",
    first_type_col = "first_type",
    second_type_col = "second_type",
    certain_class = "doublet_certain",
    singlet_class = "singlet",
    x_col = "x",
    y_col = "y",
    coordinate_cell_col = NULL) {
  .stg_require("RANN", "for fast nearest-neighbor searches")
  md <- as.data.frame(metadata)
  .stg_check_columns(
    md,
    c(spot_class_col, first_type_col, second_type_col),
    "metadata"
  )
  md$CellID <- if (!is.null(cell_id_col)) {
    .stg_check_columns(md, cell_id_col, "metadata")
    as.character(md[[cell_id_col]])
  } else {
    rownames(md)
  }
  if (is.null(md$CellID)) {
    .stg_abort("Supply cell_id_col or row names for metadata.")
  }

  xy <- stg_coordinates(
    coordinates,
    x_col = x_col,
    y_col = y_col,
    cell_col = coordinate_cell_col
  )
  index <- match(md$CellID, xy$CellID)
  md$x <- xy$x[index]
  md$y <- xy$y[index]
  if (!is.null(sample_col)) {
    .stg_check_columns(md, sample_col, "metadata")
    md$.stg_sample <- as.character(md[[sample_col]])
  } else {
    md$.stg_sample <- "all"
  }

  calculate_one <- function(d) {
    doublet_index <- which(d[[spot_class_col]] == certain_class)
    if (!length(doublet_index)) return(NULL)
    doublets <- d[doublet_index, , drop = FALSE]
    needed_types <- unique(c(
      as.character(doublets[[first_type_col]]),
      as.character(doublets[[second_type_col]])
    ))
    needed_types <- needed_types[!is.na(needed_types)]
    query_xy <- as.matrix(doublets[, c("x", "y")])

    nearest <- lapply(needed_types, function(cell_type) {
      reference_index <- which(
        d[[spot_class_col]] == singlet_class &
          !is.na(d[[first_type_col]]) &
          d[[first_type_col]] == cell_type &
          is.finite(d$x) & is.finite(d$y)
      )
      reference <- d[reference_index, , drop = FALSE]
      distance <- rep(Inf, nrow(doublets))
      nearest_id <- rep(NA_character_, nrow(doublets))
      valid_query <- is.finite(query_xy[, 1]) & is.finite(query_xy[, 2])
      if (nrow(reference) && any(valid_query)) {
        fit <- RANN::nn2(
          data = as.matrix(reference[, c("x", "y")]),
          query = query_xy[valid_query, , drop = FALSE],
          k = 1
        )
        distance[valid_query] <- fit$nn.dists[, 1]
        nearest_id[valid_query] <- reference$CellID[fit$nn.idx[, 1]]
      }
      list(distance = distance, nearest_id = nearest_id)
    })
    names(nearest) <- needed_types

    pick <- function(types, field) {
      vapply(seq_along(types), function(i) {
        type <- as.character(types[[i]])
        if (is.na(type) || !type %in% names(nearest)) {
          return(if (field == "distance") Inf else NA_character_)
        }
        nearest[[type]][[field]][[i]]
      }, if (field == "distance") numeric(1) else character(1))
    }

    first_distance <- pick(doublets[[first_type_col]], "distance")
    second_distance <- pick(doublets[[second_type_col]], "distance")
    first_nearest <- pick(doublets[[first_type_col]], "nearest_id")
    second_nearest <- pick(doublets[[second_type_col]], "nearest_id")
    first_supported <- first_distance <= radius
    second_supported <- second_distance <= radius

    data.frame(
      CellID = doublets$CellID,
      sample = doublets$.stg_sample,
      first_type = as.character(doublets[[first_type_col]]),
      second_type = as.character(doublets[[second_type_col]]),
      doublet_pair = stg_canonical_pair(
        doublets[[first_type_col]],
        doublets[[second_type_col]]
      ),
      nearest_first_cell = first_nearest,
      nearest_second_cell = second_nearest,
      nearest_first_type_distance = first_distance,
      nearest_second_type_distance = second_distance,
      first_type_supported = first_supported,
      second_type_supported = second_supported,
      both_types_supported = first_supported & second_supported,
      support_radius = radius,
      contact_evidence = ifelse(
        first_supported & second_supported,
        "spatially_supported_contact",
        "unsupported_mixture"
      ),
      stringsAsFactors = FALSE
    )
  }
  result <- lapply(split(md, md$.stg_sample), calculate_one)
  result <- result[!vapply(result, is.null, logical(1))]
  if (!length(result)) return(data.frame())
  out <- do.call(rbind, result)
  rownames(out) <- NULL
  out
}

#' Add spatial-support results to metadata or a Seurat object
#'
#' @param object A data frame or Seurat object.
#' @param support Output from [stg_doublet_spatial_support()].
#' @param cell_id_col Identifier column for data-frame input.
#' @return The updated object.
#' @export
stg_add_spatial_support <- function(object, support, cell_id_col = NULL) {
  if (inherits(object, "Seurat")) {
    md <- object[[]]
    index <- match(rownames(md), support$CellID)
    add <- support[index, setdiff(names(support), "CellID"), drop = FALSE]
    rownames(add) <- rownames(md)
    for (column in names(add)) {
      if (column %in% names(md)) {
        value <- md[[column]]
        update <- !is.na(add[[column]])
        value[update] <- add[[column]][update]
        add[[column]] <- value
      }
    }
    return(SeuratObject::AddMetaData(object, add))
  }
  md <- as.data.frame(object)
  id <- if (is.null(cell_id_col)) rownames(md) else md[[cell_id_col]]
  add <- support[match(id, support$CellID), , drop = FALSE]
  for (column in setdiff(names(add), "CellID")) {
    if (column %in% names(md)) {
      update <- !is.na(add[[column]])
      md[[column]][update] <- add[[column]][update]
    } else {
      md[[column]] <- add[[column]]
    }
  }
  md
}
