# Unified spatial-gradient analysis for Visium and high-resolution data.

#' Built-in spatial decay functions
#'
#' @param distance Numeric distance.
#' @param model Decay model.
#' @param epsilon Small value preventing division by zero.
#' @return Numeric weights.
#' @export
stg_decay <- function(
    distance,
    model = c("inverse", "exponential", "logarithmic"),
    epsilon = 1e-6) {
  model <- match.arg(model)
  if (model == "inverse") {
    1 / pmax(distance, epsilon)
  } else if (model == "exponential") {
    exp(-distance)
  } else {
    1 / log1p(pmax(distance, epsilon))
  }
}

#' Calculate a spatial gradient from reference to query units
#'
#' This is the unified stGrads 2.0 implementation for spot-based Visium,
#' bin-based data, and segmented Visium HD cells.
#'
#' @param object A Seurat object or metadata table.
#' @param label_col Cell-type or region-label column.
#' @param reference Reference labels.
#' @param query Optional query labels. All non-reference units are used when
#'   `NULL`.
#' @param coordinates Optional coordinate table for non-Seurat input.
#' @param sample_col Optional sample/ROI column. Samples are processed
#'   independently.
#' @param x_col,y_col,cell_id_col Coordinate and identifier columns.
#' @param max_distance Maximum influence radius.
#' @param decay Built-in model name or a user function.
#' @param reference_weight Optional numeric reference weights.
#' @param k_max Maximum reference neighbors evaluated for cumulative strength.
#' @return A query-level data frame containing nearest distance and strength.
#' @export
stg_spatial_gradient <- function(
    object,
    label_col,
    reference,
    query = NULL,
    coordinates = NULL,
    sample_col = NULL,
    x_col = "stg_x",
    y_col = "stg_y",
    cell_id_col = NULL,
    max_distance = Inf,
    decay = c("inverse", "exponential", "logarithmic"),
    reference_weight = NULL,
    k_max = 200L) {
  .stg_require("RANN", "for spatial-gradient nearest neighbors")
  is_seurat <- inherits(object, "Seurat")
  md <- if (is_seurat) object[[]] else as.data.frame(object)
  .stg_check_columns(md, label_col, "metadata")
  md$CellID <- if (is_seurat) {
    rownames(md)
  } else if (!is.null(cell_id_col)) {
    md[[cell_id_col]]
  } else {
    rownames(md)
  }
  if (is.null(md$CellID)) {
    .stg_abort("Cell identifiers are required.")
  }
  xy <- if (is.null(coordinates)) {
    if (is_seurat) {
      stg_get_coordinates(object, x_col = x_col, y_col = y_col)
    } else {
      stg_get_coordinates(
        md,
        x_col = x_col,
        y_col = y_col,
        cell_col = cell_id_col
      )
    }
  } else {
    stg_get_coordinates(
      coordinates,
      x_col = x_col,
      y_col = y_col,
      cell_col = cell_id_col
    )
  }
  coordinate_index <- match(md$CellID, xy$CellID)
  md$.x <- xy$x[coordinate_index]
  md$.y <- xy$y[coordinate_index]
  md$.sample <- if (is.null(sample_col)) {
    "all"
  } else {
    .stg_check_columns(md, sample_col, "metadata")
    as.character(md[[sample_col]])
  }

  decay_function <- if (is.function(decay)) {
    decay
  } else {
    decay <- match.arg(decay)
    function(distance) stg_decay(distance, model = decay)
  }

  result <- lapply(unique(md$.sample), function(sample_id) {
    in_sample <- md$.sample == sample_id &
      is.finite(md$.x) & is.finite(md$.y)
    reference_index <- which(
      in_sample & md[[label_col]] %in% reference
    )
    query_index <- which(
      in_sample &
        if (is.null(query)) {
          !md[[label_col]] %in% reference
        } else {
          md[[label_col]] %in% query
        }
    )
    if (!length(reference_index) || !length(query_index)) return(NULL)
    reference_xy <- as.matrix(
      md[reference_index, c(".x", ".y"), drop = FALSE]
    )
    query_xy <- as.matrix(md[query_index, c(".x", ".y"), drop = FALSE])
    k <- min(as.integer(k_max), nrow(reference_xy))
    nearest <- RANN::nn2(reference_xy, query_xy, k = k)
    inside <- nearest$nn.dists <= max_distance
    weight <- decay_function(nearest$nn.dists)
    weight[!inside] <- 0
    if (!is.null(reference_weight)) {
      if (length(reference_weight) == nrow(md)) {
        ref_weight <- reference_weight[reference_index]
      } else if (length(reference_weight) == length(reference_index)) {
        ref_weight <- reference_weight
      } else {
        .stg_abort(
          "reference_weight must match all metadata rows or reference rows."
        )
      }
      weight <- weight * matrix(
        ref_weight[nearest$nn.idx],
        nrow = nrow(nearest$nn.idx)
      )
    }
    nearest_distance <- nearest$nn.dists[, 1]
    nearest_distance[nearest_distance > max_distance] <- NA_real_
    data.frame(
      CellID = md$CellID[query_index],
      sample = sample_id,
      query_label = as.character(md[[label_col]][query_index]),
      nearest_reference = md$CellID[
        reference_index[nearest$nn.idx[, 1]]
      ],
      distance = nearest_distance,
      references_in_radius = rowSums(inside),
      strength = rowSums(weight),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, result)
  if (is.null(out)) return(data.frame())
  rownames(out) <- NULL
  out
}

#' Test feature gradients against distance or strength
#'
#' @param features A feature-by-cell matrix or Seurat object.
#' @param gradient Output from [stg_spatial_gradient()].
#' @param metric `"distance"` or `"strength"`.
#' @param assay,layer Expression source for Seurat input.
#' @param method Correlation method.
#' @param min_cells Minimum complete cells.
#' @return A feature-level correlation table with BH-adjusted P values.
#' @export
stg_gradient_test <- function(
    features,
    gradient,
    metric = c("distance", "strength"),
    assay = NULL,
    layer = "data",
    method = c("spearman", "pearson"),
    min_cells = 20L) {
  metric <- match.arg(metric)
  method <- match.arg(method)
  matrix <- if (inherits(features, "Seurat")) {
    stg_layer_data(features, assay = assay, layer = layer)
  } else {
    features
  }
  .stg_check_columns(gradient, c("CellID", metric), "gradient")
  common <- intersect(colnames(matrix), gradient$CellID)
  if (length(common) < min_cells) {
    .stg_abort("Too few common cells for gradient testing.")
  }
  value <- gradient[[metric]][match(common, gradient$CellID)]
  complete_metric <- is.finite(value)
  common <- common[complete_metric]
  value <- value[complete_metric]
  result <- lapply(seq_len(nrow(matrix)), function(i) {
    feature <- as.numeric(matrix[i, common])
    complete <- is.finite(feature) & is.finite(value)
    if (sum(complete) < min_cells || stats::sd(feature[complete]) == 0) {
      return(c(estimate = NA_real_, p_value = NA_real_, n = sum(complete)))
    }
    test <- suppressWarnings(stats::cor.test(
      feature[complete],
      value[complete],
      method = method,
      exact = FALSE
    ))
    c(
      estimate = unname(test$estimate),
      p_value = test$p.value,
      n = sum(complete)
    )
  })
  out <- as.data.frame(do.call(rbind, result))
  out$feature <- rownames(matrix)
  out$p_adj <- stats::p.adjust(out$p_value, method = "BH")
  out <- out[, c("feature", "estimate", "p_value", "p_adj", "n")]
  out[order(out$p_value), , drop = FALSE]
}
