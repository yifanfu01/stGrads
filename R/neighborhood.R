# Spatial-neighborhood and tissue-interface analysis.

.stg_robust_z <- function(x) {
  center <- stats::median(x, na.rm = TRUE)
  spread <- stats::mad(x, center = center, constant = 1.4826, na.rm = TRUE)
  if (!is.finite(spread) || spread == 0) {
    spread <- stats::sd(x, na.rm = TRUE)
  }
  if (!is.finite(spread) || spread == 0) {
    return(rep(0, length(x)))
  }
  (x - center) / spread
}

#' Compute multiscale spatial neighborhoods
#'
#' Each sample is processed independently to prevent links across tissue
#' sections. The output includes neighbor counts, cell-type proportions, and
#' nearest-type distances.
#'
#' @param metadata Cell-level metadata.
#' @param coordinates Optional coordinate table. When `NULL`, coordinates are
#'   read from `x_col` and `y_col` in metadata.
#' @param sample_col Sample or ROI column.
#' @param type_col Cell-type column.
#' @param x_col,y_col Coordinate columns.
#' @param cell_id_col Cell identifier column. Row names are used when `NULL`.
#' @param radii Neighborhood radii in coordinate units.
#' @param k_max Maximum nearest neighbors retained per cell.
#' @param type_levels Optional cell types to quantify.
#' @return A data frame with one row per cell.
#' @export
stg_spatial_neighborhood <- function(
    metadata,
    coordinates = NULL,
    sample_col = "MatchKey",
    type_col = "analysis_celltype",
    x_col = "stg_x",
    y_col = "stg_y",
    cell_id_col = NULL,
    radii = c(30, 50, 100),
    k_max = 60L,
    type_levels = NULL) {
  .stg_require("RANN", "for spatial nearest-neighbor analysis")
  md <- as.data.frame(metadata)
  .stg_check_columns(md, c(sample_col, type_col), "metadata")
  md$CellID <- if (is.null(cell_id_col)) rownames(md) else md[[cell_id_col]]
  if (is.null(md$CellID)) {
    .stg_abort("Supply cell_id_col or metadata row names.")
  }
  if (is.null(coordinates)) {
    .stg_check_columns(md, c(x_col, y_col), "metadata")
    md$.x <- as.numeric(md[[x_col]])
    md$.y <- as.numeric(md[[y_col]])
  } else {
    xy <- stg_get_coordinates(
      coordinates,
      x_col = x_col,
      y_col = y_col,
      cell_col = cell_id_col
    )
    index <- match(md$CellID, xy$CellID)
    md$.x <- xy$x[index]
    md$.y <- xy$y[index]
  }
  if (is.null(type_levels)) {
    type_levels <- sort(unique(stats::na.omit(as.character(md[[type_col]]))))
  }

  sample_ids <- unique(as.character(md[[sample_col]]))
  result <- lapply(sample_ids, function(sample_id) {
    index <- which(
      md[[sample_col]] == sample_id &
        is.finite(md$.x) & is.finite(md$.y)
    )
    if (length(index) < 2L) return(NULL)
    coordinate_matrix <- as.matrix(md[index, c(".x", ".y"), drop = FALSE])
    k <- min(k_max + 1L, nrow(coordinate_matrix))
    nearest <- RANN::nn2(coordinate_matrix, k = k)
    neighbor_index <- nearest$nn.idx[, -1, drop = FALSE]
    neighbor_distance <- nearest$nn.dists[, -1, drop = FALSE]
    types <- as.character(md[[type_col]][index])
    neighbor_types <- matrix(
      types[neighbor_index],
      nrow = nrow(neighbor_index)
    )
    out <- data.frame(
      CellID = md$CellID[index],
      sample = sample_id,
      stringsAsFactors = FALSE
    )
    for (radius in radii) {
      inside <- neighbor_distance <= radius
      typed <- !is.na(neighbor_types)
      denominator <- rowSums(inside & typed)
      out[[paste0("neighbor_count_", radius)]] <- rowSums(inside)
      for (cell_type in type_levels) {
        is_type <- neighbor_types == cell_type
        count <- rowSums(inside & is_type, na.rm = TRUE)
        safe_type <- make.names(cell_type)
        out[[paste0("neighbor_n_", safe_type, "_", radius)]] <- count
        out[[paste0("neighbor_prop_", safe_type, "_", radius)]] <-
          count / pmax(1, denominator)
      }
    }
    for (cell_type in type_levels) {
      distance <- neighbor_distance
      distance[neighbor_types != cell_type | is.na(neighbor_types)] <- Inf
      minimum <- apply(distance, 1, min)
      minimum[!is.finite(minimum)] <- NA_real_
      out[[paste0("nearest_", make.names(cell_type))]] <- minimum
    }
    out
  })
  out <- do.call(rbind, result)
  rownames(out) <- NULL
  out
}

#' Compute an approximate signed tumor-interface distance
#'
#' Tumor cells receive negative distances to the nearest non-tumor cell and
#' non-tumor cells receive positive distances to the nearest tumor cell.
#' This is a nearest-opposite-cell approximation rather than an exact
#' histological boundary.
#'
#' @param metadata Cell-level metadata containing coordinates.
#' @param sample_col,type_col,x_col,y_col Column names.
#' @param tumor_label Tumor-cell label.
#' @param interface_width Width used to define edge zones.
#' @return Metadata with signed distance and interface zone.
#' @export
stg_tumor_interface <- function(
    metadata,
    sample_col = "MatchKey",
    type_col = "analysis_celltype",
    x_col = "stg_x",
    y_col = "stg_y",
    tumor_label = "Tumor",
    interface_width = 50) {
  .stg_require("RANN", "for tumor-interface distance")
  md <- as.data.frame(metadata)
  .stg_check_columns(
    md,
    c(sample_col, type_col, x_col, y_col),
    "metadata"
  )
  signed <- rep(NA_real_, nrow(md))
  for (sample_id in unique(as.character(md[[sample_col]]))) {
    valid <- which(
      md[[sample_col]] == sample_id &
        !is.na(md[[type_col]]) &
        is.finite(md[[x_col]]) & is.finite(md[[y_col]])
    )
    tumor <- valid[md[[type_col]][valid] == tumor_label]
    other <- valid[md[[type_col]][valid] != tumor_label]
    if (!length(tumor) || !length(other)) next
    tumor_xy <- as.matrix(md[tumor, c(x_col, y_col), drop = FALSE])
    other_xy <- as.matrix(md[other, c(x_col, y_col), drop = FALSE])
    signed[tumor] <- -RANN::nn2(
      data = other_xy,
      query = tumor_xy,
      k = 1
    )$nn.dists[, 1]
    signed[other] <- RANN::nn2(
      data = tumor_xy,
      query = other_xy,
      k = 1
    )$nn.dists[, 1]
  }
  md$tumor_interface_signed_distance <- signed
  md$tumor_interface_zone <- cut(
    signed,
    breaks = c(-Inf, -interface_width, 0, interface_width, Inf),
    labels = c(
      "tumor_core",
      "tumor_edge",
      "stromal_edge",
      "distal_stroma"
    )
  )
  md
}

#' Calculate a stromal-barrier proxy
#'
#' The default score combines local fibroblast abundance and distance to the
#' nearest T cell. A high score represents a fibroblast-rich, T-cell-distant
#' tumor neighborhood.
#'
#' @param metadata Metadata containing neighborhood columns.
#' @param fibroblast_col Fibroblast-neighborhood proportion column.
#' @param tcell_distance_col Nearest-T-cell distance column.
#' @param type_col Tumor annotation column.
#' @param tumor_label Tumor-cell label.
#' @param output_col Output score column.
#' @return Updated metadata.
#' @export
stg_stromal_barrier <- function(
    metadata,
    fibroblast_col,
    tcell_distance_col,
    type_col = "analysis_celltype",
    tumor_label = "Tumor",
    output_col = "stromal_barrier_proxy") {
  md <- as.data.frame(metadata)
  .stg_check_columns(
    md,
    c(fibroblast_col, tcell_distance_col, type_col),
    "metadata"
  )
  score <- .stg_robust_z(md[[fibroblast_col]]) +
    .stg_robust_z(log1p(md[[tcell_distance_col]]))
  score[md[[type_col]] != tumor_label] <- NA_real_
  md[[output_col]] <- score
  md
}
