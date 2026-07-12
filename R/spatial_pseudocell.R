#' Construct spatially aggregated pseudo-cells from segmented data
#'
#' Spatially adjacent segmented units are grouped within each sample and
#' spatial grid. Counts are summed within each group, while the returned
#' cell map preserves the relationship between every original segment and its
#' pseudo-cell. This is designed for sparse Visium HD data and downstream
#' Seurat-style clustering, module scoring, or ligand-receptor analysis.
#'
#' @param object A Seurat object containing segmented units and a count assay.
#' @param group_cols Metadata columns that define independent spatial samples.
#'   Pseudo-cells are never allowed to cross these groups.
#' @param cell_type_col Optional metadata column used to select a population.
#' @param cell_types Optional values retained from `cell_type_col`.
#' @param assay Assay containing counts. Defaults to the default assay.
#' @param layer Count layer or legacy slot name.
#' @param image Optional spatial image passed to [stg_get_coordinates()].
#' @param coordinate_scale Coordinate scale passed to [stg_get_coordinates()].
#' @param grid_size Width of the spatial grid in coordinate units.
#' @param target_cells Target number of original segments per pseudo-cell.
#' @param min_cells Minimum number of segments retained per pseudo-cell.
#' @param max_cells Maximum number of segments retained per pseudo-cell.
#' @param seed Random seed used to split segments within each grid cell.
#' @param as_seurat If `TRUE`, also return a Seurat object containing the
#'   aggregated counts.
#' @return A list with `counts`, `metadata`, `cell_map`, `n_cells`, and,
#'   optionally, `object`.
#' @export
stg_spatial_pseudocells <- function(
    object,
    group_cols,
    cell_type_col = NULL,
    cell_types = NULL,
    assay = NULL,
    layer = "counts",
    image = NULL,
    coordinate_scale = "native",
    grid_size = 200,
    target_cells = 80L,
    min_cells = 8L,
    max_cells = 220L,
    seed = 20260624,
    as_seurat = FALSE) {
  .stg_require("SeuratObject", "to construct spatial pseudo-cells")
  if (!inherits(object, "Seurat")) {
    .stg_abort("object must be a Seurat object.")
  }
  if (length(group_cols) < 1L) {
    .stg_abort("Supply at least one group column, such as 'MatchKey'.")
  }
  if (!is.numeric(grid_size) || length(grid_size) != 1L || grid_size <= 0) {
    .stg_abort("grid_size must be a single positive number.")
  }
  if (target_cells < 1L || min_cells < 1L || max_cells < min_cells) {
    .stg_abort("target_cells, min_cells, and max_cells are invalid.")
  }

  metadata <- object[[]]
  .stg_check_columns(metadata, group_cols, "Seurat metadata")
  if (!is.null(cell_type_col)) {
    .stg_check_columns(metadata, cell_type_col, "Seurat metadata")
    if (is.null(cell_types)) {
      cell_types <- unique(as.character(metadata[[cell_type_col]]))
      cell_types <- cell_types[!is.na(cell_types)]
    }
    if (!length(cell_types)) .stg_abort("cell_types cannot be empty.")
  }

  counts <- .stg_spatial_pseudocell_counts(object, assay, layer)
  coordinates <- stg_get_coordinates(
    object,
    image = image,
    scale = coordinate_scale
  )
  coordinates <- coordinates[!duplicated(coordinates$CellID), , drop = FALSE]

  metadata$CellID <- rownames(metadata)
  keep <- metadata$CellID %in% colnames(counts)
  if (!is.null(cell_type_col)) {
    keep <- keep & !is.na(metadata[[cell_type_col]]) &
      as.character(metadata[[cell_type_col]]) %in% as.character(cell_types)
  }
  metadata <- metadata[keep, , drop = FALSE]
  metadata <- metadata[match(intersect(metadata$CellID, coordinates$CellID), metadata$CellID), , drop = FALSE]
  coordinates <- coordinates[match(metadata$CellID, coordinates$CellID), , drop = FALSE]
  valid <- !is.na(coordinates$x) & !is.na(coordinates$y)
  metadata <- metadata[valid, , drop = FALSE]
  coordinates <- coordinates[valid, , drop = FALSE]
  if (!nrow(metadata)) .stg_abort("No eligible cells have valid counts and coordinates.")

  group_values <- lapply(metadata[, group_cols, drop = FALSE], as.character)
  group_key <- do.call(paste, c(group_values, sep = "__"))
  grid_x <- floor(coordinates$x / grid_size)
  grid_y <- floor(coordinates$y / grid_size)
  grid_id <- paste(group_key, grid_x, grid_y, sep = "__")

  cell_map <- data.frame(
    CellID = metadata$CellID,
    grid_x = grid_x,
    grid_y = grid_y,
    grid_id = grid_id,
    pseudocell_id = NA_character_,
    stringsAsFactors = FALSE
  )
  set.seed(seed)
  for (ids in split(seq_len(nrow(cell_map)), cell_map$grid_id)) {
    shuffled <- sample(ids, length(ids), replace = FALSE)
    part <- floor((seq_along(shuffled) - 1L) / target_cells)
    cell_map$pseudocell_id[shuffled] <- paste0(
      cell_map$grid_id[shuffled], "__part", part
    )
  }

  n_cells <- table(cell_map$pseudocell_id)
  keep_pc <- names(n_cells)[n_cells >= min_cells & n_cells <= max_cells]
  cell_map <- cell_map[cell_map$pseudocell_id %in% keep_pc, , drop = FALSE]
  if (!nrow(cell_map)) {
    .stg_abort("No pseudo-cells passed the size filter. Reduce min_cells or increase grid_size.")
  }

  cells_by_pc <- split(cell_map$CellID, cell_map$pseudocell_id)
  cells_by_pc <- cells_by_pc[vapply(cells_by_pc, function(x) length(x) >= min_cells, logical(1))]
  pseudo_counts <- do.call(cbind, lapply(cells_by_pc, function(ids) {
    Matrix::rowSums(counts[, ids, drop = FALSE])
  }))
  pseudo_counts <- Matrix::Matrix(pseudo_counts, sparse = TRUE)
  colnames(pseudo_counts) <- names(cells_by_pc)

  index <- match(cell_map$CellID, metadata$CellID)
  cell_map$x <- coordinates$x[index]
  cell_map$y <- coordinates$y[index]
  for (column in group_cols) {
    cell_map[[column]] <- as.character(metadata[[column]][index])
  }
  if (!is.null(cell_type_col)) {
    cell_map[[cell_type_col]] <- as.character(metadata[[cell_type_col]][index])
  }
  cell_map <- cell_map[, c(
    "CellID", "pseudocell_id", "grid_id", "grid_x", "grid_y", "x", "y",
    group_cols, if (!is.null(cell_type_col)) cell_type_col
  ), drop = FALSE]
  pseudo_metadata <- do.call(rbind, lapply(names(cells_by_pc), function(id) {
    rows <- cell_map[cell_map$pseudocell_id == id, , drop = FALSE]
    source_rows <- metadata[match(rows$CellID, metadata$CellID), , drop = FALSE]
    out <- as.data.frame(lapply(source_rows[, group_cols, drop = FALSE], function(x) as.character(x[[1]])),
      stringsAsFactors = FALSE
    )
    out$n_segments <- nrow(rows)
    out$x_centroid <- mean(rows$x)
    out$y_centroid <- mean(rows$y)
    out$grid_x <- rows$grid_x[[1]]
    out$grid_y <- rows$grid_y[[1]]
    out
  }))
  rownames(pseudo_metadata) <- names(cells_by_pc)

  result <- list(
    counts = pseudo_counts,
    metadata = pseudo_metadata,
    cell_map = cell_map,
    n_cells = table(cell_map$pseudocell_id),
    parameters = list(
      group_cols = group_cols,
      cell_type_col = cell_type_col,
      cell_types = cell_types,
      grid_size = grid_size,
      target_cells = target_cells,
      min_cells = min_cells,
      max_cells = max_cells,
      seed = seed
    )
  )
  if (isTRUE(as_seurat)) {
    result$object <- SeuratObject::CreateSeuratObject(
      counts = pseudo_counts,
      assay = "RNA",
      meta.data = pseudo_metadata,
      min.cells = 0,
      min.features = 0
    )
  }
  result
}

.stg_spatial_pseudocell_counts <- function(object, assay, layer) {
  if (is.null(assay)) assay <- SeuratObject::DefaultAssay(object)
  layers <- tryCatch(SeuratObject::Layers(object[[assay]]), error = function(e) character())
  count_layers <- grep("^counts", layers, value = TRUE)
  if (length(count_layers) <= 1L) {
    return(stg_layer_data(object, assay = assay, layer = layer))
  }
  matrices <- lapply(count_layers, function(current_layer) {
    SeuratObject::LayerData(object, assay = assay, layer = current_layer)
  })
  genes <- Reduce(intersect, lapply(matrices, rownames))
  if (!length(genes)) .stg_abort("Count layers have no common genes.")
  matrices <- lapply(matrices, function(x) x[genes, , drop = FALSE])
  do.call(cbind, matrices)
}
