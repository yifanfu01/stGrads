# Joint morphology-transcriptome analysis.

#' Flag morphology quality-control results
#'
#' Quality control adds flags and does not remove cells.
#'
#' @param morphology Combined cell and nuclear morphology.
#' @param lower_quantile,upper_quantile Empirical size limits.
#' @param max_nucleus_fraction Maximum accepted nuclear fraction.
#' @param max_circularity Maximum accepted circularity.
#' @return Morphology with QC flags.
#' @export
stg_morphology_qc <- function(
    morphology,
    lower_quantile = 0.001,
    upper_quantile = 0.999,
    max_nucleus_fraction = 1.05,
    max_circularity = 1.10) {
  x <- as.data.frame(morphology)
  required <- c(
    "area_um2_cell",
    "area_um2_nuc",
    "perimeter_um_cell",
    "circularity_cell",
    "solidity_cell",
    "nucleus_fraction",
    "cytoplasm_area_um2"
  )
  .stg_check_columns(x, required, "morphology")
  positive <- is.finite(x$area_um2_cell) & x$area_um2_cell > 0 &
    is.finite(x$area_um2_nuc) & x$area_um2_nuc > 0 &
    is.finite(x$perimeter_um_cell) & x$perimeter_um_cell > 0
  nested <- is.finite(x$nucleus_fraction) &
    x$nucleus_fraction > 0 &
    x$nucleus_fraction <= max_nucleus_fraction &
    x$cytoplasm_area_um2 > 0
  shape_ok <- is.finite(x$circularity_cell) &
    x$circularity_cell > 0 &
    x$circularity_cell <= max_circularity &
    is.finite(x$solidity_cell) &
    x$solidity_cell > 0 &
    x$solidity_cell <= 1.01
  cell_bounds <- stats::quantile(
    x$area_um2_cell[positive],
    c(lower_quantile, upper_quantile),
    na.rm = TRUE,
    names = FALSE
  )
  nucleus_bounds <- stats::quantile(
    x$area_um2_nuc[positive],
    c(lower_quantile, upper_quantile),
    na.rm = TRUE,
    names = FALSE
  )
  size_ok <- x$area_um2_cell >= cell_bounds[[1]] &
    x$area_um2_cell <= cell_bounds[[2]] &
    x$area_um2_nuc >= nucleus_bounds[[1]] &
    x$area_um2_nuc <= nucleus_bounds[[2]]
  x$morph_qc_positive_geometry <- positive
  x$morph_qc_nucleus_nested <- nested
  x$morph_qc_shape_range <- shape_ok
  x$morph_qc_size_range <- size_ok
  x$morph_qc_pass <- positive & nested & shape_ok & size_ok
  x
}

#' Prepare morphology from a Visium HD Space Ranger output
#'
#' @param outs_dir Space Ranger `outs` directory.
#' @param cell_file,nucleus_file Paths relative to `segmented_outputs`.
#' @param microns_per_pixel Optional manual scale. When `NULL`, it is read from
#'   the Space Ranger scale-factor JSON.
#' @param chip Optional chip prefix used to create Seurat-compatible CellIDs.
#' @param run_qc Run [stg_morphology_qc()].
#' @param quiet Suppress geometry read messages.
#' @return Combined cell and nuclear morphology.
#' @export
stg_prepare_hd_morphology <- function(
    outs_dir,
    cell_file = "cell_segmentations.geojson",
    nucleus_file = "nucleus_segmentations.geojson",
    microns_per_pixel = NULL,
    chip = NULL,
    run_qc = TRUE,
    quiet = TRUE) {
  segmented_dir <- file.path(path.expand(outs_dir), "segmented_outputs")
  if (is.null(microns_per_pixel)) {
    scale_factors <- stg_read_hd_scalefactors(segmented_dir)
    microns_per_pixel <- scale_factors$microns_per_pixel
  }
  cell <- stg_morphology(
    file.path(segmented_dir, cell_file),
    microns_per_pixel = microns_per_pixel,
    quiet = quiet
  )
  nucleus <- stg_morphology(
    file.path(segmented_dir, nucleus_file),
    microns_per_pixel = microns_per_pixel,
    quiet = quiet
  )
  out <- stg_combine_cell_nucleus(cell, nucleus)
  if (!is.null(chip)) {
    out$segment_id <- out$CellID
    out$CellID <- stg_format_hd_cell_id(out$CellID, chip = chip)
    rownames(out) <- out$CellID
  }
  if (run_qc) out <- stg_morphology_qc(out)
  attr(out, "microns_per_pixel") <- microns_per_pixel
  out
}

#' Attach morphology to a legacy or current Seurat object
#'
#' @param object A Seurat object.
#' @param morphology Morphology table.
#' @param cell_id_col Morphology identifier column.
#' @return The updated object.
#' @export
stg_add_morphology <- function(
    object,
    morphology,
    cell_id_col = "CellID") {
  .stg_require("SeuratObject", "to attach morphology metadata")
  if (!inherits(object, "Seurat")) {
    .stg_abort("object must be a Seurat object.")
  }
  x <- as.data.frame(morphology)
  .stg_check_columns(x, cell_id_col, "morphology")
  ids <- as.character(x[[cell_id_col]])
  if (anyDuplicated(ids)) {
    .stg_abort("Morphology CellID values must be unique.")
  }
  rownames(x) <- ids
  overlap <- intersect(colnames(object), ids)
  if (!length(overlap)) {
    .stg_abort("No CellID overlap between morphology and the Seurat object.")
  }
  metadata <- x[
    overlap,
    setdiff(names(x), cell_id_col),
    drop = FALSE
  ]
  SeuratObject::AddMetaData(object, metadata)
}

#' Fit a PCA-based morphology atypia score
#'
#' Features are robustly standardized before PCA. The score is exploratory and
#' should be compared at the biological-replicate level.
#'
#' @param metadata Cell-level metadata.
#' @param subset Logical vector selecting cells used to fit the model.
#' @param features Morphology features.
#' @param reverse_features Features whose lower values indicate atypia.
#' @param score_prefix Output prefix.
#' @return A list containing updated metadata, PCA model, and loadings.
#' @export
stg_morphology_atypia <- function(
    metadata,
    subset = rep(TRUE, nrow(metadata)),
    features = c(
      "area_um2_nuc",
      "nucleus_fraction",
      "eccentricity_nuc",
      "nucleus_centroid_displacement_norm",
      "boundary_complexity_cell",
      "circularity_cell",
      "solidity_cell"
    ),
    reverse_features = c("circularity_cell", "solidity_cell"),
    score_prefix = "morph_atypia") {
  md <- as.data.frame(metadata)
  .stg_check_columns(md, features, "metadata")
  use <- subset & stats::complete.cases(md[, features, drop = FALSE])
  if (sum(use) < max(20L, length(features) * 3L)) {
    .stg_abort("Too few complete cells for morphology PCA.")
  }
  scaled <- as.data.frame(lapply(
    md[use, features, drop = FALSE],
    .stg_robust_z
  ))
  reverse <- intersect(reverse_features, names(scaled))
  scaled[reverse] <- lapply(scaled[reverse], function(x) -x)
  model <- stats::prcomp(scaled, center = FALSE, scale. = FALSE)
  if (sum(model$rotation[, 1]) < 0) {
    model$rotation[, 1] <- -model$rotation[, 1]
    model$x[, 1] <- -model$x[, 1]
  }
  score <- rep(NA_real_, nrow(md))
  score[use] <- .stg_robust_z(model$x[, 1])
  state <- rep(NA_character_, nrow(md))
  quantiles <- stats::quantile(score[use], c(1 / 3, 2 / 3), na.rm = TRUE)
  state[use & score <= quantiles[[1]]] <- "low"
  state[use & score > quantiles[[1]] & score <= quantiles[[2]]] <-
    "intermediate"
  state[use & score > quantiles[[2]]] <- "high"
  md[[paste0(score_prefix, "_score")]] <- score
  md[[paste0(score_prefix, "_state")]] <- factor(
    state,
    levels = c("low", "intermediate", "high")
  )
  list(
    metadata = md,
    model = model,
    loadings = model$rotation[, 1],
    features = features
  )
}

#' Aggregate Seurat counts into sparse pseudobulks
#'
#' @param object A Seurat object.
#' @param group_cols Metadata grouping columns.
#' @param assay Assay name.
#' @param layer Count layer or legacy slot.
#' @param min_cells Minimum cells per pseudobulk.
#' @return A list with counts, metadata, and cell counts.
#' @export
stg_pseudobulk <- function(
    object,
    group_cols,
    assay = NULL,
    layer = "counts",
    min_cells = 20L) {
  counts <- stg_layer_data(object, assay = assay, layer = layer)
  md <- object[[]][colnames(counts), , drop = FALSE]
  .stg_check_columns(md, group_cols, "Seurat metadata")
  complete <- stats::complete.cases(md[, group_cols, drop = FALSE])
  counts <- counts[, complete, drop = FALSE]
  md <- md[complete, , drop = FALSE]
  group <- interaction(md[, group_cols, drop = FALSE], sep = "||", drop = TRUE)
  group_size <- table(group)
  valid <- names(group_size)[group_size >= min_cells]
  keep <- group %in% valid
  counts <- counts[, keep, drop = FALSE]
  md <- md[keep, , drop = FALSE]
  group <- droplevels(group[keep])
  design <- Matrix::sparse.model.matrix(~0 + group)
  colnames(design) <- sub("^group", "", colnames(design))
  pseudo <- counts %*% design
  sample_metadata <- md[match(levels(group), group), group_cols, drop = FALSE]
  rownames(sample_metadata) <- levels(group)
  list(
    counts = pseudo,
    metadata = sample_metadata,
    n_cells = table(group)
  )
}
