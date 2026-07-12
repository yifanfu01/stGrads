# Evidence-based refinement of mixed cell-type segments.

.stg_rescale01 <- function(x) {
  limits <- range(x, na.rm = TRUE)
  if (!all(is.finite(limits)) || diff(limits) == 0) {
    return(rep(0, length(x)))
  }
  (x - limits[[1]]) / diff(limits)
}

#' Score marker programs without stochastic control-gene sampling
#'
#' Scores are the mean z-standardized expression of available genes. This
#' deterministic implementation is suitable for package demos and reproducible
#' doublet refinement.
#'
#' @param object A Seurat object or gene-by-cell matrix.
#' @param gene_sets Named list of marker genes.
#' @param assay Assay name for Seurat input.
#' @param layer Expression layer or legacy slot.
#' @param min_genes Minimum available genes per program.
#' @return A cell-by-program score data frame.
#' @export
stg_marker_programs <- function(
    object,
    gene_sets,
    assay = NULL,
    layer = "data",
    min_genes = 2L) {
  expression <- if (inherits(object, "Seurat")) {
    stg_layer_data(object, assay = assay, layer = layer)
  } else {
    object
  }
  if (!inherits(expression, "Matrix") && !is.matrix(expression)) {
    .stg_abort("object must be a Seurat object or gene-by-cell matrix.")
  }
  if (is.null(names(gene_sets)) || any(names(gene_sets) == "")) {
    .stg_abort("gene_sets must be a named list.")
  }
  score <- lapply(names(gene_sets), function(program) {
    genes <- intersect(gene_sets[[program]], rownames(expression))
    if (length(genes) < min_genes) {
      warning(
        "Program '", program, "' has fewer than ", min_genes,
        " available genes and was set to NA.",
        call. = FALSE
      )
      return(rep(NA_real_, ncol(expression)))
    }
    matrix <- as.matrix(expression[genes, , drop = FALSE])
    gene_mean <- rowMeans(matrix)
    gene_sd <- apply(matrix, 1, stats::sd)
    gene_sd[!is.finite(gene_sd) | gene_sd == 0] <- 1
    standardized <- sweep(matrix, 1, gene_mean, "-")
    standardized <- sweep(standardized, 1, gene_sd, "/")
    colMeans(standardized)
  })
  out <- as.data.frame(score, check.names = FALSE)
  names(out) <- names(gene_sets)
  rownames(out) <- colnames(expression)
  attr(out, "available_genes") <- lapply(
    gene_sets,
    intersect,
    y = rownames(expression)
  )
  out
}

#' Calculate joint marker-program overlap
#'
#' The minimum of two independently rescaled scores is high only when both
#' programs are high in the same spatial unit.
#'
#' @param score_a,score_b Numeric program scores.
#' @param method `"minimum"` or `"geometric_mean"`.
#' @return A numeric overlap score between zero and one.
#' @export
stg_program_overlap <- function(
    score_a,
    score_b,
    method = c("minimum", "geometric_mean")) {
  method <- match.arg(method)
  a <- .stg_rescale01(score_a)
  b <- .stg_rescale01(score_b)
  if (method == "minimum") pmin(a, b) else sqrt(a * b)
}

#' Integrate evidence for candidate composite segments
#'
#' This function does not split image polygons. It prioritizes RCTD doublets
#' for visual review or downstream re-segmentation by integrating spatial
#' support, morphology, transcript complexity, and dual-marker overlap.
#'
#' @param metadata Cell-level metadata.
#' @param support_col Spatial-support logical column.
#' @param cell_area_col,nucleus_area_col Morphology columns.
#' @param count_col,feature_col Transcript-complexity columns.
#' @param overlap_col Optional dual-marker overlap column.
#' @param sample_col Optional sample column for within-sample scaling.
#' @param spot_class_col,doublet_label RCTD doublet definition.
#' @param weights Named evidence weights.
#' @param high_threshold,moderate_threshold Evidence-score thresholds.
#' @return Metadata with component evidence and refinement classes.
#' @export
stg_refine_doublets <- function(
    metadata,
    support_col = "both_types_supported",
    cell_area_col = "area_um2_cell",
    nucleus_area_col = "area_um2_nuc",
    count_col = "nCount_Spatial.Polygons",
    feature_col = "nFeature_Spatial.Polygons",
    overlap_col = NULL,
    sample_col = NULL,
    spot_class_col = "spot_class",
    doublet_label = "doublet_certain",
    weights = c(
      spatial_support = 2,
      cell_area = 1,
      nucleus_area = 0.5,
      transcript_count = 1,
      transcript_features = 1,
      marker_overlap = 2
    ),
    high_threshold = 0.70,
    moderate_threshold = 0.45) {
  md <- as.data.frame(metadata)
  required <- c(
    spot_class_col,
    support_col,
    cell_area_col,
    nucleus_area_col,
    count_col,
    feature_col
  )
  if (!is.null(overlap_col)) required <- c(required, overlap_col)
  if (!is.null(sample_col)) required <- c(required, sample_col)
  .stg_check_columns(md, required, "metadata")

  group <- if (is.null(sample_col)) {
    rep("all", nrow(md))
  } else {
    as.character(md[[sample_col]])
  }
  scale_grouped <- function(x) {
    out <- rep(NA_real_, length(x))
    for (g in unique(group)) {
      index <- which(group == g)
      z <- .stg_robust_z(x[index])
      out[index] <- stats::plogis(z)
    }
    out
  }

  evidence <- data.frame(
    spatial_support = as.numeric(md[[support_col]] %in% TRUE),
    cell_area = scale_grouped(md[[cell_area_col]]),
    nucleus_area = scale_grouped(md[[nucleus_area_col]]),
    transcript_count = scale_grouped(log1p(md[[count_col]])),
    transcript_features = scale_grouped(log1p(md[[feature_col]])),
    marker_overlap = if (is.null(overlap_col)) {
      NA_real_
    } else {
      .stg_rescale01(md[[overlap_col]])
    }
  )
  active_weights <- weights[intersect(names(weights), names(evidence))]
  available <- names(active_weights)[vapply(
    evidence[names(active_weights)],
    function(x) any(is.finite(x)),
    logical(1)
  )]
  numerator <- rowSums(
    sweep(
      as.matrix(evidence[available]),
      2,
      active_weights[available],
      "*"
    ),
    na.rm = TRUE
  )
  denominator <- rowSums(
    sweep(
      is.finite(as.matrix(evidence[available])),
      2,
      active_weights[available],
      "*"
    )
  )
  score <- numerator / denominator
  is_doublet <- md[[spot_class_col]] == doublet_label
  score[!is_doublet] <- NA_real_
  class <- rep(NA_character_, nrow(md))
  class[is_doublet & score >= high_threshold] <-
    "high_confidence_composite"
  class[
    is_doublet & score < high_threshold & score >= moderate_threshold
  ] <- "moderate_evidence_composite"
  class[is_doublet & score < moderate_threshold] <-
    "low_evidence_mixture"

  names(evidence) <- paste0("stg_evidence_", names(evidence))
  cbind(
    md,
    evidence,
    stg_composite_score = score,
    stg_refinement_class = factor(
      class,
      levels = c(
        "low_evidence_mixture",
        "moderate_evidence_composite",
        "high_confidence_composite"
      )
    )
  )
}

#' Calculate expression residuals for a doublet pair
#'
#' For each sample, the residual is doublet log-expression minus the average
#' log-expression of the two constituent singlet populations.
#' This is a baseline-deviation statistic, not direct proof of induced
#' cell-cell interaction.
#'
#' @param object A Seurat object.
#' @param pair Canonical pair such as `"Duct2__Fibroblast"`.
#' @param sample_col Sample or ROI column.
#' @param assay,layer Expression source.
#' @param spot_class_col,first_type_col,second_type_col RCTD columns.
#' @param support_col Optional logical column restricting doublets.
#' @param min_cells Minimum cells in each pseudobulk state.
#' @return A gene-by-sample residual matrix.
#' @export
stg_doublet_expression_residual <- function(
    object,
    pair,
    sample_col = "MatchKey",
    assay = NULL,
    layer = "counts",
    spot_class_col = "spot_class",
    first_type_col = "first_type",
    second_type_col = "second_type",
    support_col = NULL,
    min_cells = 20L) {
  counts <- stg_layer_data(object, assay = assay, layer = layer)
  md <- object[[]][colnames(counts), , drop = FALSE]
  .stg_check_columns(
    md,
    c(sample_col, spot_class_col, first_type_col, second_type_col),
    "Seurat metadata"
  )
  types <- strsplit(pair, "__", fixed = TRUE)[[1]]
  if (length(types) != 2L) {
    .stg_abort("pair must contain two cell types separated by '__'.")
  }
  md$.pair <- stg_canonical_pair(
    md[[first_type_col]],
    md[[second_type_col]]
  )
  is_doublet <- md[[spot_class_col]] == "doublet_certain" &
    md$.pair == pair
  if (!is.null(support_col)) {
    .stg_check_columns(md, support_col, "Seurat metadata")
    is_doublet <- is_doublet & md[[support_col]] %in% TRUE
  }
  state <- rep(NA_character_, nrow(md))
  state[is_doublet] <- "Doublet"
  state[
    md[[spot_class_col]] == "singlet" &
      md[[first_type_col]] == types[[1]]
  ] <- "SingletA"
  state[
    md[[spot_class_col]] == "singlet" &
      md[[first_type_col]] == types[[2]]
  ] <- "SingletB"
  md$.state <- state
  md$.pb_group <- ifelse(
    is.na(state),
    NA_character_,
    paste(md[[sample_col]], state, sep = "||")
  )
  size <- table(md$.pb_group, useNA = "no")
  valid_groups <- names(size)[size >= min_cells]
  keep <- md$.pb_group %in% valid_groups
  group <- factor(md$.pb_group[keep])
  design <- Matrix::sparse.model.matrix(~0 + group)
  colnames(design) <- sub("^group", "", colnames(design))
  pseudo <- counts[, keep, drop = FALSE] %*% design
  library_size <- Matrix::colSums(pseudo)
  log_cpm <- log2(
    sweep(as.matrix(pseudo), 2, library_size, "/") * 1e6 + 2
  )
  samples <- unique(as.character(md[[sample_col]]))
  residual <- lapply(samples, function(sample_id) {
    required <- paste(
      sample_id,
      c("Doublet", "SingletA", "SingletB"),
      sep = "||"
    )
    if (!all(required %in% colnames(log_cpm))) return(NULL)
    log_cpm[, required[[1]]] -
      0.5 * (log_cpm[, required[[2]]] + log_cpm[, required[[3]]])
  })
  names(residual) <- samples
  residual <- residual[!vapply(residual, is.null, logical(1))]
  if (!length(residual)) {
    .stg_abort("No sample contains all three eligible pseudobulk states.")
  }
  do.call(cbind, residual)
}
