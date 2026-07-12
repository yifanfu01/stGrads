# Backward-compatible API for stGrads 0.1.x scripts.

#' @rdname stGrads-legacy
#' @export
calculate_distance <- function(query_col, query_row, ref_col, ref_row) {
  sqrt((query_col - ref_col)^2 + (query_row - ref_row)^2)
}

#' @rdname stGrads-legacy
#' @export
FindPrimSpot <- function(
    seurat.obj,
    celltype_prop,
    celltype = NULL,
    probs = 0.9) {
  if (is.null(celltype)) celltype <- celltype_prop
  metadata <- seurat.obj[[]]
  .stg_check_columns(metadata, celltype_prop, "Seurat metadata")
  cutoff <- stats::quantile(
    metadata[[celltype_prop]],
    probs = probs,
    na.rm = TRUE
  )
  seurat.obj[[celltype]] <- ifelse(
    metadata[[celltype_prop]] > cutoff,
    celltype,
    "Others"
  )
  seurat.obj
}

.stg_legacy_model <- function(model, self_decay = NULL) {
  if (identical(model, "diy")) {
    if (!is.function(self_decay)) {
      .stg_abort("self_decay must be a function when model = 'diy'.")
    }
    return(self_decay)
  }
  switch(
    model,
    Linear = "inverse",
    Exp = "exponential",
    Lg = "logarithmic",
    Log = "logarithmic",
    "inverse"
  )
}

.stg_legacy_gradient_output <- function(result, calc.strength) {
  if (!nrow(result)) return(data.frame())
  out <- data.frame(
    query_barcode = result$CellID,
    distance = result$distance,
    nearst_barcode = result$nearest_reference,
    stringsAsFactors = FALSE
  )
  if (calc.strength) {
    out$strength <- result$references_in_radius
    out$strength.sum <- result$strength
  }
  out
}

#' @rdname stGrads-legacy
#' @export
CalcNearDis <- function(
    seurat.obj,
    celltype,
    pheno_choose = NULL,
    calc.strength = FALSE,
    model = "Linear",
    max.r = 10,
    self_decay = NULL) {
  if (is.null(pheno_choose)) pheno_choose <- celltype
  result <- stg_spatial_gradient(
    object = seurat.obj,
    label_col = celltype,
    reference = pheno_choose,
    query = "Others",
    max_distance = max.r,
    decay = .stg_legacy_model(model, self_decay)
  )
  .stg_legacy_gradient_output(result, calc.strength)
}

#' @rdname stGrads-legacy
#' @export
CalcNearDis_HD <- function(
    seurat.obj,
    celltype,
    query_celltype = NULL,
    pheno_choose = NULL,
    calc.strength = FALSE,
    model = "Linear",
    resolution = 8,
    max.r = 10) {
  if (is.null(pheno_choose)) pheno_choose <- celltype
  coordinates <- stg_get_coordinates(seurat.obj)

  # Preserve the historical resolution multiplier when coordinates are bins.
  if (
    !all(c("centroid_x_um_cell", "centroid_y_um_cell") %in%
      names(seurat.obj[[]]))
  ) {
    coordinates$x <- coordinates$x * resolution
    coordinates$y <- coordinates$y * resolution
  }
  result <- stg_spatial_gradient(
    object = seurat.obj,
    label_col = celltype,
    reference = pheno_choose,
    query = query_celltype,
    coordinates = coordinates,
    x_col = "x",
    y_col = "y",
    cell_id_col = "CellID",
    max_distance = max.r,
    decay = .stg_legacy_model(model)
  )
  .stg_legacy_gradient_output(result, calc.strength)
}

.stg_add_legacy_metric <- function(object, info, column, source) {
  value <- rep(0, ncol(object))
  names(value) <- colnames(object)
  index <- match(info$query_barcode, names(value))
  value[index[!is.na(index)]] <- as.numeric(source[!is.na(index)])
  object[[column]] <- value
  object
}

#' @rdname stGrads-legacy
#' @export
PlotNearDis <- function(
    seurat.obj,
    nearest_ref_info,
    color = NULL,
    shape = 21,
    max.dis = 20,
    image.alpha = 0,
    img.use = "lowres",
    pt.size.factor = 4e3) {
  .stg_require("Seurat", "for legacy spatial plotting")
  if (is.null(color)) color <- c("darkblue", "yellow")
  object <- .stg_add_legacy_metric(
    seurat.obj,
    nearest_ref_info,
    "distance",
    nearest_ref_info$distance
  )
  Seurat::SpatialFeaturePlot(
    object,
    features = "distance",
    max.cutoff = max.dis,
    shape = shape,
    image.scale = img.use,
    image.alpha = image.alpha,
    pt.size.factor = pt.size.factor
  ) +
    ggplot2::scale_fill_gradient(low = color[[1]], high = color[[2]])
}

#' @rdname stGrads-legacy
#' @export
PlotStrengthDis <- function(
    seurat.obj,
    nearest_ref_info,
    color = NULL,
    image.alpha = 0,
    img.use = "lowres",
    shape = 21,
    pt.size.factor = 4e3) {
  .stg_require("Seurat", "for legacy spatial plotting")
  if (is.null(color)) color <- c("lightgrey", "darkgreen")
  object <- .stg_add_legacy_metric(
    seurat.obj,
    nearest_ref_info,
    "strength.sum",
    nearest_ref_info$strength.sum
  )
  Seurat::SpatialFeaturePlot(
    object,
    features = "strength.sum",
    shape = shape,
    image.scale = img.use,
    image.alpha = image.alpha,
    pt.size.factor = pt.size.factor
  ) +
    ggplot2::scale_fill_gradient(low = color[[1]], high = color[[2]])
}

.stg_legacy_expression_frame <- function(
    object,
    info,
    gene,
    assay,
    layer) {
  expression <- stg_layer_data(object, assay = assay, layer = layer)
  if (!gene %in% rownames(expression)) {
    .stg_abort("Gene '", gene, "' was not found.")
  }
  data.frame(
    CellID = colnames(expression),
    expression = as.numeric(expression[gene, ]),
    distance = info$distance[
      match(colnames(expression), info$query_barcode)
    ],
    strength = if ("strength.sum" %in% names(info)) {
      info$strength.sum[match(colnames(expression), info$query_barcode)]
    } else {
      NA_real_
    },
    stringsAsFactors = FALSE
  )
}

#' @rdname stGrads-legacy
#' @export
PlotStrengthExpr <- function(
    seurat.obj,
    nearest_ref_info,
    color = NULL,
    image.alpha = 0,
    pt.size.factor = 4e3,
    layer = "data",
    assay = "SCT",
    gene) {
  if (is.null(color)) color <- "darkgreen"
  d <- .stg_legacy_expression_frame(
    seurat.obj,
    nearest_ref_info,
    gene,
    assay,
    layer
  )
  ggplot2::ggplot(
    d,
    ggplot2::aes(strength, expression)
  ) +
    ggplot2::geom_point(color = color, size = 0.75, alpha = 0.25) +
    ggplot2::geom_smooth(method = "lm", color = "darkred") +
    ggplot2::theme_classic() +
    ggplot2::labs(
      x = "Interaction strength",
      y = paste("Relative expression of", gene)
    )
}

#' @rdname stGrads-legacy
#' @export
PlotDisExpr <- function(
    seurat.obj,
    nearest_ref_info,
    ref_col,
    layer = "data",
    assay = "SCT",
    gene,
    col = "darkred",
    log.trans = FALSE,
    filt_root = FALSE,
    filt_far = NULL) {
  d <- .stg_legacy_expression_frame(
    seurat.obj,
    nearest_ref_info,
    gene,
    assay,
    layer
  )
  if (log.trans) d$distance <- log1p(d$distance)
  if (filt_root) d <- d[is.finite(d$distance) & d$distance > 0, ]
  if (!is.null(filt_far)) d <- d[d$distance <= filt_far, ]
  ggplot2::ggplot(
    d,
    ggplot2::aes(distance, expression)
  ) +
    ggplot2::geom_point(color = ref_col, size = 0.75, alpha = 0.35) +
    ggplot2::geom_smooth(method = "loess", color = col) +
    ggplot2::theme_classic() +
    ggplot2::labs(
      x = "Distance",
      y = paste("Relative expression of", gene)
    )
}

#' @rdname stGrads-legacy
#' @export
PlotDisProp <- function(
    seurat.obj,
    nearest_ref_info,
    ref_col,
    layer = "data",
    assay = "SCT",
    size = 0.8,
    alpha = 0.5,
    prop_cell,
    show.gene = NULL,
    log.trans = FALSE) {
  metadata <- seurat.obj[[]]
  .stg_check_columns(metadata, prop_cell, "Seurat metadata")
  metadata$distance <- nearest_ref_info$distance[
    match(rownames(metadata), nearest_ref_info$query_barcode)
  ]
  if (log.trans) metadata$distance <- log1p(metadata$distance)
  metadata$.stg_prop <- metadata[[prop_cell]]
  p <- ggplot2::ggplot(
    metadata,
    ggplot2::aes(
      x = distance,
      y = .stg_prop
    )
  ) +
    ggplot2::geom_point(color = ref_col, size = size, alpha = alpha) +
    ggplot2::geom_smooth(method = "lm", color = "darkred") +
    ggplot2::theme_classic() +
    ggplot2::labs(
      x = "Distance",
      y = paste("Proportion of", prop_cell)
    )
  p
}

#' @rdname stGrads-legacy
#' @export
CalcDRG <- function(
    seurat.obj,
    nearest_ref_info,
    layer = "data",
    assay = "SCT",
    pthresh = 0.05,
    log.trans = FALSE,
    filt_root = FALSE,
    filt_far = NULL) {
  gradient <- data.frame(
    CellID = nearest_ref_info$query_barcode,
    distance = as.numeric(nearest_ref_info$distance),
    stringsAsFactors = FALSE
  )
  if (log.trans) gradient$distance <- log1p(gradient$distance)
  if (filt_root) gradient <- gradient[gradient$distance > 0, ]
  if (!is.null(filt_far)) gradient <- gradient[gradient$distance <= filt_far, ]
  result <- stg_gradient_test(
    seurat.obj,
    gradient,
    metric = "distance",
    assay = assay,
    layer = layer,
    method = "spearman"
  )
  out <- data.frame(
    rho = result$estimate,
    pvalue = result$p_value,
    row.names = result$feature
  )
  out[out$pvalue < pthresh, , drop = FALSE]
}

#' @rdname stGrads-legacy
#' @export
PlotDRGs <- function(
    DRGs.df,
    rho.cut = 0.2,
    n_show = 10,
    col = c("darkred", "gray", "darkgreen")) {
  d <- as.data.frame(DRGs.df)
  d$feature <- rownames(d)
  d$group <- ifelse(
    d$rho >= rho.cut & d$pvalue < 0.1,
    "Positive",
    ifelse(
      d$rho <= -rho.cut & d$pvalue < 0.1,
      "Negative",
      "Not significant"
    )
  )
  rank_value <- abs(d$rho) * -log10(pmax(d$pvalue, 1e-300))
  label_index <- order(rank_value, decreasing = TRUE)[
    seq_len(min(n_show, nrow(d)))
  ]
  d$label <- ""
  d$label[label_index] <- d$feature[label_index]
  p <- ggplot2::ggplot(
    d,
    ggplot2::aes(
      -log10(pvalue),
      rho,
      color = group
    )
  ) +
    ggplot2::geom_point(size = 1) +
    ggplot2::geom_hline(yintercept = c(-rho.cut, rho.cut), linetype = 3) +
    ggplot2::geom_vline(xintercept = 1, linetype = 3, color = "gray") +
    ggplot2::scale_color_manual(
      values = c(
        Negative = col[[1]],
        `Not significant` = col[[2]],
        Positive = col[[3]]
      )
    ) +
    ggplot2::theme_classic() +
    ggplot2::labs(x = "-log10(P value)", y = "Spearman rho")
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(
      ggplot2::aes(label = label)
    )
  }
  p
}

#' @rdname stGrads-legacy
#' @export
SeuLocation_StConvert <- function(
    seurat_obj,
    assay = "Spatial",
    file.st,
    ref.name) {
  .stg_require("DropletUtils", "to export a 10x HDF5 matrix")
  .stg_require("jsonlite", "to write spatial scale factors")
  .stg_require("SeuratObject", "to read Seurat assay data")
  dir.create(file.st, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(file.st, "spatial"), recursive = TRUE, showWarnings = FALSE)
  counts <- stg_layer_data(seurat_obj, assay = assay, layer = "counts")
  DropletUtils::write10xCounts(
    x = counts,
    gene.symbol = rownames(counts),
    gene.type = "Gene Expression",
    overwrite = TRUE,
    type = "HDF5",
    genome = "GRCh38",
    version = "3",
    chemistry = "Single Cell 3' v1",
    library.ids = ref.name,
    path = file.path(file.st, "filtered_feature_bc_matrix.h5")
  )
  coordinates <- stg_get_coordinates(seurat_obj)
  utils::write.table(
    coordinates,
    file = file.path(file.st, "spatial", "tissue_positions_list.csv"),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE,
    sep = ","
  )
  invisible(file.st)
}
