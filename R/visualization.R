# Publication-oriented visualizations.

#' Create a pair-specific mixed-unit display class
#'
#' @param metadata Cell-level metadata.
#' @param pair Canonical pair.
#' @param spot_class_col,first_type_col,pair_col,support_col Column names.
#' @param output_col Output display column.
#' @return Updated metadata.
#' @export
stg_classify_pair_display <- function(
    metadata,
    pair,
    spot_class_col = "spot_class",
    first_type_col = "first_type",
    pair_col = "doublet_pair",
    support_col = "contact_evidence",
    output_col = "stg_pair_display") {
  md <- as.data.frame(metadata)
  .stg_check_columns(
    md,
    c(spot_class_col, first_type_col, pair_col),
    "metadata"
  )
  types <- strsplit(pair, "__", fixed = TRUE)[[1]]
  if (length(types) != 2L) {
    .stg_abort("pair must contain two types separated by '__'.")
  }
  display <- rep("Other", nrow(md))
  display[
    md[[spot_class_col]] == "singlet" &
      md[[first_type_col]] == types[[1]]
  ] <- paste(types[[1]], "singlet")
  display[
    md[[spot_class_col]] == "singlet" &
      md[[first_type_col]] == types[[2]]
  ] <- paste(types[[2]], "singlet")
  pair_doublet <- md[[spot_class_col]] == "doublet_certain" &
    md[[pair_col]] == pair
  display[pair_doublet] <- paste("Unsupported", gsub("__", "-", pair))
  if (support_col %in% names(md)) {
    supported <- md[[support_col]] %in% c(
      TRUE,
      "spatially_supported_contact"
    )
    display[pair_doublet & supported] <- paste(
      "Supported",
      gsub("__", "-", pair)
    )
  }
  levels <- c(
    "Other",
    paste(types[[1]], "singlet"),
    paste(types[[2]], "singlet"),
    paste("Unsupported", gsub("__", "-", pair)),
    paste("Supported", gsub("__", "-", pair))
  )
  md[[output_col]] <- factor(display, levels = levels)
  md
}

#' Plot a spatial mixed-unit support map
#'
#' @param metadata Metadata containing coordinates and a display column.
#' @param x_col,y_col Coordinate columns.
#' @param group_col Display-class column.
#' @param colors Optional named colors.
#' @param point_size,alpha Point style.
#' @param reverse_y Reverse the image y axis.
#' @return A `ggplot` object.
#' @export
stg_plot_doublet_map <- function(
    metadata,
    x_col = "stg_x",
    y_col = "stg_y",
    group_col = "stg_pair_display",
    colors = NULL,
    point_size = 0.5,
    alpha = 0.85,
    reverse_y = TRUE) {
  md <- as.data.frame(metadata)
  .stg_check_columns(md, c(x_col, y_col, group_col), "metadata")
  if (is.null(colors)) {
    groups <- levels(factor(md[[group_col]]))
    default <- c(
      "#E5E5E5",
      "#0072B2",
      "#009E73",
      "#F0A35E",
      "#B2182B"
    )
    colors <- stats::setNames(
      rep(default, length.out = length(groups)),
      groups
    )
  }
  md$.stg_x <- md[[x_col]]
  md$.stg_y <- md[[y_col]]
  md$.stg_group <- md[[group_col]]
  p <- ggplot2::ggplot(
    md,
    ggplot2::aes(
      x = .stg_x,
      y = .stg_y,
      color = .stg_group
    )
  ) +
    ggplot2::geom_point(size = point_size, alpha = alpha) +
    ggplot2::scale_color_manual(values = colors, drop = FALSE) +
    ggplot2::coord_fixed() +
    ggplot2::theme_classic() +
    ggplot2::labs(x = NULL, y = NULL, color = NULL)
  if (reverse_y) p <- p + ggplot2::scale_y_reverse()
  p
}

#' Plot a spatial feature from metadata
#'
#' @param metadata Metadata containing coordinates and the feature.
#' @param feature Feature column.
#' @param x_col,y_col Coordinate columns.
#' @param low,mid,high Gradient colors.
#' @param midpoint Optional midpoint.
#' @param point_size Point size.
#' @param reverse_y Reverse the image y axis.
#' @return A `ggplot` object.
#' @export
stg_plot_spatial_feature <- function(
    metadata,
    feature,
    x_col = "stg_x",
    y_col = "stg_y",
    low = "#F7FBFF",
    mid = "#6BAED6",
    high = "#08306B",
    midpoint = NULL,
    point_size = 0.5,
    reverse_y = TRUE) {
  md <- as.data.frame(metadata)
  .stg_check_columns(md, c(x_col, y_col, feature), "metadata")
  md$.stg_x <- md[[x_col]]
  md$.stg_y <- md[[y_col]]
  md$.stg_value <- md[[feature]]
  p <- ggplot2::ggplot(
    md,
    ggplot2::aes(
      x = .stg_x,
      y = .stg_y,
      color = .stg_value
    )
  ) +
    ggplot2::geom_point(size = point_size) +
    ggplot2::coord_fixed() +
    ggplot2::theme_classic() +
    ggplot2::labs(x = NULL, y = NULL, color = feature)
  if (is.null(midpoint)) {
    p <- p + ggplot2::scale_color_gradientn(
      colors = c(low, mid, high),
      na.value = "#E5E5E5"
    )
  } else {
    p <- p + ggplot2::scale_color_gradient2(
      low = low,
      mid = mid,
      high = high,
      midpoint = midpoint,
      na.value = "#E5E5E5"
    )
  }
  if (reverse_y) p <- p + ggplot2::scale_y_reverse()
  p
}

#' Normalize sparse polygon counts
#'
#' Performs library-size normalization followed by `log1p` transformation.
#' The output retains sparse-matrix storage and is suitable for deterministic
#' marker-program scoring in lightweight examples.
#'
#' @param counts A gene-by-cell count matrix.
#' @param scale_factor Target library size.
#' @return A sparse gene-by-cell log-normalized matrix.
#' @export
stg_normalize_counts <- function(counts, scale_factor = 1e4) {
  if (!inherits(counts, "Matrix") && !is.matrix(counts)) {
    .stg_abort("counts must be a gene-by-cell matrix.")
  }
  if (!is.numeric(scale_factor) || length(scale_factor) != 1L ||
      !is.finite(scale_factor) || scale_factor <= 0) {
    .stg_abort("scale_factor must be one positive finite number.")
  }
  counts <- methods::as(counts, "dgCMatrix")
  library_size <- Matrix::colSums(counts)
  if (any(!is.finite(library_size)) || any(library_size <= 0)) {
    .stg_abort("Every cell must have a positive finite library size.")
  }
  scaling <- Matrix::Diagonal(x = scale_factor / library_size)
  normalized <- counts %*% scaling
  dimnames(normalized) <- dimnames(counts)
  methods::as(log1p(normalized), "dgCMatrix")
}

#' Resolve the H&E image shipped with a demo object
#'
#' @param demo A stGrads HD demo list containing an `image$file` entry.
#' @param image_path Optional explicit image path for development workflows.
#' @return The absolute image path.
#' @export
stg_demo_image_path <- function(demo, image_path = NULL) {
  if (!is.null(image_path)) {
    if (!file.exists(image_path)) .stg_abort("image_path does not exist.")
    return(normalizePath(image_path, mustWork = TRUE))
  }
  if (is.null(demo$image$file)) {
    .stg_abort("demo$image$file is required.")
  }
  path <- system.file("extdata", demo$image$file, package = "stGrads")
  if (!nzchar(path) || !file.exists(path)) {
    .stg_abort(
      paste0(
        "The demo H&E image was not found. Supply image_path explicitly ",
        "when running from an unpacked source tree."
      )
    )
  }
  path
}

#' Publication theme used by stGrads figures
#'
#' @param base_size Base font size in points.
#' @param base_family Font family.
#' @return A complete `ggplot2` theme.
#' @export
stg_theme_publication <- function(base_size = 8.5, base_family = "sans") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1),
      plot.subtitle = ggplot2::element_text(
        size = base_size - 0.5,
        color = "#4D4D4D",
        margin = ggplot2::margin(b = 4)
      ),
      plot.caption = ggplot2::element_text(
        size = base_size - 1,
        color = "#666666",
        hjust = 0
      ),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.key.height = grid::unit(3.5, "mm"),
      legend.key.width = grid::unit(3.5, "mm"),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      panel.spacing = grid::unit(2.5, "mm")
    )
}

#' Plot the cropped H&E image from an HD demo
#'
#' @param demo A stGrads HD demo list.
#' @param image_path Optional explicit path to the cropped JPEG.
#' @param show_axes Display full-resolution image coordinates.
#' @return A `ggplot` object.
#' @export
stg_plot_hd_he <- function(demo, image_path = NULL, show_axes = FALSE) {
  if (!requireNamespace("jpeg", quietly = TRUE)) {
    .stg_abort("Package 'jpeg' is required to read the demo H&E image.")
  }
  path <- stg_demo_image_path(demo, image_path = image_path)
  image <- jpeg::readJPEG(path)
  bounds <- demo$image$bounds_fullres
  if (is.null(bounds) || !all(c("xmin", "xmax", "ymin", "ymax") %in% names(bounds))) {
    .stg_abort("demo$image$bounds_fullres is incomplete.")
  }
  p <- ggplot2::ggplot() +
    ggplot2::annotation_raster(
      image,
      xmin = bounds[["xmin"]],
      xmax = bounds[["xmax"]],
      ymin = bounds[["ymin"]],
      ymax = bounds[["ymax"]]
    ) +
    ggplot2::coord_fixed(expand = FALSE) +
    ggplot2::scale_y_reverse() +
    stg_theme_publication() +
    ggplot2::labs(x = NULL, y = NULL)
  if (!show_axes) {
    p <- p + ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank()
    )
  }
  p
}

.stg_polygon_data <- function(metadata, polygons, feature, cell_id_col) {
  md <- as.data.frame(metadata)
  pg <- as.data.frame(polygons)
  .stg_check_columns(md, c(cell_id_col, feature), "metadata")
  .stg_check_columns(pg, c(cell_id_col, "x", "y"), "polygons")
  pg$.stg_value <- md[[feature]][match(pg[[cell_id_col]], md[[cell_id_col]])]
  pg$.stg_cell <- pg[[cell_id_col]]
  pg
}

#' Plot a categorical feature on segmentation polygons
#'
#' @param metadata Cell-level metadata.
#' @param polygons Polygon vertices with `CellID`, `x`, and `y` columns.
#' @param feature Categorical metadata column to display.
#' @param cell_id_col Cell identifier column shared by both tables.
#' @param colors Optional named color vector.
#' @param border_color,border_width Polygon border style.
#' @param alpha Polygon fill opacity.
#' @param reverse_y Reverse the image y axis.
#' @return A `ggplot` object.
#' @export
stg_plot_polygon_class <- function(
    metadata,
    polygons,
    feature,
    cell_id_col = "CellID",
    colors = NULL,
    border_color = "#303030",
    border_width = 0.08,
    alpha = 0.95,
    reverse_y = TRUE) {
  pg <- .stg_polygon_data(metadata, polygons, feature, cell_id_col)
  values <- factor(pg$.stg_value)
  pg$.stg_value <- values
  if (is.null(colors)) {
    palette <- c("#E5E5E5", "#0072B2", "#009E73", "#E69F00", "#B2182B")
    colors <- stats::setNames(
      rep(palette, length.out = nlevels(values)),
      levels(values)
    )
  }
  p <- ggplot2::ggplot(
    pg,
    ggplot2::aes(
      x = x,
      y = y,
      group = .stg_cell,
      fill = .stg_value
    )
  ) +
    ggplot2::geom_polygon(
      color = border_color,
      linewidth = border_width,
      alpha = alpha
    ) +
    ggplot2::scale_fill_manual(values = colors, drop = FALSE, na.value = "#E5E5E5") +
    ggplot2::coord_fixed(expand = FALSE) +
    stg_theme_publication() +
    ggplot2::labs(x = NULL, y = NULL, fill = NULL) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank()
    )
  if (reverse_y) p <- p + ggplot2::scale_y_reverse()
  p
}

#' Plot a continuous feature on segmentation polygons
#'
#' @param metadata Cell-level metadata.
#' @param polygons Polygon vertices with `CellID`, `x`, and `y` columns.
#' @param feature Numeric metadata column to display.
#' @param cell_id_col Cell identifier column shared by both tables.
#' @param colors Continuous color palette.
#' @param limits Optional fixed scale limits.
#' @param border_color,border_width Polygon border style.
#' @param reverse_y Reverse the image y axis.
#' @return A `ggplot` object.
#' @export
stg_plot_polygon_feature <- function(
    metadata,
    polygons,
    feature,
    cell_id_col = "CellID",
    colors = c("#F7FBFF", "#9ECAE1", "#3182BD", "#08306B"),
    limits = NULL,
    border_color = "#D0D0D0",
    border_width = 0.06,
    reverse_y = TRUE) {
  pg <- .stg_polygon_data(metadata, polygons, feature, cell_id_col)
  if (!is.numeric(pg$.stg_value)) {
    .stg_abort("feature must be numeric for stg_plot_polygon_feature().")
  }
  p <- ggplot2::ggplot(
    pg,
    ggplot2::aes(
      x = x,
      y = y,
      group = .stg_cell,
      fill = .stg_value
    )
  ) +
    ggplot2::geom_polygon(color = border_color, linewidth = border_width) +
    ggplot2::scale_fill_gradientn(
      colors = colors,
      limits = limits,
      na.value = "#F0F0F0",
      oob = scales::squish
    ) +
    ggplot2::coord_fixed(expand = FALSE) +
    stg_theme_publication() +
    ggplot2::labs(x = NULL, y = NULL, fill = feature) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank()
    )
  if (reverse_y) p <- p + ggplot2::scale_y_reverse()
  p
}
