.stg_region_minmax <- function(x) {
  out <- rep(NA_real_, length(x))
  keep <- is.finite(x)
  if (!any(keep)) return(out)
  limits <- range(x[keep])
  if (diff(limits) == 0) {
    out[keep] <- 0
  } else {
    out[keep] <- (x[keep] - limits[[1]]) / diff(limits)
  }
  out
}

.stg_region_radius_token <- function(x) {
  token <- format(x, trim = TRUE, scientific = FALSE)
  if (grepl(".", token, fixed = TRUE)) {
    token <- sub("0+$", "", token)
    token <- sub("\\.$", "", token)
  }
  token <- gsub("-", "m", token, fixed = TRUE)
  gsub(".", "p", token, fixed = TRUE)
}

.stg_region_sample_token <- function(x) {
  token <- gsub("[^[:alnum:]_.-]+", "_", as.character(x))
  token[!nzchar(token)] <- "sample"
  token
}

#' Construct spatial components and rim-to-interior depth
#'
#' Builds expression-independent connected components from physical spatial
#' coordinates. At each connection radius, DBSCAN with `minPts = 1` is
#' equivalent to connected components of a radius-neighbour graph. Every
#' component is converted to a union of point buffers, and the distance from
#' each input unit to the nearest union boundary is returned as a
#' rim-to-interior coordinate.
#'
#' Components are always constructed independently within `sample_col`.
#' Coordinates must be planar and use the same physical unit as `radii`.
#' The geometry does not use expression values or marker genes.
#'
#' @param data A data frame with one row per spatial unit.
#' @param radii Positive connection radii in the same units as `x_col` and
#'   `y_col`; micrometres are recommended.
#' @param x_col,y_col Planar coordinate columns.
#' @param id_col Stable spatial-unit identifier.
#' @param sample_col Optional sample or ROI column. Components never cross
#'   samples. If `NULL`, all rows are treated as one sample.
#' @param label_col Optional annotation column used to select a region.
#' @param labels Values retained from `label_col`. Required when `label_col`
#'   is supplied.
#' @param buffer_fraction Point-buffer distance divided by connection radius.
#'   The default `0.5` makes radius-connected points have touching or
#'   overlapping buffers.
#' @return An object of class `stg_region_connectivity`: a list containing
#'   `segments`, `polygons`, `components`, and `parameters`.
#' @export
stg_region_connectivity <- function(
    data,
    radii = c(20, 30, 50),
    x_col = "x",
    y_col = "y",
    id_col = "CellID",
    sample_col = NULL,
    label_col = NULL,
    labels = NULL,
    buffer_fraction = 0.5) {
  .stg_require("dbscan", "to construct radius-graph components")
  .stg_require("sf", "to construct buffer-union boundaries")

  if (!is.data.frame(data)) {
    .stg_abort("data must be a data frame.")
  }
  required <- unique(c(id_col, x_col, y_col, sample_col, label_col))
  required <- required[!is.na(required) & nzchar(required)]
  .stg_check_columns(data, required, "data")
  if (!is.null(label_col) && is.null(labels)) {
    .stg_abort("labels is required when label_col is supplied.")
  }
  if (is.null(label_col) && !is.null(labels)) {
    .stg_abort("label_col is required when labels is supplied.")
  }
  if (!is.numeric(radii) || !length(radii) ||
      any(!is.finite(radii)) || any(radii <= 0)) {
    .stg_abort("radii must contain positive finite numbers.")
  }
  radii <- sort(unique(as.numeric(radii)))
  if (!is.numeric(buffer_fraction) || length(buffer_fraction) != 1L ||
      !is.finite(buffer_fraction) || buffer_fraction <= 0) {
    .stg_abort("buffer_fraction must be one positive finite number.")
  }

  selected <- as.data.frame(data, stringsAsFactors = FALSE)
  selected$.stg_input_order <- seq_len(nrow(selected))
  if (!is.null(label_col)) {
    selected <- selected[
      !is.na(selected[[label_col]]) &
        selected[[label_col]] %in% labels,
      ,
      drop = FALSE
    ]
  }
  x_value <- suppressWarnings(as.numeric(as.character(selected[[x_col]])))
  y_value <- suppressWarnings(as.numeric(as.character(selected[[y_col]])))
  valid_xy <- is.finite(x_value) & is.finite(y_value)
  n_invalid <- sum(!valid_xy)
  selected <- selected[valid_xy, , drop = FALSE]
  x_value <- x_value[valid_xy]
  y_value <- y_value[valid_xy]
  if (!nrow(selected)) {
    .stg_abort("No selected rows have finite coordinates.")
  }
  if (anyNA(selected[[id_col]]) ||
      any(!nzchar(as.character(selected[[id_col]])))) {
    .stg_abort("Selected spatial-unit identifiers cannot be missing or empty.")
  }

  selected$.stg_x <- x_value
  selected$.stg_y <- y_value
  selected$.stg_sample <- if (is.null(sample_col)) {
    rep("all", nrow(selected))
  } else {
    as.character(selected[[sample_col]])
  }
  if (anyNA(selected$.stg_sample) ||
      any(!nzchar(selected$.stg_sample))) {
    .stg_abort("Selected sample identifiers cannot be missing or empty.")
  }
  sample_id_key <- paste(
    selected$.stg_sample,
    selected[[id_col]],
    sep = "\r"
  )
  if (anyDuplicated(sample_id_key)) {
    .stg_abort(
      "id_col must be unique within every sample after region selection."
    )
  }

  sample_values <- sort(unique(selected$.stg_sample))
  sample_tokens <- make.unique(
    .stg_region_sample_token(sample_values),
    sep = "_"
  )
  names(sample_tokens) <- sample_values

  segment_parts <- list()
  polygon_parts <- list()
  component_parts <- list()
  segment_index <- 0L
  polygon_index <- 0L
  component_index <- 0L

  for (radius in radii) {
    radius_token <- .stg_region_radius_token(radius)
    for (sample_id in sample_values) {
      current <- selected[
        selected$.stg_sample == sample_id,
        ,
        drop = FALSE
      ]
      coordinates <- as.matrix(current[, c(".stg_x", ".stg_y")])
      raw_component <- dbscan::dbscan(
        coordinates,
        eps = radius,
        minPts = 1L
      )$cluster
      current$raw_component <- as.integer(raw_component)

      split_rows <- split(
        seq_len(nrow(current)),
        current$raw_component
      )
      component_summary <- do.call(rbind, lapply(
        names(split_rows),
        function(raw_id) {
          index <- split_rows[[raw_id]]
          data.frame(
            raw_component = as.integer(raw_id),
            n_units = length(index),
            centroid_x = mean(current$.stg_x[index]),
            centroid_y = mean(current$.stg_y[index]),
            anchor_id = sort(as.character(current[[id_col]][index]))[[1]],
            stringsAsFactors = FALSE
          )
        }
      ))
      component_summary <- component_summary[
        order(
          -component_summary$n_units,
          component_summary$centroid_x,
          component_summary$centroid_y,
          component_summary$anchor_id
        ),
        ,
        drop = FALSE
      ]
      component_summary$component_rank <- seq_len(nrow(component_summary))
      rank_map <- stats::setNames(
        component_summary$component_rank,
        as.character(component_summary$raw_component)
      )
      current$component_rank <- as.integer(
        rank_map[as.character(current$raw_component)]
      )
      current$connectivity_sample <- current$.stg_sample
      current$connectivity_radius <- radius
      current$buffer_distance <- radius * buffer_fraction
      current$component_id <- sprintf(
        "r%s_c%03d",
        radius_token,
        current$component_rank
      )
      current$component_uid <- paste(
        sample_tokens[[sample_id]],
        current$component_id,
        sep = "__"
      )
      current$boundary_depth <- NA_real_
      current$boundary_depth_norm <- NA_real_

      for (component_id in unique(current$component_id)) {
        in_component <- current$component_id == component_id
        component_data <- current[in_component, , drop = FALSE]
        points <- sf::st_as_sf(
          component_data,
          coords = c(".stg_x", ".stg_y"),
          remove = FALSE,
          crs = NA
        )
        polygon_geometry <- sf::st_union(sf::st_buffer(
          points,
          dist = radius * buffer_fraction
        ))
        boundary_geometry <- sf::st_boundary(polygon_geometry)
        depth <- as.numeric(sf::st_distance(
          points,
          boundary_geometry
        ))
        current$boundary_depth[in_component] <- depth
        current$boundary_depth_norm[in_component] <-
          .stg_region_minmax(depth)

        polygon_index <- polygon_index + 1L
        polygon_parts[[polygon_index]] <- sf::st_sf(
          connectivity_sample = sample_id,
          connectivity_radius = radius,
          component_id = component_id,
          component_uid = unique(component_data$component_uid),
          geometry = polygon_geometry
        )

        component_index <- component_index + 1L
        component_parts[[component_index]] <- data.frame(
          connectivity_sample = sample_id,
          connectivity_radius = radius,
          component_id = component_id,
          component_uid = unique(component_data$component_uid),
          component_rank = unique(component_data$component_rank),
          n_units = nrow(component_data),
          centroid_x = mean(component_data$.stg_x),
          centroid_y = mean(component_data$.stg_y),
          max_depth = max(depth),
          median_depth = stats::median(depth),
          area = as.numeric(sf::st_area(polygon_geometry)),
          stringsAsFactors = FALSE
        )
      }

      segment_index <- segment_index + 1L
      segment_parts[[segment_index]] <- current
    }
  }

  segments <- do.call(rbind, segment_parts)
  rownames(segments) <- NULL
  segments <- segments[
    order(segments$connectivity_radius, segments$.stg_input_order),
    ,
    drop = FALSE
  ]
  segments$.stg_input_order <- NULL
  segments$.stg_sample <- NULL
  segments$.stg_x <- NULL
  segments$.stg_y <- NULL
  segments$raw_component <- NULL

  polygons <- do.call(rbind, polygon_parts)
  components <- do.call(rbind, component_parts)
  components <- components[
    order(
      components$connectivity_sample,
      components$connectivity_radius,
      components$component_rank
    ),
    ,
    drop = FALSE
  ]
  rownames(components) <- NULL

  result <- list(
    segments = segments,
    polygons = polygons,
    components = components,
    parameters = list(
      radii = radii,
      x_col = x_col,
      y_col = y_col,
      id_col = id_col,
      sample_col = sample_col,
      label_col = label_col,
      labels = labels,
      buffer_fraction = buffer_fraction,
      n_input = nrow(data),
      n_selected = nrow(selected),
      n_invalid_coordinates = n_invalid,
      coordinate_requirement = paste(
        "planar coordinates in the same physical unit as radii"
      ),
      depth_definition = paste(
        "distance to the nearest exterior or interior",
        "buffer-union boundary"
      ),
      component_definition = "DBSCAN radius graph with minPts = 1"
    )
  )
  class(result) <- c("stg_region_connectivity", "list")
  result
}

#' Plot spatial components and rim-to-interior depth
#'
#' @param x Output from `stg_region_connectivity()`.
#' @param sample Sample to show. Required for multi-sample results.
#' @param radii Radii to show. Defaults to every analyzed radius.
#' @param background Optional raster image array, for example from
#'   `png::readPNG()`.
#' @param background_extent Numeric vector `c(xmin, xmax, ymin, ymax)` in the
#'   transformed plotting coordinates.
#' @param x_transform,y_transform Functions mapping analysis coordinates to
#'   plotting coordinates.
#' @param xlim,ylim Optional plotting limits.
#' @param point_size Point size.
#' @param point_alpha Point transparency.
#' @param boundary_colour Component-boundary colour.
#' @param boundary_linewidth Component-boundary line width.
#' @param boundary_alpha Component-boundary transparency.
#' @param title,subtitle Plot title and subtitle.
#' @return A `ggplot2` object with one facet per connection radius.
#' @export
stg_plot_region_connectivity <- function(
    x,
    sample = NULL,
    radii = NULL,
    background = NULL,
    background_extent = NULL,
    x_transform = identity,
    y_transform = identity,
    xlim = NULL,
    ylim = NULL,
    point_size = 0.35,
    point_alpha = 0.8,
    boundary_colour = "#00CFE3",
    boundary_linewidth = 0.25,
    boundary_alpha = 0.9,
    title = "Expression-independent region connectivity",
    subtitle = paste(
      "Lines are buffer-union boundaries;",
      "colour is normalized boundary depth"
    )) {
  .stg_require("ggplot2", "to plot region connectivity")
  .stg_require("sf", "to extract component boundaries")
  if (!inherits(x, "stg_region_connectivity")) {
    .stg_abort("x must be returned by stg_region_connectivity().")
  }
  if (!is.function(x_transform) || !is.function(y_transform)) {
    .stg_abort("x_transform and y_transform must be functions.")
  }
  samples <- unique(x$segments$connectivity_sample)
  if (is.null(sample)) {
    if (length(samples) != 1L) {
      .stg_abort("Select one sample from this multi-sample result.")
    }
    sample <- samples
  }
  if (length(sample) != 1L || !sample %in% samples) {
    .stg_abort("Requested sample is absent from the result.")
  }
  if (is.null(radii)) radii <- x$parameters$radii
  radii <- intersect(as.numeric(radii), x$parameters$radii)
  if (!length(radii)) {
    .stg_abort("No requested radius is available.")
  }

  segments <- x$segments[
    x$segments$connectivity_sample == sample &
      x$segments$connectivity_radius %in% radii,
    ,
    drop = FALSE
  ]
  polygons <- x$polygons[
    x$polygons$connectivity_sample == sample &
      x$polygons$connectivity_radius %in% radii,
    ,
    drop = FALSE
  ]
  components <- x$components[
    x$components$connectivity_sample == sample &
      x$components$connectivity_radius %in% radii,
    ,
    drop = FALSE
  ]
  component_count <- stats::aggregate(
    component_id ~ connectivity_radius,
    components,
    function(z) length(unique(z))
  )
  names(component_count)[[2]] <- "n_components"
  component_count$facet_label <- paste0(
    component_count$connectivity_radius,
    " \u00b5m connectivity\n",
    component_count$n_components,
    " components"
  )

  x_col <- x$parameters$x_col
  y_col <- x$parameters$y_col
  segments <- merge(
    segments,
    component_count[, c("connectivity_radius", "facet_label")],
    by = "connectivity_radius",
    all.x = TRUE,
    sort = FALSE
  )
  segments$x_plot <- x_transform(as.numeric(segments[[x_col]]))
  segments$y_plot <- y_transform(as.numeric(segments[[y_col]]))

  boundary_parts <- lapply(seq_len(nrow(polygons)), function(i) {
    coordinates <- sf::st_coordinates(polygons[i, ])
    level_columns <- grep(
      "^L[0-9]+$",
      colnames(coordinates),
      value = TRUE
    )
    ring <- if (length(level_columns)) {
      apply(
        coordinates[, level_columns, drop = FALSE],
        1,
        paste,
        collapse = "_"
      )
    } else {
      rep("1", nrow(coordinates))
    }
    data.frame(
      connectivity_radius = polygons$connectivity_radius[[i]],
      component_uid = polygons$component_uid[[i]],
      ring = paste(polygons$component_uid[[i]], ring, sep = "__"),
      x_plot = x_transform(coordinates[, "X"]),
      y_plot = y_transform(coordinates[, "Y"]),
      stringsAsFactors = FALSE
    )
  })
  boundaries <- do.call(rbind, boundary_parts)
  boundaries <- merge(
    boundaries,
    component_count[, c("connectivity_radius", "facet_label")],
    by = "connectivity_radius",
    all.x = TRUE,
    sort = FALSE
  )
  facet_order <- component_count$facet_label[
    order(component_count$connectivity_radius)
  ]
  segments$facet_label <- factor(segments$facet_label, levels = facet_order)
  boundaries$facet_label <- factor(
    boundaries$facet_label,
    levels = facet_order
  )

  plot <- ggplot2::ggplot()
  if (!is.null(background)) {
    if (is.null(background_extent) || length(background_extent) != 4L) {
      .stg_abort(
        "background_extent must be c(xmin, xmax, ymin, ymax)."
      )
    }
    plot <- plot + ggplot2::annotation_raster(
      background,
      xmin = background_extent[[1]],
      xmax = background_extent[[2]],
      ymin = background_extent[[3]],
      ymax = background_extent[[4]]
    )
  }
  plot +
    ggplot2::geom_path(
      data = boundaries,
      ggplot2::aes(x_plot, y_plot, group = ring),
      colour = boundary_colour,
      linewidth = boundary_linewidth,
      alpha = boundary_alpha
    ) +
    ggplot2::geom_point(
      data = segments,
      ggplot2::aes(x_plot, y_plot, colour = boundary_depth_norm),
      size = point_size,
      alpha = point_alpha
    ) +
    ggplot2::scale_colour_viridis_c(
      limits = c(0, 1),
      option = "magma",
      name = "Region depth"
    ) +
    ggplot2::facet_wrap(
      stats::as.formula("~ facet_label"),
      nrow = 1,
      drop = FALSE
    ) +
    ggplot2::coord_fixed(
      xlim = xlim,
      ylim = ylim,
      expand = FALSE
    ) +
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = NULL
    ) +
    ggplot2::theme_void(base_size = 10.5) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(
        face = "bold",
        hjust = 0,
        size = 10
      ),
      strip.background = ggplot2::element_blank(),
      legend.position = "bottom",
      plot.title = ggplot2::element_text(face = "bold")
    )
}
