#' Read Space Ranger segmentation scale factors
#'
#' @param segmented_dir A Space Ranger output directory containing
#'   `spatial/scalefactors_json.json`.
#' @return A named list of scale factors.
#' @export
stg_read_hd_scalefactors <- function(segmented_dir) {
  .stg_require("jsonlite", "to read Space Ranger scale factors")
  path <- file.path(
    path.expand(segmented_dir),
    "spatial",
    "scalefactors_json.json"
  )
  if (!file.exists(path)) {
    .stg_abort("Missing scale-factor file: ", path)
  }
  jsonlite::fromJSON(path)
}

.stg_geometry_id <- function(x, id_col) {
  if (id_col %in% names(x)) {
    return(as.character(x[[id_col]]))
  }
  geometry_col <- attr(x, "sf_column")
  candidates <- setdiff(names(x), geometry_col)
  if (!length(candidates)) {
    .stg_abort("No feature identifier column was found in the segmentation.")
  }
  as.character(x[[candidates[[1]]]])
}

.stg_rotated_rectangle <- function(geometry) {
  rect <- sf::st_minimum_rotated_rectangle(geometry)
  one <- function(g) {
    xy <- sf::st_coordinates(g)
    if (nrow(xy) < 4L) {
      return(c(
        major = NA_real_,
        minor = NA_real_,
        aspect = NA_real_,
        eccentricity = NA_real_,
        orientation = NA_real_
      ))
    }
    xy <- xy[seq_len(4L), 1:2, drop = FALSE]
    edge <- rbind(xy[2, ] - xy[1, ], xy[3, ] - xy[2, ])
    lengths <- sqrt(rowSums(edge^2))
    major_index <- which.max(lengths)
    major <- lengths[[major_index]]
    minor <- min(lengths)
    eccentricity <- if (is.finite(major) && major > 0) {
      sqrt(max(0, 1 - (minor / major)^2))
    } else {
      NA_real_
    }
    c(
      major = major,
      minor = minor,
      aspect = major / (minor + 1e-8),
      eccentricity = eccentricity,
      orientation =
        (atan2(edge[major_index, 2], edge[major_index, 1]) * 180 / pi) %% 180
    )
  }
  out <- t(vapply(sf::st_geometry(rect), one, numeric(5)))
  colnames(out) <- c(
    "major", "minor", "aspect", "eccentricity", "orientation"
  )
  out
}

#' Calculate morphology from segmentation polygons
#'
#' Calculates area, perimeter, equivalent diameter, rotated axes,
#' eccentricity, orientation, circularity, solidity, convexity, boundary
#' complexity, and centroids from a cell or nucleus GeoJSON file.
#'
#' @param segmentation A path to a GeoJSON file or an `sf` object.
#' @param microns_per_pixel Conversion from full-resolution pixels to microns.
#' @param id_col Feature identifier column.
#' @param make_valid Whether invalid geometries should be repaired.
#' @param keep_geometry Whether to return an `sf` object with geometry.
#' @param quiet Suppress `sf` read messages.
#' @return A data frame with one row per segmentation object.
#' @export
stg_morphology <- function(
    segmentation,
    microns_per_pixel = 1,
    id_col = "id",
    make_valid = TRUE,
    keep_geometry = FALSE,
    quiet = TRUE) {
  .stg_require("sf", "to calculate polygon morphology")

  x <- if (inherits(segmentation, "sf")) {
    segmentation
  } else {
    path <- path.expand(segmentation)
    if (!file.exists(path)) {
      .stg_abort("Missing segmentation file: ", path)
    }
    sf::st_read(path, quiet = quiet)
  }

  ids <- .stg_geometry_id(x, id_col)
  x$.stg_id <- ids
  valid_before <- sf::st_is_valid(x)
  if (make_valid && any(!valid_before)) {
    x <- sf::st_make_valid(x)
  }
  x <- suppressWarnings(sf::st_collection_extract(x, "POLYGON"))
  if (!nrow(x)) {
    .stg_abort("No polygon geometry remains after geometry repair.")
  }

  x$.stg_area <- as.numeric(sf::st_area(x))
  split_index <- split(seq_len(nrow(x)), x$.stg_id)
  keep <- vapply(
    split_index,
    function(i) i[[which.max(x$.stg_area[i])]],
    integer(1)
  )
  x <- x[unname(keep), ]
  geometry <- sf::st_geometry(x)

  area_px2 <- as.numeric(sf::st_area(geometry))
  boundary <- suppressWarnings(sf::st_cast(geometry, "MULTILINESTRING"))
  perimeter_px <- as.numeric(sf::st_length(boundary))
  hull <- sf::st_convex_hull(geometry)
  hull_area_px2 <- as.numeric(sf::st_area(hull))
  hull_perimeter_px <- as.numeric(sf::st_length(
    suppressWarnings(sf::st_cast(hull, "MULTILINESTRING"))
  ))
  point <- suppressWarnings(sf::st_point_on_surface(geometry))
  centroid <- sf::st_coordinates(point)[, 1:2, drop = FALSE]
  rect <- .stg_rotated_rectangle(geometry)

  area_um2 <- area_px2 * microns_per_pixel^2
  perimeter_um <- perimeter_px * microns_per_pixel
  out <- data.frame(
    segment_id = as.character(x$.stg_id),
    geometry_valid_before_repair = valid_before[
      match(as.character(x$.stg_id), ids)
    ],
    area_um2 = area_um2,
    perimeter_um = perimeter_um,
    equivalent_diameter_um = 2 * sqrt(area_um2 / pi),
    major_axis_um = rect[, "major"] * microns_per_pixel,
    minor_axis_um = rect[, "minor"] * microns_per_pixel,
    aspect_ratio = rect[, "aspect"],
    eccentricity = rect[, "eccentricity"],
    orientation_deg = rect[, "orientation"],
    circularity = 4 * pi * area_px2 / (perimeter_px^2 + 1e-8),
    solidity = area_px2 / (hull_area_px2 + 1e-8),
    convexity = hull_perimeter_px / (perimeter_px + 1e-8),
    boundary_complexity =
      perimeter_um / (2 * sqrt(pi * area_um2) + 1e-8),
    centroid_x_px = centroid[, 1],
    centroid_y_px = centroid[, 2],
    centroid_x_um = centroid[, 1] * microns_per_pixel,
    centroid_y_um = centroid[, 2] * microns_per_pixel,
    stringsAsFactors = FALSE
  )

  if (keep_geometry) {
    out <- sf::st_sf(out, geometry = geometry)
  }
  out
}

#' Combine cell and nuclear morphology
#' 
#' @param cell_morph Output from [stg_morphology()] for cell polygons.
#' @param nucleus_morph Output from [stg_morphology()] for nuclei.
#' @param cell_id_col Cell identifier column.
#' @param nucleus_id_col Nucleus identifier column.
#' @return A data frame containing cell, nuclear, and joint features.
#' @export
stg_combine_cell_nucleus <- function(
    cell_morph,
    nucleus_morph,
    cell_id_col = "segment_id",
    nucleus_id_col = "segment_id") {
  .stg_check_columns(cell_morph, cell_id_col, "cell_morph")
  .stg_check_columns(nucleus_morph, nucleus_id_col, "nucleus_morph")

  cell <- as.data.frame(cell_morph)
  nucleus <- as.data.frame(nucleus_morph)
  names(cell)[names(cell) != cell_id_col] <- paste0(
    names(cell)[names(cell) != cell_id_col],
    "_cell"
  )
  names(nucleus)[names(nucleus) != nucleus_id_col] <- paste0(
    names(nucleus)[names(nucleus) != nucleus_id_col],
    "_nuc"
  )
  names(cell)[names(cell) == cell_id_col] <- "CellID"
  names(nucleus)[names(nucleus) == nucleus_id_col] <- "CellID"

  out <- merge(cell, nucleus, by = "CellID", all.x = TRUE, sort = FALSE)
  out$cytoplasm_area_um2 <- pmax(
    out$area_um2_cell - out$area_um2_nuc,
    0
  )
  out$nucleus_fraction <- out$area_um2_nuc / out$area_um2_cell
  out$nc_ratio <- out$area_um2_nuc / (out$cytoplasm_area_um2 + 1e-8)

  dx <- out$centroid_x_um_nuc - out$centroid_x_um_cell
  dy <- out$centroid_y_um_nuc - out$centroid_y_um_cell
  out$nucleus_centroid_displacement_um <- sqrt(dx^2 + dy^2)
  out$nucleus_centroid_displacement_norm <-
    out$nucleus_centroid_displacement_um /
    (out$equivalent_diameter_um_cell + 1e-8)
  orientation_difference <- abs(
    out$orientation_deg_cell - out$orientation_deg_nuc
  )
  out$cell_nucleus_orientation_difference_deg <- pmin(
    orientation_difference,
    180 - orientation_difference
  )
  out
}

#' Format Space Ranger segmentation identifiers as Seurat cell identifiers
#'
#' @param segment_id Numeric or character segmentation identifiers.
#' @param chip Optional chip prefix.
#' @param width Zero-padding width for numeric identifiers.
#' @param suffix Cell barcode suffix.
#' @return Formatted identifiers.
#' @export
stg_format_hd_cell_id <- function(
    segment_id,
    chip = NULL,
    width = 9L,
    suffix = "-1") {
  id <- as.character(segment_id)
  numeric_id <- suppressWarnings(as.integer(id))
  formatted <- ifelse(
    is.na(numeric_id),
    id,
    sprintf(paste0("%0", width, "d"), numeric_id)
  )
  prefix <- if (is.null(chip) || identical(chip, "")) {
    "cellid_"
  } else {
    paste0(chip, "_cellid_")
  }
  paste0(prefix, formatted, suffix)
}
