suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(jpeg)
  library(data.table)
})

source_dir <- path.expand("~/26PASC/stGrads2_PC1_A2_ROI_demo")
source_path <- file.path(source_dir, "stgrads_hd_pc1_a2_roi_demo_light.rds")
morphology_path <- path.expand(
  "~/26PASC/HD_morphology_joint_results/01_cell_morphology_all_chips.rds"
)
support_path <- path.expand(
  "~/26PASC/HD_morphology_joint_results/12_RCTD_doublet_contact_support.csv.gz"
)
output_dir <- file.path(source_dir, "final_demo")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message("Loading the cropped PC1_A2 ROI object")
source_demo <- readRDS(source_path)
object <- source_demo$obj_crop
cell_ids <- colnames(object)

message("Extracting the complete Spatial.Polygons count matrix")
polygon_assay <- object[["Spatial.Polygons"]]
count_layers <- Layers(polygon_assay, search = "^counts")
if (length(count_layers) != 1L) {
  stop("Expected exactly one count layer in Spatial.Polygons.")
}
counts <- LayerData(
  object,
  assay = "Spatial.Polygons",
  layer = count_layers[[1]],
  fast = FALSE
)
counts <- counts[, cell_ids, drop = FALSE]
counts <- as(counts, "dgCMatrix")

message("Extracting centroids and segmentation polygons")
image_name <- Images(object)[[1]]
image_object <- object[[image_name]]
centroids <- GetTissueCoordinates(image_object[["centroids"]])
polygons <- GetTissueCoordinates(image_object[["segmentations"]])
names(centroids)[names(centroids) == "cell"] <- "CellID"
names(polygons)[names(polygons) == "cell"] <- "CellID"
centroids <- centroids[match(cell_ids, centroids$CellID), , drop = FALSE]
polygons <- polygons[polygons$CellID %in% cell_ids, , drop = FALSE]
polygons$vertex_order <- ave(
  seq_len(nrow(polygons)),
  polygons$CellID,
  FUN = seq_along
)

message("Merging pathology morphology by CellID")
morphology <- readRDS(morphology_path)
morphology <- morphology[match(cell_ids, morphology$CellID), , drop = FALSE]
if (!identical(as.character(morphology$CellID), cell_ids)) {
  stop("Morphology table does not align exactly with the ROI CellIDs.")
}

metadata <- object[[]]
metadata$CellID <- rownames(metadata)
metadata <- metadata[match(cell_ids, metadata$CellID), , drop = FALSE]
metadata <- merge(
  metadata,
  centroids[, c("CellID", "x", "y")],
  by = "CellID",
  all.x = TRUE,
  sort = FALSE
)
metadata <- metadata[match(cell_ids, metadata$CellID), , drop = FALSE]

morphology_columns <- setdiff(
  colnames(morphology),
  intersect(colnames(morphology), c("CellID", "Chip"))
)
metadata <- cbind(metadata, morphology[, morphology_columns, drop = FALSE])
rownames(metadata) <- metadata$CellID

keep_columns <- unique(c(
  "CellID", "MatchKey", "Condition", "Chip",
  "spot_class", "first_type", "second_type", "doublet_pair",
  "first_class", "second_class", "min_score", "singlet_score",
  "both_types_supported", "contact_evidence", "duct2_fib_status",
  "nCount_Spatial.Polygons", "nFeature_Spatial.Polygons",
  "x", "y",
  morphology_columns
))
metadata <- metadata[, intersect(keep_columns, colnames(metadata)), drop = FALSE]

message("Extracting pre-crop spatial-support results for ROI mixed units")
support_source <- data.table::fread(support_path)
support_source <- support_source[support_source$CellID %in% cell_ids, , drop = FALSE]
spatial_support <- data.frame(
  CellID = support_source$CellID,
  sample = support_source$MatchKey,
  first_type = support_source$first_type,
  second_type = support_source$second_type,
  doublet_pair = ifelse(
    support_source$first_type <= support_source$second_type,
    paste(support_source$first_type, support_source$second_type, sep = "__"),
    paste(support_source$second_type, support_source$first_type, sep = "__")
  ),
  nearest_first_type_distance = support_source$nearest_first_type_um,
  nearest_second_type_distance = support_source$nearest_second_type_um,
  first_type_supported = support_source$nearest_first_type_um <= 30,
  second_type_supported = support_source$nearest_second_type_um <= 30,
  both_types_supported = support_source$both_types_supported,
  support_radius = 30,
  contact_evidence = ifelse(
    support_source$both_types_supported,
    "spatially_supported_contact",
    "unsupported_mixture"
  ),
  stringsAsFactors = FALSE
)

message("Cropping the H&E image to the ROI")
scale_factors <- ScaleFactors(image_object)
hires_scale <- unname(scale_factors$hires)
image_array <- image_object@image
polygon_bounds <- c(
  xmin = min(polygons$x),
  xmax = max(polygons$x),
  ymin = min(polygons$y),
  ymax = max(polygons$y)
)
margin_fullres <- 20
image_bounds_fullres <- c(
  xmin = polygon_bounds[["xmin"]] - margin_fullres,
  xmax = polygon_bounds[["xmax"]] + margin_fullres,
  ymin = polygon_bounds[["ymin"]] - margin_fullres,
  ymax = polygon_bounds[["ymax"]] + margin_fullres
)
image_bounds_hires <- round(image_bounds_fullres * hires_scale)
image_bounds_hires[["xmin"]] <- max(1, image_bounds_hires[["xmin"]])
image_bounds_hires[["xmax"]] <- min(dim(image_array)[[2]], image_bounds_hires[["xmax"]])
image_bounds_hires[["ymin"]] <- max(1, image_bounds_hires[["ymin"]])
image_bounds_hires[["ymax"]] <- min(dim(image_array)[[1]], image_bounds_hires[["ymax"]])

he_crop <- image_array[
  image_bounds_hires[["ymin"]]:image_bounds_hires[["ymax"]],
  image_bounds_hires[["xmin"]]:image_bounds_hires[["xmax"]],
  ,
  drop = FALSE
]
he_filename <- "stgrads_hd_pc1_a2_roi_he.jpg"
writeJPEG(
  he_crop,
  target = file.path(output_dir, he_filename),
  quality = 0.98
)

duct2_markers <- intersect(
  c("KRT19", "KRT8", "KRT18", "KRT7", "MUC1", "EPCAM", "KRT17"),
  rownames(counts)
)
fibroblast_markers <- intersect(
  c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "COL6A1", "COL6A2"),
  rownames(counts)
)

stgrads_hd_pc1_a2_roi_demo <- list(
  counts = counts,
  metadata = metadata,
  polygons = polygons,
  spatial_support = spatial_support,
  duct2_markers = duct2_markers,
  fibroblast_markers = fibroblast_markers,
  target_pair = "Duct2__Fibroblast",
  support_radius_um = 30,
  sample = "PC1_A2",
  roi = source_demo$roi,
  image = list(
    file = he_filename,
    bounds_fullres = image_bounds_fullres,
    bounds_hires = image_bounds_hires,
    hires_scale = hires_scale,
    width = dim(he_crop)[[2]],
    height = dim(he_crop)[[1]]
  ),
  provenance = paste(
    "PC1_A2 segmented Visium HD ROI containing complete Spatial.Polygons",
    "counts, segmentation polygons, cell centroids, cropped H&E, RCTD labels,",
    "pre-crop local spatial-support results, and cell/nuclear morphology."
  )
)

saveRDS(
  stgrads_hd_pc1_a2_roi_demo,
  file.path(output_dir, "stgrads_hd_pc1_a2_roi_demo.rds"),
  compress = "xz"
)
save(
  stgrads_hd_pc1_a2_roi_demo,
  file = file.path(output_dir, "stgrads_hd_pc1_a2_roi_demo.rda"),
  compress = "xz"
)
write.csv(
  metadata,
  file.path(output_dir, "stgrads_hd_pc1_a2_roi_demo_metadata.csv"),
  row.names = FALSE
)

manifest <- data.frame(
  item = c(
    "cells", "genes", "nonzero_counts", "polygon_vertices",
    "he_width_pixels", "he_height_pixels", "rds_bytes", "rda_bytes",
    "he_jpg_bytes", "support_rows"
  ),
  value = c(
    ncol(counts), nrow(counts), length(counts@x), nrow(polygons),
    dim(he_crop)[[2]], dim(he_crop)[[1]],
    file.info(file.path(output_dir, "stgrads_hd_pc1_a2_roi_demo.rds"))$size,
    file.info(file.path(output_dir, "stgrads_hd_pc1_a2_roi_demo.rda"))$size,
    file.info(file.path(output_dir, he_filename))$size,
    nrow(spatial_support)
  )
)
write.csv(manifest, file.path(output_dir, "demo_manifest.csv"), row.names = FALSE)

message("Final demo export completed")
print(manifest)
print(table(metadata$duct2_fib_status, useNA = "ifany"))
