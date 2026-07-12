## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 8,
  fig.height = 5.5,
  dpi = 120
)

## ----load---------------------------------------------------------------------
library(stGrads)
library(ggplot2)

data("stgrads_hd_pc1_a2_roi_demo")
demo <- stgrads_hd_pc1_a2_roi_demo
metadata <- stg_annotate_rctd(demo$metadata)
polygons <- demo$polygons

dim(demo$counts)
dim(polygons)

## ----support------------------------------------------------------------------
metadata <- stg_add_spatial_support(
  metadata,
  demo$spatial_support,
  cell_id_col = "CellID"
)

target_support <- subset(
  demo$spatial_support,
  doublet_pair == demo$target_pair
)
table(target_support$both_types_supported)

## ----programs-----------------------------------------------------------------
log_expression <- stg_normalize_counts(demo$counts)

programs <- stg_marker_programs(
  log_expression,
  gene_sets = list(
    Duct2 = demo$duct2_markers,
    Fibroblast = demo$fibroblast_markers
  )
)

metadata$Duct2_program <- programs[metadata$CellID, "Duct2"]
metadata$Fibroblast_program <- programs[metadata$CellID, "Fibroblast"]
metadata$program_overlap <- stg_program_overlap(
  metadata$Duct2_program,
  metadata$Fibroblast_program,
  method = "minimum"
)

## ----overlap-map--------------------------------------------------------------
stg_plot_polygon_feature(
  metadata,
  polygons,
  feature = "program_overlap",
  colors = c("#FFF7EC", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000"),
  limits = c(0, 1)
) +
  labs(title = "Joint Duct2-Fibroblast marker signal")

## ----refinement---------------------------------------------------------------
refined <- stg_refine_doublets(
  metadata,
  support_col = "both_types_supported",
  overlap_col = "program_overlap",
  sample_col = "MatchKey"
)

table(refined$stg_refinement_class, useNA = "ifany")

## ----enrichment---------------------------------------------------------------
enrichment <- stg_pair_enrichment(
  refined,
  sample_col = "MatchKey",
  condition_col = "Condition",
  min_singlet_cells = 100,
  min_expected = 5,
  min_expected_fraction = 1e-4
)

enrichment$condition[, c(
  "doublet_pair", "observed", "expected", "oe_raw", "log2_oe"
)]

