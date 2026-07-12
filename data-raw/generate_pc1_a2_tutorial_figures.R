suppressPackageStartupMessages({
  library(devtools)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(data.table)
})

package_dir <- Sys.getenv("STGRADS2_PACKAGE_DIR", path.expand("~/stGrads2_tutorial_run"))
output_dir <- Sys.getenv(
  "STGRADS2_FIGURE_DIR",
  path.expand("~/26PASC/stGrads2_PC1_A2_ROI_demo/final_figures")
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
devtools::load_all(package_dir, quiet = TRUE)

load(file.path(package_dir, "data", "stgrads_hd_pc1_a2_roi_demo.rda"))
demo <- stgrads_hd_pc1_a2_roi_demo
metadata <- stg_annotate_rctd(demo$metadata)
polygons <- demo$polygons
log_expression <- stg_normalize_counts(demo$counts)

support_roi_only <- stg_doublet_spatial_support(
  metadata = metadata,
  coordinates = metadata,
  radius = demo$support_radius_um,
  sample_col = "MatchKey",
  cell_id_col = "CellID",
  x_col = "centroid_x_um_cell",
  y_col = "centroid_y_um_cell",
  coordinate_cell_col = "CellID"
)
support <- demo$spatial_support
metadata <- stg_add_spatial_support(metadata, support, cell_id_col = "CellID")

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
metadata <- stg_classify_pair_display(
  metadata,
  pair = demo$target_pair,
  support_col = "contact_evidence"
)
metadata$display_class <- factor(
  as.character(metadata$stg_pair_display),
  levels = c(
    "Duct2 singlet",
    "Fibroblast singlet",
    "Unsupported Duct2-Fibroblast",
    "Supported Duct2-Fibroblast",
    "Other"
  )
)

refined <- stg_refine_doublets(
  metadata,
  support_col = "both_types_supported",
  overlap_col = "program_overlap",
  sample_col = "MatchKey"
)

class_colors <- c(
  "Duct2 singlet" = "#0072B2",
  "Fibroblast singlet" = "#009E73",
  "Unsupported Duct2-Fibroblast" = "#E69F00",
  "Supported Duct2-Fibroblast" = "#B2182B",
  "Other" = "#D9D9D9"
)
duct_colors <- c("#F7FBFF", "#BDD7E7", "#6BAED6", "#2171B5", "#08306B")
fib_colors <- c("#F7FCF5", "#C7E9C0", "#74C476", "#238B45", "#00441B")
joint_colors <- c("#FFF7EC", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000")

save_figure <- function(plot, stem, width, height) {
  ggsave(
    file.path(output_dir, paste0(stem, ".pdf")),
    plot,
    width = width,
    height = height,
    device = cairo_pdf,
    bg = "white"
  )
  ggsave(
    file.path(output_dir, paste0(stem, ".jpg")),
    plot,
    width = width,
    height = height,
    dpi = 450,
    bg = "white"
  )
}

image_path <- file.path(
  package_dir,
  "inst",
  "extdata",
  "stgrads_hd_pc1_a2_roi_he.jpg"
)

# Figure 1: workflow and demo anatomy.
workflow <- data.frame(
  x = seq_len(6),
  label = c(
    "Segmented\nVisium HD",
    "Cell and nuclear\nmorphometry",
    "RCTD mixed-unit\nannotation",
    "Local spatial\nsupport",
    "Dual marker\nprograms",
    "Composite-segment\nprioritization"
  )
)
p_workflow <- ggplot(workflow, aes(x = x, y = 1)) +
  geom_segment(
    data = data.frame(x = 1:5, xend = 2:6),
    aes(x = x, xend = xend, y = 1, yend = 1),
    inherit.aes = FALSE,
    linewidth = 0.7,
    color = "#808080",
    arrow = grid::arrow(length = grid::unit(2.5, "mm"))
  ) +
  geom_label(
    aes(label = label),
    size = 2.6,
    linewidth = 0.25,
    label.padding = grid::unit(2.2, "mm"),
    fill = c("#F7FBFF", "#F2F0F7", "#FFF7EC", "#F7FCF5", "#EFF3FF", "#FFF5F0")
  ) +
  coord_cartesian(xlim = c(0.65, 6.35), ylim = c(0.78, 1.22), clip = "off") +
  stg_theme_publication() +
  theme(axis.line = element_blank(), axis.text = element_blank(), axis.ticks = element_blank()) +
  labs(title = "stGrads 2.0 pathology-aware Visium HD workflow", x = NULL, y = NULL)

p_he <- stg_plot_hd_he(demo, image_path = image_path) +
  geom_polygon(
    data = polygons,
    aes(x = x, y = y, group = CellID),
    inherit.aes = FALSE,
    fill = NA,
    color = "white",
    linewidth = 0.12,
    alpha = 0.85
  ) +
  labs(
    title = "PC1_A2 demo ROI",
    subtitle = "678 segmented cells; outlines show polygon boundaries"
  )

p_classes <- stg_plot_polygon_class(
  metadata,
  polygons,
  feature = "display_class",
  colors = class_colors
) +
  labs(
    title = "RCTD labels and spatial support",
    subtitle = "Duct2-Fibroblast mixed units occur along the epithelial-stromal interface"
  )

figure1 <- p_workflow / (p_he | p_classes) +
  plot_layout(heights = c(0.22, 1), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 11), legend.position = "right")
save_figure(figure1, "stgrads2_tutorial_01_workflow_demo", 12.0, 6.7)

# Figure 2: spatial support evidence.
target_support <- support[support$doublet_pair == demo$target_pair, , drop = FALSE]
target_support$max_constituent_distance <- pmax(
  target_support$nearest_first_type_distance,
  target_support$nearest_second_type_distance
)
metadata$max_constituent_distance <- target_support$max_constituent_distance[
  match(metadata$CellID, target_support$CellID)
]

p_support_map <- stg_plot_polygon_class(
  metadata,
  polygons,
  feature = "display_class",
  colors = class_colors
) +
  labs(title = "Pair-specific support classification")

p_support_distance <- ggplot(
  target_support,
  aes(nearest_first_type_distance, nearest_second_type_distance)
) +
  annotate(
    "rect",
    xmin = 0,
    xmax = demo$support_radius_um,
    ymin = 0,
    ymax = demo$support_radius_um,
    fill = "#E5F5E0",
    alpha = 0.55
  ) +
  geom_vline(xintercept = demo$support_radius_um, linetype = 2, color = "#555555") +
  geom_hline(yintercept = demo$support_radius_um, linetype = 2, color = "#555555") +
  geom_point(
    aes(fill = both_types_supported),
    shape = 21,
    size = 2.2,
    stroke = 0.25,
    color = "#303030"
  ) +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#E69F00")) +
  coord_equal() +
  stg_theme_publication() +
  labs(
    title = "Nearest singlet evidence",
    subtitle = "The shaded quadrant satisfies both 30-µm requirements",
    x = "Distance to nearest first-type singlet (µm)",
    y = "Distance to nearest second-type singlet (µm)",
    fill = "Supported"
  )

p_support_max <- stg_plot_polygon_feature(
  metadata,
  polygons,
  feature = "max_constituent_distance",
  colors = c("#F7FCF5", "#74C476", "#E69F00", "#B2182B"),
  limits = c(0, max(60, max(target_support$max_constituent_distance, na.rm = TRUE)))
) +
  labs(
    title = "Maximum constituent distance",
    subtitle = "Only Duct2-Fibroblast RCTD mixed units are colored",
    fill = "Maximum\ndistance (µm)"
  )

support_summary <- data.frame(
  status = c("Supported", "Unsupported"),
  count = c(sum(target_support$both_types_supported), sum(!target_support$both_types_supported))
)
p_support_count <- ggplot(support_summary, aes(status, count, fill = status)) +
  geom_col(width = 0.62, color = "#303030", linewidth = 0.25) +
  geom_text(aes(label = count), vjust = -0.35, size = 3) +
  scale_fill_manual(values = c(Supported = "#B2182B", Unsupported = "#E69F00")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  stg_theme_publication() +
  theme(legend.position = "none") +
  labs(
    title = "Support calls",
    subtitle = sprintf("%d of %d target mixed units are supported", sum(target_support$both_types_supported), nrow(target_support)),
    x = NULL,
    y = "Number of RCTD mixed units"
  )

figure2 <- (p_support_map | p_support_distance) / (p_support_max | p_support_count) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 11), legend.position = "right")
save_figure(figure2, "stgrads2_tutorial_02_spatial_support", 11.5, 8.0)
fwrite(target_support, file.path(output_dir, "source_data_02_spatial_support.csv"))

# Figure 3: single genes, marker programs, and joint overlap.
for (gene in c("KRT19", "COL1A1")) {
  metadata[[gene]] <- as.numeric(log_expression[gene, metadata$CellID])
}
p_krt19 <- stg_plot_polygon_feature(metadata, polygons, "KRT19", colors = duct_colors) +
  labs(title = "KRT19", fill = "Log-normalized\nexpression")
p_col1a1 <- stg_plot_polygon_feature(metadata, polygons, "COL1A1", colors = fib_colors) +
  labs(title = "COL1A1", fill = "Log-normalized\nexpression")
p_duct <- stg_plot_polygon_feature(metadata, polygons, "Duct2_program", colors = duct_colors) +
  labs(title = "Duct2 marker program", fill = "Program\nscore")
p_fib <- stg_plot_polygon_feature(metadata, polygons, "Fibroblast_program", colors = fib_colors) +
  labs(title = "Fibroblast marker program", fill = "Program\nscore")
p_overlap <- stg_plot_polygon_feature(metadata, polygons, "program_overlap", colors = joint_colors, limits = c(0, 1)) +
  labs(
    title = "Joint Duct2-Fibroblast signal",
    subtitle = "Minimum of independently rescaled marker-program scores",
    fill = "Joint\nscore"
  )

figure3 <- (p_krt19 | p_col1a1) / (p_duct | p_fib | p_overlap) +
  plot_layout(heights = c(1, 1), guides = "keep") +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 11), legend.position = "right")
save_figure(figure3, "stgrads2_tutorial_03_marker_programs", 13.0, 8.2)
fwrite(
  metadata[, c("CellID", "KRT19", "COL1A1", "Duct2_program", "Fibroblast_program", "program_overlap")],
  file.path(output_dir, "source_data_03_marker_programs.csv")
)

# Figure 4: cell and nuclear morphology.
morph_classes <- c(
  "Duct2 singlet",
  "Fibroblast singlet",
  "Supported Duct2-Fibroblast"
)
morphology_plot <- metadata[metadata$display_class %in% morph_classes, , drop = FALSE]
morphology_plot$display_class <- droplevels(morphology_plot$display_class)

morphology_long <- rbind(
  data.frame(
    CellID = morphology_plot$CellID,
    display_class = morphology_plot$display_class,
    feature = "Cell area",
    value = morphology_plot$area_um2_cell
  ),
  data.frame(
    CellID = morphology_plot$CellID,
    display_class = morphology_plot$display_class,
    feature = "Nuclear area",
    value = morphology_plot$area_um2_nuc
  ),
  data.frame(
    CellID = morphology_plot$CellID,
    display_class = morphology_plot$display_class,
    feature = "Nuclear fraction",
    value = morphology_plot$nucleus_fraction
  )
)
morphology_long$feature <- factor(
  morphology_long$feature,
  levels = c("Cell area", "Nuclear area", "Nuclear fraction")
)

p_morphology <- ggplot(morphology_long, aes(display_class, value, fill = display_class)) +
  geom_violin(width = 0.9, scale = "width", trim = TRUE, color = NA, alpha = 0.72) +
  geom_boxplot(width = 0.18, outlier.shape = NA, color = "#303030", linewidth = 0.3) +
  facet_wrap(~feature, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = class_colors) +
  stg_theme_publication() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 25, hjust = 1)
  ) +
  labs(
    title = "Cell and nuclear morphology of the demo ROI",
    subtitle = "Distributions are descriptive; cells from one ROI are not biological replicates",
    x = NULL,
    y = "Feature value"
  )

p_area_relation <- ggplot(
  morphology_plot,
  aes(area_um2_cell, area_um2_nuc, color = display_class)
) +
  geom_point(size = 1.15, alpha = 0.7) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.55) +
  scale_color_manual(values = class_colors) +
  stg_theme_publication() +
  labs(
    title = "Cell area combined with nuclear area",
    subtitle = "Joint morphometry separates enlarged composite candidates from size alone",
    x = expression("Cell area ("*mu*"m"^2*")"),
    y = expression("Nuclear area ("*mu*"m"^2*")"),
    color = NULL
  )

morphology_summary <- aggregate(
  cbind(area_um2_cell, area_um2_nuc, nucleus_fraction) ~ display_class,
  data = morphology_plot,
  FUN = function(x) c(n = sum(is.finite(x)), median = median(x, na.rm = TRUE), q1 = quantile(x, 0.25, na.rm = TRUE), q3 = quantile(x, 0.75, na.rm = TRUE))
)
figure4 <- p_morphology / p_area_relation +
  plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = "A", caption = "Summary statistics describe this single demo ROI; cohort-level inference requires ROI- or patient-level replication.") &
  theme(plot.tag = element_text(face = "bold", size = 11))
save_figure(figure4, "stgrads2_tutorial_04_cell_nuclear_morphology", 11.5, 8.2)
fwrite(morphology_long, file.path(output_dir, "source_data_04_morphology_long.csv"))
fwrite(morphology_plot, file.path(output_dir, "source_data_04_morphology_cells.csv"))

# Figure 5: integrated composite-segment prioritization.
metadata$stg_composite_score <- refined$stg_composite_score
metadata$stg_refinement_class <- refined$stg_refinement_class
target_refined <- refined[
  refined$doublet_pair %in% demo$target_pair,
  ,
  drop = FALSE
]

p_refine_map <- stg_plot_polygon_feature(
  metadata,
  polygons,
  "stg_composite_score",
  colors = c("#F7FBFF", "#9ECAE1", "#FDD49E", "#FC8D59", "#B2182B"),
  limits = c(0, 1)
) +
  labs(
    title = "Composite-segment score",
    subtitle = "Only RCTD mixed units receive a score",
    fill = "Composite\nscore"
  )

p_refine_distribution <- ggplot(
  target_refined,
  aes(stg_composite_score, fill = stg_refinement_class)
) +
  geom_histogram(binwidth = 0.05, boundary = 0, color = "white", linewidth = 0.2) +
  geom_vline(xintercept = c(0.45, 0.70), linetype = 2, color = "#404040") +
  scale_fill_manual(values = c(
    low_evidence_mixture = "#9ECAE1",
    moderate_evidence_composite = "#FDD49E",
    high_confidence_composite = "#B2182B"
  )) +
  stg_theme_publication() +
  labs(
    title = "Evidence-based prioritization",
    subtitle = "Dashed lines show the default moderate and high thresholds",
    x = "Composite-segment score",
    y = "Number of target mixed units",
    fill = "Refinement class"
  )

evidence_columns <- grep("^stg_evidence_", colnames(target_refined), value = TRUE)
evidence_long <- do.call(rbind, lapply(evidence_columns, function(column) {
  data.frame(
    CellID = target_refined$CellID,
    evidence = sub("^stg_evidence_", "", column),
    value = target_refined[[column]],
    score = target_refined$stg_composite_score
  )
}))
evidence_long$CellID <- factor(
  evidence_long$CellID,
  levels = target_refined$CellID[order(target_refined$stg_composite_score)]
)
p_evidence <- ggplot(evidence_long, aes(CellID, evidence, fill = value)) +
  geom_tile() +
  scale_fill_gradientn(colors = c("#F7FBFF", "#9ECAE1", "#3182BD", "#08306B"), limits = c(0, 1)) +
  stg_theme_publication() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  labs(
    title = "Evidence components across target mixed units",
    subtitle = "Cells are ordered by the integrated composite-segment score",
    x = "Duct2-Fibroblast RCTD mixed units",
    y = NULL,
    fill = "Scaled\nevidence"
  )

figure5 <- (p_refine_map | p_refine_distribution) / p_evidence +
  plot_layout(heights = c(1, 0.62)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 11), legend.position = "right")
save_figure(figure5, "stgrads2_tutorial_05_refinement", 12.0, 8.0)
fwrite(target_refined, file.path(output_dir, "source_data_05_refinement.csv"))

# Figure 6: spatial gradients in fibroblasts relative to Duct2 singlets.
gradient <- stg_spatial_gradient(
  object = metadata,
  label_col = "first_type",
  reference = "Duct2",
  query = "Fibroblast",
  sample_col = "MatchKey",
  x_col = "centroid_x_um_cell",
  y_col = "centroid_y_um_cell",
  cell_id_col = "CellID",
  max_distance = 150,
  decay = "exponential"
)
metadata$distance_to_Duct2 <- gradient$distance[match(metadata$CellID, gradient$CellID)]
gradient$area_um2_cell <- metadata$area_um2_cell[match(gradient$CellID, metadata$CellID)]
gradient$Fibroblast_program <- metadata$Fibroblast_program[match(gradient$CellID, metadata$CellID)]

p_gradient_map <- stg_plot_polygon_feature(
  metadata,
  polygons,
  "distance_to_Duct2",
  colors = c("#FFF7EC", "#FDBB84", "#E34A33", "#7F0000"),
  limits = c(0, 150)
) +
  labs(
    title = "Fibroblast distance from Duct2 singlets",
    fill = "Nearest\ndistance (µm)"
  )

p_gradient_area <- ggplot(gradient, aes(distance, area_um2_cell)) +
  geom_point(size = 1.1, alpha = 0.55, color = "#4D4D4D") +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 4), color = "#B2182B", fill = "#F4A582", linewidth = 0.7) +
  stg_theme_publication() +
  labs(
    title = "Cell morphology along the gradient",
    x = "Distance to nearest Duct2 singlet (µm)",
    y = expression("Fibroblast cell area ("*mu*"m"^2*")")
  )

p_gradient_program <- ggplot(gradient, aes(distance, Fibroblast_program)) +
  geom_point(size = 1.1, alpha = 0.55, color = "#4D4D4D") +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 4), color = "#006D2C", fill = "#A1D99B", linewidth = 0.7) +
  stg_theme_publication() +
  labs(
    title = "Transcriptional program along the gradient",
    x = "Distance to nearest Duct2 singlet (µm)",
    y = "Fibroblast marker-program score"
  )

figure6 <- p_gradient_map | (p_gradient_area / p_gradient_program) +
  plot_layout(widths = c(1, 1.1)) +
  plot_annotation(tag_levels = "A", caption = "Curves are descriptive smooths for the demo ROI; biological inference should use independent ROI- or patient-level replication.") &
  theme(plot.tag = element_text(face = "bold", size = 11))
save_figure(figure6, "stgrads2_tutorial_06_spatial_gradient", 11.5, 6.7)
fwrite(gradient, file.path(output_dir, "source_data_06_spatial_gradient.csv"))

# Figure 7: pair enrichment for the demo ROI.
enrichment <- stg_pair_enrichment(
  metadata,
  sample_col = "MatchKey",
  condition_col = "Condition",
  min_singlet_cells = 100,
  min_expected = 5,
  min_expected_fraction = 1e-4
)
p_enrichment <- stg_plot_pair_triangle(
  enrichment$condition,
  value_col = "log2_oe",
  show_counts = TRUE
) +
  labs(
    title = "Undirected RCTD pair enrichment in the demo ROI",
    subtitle = "Blank cells are non-estimable; each unordered pair is shown once"
  )

pair_table <- enrichment$condition
pair_table$label <- sprintf(
  "Observed = %d\nExpected = %.2f\nO/E = %.2f",
  pair_table$observed,
  pair_table$expected,
  pair_table$oe_raw
)
p_oe_summary <- ggplot(pair_table, aes(doublet_pair, oe_raw)) +
  geom_hline(yintercept = 1, linetype = 2, color = "#555555") +
  geom_col(fill = "#6A51A3", width = 0.62) +
  geom_text(aes(label = label), vjust = -0.25, size = 2.8, lineheight = 0.95) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.35))) +
  stg_theme_publication() +
  labs(
    title = "Observed-to-expected effect size",
    subtitle = "The primary estimate is raw O/E without a pseudocount",
    x = NULL,
    y = "Observed / expected"
  )

figure7 <- p_enrichment | p_oe_summary +
  plot_annotation(tag_levels = "A", caption = "This ROI illustrates the calculation. Condition-level inference requires multiple independent ROIs or biological samples.") &
  theme(plot.tag = element_text(face = "bold", size = 11))
save_figure(figure7, "stgrads2_tutorial_07_pair_enrichment", 10.5, 4.8)
fwrite(enrichment$roi, file.path(output_dir, "source_data_07_pair_enrichment_roi.csv"))
fwrite(enrichment$condition, file.path(output_dir, "source_data_07_pair_enrichment_condition.csv"))

saveRDS(
  list(
    metadata = metadata,
    support = support,
    support_roi_only = support_roi_only,
    refined = refined,
    gradient = gradient,
    enrichment = enrichment
  ),
  file.path(output_dir, "stgrads2_pc1_a2_tutorial_results.rds"),
  compress = "xz"
)

manifest <- data.frame(
  file = basename(list.files(output_dir, full.names = TRUE)),
  bytes = file.info(list.files(output_dir, full.names = TRUE))$size
)
write.csv(manifest, file.path(output_dir, "figure_manifest.csv"), row.names = FALSE)
message("Tutorial figures completed: ", output_dir)
