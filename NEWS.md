# stGrads 2.0.0 — 2026-07-24

- Added `stg_region_connectivity()` for expression-independent radius-graph
  components, buffer-union boundaries, and component-normalized
  rim-to-interior depth.

- Added `stg_plot_region_connectivity()` for multiscale geometry QC with
  optional image backgrounds and coordinate transforms.

- Added a coordinate-only PC1_B1 regression demo. For PASC-S segments, the
  expected component counts at 20, 30, and 50 µm are 186, 48, and 13.

- Added the compact `PC1_A2` segmented Visium HD demo with complete polygon
  counts, cropped H&E, segmentation vertices, pre-crop spatial support, and
  cell/nuclear morphology.

- Added publication-oriented H&E, polygon-class, polygon-feature, sparse
  normalization, and theme helpers used by the final tutorial.

- Standardized public documentation on the terms “RCTD mixed unit”,
  “spatially supported mixed unit”, and “candidate composite segment”.

- Rebuilt the package vignette and ReadTheDocs tutorial as an English-only,
  figure-driven workflow with PDF/JPG panels and source-data tables.

- Revised undirected pair enrichment to use the unregularized observed-to-
  expected ratio as the primary effect size.


- Added pair-specific ROI eligibility based on at least 100 singlets of each
  constituent type, while retaining all singlet types in the conditional-null
  denominator.


- Added the adaptive estimability threshold
  \(E_{\min}=\max(5,10^{-4}N_{\mathrm{total}})\), explicit exclusion reasons,
  display-only handling of observed zeros, and blank non-estimable heatmap
  cells.



- Added a unified spatial-gradient API for Visium, bin-based data, and
  segmented Visium HD cells.


- Added backward-compatible coordinate, assay-layer, and metadata support for
  Seurat v4/v5 RDS objects.


- Added cell and nuclear morphology from Space Ranger segmentation polygons.


- Added multiscale neighborhoods, tumor-interface distance, and a
  stromal-barrier proxy.


- Added RCTD doublet normalization, local constituent support, conditional
  observed-to-expected enrichment, and triangular pair heatmaps.


- Added marker-program overlap, expression residuals, and evidence-based
  candidate composite-segment refinement.


- Retained the original stGrads 0.1.x function names for existing scripts.

- Added `stg_spatial_pseudocells()` for spatially constrained count
  aggregation from segmented Seurat objects, with a complete segment-level
  mapping of original coordinates, grid membership, sample identity, and
  optional cell-type labels.
