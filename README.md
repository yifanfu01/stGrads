# stGrads 2.0

Last updated: 2026-07-24

`stGrads` is an R package for spatial-gradient analysis, pathology-aware
Visium HD morphometry, RCTD mixed-unit analysis, and evidence-based
prioritization of candidate composite segments.

Version 2.0 extends the Visium-centered framework described in:

> Fu Y, Zhang F, Zhang F, et al. stGrads: decoding spatial gene expression
> gradients through proximity-driven analysis in complex tissues.
> *Briefings in Bioinformatics*. 2026;27:bbag201.
> <https://doi.org/10.1093/bib/bbag201>

## Main capabilities

- A unified coordinate and gradient API for legacy Visium, bin-based data,
  and segmented Visium HD cells.
- Cell and nuclear morphometry from Space Ranger segmentation polygons.
- Multiscale neighbourhoods, approximate tumour-interface distance, and a
  stromal-barrier proxy.
- Standardized RCTD singlet and mixed-unit annotations.
- Pair-specific local spatial support in micrometre coordinates.
- Deterministic dual marker programs and joint-signal scoring.
- Evidence-weighted prioritization of candidate composite segments.
- Conditional observed-to-expected enrichment and undirected triangular
  heatmaps.
- Expression-independent radius-graph components, buffer-union boundaries,
  and normalized rim-to-interior depth.
- Spatially constrained pseudo-cells with complete segment-level back-mapping.
- Compatibility helpers for previously saved Seurat v4/v5 RDS objects.

The primary pair-enrichment effect size is raw (O/E), without a pseudocount.
Each contributing ROI must contain at least 100 singlets of both constituent
types, and the adaptive estimability threshold is
$E_{\min}=\max(5,10^{-4}N_{\mathrm{total}})$. Non-estimable heatmap cells
remain blank; observed zeros are explicitly labelled.

## Installation

```r
install.packages("remotes")
remotes::install_github("yifanfu01/stGrads",ref = "stgrads2")
library(stGrads)
```

## Publication-ready Visium HD demo

The package ships a compact segmented ROI with complete polygon counts,
segmentation vertices, cropped H&E, RCTD labels, spatial-support results, and
cell/nuclear morphology.

```r
library(stGrads)
library(ggplot2)

data("stgrads_hd_pc1_a2_roi_demo")
demo <- stgrads_hd_pc1_a2_roi_demo

log_expression <- stg_normalize_counts(demo$counts)
metadata <- stg_annotate_rctd(demo$metadata)
metadata <- stg_add_spatial_support(
  metadata,
  demo$spatial_support,
  cell_id_col = "CellID"
)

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
  metadata$Fibroblast_program
)

stg_plot_polygon_feature(
  metadata,
  demo$polygons,
  feature = "program_overlap",
  colors = c("#FFF7EC", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000"),
  limits = c(0, 1)
)
```

## Region connectivity and rim-to-interior depth

The coordinate-only demo contains stable segment identifiers, physical
coordinates, sample labels, and pathology-region labels. It does not contain
expression values or an H&E image.

```r
demo_path <- system.file(
  "extdata",
  "stgrads_region_connectivity_demo.csv.gz",
  package = "stGrads"
)
region_demo <- read.csv(gzfile(demo_path))

connectivity <- stg_region_connectivity(
  region_demo,
  radii = c(20, 30, 50),
  x_col = "x_um",
  y_col = "y_um",
  id_col = "CellID",
  sample_col = "sample_id",
  label_col = "region_label",
  labels = "PASC-S"
)

stg_plot_region_connectivity(
  connectivity,
  sample = "PC1_B1",
  y_transform = function(y) -y
)
```

The component geometry is independent of marker genes and expression values.
Coordinates and radii must use the same planar physical unit.

## Upgrade an existing RDS object

The upgrade is non-destructive: assays, images, reductions, and existing
metadata are retained.

```r
object <- readRDS("previous_spatial_object.rds")
object <- stg_upgrade_object(object)
```

## Interpretation boundary

An RCTD mixed unit is not direct proof of physical contact. Local singlet
support, segment and nuclear morphology, transcript complexity, and dual
marker programs strengthen the interpretation of a candidate composite or
closely apposed spatial unit. Direct contact requires image-level or
orthogonal validation.

The complete tutorials are available at
<https://stgrads.readthedocs.io/>.
