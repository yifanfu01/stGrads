# Application article–package crosswalk


This document keeps the application manuscript and stGrads 2.0 synchronized.


| Application-analysis concept | stGrads 2.0 function | Recommended output |
|---|---|---|
| Legacy Visium spatial gradient | `stg_spatial_gradient()` / legacy `CalcNearDis()` | distance and strength table |
| Distance-related genes | `stg_gradient_test()` / legacy `CalcDRG()` | feature correlation table |
| HD cell and nuclear morphology | `stg_prepare_hd_morphology()` | morphology table with QC |
| Morphology attachment to old RDS | `stg_upgrade_object()` + `stg_add_morphology()` | compatible Seurat object |
| Tumor morphology atypia | `stg_morphology_atypia()` | score, state, PCA loadings |
| Multiscale local niches | `stg_spatial_neighborhood()` | neighbor counts and proportions |
| Tumor–stroma interface | `stg_tumor_interface()` | signed interface distance |
| Stromal barrier | `stg_stromal_barrier()` | exploratory tumor-cell barrier score |
| RCTD mixed-unit normalization | `stg_annotate_rctd()` | canonical undirected pairs |
| Local mixed-unit support | `stg_doublet_spatial_support()` | constituent distances and support |
| Mixed-unit pair O/E | `stg_pair_enrichment()` | conditional raw `O/E`; pair-specific ROI singlet filter; adaptive expected-count threshold |
| Undirected pair heatmap | `stg_plot_pair_triangle()` | triangular heatmap |
| Dual marker signal | `stg_marker_programs()` + `stg_program_overlap()` | joint marker-program score |
| Candidate composite segment | `stg_refine_doublets()` | composite evidence class |
| Expression beyond constituent baseline | `stg_doublet_expression_residual()` | gene-by-ROI residual matrix |
| Morphology–transcriptome pseudobulk | `stg_pseudobulk()` | sparse pseudobulk counts |
| Expression-independent region structure | `stg_region_connectivity()` | radius-graph components, buffer-union polygons, and rim-to-interior depth |
| Region-connectivity QC | `stg_plot_region_connectivity()` | multiscale boundary/depth panel with optional H&E background |

## Terminology rules


- Use “spatially supported mixed cell-type unit” rather than “confirmed cell
  contact”.


- Use “candidate composite segment” rather than “incorrect segmentation”
  unless image-level validation is available.


- Use “expression residual relative to constituent singlets” rather than
  “interaction-induced expression”.


- Use ROI or biological sample as the replicate for confirmatory inference.


## Reproducibility contract


1. Every manuscript figure should have a source-data table.
2. Every source-data table should be produced by an exported package function
   or a documented composition of exported functions.
3. Demo data should reproduce the workflow but should not be used to reproduce
   cohort-level biological conclusions.
4. The manuscript should report the package version and Git commit.
