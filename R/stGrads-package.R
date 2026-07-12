#' stGrads: spatial gradients, morphology, and mixed-unit refinement
#'
#' stGrads 2.0 extends the original Visium-centered spatial-gradient framework
#' to segmented Visium HD data. The package links four evidence layers:
#' spatial gradients, cell/nuclear morphology, local cell-type support, and
#' morphology-transcriptome integration.
#'
#' Existing `FindPrimSpot()`, `CalcNearDis()`, `CalcNearDis_HD()`, and plotting
#' functions remain available. New code should prefer the unified `stg_*` API.
#'
#' @keywords internal
"_PACKAGE"

#' Legacy stGrads gradient API
#'
#' These functions are retained for scripts and RDS workflows developed with
#' stGrads 0.1.x. New analyses should prefer [stg_spatial_gradient()],
#' [stg_gradient_test()], and [stg_get_coordinates()].
#'
#' @param query_col,query_row Query coordinates.
#' @param ref_col,ref_row Reference coordinates.
#' @param seurat.obj,seurat_obj A Seurat object.
#' @param celltype_prop Cell-type proportion column.
#' @param celltype Cell-type or classification column.
#' @param probs Quantile used to define primary spots.
#' @param pheno_choose Reference phenotype.
#' @param calc.strength Calculate cumulative spatial strength.
#' @param model Legacy decay-model name.
#' @param max.r Maximum radius.
#' @param self_decay User-defined decay function.
#' @param query_celltype Optional query phenotype.
#' @param resolution Legacy HD coordinate multiplier.
#' @param nearest_ref_info Output from `CalcNearDis()` or `CalcNearDis_HD()`.
#' @param color Plot colors.
#' @param shape Spatial point shape.
#' @param max.dis Maximum displayed distance.
#' @param image.alpha Tissue-image transparency.
#' @param img.use Image scale.
#' @param pt.size.factor Spatial point-size factor.
#' @param layer,assay Expression layer and assay.
#' @param gene Gene symbol.
#' @param col Fitted-line color.
#' @param log.trans Log-transform distance.
#' @param filt_root Remove zero-distance units.
#' @param filt_far Maximum retained distance.
#' @param size,alpha Point size and transparency.
#' @param prop_cell Cell-type proportion column.
#' @param show.gene Optional gene mapped to point color.
#' @param pthresh P-value threshold.
#' @param DRGs.df Distance-related gene table.
#' @param rho.cut Correlation threshold.
#' @param n_show Number of labels.
#' @param file.st Output directory for 10x-format export.
#' @param ref.name Library identifier.
#' @name stGrads-legacy
#' @aliases FindPrimSpot CalcNearDis CalcNearDis_HD PlotNearDis PlotStrengthDis
#'   PlotStrengthExpr PlotDisExpr PlotDisProp CalcDRG PlotDRGs
#'   SeuLocation_StConvert calculate_distance
NULL
