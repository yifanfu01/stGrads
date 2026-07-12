#' An anonymized Visium HD mixed-unit demonstration dataset
#'
#' A cropped, anonymized spatial region containing Duct2 singlets, fibroblast
#' singlets, and Duct2-Fibroblast RCTD doublets. The object contains 694 spatial
#' units, 19 marker genes, cell/nuclear morphology, and local support evidence.
#' It does not contain a tissue image, patient identifier, or full
#' transcriptome.
#'
#' @format A list with the following components:
#' \describe{
#'   \item{metadata}{Cell-level coordinates, RCTD labels, morphology, and
#'   support evidence.}
#'   \item{counts}{A sparse marker-gene count matrix.}
#'   \item{log_expression}{Library-size-normalized log expression.}
#'   \item{duct2_markers}{Duct2 marker genes available in the demo.}
#'   \item{fibroblast_markers}{Fibroblast marker genes available in the demo.}
#'   \item{target_pair}{The canonical target pair.}
#'   \item{support_radius_um}{Spatial-support radius used in the source
#'   analysis.}
#' }
#' @source An anonymized crop derived from an in-house Visium HD analysis.
"stgrads_hd_demo"

#' Segmented PC1_A2 Visium HD ROI demo
#'
#' A compact segmented Visium HD region containing complete sparse polygon
#' counts, cell centroids, segmentation vertices, a cropped H&E image,
#' cell/nuclear morphology, RCTD singlet and mixed-unit annotations, and
#' pre-crop spatial-support results. Bin8, bin16, SCT, BANKSY, reductions, and
#' whole-slide data are intentionally excluded. The object supports every
#' runnable example in the pathology-aware stGrads 2.0 tutorial.
#'
#' @format A list with the following components:
#' \describe{
#'   \item{counts}{Complete sparse Spatial.Polygons count matrix with 18,085
#'   genes and 678 segmented cells.}
#'   \item{metadata}{Cell identifiers, full-resolution and micrometre
#'   centroids, RCTD labels, transcript complexity, and cell/nuclear
#'   morphology.}
#'   \item{polygons}{Ordered segmentation vertices in full-resolution image
#'   coordinates.}
#'   \item{spatial_support}{Mixed-unit support results calculated before the
#'   ROI was cropped, thereby retaining neighbours immediately outside the
#'   displayed region.}
#'   \item{duct2_markers}{Duct2 marker genes available in the demo.}
#'   \item{fibroblast_markers}{Fibroblast marker genes available in the demo.}
#'   \item{target_pair}{The canonical target pair, `"Duct2__Fibroblast"`.}
#'   \item{support_radius_um}{Spatial-support radius used in the source analysis.}
#'   \item{roi}{ROI bounds.}
#'   \item{sample}{The source sample ID.}
#'   \item{image}{Cropped H&E filename, coordinate bounds, scale factor, and
#'   image dimensions.}
#'   \item{provenance}{A concise description of the exported data.}
#' }
#' @source Segmented Visium HD analysis; compact ROI export for workflow
#' demonstration.
"stgrads_hd_pc1_a2_roi_demo"
