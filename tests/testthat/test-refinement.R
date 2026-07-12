test_that("program overlap is high only when both programs are high", {
  overlap <- stg_program_overlap(
    c(0, 1, 2),
    c(2, 1, 0)
  )
  expect_equal(overlap, c(0, 0.5, 0))
})

test_that("doublet refinement preserves non-doublets as NA", {
  metadata <- data.frame(
    spot_class = c("singlet", "doublet_certain"),
    both_types_supported = c(FALSE, TRUE),
    area_um2_cell = c(50, 120),
    area_um2_nuc = c(20, 30),
    nCount_Spatial.Polygons = c(100, 300),
    nFeature_Spatial.Polygons = c(80, 220)
  )
  result <- stg_refine_doublets(metadata)
  expect_true(is.na(result$stg_composite_score[[1]]))
  expect_true(is.finite(result$stg_composite_score[[2]]))
})
