test_that("radius connectivity is transitive and depth is bounded", {
  skip_if_not_installed("dbscan")
  skip_if_not_installed("sf")

  toy <- data.frame(
    CellID = c("A", "B", "C"),
    x = c(0, 9, 18),
    y = c(0, 0, 0)
  )
  result <- stg_region_connectivity(toy, radii = c(10, 20))

  expect_s3_class(result, "stg_region_connectivity")
  expect_equal(
    nrow(result$components[result$components$connectivity_radius == 10, ]),
    1
  )
  expect_true(all(result$segments$boundary_depth >= 0))
  expect_true(all(result$segments$boundary_depth_norm >= 0))
  expect_true(all(result$segments$boundary_depth_norm <= 1))
  expect_s3_class(
    stg_plot_region_connectivity(result, radii = c(10, 20)),
    "ggplot"
  )
})

test_that("components never cross samples", {
  skip_if_not_installed("dbscan")
  skip_if_not_installed("sf")

  toy <- data.frame(
    CellID = c("A", "B", "A", "B"),
    sample_id = c("S1", "S1", "S2", "S2"),
    x = c(0, 5, 0, 5),
    y = 0
  )
  result <- stg_region_connectivity(
    toy,
    radii = 10,
    sample_col = "sample_id"
  )

  expect_equal(nrow(result$components), 2)
  expect_equal(length(unique(result$components$component_uid)), 2)
  expect_setequal(
    result$components$connectivity_sample,
    c("S1", "S2")
  )
})

test_that("component identities and depths are stable to row order", {
  skip_if_not_installed("dbscan")
  skip_if_not_installed("sf")

  toy <- data.frame(
    CellID = LETTERS[1:6],
    x = c(0, 7, 14, 100, 107, 114),
    y = c(0, 1, 0, 0, 1, 0)
  )
  first <- stg_region_connectivity(toy, radii = 10)$segments
  second <- stg_region_connectivity(
    toy[c(6, 3, 1, 5, 2, 4), ],
    radii = 10
  )$segments
  first <- first[order(first$CellID), ]
  second <- second[order(second$CellID), ]

  expect_equal(first$component_uid, second$component_uid)
  expect_equal(
    first$boundary_depth,
    second$boundary_depth,
    tolerance = 1e-8
  )
})

test_that("the PC1_B1 coordinate demo preserves component-count benchmarks", {
  skip_if_not_installed("dbscan")
  skip_if_not_installed("sf")

  demo_path <- system.file(
    "extdata",
    "stgrads_region_connectivity_demo.csv.gz",
    package = "stGrads"
  )
  if (!nzchar(demo_path)) {
    demo_path <- testthat::test_path(
      "..", "..", "inst", "extdata",
      "stgrads_region_connectivity_demo.csv.gz"
    )
  }
  demo <- utils::read.csv(
    gzfile(demo_path),
    stringsAsFactors = FALSE
  )
  result <- stg_region_connectivity(
    data = demo,
    radii = c(20, 30, 50),
    x_col = "x_um",
    y_col = "y_um",
    id_col = "CellID",
    sample_col = "sample_id",
    label_col = "region_label",
    labels = "PASC-S",
    buffer_fraction = 0.5
  )
  counts <- stats::aggregate(
    component_id ~ connectivity_radius,
    result$components,
    function(z) length(unique(z))
  )
  observed <- stats::setNames(
    counts$component_id,
    counts$connectivity_radius
  )

  expect_equal(nrow(demo), 2474)
  expect_equal(nrow(result$segments), 2333 * 3)
  expect_equal(unname(observed[c("20", "30", "50")]), c(186, 48, 13))
  expect_true(all(diff(unname(observed[c("20", "30", "50")])) <= 0))
})

test_that("region connectivity validates labels and physical parameters", {
  skip_if_not_installed("dbscan")
  skip_if_not_installed("sf")

  toy <- data.frame(CellID = "A", x = 0, y = 0, region = "R")
  expect_error(
    stg_region_connectivity(toy, radii = 0),
    "positive finite"
  )
  expect_error(
    stg_region_connectivity(toy, label_col = "region"),
    "labels is required"
  )
  expect_error(
    stg_region_connectivity(toy, labels = "R"),
    "label_col is required"
  )
})
