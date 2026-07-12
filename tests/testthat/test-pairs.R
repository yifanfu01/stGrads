test_that("canonical pairs are undirected", {
  expect_equal(
    stg_canonical_pair(c("B", "A"), c("A", "B")),
    c("A__B", "A__B")
  )
})

test_that("pair enrichment includes zero-observed estimable pairs", {
  metadata <- data.frame(
    sample = rep("S1", 10),
    condition = rep("C1", 10),
    spot_class = c(rep("singlet", 7), rep("doublet_certain", 3)),
    first_type = c("A", "A", "A", "B", "B", "C", "C", "A", "A", "B"),
    second_type = c(
      rep(NA, 7),
      "B", "B", "C"
    )
  )
  result <- stg_pair_enrichment(
    metadata,
    sample_col = "sample",
    condition_col = "condition",
    min_singlet_cells = 0,
    min_expected = 0
  )
  expect_true("A__C" %in% result$roi$doublet_pair)
  expect_equal(
    result$roi$observed[result$roi$doublet_pair == "A__C"],
    0
  )
  expect_equal(
    sum(result$roi$expected_probability),
    1,
    tolerance = 1e-8
  )
})

test_that("pair estimability uses exact singlet counts and adaptive E threshold", {
  singlets <- data.frame(
    sample = rep(c("S1", "S2"), each = 300),
    condition = "C1",
    spot_class = "singlet",
    first_type = rep(
      c(rep("A", 120), rep("B", 110), rep("C", 70)),
      2
    ),
    second_type = NA_character_
  )
  doublets <- data.frame(
    sample = rep(c("S1", "S2"), each = 100),
    condition = "C1",
    spot_class = "doublet_certain",
    first_type = rep(c(rep("A", 60), rep("A", 40)), 2),
    second_type = rep(c(rep("B", 60), rep("C", 40)), 2)
  )
  result <- stg_pair_enrichment(
    rbind(singlets, doublets),
    sample_col = "sample",
    condition_col = "condition",
    min_expected = 5,
    min_expected_fraction = 1e-4
  )

  ab <- result$condition[result$condition$doublet_pair == "A__B", ]
  expect_equal(ab$n_roi_eligible, 2)
  expect_gte(ab$min_singlet_a, 100)
  expect_gte(ab$min_singlet_b, 100)
  expect_equal(ab$min_expected_required, 5)
  expect_true(ab$estimable)
  expect_equal(ab$oe_raw, ab$observed / ab$expected)
  expect_equal(ab$log2_oe, ab$log2_oe_raw)
  expect_false("A__C" %in% result$condition$doublet_pair)

  # All singlet types still contribute to the heterotypic denominator.
  expect_equal(
    unique(result$roi$heterotypic_probability),
    1 - sum(c(120, 110, 70)^2) / 300^2
  )
})

test_that("zero observations use a display-only pseudocount", {
  metadata <- data.frame(
    sample = rep("S1", 330),
    condition = "C1",
    spot_class = c(rep("singlet", 300), rep("doublet_certain", 30)),
    first_type = c(
      rep("A", 100), rep("B", 100), rep("C", 100),
      rep("A", 15), rep("B", 15)
    ),
    second_type = c(rep(NA, 300), rep("B", 15), rep("C", 15))
  )
  result <- stg_pair_enrichment(
    metadata,
    sample_col = "sample",
    condition_col = "condition",
    min_expected = 0
  )
  ac <- result$condition[result$condition$doublet_pair == "A__C", ]

  expect_true(ac$zero_observed)
  expect_equal(ac$oe_raw, 0)
  expect_equal(ac$log2_oe_raw, -Inf)
  expect_equal(ac$log2_oe, log2(0.5 / ac$expected))
  expect_equal(
    ac$log2_oe_sensitivity,
    log2((ac$observed + 0.5) / (ac$expected + 0.5))
  )
})
