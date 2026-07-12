#' Calculate estimable undirected doublet-pair enrichment
#'
#'
#' For ROI \eqn{r}, let \eqn{S_{ir}} be the singlet count of type \eqn{i},
#' \eqn{S_r=\sum_i S_{ir}}, and \eqn{p_{ir}=S_{ir}/S_r}. For an undirected
#' heterotypic pair \eqn{i<j}, the conditional null probability is
#' \deqn{q_{ijr}=\Pr(\{i,j\}\mid X\ne Y)
#' =\frac{2p_{ir}p_{jr}}{1-\sum_k p_{kr}^2}.}
#' If \eqn{D_r} certain heterotypic doublets are observed in the ROI, its
#' expected count is \eqn{E_{ijr}=D_rq_{ijr}}.
#'
#' \deqn{q_{ijr}=\Pr(\{i,j\}\mid X\ne Y)
#' =\frac{2p_{ir}p_{jr}}{1-\sum_k p_{kr}^2}.}
#'
#' A pair contributes to a condition-level estimate only when both
#' constituent singlet populations contain at least `min_singlet_cells`
#' cells in that ROI. Importantly, the denominator
#' \eqn{1-\sum_k p_{kr}^2} is calculated from all singlet types before this
#' pair-specific filter is applied.
#'
#'
#' Across eligible ROIs \eqn{\mathcal R_{ijc}} in condition \eqn{c},
#' \eqn{O_{ijc}=\sum_r O_{ijr}}, \eqn{E_{ijc}=\sum_r E_{ijr}}, and
#' \eqn{N_{ijc}=\sum_r D_r}. The estimate is reported only if
#' \deqn{E_{ijc}\ge
#' \max(E_0,\alpha N_{ijc}),}
#' where \eqn{E_0=} `min_expected` and
#' \eqn{\alpha=} `min_expected_fraction`. The primary enrichment ratio is the
#' unregularized \eqn{R_{O/E}=O_{ijc}/E_{ijc}}. No pseudocount is added to a
#' positive observed count or to the expected count.
#'
#' \deqn{E_{ijc}\ge
#' \max(E_0,\alpha N_{ijc})}
#'
#' When \eqn{O=0}, the mathematical log ratio is \eqn{-\infty}. A finite
#' `log2_oe_display` value,
#' \eqn{\log_2(\delta/E)}, is supplied only for heatmap coloring and is marked
#' by `zero_observed = TRUE`. The former
#' \eqn{(O+\delta)/(E+\delta)} estimator is retained only as a sensitivity
#' column.
#'
#'
#' @param metadata Cell-level metadata.
#' @param sample_col Replicate or ROI column.
#' @param condition_col Optional disease or condition column.
#' @param spot_class_col,first_type_col,second_type_col RCTD columns.
#' @param singlet_class,certain_class RCTD labels.
#' @param min_singlet_cells Minimum count required for each constituent
#'   singlet type within an ROI.
#' @param min_expected Absolute lower bound \eqn{E_0} for the aggregated
#'   expected count.
#' @param min_expected_fraction Fraction \eqn{\alpha} used in the adaptive
#'   expected-count threshold.
#' @param min_eligible_roi Minimum number of eligible ROIs.
#' @param zero_display_pseudocount Positive value \eqn{\delta} used only to
#'   display an observed zero on a finite log2 scale.
#' @param pseudocount Deprecated alias controlling the retained sensitivity
#'   estimate. It does not affect the primary estimate.
#' @param complete_pairs Include pairs with zero observed doublets.
#' @return A list with ROI-level and condition-level O/E tables and a
#'   `parameters` table containing the estimability thresholds.
#' @export
stg_pair_enrichment <- function(
    metadata,
    sample_col,
    condition_col = NULL,
    spot_class_col = "spot_class",
    first_type_col = "first_type",
    second_type_col = "second_type",
    singlet_class = "singlet",
    certain_class = "doublet_certain",
    min_singlet_cells = 100L,
    min_expected = 5,
    min_expected_fraction = 1e-4,
    min_eligible_roi = 1L,
    zero_display_pseudocount = 0.5,
    pseudocount = 0.5,
    complete_pairs = TRUE) {
  md <- as.data.frame(metadata)
  required <- c(
    sample_col,
    spot_class_col,
    first_type_col,
    second_type_col
  )
  if (!is.null(condition_col)) required <- c(required, condition_col)
  .stg_check_columns(md, required, "metadata")

  # Validate thresholds before constructing the null model.
  numeric_thresholds <- c(
    min_singlet_cells,
    min_expected,
    min_expected_fraction,
    min_eligible_roi,
    zero_display_pseudocount,
    pseudocount
  )
  if (any(!is.finite(numeric_thresholds)) ||
      min_singlet_cells < 0 ||
      min_expected < 0 ||
      min_expected_fraction < 0 ||
      min_eligible_roi < 1 ||
      zero_display_pseudocount <= 0 ||
      pseudocount <= 0) {
    stop("All enrichment thresholds must be finite and non-negative; ",
         "display and sensitivity pseudocounts must be positive.",
         call. = FALSE)
  }

  md$.sample <- as.character(md[[sample_col]])
  md$.condition <- if (is.null(condition_col)) {
    "all"
  } else {
    as.character(md[[condition_col]])
  }
  md$.first <- as.character(md[[first_type_col]])
  md$.second <- as.character(md[[second_type_col]])

  split_md <- split(md, md$.sample)
  roi_tables <- lapply(split_md, function(d) {
    singlets <- d[
      d[[spot_class_col]] == singlet_class & !is.na(d$.first),
      ,
      drop = FALSE
    ]
    doublets <- d[
      d[[spot_class_col]] == certain_class &
        !is.na(d$.first) & !is.na(d$.second),
      ,
      drop = FALSE
    ]
    if (!nrow(singlets) || !nrow(doublets)) return(NULL)

    singlet_counts <- table(singlets$.first)
    types <- names(singlet_counts)
    if (length(types) < 2L) return(NULL)
    p <- prop.table(singlet_counts)
    pair_index <- t(utils::combn(seq_along(types), 2))

    expected <- data.frame(
      type_a = types[pair_index[, 1]],
      type_b = types[pair_index[, 2]],
      n_singlet_a = as.numeric(singlet_counts[pair_index[, 1]]),
      n_singlet_b = as.numeric(singlet_counts[pair_index[, 2]]),
      p_a = as.numeric(p[pair_index[, 1]]),
      p_b = as.numeric(p[pair_index[, 2]]),
      stringsAsFactors = FALSE
    )
    expected$doublet_pair <- stg_canonical_pair(
      expected$type_a,
      expected$type_b
    )

    # The normalization uses every singlet type, not only eligible types.
    heterotypic_probability <- 1 - sum(as.numeric(p)^2)
    if (!is.finite(heterotypic_probability) ||
        heterotypic_probability <= 0) {
      return(NULL)
    }
    expected$expected_probability_unconditional <-
      2 * expected$p_a * expected$p_b
    expected$expected_probability <-
      expected$expected_probability_unconditional /
      heterotypic_probability
    expected$n_all_doublet <- nrow(doublets)
    expected$expected <- nrow(doublets) * expected$expected_probability
    expected$pair_eligible <-
      expected$n_singlet_a >= min_singlet_cells &
      expected$n_singlet_b >= min_singlet_cells

    observed <- table(stg_canonical_pair(doublets$.first, doublets$.second))
    expected$observed <- as.numeric(observed[expected$doublet_pair])
    expected$observed[is.na(expected$observed)] <- 0
    if (!complete_pairs) {
      expected <- expected[expected$observed > 0, , drop = FALSE]
    }

    expected$sample <- d$.sample[[1]]
    expected$condition <- d$.condition[[1]]
    expected$heterotypic_probability <- heterotypic_probability
    expected$oe_raw <- expected$observed / expected$expected
    expected$log2_oe_raw <- log2(expected$oe_raw)
    expected$zero_observed <- expected$observed == 0
    expected$log2_oe_display <- ifelse(
      expected$zero_observed,
      log2(zero_display_pseudocount / expected$expected),
      expected$log2_oe_raw
    )
    expected$oe_sensitivity <- (expected$observed + pseudocount) /
      (expected$expected + pseudocount)
    expected$log2_oe_sensitivity <- log2(expected$oe_sensitivity)
    expected
  })

  roi <- do.call(rbind, roi_tables)
  parameters <- data.frame(
    parameter = c(
      "min_singlet_cells",
      "min_expected",
      "min_expected_fraction",
      "min_eligible_roi",
      "zero_display_pseudocount",
      "sensitivity_pseudocount"
    ),
    value = c(
      min_singlet_cells,
      min_expected,
      min_expected_fraction,
      min_eligible_roi,
      zero_display_pseudocount,
      pseudocount
    ),
    stringsAsFactors = FALSE
  )
  if (is.null(roi) || !nrow(roi)) {
    return(list(
      roi = data.frame(),
      condition = data.frame(),
      parameters = parameters
    ))
  }
  rownames(roi) <- NULL

  eligible_roi <- roi[roi$pair_eligible, , drop = FALSE]
  if (!nrow(eligible_roi)) {
    return(list(
      roi = roi,
      condition = data.frame(),
      parameters = parameters
    ))
  }

  key <- interaction(
    eligible_roi$condition,
    eligible_roi$doublet_pair,
    drop = TRUE,
    lex.order = TRUE
  )
  condition <- do.call(rbind, lapply(split(eligible_roi, key), function(d) {
    observed <- sum(d$observed)
    expected <- sum(d$expected)
    n_total_doublet_eligible <- sum(d$n_all_doublet)
    min_expected_required <- max(
      min_expected,
      min_expected_fraction * n_total_doublet_eligible
    )
    estimable <- nrow(d) >= min_eligible_roi &&
      expected >= min_expected_required
    exclusion_reason <- if (nrow(d) < min_eligible_roi) {
      "too_few_eligible_ROIs"
    } else if (expected < min_expected_required) {
      "expected_count_below_adaptive_threshold"
    } else {
      "included"
    }

    oe_raw <- observed / expected
    log2_oe_raw <- log2(oe_raw)
    zero_observed <- observed == 0
    log2_oe_display <- if (zero_observed) {
      log2(zero_display_pseudocount / expected)
    } else {
      log2_oe_raw
    }
    oe_sensitivity <- (observed + pseudocount) /
      (expected + pseudocount)

    data.frame(
      condition = d$condition[[1]],
      doublet_pair = d$doublet_pair[[1]],
      type_a = d$type_a[[1]],
      type_b = d$type_b[[1]],
      n_roi_eligible = nrow(d),
      min_singlet_a = min(d$n_singlet_a),
      min_singlet_b = min(d$n_singlet_b),
      n_total_doublet_eligible = n_total_doublet_eligible,
      observed = observed,
      expected = expected,
      min_expected_required = min_expected_required,
      estimable = estimable,
      exclusion_reason = exclusion_reason,
      zero_observed = zero_observed,
      oe_raw = oe_raw,
      log2_oe_raw = log2_oe_raw,
      log2_oe_display = log2_oe_display,
      oe = if (estimable) oe_raw else NA_real_,
      log2_oe = if (estimable) log2_oe_display else NA_real_,
      oe_sensitivity = oe_sensitivity,
      log2_oe_sensitivity = log2(oe_sensitivity),
      stringsAsFactors = FALSE
    )
  }))
  rownames(condition) <- NULL
  list(roi = roi, condition = condition, parameters = parameters)
}

#' Plot undirected pair enrichment as triangular heatmaps
#'
#'
#' Non-estimable or absent combinations are left blank. Estimable combinations
#' with zero observed doublets retain their finite display color and are
#' explicitly labelled.
#'
#'
#' @param enrichment A condition-level table from
#'   [stg_pair_enrichment()] or a compatible data frame.
#' @param condition_col,pair_col,type_a_col,type_b_col,value_col Column names.
#' @param observed_col Observed-count column.
#' @param zero_col Logical zero-observed column.
#' @param estimable_col Optional logical estimability column.
#' @param type_order Optional common cell-type order.
#' @param limits Symmetric fill limits. When `NULL`, robust limits are inferred.
#' @param show_counts Add observed counts to nonzero tiles.
#' @param zero_label Label used for estimable zero-observed tiles.
#' @param low,mid,high Fill colors.
#' @return A `ggplot` object.
#' @export
stg_plot_pair_triangle <- function(
    enrichment,
    condition_col = "condition",
    pair_col = "doublet_pair",
    type_a_col = "type_a",
    type_b_col = "type_b",
    value_col = "log2_oe",
    observed_col = "observed",
    zero_col = "zero_observed",
    estimable_col = "estimable",
    type_order = NULL,
    limits = NULL,
    show_counts = TRUE,
    zero_label = "Zero\nobserved",
    low = "#2166AC",
    mid = "white",
    high = "#B2182B") {
  .stg_require("ggplot2", "to draw pair-enrichment heatmaps")
  d <- as.data.frame(enrichment)
  .stg_check_columns(
    d,
    c(condition_col, pair_col, type_a_col, type_b_col, value_col),
    "enrichment"
  )
  if (is.null(type_order)) {
    type_order <- unique(c(d[[type_a_col]], d[[type_b_col]]))
  }
  conditions <- unique(as.character(d[[condition_col]]))
  grid <- expand.grid(
    condition = conditions,
    type_x = type_order,
    type_y = type_order,
    stringsAsFactors = FALSE
  )
  grid$ix <- match(grid$type_x, type_order)
  grid$iy <- match(grid$type_y, type_order)
  grid <- grid[grid$ix < grid$iy, , drop = FALSE]
  grid$doublet_pair <- stg_canonical_pair(grid$type_x, grid$type_y)

  use <- data.frame(
    condition = as.character(d[[condition_col]]),
    doublet_pair = as.character(d[[pair_col]]),
    value = as.numeric(d[[value_col]]),
    stringsAsFactors = FALSE
  )
  use$observed <- if (observed_col %in% colnames(d)) {
    as.numeric(d[[observed_col]])
  } else {
    NA_real_
  }
  use$zero_observed <- if (zero_col %in% colnames(d)) {
    as.logical(d[[zero_col]])
  } else {
    !is.na(use$observed) & use$observed == 0
  }
  use$estimable <- if (estimable_col %in% colnames(d)) {
    as.logical(d[[estimable_col]])
  } else {
    !is.na(use$value)
  }
  grid <- merge(
    grid,
    use,
    by = c("condition", "doublet_pair"),
    all.x = TRUE,
    sort = FALSE
  )
  grid$type_x <- factor(grid$type_x, levels = type_order)
  grid$type_y <- factor(grid$type_y, levels = rev(type_order))
  grid$condition <- factor(grid$condition, levels = conditions)

  # Missing and non-estimable combinations are not passed to geom_tile().
  tile_data <- grid[
    grid$estimable %in% TRUE & is.finite(grid$value),
    ,
    drop = FALSE
  ]
  tile_data$count_label <- ifelse(
    tile_data$zero_observed %in% TRUE,
    zero_label,
    ifelse(
      !show_counts || is.na(tile_data$observed),
      "",
      ifelse(
        tile_data$observed >= 1000,
        paste0(round(tile_data$observed / 1000, 1), "k"),
        as.character(tile_data$observed)
      )
    )
  )
  if (is.null(limits)) {
    if (nrow(tile_data)) {
      max_value <- stats::quantile(
        abs(tile_data$value),
        probs = 0.98,
        na.rm = TRUE,
        names = FALSE
      )
      if (!is.finite(max_value) || max_value == 0) max_value <- 1
    } else {
      max_value <- 1
    }
    limits <- c(-max_value, max_value)
  }

  p <- ggplot2::ggplot(
    grid,
    ggplot2::aes(type_x, type_y)
  ) +
    ggplot2::geom_tile(
      data = tile_data,
      ggplot2::aes(fill = value),
      color = "white",
      linewidth = 0.5
    ) +
    ggplot2::facet_wrap(~condition) +
    ggplot2::scale_fill_gradient2(
      low = low,
      mid = mid,
      high = high,
      midpoint = 0,
      limits = limits,
      oob = scales::squish
    ) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      x = NULL,
      y = NULL,
      fill = "log2(O/E)"
    ) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold")
    )
  if (nrow(tile_data) && any(nzchar(tile_data$count_label))) {
    p <- p + ggplot2::geom_text(
      data = tile_data,
      ggplot2::aes(label = count_label),
      size = 2.3
    )
  }
  p
}
