# T1 CEA figures for manuscript and supplement.
#
# Inputs:
#   outputs/tables/t1_cea_joint_qaly_cost_bootstrap_replicates.csv
#   outputs/tables/t1_cea_joint_qaly_cost_results.csv
#   outputs/tables/t1_cea_ceac_wtp_2025_curve.csv
# Outputs:
#   outputs/figures/t1_cea_ce_plane_12m.png
#   outputs/figures/t1_cea_ce_plane_24m.png
#   outputs/figures/t1_cea_ceac_12m.png
#   outputs/figures/t1_cea_ceac_24m.png
#   manuscript/figures copies of the same files

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "ggplot2", "scales", "tidyr")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
TABLE_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")
FIGURE_DIR <- file.path(PIPELINE_DIR, "outputs", "figures")
MANUSCRIPT_FIGURE_DIR <- file.path("manuscript", "figures")
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(MANUSCRIPT_FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

BOOT_FILE <- file.path(TABLE_DIR, "t1_cea_joint_qaly_cost_bootstrap_replicates.csv")
POINT_FILE <- file.path(TABLE_DIR, "t1_cea_joint_qaly_cost_results.csv")
CEAC_CURVE_FILE <- file.path(TABLE_DIR, "t1_cea_ceac_wtp_2025_curve.csv")

GDP_2025_RMB <- 99665
WTP_GRID <- tibble::tibble(
  wtp_label = c("1x GDP", "2x GDP", "3x GDP"),
  wtp_multiplier = c(1, 2, 3),
  wtp_rmb_per_qaly = GDP_2025_RMB * wtp_multiplier
)

TARGET_COST_NAMES <- c("primary_disease_relevant_total", "all_cause_total")
TARGET_DISCOUNTS <- tibble::tibble(
  horizon_months = c(12L, 24L),
  discount_rate = c(0, 0.045)
)

pretty_cost_view <- function(x) {
  dplyr::recode(
    x,
    primary_disease_relevant_total = "Primary disease-relevant",
    all_cause_total = "All-cause",
    .default = x
  )
}

read_required_csv <- function(path) {
  if (!file.exists(path)) stop("Required input not found: ", path)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

prep_cea <- function(dat) {
  if ("error" %in% names(dat)) {
    dat <- dat %>% dplyr::filter(is.na(.data$error) | .data$error == "NA" | .data$error == "")
  }

  dat %>%
    dplyr::filter(.data$cost_name %in% TARGET_COST_NAMES) %>%
    dplyr::mutate(
      horizon_months = as.integer(.data$horizon_months),
      discount_rate = as.numeric(.data$discount_rate),
      incremental_cost = as.numeric(.data$incremental_cost_glp1ra_minus_sglt2i),
      incremental_qaly = as.numeric(.data$incremental_qaly_glp1ra_minus_sglt2i),
      cost_view = pretty_cost_view(.data$cost_name)
    ) %>%
    dplyr::inner_join(TARGET_DISCOUNTS, by = c("horizon_months", "discount_rate")) %>%
    dplyr::filter(!is.na(.data$incremental_cost), !is.na(.data$incremental_qaly))
}

boot <- read_required_csv(BOOT_FILE) %>% prep_cea()
point_estimates <- read_required_csv(POINT_FILE) %>% prep_cea()
ceac_curve <- read_required_csv(CEAC_CURVE_FILE) %>%
  dplyr::filter(.data$cost_name %in% TARGET_COST_NAMES) %>%
  dplyr::mutate(
    horizon_months = as.integer(.data$horizon_months),
    discount_rate = as.numeric(.data$discount_rate),
    wtp_rmb_per_qaly = as.numeric(.data$wtp_rmb_per_qaly),
    probability_cost_effective = as.numeric(.data$probability_cost_effective),
    cost_view = pretty_cost_view(.data$cost_name)
  ) %>%
  dplyr::inner_join(TARGET_DISCOUNTS, by = c("horizon_months", "discount_rate"))

theme_journal <- function() {
  ggplot2::theme_classic(base_size = 10, base_family = "sans") +
    ggplot2::theme(
      legend.position = "top",
      legend.title = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = 11),
      axis.title = ggplot2::element_text(size = 10),
      axis.text = ggplot2::element_text(size = 8)
    )
}

cost_colors <- c(
  "Primary disease-relevant" = "#0072B2",
  "All-cause" = "#D55E00"
)

make_ce_plane <- function(horizon) {
  dat <- boot %>% dplyr::filter(.data$horizon_months == horizon)
  pts <- point_estimates %>% dplyr::filter(.data$horizon_months == horizon)
  x_rng <- range(dat$incremental_qaly, na.rm = TRUE)
  line_dat <- WTP_GRID %>%
    tidyr::crossing(tibble::tibble(incremental_qaly = seq(x_rng[1], x_rng[2], length.out = 100))) %>%
    dplyr::mutate(incremental_cost = .data$wtp_rmb_per_qaly * .data$incremental_qaly)

  ggplot2::ggplot(dat, ggplot2::aes(x = .data$incremental_qaly, y = .data$incremental_cost, color = .data$cost_view)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, color = "grey45") +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.3, color = "grey45") +
    ggplot2::geom_point(alpha = 0.18, size = 0.7) +
    ggplot2::stat_ellipse(type = "norm", level = 0.95, linewidth = 0.8) +
    ggplot2::geom_line(
      data = line_dat,
      ggplot2::aes(x = .data$incremental_qaly, y = .data$incremental_cost, linetype = .data$wtp_label),
      inherit.aes = FALSE,
      color = "grey25",
      linewidth = 0.45
    ) +
    ggplot2::geom_point(
      data = pts,
      ggplot2::aes(x = .data$incremental_qaly, y = .data$incremental_cost, fill = .data$cost_view),
      inherit.aes = FALSE,
      shape = 21,
      color = "black",
      size = 2.6,
      stroke = 0.4
    ) +
    ggplot2::scale_color_manual(values = cost_colors) +
    ggplot2::scale_fill_manual(values = cost_colors) +
    ggplot2::scale_y_continuous(labels = scales::comma) +
    ggplot2::scale_x_continuous(labels = scales::number_format(accuracy = 0.001)) +
    ggplot2::labs(
      title = paste0("cost-effectiveness plane, ", horizon, " months"),
      x = "Incremental QALYs (GLP-1RA minus SGLT2i)",
      y = "Incremental cost, CNY (GLP-1RA minus SGLT2i)",
      linetype = "WTP threshold"
    ) +
    theme_journal()
}

make_ceac <- function(horizon) {
  dat <- ceac_curve %>% dplyr::filter(.data$horizon_months == horizon)
  ggplot2::ggplot(dat, ggplot2::aes(
    x = .data$wtp_rmb_per_qaly,
    y = .data$probability_cost_effective,
    color = .data$cost_view
  )) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_vline(
      data = WTP_GRID,
      ggplot2::aes(xintercept = .data$wtp_rmb_per_qaly, linetype = .data$wtp_label),
      inherit.aes = FALSE,
      color = "grey35",
      linewidth = 0.45
    ) +
    ggplot2::scale_color_manual(values = cost_colors) +
    ggplot2::scale_x_continuous(labels = scales::comma, breaks = WTP_GRID$wtp_rmb_per_qaly) +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
    ggplot2::labs(
      title = paste0("CEAC, ", horizon, " months"),
      x = "Willingness-to-pay threshold (CNY/QALY)",
      y = "Probability cost-effective",
      linetype = "2025 GDP threshold"
    ) +
    theme_journal()
}

save_and_copy <- function(plot, filename, width, height) {
  out <- file.path(FIGURE_DIR, filename)
  ggplot2::ggsave(out, plot = plot, width = width, height = height, dpi = 320)
  file.copy(out, file.path(MANUSCRIPT_FIGURE_DIR, filename), overwrite = TRUE)
  message("Wrote: ", out)
}

for (h in c(12, 24)) {
  save_and_copy(make_ce_plane(h), paste0("t1_cea_ce_plane_", h, "m.png"), 7, 5)
  save_and_copy(make_ceac(h), paste0("t1_cea_ceac_", h, "m.png"), 6.5, 4.5)
}
