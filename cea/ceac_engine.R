# T1 CEA CEAC and cost-effectiveness plane using 2025 China GDP thresholds.
#
# Input:
#   outputs/tables/t1_cea_joint_qaly_cost_bootstrap_replicates.csv
#   outputs/tables/t1_cea_joint_qaly_cost_results.csv, if available for point estimates
# Outputs:
#   outputs/tables/t1_cea_ceac_wtp_2025_summary.csv
#   outputs/tables/t1_cea_ceac_wtp_2025_curve.csv
#   outputs/figures/t1_cea_ce_plane_12m.png
#   outputs/figures/t1_cea_ce_plane_24m.png
#   outputs/figures/t1_cea_ceac_12m.png
#   outputs/figures/t1_cea_ceac_24m.png
#
# GDP source:
#   National Bureau of Statistics of China, Statistical Communique of the
#   People's Republic of China on the 2025 National Economic and Social
#   Development; 2025 GDP per capita = 99,665 RMB.
#   国家统计局《2025 年国民经济和社会发展统计公报》：2025 年中国人均 GDP = 99,665 元。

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
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

BOOT_FILE <- file.path(TABLE_DIR, "t1_cea_joint_qaly_cost_bootstrap_replicates.csv")
POINT_FILE <- file.path(TABLE_DIR, "t1_cea_joint_qaly_cost_results.csv")

SUMMARY_OUT <- file.path(TABLE_DIR, "t1_cea_ceac_wtp_2025_summary.csv")
CURVE_OUT <- file.path(TABLE_DIR, "t1_cea_ceac_wtp_2025_curve.csv")

GDP_2025_RMB <- 99665
WTP_GRID <- tibble::tibble(
  wtp_label = c("1x_2025_gdp_per_capita", "2x_2025_gdp_per_capita", "3x_2025_gdp_per_capita"),
  wtp_multiplier = c(1, 2, 3),
  wtp_rmb_per_qaly = GDP_2025_RMB * wtp_multiplier
)
WTP_CURVE <- seq(0, 5 * GDP_2025_RMB, length.out = 201)

TARGET_COST_NAMES <- c("primary_disease_relevant_total", "all_cause_total")
TARGET_DISCOUNTS <- tibble::tibble(
  horizon_months = c(12, 24),
  discount_rate = c(0, 0.045)
)

pretty_cost_view <- function(x) {
  dplyr::recode(
    x,
    primary_disease_relevant_total = "Primary disease-relevant total",
    all_cause_total = "All-cause total",
    .default = x
  )
}

read_required_csv <- function(path) {
  if (!file.exists(path)) stop("Required input not found: ", path)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

prep_cea <- function(dat) {
  required <- c(
    "cost_name", "horizon_months", "discount_rate",
    "incremental_cost_glp1ra_minus_sglt2i",
    "incremental_qaly_glp1ra_minus_sglt2i"
  )
  missing <- setdiff(required, names(dat))
  if (length(missing) > 0L) stop("Missing columns in CEA bootstrap file: ", paste(missing, collapse = ", "))

  if ("error" %in% names(dat)) {
    dat <- dat %>% dplyr::filter(is.na(.data$error) | .data$error == "NA" | .data$error == "")
  }

  dat %>%
    dplyr::filter(.data$cost_name %in% TARGET_COST_NAMES) %>%
    dplyr::mutate(
      horizon_months = as.integer(.data$horizon_months),
      discount_rate = as.numeric(.data$discount_rate),
      incremental_cost = as.numeric(.data$incremental_cost_glp1ra_minus_sglt2i),
      incremental_qaly = as.numeric(.data$incremental_qaly_glp1ra_minus_sglt2i)
    ) %>%
    dplyr::inner_join(TARGET_DISCOUNTS, by = c("horizon_months", "discount_rate")) %>%
    dplyr::filter(!is.na(.data$incremental_cost), !is.na(.data$incremental_qaly)) %>%
    dplyr::mutate(
      cost_view = pretty_cost_view(.data$cost_name),
      horizon_label = paste0(.data$horizon_months, " months")
    )
}

quantile_or_na <- function(x, p) {
  if (all(is.na(x))) return(NA_real_)
  stats::quantile(x, probs = p, na.rm = TRUE, names = FALSE, type = 6)
}

boot <- read_required_csv(BOOT_FILE) %>% prep_cea()

summary_tbl <- boot %>%
  tidyr::crossing(WTP_GRID) %>%
  dplyr::mutate(
    incremental_net_benefit = -.data$incremental_cost + .data$wtp_rmb_per_qaly * .data$incremental_qaly
  ) %>%
  dplyr::group_by(.data$cost_name, .data$cost_view, .data$horizon_months, .data$discount_rate,
                  .data$wtp_label, .data$wtp_multiplier, .data$wtp_rmb_per_qaly) %>%
  dplyr::summarise(
    n_replicates = dplyr::n(),
    probability_cost_effective = mean(.data$incremental_net_benefit > 0, na.rm = TRUE),
    inb_median = stats::median(.data$incremental_net_benefit, na.rm = TRUE),
    inb_ci_low = quantile_or_na(.data$incremental_net_benefit, 0.025),
    inb_ci_high = quantile_or_na(.data$incremental_net_benefit, 0.975),
    .groups = "drop"
  ) %>%
  dplyr::arrange(.data$horizon_months, .data$cost_name, .data$wtp_multiplier)

curve_tbl <- boot %>%
  tidyr::crossing(tibble::tibble(wtp_rmb_per_qaly = WTP_CURVE)) %>%
  dplyr::mutate(
    incremental_net_benefit = -.data$incremental_cost + .data$wtp_rmb_per_qaly * .data$incremental_qaly
  ) %>%
  dplyr::group_by(.data$cost_name, .data$cost_view, .data$horizon_months, .data$discount_rate,
                  .data$wtp_rmb_per_qaly) %>%
  dplyr::summarise(
    n_replicates = dplyr::n(),
    probability_cost_effective = mean(.data$incremental_net_benefit > 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::arrange(.data$horizon_months, .data$cost_name, .data$wtp_rmb_per_qaly)

utils::write.csv(summary_tbl, SUMMARY_OUT, row.names = FALSE, fileEncoding = "UTF-8")
utils::write.csv(curve_tbl, CURVE_OUT, row.names = FALSE, fileEncoding = "UTF-8")

point_estimates <- NULL
if (file.exists(POINT_FILE)) {
  point_estimates <- utils::read.csv(POINT_FILE, stringsAsFactors = FALSE, check.names = FALSE) %>%
    prep_cea()
} else {
  point_estimates <- boot %>%
    dplyr::group_by(.data$cost_name, .data$cost_view, .data$horizon_months, .data$discount_rate, .data$horizon_label) %>%
    dplyr::summarise(
      incremental_cost = stats::median(.data$incremental_cost, na.rm = TRUE),
      incremental_qaly = stats::median(.data$incremental_qaly, na.rm = TRUE),
      .groups = "drop"
    )
}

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
  "Primary disease-relevant total" = "#0072B2",
  "All-cause total" = "#D55E00"
)

make_ce_plane <- function(horizon) {
  dat <- boot %>% dplyr::filter(.data$horizon_months == horizon)
  pts <- point_estimates %>% dplyr::filter(.data$horizon_months == horizon)
  x_rng <- range(dat$incremental_qaly, na.rm = TRUE)
  line_dat <- WTP_GRID %>%
    dplyr::mutate(wtp_text = paste0(.data$wtp_multiplier, "x GDP: ", scales::comma(.data$wtp_rmb_per_qaly))) %>%
    tidyr::crossing(tibble::tibble(incremental_qaly = seq(x_rng[1], x_rng[2], length.out = 100))) %>%
    dplyr::mutate(incremental_cost = .data$wtp_rmb_per_qaly * .data$incremental_qaly)

  ggplot2::ggplot(dat, ggplot2::aes(x = .data$incremental_qaly, y = .data$incremental_cost, color = .data$cost_view)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.3, color = "grey45") +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.3, color = "grey45") +
    ggplot2::geom_point(alpha = 0.18, size = 0.7) +
    ggplot2::stat_ellipse(type = "norm", level = 0.95, linewidth = 0.8) +
    ggplot2::geom_line(
      data = line_dat,
      ggplot2::aes(x = .data$incremental_qaly, y = .data$incremental_cost, linetype = .data$wtp_text),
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
      size = 2.5,
      stroke = 0.4
    ) +
    ggplot2::scale_color_manual(values = cost_colors) +
    ggplot2::scale_fill_manual(values = cost_colors) +
    ggplot2::scale_y_continuous(labels = scales::comma) +
    ggplot2::scale_x_continuous(labels = scales::number_format(accuracy = 0.001)) +
    ggplot2::labs(
      title = paste0("Cost-effectiveness plane, ", horizon, " months"),
      x = "Incremental QALYs (GLP-1RA minus SGLT2i)",
      y = "Incremental cost, RMB (GLP-1RA minus SGLT2i)",
      linetype = "WTP threshold"
    ) +
    theme_journal()
}

make_ceac <- function(horizon) {
  dat <- curve_tbl %>% dplyr::filter(.data$horizon_months == horizon)
  ggplot2::ggplot(dat, ggplot2::aes(x = .data$wtp_rmb_per_qaly, y = .data$probability_cost_effective,
                                    color = .data$cost_view)) +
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
      title = paste0("Cost-effectiveness acceptability curve, ", horizon, " months"),
      x = "Willingness-to-pay threshold (RMB/QALY)",
      y = "Probability cost-effective",
      linetype = "2025 GDP threshold"
    ) +
    theme_journal()
}

for (h in c(12, 24)) {
  ggplot2::ggsave(
    filename = file.path(FIGURE_DIR, paste0("t1_cea_ce_plane_", h, "m.png")),
    plot = make_ce_plane(h),
    width = 7,
    height = 5,
    dpi = 300
  )
  ggplot2::ggsave(
    filename = file.path(FIGURE_DIR, paste0("t1_cea_ceac_", h, "m.png")),
    plot = make_ceac(h),
    width = 7,
    height = 4.5,
    dpi = 300
  )
}

message("Wrote: ", SUMMARY_OUT)
message("Wrote: ", CURVE_OUT)
message("Wrote CE plane and CEAC figures to: ", FIGURE_DIR)
