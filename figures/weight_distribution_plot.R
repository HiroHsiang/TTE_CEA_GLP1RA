# T1 stabilized IPTW and composite weight distribution plot.
#
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
# Output:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/t1_weight_distribution.png

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tidyr", "ggplot2", "scales")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
FIGURE_DIR <- file.path(PIPELINE_DIR, "outputs", "figures")
FIG_OUT <- file.path(FIGURE_DIR, "t1_weight_distribution.png")

Sys.setenv(T1_INITIATOR_AUTORUN = "0")
source(file.path(PIPELINE_DIR, "25_t1_initiator_iptw_ipcw.R"))
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

main <- function() {
  dat <- read_main_input() %>%
    build_patient_level() %>%
    dplyr::filter(initiator_class %in% c("GLP1RA", "SGLT2I"))
  n_glp <- sum(dat$exposure == 1L)
  n_sglt <- sum(dat$exposure == 0L)
  if (n_glp != 183L || n_sglt != 1091L) {
    stop("Unexpected counts: GLP-1RA=", n_glp, " / SGLT2i=", n_sglt)
  }

  iptw <- fit_iptw(dat)
  hs <- data.frame(horizon_days = 365L, horizon_months = 12L, horizon_quarters = 4L)
  panel <- build_interval_panel(dat, "Recurrent ischemic stroke", "event_stroke_recur_day", 365L, 12L, 4L, iptw)
  panel <- fit_ipcw(panel) %>% dplyr::mutate(composite_raw = iptw_raw * ipcw_for_cox)
  cw <- trim_weights(panel$composite_raw)
  panel <- panel %>% dplyr::mutate(composite_trimmed = cw$weights)

  iptw_dat <- dat %>%
    dplyr::mutate(
      arm = ifelse(exposure == 1L, "GLP-1RA", "SGLT2i"),
      weight = iptw$raw,
      facet = "Stabilized IPTW",
      type = "IPTW"
    ) %>%
    dplyr::select(arm, weight, facet, type)
  comp_dat <- panel %>%
    dplyr::transmute(
      arm = ifelse(exposure == 1L, "GLP-1RA", "SGLT2i"),
      `Composite raw` = composite_raw,
      `Composite trimmed` = composite_trimmed
    ) %>%
    tidyr::pivot_longer(c("Composite raw", "Composite trimmed"), names_to = "type", values_to = "weight") %>%
    dplyr::mutate(facet = "Composite IPTW x IPCW")
  plot_dat <- dplyr::bind_rows(iptw_dat, comp_dat) %>%
    dplyr::filter(is.finite(weight), weight > 0)

  p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = weight, color = arm, linetype = type)) +
    ggplot2::geom_density(linewidth = 0.75, adjust = 1.1) +
    ggplot2::geom_vline(data = data.frame(facet = "Composite IPTW x IPCW", x = c(cw$trim_lo, cw$trim_hi)),
                        ggplot2::aes(xintercept = x), inherit.aes = FALSE, linetype = "dashed", color = "grey35") +
    ggplot2::facet_wrap(~ facet, scales = "free_y", nrow = 1) +
    ggplot2::scale_x_log10(labels = scales::label_number(accuracy = 0.01)) +
    ggplot2::scale_color_manual(values = c("GLP-1RA" = "#1F77B4", "SGLT2i" = "#D62728")) +
    ggplot2::labs(
      x = "Weight, log scale",
      y = "Density",
      color = NULL,
      linetype = NULL,
      caption = sprintf("Composite weight truncation: P1=%.3f, P99=%.3f.", cw$trim_lo, cw$trim_hi)
    ) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(legend.position = "top", strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(face = "bold"))
  ggplot2::ggsave(FIG_OUT, p, width = 10, height = 5, dpi = 200)
  message("cohort: GLP-1RA=", n_glp, " / SGLT2i=", n_sglt)
  message("Output: ", FIG_OUT)
}

main()
