# T1 sensitivity analysis forest plot.
#
# Output:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/t1_sensitivity_forest.png

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "ggplot2")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
FIGURE_DIR <- file.path(PIPELINE_DIR, "outputs", "figures")
FIG_OUT <- file.path(FIGURE_DIR, "t1_sensitivity_forest.png")
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

analysis_levels <- c(
  "Primary analysis (IPTW x IPCW, n=1,274)",
  "IPTW only (no IPCW, n=1,274)",
  "Stricter weight trimming (P2.5-P97.5)",
  "Conventional PS matching (177 pairs)",
  "High-dimensional PS matching (163 pairs)",
  "hdPS IPTW (n=1,274)",
  "hdPS IPTW x IPCW (n=1,274)",
  "Per-protocol: exclude same-day dual (n=1,316)",
  "Per-protocol: + cross-class IPCW",
  "30-day landmark analysis"
)

forest_stroke <- data.frame(
  analysis = analysis_levels,
  outcome = "Recurrent ischemic stroke",
  hr = c(0.620, 0.620, 0.622, 0.657, 0.542, 0.725, 0.722, 0.640, 0.622, 0.922),
  ci_lo = c(0.440, 0.442, 0.447, 0.442, 0.368, 0.490, 0.486, 0.457, 0.440, 0.602),
  ci_hi = c(0.872, 0.871, 0.865, 0.977, 0.799, 1.072, 1.071, 0.897, 0.879, 1.411),
  group = c("Primary", "Diagnostic", "Diagnostic", "Matching", "Matching", "hdPS", "hdPS", "Per-protocol", "Per-protocol", "Landmark")
)

forest_maceh <- data.frame(
  analysis = analysis_levels,
  outcome = "MACE-H composite",
  hr = c(0.715, 0.707, 0.718, 0.736, 0.610, 0.852, 0.859, 0.679, 0.666, 1.100),
  ci_lo = c(0.529, 0.524, 0.537, 0.513, 0.425, 0.607, 0.611, 0.500, 0.487, 0.754),
  ci_hi = c(0.966, 0.954, 0.960, 1.056, 0.876, 1.197, 1.207, 0.922, 0.911, 1.604),
  group = c("Primary", "Diagnostic", "Diagnostic", "Matching", "Matching", "hdPS", "hdPS", "Per-protocol", "Per-protocol", "Landmark")
)

plot_dat <- dplyr::bind_rows(forest_stroke, forest_maceh) %>%
  dplyr::mutate(
    analysis = factor(analysis, levels = rev(analysis_levels)),
    primary = group == "Primary"
  )

p <- ggplot2::ggplot(plot_dat, ggplot2::aes(y = analysis, x = hr, xmin = ci_lo, xmax = ci_hi, color = group, shape = primary)) +
  ggplot2::geom_vline(xintercept = 1, linewidth = 0.45, color = "black") +
  ggplot2::geom_vline(xintercept = 0.8, linewidth = 0.35, color = "grey55", linetype = "dashed") +
  ggplot2::geom_segment(ggplot2::aes(x = ci_lo, xend = ci_hi, y = analysis, yend = analysis), linewidth = 0.6) +
  ggplot2::geom_point(size = 2.4) +
  ggplot2::facet_wrap(~ outcome, nrow = 1) +
  ggplot2::scale_x_log10(limits = c(0.3, 1.5), breaks = c(0.3, 0.5, 0.8, 1.0, 1.5)) +
  ggplot2::scale_color_manual(values = c(
    "Primary" = "#004C97", "Diagnostic" = "#56B4E9", "Matching" = "#009E73",
    "hdPS" = "#E69F00", "Per-protocol" = "#7B3294", "Landmark" = "#6E6E6E"
  )) +
  ggplot2::scale_shape_manual(values = c(`TRUE` = 18, `FALSE` = 15), guide = "none") +
  ggplot2::labs(
    x = "Hazard ratio, log scale",
    y = NULL,
    color = NULL,
    caption = "Treatment-policy analyses use post-initiation follow-up without artificial treatment-change censoring; per-protocol analyses censor cross-class treatment changes; the landmark analysis conditions on being event-free and observed at 30 days."
  ) +
  ggplot2::theme_classic(base_size = 10) +
  ggplot2::theme(
    legend.position = "top",
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold"),
    axis.text.y = ggplot2::element_text(size = 8),
    plot.caption = ggplot2::element_text(hjust = 0, size = 8)
  )

ggplot2::ggsave(FIG_OUT, p, width = 10, height = 7, dpi = 200)
message("cohort: GLP-1RA=183 / SGLT2i=1091")
message("Output: ", FIG_OUT)
