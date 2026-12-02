# T1 propensity score overlap plot.
#
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
# Output:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/t1_ps_overlap.png

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "ggplot2", "WeightIt")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
FIGURE_DIR <- file.path(PIPELINE_DIR, "outputs", "figures")
FIG_OUT <- file.path(FIGURE_DIR, "t1_ps_overlap.png")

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

  ps_formula <- stats::as.formula(paste("exposure ~", paste(baseline_covariates(), collapse = " + ")))
  wobj <- WeightIt::weightit(ps_formula, data = dat, method = "ps", estimand = "ATE", stabilize = TRUE)
  dat$ps <- wobj$ps
  plot_dat <- dat %>%
    dplyr::mutate(arm = ifelse(exposure == 1L, "GLP-1RA", "SGLT2i"))
  den_glp <- stats::density(plot_dat$ps[plot_dat$exposure == 1L], from = 0, to = 1, na.rm = TRUE)
  den_sglt <- stats::density(plot_dat$ps[plot_dat$exposure == 0L], from = 0, to = 1, na.rm = TRUE)
  den_dat <- dplyr::bind_rows(
    data.frame(ps = den_glp$x, density = den_glp$y, arm = "GLP-1RA"),
    data.frame(ps = den_sglt$x, density = -den_sglt$y, arm = "SGLT2i")
  )

  y_max <- max(abs(den_dat$density), na.rm = TRUE)
  p <- ggplot2::ggplot(den_dat, ggplot2::aes(x = ps, y = density, color = arm, fill = arm)) +
    ggplot2::geom_area(alpha = 0.20, linewidth = 0) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::geom_hline(yintercept = 0, color = "grey35", linewidth = 0.3) +
    ggplot2::annotate("text", x = 0.98, y = y_max * 0.82, hjust = 1, label = paste0("GLP-1RA n=", n_glp), color = "#1F77B4", size = 3.5) +
    ggplot2::annotate("text", x = 0.98, y = -y_max * 0.82, hjust = 1, label = paste0("SGLT2i n=", n_sglt), color = "#D62728", size = 3.5) +
    ggplot2::scale_color_manual(values = c("GLP-1RA" = "#1F77B4", "SGLT2i" = "#D62728")) +
    ggplot2::scale_fill_manual(values = c("GLP-1RA" = "#1F77B4", "SGLT2i" = "#D62728")) +
    ggplot2::scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    ggplot2::labs(x = "Propensity score", y = "Density", color = NULL, fill = NULL) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = "top")
  ggplot2::ggsave(FIG_OUT, p, width = 8, height = 5, dpi = 200)
  message("cohort: GLP-1RA=", n_glp, " / SGLT2i=", n_sglt)
  message("Output: ", FIG_OUT)
}

main()
