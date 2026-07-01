# T1 balance over time after IPTW x IPCW.
#
# Inputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_cea_cost_panel.csv
# Output:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/t1_balance_over_time_12m.png

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tidyr", "ggplot2")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
INPUT_DIR <- file.path(PIPELINE_DIR, "input")
FIGURE_DIR <- file.path(PIPELINE_DIR, "outputs", "figures")
FIG_OUT <- file.path(FIGURE_DIR, "t1_balance_over_time_12m.png")
COST_PANEL_IN <- file.path(INPUT_DIR, "t1_cea_cost_panel.csv")

Sys.setenv(T1_INITIATOR_AUTORUN = "0")
source(file.path(PIPELINE_DIR, "25_t1_initiator_iptw_ipcw.R"))
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

key_covariates <- c("age_at_t0", "mii_score", "cmb_hypertension", "cmb_cad", "med_statin_prior", "med_antiplatelet_prior")

weighted_abs_smd <- function(df, var, weight_col = NULL) {
  w <- if (is.null(weight_col)) rep(1, nrow(df)) else df[[weight_col]]
  abs(compute_smd(df[[var]], df$exposure, w))
}

main <- function() {
  patient <- read_main_input() %>%
    build_patient_level() %>%
    dplyr::filter(initiator_class %in% c("GLP1RA", "SGLT2I"))
  n_glp <- sum(patient$exposure == 1L)
  n_sglt <- sum(patient$exposure == 0L)
  if (n_glp != 183L || n_sglt != 1091L) {
    stop("Unexpected counts: GLP-1RA=", n_glp, " / SGLT2i=", n_sglt)
  }

  iptw <- fit_iptw(patient)
  patient$iptw_raw <- iptw$raw

  if (!file.exists(COST_PANEL_IN)) stop("Missing cost panel: ", COST_PANEL_IN)
  panel <- utils::read.csv(COST_PANEL_IN, stringsAsFactors = FALSE, check.names = FALSE) %>%
    dplyr::mutate(
      pid = as.character(pid),
      quarter = suppressWarnings(as.integer(quarter)),
      censored_interval = suppressWarnings(as.numeric(censored_interval))
    ) %>%
    dplyr::filter(quarter %in% 1:4) %>%
    dplyr::inner_join(
      patient %>% dplyr::select(pid, exposure, iptw_raw, dplyr::all_of(key_covariates), dplyr::all_of(censor_covariates())),
      by = "pid"
    ) %>%
    dplyr::mutate(exposure_f = factor(exposure, levels = c(0, 1), labels = c("SGLT2I", "GLP1RA")))

  panel <- fit_ipcw(panel) %>%
    dplyr::mutate(composite_raw = iptw_raw * ipcw_for_cox)
  cw <- trim_weights(panel$composite_raw)
  panel <- panel %>% dplyr::mutate(composite_trimmed = cw$weights)

  plot_dat <- lapply(key_covariates, function(v) {
    panel %>%
      dplyr::group_by(quarter) %>%
      dplyr::group_modify(
        ~tibble::tibble(
          Unweighted = weighted_abs_smd(.x, v),
          `IPTW x IPCW weighted` = weighted_abs_smd(.x, v, "composite_trimmed")
        )
      ) %>%
      dplyr::ungroup() %>%
      tidyr::pivot_longer(c("Unweighted", "IPTW x IPCW weighted"), names_to = "panel", values_to = "abs_smd") %>%
      dplyr::mutate(covariate = v)
  }) %>%
    dplyr::bind_rows() %>%
    dplyr::mutate(
      panel = factor(panel, levels = c("Unweighted", "IPTW x IPCW weighted")),
      quarter_label = factor(quarter, levels = 1:4, labels = c("0-3", "3-6", "6-9", "9-12"))
    )

  p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = quarter_label, y = abs_smd, color = covariate, group = covariate)) +
    ggplot2::geom_hline(yintercept = 0.10, linetype = "dashed", color = "grey35") +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(size = 1.7) +
    ggplot2::facet_wrap(~ panel, ncol = 1) +
    ggplot2::labs(x = "Quarter, months since t0", y = "|Standardized mean difference|", color = NULL) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(
      legend.position = "bottom",
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold")
    )
  ggplot2::ggsave(FIG_OUT, p, width = 8, height = 6, dpi = 200)
  message("cohort: GLP-1RA=", n_glp, " / SGLT2i=", n_sglt)
  message("Output: ", FIG_OUT)
}

main()
