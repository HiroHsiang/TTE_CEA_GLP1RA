# T1 high-dimensional PS IPTW sensitivity analysis
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_main_analysis_input.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_hdps_candidates_long.csv
#     OR analysis/07_t1_glp1ra_vs_sglt2i/input/t1_hdps_matrix.csv
# Output:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_results_12m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_results_24m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_balance_12m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_balance_24m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_selected_vars.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_weight_summary.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/t1_loveplot_hdps_iptw_12m.png
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/t1_loveplot_hdps_iptw_24m.png
# Notes:
#   This is the hdPS IPTW version of the PSM sensitivity analysis.
#   It uses the same empirical hdPS candidate CSV as 19_t1_hdpsm.R,
#   excludes mii_score from the hdPS route, and reports 12/24-month Cox HRs
#   with robust variance. HR < 1 favors GLP-1RA versus SGLT2i.

Sys.setenv(T1_HDPSM_AUTORUN = "0")
source("analysis/07_t1_glp1ra_vs_sglt2i/35_t1_hdpsm.R")

# Override love-plot title: script 19's version says "hdPSM"; IPTW version should say "hdPS IPTW"
make_love_plot <- function(balance_df, outpath) {
  plot_df <- dplyr::bind_rows(
    balance_df %>%
      dplyr::transmute(covariate, stage = "Before weighting", abs_smd = abs(smd_before)),
    balance_df %>%
      dplyr::transmute(covariate, stage = "After hdPS IPTW", abs_smd = abs(smd_after))
  ) %>%
    dplyr::arrange(abs_smd) %>%
    dplyr::mutate(covariate = factor(covariate, levels = unique(covariate)))

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = abs_smd, y = covariate, color = stage, shape = stage)) +
    ggplot2::geom_vline(xintercept = 0.10, linetype = "dashed", color = "grey50") +
    ggplot2::geom_point(size = 2.2, alpha = 0.9) +
    ggplot2::scale_color_manual(
      values = c("Before weighting" = "#AAAAAA", "After hdPS IPTW" = "#1B6CA8")
    ) +
    ggplot2::labs(
      title = "hdPS IPTW Balance:",
      x = "Absolute Standardized Mean Difference",
      y = NULL, color = NULL, shape = NULL
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      text = ggplot2::element_text(family = "sans"),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top"
    )

  height <- max(5.5, 0.14 * length(unique(plot_df$covariate)) + 1.8)
  ggplot2::ggsave(outpath, p, width = 7.09, height = height, units = "in", dpi = 300, bg = "white")
}

TRIM_PROBS <- as.numeric(strsplit(Sys.getenv("T1_HDPS_IPTW_TRIM_PROBS", "0.01,0.99"), ",")[[1]])
if (length(TRIM_PROBS) != 2L || any(is.na(TRIM_PROBS)) || TRIM_PROBS[1] >= TRIM_PROBS[2]) {
  stop("T1_HDPS_IPTW_TRIM_PROBS must contain two increasing probabilities, e.g. 0.01,0.99")
}

trim_weights <- function(w, probs = TRIM_PROBS) {
  qs <- stats::quantile(w, probs = probs, na.rm = TRUE, names = FALSE)
  list(
    weights = pmin(pmax(w, qs[1]), qs[2]),
    trim_lo = qs[1],
    trim_hi = qs[2]
  )
}

weighted_mean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w)
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

weighted_var <- function(x, w) {
  ok <- !is.na(x) & !is.na(w)
  if (sum(ok) <= 1L) return(NA_real_)
  m <- weighted_mean(x[ok], w[ok])
  sum(w[ok] * (x[ok] - m)^2) / sum(w[ok])
}

compute_smd_w <- function(x, exposure, w = NULL) {
  if (is.null(w)) w <- rep(1, length(x))
  x1 <- x[exposure == 1L]
  x0 <- x[exposure == 0L]
  w1 <- w[exposure == 1L]
  w0 <- w[exposure == 0L]
  m1 <- weighted_mean(x1, w1)
  m0 <- weighted_mean(x0, w0)
  v1 <- weighted_var(x1, w1)
  v0 <- weighted_var(x0, w0)
  sd_pool <- sqrt((v1 + v0) / 2)
  if (is.na(sd_pool) || sd_pool == 0) return(0)
  (m1 - m0) / sd_pool
}

balance_table_iptw <- function(data, vars, weight_col = "iptw_hdps") {
  mm <- build_covariate_matrix(data, vars)
  tibble::tibble(
    covariate = colnames(mm),
    smd_before = vapply(seq_len(ncol(mm)), function(j) {
      compute_smd_w(mm[, j], data$exposure)
    }, numeric(1)),
    smd_after = vapply(seq_len(ncol(mm)), function(j) {
      compute_smd_w(mm[, j], data$exposure, data[[weight_col]])
    }, numeric(1))
  ) %>%
    dplyr::mutate(
      abs_smd_before = abs(smd_before),
      abs_smd_after = abs(smd_after)
    ) %>%
    dplyr::arrange(dplyr::desc(abs_smd_after))
}

ess <- function(w) {
  w <- w[!is.na(w) & w > 0]
  if (length(w) == 0L) return(NA_real_)
  sum(w)^2 / sum(w^2)
}

weight_summary <- function(dat, trim_info, n_hdps_added) {
  tibble::tibble(
    n = nrow(dat),
    n_glp1ra = sum(dat$exposure == 1L, na.rm = TRUE),
    n_sglt2i = sum(dat$exposure == 0L, na.rm = TRUE),
    n_hdps_vars_added = n_hdps_added,
    trim_lo = trim_info$trim_lo,
    trim_hi = trim_info$trim_hi,
    mean_weight = mean(dat$iptw_hdps, na.rm = TRUE),
    median_weight = stats::median(dat$iptw_hdps, na.rm = TRUE),
    p95_weight = unname(stats::quantile(dat$iptw_hdps, 0.95, na.rm = TRUE)),
    p99_weight = unname(stats::quantile(dat$iptw_hdps, 0.99, na.rm = TRUE)),
    max_weight = max(dat$iptw_hdps, na.rm = TRUE),
    ess_overall = ess(dat$iptw_hdps),
    ess_glp1ra = ess(dat$iptw_hdps[dat$exposure == 1L]),
    ess_sglt2i = ess(dat$iptw_hdps[dat$exposure == 0L])
  )
}

fit_one_outcome_iptw <- function(dat, outcome_name, outcome_day_var, horizon, n_hdps_added) {
  d <- build_outcome_dataset(dat, outcome_day_var, horizon$days) %>%
    dplyr::mutate(iptw_hdps = dat$iptw_hdps)
  events_glp1ra <- sum(d$event[d$exposure == 1L], na.rm = TRUE)
  events_sglt2i <- sum(d$event[d$exposure == 0L], na.rm = TRUE)
  total_events <- events_glp1ra + events_sglt2i

  empty_row <- function(note) {
    tibble::tibble(
      horizon = horizon$label,
      outcome = outcome_name,
      n = nrow(d),
      n_glp1ra = sum(d$exposure == 1L, na.rm = TRUE),
      n_sglt2i = sum(d$exposure == 0L, na.rm = TRUE),
      events_glp1ra = events_glp1ra,
      events_sglt2i = events_sglt2i,
      hr = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_,
      p_value = NA_real_,
      note = note,
      n_hdps_vars_added = n_hdps_added
    )
  }

  if (total_events < 5L) return(empty_row("too_few_events"))

  fit <- tryCatch(
    survival::coxph(
      survival::Surv(time, event) ~ exposure,
      data = d,
      weights = iptw_hdps,
      robust = TRUE
    ),
    error = function(e) e
  )
  if (inherits(fit, "error")) return(empty_row(paste0("cox_error: ", conditionMessage(fit))))

  fit_sum <- summary(fit)
  coef_tab <- fit_sum$coefficients
  ci_tab <- fit_sum$conf.int

  tibble::tibble(
    horizon = horizon$label,
    outcome = outcome_name,
    n = nrow(d),
    n_glp1ra = sum(d$exposure == 1L, na.rm = TRUE),
    n_sglt2i = sum(d$exposure == 0L, na.rm = TRUE),
    events_glp1ra = events_glp1ra,
    events_sglt2i = events_sglt2i,
    hr = unname(ci_tab["exposure", "exp(coef)"]),
    ci_low = unname(ci_tab["exposure", "lower .95"]),
    ci_high = unname(ci_tab["exposure", "upper .95"]),
    p_value = unname(coef_tab["exposure", "Pr(>|z|)"]),
    note = NA_character_,
    n_hdps_vars_added = n_hdps_added
  )
}

result_outfile_iptw <- function(horizon_label) {
  file.path(TABLE_DIR, paste0("t1_hdps_iptw_results_", horizon_label, ".csv"))
}

balance_outfile_iptw <- function(horizon_label) {
  file.path(TABLE_DIR, paste0("t1_hdps_iptw_balance_", horizon_label, ".csv"))
}

loveplot_outfile_iptw <- function(horizon_label) {
  file.path(FIGURE_DIR, paste0("t1_loveplot_hdps_iptw_", horizon_label, ".png"))
}

main <- function() {
  message("Reading T1 main-analysis input from CSV ...")
  dat <- read_main_input()
  message(
    "  rows = ", nrow(dat),
    " | clones = ", dplyr::n_distinct(dat$clone_id),
    " | patients = ", dplyr::n_distinct(dat$pid)
  )

  df <- build_patient_level(dat)
  message(
    "Collapsed to patient level ... ",
    "n = ", nrow(df),
    " | GLP1RA = ", sum(df$exposure == 1L, na.rm = TRUE),
    " | SGLT2I = ", sum(df$exposure == 0L, na.rm = TRUE)
  )

  message("Reading hdPS empirical candidate input ...")
  hdps_matrix <- read_hdps_matrix()
  df_hdps <- df %>% dplyr::left_join(hdps_matrix, by = "pid")

  hdps_cols <- setdiff(names(hdps_matrix), "pid")
  df_hdps <- df_hdps %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(hdps_cols), ~ dplyr::coalesce(., 0L)))

  candidate_scores <- rank_hdps_candidates(df_hdps, hdps_cols)
  if (nrow(candidate_scores) == 0L) {
    stop("No empirical hdPS candidates passed the minimum frequency screen.")
  }

  selected_hdps_vars <- candidate_scores %>%
    dplyr::slice_head(n = MAX_HDPS_ADDED) %>%
    dplyr::pull(var)
  n_hdps_added <- length(selected_hdps_vars)
  selected_outfile <- file.path(TABLE_DIR, "t1_hdps_iptw_selected_vars.csv")
  write_utf8_csv(candidate_scores %>% dplyr::mutate(selected = var %in% selected_hdps_vars), selected_outfile)
  message("  Selected ", n_hdps_added, " empirical hdPS variables.")

  selected_vars <- c(hdps_base_covariates(), selected_hdps_vars)
  missing_covariates <- setdiff(selected_vars, names(df_hdps))
  if (length(missing_covariates) > 0L) {
    stop("Missing hdPS model variables: ", paste(missing_covariates, collapse = ", "))
  }

  message("Fitting high-dimensional propensity score model ...")
  ps_formula <- stats::as.formula(paste("exposure ~", paste(selected_vars, collapse = " + ")))
  ps_fit <- stats::glm(ps_formula, data = df_hdps, family = stats::binomial(), control = list(maxit = 50))
  df_hdps$ps <- pmin(pmax(stats::predict(ps_fit, type = "response"), 0.01), 0.99)

  p_glp1ra <- mean(df_hdps$exposure == 1L, na.rm = TRUE)
  raw_iptw <- ifelse(
    df_hdps$exposure == 1L,
    p_glp1ra / df_hdps$ps,
    (1 - p_glp1ra) / (1 - df_hdps$ps)
  )
  trim_info <- trim_weights(raw_iptw)
  df_hdps$iptw_hdps <- trim_info$weights
  message(
    "  Stabilized hdPS IPTW trim bounds = ",
    signif(trim_info$trim_lo, 4), " / ", signif(trim_info$trim_hi, 4)
  )

  weight_file <- file.path(TABLE_DIR, "t1_hdps_iptw_weight_summary.csv")
  write_utf8_csv(weight_summary(df_hdps, trim_info, n_hdps_added), weight_file)

  balance_base <- balance_table_iptw(df_hdps, selected_vars, "iptw_hdps") %>%
    dplyr::mutate(is_hdps_empirical = covariate %in% selected_hdps_vars)
  n_imbalanced <- sum(balance_base$abs_smd_after > 0.10, na.rm = TRUE)
  message("  Covariates |SMD| > 0.10 after hdPS IPTW: ", n_imbalanced)

  outcomes <- list(
    c("Recurrent ischemic stroke", "event_stroke_recur_day"),
    c("MACE-H composite", "event_maceh_day"),
    c("Any stroke", "event_stroke_any_day"),
    c("Acute MI", "event_mi_day"),
    c("HHF", "event_hhf_day"),
    c("Hemorrhagic stroke", "event_hemorrhagic_stroke_day")
  )

  all_results <- list()
  for (horizon in HORIZONS) {
    message("Fitting hdPS IPTW outcome models for horizon ", horizon$label, " (", horizon$days, " days) ...")
    results <- dplyr::bind_rows(lapply(
      outcomes,
      function(x) fit_one_outcome_iptw(df_hdps, x[[1]], x[[2]], horizon, n_hdps_added)
    ))
    balance <- balance_base %>% dplyr::mutate(horizon = horizon$label, .before = 1)

    res_file <- result_outfile_iptw(horizon$label)
    bal_file <- balance_outfile_iptw(horizon$label)
    fig_file <- loveplot_outfile_iptw(horizon$label)

    write_utf8_csv(results, res_file)
    write_utf8_csv(balance, bal_file)
    make_love_plot(balance, fig_file)

    all_results[[horizon$label]] <- results
    message("Outputs written for ", horizon$label, ":")
    message("  ", res_file)
    message("  ", bal_file)
    message("  ", fig_file)
  }

  message("Selected hdPS variables written:")
  message("  ", selected_outfile)
  message("Weight summary written:")
  message("  ", weight_file)
  print(dplyr::bind_rows(all_results))
}

if (!identical(Sys.getenv("T1_HDPS_IPTW_AUTORUN", "1"), "0")) {
  main()
}

