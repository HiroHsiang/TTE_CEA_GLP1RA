# T1 hdPS IPTW x IPCW event-HR sensitivity analysis
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_main_analysis_input.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_hdps_candidates_long.csv
#     OR analysis/07_t1_glp1ra_vs_sglt2i/input/t1_hdps_matrix.csv
# Output:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_ipcw_results_12m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_ipcw_results_24m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_ipcw_balance_12m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_ipcw_balance_24m.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_ipcw_weight_summary.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_hdps_iptw_ipcw_selected_vars.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/t1_loveplot_hdps_iptw_ipcw_12m.png
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/t1_loveplot_hdps_iptw_ipcw_24m.png
# Notes:
#   Sensitivity analysis only. It combines raw stabilized hdPS IPTW
#   with raw interval IPCW, then applies a single 1%/99% truncation to the
#   composite weight, mirroring the CEA-aligned IPTW x IPCW event-HR style.
#   The IPCW denominator is deliberately fit with a parsimonious clinical
#   baseline covariate set rather than empirical hdPS code indicators to avoid
#   unstable high-dimensional censoring models.

Sys.setenv(T1_HDPS_IPTW_AUTORUN = "0", T1_HDPSM_AUTORUN = "0")
source("analysis/07_t1_glp1ra_vs_sglt2i/36_t1_hdps_iptw.R")

safe_formula <- function(data, lhs, vars) {
  keep <- vars[vapply(vars, function(v) {
    vals <- data[[v]]
    vals <- vals[!is.na(vals)]
    length(unique(vals)) > 1L
  }, logical(1))]
  rhs <- if (length(keep) == 0L) "1" else paste(keep, collapse = " + ")
  stats::as.formula(paste(lhs, "~", rhs))
}

fit_weighted_glm <- function(formula, data) {
  response_var <- all.vars(formula)[1]
  dat <- data %>% dplyr::filter(!is.na(.data[[response_var]]))
  if (nrow(dat) == 0L || length(unique(dat[[response_var]])) < 2L) {
    value <- if (nrow(dat) == 0L) 0 else unique(dat[[response_var]])[1]
    return(structure(list(kind = "constant", value = value), class = "constant_glm"))
  }
  stats::glm(formula, data = dat, family = stats::quasibinomial())
}

predict_prob <- function(fit, newdata) {
  if (inherits(fit, "constant_glm")) return(rep(fit$value, nrow(newdata)))
  p <- stats::predict(fit, newdata = newdata, type = "response")
  pmin(pmax(p, 1e-6), 1 - 1e-6)
}

build_interval_panel <- function(dat, outcome_name, outcome_day_var, horizon) {
  cap_day <- horizon$days
  quarter_cuts <- round(seq(0, cap_day, length.out = if (cap_day <= 365L) 5L else 9L))
  intervals <- tibble::tibble(
    quarter = seq_len(length(quarter_cuts) - 1L),
    tstart = quarter_cuts[-length(quarter_cuts)],
    planned_tstop = quarter_cuts[-1L]
  )

  out_day <- dat[[outcome_day_var]]
  base <- dat %>%
    dplyr::mutate(
      outcome = outcome_name,
      horizon = horizon$label,
      outcome_day = out_day,
      event_observed = as.integer(!is.na(outcome_day) & outcome_day <= follow_end_day & outcome_day <= cap_day),
      raw_time = dplyr::if_else(event_observed == 1L, pmin(outcome_day, follow_end_day), follow_end_day),
      obs_time = pmin(raw_time, cap_day),
      censored_by_followup = as.integer(event_observed == 0L & follow_end_day < cap_day)
    )

  panel <- merge(base, intervals, by = NULL)
  panel %>%
    dplyr::filter(tstart < obs_time, tstart < cap_day) %>%
    dplyr::mutate(
      tstop = pmin(planned_tstop, obs_time, cap_day),
      event_interval = as.integer(event_observed == 1L & outcome_day > tstart & outcome_day <= tstop),
      censored_interval = as.integer(censored_by_followup == 1L & obs_time > tstart & obs_time <= tstop),
      quarter_f = factor(quarter)
    ) %>%
    dplyr::filter(tstop > tstart)
}

fit_ipcw <- function(panel, censor_vars) {
  num_formula <- safe_formula(panel, "censored_interval", c("exposure", "quarter_f"))
  den_formula <- safe_formula(panel, "censored_interval", c("exposure", "quarter_f", censor_vars))
  fit_num <- fit_weighted_glm(num_formula, panel)
  fit_den <- fit_weighted_glm(den_formula, panel)

  panel %>%
    dplyr::mutate(
      p_num_censor = predict_prob(fit_num, panel),
      p_den_censor = predict_prob(fit_den, panel),
      ipcw_period = (1 - p_num_censor) / pmax(1 - p_den_censor, 1e-6)
    ) %>%
    dplyr::arrange(pid, quarter) %>%
    dplyr::group_by(pid) %>%
    dplyr::mutate(
      ipcw_prev = dplyr::lag(cumprod(ipcw_period), default = 1),
      ipcw_cum = cumprod(ipcw_period),
      ipcw_for_cox = dplyr::if_else(censored_interval == 1L, ipcw_prev, ipcw_cum)
    ) %>%
    dplyr::ungroup()
}

fit_one_outcome_ipcw <- function(dat, outcome_name, outcome_day_var, horizon, censor_vars, n_hdps_added) {
  panel <- build_interval_panel(dat, outcome_name, outcome_day_var, horizon)
  panel <- fit_ipcw(panel, censor_vars)
  panel <- panel %>%
    dplyr::mutate(composite_raw = iptw_hdps_raw * ipcw_for_cox)
  cw <- trim_weights(panel$composite_raw)
  panel <- panel %>%
    dplyr::mutate(
      composite_weight = cw$weights,
      composite_trim_lo = cw$trim_lo,
      composite_trim_hi = cw$trim_hi
    )

  events_glp1ra <- sum(panel$event_interval[panel$exposure == 1L], na.rm = TRUE)
  events_sglt2i <- sum(panel$event_interval[panel$exposure == 0L], na.rm = TRUE)
  total_events <- events_glp1ra + events_sglt2i

  empty_row <- function(note) {
    tibble::tibble(
      horizon = horizon$label,
      outcome = outcome_name,
      n = dplyr::n_distinct(panel$pid),
      n_glp1ra = dplyr::n_distinct(panel$pid[panel$exposure == 1L]),
      n_sglt2i = dplyr::n_distinct(panel$pid[panel$exposure == 0L]),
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
  if (total_events < 5L) {
    return(list(result = empty_row("too_few_events"), panel = panel))
  }

  fit <- tryCatch(
    survival::coxph(
      survival::Surv(tstart, tstop, event_interval) ~ exposure + cluster(pid),
      data = panel,
      weights = composite_weight,
      ties = "efron"
    ),
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    return(list(result = empty_row(paste0("cox_error: ", conditionMessage(fit))), panel = panel))
  }

  s <- summary(fit)
  result <- tibble::tibble(
    horizon = horizon$label,
    outcome = outcome_name,
    n = dplyr::n_distinct(panel$pid),
    n_glp1ra = dplyr::n_distinct(panel$pid[panel$exposure == 1L]),
    n_sglt2i = dplyr::n_distinct(panel$pid[panel$exposure == 0L]),
    events_glp1ra = events_glp1ra,
    events_sglt2i = events_sglt2i,
    hr = unname(s$conf.int["exposure", "exp(coef)"]),
    ci_low = unname(s$conf.int["exposure", "lower .95"]),
    ci_high = unname(s$conf.int["exposure", "upper .95"]),
    p_value = unname(s$coefficients["exposure", "Pr(>|z|)"]),
    note = NA_character_,
    n_hdps_vars_added = n_hdps_added
  )
  list(result = result, panel = panel)
}

summarise_composite_weights <- function(panels, n_hdps_added) {
  dplyr::bind_rows(panels) %>%
    dplyr::group_by(horizon, outcome) %>%
    dplyr::summarise(
      n_rows = dplyr::n(),
      n_patients = dplyr::n_distinct(pid),
      n_hdps_vars_added = n_hdps_added,
      iptw_raw_mean = mean(iptw_hdps_raw, na.rm = TRUE),
      ipcw_mean = mean(ipcw_for_cox, na.rm = TRUE),
      composite_raw_mean = mean(composite_raw, na.rm = TRUE),
      composite_raw_p99 = unname(stats::quantile(composite_raw, 0.99, na.rm = TRUE)),
      composite_raw_max = max(composite_raw, na.rm = TRUE),
      composite_trim_lo = dplyr::first(composite_trim_lo),
      composite_trim_hi = dplyr::first(composite_trim_hi),
      composite_weight_mean = mean(composite_weight, na.rm = TRUE),
      composite_weight_p99 = unname(stats::quantile(composite_weight, 0.99, na.rm = TRUE)),
      composite_weight_max = max(composite_weight, na.rm = TRUE),
      composite_ess_rows = ess(composite_weight),
      .groups = "drop"
    )
}

result_outfile_ipcw <- function(horizon_label) {
  file.path(TABLE_DIR, paste0("t1_hdps_iptw_ipcw_results_", horizon_label, ".csv"))
}

balance_outfile_ipcw <- function(horizon_label) {
  file.path(TABLE_DIR, paste0("t1_hdps_iptw_ipcw_balance_", horizon_label, ".csv"))
}

loveplot_outfile_ipcw <- function(horizon_label) {
  file.path(FIGURE_DIR, paste0("t1_loveplot_hdps_iptw_ipcw_", horizon_label, ".png"))
}

main <- function() {
  message("Reading T1 main-analysis input from CSV ...")
  dat <- read_main_input()
  df <- build_patient_level(dat)
  message(
    "Patient-level cohort: n = ", nrow(df),
    " | GLP1RA = ", sum(df$exposure == 1L, na.rm = TRUE),
    " | SGLT2I = ", sum(df$exposure == 0L, na.rm = TRUE)
  )

  hdps_matrix <- read_hdps_matrix()
  df_hdps <- df %>% dplyr::left_join(hdps_matrix, by = "pid")
  hdps_cols <- setdiff(names(hdps_matrix), "pid")
  df_hdps <- df_hdps %>%
    dplyr::mutate(dplyr::across(dplyr::all_of(hdps_cols), ~ dplyr::coalesce(., 0L)))

  candidate_scores <- rank_hdps_candidates(df_hdps, hdps_cols)
  if (nrow(candidate_scores) == 0L) stop("No empirical hdPS candidates passed the minimum frequency screen.")
  selected_hdps_vars <- candidate_scores %>% dplyr::slice_head(n = MAX_HDPS_ADDED) %>% dplyr::pull(var)
  n_hdps_added <- length(selected_hdps_vars)
  selected_vars <- c(hdps_base_covariates(), selected_hdps_vars)
  censor_vars <- baseline_covariates()
  selected_outfile <- file.path(TABLE_DIR, "t1_hdps_iptw_ipcw_selected_vars.csv")
  write_utf8_csv(candidate_scores %>% dplyr::mutate(selected = var %in% selected_hdps_vars), selected_outfile)

  message("Fitting high-dimensional propensity score model ...")
  ps_formula <- stats::as.formula(paste("exposure ~", paste(selected_vars, collapse = " + ")))
  ps_fit <- stats::glm(ps_formula, data = df_hdps, family = stats::binomial(), control = list(maxit = 50))
  df_hdps$ps <- pmin(pmax(stats::predict(ps_fit, type = "response"), 0.01), 0.99)
  p_glp1ra <- mean(df_hdps$exposure == 1L, na.rm = TRUE)
  df_hdps$iptw_hdps_raw <- ifelse(
    df_hdps$exposure == 1L,
    p_glp1ra / df_hdps$ps,
    (1 - p_glp1ra) / (1 - df_hdps$ps)
  )

  outcomes <- list(
    c("Recurrent ischemic stroke", "event_stroke_recur_day"),
    c("MACE-H composite", "event_maceh_day"),
    c("Any stroke", "event_stroke_any_day"),
    c("Acute MI", "event_mi_day"),
    c("HHF", "event_hhf_day"),
    c("Hemorrhagic stroke", "event_hemorrhagic_stroke_day")
  )

  all_results <- list()
  all_panels <- list()
  for (horizon in HORIZONS) {
    message("Fitting hdPS IPTW x IPCW outcome models for ", horizon$label, " ...")
    fits <- lapply(outcomes, function(x) {
      fit_one_outcome_ipcw(df_hdps, x[[1]], x[[2]], horizon, censor_vars, n_hdps_added)
    })
    results <- dplyr::bind_rows(lapply(fits, `[[`, "result"))
    panels <- lapply(fits, `[[`, "panel")
    names(panels) <- vapply(outcomes, `[[`, character(1), 1)
    all_panels <- c(all_panels, panels)

    # Report baseline hdPS IPTW balance for interpretability; IPCW is outcome/time dependent.
    panel_for_balance <- panels[[1]]
    balance <- balance_table_iptw(
      panel_for_balance %>% dplyr::distinct(pid, .keep_all = TRUE) %>% dplyr::mutate(iptw_hdps = iptw_hdps_raw),
      selected_vars,
      "iptw_hdps"
    ) %>%
      dplyr::mutate(
        horizon = horizon$label,
        is_hdps_empirical = covariate %in% selected_hdps_vars,
        .before = 1
      )

    write_utf8_csv(results, result_outfile_ipcw(horizon$label))
    write_utf8_csv(balance, balance_outfile_ipcw(horizon$label))
    make_love_plot(balance, loveplot_outfile_ipcw(horizon$label))
    all_results[[horizon$label]] <- results
  }

  weight_file <- file.path(TABLE_DIR, "t1_hdps_iptw_ipcw_weight_summary.csv")
  write_utf8_csv(summarise_composite_weights(all_panels, n_hdps_added), weight_file)
  message("Outputs written. Selected variables: ", selected_outfile)
  message("Weight summary: ", weight_file)
  print(dplyr::bind_rows(all_results))
}

main()

