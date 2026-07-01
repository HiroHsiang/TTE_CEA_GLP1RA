# T1 weighted Kaplan-Meier cumulative incidence curves.
#
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
#
# Upstream:
#   03_create_t1_same_cohort_analysis_input.sql
#   25_t1_initiator_iptw_ipcw.R
#
# Outputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_weighted_km_curve.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/figure2_weighted_km.png
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/figures/figure2_weighted_km.pdf
#
# Purpose:
#   Figure 2 data and plots for the new primary initiator analysis.
#   Weighting follows script 25: stabilized IPTW, 3-month interval IPCW, raw
#   composite IPTW x IPCW, and 1%/99% composite truncation. No bootstrap is run.

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tidyr", "survival", "WeightIt", "tibble")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

HAS_GGPLOT2 <- requireNamespace("ggplot2", quietly = TRUE)
if (!HAS_GGPLOT2) {
  message("Package ggplot2 is not available; curve CSV will be written without figures.")
}

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
INPUT_MAIN <- file.path(PIPELINE_DIR, "input", "t1_same_cohort_main_analysis_input.csv")
TABLE_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")
FIGURE_DIR <- file.path(PIPELINE_DIR, "outputs", "figures")
CURVE_OUTFILE <- file.path(TABLE_DIR, "t1_weighted_km_curve.csv")
PNG_OUTFILE <- file.path(FIGURE_DIR, "figure2_weighted_km.png")
PDF_OUTFILE <- file.path(FIGURE_DIR, "figure2_weighted_km.pdf")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

TRIM_PROBS <- c(0.01, 0.99)
HORIZON_DAYS <- 730L
HORIZON_MONTHS <- 24L
HORIZON_QUARTERS <- 8L

expected_header <- c(
  "clone_id", "pid", "strategy", "assign", "boot_freq", "interval",
  "interval_start_day", "interval_end_day", "grace_interval",
  "interval_end_capped_day", "in_grace", "deviation_day",
  "deviation_within_follow", "glp1ra_in_window", "sglt2i_in_window",
  "actual_drug", "follow_end_day", "follow_end_excl", "event_maceh_day",
  "event_stroke_recur_day", "event_stroke_any_day", "event_mi_day",
  "event_hhf_day", "event_hemorrhagic_stroke_day", "age_at_t0", "sex",
  "female", "insurance_type", "index_hospital_level", "mii_score",
  "t2dm_dur_yr", "discharge_to_t0_days", "cmb_hf", "cmb_cad",
  "cmb_hypertension", "cmb_pad", "cmb_ckd_any", "cmb_ckd_moderate",
  "cmb_ckd_severe", "cmb_dyslipidemia", "cmb_obesity",
  "cmb_diabetic_nephropathy", "cmb_diabetic_neuropathy",
  "cmb_pancreatitis_hx", "cmb_hypoglycemia_hx", "cmb_prior_stroke",
  "cmb_prior_mi", "cmb_cancer", "cmb_af_baseline", "cmb_gi_disease",
  "cmb_copd", "cmb_diabetic_retinopathy", "med_insulin_prior",
  "med_metformin_prior", "med_su_prior", "med_dpp4i_prior",
  "med_statin_prior", "med_acei_arb_prior", "med_ccb_prior",
  "med_diuretic_prior", "med_antiplatelet_prior", "med_anticoag_prior",
  "med_acarbose_prior", "med_betablocker_prior", "med_glitazone_prior",
  "med_glinide_prior", "n_hosp_prior_12m", "n_healthcare_contacts_to_date"
)

numeric_cols <- setdiff(expected_header, c(
  "clone_id", "pid", "strategy", "actual_drug", "sex", "insurance_type"
))

read_lines_with_fallback <- function(path) {
  encodings <- c("UTF-8", "GB18030", "unknown")
  for (enc in encodings) {
    out <- tryCatch(readLines(path, encoding = enc, warn = FALSE), error = function(e) NULL)
    if (!is.null(out) && length(out) > 0L) return(out)
  }
  stop("Failed to read input file: ", path)
}

read_main_input <- function(path = INPUT_MAIN) {
  if (!file.exists(path)) stop("Input CSV not found: ", path)
  lines <- read_lines_with_fallback(path)
  first_fields <- strsplit(lines[[1]], ",", fixed = TRUE)[[1]]
  has_header <- identical(gsub('^"|"$', "", first_fields), expected_header)
  tc <- textConnection(lines)
  on.exit(close(tc), add = TRUE)
  dat <- utils::read.csv(
    tc,
    header = has_header,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    colClasses = "character",
    na.strings = c("", "NA", "\\N", "NULL", "null")
  )
  if (!has_header) names(dat) <- expected_header
  missing_cols <- setdiff(expected_header, names(dat))
  if (length(missing_cols) > 0L) stop("Missing columns in input: ", paste(missing_cols, collapse = ", "))
  for (nm in intersect(numeric_cols, names(dat))) {
    dat[[nm]] <- suppressWarnings(as.numeric(dat[[nm]]))
  }
  dat %>%
    dplyr::mutate(
      pid = as.character(pid),
      clone_id = as.character(clone_id),
      actual_drug = toupper(trimws(as.character(actual_drug))),
      sex = as.character(sex),
      female = dplyr::case_when(
        sex == "女" ~ 1,
        sex == "男" ~ 0,
        TRUE ~ female
      )
    ) %>%
    dplyr::arrange(pid, clone_id, interval)
}

first_non_missing <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA)
  x[[1]]
}

baseline_covariates <- function() {
  c(
    "age_at_t0", "female", "ins_f", "hosp_f", "mii_score", "t2dm_dur_yr",
    "discharge_to_t0_days", "cmb_hf", "cmb_cad", "cmb_hypertension", "cmb_pad",
    "cmb_ckd_any", "cmb_ckd_moderate", "cmb_ckd_severe", "cmb_dyslipidemia",
    "cmb_obesity", "cmb_diabetic_nephropathy", "cmb_diabetic_neuropathy",
    "cmb_pancreatitis_hx", "cmb_hypoglycemia_hx", "cmb_prior_stroke",
    "cmb_prior_mi", "cmb_cancer", "cmb_af_baseline", "cmb_gi_disease",
    "cmb_copd", "cmb_diabetic_retinopathy", "med_insulin_prior",
    "med_metformin_prior", "med_su_prior", "med_dpp4i_prior", "med_statin_prior",
    "med_acei_arb_prior", "med_ccb_prior", "med_diuretic_prior",
    "med_antiplatelet_prior", "med_anticoag_prior", "med_acarbose_prior",
    "med_betablocker_prior", "med_glitazone_prior", "med_glinide_prior",
    "n_hosp_prior_12m"
  )
}

censor_covariates <- function() {
  baseline_covariates()
}

build_patient_level <- function(dat) {
  patient_vars <- setdiff(expected_header, c(
    "clone_id", "strategy", "assign", "boot_freq", "interval",
    "interval_start_day", "interval_end_day", "grace_interval",
    "interval_end_capped_day", "in_grace", "deviation_day",
    "deviation_within_follow", "glp1ra_in_window", "sglt2i_in_window",
    "n_healthcare_contacts_to_date"
  ))

  dat %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(
      dplyr::across(dplyr::all_of(patient_vars[patient_vars != "pid"]), first_non_missing),
      glp1ra_in_30d = as.integer(max(glp1ra_in_window, na.rm = TRUE) > 0),
      sglt2i_in_30d = as.integer(max(sglt2i_in_window, na.rm = TRUE) > 0),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      exposure = dplyr::case_when(
        actual_drug == "GLP1RA" ~ 1L,
        actual_drug == "SGLT2I" ~ 0L,
        TRUE ~ NA_integer_
      ),
      initiator_class = dplyr::case_when(
        glp1ra_in_30d == 1L & sglt2i_in_30d == 0L ~ "GLP1RA",
        glp1ra_in_30d == 0L & sglt2i_in_30d == 1L ~ "SGLT2I",
        glp1ra_in_30d == 1L & sglt2i_in_30d == 1L ~ "dual_overlap",
        TRUE ~ "neither_or_unknown"
      ),
      ins_code = as.integer(factor(dplyr::coalesce(as.character(insurance_type), "missing"))),
      hosp_code = as.integer(factor(dplyr::coalesce(as.character(index_hospital_level), "missing"))),
      ins_f = factor(paste0("ins_", ins_code)),
      hosp_f = factor(paste0("hosp_", hosp_code))
    ) %>%
    dplyr::filter(
      !is.na(exposure),
      !is.na(follow_end_day),
      follow_end_day > 0,
      initiator_class %in% c("GLP1RA", "SGLT2I")
    ) %>%
    dplyr::mutate(
      exposure = dplyr::case_when(
        initiator_class == "GLP1RA" ~ 1L,
        initiator_class == "SGLT2I" ~ 0L,
        TRUE ~ NA_integer_
      ),
      arm = factor(exposure, levels = c(0, 1), labels = c("SGLT2I", "GLP1RA"))
    )
}

fit_iptw <- function(dat) {
  ps_formula <- stats::as.formula(
    paste("exposure ~", paste(baseline_covariates(), collapse = " + "))
  )
  wobj <- WeightIt::weightit(
    formula = ps_formula,
    data = dat,
    method = "ps",
    estimand = "ATE",
    stabilize = TRUE
  )
  list(raw = wobj$weights)
}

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

trim_weights <- function(w, probs = TRIM_PROBS) {
  qs <- stats::quantile(w, probs = probs, na.rm = TRUE, names = FALSE)
  list(weights = pmin(pmax(w, qs[1]), qs[2]), trim_lo = qs[1], trim_hi = qs[2])
}

build_interval_panel <- function(dat, outcome_name, outcome_day_var, iptw) {
  cuts <- round(seq(0, HORIZON_DAYS, length.out = HORIZON_QUARTERS + 1L))
  base <- dat %>%
    dplyr::mutate(
      outcome = outcome_name,
      outcome_day = .data[[outcome_day_var]],
      event_observed = as.integer(!is.na(outcome_day) & outcome_day <= follow_end_day & outcome_day <= HORIZON_DAYS),
      raw_time = dplyr::case_when(
        event_observed == 1L ~ pmin(outcome_day, follow_end_day),
        TRUE ~ follow_end_day
      ),
      obs_time = pmin(raw_time, HORIZON_DAYS),
      admin_or_other_censor = as.integer(event_observed == 0L & obs_time < HORIZON_DAYS),
      iptw_raw = iptw$raw
    )

  q_tbl <- tibble::tibble(
    quarter = seq_len(length(cuts) - 1L),
    tstart = cuts[-length(cuts)],
    planned_tstop = cuts[-1L]
  )

  tidyr::crossing(base, q_tbl) %>%
    dplyr::filter(tstart < obs_time, tstart < HORIZON_DAYS) %>%
    dplyr::mutate(
      tstop = pmin(planned_tstop, obs_time, HORIZON_DAYS),
      event_interval = as.integer(event_observed == 1L & outcome_day > tstart & outcome_day <= tstop),
      censored_interval = as.integer(admin_or_other_censor == 1L & obs_time > tstart & obs_time <= tstop),
      horizon_days = HORIZON_DAYS,
      horizon_months = HORIZON_MONTHS
    ) %>%
    dplyr::filter(tstop > tstart)
}

fit_ipcw <- function(panel) {
  model_dat <- panel %>% dplyr::mutate(quarter_f = factor(quarter))
  num_formula <- safe_formula(model_dat, "censored_interval", c("exposure", "quarter_f"))
  den_formula <- safe_formula(model_dat, "censored_interval", c("exposure", "quarter_f", censor_covariates()))
  fit_num <- fit_weighted_glm(num_formula, model_dat)
  fit_den <- fit_weighted_glm(den_formula, model_dat)

  model_dat %>%
    dplyr::mutate(
      p_num_censor = predict_prob(fit_num, model_dat),
      p_den_censor = predict_prob(fit_den, model_dat),
      ipcw_period = (1 - p_num_censor) / pmax(1 - p_den_censor, 1e-6)
    ) %>%
    dplyr::arrange(pid, quarter) %>%
    dplyr::group_by(pid) %>%
    dplyr::mutate(
      ipcw_prev = dplyr::lag(cumprod(ipcw_period), default = 1),
      ipcw_cum = cumprod(ipcw_period),
      ipcw_for_km = dplyr::if_else(censored_interval == 1L, ipcw_prev, ipcw_cum)
    ) %>%
    dplyr::ungroup()
}

build_curve_input <- function(dat, outcome_name, outcome_day_var, iptw) {
  panel <- build_interval_panel(dat, outcome_name, outcome_day_var, iptw)
  panel <- fit_ipcw(panel) %>%
    dplyr::mutate(composite_raw = iptw_raw * ipcw_for_km)
  cw <- trim_weights(panel$composite_raw)
  panel <- panel %>%
    dplyr::mutate(
      composite_trimmed = cw$weights,
      composite_trim_lo = cw$trim_lo,
      composite_trim_hi = cw$trim_hi
    )

  panel %>%
    dplyr::arrange(pid, quarter) %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(
      outcome = dplyr::first(outcome),
      arm = dplyr::first(arm),
      exposure = dplyr::first(exposure),
      time_days = dplyr::last(obs_time),
      event = max(event_interval, na.rm = TRUE),
      weight = dplyr::last(composite_trimmed),
      composite_trim_lo = dplyr::first(composite_trim_lo),
      composite_trim_hi = dplyr::first(composite_trim_hi),
      .groups = "drop"
    )
}

survfit_to_curve <- function(curve_input) {
  fit <- survival::survfit(
    survival::Surv(time_days, event) ~ arm,
    data = curve_input,
    weights = weight,
    conf.type = "log-log"
  )
  s <- summary(fit)
  if (length(s$time) == 0L) {
    return(tibble::tibble())
  }
  arm <- sub("^arm=", "", as.character(s$strata))
  out <- tibble::tibble(
    outcome = curve_input$outcome[[1]],
    horizon_months = HORIZON_MONTHS,
    arm = arm,
    time_days = s$time,
    time_months = s$time / 30.4375,
    n_risk = s$n.risk,
    n_event = s$n.event,
    survival = s$surv,
    cumulative_incidence = 1 - s$surv,
    ci_low = 1 - s$upper,
    ci_high = 1 - s$lower,
    weight_method = "raw_stabilized_iptw_x_raw_interval_ipcw_composite_trim_1_99"
  )
  zero_rows <- curve_input %>%
    dplyr::distinct(outcome, arm) %>%
    dplyr::mutate(
      horizon_months = HORIZON_MONTHS,
      time_days = 0,
      time_months = 0,
      n_risk = NA_real_,
      n_event = 0,
      survival = 1,
      cumulative_incidence = 0,
      ci_low = 0,
      ci_high = 0,
      weight_method = "raw_stabilized_iptw_x_raw_interval_ipcw_composite_trim_1_99"
    ) %>%
    dplyr::select(names(out))
  dplyr::bind_rows(zero_rows, out) %>%
    dplyr::arrange(outcome, arm, time_days)
}

make_plot <- function(curves) {
  if (!HAS_GGPLOT2 || nrow(curves) == 0L) return(FALSE)
  p <- ggplot2::ggplot(
    curves,
    ggplot2::aes(x = time_months, y = cumulative_incidence, color = arm, fill = arm)
  ) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = ci_low, ymax = ci_high), alpha = 0.12, color = NA) +
    ggplot2::geom_step(linewidth = 0.8) +
    ggplot2::facet_wrap(~ outcome, scales = "free_y") +
    ggplot2::scale_color_manual(values = c("SGLT2I" = "#0072B2", "GLP1RA" = "#D55E00")) +
    ggplot2::scale_fill_manual(values = c("SGLT2I" = "#0072B2", "GLP1RA" = "#D55E00")) +
    ggplot2::scale_x_continuous(breaks = seq(0, 24, 6), limits = c(0, 24)) +
    ggplot2::labs(
      x = "Months since treatment initiation",
      y = "Weighted cumulative incidence",
      color = NULL,
      fill = NULL
    ) +
    ggplot2::theme_classic(base_size = 10, base_family = "sans") +
    ggplot2::theme(
      legend.position = "top",
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold")
    )
  ggplot2::ggsave(PNG_OUTFILE, p, width = 7.2, height = 4.2, dpi = 300)
  ggplot2::ggsave(PDF_OUTFILE, p, width = 7.2, height = 4.2)
  TRUE
}

write_utf8_csv <- function(df, path) {
  utils::write.table(
    df, file = path, sep = ",", row.names = FALSE, col.names = TRUE,
    quote = TRUE, qmethod = "double", fileEncoding = "UTF-8"
  )
}

main <- function() {
  message("Reading T1 same-cohort main analysis input ...")
  dat <- build_patient_level(read_main_input())
  if (nrow(dat) == 0L || dplyr::n_distinct(dat$exposure) < 2L) {
    stop("cohort has fewer than two exposure groups.")
  }
  message(
    "cohort: n = ", nrow(dat),
    " | GLP1RA = ", sum(dat$exposure == 1L),
    " | SGLT2I = ", sum(dat$exposure == 0L)
  )

  iptw <- fit_iptw(dat)
  specs <- list(
    c("Recurrent ischemic stroke", "event_stroke_recur_day"),
    c("MACE-H composite", "event_maceh_day")
  )

  curve_inputs <- dplyr::bind_rows(lapply(specs, function(sp) {
    build_curve_input(dat, sp[[1]], sp[[2]], iptw)
  }))
  curves <- dplyr::bind_rows(lapply(split(curve_inputs, curve_inputs$outcome), survfit_to_curve))

  write_utf8_csv(curves, CURVE_OUTFILE)
  message("Wrote: ", CURVE_OUTFILE)
  if (make_plot(curves)) {
    message("Wrote: ", PNG_OUTFILE)
    message("Wrote: ", PDF_OUTFILE)
  }
}

main()
