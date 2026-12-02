# T1 GLP-1RA vs SGLT2i: clean single-class initiator sensitivity analysis
#
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
#
# Upstream:
#   03_create_t1_same_cohort_analysis_input.sql
#
# Outputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_single_class_initiator_iptw_ipcw_results.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_single_class_initiator_iptw_ipcw_weight_summary.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_single_class_initiator_cohort_counts.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_single_class_initiator_balance_summary.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_single_class_initiator_balance.csv
#
# Estimand:
#   Treatment-policy effect of initiating GLP-1RA-only within 30 days after
#   discharge versus initiating SGLT2i-only within 30 days. Patients with both
#   target drug classes recorded in the 30-day initiation window are excluded.
#   Post-window add-on, switching, or discontinuation is not artificially
#   censored.
#
# Method:
#   Same 42 prespecified baseline clinical covariates as the T1 main same-cohort
#   analysis. Stabilized IPTW from logistic PS, 3-month interval IPCW for
#   administrative/other loss before the horizon, raw stabilized IPTW x raw
#   interval IPCW, then 1%/99% truncation of the composite weight.

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tidyr", "survival", "WeightIt", "tibble")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
INPUT_DIR <- file.path(PIPELINE_DIR, "input")
OUTPUT_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")
INPUT_MAIN <- file.path(INPUT_DIR, "t1_same_cohort_main_analysis_input.csv")

RESULTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_single_class_initiator_iptw_ipcw_results.csv")
WEIGHT_OUTFILE <- file.path(OUTPUT_DIR, "t1_single_class_initiator_iptw_ipcw_weight_summary.csv")
COUNTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_single_class_initiator_cohort_counts.csv")
BALANCE_SUMMARY_OUTFILE <- file.path(OUTPUT_DIR, "t1_single_class_initiator_balance_summary.csv")
BALANCE_OUTFILE <- file.path(OUTPUT_DIR, "t1_single_class_initiator_balance.csv")
INTERVAL_OUTFILE <- file.path(OUTPUT_DIR, "t1_single_class_initiator_iptw_ipcw_interval_diagnostics.csv")

TRIM_PROBS <- c(0.01, 0.99)
HORIZON_SPECS <- tibble::tibble(
  horizon_months = c(12L, 24L),
  horizon_days = c(365L, 730L),
  horizon_quarters = c(4L, 8L)
)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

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
  if (length(missing_cols) > 0L) {
    stop("Missing columns in input: ", paste(missing_cols, collapse = ", "))
  }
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
        glp1ra_in_30d == 1L & sglt2i_in_30d == 0L ~ "GLP1RA_only",
        glp1ra_in_30d == 0L & sglt2i_in_30d == 1L ~ "SGLT2I_only",
        glp1ra_in_30d == 1L & sglt2i_in_30d == 1L ~ "dual_overlap",
        TRUE ~ "neither_or_unknown"
      ),
      ins_code = as.integer(factor(dplyr::coalesce(as.character(insurance_type), "missing"))),
      hosp_code = as.integer(factor(dplyr::coalesce(as.character(index_hospital_level), "missing"))),
      ins_f = factor(paste0("ins_", ins_code)),
      hosp_f = factor(paste0("hosp_", hosp_code))
    ) %>%
    dplyr::filter(!is.na(exposure), !is.na(follow_end_day), follow_end_day > 0)
}

cohort_counts <- function(patient_level, clean_dat) {
  tibble::tibble(
    metric = c(
      "same_cohort_total",
      "same_cohort_glp1ra_assigned",
      "same_cohort_sglt2i_assigned",
      "dual_overlap_30d_excluded",
      "dual_overlap_assigned_glp1ra",
      "dual_overlap_assigned_sglt2i",
      "neither_or_unknown_30d_excluded",
      "single_class_included_total",
      "single_class_glp1ra_only",
      "single_class_sglt2i_only"
    ),
    n = c(
      nrow(patient_level),
      sum(patient_level$exposure == 1L, na.rm = TRUE),
      sum(patient_level$exposure == 0L, na.rm = TRUE),
      sum(patient_level$initiator_class == "dual_overlap", na.rm = TRUE),
      sum(patient_level$initiator_class == "dual_overlap" & patient_level$exposure == 1L, na.rm = TRUE),
      sum(patient_level$initiator_class == "dual_overlap" & patient_level$exposure == 0L, na.rm = TRUE),
      sum(patient_level$initiator_class == "neither_or_unknown", na.rm = TRUE),
      nrow(clean_dat),
      sum(clean_dat$initiator_class == "GLP1RA_only", na.rm = TRUE),
      sum(clean_dat$initiator_class == "SGLT2I_only", na.rm = TRUE)
    )
  )
}

trim_weights <- function(w, probs = TRIM_PROBS) {
  qs <- stats::quantile(w, probs = probs, na.rm = TRUE, names = FALSE)
  list(weights = pmin(pmax(w, qs[1]), qs[2]), trim_lo = qs[1], trim_hi = qs[2])
}

ess <- function(w) {
  w <- w[!is.na(w) & w > 0]
  if (length(w) == 0L) return(NA_real_)
  sum(w)^2 / sum(w^2)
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

build_interval_panel <- function(dat, outcome_name, outcome_day_var, horizon_days, horizon_months, horizon_quarters, iptw) {
  cuts <- round(seq(0, horizon_days, length.out = horizon_quarters + 1L))
  base <- dat %>%
    dplyr::mutate(
      outcome = outcome_name,
      outcome_day = .data[[outcome_day_var]],
      event_observed = as.integer(!is.na(outcome_day) & outcome_day <= follow_end_day & outcome_day <= horizon_days),
      raw_time = dplyr::case_when(
        event_observed == 1L ~ pmin(outcome_day, follow_end_day),
        TRUE ~ follow_end_day
      ),
      obs_time = pmin(raw_time, horizon_days),
      admin_or_other_censor = as.integer(event_observed == 0L & obs_time < horizon_days),
      iptw_raw = iptw$raw
    )

  q_tbl <- tibble::tibble(
    quarter = seq_len(length(cuts) - 1L),
    tstart = cuts[-length(cuts)],
    planned_tstop = cuts[-1L]
  )

  tidyr::crossing(base, q_tbl) %>%
    dplyr::filter(tstart < obs_time, tstart < horizon_days) %>%
    dplyr::mutate(
      tstop = pmin(planned_tstop, obs_time, horizon_days),
      event_interval = as.integer(event_observed == 1L & outcome_day > tstart & outcome_day <= tstop),
      censored_interval = as.integer(admin_or_other_censor == 1L & obs_time > tstart & obs_time <= tstop),
      exposure_f = factor(exposure, levels = c(0, 1), labels = c("SGLT2I_only", "GLP1RA_only")),
      horizon_days = horizon_days,
      horizon_months = horizon_months
    ) %>%
    dplyr::filter(tstop > tstart)
}

fit_ipcw <- function(panel) {
  model_dat <- panel %>%
    dplyr::mutate(quarter_f = factor(quarter))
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
      ipcw_for_cox = dplyr::if_else(censored_interval == 1L, ipcw_prev, ipcw_cum)
    ) %>%
    dplyr::ungroup()
}

fit_cox <- function(panel) {
  dat <- panel %>% dplyr::filter(!is.na(composite_trimmed), composite_trimmed > 0)
  if (sum(dat$event_interval, na.rm = TRUE) == 0L ||
      sum(dat$event_interval[dat$exposure == 1L], na.rm = TRUE) == 0L ||
      sum(dat$event_interval[dat$exposure == 0L], na.rm = TRUE) == 0L) {
    return(tibble::tibble(hr = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_, estimability = "not_estimable_zero_event_arm"))
  }
  fit <- tryCatch(
    survival::coxph(
      survival::Surv(tstart, tstop, event_interval) ~ exposure + cluster(pid),
      data = dat,
      weights = composite_trimmed,
      ties = "efron"
    ),
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    return(tibble::tibble(hr = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_, estimability = paste0("not_estimable: ", conditionMessage(fit))))
  }
  s <- summary(fit)
  tibble::tibble(
    hr = unname(s$conf.int[1, "exp(coef)"]),
    ci_low = unname(s$conf.int[1, "lower .95"]),
    ci_high = unname(s$conf.int[1, "upper .95"]),
    p_value = unname(s$coefficients[1, "Pr(>|z|)"]),
    estimability = "estimable"
  )
}

summarise_weight_panel <- function(panel, outcome_name) {
  patient_weights <- panel %>%
    dplyr::arrange(pid, quarter) %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(
      iptw_raw = dplyr::first(iptw_raw),
      ipcw_last = dplyr::last(ipcw_for_cox),
      composite_last = dplyr::last(composite_trimmed),
      .groups = "drop"
    )

  panel %>%
    dplyr::summarise(
      n_rows = dplyr::n(),
      n_patients = dplyr::n_distinct(pid),
      iptw_raw_min = min(iptw_raw, na.rm = TRUE),
      iptw_raw_mean = mean(iptw_raw, na.rm = TRUE),
      iptw_raw_p99 = unname(stats::quantile(iptw_raw, 0.99, na.rm = TRUE)),
      iptw_raw_max = max(iptw_raw, na.rm = TRUE),
      iptw_raw_ess = ess(patient_weights$iptw_raw),
      ipcw_mean = mean(ipcw_for_cox, na.rm = TRUE),
      ipcw_p99 = unname(stats::quantile(ipcw_for_cox, 0.99, na.rm = TRUE)),
      ipcw_max = max(ipcw_for_cox, na.rm = TRUE),
      ipcw_ess_patient_last = ess(patient_weights$ipcw_last),
      composite_raw_mean = mean(composite_raw, na.rm = TRUE),
      composite_raw_p99 = unname(stats::quantile(composite_raw, 0.99, na.rm = TRUE)),
      composite_raw_max = max(composite_raw, na.rm = TRUE),
      composite_trim_min = min(composite_trimmed, na.rm = TRUE),
      composite_trim_mean = mean(composite_trimmed, na.rm = TRUE),
      composite_trim_p99 = unname(stats::quantile(composite_trimmed, 0.99, na.rm = TRUE)),
      composite_trim_max = max(composite_trimmed, na.rm = TRUE),
      composite_trim_lo = dplyr::first(composite_trim_lo),
      composite_trim_hi = dplyr::first(composite_trim_hi),
      composite_trimmed_low_n = sum(composite_raw < dplyr::first(composite_trim_lo), na.rm = TRUE),
      composite_trimmed_high_n = sum(composite_raw > dplyr::first(composite_trim_hi), na.rm = TRUE),
      composite_ess_rows = ess(composite_trimmed),
      composite_ess_patient_last = ess(patient_weights$composite_last),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      outcome = outcome_name,
      horizon_days = dplyr::first(panel$horizon_days),
      horizon_months = dplyr::first(panel$horizon_months),
      composite_trimmed_low_pct = 100 * composite_trimmed_low_n / n_rows,
      composite_trimmed_high_pct = 100 * composite_trimmed_high_n / n_rows,
      .before = 1
    )
}

interval_diagnostics <- function(panel, outcome_name) {
  panel %>%
    dplyr::group_by(outcome, exposure_f, quarter) %>%
    dplyr::summarise(
      n_rows = dplyr::n(),
      n_patients = dplyr::n_distinct(pid),
      n_events = sum(event_interval, na.rm = TRUE),
      n_censored = sum(censored_interval, na.rm = TRUE),
      mean_ipcw = mean(ipcw_for_cox, na.rm = TRUE),
      mean_composite_trimmed = mean(composite_trimmed, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      outcome = outcome_name,
      horizon_days = dplyr::first(panel$horizon_days),
      horizon_months = dplyr::first(panel$horizon_months)
    )
}

fit_one_outcome <- function(dat, outcome_name, outcome_day_var, horizon_spec, iptw) {
  panel <- build_interval_panel(
    dat,
    outcome_name,
    outcome_day_var,
    horizon_spec$horizon_days,
    horizon_spec$horizon_months,
    horizon_spec$horizon_quarters,
    iptw
  )
  panel <- fit_ipcw(panel) %>%
    dplyr::mutate(composite_raw = iptw_raw * ipcw_for_cox)
  cw <- trim_weights(panel$composite_raw)
  panel <- panel %>%
    dplyr::mutate(
      composite_trimmed = cw$weights,
      composite_trim_lo = cw$trim_lo,
      composite_trim_hi = cw$trim_hi
    )

  result_base <- panel %>%
    dplyr::summarise(
      outcome = outcome_name,
      horizon_days = dplyr::first(horizon_days),
      horizon_months = dplyr::first(horizon_months),
      n = dplyr::n_distinct(pid),
      n_glp1ra_only = dplyr::n_distinct(pid[exposure == 1L]),
      n_sglt2i_only = dplyr::n_distinct(pid[exposure == 0L]),
      events_total = sum(event_interval, na.rm = TRUE),
      events_glp1ra_only = sum(event_interval[exposure == 1L], na.rm = TRUE),
      events_sglt2i_only = sum(event_interval[exposure == 0L], na.rm = TRUE),
      censored_glp1ra_only = sum(censored_interval[exposure == 1L], na.rm = TRUE),
      censored_sglt2i_only = sum(censored_interval[exposure == 0L], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      sparse_flag = dplyr::case_when(
        events_total < 10 ~ "sparse_total_events_lt_10",
        events_glp1ra_only < 5 | events_sglt2i_only < 5 ~ "sparse_arm_events_lt_5",
        TRUE ~ "not_sparse"
      )
    )

  result <- dplyr::bind_cols(result_base, fit_cox(panel)) %>%
    dplyr::mutate(
      weight_method = "raw_stabilized_iptw_x_raw_interval_ipcw_composite_trim_1_99",
      estimand_direction = "GLP1RA_only_vs_SGLT2I_only"
    )

  list(
    result = result,
    weights = summarise_weight_panel(panel, outcome_name),
    intervals = interval_diagnostics(panel, outcome_name)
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

compute_smd <- function(x, g, w = NULL) {
  if (is.null(w)) w <- rep(1, length(x))
  x1 <- x[g == 1]
  x0 <- x[g == 0]
  w1 <- w[g == 1]
  w0 <- w[g == 0]
  m1 <- weighted_mean(x1, w1)
  m0 <- weighted_mean(x0, w0)
  v1 <- weighted_var(x1, w1)
  v0 <- weighted_var(x0, w0)
  (m1 - m0) / sqrt((v1 + v0) / 2)
}

balance_table <- function(dat, iptw) {
  mm <- stats::model.matrix(
    stats::as.formula(paste("~", paste(baseline_covariates(), collapse = " + "))),
    data = dat
  )
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  tibble::tibble(
    covariate = colnames(mm),
    smd_unweighted = vapply(seq_len(ncol(mm)), function(j) compute_smd(mm[, j], dat$exposure), numeric(1)),
    smd_iptw_raw = vapply(seq_len(ncol(mm)), function(j) compute_smd(mm[, j], dat$exposure, iptw$raw), numeric(1))
  ) %>%
    dplyr::mutate(
      abs_smd_unweighted = abs(smd_unweighted),
      abs_smd_iptw_raw = abs(smd_iptw_raw)
    )
}

balance_summary <- function(balance) {
  balance %>%
    dplyr::summarise(
      covariate_terms = dplyr::n(),
      mean_abs_smd_unweighted = mean(abs_smd_unweighted, na.rm = TRUE),
      median_abs_smd_unweighted = stats::median(abs_smd_unweighted, na.rm = TRUE),
      max_abs_smd_unweighted = max(abs_smd_unweighted, na.rm = TRUE),
      n_abs_smd_unweighted_gt_0_10 = sum(abs_smd_unweighted > 0.10, na.rm = TRUE),
      n_abs_smd_unweighted_gt_0_20 = sum(abs_smd_unweighted > 0.20, na.rm = TRUE),
      mean_abs_smd_iptw_raw = mean(abs_smd_iptw_raw, na.rm = TRUE),
      median_abs_smd_iptw_raw = stats::median(abs_smd_iptw_raw, na.rm = TRUE),
      max_abs_smd_iptw_raw = max(abs_smd_iptw_raw, na.rm = TRUE),
      n_abs_smd_iptw_raw_gt_0_10 = sum(abs_smd_iptw_raw > 0.10, na.rm = TRUE),
      n_abs_smd_iptw_raw_gt_0_20 = sum(abs_smd_iptw_raw > 0.20, na.rm = TRUE),
      .groups = "drop"
    )
}

write_utf8_csv <- function(df, path) {
  utils::write.table(
    df, file = path, sep = ",", row.names = FALSE, col.names = TRUE,
    quote = TRUE, qmethod = "double", fileEncoding = "UTF-8"
  )
}

outcome_specs <- function() {
  list(
    c("Recurrent ischemic stroke", "event_stroke_recur_day"),
    c("MACE-H composite", "event_maceh_day"),
    c("Any stroke", "event_stroke_any_day"),
    c("Acute MI", "event_mi_day"),
    c("HHF", "event_hhf_day"),
    c("Hemorrhagic stroke", "event_hemorrhagic_stroke_day")
  )
}

main <- function() {
  message("Reading T1 same-cohort main analysis input ...")
  dat <- read_main_input()
  patient_level <- build_patient_level(dat)
  clean_dat <- patient_level %>%
    dplyr::filter(initiator_class %in% c("GLP1RA_only", "SGLT2I_only")) %>%
    dplyr::mutate(
      exposure = dplyr::case_when(
        initiator_class == "GLP1RA_only" ~ 1L,
        initiator_class == "SGLT2I_only" ~ 0L,
        TRUE ~ NA_integer_
      )
    )

  counts <- cohort_counts(patient_level, clean_dat)
  write_utf8_csv(counts, COUNTS_OUTFILE)
  message(
    "Single-class cohort: n = ", nrow(clean_dat),
    " | GLP1RA-only = ", sum(clean_dat$exposure == 1L),
    " | SGLT2I-only = ", sum(clean_dat$exposure == 0L),
    " | dual/overlap excluded = ", sum(patient_level$initiator_class == "dual_overlap")
  )

  if (nrow(clean_dat) == 0L || dplyr::n_distinct(clean_dat$exposure) < 2L) {
    stop("Clean single-class cohort has fewer than two exposure groups.")
  }

  iptw <- fit_iptw(clean_dat)
  balance <- balance_table(clean_dat, iptw)
  balance_sum <- balance_summary(balance)
  write_utf8_csv(balance, BALANCE_OUTFILE)
  write_utf8_csv(balance_sum, BALANCE_SUMMARY_OUTFILE)

  fits <- list()
  k <- 1L
  for (i in seq_len(nrow(HORIZON_SPECS))) {
    hs <- HORIZON_SPECS[i, ]
    message("Fitting horizon ", hs$horizon_months, " months ...")
    for (spec in outcome_specs()) {
      fits[[k]] <- fit_one_outcome(clean_dat, spec[[1]], spec[[2]], hs, iptw)
      k <- k + 1L
    }
  }

  results <- dplyr::bind_rows(lapply(fits, `[[`, "result"))
  weights <- dplyr::bind_rows(lapply(fits, `[[`, "weights"))
  intervals <- dplyr::bind_rows(lapply(fits, `[[`, "intervals"))

  write_utf8_csv(results, RESULTS_OUTFILE)
  write_utf8_csv(weights, WEIGHT_OUTFILE)
  write_utf8_csv(intervals, INTERVAL_OUTFILE)

  message("Outputs written:")
  message("  ", RESULTS_OUTFILE)
  message("  ", WEIGHT_OUTFILE)
  message("  ", COUNTS_OUTFILE)
  message("  ", BALANCE_SUMMARY_OUTFILE)
  print(results %>% dplyr::filter(outcome %in% c("Recurrent ischemic stroke", "MACE-H composite")))
}

if (!identical(Sys.getenv("T1_SINGLE_CLASS_INITIATOR_AUTORUN", "1"), "0")) {
  main()
}
