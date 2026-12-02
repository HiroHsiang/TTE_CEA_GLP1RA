# T1 30-day landmark IPTW x IPCW clinical sensitivity analysis
#
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
# Upstream:
#   03_create_t1_same_cohort_analysis_input.sql
#   02_same_cohort_iptw_treatment_policy.R
#   04_cea_iptw_ipcw_event_hr.R
# Output:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_30d_landmark_iptw_ipcw_results.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_30d_landmark_iptw_ipcw_weight_summary.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_30d_landmark_iptw_ipcw_interval_diagnostics.csv
#
# Design:
#   Sensitivity analysis only. Landmark time is 30 days after index stroke
#   discharge. Exposure is the first target class initiated within the 30-day
#   post-discharge window, with same-day dual initiation assigned to GLP-1RA.
#   Follow-up starts at day 30. For each outcome, the landmark risk set excludes
#   patients with that outcome before day 30 or censoring/loss before day 30.
#   Stabilized IPTW uses the same baseline PS covariates as the current T1 main
#   same-cohort analysis. Interval IPCW uses 3-month pooled logistic censoring
#   models. The Cox estimand is GLP-1RA versus SGLT2i; HR < 1 favors GLP-1RA.

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tidyr", "survival", "WeightIt", "tibble")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
INPUT_DIR    <- file.path(PIPELINE_DIR, "input")
OUTPUT_DIR   <- file.path(PIPELINE_DIR, "outputs", "tables")
INPUT_MAIN   <- file.path(INPUT_DIR, "t1_same_cohort_main_analysis_input.csv")

LANDMARK_DAY <- as.integer(Sys.getenv("T1_LANDMARK_DAY", "30"))
HORIZONS <- as.integer(strsplit(Sys.getenv("T1_LANDMARK_HORIZON_DAYS", "365,730"), ",")[[1]])
HORIZONS <- HORIZONS[!is.na(HORIZONS)]
if (length(HORIZONS) == 0L) stop("T1_LANDMARK_HORIZON_DAYS must include at least one integer horizon.")
TRIM_PROBS <- as.numeric(strsplit(Sys.getenv("T1_LANDMARK_TRIM_PROBS", "0.01,0.99"), ",")[[1]])
if (length(TRIM_PROBS) != 2L || any(is.na(TRIM_PROBS)) || TRIM_PROBS[1] >= TRIM_PROBS[2]) {
  stop("T1_LANDMARK_TRIM_PROBS must contain two increasing probabilities, e.g. 0.01,0.99")
}

RESULTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_30d_landmark_iptw_ipcw_results.csv")
WEIGHT_OUTFILE  <- file.path(OUTPUT_DIR, "t1_30d_landmark_iptw_ipcw_weight_summary.csv")
INTERVAL_OUTFILE <- file.path(OUTPUT_DIR, "t1_30d_landmark_iptw_ipcw_interval_diagnostics.csv")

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
  if (length(missing_cols) > 0L) stop("Missing columns: ", paste(missing_cols, collapse = ", "))
  for (nm in intersect(numeric_cols, names(dat))) {
    dat[[nm]] <- suppressWarnings(as.numeric(dat[[nm]]))
  }
  dat %>%
    dplyr::mutate(
      pid = as.character(pid),
      clone_id = as.character(clone_id),
      strategy = as.character(strategy),
      actual_drug = toupper(trimws(as.character(actual_drug))),
      sex = as.character(sex),
      female = dplyr::case_when(sex == "女" ~ 1, sex == "男" ~ 0, TRUE ~ female)
    ) %>%
    dplyr::arrange(pid, clone_id, interval)
}

first_non_missing <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA)
  x[[1]]
}

check_invariant <- function(df, var_names) {
  bad <- c()
  for (nm in var_names) {
    nvals <- df %>%
      dplyr::group_by(pid) %>%
      dplyr::summarise(n = dplyr::n_distinct(.data[[nm]], na.rm = TRUE), .groups = "drop")
    if (any(nvals$n > 1L, na.rm = TRUE)) bad <- c(bad, nm)
  }
  bad
}

build_patient_level <- function(dat) {
  invariant_vars <- setdiff(expected_header, c(
    "clone_id", "strategy", "assign", "interval",
    "interval_start_day", "interval_end_day", "grace_interval",
    "interval_end_capped_day", "in_grace", "boot_freq",
    "n_healthcare_contacts_to_date", "glp1ra_in_window", "sglt2i_in_window", "deviation_day",
    "deviation_within_follow"
  ))
  bad <- check_invariant(dat, invariant_vars)
  if (length(bad) > 0L) {
    stop("Variables vary within pid and cannot be collapsed safely: ", paste(bad, collapse = ", "))
  }

  dat %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(
      dplyr::across(dplyr::all_of(invariant_vars[invariant_vars != "pid"]), first_non_missing),
      glp1ra_in_30d = as.integer(max(glp1ra_in_window, na.rm = TRUE) > 0),
      sglt2i_in_30d = as.integer(max(sglt2i_in_window, na.rm = TRUE) > 0),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      initiator_class = dplyr::case_when(
        glp1ra_in_30d == 1L & sglt2i_in_30d == 0L ~ "GLP1RA",
        glp1ra_in_30d == 0L & sglt2i_in_30d == 1L ~ "SGLT2I",
        glp1ra_in_30d == 1L & sglt2i_in_30d == 1L ~ "dual_overlap",
        TRUE ~ "neither_or_unknown"
      ),
      exposure = dplyr::case_when(
        initiator_class == "GLP1RA" ~ 1L,
        initiator_class == "SGLT2I" ~ 0L,
        TRUE ~ NA_integer_
      ),
      ins_code = as.integer(factor(dplyr::coalesce(as.character(insurance_type), "missing"))),
      hosp_code = as.integer(factor(dplyr::coalesce(as.character(index_hospital_level), "missing"))),
      ins_f = factor(paste0("ins_", ins_code)),
      hosp_f = factor(paste0("hosp_", hosp_code))
    ) %>%
    dplyr::filter(initiator_class %in% c("GLP1RA", "SGLT2I"),
                  !is.na(exposure), !is.na(follow_end_day), follow_end_day > LANDMARK_DAY)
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

trim_weights <- function(w, probs = TRIM_PROBS) {
  qs <- stats::quantile(w, probs = probs, na.rm = TRUE, names = FALSE)
  list(weights = pmin(pmax(w, qs[1]), qs[2]), trim_lo = qs[1], trim_hi = qs[2])
}

ess <- function(w) {
  w <- w[!is.na(w) & w > 0]
  if (length(w) == 0L) return(NA_real_)
  sum(w)^2 / sum(w^2)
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
  wobj$weights
}

landmark_risk_set <- function(patient_level, outcome_day_var) {
  outcome_day <- patient_level[[outcome_day_var]]
  patient_level %>%
    dplyr::filter(
      follow_end_day > LANDMARK_DAY,
      is.na(outcome_day) | outcome_day > LANDMARK_DAY
    )
}

build_interval_panel <- function(dat, outcome_name, outcome_day_var, horizon_days, iptw) {
  horizon_quarters <- ceiling(horizon_days / 91.25)
  quarter_cuts <- round(seq(0, horizon_days, length.out = horizon_quarters + 1L))
  base <- dat %>%
    dplyr::mutate(
      outcome = outcome_name,
      outcome_day_t0 = .data[[outcome_day_var]],
      follow_from_landmark = follow_end_day - LANDMARK_DAY,
      outcome_day_landmark = outcome_day_t0 - LANDMARK_DAY,
      event_observed = as.integer(
        !is.na(outcome_day_landmark) &
          outcome_day_landmark > 0 &
          outcome_day_t0 <= follow_end_day &
          outcome_day_landmark <= horizon_days
      ),
      raw_time = dplyr::case_when(
        event_observed == 1L ~ pmin(outcome_day_landmark, follow_from_landmark),
        TRUE ~ follow_from_landmark
      ),
      obs_time = pmin(raw_time, horizon_days),
      admin_or_other_censor = as.integer(event_observed == 0L & obs_time < horizon_days),
      iptw_raw = iptw
    )

  q_tbl <- tibble::tibble(
    quarter = seq_len(length(quarter_cuts) - 1L),
    tstart = quarter_cuts[-length(quarter_cuts)],
    planned_tstop = quarter_cuts[-1L]
  )

  tidyr::crossing(base, q_tbl) %>%
    dplyr::filter(tstart < obs_time, tstart < horizon_days) %>%
    dplyr::mutate(
      tstop = pmin(planned_tstop, obs_time, horizon_days),
      event_interval = as.integer(
        event_observed == 1L &
          outcome_day_landmark > tstart &
          outcome_day_landmark <= tstop
      ),
      censored_interval = as.integer(
        admin_or_other_censor == 1L &
          obs_time > tstart &
          obs_time <= tstop
      ),
      exposure_f = factor(exposure, levels = c(0, 1), labels = c("SGLT2I", "GLP1RA")),
      horizon_days = horizon_days,
      horizon_months = round(horizon_days / 30.4375)
    ) %>%
    dplyr::filter(tstop > tstart)
}

fit_ipcw <- function(panel) {
  model_dat <- panel %>% dplyr::mutate(quarter_f = factor(quarter))
  num_formula <- safe_formula(model_dat, "censored_interval", c("exposure", "quarter_f"))
  den_formula <- safe_formula(
    model_dat,
    "censored_interval",
    c("exposure", "quarter_f", censor_covariates())
  )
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

fit_cox_variant <- function(panel, weight_col, label) {
  dat <- panel %>% dplyr::filter(!is.na(.data[[weight_col]]), .data[[weight_col]] > 0)
  if (sum(dat$event_interval, na.rm = TRUE) == 0L || dplyr::n_distinct(dat$exposure) < 2L) {
    return(tibble::tibble(weight_variant = label, hr = NA_real_, ci_low = NA_real_,
                          ci_high = NA_real_, p_value = NA_real_))
  }
  fit <- survival::coxph(
    survival::Surv(tstart, tstop, event_interval) ~ exposure + cluster(pid),
    data = dat,
    weights = dat[[weight_col]],
    ties = "efron"
  )
  s <- summary(fit)
  tibble::tibble(
    weight_variant = label,
    hr = unname(s$conf.int[1, "exp(coef)"]),
    ci_low = unname(s$conf.int[1, "lower .95"]),
    ci_high = unname(s$conf.int[1, "upper .95"]),
    p_value = unname(s$coefficients[1, "Pr(>|z|)"])
  )
}

summarise_weights <- function(panel, outcome_name) {
  patient_weights <- panel %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(
      iptw_raw = dplyr::first(iptw_raw),
      max_ipcw = max(ipcw_for_cox, na.rm = TRUE),
      max_composite_trimmed = max(composite_trimmed, na.rm = TRUE),
      .groups = "drop"
    )
  panel %>%
    dplyr::summarise(
      n_rows = dplyr::n(),
      n_patients = dplyr::n_distinct(pid),
      iptw_raw_min = min(iptw_raw, na.rm = TRUE),
      iptw_raw_mean = mean(iptw_raw, na.rm = TRUE),
      iptw_raw_median = stats::median(iptw_raw, na.rm = TRUE),
      iptw_raw_p95 = unname(stats::quantile(iptw_raw, 0.95, na.rm = TRUE)),
      iptw_raw_p99 = unname(stats::quantile(iptw_raw, 0.99, na.rm = TRUE)),
      iptw_raw_max = max(iptw_raw, na.rm = TRUE),
      iptw_raw_ess_patients = ess(patient_weights$iptw_raw),
      ipcw_min = min(ipcw_for_cox, na.rm = TRUE),
      ipcw_mean = mean(ipcw_for_cox, na.rm = TRUE),
      ipcw_median = stats::median(ipcw_for_cox, na.rm = TRUE),
      ipcw_p95 = unname(stats::quantile(ipcw_for_cox, 0.95, na.rm = TRUE)),
      ipcw_p99 = unname(stats::quantile(ipcw_for_cox, 0.99, na.rm = TRUE)),
      ipcw_max = max(ipcw_for_cox, na.rm = TRUE),
      ipcw_gt_2_n = sum(ipcw_for_cox > 2, na.rm = TRUE),
      ipcw_gt_5_n = sum(ipcw_for_cox > 5, na.rm = TRUE),
      ipcw_max_ess_patients = ess(patient_weights$max_ipcw),
      composite_raw_min = min(composite_raw, na.rm = TRUE),
      composite_raw_mean = mean(composite_raw, na.rm = TRUE),
      composite_raw_median = stats::median(composite_raw, na.rm = TRUE),
      composite_raw_p95 = unname(stats::quantile(composite_raw, 0.95, na.rm = TRUE)),
      composite_raw_p99 = unname(stats::quantile(composite_raw, 0.99, na.rm = TRUE)),
      composite_raw_max = max(composite_raw, na.rm = TRUE),
      composite_raw_gt_5_n = sum(composite_raw > 5, na.rm = TRUE),
      composite_raw_gt_10_n = sum(composite_raw > 10, na.rm = TRUE),
      composite_trim_min = min(composite_trimmed, na.rm = TRUE),
      composite_trim_mean = mean(composite_trimmed, na.rm = TRUE),
      composite_trim_median = stats::median(composite_trimmed, na.rm = TRUE),
      composite_trim_p95 = unname(stats::quantile(composite_trimmed, 0.95, na.rm = TRUE)),
      composite_trim_p99 = unname(stats::quantile(composite_trimmed, 0.99, na.rm = TRUE)),
      composite_trim_max = max(composite_trimmed, na.rm = TRUE),
      composite_trim_lo = dplyr::first(composite_trim_lo),
      composite_trim_hi = dplyr::first(composite_trim_hi),
      composite_trimmed_low_n = sum(composite_raw < dplyr::first(composite_trim_lo), na.rm = TRUE),
      composite_trimmed_high_n = sum(composite_raw > dplyr::first(composite_trim_hi), na.rm = TRUE),
      composite_ess_rows = ess(composite_trimmed),
      composite_ess_patients = ess(patient_weights$max_composite_trimmed),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      outcome = outcome_name,
      landmark_day = LANDMARK_DAY,
      horizon_days = dplyr::first(panel$horizon_days),
      horizon_months = dplyr::first(panel$horizon_months),
      composite_trimmed_low_pct = 100 * composite_trimmed_low_n / n_rows,
      composite_trimmed_high_pct = 100 * composite_trimmed_high_n / n_rows,
      .before = 1
    )
}

interval_diagnostics <- function(panel, outcome_name) {
  panel %>%
    dplyr::group_by(outcome, exposure_f, horizon_days, horizon_months, quarter) %>%
    dplyr::summarise(
      n_rows = dplyr::n(),
      n_patients = dplyr::n_distinct(pid),
      n_events = sum(event_interval, na.rm = TRUE),
      n_censored = sum(censored_interval, na.rm = TRUE),
      censor_pct = 100 * mean(censored_interval, na.rm = TRUE),
      mean_p_den_censor = mean(p_den_censor, na.rm = TRUE),
      mean_p_num_censor = mean(p_num_censor, na.rm = TRUE),
      mean_ipcw = mean(ipcw_for_cox, na.rm = TRUE),
      mean_composite = mean(composite_trimmed, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(outcome = outcome_name, landmark_day = LANDMARK_DAY, .before = 1)
}

fit_one_outcome_horizon <- function(patient_level, outcome_name, outcome_day_var, horizon_days) {
  risk_set <- landmark_risk_set(patient_level, outcome_day_var)
  if (dplyr::n_distinct(risk_set$exposure) < 2L) {
    stop("Only one exposure group remains in landmark risk set for ", outcome_name)
  }
  iptw <- fit_iptw(risk_set)
  panel <- build_interval_panel(risk_set, outcome_name, outcome_day_var, horizon_days, iptw)
  panel <- fit_ipcw(panel)
  panel <- panel %>% dplyr::mutate(composite_raw = iptw_raw * ipcw_for_cox)
  cw <- trim_weights(panel$composite_raw)
  panel <- panel %>%
    dplyr::mutate(
      composite_trimmed = cw$weights,
      composite_trim_lo = cw$trim_lo,
      composite_trim_hi = cw$trim_hi,
      unweighted = 1,
      raw_iptw_only = iptw_raw,
      ipcw_only = ipcw_for_cox
    )

  result_base <- panel %>%
    dplyr::summarise(
      landmark_day = LANDMARK_DAY,
      horizon_days = dplyr::first(horizon_days),
      horizon_months = dplyr::first(horizon_months),
      n = dplyr::n_distinct(pid),
      n_glp1ra = dplyr::n_distinct(pid[exposure == 1L]),
      n_sglt2i = dplyr::n_distinct(pid[exposure == 0L]),
      events_glp1ra = sum(event_interval[exposure == 1L], na.rm = TRUE),
      events_sglt2i = sum(event_interval[exposure == 0L], na.rm = TRUE),
      censored_glp1ra = sum(censored_interval[exposure == 1L], na.rm = TRUE),
      censored_sglt2i = sum(censored_interval[exposure == 0L], na.rm = TRUE),
      ess_iptw_patients = ess(dplyr::distinct(panel, pid, iptw_raw)$iptw_raw),
      ess_composite_rows = ess(composite_trimmed),
      .groups = "drop"
    )

  results <- dplyr::bind_rows(
    fit_cox_variant(panel, "unweighted", "unweighted"),
    fit_cox_variant(panel, "raw_iptw_only", "raw_iptw_only"),
    fit_cox_variant(panel, "ipcw_only", "ipcw_only"),
    fit_cox_variant(panel, "composite_trimmed", "iptw_x_ipcw")
  ) %>%
    dplyr::mutate(outcome = outcome_name, .before = 1) %>%
    dplyr::bind_cols(result_base[rep(1, nrow(.)), ])

  list(
    result = results,
    weights = summarise_weights(panel, outcome_name),
    interval = interval_diagnostics(panel, outcome_name)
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

write_utf8_csv <- function(df, path) {
  utils::write.table(
    df, file = path, sep = ",", row.names = FALSE, col.names = TRUE,
    quote = TRUE, qmethod = "double", fileEncoding = "UTF-8"
  )
}

main <- function() {
  message("Reading T1 same-cohort input ...")
  message("Landmark day: ", LANDMARK_DAY)
  message("Horizons: ", paste(HORIZONS, collapse = ", "), " days")
  message("Composite weight trimming probabilities: ", paste(TRIM_PROBS, collapse = ", "))
  dat <- read_main_input()
  patient_level <- build_patient_level(dat)
  message(
    "Landmark-eligible before outcome-specific event exclusion: n = ", nrow(patient_level),
    " | GLP1RA = ", sum(patient_level$exposure == 1L, na.rm = TRUE),
    " | SGLT2I = ", sum(patient_level$exposure == 0L, na.rm = TRUE)
  )

  fits <- list()
  k <- 1L
  for (h in HORIZONS) {
    for (spec in outcome_specs()) {
      message("Fitting ", spec[[1]], " at ", round(h / 30.4375), " months ...")
      fits[[k]] <- fit_one_outcome_horizon(patient_level, spec[[1]], spec[[2]], h)
      k <- k + 1L
    }
  }

  results <- dplyr::bind_rows(lapply(fits, `[[`, "result")) %>%
    dplyr::arrange(horizon_days, outcome, weight_variant)
  weights <- dplyr::bind_rows(lapply(fits, `[[`, "weights")) %>%
    dplyr::arrange(horizon_days, outcome)
  intervals <- dplyr::bind_rows(lapply(fits, `[[`, "interval")) %>%
    dplyr::arrange(horizon_days, outcome, exposure_f, quarter)

  write_utf8_csv(results, RESULTS_OUTFILE)
  write_utf8_csv(weights, WEIGHT_OUTFILE)
  write_utf8_csv(intervals, INTERVAL_OUTFILE)

  message("Outputs written:")
  message("  ", RESULTS_OUTFILE)
  message("  ", WEIGHT_OUTFILE)
  message("  ", INTERVAL_OUTFILE)
  print(results %>% dplyr::filter(weight_variant == "iptw_x_ipcw"))
}

main()
