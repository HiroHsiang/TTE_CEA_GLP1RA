# T1 GLP-1RA vs SGLT2i: negative control outcome IPTW x IPCW analysis
#
# Inputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_negative_control_outcome_events.csv
#
# Upstream:
#   03_create_t1_same_cohort_analysis_input.sql
#   24_t1_negative_control_outcome_screen.sql
#
# Outputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_negative_control_iptw_ipcw_results.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_negative_control_iptw_ipcw_weight_summary.csv
#
# Estimand and weights:
#   Same-cohort treatment-policy comparison, GLP-1RA vs SGLT2i.
#   12-month horizon, stabilized baseline IPTW using the same covariates as the
#   T1 same-cohort main analysis, 3-month interval pooled-logistic IPCW, and
#   one 1%/99% truncation of the composite IPTW x IPCW weight.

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
EVENT_INPUT <- file.path(OUTPUT_DIR, "t1_negative_control_outcome_events.csv")
EXCLUSION_INPUT <- file.path(OUTPUT_DIR, "t1_negative_control_outcome_exclusions.csv")

RESULTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_negative_control_iptw_ipcw_results.csv")
WEIGHT_OUTFILE <- file.path(OUTPUT_DIR, "t1_negative_control_iptw_ipcw_weight_summary.csv")
INTERVAL_OUTFILE <- file.path(OUTPUT_DIR, "t1_negative_control_iptw_ipcw_interval_diagnostics.csv")

HORIZON_DAYS <- 365L
HORIZON_MONTHS <- 12L
HORIZON_QUARTERS <- 4L
QUARTER_CUTS <- round(seq(0, HORIZON_DAYS, length.out = HORIZON_QUARTERS + 1L))
TRIM_PROBS <- c(0.01, 0.99)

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
    stop("Missing columns in main input: ", paste(missing_cols, collapse = ", "))
  }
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
      female = dplyr::case_when(
        sex == "\u5973" ~ 1,
        sex == "\u7537" ~ 0,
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
                  !is.na(exposure), !is.na(follow_end_day), follow_end_day > 0)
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
  list(raw = wobj$weights)
}

read_event_input <- function(path = EVENT_INPUT) {
  if (!file.exists(path)) stop("NCO event CSV not found: ", path)
  events <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  needed <- c("candidate", "label", "pid", "event_day")
  missing_cols <- setdiff(needed, names(events))
  if (length(missing_cols) > 0L) {
    stop("Missing columns in NCO event CSV: ", paste(missing_cols, collapse = ", "))
  }
  events %>%
    dplyr::mutate(
      pid = as.character(pid),
      candidate = as.character(candidate),
      label = as.character(label),
      event_day = suppressWarnings(as.numeric(event_day))
    ) %>%
    dplyr::filter(!is.na(event_day), event_day > 0, event_day <= HORIZON_DAYS) %>%
    dplyr::group_by(candidate, label, pid) %>%
    dplyr::summarise(event_day = min(event_day, na.rm = TRUE), .groups = "drop")
}

read_exclusion_input <- function(path = EXCLUSION_INPUT) {
  if (!file.exists(path)) {
    return(tibble::tibble(candidate = character(), pid = character()))
  }
  exclusions <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  needed <- c("candidate", "pid")
  missing_cols <- setdiff(needed, names(exclusions))
  if (length(missing_cols) > 0L) {
    stop("Missing columns in NCO exclusion CSV: ", paste(missing_cols, collapse = ", "))
  }
  exclusions %>%
    dplyr::transmute(candidate = as.character(candidate), pid = as.character(pid)) %>%
    dplyr::distinct()
}

build_interval_panel <- function(patient_level, event_rows, outcome_id, outcome_label, iptw) {
  base <- patient_level %>%
    dplyr::left_join(
      event_rows %>%
        dplyr::filter(candidate == .env$outcome_id) %>%
        dplyr::select(pid, nco_event_day = event_day),
      by = "pid"
    ) %>%
    dplyr::mutate(
      outcome = .env$outcome_id,
      outcome_label = .env$outcome_label,
      event_observed = as.integer(!is.na(nco_event_day) & nco_event_day <= follow_end_day & nco_event_day <= HORIZON_DAYS),
      raw_time = dplyr::case_when(
        event_observed == 1L ~ pmin(nco_event_day, follow_end_day),
        TRUE ~ follow_end_day
      ),
      obs_time = pmin(raw_time, HORIZON_DAYS),
      admin_or_other_censor = as.integer(event_observed == 0L & obs_time < HORIZON_DAYS),
      iptw_raw = iptw$raw
    )

  q_tbl <- tibble::tibble(
    quarter = seq_len(length(QUARTER_CUTS) - 1L),
    tstart = QUARTER_CUTS[-length(QUARTER_CUTS)],
    planned_tstop = QUARTER_CUTS[-1L]
  )

  tidyr::crossing(base, q_tbl) %>%
    dplyr::filter(tstart < obs_time, tstart < HORIZON_DAYS) %>%
    dplyr::mutate(
      tstop = pmin(planned_tstop, obs_time, HORIZON_DAYS),
      event_interval = as.integer(event_observed == 1L & nco_event_day > tstart & nco_event_day <= tstop),
      censored_interval = as.integer(admin_or_other_censor == 1L & obs_time > tstart & obs_time <= tstop),
      exposure_f = factor(exposure, levels = c(0, 1), labels = c("SGLT2I", "GLP1RA"))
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
  dat <- panel %>%
    dplyr::filter(!is.na(composite_trimmed), composite_trimmed > 0)
  if (sum(dat$event_interval, na.rm = TRUE) == 0L || dplyr::n_distinct(dat$exposure) < 2L) {
    return(tibble::tibble(hr = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_))
  }
  fit <- survival::coxph(
    survival::Surv(tstart, tstop, event_interval) ~ exposure + cluster(pid),
    data = dat,
    weights = composite_trimmed,
    ties = "efron"
  )
  s <- summary(fit)
  tibble::tibble(
    hr = unname(s$conf.int[1, "exp(coef)"]),
    ci_low = unname(s$conf.int[1, "lower .95"]),
    ci_high = unname(s$conf.int[1, "upper .95"]),
    p_value = unname(s$coefficients[1, "Pr(>|z|)"])
  )
}

summarise_weights <- function(panel, outcome_id, outcome_label) {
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
      outcome = .env$outcome_id,
      outcome_label = .env$outcome_label,
      horizon_days = HORIZON_DAYS,
      horizon_months = HORIZON_MONTHS,
      composite_trimmed_low_pct = 100 * composite_trimmed_low_n / n_rows,
      composite_trimmed_high_pct = 100 * composite_trimmed_high_n / n_rows,
      .before = 1
    )
}

summarise_intervals <- function(panel, outcome_id, outcome_label) {
  panel %>%
    dplyr::group_by(exposure_f, quarter) %>%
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
      outcome = .env$outcome_id,
      outcome_label = .env$outcome_label,
      horizon_days = HORIZON_DAYS,
      horizon_months = HORIZON_MONTHS,
      .before = 1
    )
}

fit_one_outcome <- function(patient_level, event_rows, exclusion_rows, outcome_id, outcome_label, iptw) {
  analysis_patients <- patient_level
  analysis_iptw <- iptw
  excluded_pid <- exclusion_rows %>%
    dplyr::filter(candidate == .env$outcome_id) %>%
    dplyr::pull(pid)
  if (length(excluded_pid) == 0L && grepl("_no_baseline_cancer$", outcome_id)) {
    excluded_pid <- exclusion_rows %>%
      dplyr::filter(grepl("_no_baseline_cancer$", candidate)) %>%
      dplyr::pull(pid)
  }
  if (length(excluded_pid) > 0L) {
    keep <- !(patient_level$pid %in% excluded_pid)
    analysis_patients <- patient_level[keep, , drop = FALSE]
    analysis_iptw <- list(raw = iptw$raw[keep])
  }

  panel <- build_interval_panel(analysis_patients, event_rows, outcome_id, outcome_label, analysis_iptw)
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
      outcome = .env$outcome_id,
      outcome_label = .env$outcome_label,
      horizon_days = HORIZON_DAYS,
      horizon_months = HORIZON_MONTHS,
      n = dplyr::n_distinct(pid),
      n_glp1ra = dplyr::n_distinct(pid[exposure == 1L]),
      n_sglt2i = dplyr::n_distinct(pid[exposure == 0L]),
      events_total = sum(event_interval, na.rm = TRUE),
      events_glp1ra = sum(event_interval[exposure == 1L], na.rm = TRUE),
      events_sglt2i = sum(event_interval[exposure == 0L], na.rm = TRUE),
      crude_prop_glp1ra = events_glp1ra / n_glp1ra,
      crude_prop_sglt2i = events_sglt2i / n_sglt2i,
      .groups = "drop"
    )

  result <- dplyr::bind_cols(result_base, fit_cox(panel)) %>%
    dplyr::mutate(
      weight_method = "stabilized_iptw_x_interval_ipcw_composite_trim_1_99",
      estimand_direction = "GLP1RA_vs_SGLT2I"
    )

  list(
    result = result,
    weights = summarise_weights(panel, outcome_id, outcome_label),
    intervals = summarise_intervals(panel, outcome_id, outcome_label)
  )
}

write_utf8_csv <- function(df, path) {
  utils::write.table(
    df, file = path, sep = ",", row.names = FALSE, col.names = TRUE,
    quote = TRUE, qmethod = "double", fileEncoding = "UTF-8"
  )
}

main <- function() {
  message("Reading T1 same-cohort main input and retaining initiators ...")
  dat <- read_main_input()
  patient_level <- build_patient_level(dat)
  message(
    "Patient-level cohort: n = ", nrow(patient_level),
    " | GLP1RA = ", sum(patient_level$exposure == 1L, na.rm = TRUE),
    " | SGLT2I = ", sum(patient_level$exposure == 0L, na.rm = TRUE)
  )
  if (nrow(patient_level) != 1274L ||
      sum(patient_level$exposure == 1L, na.rm = TRUE) != 183L ||
      sum(patient_level$exposure == 0L, na.rm = TRUE) != 1091L) {
    stop("Unexpected cohort counts in NCO analysis.")
  }

  event_rows <- read_event_input()
  exclusion_rows <- read_exclusion_input()
  outcome_tbl <- event_rows %>%
    dplyr::distinct(candidate, label) %>%
    dplyr::arrange(candidate)
  message("NCO candidates to model: ", paste(outcome_tbl$candidate, collapse = ", "))

  iptw <- fit_iptw(patient_level)
  fits <- lapply(seq_len(nrow(outcome_tbl)), function(i) {
    fit_one_outcome(
      patient_level,
      event_rows,
      exclusion_rows,
      outcome_tbl$candidate[[i]],
      outcome_tbl$label[[i]],
      iptw
    )
  })

  results <- dplyr::bind_rows(lapply(fits, `[[`, "result"))
  weights <- dplyr::bind_rows(lapply(fits, `[[`, "weights"))
  intervals <- dplyr::bind_rows(lapply(fits, `[[`, "intervals"))

  write_utf8_csv(results, RESULTS_OUTFILE)
  write_utf8_csv(weights, WEIGHT_OUTFILE)
  write_utf8_csv(intervals, INTERVAL_OUTFILE)

  message("Outputs written:")
  message("  ", RESULTS_OUTFILE)
  message("  ", WEIGHT_OUTFILE)
  message("  ", INTERVAL_OUTFILE)
  print(results)
}

main()
