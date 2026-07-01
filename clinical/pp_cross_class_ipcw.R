#!/usr/bin/env Rscript

# T1 GLP-1RA vs SGLT2i: per-protocol / hypothetical cross-class initiation sensitivity.
#
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
#   MySQL tables, read-only:
#     `t1_ccw_cohort`
#     `t1_ccw_glp1ra_claims_post_t0`
#     `t1_ccw_sglt2i_claims_post_t0`
#
# Outputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_pp_hypothetical_cross_class_ipcw_results.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_pp_hypothetical_cross_class_ipcw_weight_summary.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_pp_hypothetical_cross_class_ipcw_interval_diagnostics.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_pp_hypothetical_cross_class_ipcw_censoring_counts.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_pp_hypothetical_cross_class_days.csv
#
# Estimand:
#   Hypothetical/per-protocol sensitivity estimand comparing assigned GLP-1RA
#   versus assigned SGLT2i under a strategy of maintaining the initially assigned
#   target drug class without later initiating the opposite target class.
#   Opposite-class initiation is handled by artificial censoring and time-varying
#   IPCW. This is an estimand-level sensitivity analysis and is not intended for
#   CEA cost or QALY denominators.
#
# Method:
#   Same 42 prespecified baseline clinical covariates as the T1 main same-cohort
#   analysis. Stabilized baseline IPTW from logistic PS, 3-month interval pooled
#   logistic IPCW for combined regular observation censoring and artificial
#   cross-class initiation censoring, raw stabilized IPTW x raw stabilized IPCW,
#   then 1%/99% truncation of the final composite weight. The IPCW denominator
#   model uses treatment arm, interval, and baseline covariates; the numerator
#   model uses treatment arm and interval. Treatment x interval interaction is
#   omitted to keep the artificial-censoring model stable in the smaller GLP-1RA
#   risk set.

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tidyr", "survival", "WeightIt", "tibble", "DBI", "RMySQL")) {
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

RESULTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_pp_hypothetical_cross_class_ipcw_results.csv")
WEIGHT_OUTFILE <- file.path(OUTPUT_DIR, "t1_pp_hypothetical_cross_class_ipcw_weight_summary.csv")
INTERVAL_OUTFILE <- file.path(OUTPUT_DIR, "t1_pp_hypothetical_cross_class_ipcw_interval_diagnostics.csv")
CENSOR_COUNTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_pp_hypothetical_cross_class_ipcw_censoring_counts.csv")
CROSS_DAYS_OUTFILE <- file.path(OUTPUT_DIR, "t1_pp_hypothetical_cross_class_days.csv")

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

to_date <- function(x) {
  x <- as.character(x)
  x[x %in% c("", "NA", "NULL", "null", "\\N", "None")] <- NA_character_
  as.Date(x, format = "%Y%m%d")
}

db_connect <- function() {
  DBI::dbConnect(
    RMySQL::MySQL(),
    host = Sys.getenv("DB_HOST", Sys.getenv("MYSQL_HOST", "localhost")),
    port = as.integer(Sys.getenv("DB_PORT", Sys.getenv("MYSQL_PORT", "3306"))),
    dbname = Sys.getenv("DB_NAME", Sys.getenv("MYSQL_DB", "health s")),
    user = Sys.getenv("DB_USER", Sys.getenv("MYSQL_USER", "codex_ro")),
    password = Sys.getenv("DB_PASSWORD", Sys.getenv("MYSQL_PASSWORD", "codex"))
  )
}

read_claims <- function(con, table_name, drug_class) {
  ident <- DBI::dbQuoteIdentifier(con, table_name)
  sql <- paste0("SELECT `pid`, `claim_dt` FROM ", ident)
  out <- DBI::dbGetQuery(con, sql)
  if (nrow(out) == 0L) {
    return(tibble::tibble(pid = character(), drug_class = character(), claim_date = as.Date(character())))
  }
  tibble::as_tibble(out) %>%
    dplyr::transmute(
      pid = as.character(pid),
      drug_class = drug_class,
      claim_date = to_date(claim_dt)
    ) %>%
    dplyr::filter(!is.na(pid), !is.na(claim_date))
}

read_cross_class_days <- function() {
  message("Reading target-drug post-T0 claims from MySQL for cross-class initiation dates ...")
  con <- db_connect()
  on.exit(DBI::dbDisconnect(con), add = TRUE)

  cohort_ident <- DBI::dbQuoteIdentifier(con, "t1_ccw_cohort")
  cohort_sql <- paste0(
    "SELECT `人员编号` AS pid, `arm` AS assigned_group, ",
    "`t0_dt`, `actual_drug_dt`, `glp1ra_init_dt`, `sglt2i_init_dt` FROM ", cohort_ident
  )
  cohort <- tibble::as_tibble(DBI::dbGetQuery(con, cohort_sql)) %>%
    dplyr::mutate(
      pid = as.character(pid),
      assigned_group = toupper(trimws(as.character(assigned_group))),
      t0_date = to_date(t0_dt),
      actual_drug_date = to_date(actual_drug_dt),
      glp1ra_init_date = to_date(glp1ra_init_dt),
      sglt2i_init_date = to_date(sglt2i_init_dt)
    )

  claims <- dplyr::bind_rows(
    read_claims(con, "t1_ccw_glp1ra_claims_post_t0", "GLP1RA"),
    read_claims(con, "t1_ccw_sglt2i_claims_post_t0", "SGLT2I")
  )

  opposite_claims <- cohort %>%
    dplyr::select(pid, assigned_group, t0_date, actual_drug_date, glp1ra_init_date, sglt2i_init_date) %>%
    dplyr::left_join(claims, by = "pid") %>%
    dplyr::filter(
      !is.na(claim_date),
      !is.na(actual_drug_date),
      claim_date >= actual_drug_date,
      (assigned_group == "GLP1RA" & drug_class == "SGLT2I") |
        (assigned_group == "SGLT2I" & drug_class == "GLP1RA")
    ) %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(opposite_first_date = min(claim_date), .groups = "drop")

  out <- cohort %>%
    dplyr::left_join(opposite_claims, by = "pid") %>%
    dplyr::mutate(
      cross_class_day = as.integer(opposite_first_date - t0_date),
      same_day_dual = as.integer(!is.na(opposite_first_date) & opposite_first_date == actual_drug_date),
      same_day_glp_sglt_first = as.integer(!is.na(glp1ra_init_date) & !is.na(sglt2i_init_date) & glp1ra_init_date == sglt2i_init_date),
      dual_overlap_30d_db = as.integer(!is.na(glp1ra_init_date) & !is.na(sglt2i_init_date) &
        as.integer(glp1ra_init_date - t0_date) >= 0L & as.integer(glp1ra_init_date - t0_date) <= 30L &
        as.integer(sglt2i_init_date - t0_date) >= 0L & as.integer(sglt2i_init_date - t0_date) <= 30L)
    ) %>%
    dplyr::select(
      pid, assigned_group, t0_date, actual_drug_date, glp1ra_init_date, sglt2i_init_date,
      opposite_first_date, cross_class_day, same_day_dual, same_day_glp_sglt_first, dual_overlap_30d_db
    )

  write_utf8_csv(out, CROSS_DAYS_OUTFILE)
  out
}

build_patient_level <- function(dat, cross_days) {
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
      assigned_group = dplyr::case_when(
        exposure == 1L ~ "GLP1RA",
        exposure == 0L ~ "SGLT2I",
        TRUE ~ NA_character_
      ),
      initiator_class = dplyr::case_when(
        glp1ra_in_30d == 1L & sglt2i_in_30d == 0L ~ "GLP1RA",
        glp1ra_in_30d == 0L & sglt2i_in_30d == 1L ~ "SGLT2I",
        glp1ra_in_30d == 1L & sglt2i_in_30d == 1L ~ "dual_overlap",
        TRUE ~ "neither_or_unknown"
      ),
      dual_overlap_30d = as.integer(initiator_class == "dual_overlap"),
      ins_code = as.integer(factor(dplyr::coalesce(as.character(insurance_type), "missing"))),
      hosp_code = as.integer(factor(dplyr::coalesce(as.character(index_hospital_level), "missing"))),
      ins_f = factor(paste0("ins_", ins_code)),
      hosp_f = factor(paste0("hosp_", hosp_code))
    ) %>%
    dplyr::left_join(
      cross_days %>%
        dplyr::select(pid, opposite_first_date, cross_class_day, same_day_dual, same_day_glp_sglt_first, dual_overlap_30d_db),
      by = "pid"
    ) %>%
    dplyr::mutate(
      cross_class_day = dplyr::if_else(!is.na(cross_class_day) & cross_class_day >= 0L, cross_class_day, NA_integer_),
      same_day_dual = dplyr::coalesce(same_day_dual, 0L),
      same_day_glp_sglt_first = dplyr::coalesce(same_day_glp_sglt_first, 0L),
      dual_overlap_30d_db = dplyr::coalesce(dual_overlap_30d_db, 0L)
    ) %>%
    dplyr::filter(!is.na(exposure), !is.na(follow_end_day), follow_end_day > 0)
}

analysis_cohorts <- function(patient_level) {
  list(
    primary_exclude_same_day_dual = patient_level %>%
      dplyr::filter(same_day_dual != 1L) %>%
      dplyr::mutate(version_note = "Same-day dual initiators excluded for stable PP-hypothetical modeling; later/sequential opposite-class initiation artificially censored."),
    cleaner = patient_level %>%
      dplyr::filter(dual_overlap_30d != 1L, initiator_class %in% c("GLP1RA", "SGLT2I")) %>%
      dplyr::mutate(version_note = "All 30-day dual/overlap initiators excluded; later opposite-class initiation artificially censored.")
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
  list(raw = as.numeric(wobj$weights))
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
  tryCatch(
    stats::glm(formula, data = dat, family = stats::quasibinomial()),
    error = function(e) {
      structure(list(kind = "constant", value = mean(dat[[response_var]], na.rm = TRUE)), class = "constant_glm")
    }
  )
}

predict_prob <- function(fit, newdata) {
  if (inherits(fit, "constant_glm")) return(rep(pmin(pmax(fit$value, 1e-6), 1 - 1e-6), nrow(newdata)))
  p <- suppressWarnings(stats::predict(fit, newdata = newdata, type = "response"))
  if (anyNA(p)) {
    p[is.na(p)] <- mean(p, na.rm = TRUE)
  }
  pmin(pmax(p, 1e-6), 1 - 1e-6)
}

build_interval_panel <- function(dat, outcome_name, outcome_day_var, horizon_days, horizon_months, horizon_quarters, iptw) {
  cuts <- round(seq(0, horizon_days, length.out = horizon_quarters + 1L))
  base <- dat %>%
    dplyr::mutate(
      outcome = outcome_name,
      outcome_day = .data[[outcome_day_var]],
      valid_artificial_censor = as.integer(!is.na(cross_class_day) & cross_class_day >= 0L & cross_class_day <= follow_end_day & cross_class_day <= horizon_days),
      event_observed = as.integer(
        !is.na(outcome_day) &
          outcome_day <= follow_end_day &
          outcome_day <= horizon_days &
          (is.na(cross_class_day) | outcome_day <= cross_class_day)
      ),
      artificial_censor_observed = as.integer(
        valid_artificial_censor == 1L &
          event_observed == 0L
      ),
      regular_censor_observed = as.integer(
        event_observed == 0L &
          artificial_censor_observed == 0L &
          follow_end_day < horizon_days
      ),
      obs_time = dplyr::case_when(
        event_observed == 1L ~ pmin(outcome_day, follow_end_day, horizon_days),
        artificial_censor_observed == 1L ~ pmin(cross_class_day, follow_end_day, horizon_days),
        TRUE ~ pmin(follow_end_day, horizon_days)
      ),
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
      artificial_censored_interval = as.integer(artificial_censor_observed == 1L & cross_class_day > tstart & cross_class_day <= tstop),
      regular_censored_interval = as.integer(regular_censor_observed == 1L & follow_end_day > tstart & follow_end_day <= tstop),
      censored_interval = as.integer(artificial_censored_interval == 1L | regular_censored_interval == 1L),
      exposure_f = factor(exposure, levels = c(0, 1), labels = c("SGLT2I", "GLP1RA")),
      horizon_days = horizon_days,
      horizon_months = horizon_months
    ) %>%
    dplyr::filter(tstop > tstart)
}

fit_ipcw <- function(panel) {
  model_dat <- panel %>% dplyr::mutate(quarter_f = factor(quarter))
  num_formula <- safe_formula(model_dat, "censored_interval", c("exposure", "quarter_f"))
  den_formula <- safe_formula(model_dat, "censored_interval", c("exposure", "quarter_f", baseline_covariates()))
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

q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))

summarise_weight_panel <- function(panel, version_name) {
  patient_weights <- panel %>%
    dplyr::arrange(pid, quarter) %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(
      iptw_raw = dplyr::first(iptw_raw),
      ipcw_last = dplyr::last(ipcw_for_cox),
      composite_raw_last = dplyr::last(composite_raw),
      composite_trim_last = dplyr::last(composite_trimmed),
      .groups = "drop"
    )

  panel %>%
    dplyr::summarise(
      n_rows = dplyr::n(),
      n_patients = dplyr::n_distinct(pid),
      iptw_raw_min = min(iptw_raw, na.rm = TRUE),
      iptw_raw_p1 = q(iptw_raw, 0.01),
      iptw_raw_p5 = q(iptw_raw, 0.05),
      iptw_raw_median = stats::median(iptw_raw, na.rm = TRUE),
      iptw_raw_p95 = q(iptw_raw, 0.95),
      iptw_raw_p99 = q(iptw_raw, 0.99),
      iptw_raw_max = max(iptw_raw, na.rm = TRUE),
      iptw_raw_ess = ess(patient_weights$iptw_raw),
      ipcw_min = min(ipcw_for_cox, na.rm = TRUE),
      ipcw_p1 = q(ipcw_for_cox, 0.01),
      ipcw_p5 = q(ipcw_for_cox, 0.05),
      ipcw_median = stats::median(ipcw_for_cox, na.rm = TRUE),
      ipcw_p95 = q(ipcw_for_cox, 0.95),
      ipcw_p99 = q(ipcw_for_cox, 0.99),
      ipcw_max = max(ipcw_for_cox, na.rm = TRUE),
      ipcw_ess_patient_last = ess(patient_weights$ipcw_last),
      composite_raw_min = min(composite_raw, na.rm = TRUE),
      composite_raw_p1 = q(composite_raw, 0.01),
      composite_raw_p5 = q(composite_raw, 0.05),
      composite_raw_median = stats::median(composite_raw, na.rm = TRUE),
      composite_raw_p95 = q(composite_raw, 0.95),
      composite_raw_p99 = q(composite_raw, 0.99),
      composite_raw_max = max(composite_raw, na.rm = TRUE),
      composite_raw_ess_patient_last = ess(patient_weights$composite_raw_last),
      composite_trim_min = min(composite_trimmed, na.rm = TRUE),
      composite_trim_p1 = q(composite_trimmed, 0.01),
      composite_trim_p5 = q(composite_trimmed, 0.05),
      composite_trim_median = stats::median(composite_trimmed, na.rm = TRUE),
      composite_trim_p95 = q(composite_trimmed, 0.95),
      composite_trim_p99 = q(composite_trimmed, 0.99),
      composite_trim_max = max(composite_trimmed, na.rm = TRUE),
      composite_trim_lo = dplyr::first(composite_trim_lo),
      composite_trim_hi = dplyr::first(composite_trim_hi),
      composite_trimmed_low_n = sum(composite_raw < dplyr::first(composite_trim_lo), na.rm = TRUE),
      composite_trimmed_high_n = sum(composite_raw > dplyr::first(composite_trim_hi), na.rm = TRUE),
      composite_ess_rows = ess(composite_trimmed),
      composite_ess_patient_last = ess(patient_weights$composite_trim_last),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      version = version_name,
      outcome = dplyr::first(panel$outcome),
      horizon_days = dplyr::first(panel$horizon_days),
      horizon_months = dplyr::first(panel$horizon_months),
      .before = 1
    )
}

interval_diagnostics <- function(panel, version_name) {
  panel %>%
    dplyr::group_by(outcome, exposure_f, quarter) %>%
    dplyr::summarise(
      horizon_days = dplyr::first(horizon_days),
      horizon_months = dplyr::first(horizon_months),
      interval_start_day = min(tstart, na.rm = TRUE),
      interval_end_day = max(planned_tstop, na.rm = TRUE),
      n_rows = dplyr::n(),
      n_at_risk = dplyr::n_distinct(pid),
      n_events = sum(event_interval, na.rm = TRUE),
      n_artificial_censored = sum(artificial_censored_interval, na.rm = TRUE),
      n_regular_censored = sum(regular_censored_interval, na.rm = TRUE),
      n_censored = sum(censored_interval, na.rm = TRUE),
      artificial_censor_cumulative_n = sum(cumsum(artificial_censored_interval) > -1) * NA_real_,
      mean_ipcw = mean(ipcw_for_cox, na.rm = TRUE),
      mean_composite_trimmed = mean(composite_trimmed, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::group_by(outcome, exposure_f) %>%
    dplyr::arrange(quarter, .by_group = TRUE) %>%
    dplyr::mutate(
      artificial_censor_cumulative_n = cumsum(n_artificial_censored),
      regular_censor_cumulative_n = cumsum(n_regular_censored)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(version = version_name, .before = 1)
}

fit_one_outcome <- function(dat, version_name, outcome_name, outcome_day_var, horizon_spec, iptw) {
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
      version = version_name,
      outcome = outcome_name,
      horizon_days = dplyr::first(horizon_days),
      horizon_months = dplyr::first(horizon_months),
      n = dplyr::n_distinct(pid),
      n_glp1ra = dplyr::n_distinct(pid[exposure == 1L]),
      n_sglt2i = dplyr::n_distinct(pid[exposure == 0L]),
      events_total = sum(event_interval, na.rm = TRUE),
      events_glp1ra = sum(event_interval[exposure == 1L], na.rm = TRUE),
      events_sglt2i = sum(event_interval[exposure == 0L], na.rm = TRUE),
      artificial_censored_total = sum(artificial_censored_interval, na.rm = TRUE),
      artificial_censored_glp1ra = sum(artificial_censored_interval[exposure == 1L], na.rm = TRUE),
      artificial_censored_sglt2i = sum(artificial_censored_interval[exposure == 0L], na.rm = TRUE),
      regular_censored_total = sum(regular_censored_interval, na.rm = TRUE),
      regular_censored_glp1ra = sum(regular_censored_interval[exposure == 1L], na.rm = TRUE),
      regular_censored_sglt2i = sum(regular_censored_interval[exposure == 0L], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      sparse_flag = dplyr::case_when(
        events_total < 10 ~ "sparse_total_events_lt_10",
        events_glp1ra < 5 | events_sglt2i < 5 ~ "sparse_arm_events_lt_5",
        TRUE ~ "not_sparse"
      )
    )

  result <- dplyr::bind_cols(result_base, fit_cox(panel)) %>%
    dplyr::mutate(
      weight_method = "stabilized_iptw_x_stabilized_combined_regular_plus_artificial_ipcw_composite_trim_1_99",
      estimand_direction = "GLP1RA_vs_SGLT2I"
    )

  list(
    result = result,
    weights = summarise_weight_panel(panel, version_name),
    intervals = interval_diagnostics(panel, version_name)
  )
}

censoring_counts <- function(patient_level, cohorts) {
  version_counts <- lapply(names(cohorts), function(version_name) {
    dat <- cohorts[[version_name]]
    dplyr::bind_rows(lapply(seq_len(nrow(HORIZON_SPECS)), function(i) {
      hs <- HORIZON_SPECS[i, ]
      dat %>%
        dplyr::mutate(
          artificial_censor_within_horizon = as.integer(!is.na(cross_class_day) & cross_class_day <= hs$horizon_days & cross_class_day <= follow_end_day),
          artificial_censor_after_horizon = as.integer(!is.na(cross_class_day) & cross_class_day > hs$horizon_days),
          artificial_censor_after_observation = as.integer(!is.na(cross_class_day) & cross_class_day > follow_end_day)
        ) %>%
        dplyr::group_by(assigned_group) %>%
        dplyr::summarise(
          version = version_name,
          horizon_months = hs$horizon_months,
          horizon_days = hs$horizon_days,
          n = dplyr::n(),
          cross_class_any = sum(!is.na(cross_class_day), na.rm = TRUE),
          artificial_censor_within_horizon = sum(artificial_censor_within_horizon, na.rm = TRUE),
          artificial_censor_after_horizon = sum(artificial_censor_after_horizon, na.rm = TRUE),
          artificial_censor_after_observation = sum(artificial_censor_after_observation, na.rm = TRUE),
          same_day_dual_in_analysis_set = sum(same_day_dual == 1L, na.rm = TRUE),
          dual_overlap_30d_in_analysis_set = sum(dual_overlap_30d == 1L, na.rm = TRUE),
          .groups = "drop"
        )
    }))
  })

  flow <- tibble::tibble(
    version = "flow",
    horizon_months = NA_integer_,
    horizon_days = NA_integer_,
    assigned_group = "ALL",
    n = nrow(patient_level),
    cross_class_any = sum(!is.na(patient_level$cross_class_day), na.rm = TRUE),
    artificial_censor_within_horizon = NA_integer_,
    artificial_censor_after_horizon = NA_integer_,
    artificial_censor_after_observation = NA_integer_,
    same_day_dual_in_analysis_set = sum(patient_level$same_day_dual == 1L, na.rm = TRUE),
    dual_overlap_30d_in_analysis_set = sum(patient_level$dual_overlap_30d == 1L, na.rm = TRUE),
    same_day_dual_excluded_primary = sum(patient_level$same_day_dual == 1L, na.rm = TRUE),
    dual_overlap_30d_excluded_cleaner = sum(patient_level$dual_overlap_30d == 1L, na.rm = TRUE)
  )

  body <- dplyr::bind_rows(version_counts) %>%
    dplyr::mutate(
      same_day_dual_excluded_primary = ifelse(version == "primary_exclude_same_day_dual", sum(patient_level$same_day_dual == 1L, na.rm = TRUE), 0L),
      dual_overlap_30d_excluded_cleaner = ifelse(version == "cleaner", sum(patient_level$dual_overlap_30d == 1L, na.rm = TRUE), 0L)
    )

  dplyr::bind_rows(flow, body)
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
    c("MACE-H composite", "event_maceh_day")
  )
}

main <- function() {
  message("Reading T1 same-cohort main analysis input ...")
  dat <- read_main_input()
  cross_days <- read_cross_class_days()
  patient_level <- build_patient_level(dat, cross_days)
  cohorts <- analysis_cohorts(patient_level)

  message(
    "Same cohort: n = ", nrow(patient_level),
    " | GLP1RA = ", sum(patient_level$exposure == 1L),
    " | SGLT2I = ", sum(patient_level$exposure == 0L),
    " | cross-class any = ", sum(!is.na(patient_level$cross_class_day)),
    " | same-day dual = ", sum(patient_level$same_day_dual == 1L),
    " | 30d dual/overlap = ", sum(patient_level$dual_overlap_30d == 1L)
  )

  count_tbl <- censoring_counts(patient_level, cohorts)
  write_utf8_csv(count_tbl, CENSOR_COUNTS_OUTFILE)

  fits <- list()
  k <- 1L
  for (version_name in names(cohorts)) {
    analysis_dat <- cohorts[[version_name]]
    if (nrow(analysis_dat) == 0L || dplyr::n_distinct(analysis_dat$exposure) < 2L) {
      stop("Analysis cohort ", version_name, " has fewer than two exposure groups.")
    }
    message(
      "Fitting ", version_name, ": n = ", nrow(analysis_dat),
      " | GLP1RA = ", sum(analysis_dat$exposure == 1L),
      " | SGLT2I = ", sum(analysis_dat$exposure == 0L)
    )
    iptw <- fit_iptw(analysis_dat)
    for (i in seq_len(nrow(HORIZON_SPECS))) {
      hs <- HORIZON_SPECS[i, ]
      message("  Horizon ", hs$horizon_months, " months ...")
      for (spec in outcome_specs()) {
        fits[[k]] <- fit_one_outcome(analysis_dat, version_name, spec[[1]], spec[[2]], hs, iptw)
        k <- k + 1L
      }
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
  message("  ", INTERVAL_OUTFILE)
  message("  ", CENSOR_COUNTS_OUTFILE)
  message("  ", CROSS_DAYS_OUTFILE)
  print(results)
}

main()
