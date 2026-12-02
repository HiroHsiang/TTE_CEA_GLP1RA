# T1 CEA QALY analysis: recurrent-stroke-driven utility layer
#
# Inputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_ccw_main_analysis_input.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_cea_event_counts_activity_panel.csv
#
# Outputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_qaly_incremental_results.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_qaly_arm_quarter_means.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_qaly_health_state_days_qc.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_qaly_weight_diagnostics.csv
#   Optional bootstrap:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_qaly_bootstrap_replicates.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_qaly_bootstrap_summary.csv
#
# Design notes:
#   QALYs use the CEA common weights, not outcome-specific weights:
#     raw stabilized IPTW x raw interval IPCW, then one 1%/99% truncation of
#     the composite weight within each horizon.
#   Three-state utility model (all values from Zhou et al. 2023, Front Neurol,
#   PMID 37731850, EQ-5D-3L pooled estimates for ischemic stroke):
#     Stable (no recurrent stroke):             0.65  (6-month pooled utility)
#     Acute recurrent stroke (days 0-89):       0.42  (<=1-month pooled utility)
#     Chronic post-recurrent stroke (day 90+):  0.55  (3-month pooled utility)
#   The index stroke is not modeled as a utility transition — patients enter at
#   T0 (discharge) already in the stable state (0.65), consistent with the
#   established approach in the CORE Diabetes Model and published stroke CEA.
#   MACE-H utility penalties are intentionally not included in the main model.

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tidyr", "WeightIt", "tibble")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
INPUT_DIR <- file.path(PIPELINE_DIR, "input")
OUTPUT_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")
INPUT_MAIN <- file.path(INPUT_DIR, "t1_ccw_main_analysis_input.csv")
DEFAULT_QALY_PANEL_CSV <- file.path(INPUT_DIR, "t1_cea_event_counts_activity_panel.csv")

QALY_OUTPUT_SUFFIX <- Sys.getenv("T1_CEA_QALY_OUTPUT_SUFFIX", "")
OUT_PREFIX <- paste0(file.path(OUTPUT_DIR, "t1_cea_qaly"), QALY_OUTPUT_SUFFIX)
INCREMENTAL_OUTFILE <- paste0(OUT_PREFIX, "_incremental_results.csv")
ARM_QUARTER_OUTFILE <- paste0(OUT_PREFIX, "_arm_quarter_means.csv")
STATE_DAYS_QC_OUTFILE <- paste0(OUT_PREFIX, "_health_state_days_qc.csv")
WEIGHT_OUTFILE <- paste0(OUT_PREFIX, "_weight_diagnostics.csv")
BOOT_REP_OUTFILE <- paste0(OUT_PREFIX, "_bootstrap_replicates.csv")
BOOT_SUMMARY_OUTFILE <- paste0(OUT_PREFIX, "_bootstrap_summary.csv")

QALY_BOOTSTRAP_B <- as.integer(Sys.getenv("T1_CEA_QALY_BOOTSTRAP_B", "0"))
QALY_BOOTSTRAP_SEED <- as.integer(Sys.getenv("T1_CEA_QALY_BOOTSTRAP_SEED", "20260505"))
QALY_BOOTSTRAP_PROGRESS_EVERY <- as.integer(Sys.getenv("T1_CEA_QALY_BOOTSTRAP_PROGRESS_EVERY", "25"))
TRIM_PROBS <- as.numeric(strsplit(Sys.getenv("T1_CEA_TRIM_PROBS", "0.01,0.99"), ",")[[1]])
if (length(TRIM_PROBS) != 2L || any(is.na(TRIM_PROBS)) || TRIM_PROBS[1] >= TRIM_PROBS[2]) {
  stop("T1_CEA_TRIM_PROBS must contain two increasing probabilities, e.g. 0.01,0.99")
}

HORIZON_QUARTERS <- as.integer(strsplit(Sys.getenv("T1_CEA_QALY_HORIZON_QUARTERS", "8,4"), ",")[[1]])
DISCOUNT_RATES <- as.numeric(strsplit(Sys.getenv("T1_CEA_QALY_DISCOUNT_RATES", "0,0.045,0.05"), ",")[[1]])

# Three-state utility parameters — source: Zhou et al. 2023, Front Neurol
UTILITY_STABLE <- as.numeric(Sys.getenv(
  "T1_CEA_UTILITY_STABLE_POST_INDEX_STROKE_T2DM", "0.65"
))
UTILITY_ACUTE_RECURRENT <- as.numeric(Sys.getenv(
  "T1_CEA_UTILITY_ACUTE_RECURRENT_STROKE", "0.42"
))
UTILITY_CHRONIC_RECURRENT <- as.numeric(Sys.getenv(
  "T1_CEA_UTILITY_CHRONIC_RECURRENT_STROKE", "0.55"
))
# Boundary between acute and chronic post-recurrent-stroke phase (days)
ACUTE_DAYS <- as.numeric(Sys.getenv("T1_CEA_ACUTE_DAYS", "90"))
CONFIRMED_DEATH_DAY_COL <- Sys.getenv("T1_CEA_CONFIRMED_DEATH_DAY_COL", "")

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

panel_numeric_cols <- c(
  "quarter", "interval_start_day", "interval_end_day", "planned_days_in_interval",
  "observed_days_in_interval", "observed_fraction_in_interval",
  "is_observed_interval", "censored_interval"
)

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
    "n_healthcare_contacts_to_date", "deviation_day",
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
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      exposure = dplyr::case_when(
        actual_drug == "GLP1RA" ~ 1L,
        actual_drug == "SGLT2I" ~ 0L,
        TRUE ~ NA_integer_
      ),
      ins_code = as.integer(factor(dplyr::coalesce(as.character(insurance_type), "missing"))),
      hosp_code = as.integer(factor(dplyr::coalesce(as.character(index_hospital_level), "missing"))),
      ins_f = factor(paste0("ins_", ins_code)),
      hosp_f = factor(paste0("hosp_", hosp_code))
    ) %>%
    dplyr::filter(!is.na(exposure), !is.na(follow_end_day), follow_end_day > 0)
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

trim_weights <- function(w, probs = TRIM_PROBS) {
  qs <- stats::quantile(w, probs = probs, na.rm = TRUE, names = FALSE)
  list(
    weights = pmin(pmax(w, qs[1]), qs[2]),
    trim_lo = qs[1],
    trim_hi = qs[2]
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
  raw <- wobj$weights
  tw <- trim_weights(raw)
  list(
    raw = raw,
    effectiveness_trimmed = tw$weights,
    effectiveness_trim_lo = tw$trim_lo,
    effectiveness_trim_hi = tw$trim_hi
  )
}

safe_formula <- function(data, lhs, vars) {
  keep <- vars[vapply(vars, function(v) {
    if (grepl("^factor\\(|^I\\(", v)) return(TRUE)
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

read_qaly_panel <- function() {
  csv_path <- Sys.getenv("T1_CEA_QALY_PANEL_CSV", DEFAULT_QALY_PANEL_CSV)
  if (file.exists(csv_path)) {
    message("Reading QALY/event panel CSV: ", csv_path)
    return(utils::read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE))
  }
  stop(
    "QALY/event panel CSV not found: ", csv_path, "\n",
    "Run analysis/07_t1_glp1ra_vs_sglt2i/08_export_t1_cea_event_counts_activity_for_r.sql ",
    "and export the result to this path, or set T1_CEA_QALY_PANEL_CSV."
  )
}

validate_cea_panel <- function(panel) {
  required <- c(
    "pid", "actual_drug", "quarter", "interval_start_day", "interval_end_day",
    "planned_days_in_interval", "observed_days_in_interval",
    "observed_fraction_in_interval", "is_observed_interval", "censored_interval"
  )
  missing_cols <- setdiff(required, names(panel))
  if (length(missing_cols) > 0L) {
    stop("Missing columns in CEA panel: ", paste(missing_cols, collapse = ", "))
  }
  panel
}

prepare_cea_panel <- function(panel, patient_level, iptw) {
  event_cols <- c("event_stroke_recur_day")
  if (nzchar(CONFIRMED_DEATH_DAY_COL) && CONFIRMED_DEATH_DAY_COL %in% names(patient_level)) {
    event_cols <- c(event_cols, CONFIRMED_DEATH_DAY_COL)
  }

  iptw_df <- patient_level %>%
    dplyr::mutate(
      iptw_raw = iptw$raw,
      iptw_effectiveness_trimmed = iptw$effectiveness_trimmed
    ) %>%
    dplyr::select(
      pid, exposure, dplyr::all_of(baseline_covariates()),
      dplyr::all_of(event_cols), iptw_raw, iptw_effectiveness_trimmed
    )

  panel2 <- panel %>%
    dplyr::mutate(
      pid = as.character(pid),
      actual_drug = toupper(trimws(as.character(actual_drug)))
    )
  for (nm in intersect(panel_numeric_cols, names(panel2))) {
    panel2[[nm]] <- suppressWarnings(as.numeric(panel2[[nm]]))
  }

  panel2 <- panel2 %>% dplyr::left_join(iptw_df, by = "pid")
  if (any(is.na(panel2$exposure))) {
    stop("CEA panel contains pid values not found in patient-level main input.")
  }

  if (!("confirmed_death_day" %in% names(panel2))) {
    if (nzchar(CONFIRMED_DEATH_DAY_COL) && CONFIRMED_DEATH_DAY_COL %in% names(panel2)) {
      panel2 <- panel2 %>% dplyr::mutate(confirmed_death_day = .data[[CONFIRMED_DEATH_DAY_COL]])
    } else {
      panel2 <- panel2 %>% dplyr::mutate(confirmed_death_day = NA_real_)
    }
  }

  panel2 %>%
    dplyr::filter(is_observed_interval == 1L, observed_days_in_interval > 0) %>%
    dplyr::mutate(
      exposure_f = factor(exposure, levels = c(0, 1), labels = c("SGLT2I", "GLP1RA")),
      quarter = as.integer(quarter),
      censored_interval = as.integer(censored_interval),
      event_stroke_recur_day = as.numeric(event_stroke_recur_day),
      confirmed_death_day = as.numeric(confirmed_death_day)
    )
}

fit_common_ipcw <- function(panel) {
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
      ipcw_for_cea = dplyr::if_else(censored_interval == 1L, ipcw_prev, ipcw_cum),
      composite_raw = iptw_raw * ipcw_for_cea
    ) %>%
    dplyr::ungroup()
}

with_horizon_trim <- function(panel, horizon_quarters) {
  dat <- panel %>% dplyr::filter(quarter <= horizon_quarters)
  cw <- trim_weights(dat$composite_raw)
  dat %>%
    dplyr::mutate(
      composite_trimmed = cw$weights,
      composite_trim_lo = cw$trim_lo,
      composite_trim_hi = cw$trim_hi
    )
}

weighted_mean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

ess <- function(w) {
  w <- w[!is.na(w) & w > 0]
  if (length(w) == 0L) return(NA_real_)
  sum(w)^2 / sum(w^2)
}

discount_factor <- function(interval_start_day, interval_end_day, annual_rate) {
  mid_day <- (interval_start_day + interval_end_day) / 2
  1 / ((1 + annual_rate)^(mid_day / 365.25))
}

overlap_days <- function(start_day, end_day, window_start, window_end) {
  pmax(0, pmin(end_day, window_end) - pmax(start_day, window_start))
}

# add_stroke_clock_segments / qaly_from_stroke_clock_segments removed —
# superseded by the three-state model in add_qaly_health_state_days.

add_qaly_health_state_days <- function(panel) {
  # Three-state model (Zhou et al. 2023, Front Neurol, PMID 37731850):
  #   Stable (no recurrent stroke)          = UTILITY_STABLE (0.65)
  #   Acute recurrent (days 0 to ACUTE_DAYS-1 after event) = UTILITY_ACUTE_RECURRENT (0.42)
  #   Chronic post-recurrent (day ACUTE_DAYS+) = UTILITY_CHRONIC_RECURRENT (0.55)
  # Index stroke is NOT clocked — patients enter at T0 already in stable state.
  inf_day <- 1e9
  panel %>%
    dplyr::mutate(
      observed_end_day  = interval_start_day + observed_days_in_interval,
      stroke_day        = dplyr::if_else(is.na(event_stroke_recur_day), inf_day, event_stroke_recur_day),
      death_day         = dplyr::if_else(is.na(confirmed_death_day),    inf_day, confirmed_death_day),
      state_end_day     = pmin(observed_end_day, death_day),
      observed_fraction_safe = dplyr::if_else(
        observed_fraction_in_interval > 0, observed_fraction_in_interval, NA_real_
      ),
      # ── health-state day counts ──────────────────────────────────────────
      days_stable = overlap_days(
        interval_start_day, state_end_day, 0, stroke_day
      ),
      days_acute_recurrent_stroke = overlap_days(
        interval_start_day, state_end_day, stroke_day, stroke_day + ACUTE_DAYS
      ),
      days_chronic_recurrent_stroke = overlap_days(
        interval_start_day, state_end_day, stroke_day + ACUTE_DAYS, inf_day
      ),
      days_dead = pmax(0, observed_end_day - pmax(interval_start_day, death_day)),
      days_accounted = days_stable + days_acute_recurrent_stroke +
        days_chronic_recurrent_stroke + days_dead,
      # ── QALY ─────────────────────────────────────────────────────────────
      qaly_observed =
        days_stable               / 365.25 * UTILITY_STABLE +
        days_acute_recurrent_stroke  / 365.25 * UTILITY_ACUTE_RECURRENT +
        days_chronic_recurrent_stroke / 365.25 * UTILITY_CHRONIC_RECURRENT,
      qaly_prorated = qaly_observed / observed_fraction_safe
    )
}

estimate_qaly <- function(panel, horizon_quarters, discount_rate) {
  dat <- with_horizon_trim(panel, horizon_quarters) %>%
    add_qaly_health_state_days() %>%
    dplyr::mutate(
      qaly_discounted = qaly_prorated * discount_factor(interval_start_day, interval_end_day, discount_rate)
    )

  arm_quarter <- dat %>%
    dplyr::group_by(exposure_f, quarter) %>%
    dplyr::summarise(
      n_rows = dplyr::n(),
      n_patients = dplyr::n_distinct(pid),
      observed_fraction_mean = mean(observed_fraction_in_interval, na.rm = TRUE),
      mean_days_stable = weighted_mean(days_stable, composite_trimmed),
      mean_days_acute_recurrent_stroke = weighted_mean(days_acute_recurrent_stroke, composite_trimmed),
      mean_days_chronic_recurrent_stroke = weighted_mean(days_chronic_recurrent_stroke, composite_trimmed),
      mean_days_dead = weighted_mean(days_dead, composite_trimmed),
      mean_qaly_weighted = weighted_mean(qaly_discounted, composite_trimmed),
      mean_qaly_unweighted = mean(qaly_discounted, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      horizon_quarters = horizon_quarters,
      horizon_months = horizon_quarters * 3,
      discount_rate = discount_rate,
      utility_stable = UTILITY_STABLE,
      utility_acute_recurrent_stroke = UTILITY_ACUTE_RECURRENT,
      utility_chronic_recurrent_stroke = UTILITY_CHRONIC_RECURRENT,
      acute_stroke_days = ACUTE_DAYS,
      .before = 1
    )

  arm_totals <- arm_quarter %>%
    dplyr::group_by(exposure_f) %>%
    dplyr::summarise(cumulative_mean_qaly = sum(mean_qaly_weighted, na.rm = TRUE), .groups = "drop")

  glp <- arm_totals$cumulative_mean_qaly[arm_totals$exposure_f == "GLP1RA"]
  sgl <- arm_totals$cumulative_mean_qaly[arm_totals$exposure_f == "SGLT2I"]

  result <- tibble::tibble(
    horizon_quarters = horizon_quarters,
    horizon_months = horizon_quarters * 3,
    discount_rate = discount_rate,
    glp1ra_cumulative_mean_qaly = glp,
    sglt2i_cumulative_mean_qaly = sgl,
    incremental_qaly_glp1ra_minus_sglt2i = glp - sgl,
    utility_stable = UTILITY_STABLE,
    utility_acute_recurrent_stroke = UTILITY_ACUTE_RECURRENT,
    utility_chronic_recurrent_stroke = UTILITY_CHRONIC_RECURRENT,
    acute_stroke_days = ACUTE_DAYS,
    composite_trim_lo = dplyr::first(dat$composite_trim_lo),
    composite_trim_hi = dplyr::first(dat$composite_trim_hi),
    n_rows = nrow(dat),
    n_patients = dplyr::n_distinct(dat$pid),
    confirmed_death_day_col = dplyr::if_else(nzchar(CONFIRMED_DEATH_DAY_COL), CONFIRMED_DEATH_DAY_COL, NA_character_),
    n_confirmed_death_rows = sum(!is.na(dat$confirmed_death_day), na.rm = TRUE)
  )

  list(result = result, arm_quarter = arm_quarter, state_panel = dat)
}

estimate_all_qaly <- function(panel) {
  jobs <- tidyr::crossing(horizon_quarters = HORIZON_QUARTERS, discount_rate = DISCOUNT_RATES)
  fits <- lapply(seq_len(nrow(jobs)), function(i) {
    estimate_qaly(panel, jobs$horizon_quarters[[i]], jobs$discount_rate[[i]])
  })
  list(
    results = dplyr::bind_rows(lapply(fits, `[[`, "result")),
    arm_quarter = dplyr::bind_rows(lapply(fits, `[[`, "arm_quarter")),
    state_panel = dplyr::bind_rows(lapply(fits, `[[`, "state_panel"))
  )
}

state_days_qc <- function(panel) {
  add_qaly_health_state_days(panel) %>%
    dplyr::group_by(exposure_f, quarter) %>%
    dplyr::summarise(
      n_rows = dplyr::n(),
      n_patients = dplyr::n_distinct(pid),
      mean_observed_days = mean(observed_days_in_interval, na.rm = TRUE),
      mean_days_stable = mean(days_stable, na.rm = TRUE),
      mean_days_acute_recurrent_stroke = mean(days_acute_recurrent_stroke, na.rm = TRUE),
      mean_days_chronic_recurrent_stroke = mean(days_chronic_recurrent_stroke, na.rm = TRUE),
      mean_days_dead = mean(days_dead, na.rm = TRUE),
      max_abs_days_mismatch = max(abs(days_accounted - observed_days_in_interval), na.rm = TRUE),
      n_rows_with_recurrent_stroke_state = sum(days_acute_recurrent_stroke > 0 | days_chronic_recurrent_stroke > 0, na.rm = TRUE),
      .groups = "drop"
    )
}

weight_diagnostics <- function(panel) {
  dplyr::bind_rows(lapply(HORIZON_QUARTERS, function(hq) {
    dat <- with_horizon_trim(panel, hq)
    tibble::tibble(
      horizon_quarters = hq,
      horizon_months = hq * 3,
      n_rows = nrow(dat),
      n_patients = dplyr::n_distinct(dat$pid),
      iptw_raw_min = min(dat$iptw_raw, na.rm = TRUE),
      iptw_raw_mean = mean(dat$iptw_raw, na.rm = TRUE),
      iptw_raw_p99 = unname(stats::quantile(dat$iptw_raw, 0.99, na.rm = TRUE)),
      iptw_raw_max = max(dat$iptw_raw, na.rm = TRUE),
      iptw_raw_ess = ess(dplyr::distinct(dat, pid, iptw_raw)$iptw_raw),
      ipcw_min = min(dat$ipcw_for_cea, na.rm = TRUE),
      ipcw_mean = mean(dat$ipcw_for_cea, na.rm = TRUE),
      ipcw_p99 = unname(stats::quantile(dat$ipcw_for_cea, 0.99, na.rm = TRUE)),
      ipcw_max = max(dat$ipcw_for_cea, na.rm = TRUE),
      composite_raw_min = min(dat$composite_raw, na.rm = TRUE),
      composite_raw_mean = mean(dat$composite_raw, na.rm = TRUE),
      composite_raw_p99 = unname(stats::quantile(dat$composite_raw, 0.99, na.rm = TRUE)),
      composite_raw_max = max(dat$composite_raw, na.rm = TRUE),
      composite_trim_lo = dplyr::first(dat$composite_trim_lo),
      composite_trim_hi = dplyr::first(dat$composite_trim_hi),
      composite_trimmed_low_n = sum(dat$composite_raw < dplyr::first(dat$composite_trim_lo), na.rm = TRUE),
      composite_trimmed_high_n = sum(dat$composite_raw > dplyr::first(dat$composite_trim_hi), na.rm = TRUE),
      composite_trimmed_ess_rows = ess(dat$composite_trimmed)
    )
  }))
}

write_utf8_csv <- function(df, path) {
  utils::write.table(
    df, file = path, sep = ",", row.names = FALSE, col.names = TRUE,
    quote = TRUE, qmethod = "double", fileEncoding = "UTF-8"
  )
}

format_duration <- function(seconds) {
  seconds <- as.numeric(seconds)
  if (is.na(seconds) || seconds < 0) return("NA")
  hrs <- floor(seconds / 3600)
  mins <- floor((seconds %% 3600) / 60)
  secs <- round(seconds %% 60)
  if (hrs > 0) {
    sprintf("%dh %02dm %02ds", hrs, mins, secs)
  } else if (mins > 0) {
    sprintf("%dm %02ds", mins, secs)
  } else {
    sprintf("%ds", secs)
  }
}

bootstrap_patient_level <- function(patient_level) {
  idx <- sample(seq_len(nrow(patient_level)), size = nrow(patient_level), replace = TRUE)
  patient_level[idx, , drop = FALSE] %>%
    dplyr::mutate(
      original_pid = pid,
      pid = paste0(original_pid, "_bs", seq_len(dplyr::n()))
    )
}

bootstrap_panel <- function(panel, bs_patient_level) {
  map <- bs_patient_level %>% dplyr::select(pid, original_pid)
  panel %>%
    dplyr::inner_join(map, by = c("pid" = "original_pid"), relationship = "many-to-many") %>%
    dplyr::select(-pid) %>%
    dplyr::rename(pid = pid.y)
}

empty_qaly_bootstrap_rows <- function(b, error_message = NA_character_) {
  tidyr::crossing(horizon_quarters = HORIZON_QUARTERS, discount_rate = DISCOUNT_RATES) %>%
    dplyr::transmute(
      bootstrap_id = b,
      horizon_quarters,
      horizon_months = horizon_quarters * 3,
      discount_rate,
      glp1ra_cumulative_mean_qaly = NA_real_,
      sglt2i_cumulative_mean_qaly = NA_real_,
      incremental_qaly_glp1ra_minus_sglt2i = NA_real_,
      error = error_message
    )
}

fit_qaly_bootstrap_once <- function(patient_level, qaly_panel, b) {
  tryCatch({
    bs_patient <- bootstrap_patient_level(patient_level)
    if (dplyr::n_distinct(bs_patient$exposure) < 2L) {
      return(empty_qaly_bootstrap_rows(b, "Only one exposure group sampled"))
    }
    bs_panel <- bootstrap_panel(qaly_panel, bs_patient)
    iptw <- fit_iptw(bs_patient)
    panel <- prepare_cea_panel(bs_panel, bs_patient, iptw)
    panel <- fit_common_ipcw(panel)
    estimate_all_qaly(panel)$results %>%
      dplyr::transmute(
        bootstrap_id = b,
        horizon_quarters, horizon_months, discount_rate,
        glp1ra_cumulative_mean_qaly, sglt2i_cumulative_mean_qaly,
        incremental_qaly_glp1ra_minus_sglt2i,
        error = NA_character_
      )
  }, error = function(e) {
    empty_qaly_bootstrap_rows(b, conditionMessage(e))
  })
}

run_qaly_bootstrap <- function(patient_level, qaly_panel, b = QALY_BOOTSTRAP_B) {
  if (is.na(b) || b <= 0L) {
    message("QALY bootstrap skipped because T1_CEA_QALY_BOOTSTRAP_B <= 0.")
    return(empty_qaly_bootstrap_rows(NA_integer_, "bootstrap skipped") %>% dplyr::slice(0))
  }
  set.seed(QALY_BOOTSTRAP_SEED)
  reps <- vector("list", b)
  start_time <- Sys.time()
  for (i in seq_len(b)) {
    if (i == 1L || i %% QALY_BOOTSTRAP_PROGRESS_EVERY == 0L || i == b) {
      elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
      eta <- if (i > 1L) elapsed / i * (b - i) else NA_real_
      message(
        "QALY bootstrap replicate ", i, " / ", b,
        " | elapsed ", format_duration(elapsed),
        " | ETA ", format_duration(eta)
      )
    }
    reps[[i]] <- fit_qaly_bootstrap_once(patient_level, qaly_panel, i)
  }
  dplyr::bind_rows(reps)
}

summarise_qaly_bootstrap <- function(bootstrap_reps, point_results) {
  if (nrow(bootstrap_reps) == 0L) return(tibble::tibble())
  bootstrap_reps %>%
    dplyr::group_by(horizon_quarters, horizon_months, discount_rate) %>%
    dplyr::summarise(
      bootstrap_n = dplyr::n(),
      bootstrap_success_n = sum(!is.na(incremental_qaly_glp1ra_minus_sglt2i)),
      bootstrap_failure_n = sum(is.na(incremental_qaly_glp1ra_minus_sglt2i)),
      incremental_qaly_median = stats::median(incremental_qaly_glp1ra_minus_sglt2i, na.rm = TRUE),
      incremental_qaly_ci_low = unname(stats::quantile(incremental_qaly_glp1ra_minus_sglt2i, 0.025, na.rm = TRUE)),
      incremental_qaly_ci_high = unname(stats::quantile(incremental_qaly_glp1ra_minus_sglt2i, 0.975, na.rm = TRUE)),
      prob_qaly_gain = mean(incremental_qaly_glp1ra_minus_sglt2i > 0, na.rm = TRUE),
      incremental_qaly_bootstrap_p_sign = {
        x <- incremental_qaly_glp1ra_minus_sglt2i[!is.na(incremental_qaly_glp1ra_minus_sglt2i)]
        if (length(x) == 0L) {
          NA_real_
        } else {
          min(1, 2 * min((sum(x <= 0) + 1) / (length(x) + 1), (sum(x >= 0) + 1) / (length(x) + 1)))
        }
      },
      example_error = dplyr::first(stats::na.omit(error)),
      .groups = "drop"
    ) %>%
    dplyr::left_join(
      point_results %>%
        dplyr::select(
          horizon_quarters, horizon_months, discount_rate,
          point_incremental_qaly = incremental_qaly_glp1ra_minus_sglt2i,
          point_glp1ra_qaly = glp1ra_cumulative_mean_qaly,
          point_sglt2i_qaly = sglt2i_cumulative_mean_qaly
        ),
      by = c("horizon_quarters", "horizon_months", "discount_rate")
    )
}

main <- function() {
  message("Reading T1 main input ...")
  main_input <- read_main_input()
  patient_level <- build_patient_level(main_input)
  message(
    "Patient-level treatment-policy cohort: n = ", nrow(patient_level),
    " | GLP1RA = ", sum(patient_level$exposure == 1L, na.rm = TRUE),
    " | SGLT2I = ", sum(patient_level$exposure == 0L, na.rm = TRUE)
  )

  qaly_panel_raw <- validate_cea_panel(read_qaly_panel())
  message(
    "QALY/event panel rows = ", nrow(qaly_panel_raw),
    " | patients = ", dplyr::n_distinct(qaly_panel_raw$pid)
  )

  iptw <- fit_iptw(patient_level)
  message(
    "Effectiveness-style IPTW trim bounds for diagnostics only: ",
    signif(iptw$effectiveness_trim_lo, 4), " / ", signif(iptw$effectiveness_trim_hi, 4)
  )
  message("QALY CEA uses common raw IPTW x raw interval IPCW, then horizon-specific composite truncation.")
  message("Weight trimming probabilities: ", paste(TRIM_PROBS, collapse = ", "))
  if (!nzchar(CONFIRMED_DEATH_DAY_COL)) {
    message("No confirmed death day column supplied; main QALY model sets death-state days to 0.")
  }

  panel <- prepare_cea_panel(qaly_panel_raw, patient_level, iptw)
  panel <- fit_common_ipcw(panel)
  qaly <- estimate_all_qaly(panel)
  weights <- weight_diagnostics(panel)
  state_qc <- state_days_qc(panel)

  write_utf8_csv(qaly$results, INCREMENTAL_OUTFILE)
  write_utf8_csv(qaly$arm_quarter, ARM_QUARTER_OUTFILE)
  write_utf8_csv(state_qc, STATE_DAYS_QC_OUTFILE)
  write_utf8_csv(weights, WEIGHT_OUTFILE)

  bootstrap_reps <- run_qaly_bootstrap(patient_level, qaly_panel_raw)
  bootstrap_summary <- summarise_qaly_bootstrap(bootstrap_reps, qaly$results)
  if (nrow(bootstrap_reps) > 0L) {
    write_utf8_csv(bootstrap_reps, BOOT_REP_OUTFILE)
    write_utf8_csv(bootstrap_summary, BOOT_SUMMARY_OUTFILE)
  } else {
    message("QALY bootstrap output files not overwritten because bootstrap was skipped.")
  }

  message("QALY outputs written:")
  message("  ", INCREMENTAL_OUTFILE)
  message("  ", ARM_QUARTER_OUTFILE)
  message("  ", STATE_DAYS_QC_OUTFILE)
  message("  ", WEIGHT_OUTFILE)
  if (nrow(bootstrap_reps) > 0L) {
    message("  ", BOOT_REP_OUTFILE)
    message("  ", BOOT_SUMMARY_OUTFILE)
  }

  primary_view <- qaly$results %>%
    dplyr::filter(
      horizon_quarters %in% c(8, 4),
      (horizon_quarters == 4L & abs(discount_rate - 0) < 1e-9) |
        (horizon_quarters == 8L & abs(discount_rate - 0.045) < 1e-9)
    )
  print(primary_view)
  print(weights)
  print(state_qc)
}

if (sys.nframe() == 0L && !identical(Sys.getenv("T1_CEA_QALY_ANALYSIS_AUTORUN", "1"), "0")) {
  main()
}
