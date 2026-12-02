# T1 CEA joint QALY + cost bootstrap
#
# Inputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_ccw_main_analysis_input.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_cea_cost_panel.csv
#
# Outputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_joint_qaly_cost_results.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_joint_qaly_cost_bootstrap_replicates.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_joint_qaly_cost_bootstrap_summary.csv
#
# Design notes:
#   This is the primary CEA synthesis layer. It estimates cost and QALY in the
#   same bootstrap replicate after fitting the same CEA common weights:
#     raw stabilized IPTW x raw interval IPCW, then one 1%/99% truncation of
#     the composite weight within each horizon.
#   The primary horizon is 12 months without discounting. The 24-month extended
#   sensitivity horizon uses 4.5% annual discounting, with 0% and 5% available
#   as discount-rate sensitivity analyses.

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tidyr", "tibble")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
INPUT_DIR <- file.path(PIPELINE_DIR, "input")
OUTPUT_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")
DEFAULT_COST_PANEL_CSV <- file.path(INPUT_DIR, "t1_cea_cost_panel.csv")

# Source the QALY script for the shared cohort reader, IPTW/IPCW, trimming,
# QALY health-state, bootstrap, and CSV helpers. The sourced script does not
# autorun when sourced.
source(file.path(PIPELINE_DIR, "13_t1_cea_qaly_analysis.R"))

JOINT_OUTPUT_SUFFIX <- Sys.getenv("T1_CEA_JOINT_OUTPUT_SUFFIX", "")
JOINT_OUT_PREFIX <- paste0(file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost"), JOINT_OUTPUT_SUFFIX)
JOINT_RESULTS_OUTFILE <- paste0(JOINT_OUT_PREFIX, "_results.csv")
JOINT_BOOT_REP_OUTFILE <- paste0(JOINT_OUT_PREFIX, "_bootstrap_replicates.csv")
JOINT_BOOT_SUMMARY_OUTFILE <- paste0(JOINT_OUT_PREFIX, "_bootstrap_summary.csv")

JOINT_BOOTSTRAP_B <- as.integer(Sys.getenv("T1_CEA_JOINT_BOOTSTRAP_B", "0"))
JOINT_BOOTSTRAP_SEED <- as.integer(Sys.getenv("T1_CEA_JOINT_BOOTSTRAP_SEED", "20260505"))
JOINT_BOOTSTRAP_PROGRESS_EVERY <- as.integer(Sys.getenv("T1_CEA_JOINT_BOOTSTRAP_PROGRESS_EVERY", "25"))
# Primary willingness-to-pay threshold = 2x China 2025 GDP per capita (99,665 CNY).
# Changed from 3x (298,995) to 2x (199,330) on 2026-06-21.
WTP_PER_QALY <- as.numeric(Sys.getenv("T1_CEA_WTP_PER_QALY", "199330"))

cost_definitions <- tibble::tribble(
  ~cost_name, ~cost_col, ~role,
  "primary_disease_relevant_total", "cea_primary_total_cost", "primary",
  "all_cause_total", "all_cause_total_cost", "key_companion",
  "primary_patient_borne_self_paid", "cea_primary_self_paid_cost", "patient_borne_sensitivity",
  "all_cause_patient_borne_self_paid", "all_cause_self_paid_cost", "patient_borne_sensitivity",
  "primary_payer_proxy", "cea_primary_payer_proxy_cost", "exploratory_qc",
  "all_cause_payer", "all_cause_payer_cost", "exploratory_qc",
  "study_drug_total", "study_drug_total_cost", "component",
  "other_antidiabetic_total", "other_antidiabetic_total_cost", "component",
  "cv_prevention_drug_total", "cv_prevention_drug_total_cost", "component",
  "recurrent_stroke_hosp_total", "recurrent_stroke_hosp_total_cost", "component",
  "hemorrhagic_stroke_hosp_total", "hemorrhagic_stroke_hosp_total_cost", "component",
  "mi_hosp_total", "mi_hosp_total_cost", "component",
  "hhf_hosp_total", "hhf_hosp_total_cost", "component",
  "noncv_hosp_total", "noncv_hosp_total_cost", "all_cause_component",
  "all_cause_outpatient_total", "all_cause_outpatient_total_cost", "all_cause_component"
)

read_cost_panel <- function() {
  csv_path <- Sys.getenv("T1_CEA_COST_PANEL_CSV", DEFAULT_COST_PANEL_CSV)
  if (file.exists(csv_path)) {
    message("Reading cost panel CSV: ", csv_path)
    return(utils::read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE))
  }
  stop(
    "Cost panel CSV not found: ", csv_path, "\n",
    "Run analysis/07_t1_glp1ra_vs_sglt2i/07_export_t1_cea_cost_panel_for_r.sql ",
    "and export the result to this path, or set T1_CEA_COST_PANEL_CSV."
  )
}

validate_cost_panel <- function(cost_panel) {
  required <- c(
    "pid", "actual_drug", "quarter", "interval_start_day", "interval_end_day",
    "planned_days_in_interval", "observed_days_in_interval",
    "observed_fraction_in_interval", "is_observed_interval", "censored_interval",
    cost_definitions$cost_col
  )
  missing_cols <- setdiff(required, names(cost_panel))
  if (length(missing_cols) > 0L) {
    stop("Missing columns in cost panel: ", paste(missing_cols, collapse = ", "))
  }
  cost_panel
}

coerce_cost_columns <- function(panel) {
  for (nm in intersect(cost_definitions$cost_col, names(panel))) {
    panel[[nm]] <- suppressWarnings(as.numeric(panel[[nm]]))
  }
  panel
}

estimate_one_cost_joint <- function(panel, cost_name, cost_col, role, horizon_quarters, discount_rate) {
  dat <- with_horizon_trim(panel, horizon_quarters) %>%
    dplyr::mutate(
      observed_fraction_safe = dplyr::if_else(observed_fraction_in_interval > 0, observed_fraction_in_interval, NA_real_),
      cost_raw = as.numeric(.data[[cost_col]]),
      cost_prorated = cost_raw / observed_fraction_safe,
      cost_discounted = cost_prorated * discount_factor(interval_start_day, interval_end_day, discount_rate)
    )

  arm_quarter <- dat %>%
    dplyr::group_by(exposure_f, quarter) %>%
    dplyr::summarise(
      mean_cost_weighted = weighted_mean(cost_discounted, composite_trimmed),
      .groups = "drop"
    )

  arm_totals <- arm_quarter %>%
    dplyr::group_by(exposure_f) %>%
    dplyr::summarise(cumulative_mean_cost = sum(mean_cost_weighted, na.rm = TRUE), .groups = "drop")

  glp <- arm_totals$cumulative_mean_cost[arm_totals$exposure_f == "GLP1RA"]
  sgl <- arm_totals$cumulative_mean_cost[arm_totals$exposure_f == "SGLT2I"]

  tibble::tibble(
    cost_name = cost_name,
    cost_col = cost_col,
    role = role,
    horizon_quarters = horizon_quarters,
    horizon_months = horizon_quarters * 3,
    discount_rate = discount_rate,
    glp1ra_cumulative_mean_cost = glp,
    sglt2i_cumulative_mean_cost = sgl,
    incremental_cost_glp1ra_minus_sglt2i = glp - sgl
  )
}

estimate_all_costs_joint <- function(panel) {
  jobs <- tidyr::crossing(
    cost_definitions,
    horizon_quarters = HORIZON_QUARTERS,
    discount_rate = DISCOUNT_RATES
  )
  dplyr::bind_rows(lapply(seq_len(nrow(jobs)), function(i) {
    estimate_one_cost_joint(
      panel = panel,
      cost_name = jobs$cost_name[[i]],
      cost_col = jobs$cost_col[[i]],
      role = jobs$role[[i]],
      horizon_quarters = jobs$horizon_quarters[[i]],
      discount_rate = jobs$discount_rate[[i]]
    )
  }))
}

combine_cost_qaly <- function(cost_results, qaly_results, wtp_per_qaly = WTP_PER_QALY) {
  cost_results %>%
    dplyr::left_join(
      qaly_results %>%
        dplyr::select(
          horizon_quarters, horizon_months, discount_rate,
          glp1ra_cumulative_mean_qaly, sglt2i_cumulative_mean_qaly,
          incremental_qaly_glp1ra_minus_sglt2i
        ),
      by = c("horizon_quarters", "horizon_months", "discount_rate")
    ) %>%
    dplyr::mutate(
      wtp_per_qaly = wtp_per_qaly,
      icer_cost_per_qaly = dplyr::if_else(
        !is.na(incremental_qaly_glp1ra_minus_sglt2i) &
          abs(incremental_qaly_glp1ra_minus_sglt2i) > 1e-12,
        incremental_cost_glp1ra_minus_sglt2i / incremental_qaly_glp1ra_minus_sglt2i,
        NA_real_
      ),
      incremental_net_benefit =
        wtp_per_qaly * incremental_qaly_glp1ra_minus_sglt2i -
        incremental_cost_glp1ra_minus_sglt2i,
      quadrant = dplyr::case_when(
        incremental_cost_glp1ra_minus_sglt2i < 0 & incremental_qaly_glp1ra_minus_sglt2i > 0 ~ "dominant_cost_saving_qaly_gain",
        incremental_cost_glp1ra_minus_sglt2i >= 0 & incremental_qaly_glp1ra_minus_sglt2i > 0 ~ "more_effective_more_costly",
        incremental_cost_glp1ra_minus_sglt2i < 0 & incremental_qaly_glp1ra_minus_sglt2i <= 0 ~ "less_effective_less_costly",
        incremental_cost_glp1ra_minus_sglt2i >= 0 & incremental_qaly_glp1ra_minus_sglt2i <= 0 ~ "dominated_more_costly_qaly_loss",
        TRUE ~ NA_character_
      )
    )
}

empty_joint_bootstrap_rows <- function(b, error_message = NA_character_) {
  tidyr::crossing(
    cost_definitions,
    horizon_quarters = HORIZON_QUARTERS,
    discount_rate = DISCOUNT_RATES
  ) %>%
    dplyr::transmute(
      bootstrap_id = b,
      cost_name,
      cost_col,
      role,
      horizon_quarters,
      horizon_months = horizon_quarters * 3,
      discount_rate,
      glp1ra_cumulative_mean_cost = NA_real_,
      sglt2i_cumulative_mean_cost = NA_real_,
      incremental_cost_glp1ra_minus_sglt2i = NA_real_,
      glp1ra_cumulative_mean_qaly = NA_real_,
      sglt2i_cumulative_mean_qaly = NA_real_,
      incremental_qaly_glp1ra_minus_sglt2i = NA_real_,
      wtp_per_qaly = WTP_PER_QALY,
      icer_cost_per_qaly = NA_real_,
      incremental_net_benefit = NA_real_,
      quadrant = NA_character_,
      error = error_message
    )
}

fit_joint_bootstrap_once <- function(patient_level, cost_panel, b) {
  tryCatch({
    bs_patient <- bootstrap_patient_level(patient_level)
    if (dplyr::n_distinct(bs_patient$exposure) < 2L) {
      return(empty_joint_bootstrap_rows(b, "Only one exposure group sampled"))
    }
    bs_cost <- bootstrap_panel(cost_panel, bs_patient)
    iptw <- fit_iptw(bs_patient)
    panel <- prepare_cea_panel(bs_cost, bs_patient, iptw)
    panel <- coerce_cost_columns(panel)
    panel <- fit_common_ipcw(panel)

    cost_results <- estimate_all_costs_joint(panel)
    qaly_results <- estimate_all_qaly(panel)$results

    combine_cost_qaly(cost_results, qaly_results) %>%
      dplyr::mutate(bootstrap_id = b, error = NA_character_, .before = 1)
  }, error = function(e) {
    empty_joint_bootstrap_rows(b, conditionMessage(e))
  })
}

run_joint_bootstrap <- function(patient_level, cost_panel, b = JOINT_BOOTSTRAP_B) {
  if (is.na(b) || b <= 0L) {
    message("Joint CEA bootstrap skipped because T1_CEA_JOINT_BOOTSTRAP_B <= 0.")
    return(empty_joint_bootstrap_rows(NA_integer_, "bootstrap skipped") %>% dplyr::slice(0))
  }
  set.seed(JOINT_BOOTSTRAP_SEED)
  reps <- vector("list", b)
  start_time <- Sys.time()
  for (i in seq_len(b)) {
    if (i == 1L || i %% JOINT_BOOTSTRAP_PROGRESS_EVERY == 0L || i == b) {
      elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
      eta <- if (i > 1L) elapsed / i * (b - i) else NA_real_
      message(
        "Joint CEA bootstrap replicate ", i, " / ", b,
        " | elapsed ", format_duration(elapsed),
        " | ETA ", format_duration(eta)
      )
    }
    reps[[i]] <- fit_joint_bootstrap_once(patient_level, cost_panel, i)
  }
  dplyr::bind_rows(reps)
}

sign_p <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  min(1, 2 * min((sum(x <= 0) + 1) / (length(x) + 1), (sum(x >= 0) + 1) / (length(x) + 1)))
}

summarise_joint_bootstrap <- function(bootstrap_reps, point_results) {
  if (nrow(bootstrap_reps) == 0L) return(tibble::tibble())
  bootstrap_reps %>%
    dplyr::group_by(cost_name, cost_col, role, horizon_quarters, horizon_months, discount_rate, wtp_per_qaly) %>%
    dplyr::summarise(
      bootstrap_n = dplyr::n(),
      bootstrap_success_n = sum(is.na(error)),
      bootstrap_failure_n = sum(!is.na(error)),
      incremental_cost_median = stats::median(incremental_cost_glp1ra_minus_sglt2i, na.rm = TRUE),
      incremental_cost_ci_low = unname(stats::quantile(incremental_cost_glp1ra_minus_sglt2i, 0.025, na.rm = TRUE)),
      incremental_cost_ci_high = unname(stats::quantile(incremental_cost_glp1ra_minus_sglt2i, 0.975, na.rm = TRUE)),
      incremental_qaly_median = stats::median(incremental_qaly_glp1ra_minus_sglt2i, na.rm = TRUE),
      incremental_qaly_ci_low = unname(stats::quantile(incremental_qaly_glp1ra_minus_sglt2i, 0.025, na.rm = TRUE)),
      incremental_qaly_ci_high = unname(stats::quantile(incremental_qaly_glp1ra_minus_sglt2i, 0.975, na.rm = TRUE)),
      icer_median = stats::median(icer_cost_per_qaly, na.rm = TRUE),
      icer_ci_low = unname(stats::quantile(icer_cost_per_qaly, 0.025, na.rm = TRUE)),
      icer_ci_high = unname(stats::quantile(icer_cost_per_qaly, 0.975, na.rm = TRUE)),
      inb_median = stats::median(incremental_net_benefit, na.rm = TRUE),
      inb_ci_low = unname(stats::quantile(incremental_net_benefit, 0.025, na.rm = TRUE)),
      inb_ci_high = unname(stats::quantile(incremental_net_benefit, 0.975, na.rm = TRUE)),
      prob_cost_saving = mean(incremental_cost_glp1ra_minus_sglt2i < 0, na.rm = TRUE),
      prob_qaly_gain = mean(incremental_qaly_glp1ra_minus_sglt2i > 0, na.rm = TRUE),
      prob_cost_effective_at_wtp = mean(incremental_net_benefit > 0, na.rm = TRUE),
      inb_bootstrap_p_sign = sign_p(incremental_net_benefit),
      example_error = dplyr::first(stats::na.omit(error)),
      .groups = "drop"
    ) %>%
    dplyr::left_join(
      point_results %>%
        dplyr::select(
          cost_name, cost_col, role, horizon_quarters, horizon_months, discount_rate, wtp_per_qaly,
          point_incremental_cost = incremental_cost_glp1ra_minus_sglt2i,
          point_glp1ra_cost = glp1ra_cumulative_mean_cost,
          point_sglt2i_cost = sglt2i_cumulative_mean_cost,
          point_incremental_qaly = incremental_qaly_glp1ra_minus_sglt2i,
          point_glp1ra_qaly = glp1ra_cumulative_mean_qaly,
          point_sglt2i_qaly = sglt2i_cumulative_mean_qaly,
          point_icer = icer_cost_per_qaly,
          point_inb = incremental_net_benefit,
          point_quadrant = quadrant
        ),
      by = c("cost_name", "cost_col", "role", "horizon_quarters", "horizon_months", "discount_rate", "wtp_per_qaly")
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

  cost_panel_raw <- read_cost_panel() %>% validate_cost_panel() %>% coerce_cost_columns()
  message(
    "Cost/QALY unified panel rows = ", nrow(cost_panel_raw),
    " | patients = ", dplyr::n_distinct(cost_panel_raw$pid)
  )

  iptw <- fit_iptw(patient_level)
  message(
    "Effectiveness-style IPTW trim bounds for diagnostics only: ",
    signif(iptw$effectiveness_trim_lo, 4), " / ", signif(iptw$effectiveness_trim_hi, 4)
  )
  message("Joint CEA uses common raw IPTW x raw interval IPCW, then horizon-specific composite truncation.")
  message("WTP per QALY = ", WTP_PER_QALY)

  panel <- prepare_cea_panel(cost_panel_raw, patient_level, iptw)
  panel <- coerce_cost_columns(panel)
  panel <- fit_common_ipcw(panel)

  cost_results <- estimate_all_costs_joint(panel)
  qaly_results <- estimate_all_qaly(panel)$results
  point_results <- combine_cost_qaly(cost_results, qaly_results)
  write_utf8_csv(point_results, JOINT_RESULTS_OUTFILE)

  bootstrap_reps <- run_joint_bootstrap(patient_level, cost_panel_raw)
  bootstrap_summary <- summarise_joint_bootstrap(bootstrap_reps, point_results)
  if (nrow(bootstrap_reps) > 0L) {
    write_utf8_csv(bootstrap_reps, JOINT_BOOT_REP_OUTFILE)
    write_utf8_csv(bootstrap_summary, JOINT_BOOT_SUMMARY_OUTFILE)
  } else {
    message("Joint bootstrap output files not overwritten because bootstrap was skipped.")
  }

  message("Joint CEA outputs written:")
  message("  ", JOINT_RESULTS_OUTFILE)
  if (nrow(bootstrap_reps) > 0L) {
    message("  ", JOINT_BOOT_REP_OUTFILE)
    message("  ", JOINT_BOOT_SUMMARY_OUTFILE)
  }

  primary_view <- point_results %>%
    dplyr::filter(
      cost_name %in% c("primary_disease_relevant_total", "all_cause_total"),
      horizon_quarters %in% c(8, 4),
      (horizon_quarters == 4L & abs(discount_rate - 0) < 1e-9) |
        (horizon_quarters == 8L & abs(discount_rate - 0.045) < 1e-9)
    )
  print(primary_view)
}

if (sys.nframe() == 0L && !identical(Sys.getenv("T1_CEA_JOINT_ANALYSIS_AUTORUN", "1"), "0")) {
  main()
}
