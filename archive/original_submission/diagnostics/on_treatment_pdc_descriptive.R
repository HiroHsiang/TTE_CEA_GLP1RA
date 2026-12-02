#!/usr/bin/env Rscript

# T1 initiator on-treatment exposure persistence summary.
#
# Inputs:
#   input/t1_same_cohort_main_analysis_input.csv
#   outputs/tables/t1_on_treatment_pdc_patient_level.csv
#
# Outputs:
#   outputs/tables/t1_on_treatment_pdc_summary.csv
#   outputs/tables/t1_on_treatment_pdc_thresholds.csv
#   outputs/tables/t1_on_treatment_pdc_cross_class_summary.csv
#   outputs/tables/t1_on_treatment_pdc_cross_class_thresholds.csv
#   outputs/tables/t1_on_treatment_pdc_patient_level.csv
#
# Notes:
#   This descriptive table supports interpretation of the treatment-policy
#   estimand. It is not used for censoring, weighting, clinical HRs, cost, QALY,
#   ICER, or NMB.

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tibble")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

ROOT <- "analysis/07_t1_glp1ra_vs_sglt2i"
INPUT_MAIN <- file.path(ROOT, "input", "t1_same_cohort_main_analysis_input.csv")
PDC_PATIENT <- file.path(ROOT, "outputs", "tables", "t1_on_treatment_pdc_patient_level.csv")
OUT_DIR <- file.path(ROOT, "outputs", "tables")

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

read_main_minimal <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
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
  dat %>%
    dplyr::transmute(
      pid = as.character(pid),
      glp1ra_in_window = suppressWarnings(as.numeric(glp1ra_in_window)),
      sglt2i_in_window = suppressWarnings(as.numeric(sglt2i_in_window))
    )
}

fmt_stat <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(tibble::tibble(mean = NA_real_, sd = NA_real_, p25 = NA_real_, median = NA_real_, p75 = NA_real_))
  }
  qs <- stats::quantile(x, c(0.25, 0.50, 0.75), na.rm = TRUE, names = FALSE)
  tibble::tibble(mean = mean(x), sd = stats::sd(x), p25 = qs[1], median = qs[2], p75 = qs[3])
}

summarise_metric <- function(dat, metric_col, label) {
  dat %>%
    dplyr::group_by(analysis_group) %>%
    dplyr::summarise(
      n = dplyr::n(),
      fmt_stat(.data[[metric_col]]),
      .groups = "drop"
    ) %>%
    dplyr::mutate(metric = label, .before = 1)
}

threshold_summary <- function(dat) {
  dat %>%
    dplyr::group_by(analysis_group) %>%
    dplyr::summarise(
      n = dplyr::n(),
      assigned_pdc_ge_020_n = sum(assigned_pdc_ge_020 == 1, na.rm = TRUE),
      assigned_pdc_ge_020_pct = 100 * mean(assigned_pdc_ge_020 == 1, na.rm = TRUE),
      assigned_pdc_ge_040_n = sum(assigned_pdc_ge_040 == 1, na.rm = TRUE),
      assigned_pdc_ge_040_pct = 100 * mean(assigned_pdc_ge_040 == 1, na.rm = TRUE),
      assigned_pdc_ge_060_n = sum(assigned_pdc_ge_060 == 1, na.rm = TRUE),
      assigned_pdc_ge_060_pct = 100 * mean(assigned_pdc_ge_060 == 1, na.rm = TRUE),
      assigned_pdc_ge_080_n = sum(assigned_pdc_ge_080 == 1, na.rm = TRUE),
      assigned_pdc_ge_080_pct = 100 * mean(assigned_pdc_ge_080 == 1, na.rm = TRUE),
      assigned_no_claim_after_index_n = sum(assigned_no_claim_after_index == 1, na.rm = TRUE),
      assigned_no_claim_after_index_pct = 100 * mean(assigned_no_claim_after_index == 1, na.rm = TRUE),
      assigned_lt90_days_n = sum(assigned_last_coverage_proxy_lt90 == 1, na.rm = TRUE),
      assigned_lt90_days_pct = 100 * mean(assigned_last_coverage_proxy_lt90 == 1, na.rm = TRUE),
      assigned_lt180_days_n = sum(assigned_last_coverage_proxy_lt180 == 1, na.rm = TRUE),
      assigned_lt180_days_pct = 100 * mean(assigned_last_coverage_proxy_lt180 == 1, na.rm = TRUE),
      .groups = "drop"
    )
}

cross_threshold_summary <- function(dat) {
  dat %>%
    dplyr::group_by(analysis_group) %>%
    dplyr::summarise(
      n = dplyr::n(),
      any_other_class_use_n = sum(other_class_covered_days > 0, na.rm = TRUE),
      any_other_class_use_pct = 100 * mean(other_class_covered_days > 0, na.rm = TRUE),
      any_both_class_overlap_n = sum(both_class_overlap_days > 0, na.rm = TRUE),
      any_both_class_overlap_pct = 100 * mean(both_class_overlap_days > 0, na.rm = TRUE),
      .groups = "drop"
    )
}

main <- function() {
  if (!file.exists(PDC_PATIENT)) {
    stop("Missing all-initiator PDC patient-level file. Run script 26 first: ", PDC_PATIENT)
  }
  main_dat <- read_main_minimal(INPUT_MAIN)
  single_pids <- main_dat %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(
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
      )
    ) %>%
    dplyr::filter(initiator_class %in% c("GLP1RA", "SGLT2I"))

  patient <- utils::read.csv(PDC_PATIENT, stringsAsFactors = FALSE, check.names = FALSE) %>%
    dplyr::mutate(pid = as.character(pid)) %>%
    dplyr::inner_join(single_pids %>% dplyr::select(pid, initiator_class), by = "pid") %>%
    dplyr::mutate(
      analysis_group = dplyr::case_when(
        initiator_class == "GLP1RA" ~ "GLP-1RA",
        initiator_class == "SGLT2I" ~ "SGLT2i",
        TRUE ~ initiator_class
      )
    )

  n_total <- nrow(patient)
  n_glp <- sum(patient$analysis_group == "GLP-1RA")
  n_sglt <- sum(patient$analysis_group == "SGLT2i")
  message("PDC cohort: n=", n_total, " | GLP-1RA=", n_glp, " | SGLT2i=", n_sglt)
  if (n_total != 1274L || n_glp != 183L || n_sglt != 1091L) {
    stop("Unexpected PDC cohort counts.")
  }

  summary_metrics <- dplyr::bind_rows(
    summarise_metric(patient, "observable_days", "Observable days in 12-month window"),
    summarise_metric(patient, "assigned_class_covered_days", "Assigned-class covered days"),
    summarise_metric(patient, "assigned_class_pdc", "Assigned-class PDC"),
    summarise_metric(patient, "any_target_covered_days", "Any target-class covered days"),
    summarise_metric(patient, "any_target_pdc", "Any target-class PDC")
  )
  thresholds <- threshold_summary(patient)
  cross_metrics <- dplyr::bind_rows(
    summarise_metric(patient, "other_class_covered_days", "Other-class covered days"),
    summarise_metric(patient, "other_class_pdc", "Other-class PDC"),
    summarise_metric(patient, "both_class_overlap_days", "Both-class overlap days"),
    summarise_metric(patient, "both_class_overlap_pdc", "Both-class overlap PDC")
  )
  cross_thresholds <- cross_threshold_summary(patient)

  utils::write.csv(summary_metrics, file.path(OUT_DIR, "t1_on_treatment_pdc_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  utils::write.csv(thresholds, file.path(OUT_DIR, "t1_on_treatment_pdc_thresholds.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  utils::write.csv(cross_metrics, file.path(OUT_DIR, "t1_on_treatment_pdc_cross_class_summary.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  utils::write.csv(cross_thresholds, file.path(OUT_DIR, "t1_on_treatment_pdc_cross_class_thresholds.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  utils::write.csv(patient, file.path(OUT_DIR, "t1_on_treatment_pdc_patient_level.csv"), row.names = FALSE, fileEncoding = "UTF-8")

  message("Wrote PDC outputs to ", OUT_DIR)
}

main()
