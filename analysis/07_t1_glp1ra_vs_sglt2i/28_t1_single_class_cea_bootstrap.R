#!/usr/bin/env Rscript

# T1 single-class initiator CEA joint QALY + cost bootstrap.
#
# Inputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_cea_cost_panel.csv
#
# Outputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_joint_qaly_cost_single_class_results.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_joint_qaly_cost_single_class_bootstrap_replicates.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_joint_qaly_cost_single_class_bootstrap_summary.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_cea_single_class_cohort_counts.csv
#
# Design:
#   This is the economic-analysis companion to the new single-class initiator
#   primary cohort. It excludes patients who initiated both GLP-1RA and SGLT2i
#   within the 30-day initiation window, refits the baseline PS and common CEA
#   IPCW in the retained cohort, and then estimates joint cost/QALY outputs.
#   Clinical HRs remain owned by script 25 or a separate clinical bootstrap.

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tidyr", "tibble", "WeightIt")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
INPUT_DIR <- file.path(PIPELINE_DIR, "input")
OUTPUT_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")
INPUT_MAIN_SINGLE_CLASS <- file.path(INPUT_DIR, "t1_same_cohort_main_analysis_input.csv")

RESULTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost_single_class_results.csv")
BOOT_REP_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost_single_class_bootstrap_replicates.csv")
BOOT_SUMMARY_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost_single_class_bootstrap_summary.csv")
COUNTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_single_class_cohort_counts.csv")

if (!nzchar(Sys.getenv("T1_CEA_JOINT_BOOTSTRAP_SEED"))) {
  Sys.setenv(T1_CEA_JOINT_BOOTSTRAP_SEED = "20260512")
}
if (!nzchar(Sys.getenv("T1_CEA_JOINT_BOOTSTRAP_B"))) {
  Sys.setenv(T1_CEA_JOINT_BOOTSTRAP_B = "0")
}
Sys.setenv(
  T1_CEA_JOINT_ANALYSIS_AUTORUN = "0",
  T1_CEA_QALY_ANALYSIS_AUTORUN = "0"
)

source(file.path(PIPELINE_DIR, "14_t1_cea_joint_qaly_cost_bootstrap.R"))

# The shared QALY script sourced through script 14 defines legacy bootstrap
# output names. Restore the single-class paths after sourcing shared helpers.
RESULTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost_single_class_results.csv")
BOOT_REP_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost_single_class_bootstrap_replicates.csv")
BOOT_SUMMARY_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost_single_class_bootstrap_summary.csv")
COUNTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_single_class_cohort_counts.csv")

build_single_class_patient_level <- function(dat) {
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
      initiator_class = dplyr::case_when(
        glp1ra_in_30d == 1L & sglt2i_in_30d == 0L ~ "GLP1RA_only",
        glp1ra_in_30d == 0L & sglt2i_in_30d == 1L ~ "SGLT2I_only",
        glp1ra_in_30d == 1L & sglt2i_in_30d == 1L ~ "dual_overlap",
        TRUE ~ "neither_or_unknown"
      ),
      original_assigned_group = actual_drug
    ) %>%
    dplyr::filter(initiator_class %in% c("GLP1RA_only", "SGLT2I_only")) %>%
    dplyr::mutate(
      exposure = dplyr::case_when(
        initiator_class == "GLP1RA_only" ~ 1L,
        initiator_class == "SGLT2I_only" ~ 0L,
        TRUE ~ NA_integer_
      ),
      actual_drug = dplyr::case_when(
        exposure == 1L ~ "GLP1RA",
        exposure == 0L ~ "SGLT2I",
        TRUE ~ actual_drug
      ),
      ins_code = as.integer(factor(dplyr::coalesce(as.character(insurance_type), "missing"))),
      hosp_code = as.integer(factor(dplyr::coalesce(as.character(index_hospital_level), "missing"))),
      ins_f = factor(paste0("ins_", ins_code)),
      hosp_f = factor(paste0("hosp_", hosp_code))
    ) %>%
    dplyr::filter(!is.na(exposure), !is.na(follow_end_day), follow_end_day > 0)
}

cohort_counts <- function(dat, single_class) {
  all_patient <- dat %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(
      assigned_group = first_non_missing(actual_drug),
      glp1ra_in_30d = as.integer(max(glp1ra_in_window, na.rm = TRUE) > 0),
      sglt2i_in_30d = as.integer(max(sglt2i_in_window, na.rm = TRUE) > 0),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      initiator_class = dplyr::case_when(
        glp1ra_in_30d == 1L & sglt2i_in_30d == 0L ~ "GLP1RA_only",
        glp1ra_in_30d == 0L & sglt2i_in_30d == 1L ~ "SGLT2I_only",
        glp1ra_in_30d == 1L & sglt2i_in_30d == 1L ~ "dual_overlap",
        TRUE ~ "neither_or_unknown"
      )
    )

  tibble::tibble(
    metric = c(
      "same_cohort_total",
      "same_cohort_glp1ra_assigned",
      "same_cohort_sglt2i_assigned",
      "dual_overlap_30d_excluded",
      "dual_overlap_assigned_glp1ra",
      "dual_overlap_assigned_sglt2i",
      "single_class_included_total",
      "single_class_glp1ra_only",
      "single_class_sglt2i_only"
    ),
    n = c(
      nrow(all_patient),
      sum(all_patient$assigned_group == "GLP1RA", na.rm = TRUE),
      sum(all_patient$assigned_group == "SGLT2I", na.rm = TRUE),
      sum(all_patient$initiator_class == "dual_overlap", na.rm = TRUE),
      sum(all_patient$initiator_class == "dual_overlap" & all_patient$assigned_group == "GLP1RA", na.rm = TRUE),
      sum(all_patient$initiator_class == "dual_overlap" & all_patient$assigned_group == "SGLT2I", na.rm = TRUE),
      nrow(single_class),
      sum(single_class$exposure == 1L, na.rm = TRUE),
      sum(single_class$exposure == 0L, na.rm = TRUE)
    )
  )
}

validate_single_class_counts <- function(patient_level) {
  n_total <- nrow(patient_level)
  n_glp <- sum(patient_level$exposure == 1L, na.rm = TRUE)
  n_sglt <- sum(patient_level$exposure == 0L, na.rm = TRUE)
  message("Single-class cohort: n=", n_total, " | GLP1RA=", n_glp, " | SGLT2I=", n_sglt)
  if (n_total != 1274L || n_glp != 183L || n_sglt != 1091L) {
    stop("Unexpected single-class cohort counts: n=", n_total, ", GLP1RA=", n_glp, ", SGLT2I=", n_sglt)
  }
}

main <- function() {
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  message("Reading T1 same-cohort main input ...")
  main_input <- read_main_input(INPUT_MAIN_SINGLE_CLASS)
  patient_level <- build_single_class_patient_level(main_input)
  validate_single_class_counts(patient_level)
  write_utf8_csv(cohort_counts(main_input, patient_level), COUNTS_OUTFILE)

  cost_panel_raw <- read_cost_panel() %>%
    validate_cost_panel() %>%
    coerce_cost_columns() %>%
    dplyr::filter(pid %in% patient_level$pid)
  n_cost_patients <- dplyr::n_distinct(cost_panel_raw$pid)
  message("Cost panel: rows=", nrow(cost_panel_raw), " | patients=", n_cost_patients)
  if (n_cost_patients != nrow(patient_level)) {
    stop("Cost panel patient count does not match single-class patient count.")
  }

  iptw <- fit_iptw(patient_level)
  message(
    "Effectiveness-style IPTW trim bounds for diagnostics only: ",
    signif(iptw$effectiveness_trim_lo, 4), " / ", signif(iptw$effectiveness_trim_hi, 4)
  )
  message("Joint CEA uses raw stabilized IPTW x raw interval IPCW, then horizon-specific composite truncation.")
  message("Joint CEA bootstrap B = ", JOINT_BOOTSTRAP_B, " | seed = ", JOINT_BOOTSTRAP_SEED)

  panel <- prepare_cea_panel(cost_panel_raw, patient_level, iptw)
  panel <- coerce_cost_columns(panel)
  panel <- fit_common_ipcw(panel)

  cost_results <- estimate_all_costs_joint(panel)
  qaly_results <- estimate_all_qaly(panel)$results
  point_results <- combine_cost_qaly(cost_results, qaly_results)
  write_utf8_csv(point_results, RESULTS_OUTFILE)

  bootstrap_reps <- run_joint_bootstrap(patient_level, cost_panel_raw)
  bootstrap_summary <- summarise_joint_bootstrap(bootstrap_reps, point_results)
  if (nrow(bootstrap_reps) > 0L) {
    write_utf8_csv(bootstrap_reps, BOOT_REP_OUTFILE)
    write_utf8_csv(bootstrap_summary, BOOT_SUMMARY_OUTFILE)
  } else {
    message("Bootstrap skipped; replicate and summary files were not overwritten.")
  }

  message("Single-class joint CEA outputs written:")
  message("  ", RESULTS_OUTFILE)
  message("  ", COUNTS_OUTFILE)
  if (nrow(bootstrap_reps) > 0L) {
    message("  ", BOOT_REP_OUTFILE)
    message("  ", BOOT_SUMMARY_OUTFILE)
  }

  print(
    point_results %>%
      dplyr::filter(
        cost_name %in% c("primary_disease_relevant_total", "all_cause_total"),
        horizon_quarters %in% c(4, 8),
        (horizon_quarters == 4L & abs(discount_rate - 0) < 1e-9) |
          (horizon_quarters == 8L & abs(discount_rate - 0.045) < 1e-9)
      )
  )
}

if (!identical(Sys.getenv("T1_SINGLE_CLASS_CEA_AUTORUN", "1"), "0")) {
  main()
}
