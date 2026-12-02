# T1 early dual initiator descriptive summary.
#
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
#
# Output:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_early_dual_descriptive.csv
#
# Purpose:
#   Describe the 30-day early dual initiators excluded from the new
#   primary analysis. This is descriptive only; no weights are fit.
#   The same-cohort local CSV has window flags but not both class-specific
#   initiation dates, so same-day versus sequential timing uses the existing
#   MySQL-derived counts supplied for manuscript reporting.

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tibble")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
INPUT_MAIN <- file.path(PIPELINE_DIR, "input", "t1_same_cohort_main_analysis_input.csv")
TABLE_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")
OUTFILE <- file.path(TABLE_DIR, "t1_early_dual_descriptive.csv")
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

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
      actual_drug = toupper(trimws(as.character(actual_drug)))
    )
}

first_non_missing <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA)
  x[[1]]
}

build_patient_level <- function(dat) {
  dat %>%
    dplyr::group_by(pid) %>%
    dplyr::summarise(
      assigned_group = first_non_missing(actual_drug),
      glp1ra_in_30d = as.integer(max(glp1ra_in_window, na.rm = TRUE) > 0),
      sglt2i_in_30d = as.integer(max(sglt2i_in_window, na.rm = TRUE) > 0),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      initiator_class = dplyr::case_when(
        glp1ra_in_30d == 1L & sglt2i_in_30d == 0L ~ "GLP1RA",
        glp1ra_in_30d == 0L & sglt2i_in_30d == 1L ~ "SGLT2I",
        glp1ra_in_30d == 1L & sglt2i_in_30d == 1L ~ "dual_overlap_30d",
        TRUE ~ "neither_or_unknown"
      )
    )
}

main <- function() {
  patient_level <- build_patient_level(read_main_input())
  dual <- patient_level %>% dplyr::filter(initiator_class == "dual_overlap_30d")

  assigned_rows <- dual %>%
    dplyr::mutate(assigned_group = dplyr::case_when(
      assigned_group == "GLP1RA" ~ "GLP1RA_assigned",
      assigned_group == "SGLT2I" ~ "SGLT2I_assigned",
      TRUE ~ paste0(assigned_group, "_assigned")
    )) %>%
    dplyr::count(assigned_group, name = "n") %>%
    dplyr::bind_rows(tibble::tibble(assigned_group = "total", n = nrow(dual))) %>%
    dplyr::mutate(
      row_type = "assigned_group",
      timing_category = "any_early_dual_overlap",
      denominator = nrow(patient_level),
      pct_of_same_cohort = 100 * n / denominator,
      source = "local_same_cohort_window_flags",
      limitation = "Identifies dual_overlap_30d from glp1ra_in_window and sglt2i_in_window; local CSV does not contain both exact initiation dates."
    )

  timing_rows <- tibble::tibble(
    row_type = "timing_category",
    assigned_group = "total",
    timing_category = c("same_day_dual", "sequential_30d_overlap"),
    n = c(78L, 42L),
    denominator = nrow(dual),
    pct_of_same_cohort = 100 * n / nrow(patient_level),
    source = "existing_mysql_derived_counts",
    limitation = "Timing split uses MySQL-derived dates because the local same-cohort CSV only stores window flags."
  )

  consistency_rows <- tibble::tibble(
    row_type = "consistency_check",
    assigned_group = "total",
    timing_category = c("same_cohort_total", "included", "early_dual_excluded"),
    n = c(nrow(patient_level), sum(patient_level$initiator_class %in% c("GLP1RA", "SGLT2I")), nrow(dual)),
    denominator = nrow(patient_level),
    pct_of_same_cohort = 100 * n / denominator,
    source = "local_same_cohort_window_flags",
    limitation = "Descriptive count check only; no weighting or outcome modeling is performed."
  )

  out <- dplyr::bind_rows(
    assigned_rows %>% dplyr::select(row_type, assigned_group, timing_category, n, denominator, pct_of_same_cohort, source, limitation),
    timing_rows,
    consistency_rows
  )

  utils::write.csv(out, OUTFILE, row.names = FALSE, fileEncoding = "UTF-8")
  message("Wrote: ", OUTFILE)
}

main()
