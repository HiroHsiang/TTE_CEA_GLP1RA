# T1 Table 2 baseline descriptive statistics.
#
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_initiator_balance.csv
#
# Outputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_baseline_table2.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_baseline_table2.md

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "tibble")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
TABLE_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")
CSV_OUT <- file.path(TABLE_DIR, "t1_baseline_table2.csv")
MD_OUT <- file.path(TABLE_DIR, "t1_baseline_table2.md")
BALANCE_IN <- file.path(TABLE_DIR, "t1_initiator_balance.csv")

Sys.setenv(T1_INITIATOR_AUTORUN = "0")
source(file.path(PIPELINE_DIR, "25_t1_initiator_iptw_ipcw.R"))
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

fmt_mean_sd <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return("NA")
  sprintf("%.1f +/- %.1f", mean(x), stats::sd(x))
}

fmt_median_iqr <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return("NA")
  q <- stats::quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
  sprintf("%.1f (%.1f-%.1f)", q[2], q[1], q[3])
}

fmt_n_pct <- function(x, denom) {
  n <- sum(x == 1, na.rm = TRUE)
  sprintf("%d (%.1f%%)", n, 100 * n / denom)
}

fmt_factor_level <- function(x, level, denom) {
  n <- sum(as.character(x) == level, na.rm = TRUE)
  sprintf("%d (%.1f%%)", n, 100 * n / denom)
}

get_smd <- function(balance, var) {
  if (!file.exists(BALANCE_IN)) return(NA_real_)
  if (var %in% balance$covariate) {
    return(balance$smd_unweighted[match(var, balance$covariate)])
  }
  prefix <- dplyr::case_when(
    var == "insurance_type" ~ "ins_f",
    var == "index_hospital_level" ~ "hosp_f",
    TRUE ~ paste0(var)
  )
  idx <- startsWith(balance$covariate, prefix)
  if (!any(idx)) return(NA_real_)
  mx <- balance$smd_unweighted[idx][which.max(abs(balance$smd_unweighted[idx]))]
  unname(mx)
}

format_smd <- function(x) {
  ifelse(is.na(x), "", sprintf("%.3f", x))
}

add_cont <- function(rows, dat, variable, label, formatter, balance) {
  rows[[length(rows) + 1L]] <- tibble::tibble(
    `Variable` = label,
    `GLP-1RA (n=183)` = formatter(dat[[variable]][dat$exposure == 1L]),
    `SGLT2i (n=1,091)` = formatter(dat[[variable]][dat$exposure == 0L]),
    `Standardized Mean Difference` = format_smd(get_smd(balance, variable))
  )
  rows
}

add_binary <- function(rows, dat, variable, label, balance) {
  n1 <- sum(dat$exposure == 1L)
  n0 <- sum(dat$exposure == 0L)
  rows[[length(rows) + 1L]] <- tibble::tibble(
    `Variable` = label,
    `GLP-1RA (n=183)` = fmt_n_pct(dat[[variable]][dat$exposure == 1L], n1),
    `SGLT2i (n=1,091)` = fmt_n_pct(dat[[variable]][dat$exposure == 0L], n0),
    `Standardized Mean Difference` = format_smd(get_smd(balance, variable))
  )
  rows
}

add_factor <- function(rows, dat, variable, label, balance) {
  levels_seen <- sort(unique(stats::na.omit(as.character(dat[[variable]]))))
  n1 <- sum(dat$exposure == 1L)
  n0 <- sum(dat$exposure == 0L)
  for (lv in levels_seen) {
    rows[[length(rows) + 1L]] <- tibble::tibble(
      `Variable` = paste0(label, ": ", lv),
      `GLP-1RA (n=183)` = fmt_factor_level(dat[[variable]][dat$exposure == 1L], lv, n1),
      `SGLT2i (n=1,091)` = fmt_factor_level(dat[[variable]][dat$exposure == 0L], lv, n0),
      `Standardized Mean Difference` = format_smd(get_smd(balance, variable))
    )
  }
  rows
}

main <- function() {
  dat <- read_main_input() %>%
    build_patient_level() %>%
    dplyr::filter(initiator_class %in% c("GLP1RA", "SGLT2I"))
  n_glp <- sum(dat$exposure == 1L)
  n_sglt <- sum(dat$exposure == 0L)
  if (n_glp != 183L || n_sglt != 1091L) {
    stop("Unexpected counts: GLP-1RA=", n_glp, " / SGLT2i=", n_sglt)
  }

  balance <- if (file.exists(BALANCE_IN)) {
    utils::read.csv(BALANCE_IN, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    tibble::tibble(covariate = character(), smd_unweighted = numeric())
  }

  rows <- list()
  rows <- add_cont(rows, dat, "age_at_t0", "Age at t0, years", fmt_mean_sd, balance)
  rows <- add_binary(rows, dat, "female", "Female", balance)
  rows <- add_factor(rows, dat, "insurance_type", "Insurance type", balance)
  rows <- add_factor(rows, dat, "index_hospital_level", "Index hospital level", balance)
  rows <- add_cont(rows, dat, "mii_score", "Medical intensity index score", fmt_mean_sd, balance)
  rows <- add_cont(rows, dat, "t2dm_dur_yr", "T2DM duration, years", fmt_mean_sd, balance)
  rows <- add_cont(rows, dat, "discharge_to_t0_days", "Discharge to t0, days", fmt_median_iqr, balance)

  binary_vars <- c(
    "cmb_hf", "cmb_cad", "cmb_hypertension", "cmb_pad", "cmb_ckd_any",
    "cmb_ckd_moderate", "cmb_ckd_severe", "cmb_dyslipidemia", "cmb_obesity",
    "cmb_diabetic_nephropathy", "cmb_diabetic_neuropathy", "cmb_pancreatitis_hx",
    "cmb_hypoglycemia_hx", "cmb_prior_stroke", "cmb_prior_mi", "cmb_cancer",
    "cmb_af_baseline", "cmb_gi_disease", "cmb_copd", "cmb_diabetic_retinopathy",
    "med_insulin_prior", "med_metformin_prior", "med_su_prior", "med_dpp4i_prior",
    "med_statin_prior", "med_acei_arb_prior", "med_ccb_prior", "med_diuretic_prior",
    "med_antiplatelet_prior", "med_anticoag_prior", "med_acarbose_prior",
    "med_betablocker_prior", "med_glitazone_prior", "med_glinide_prior"
  )
  for (v in binary_vars) rows <- add_binary(rows, dat, v, v, balance)
  rows <- add_cont(rows, dat, "n_hosp_prior_12m", "Hospitalizations in prior 12 months", fmt_median_iqr, balance)

  out <- dplyr::bind_rows(rows)
  utils::write.csv(out, CSV_OUT, row.names = FALSE)

  md <- c(
    "| Variable | GLP-1RA (n=183) | SGLT2i (n=1,091) | Standardized Mean Difference |",
    "|---|---:|---:|---:|",
    apply(out, 1, function(z) paste0("| ", paste(z, collapse = " | "), " |"))
  )
  writeLines(md, MD_OUT, useBytes = TRUE)
  message("cohort: GLP-1RA=", n_glp, " / SGLT2i=", n_sglt)
  message("Outputs:")
  message("  ", CSV_OUT)
  message("  ", MD_OUT)
}

main()
