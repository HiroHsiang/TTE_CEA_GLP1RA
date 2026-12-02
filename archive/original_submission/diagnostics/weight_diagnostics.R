# T1 weight diagnostic index.
#
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_initiator_*.csv
#
# Upstream:
#   25_t1_initiator_iptw_ipcw.R
#
# Output:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_weight_diagnostic.csv
#
# Purpose:
#   Reviewer-facing diagnostic index for the new primary initiator
#   analysis (n = 1,274). This script reuses the cohort definition
#   and weight summaries from script 25, and harmonizes them in the same spirit
#   as script 17.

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
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

WEIGHT_INFILE <- file.path(TABLE_DIR, "t1_initiator_iptw_ipcw_weight_summary.csv")
BALANCE_INFILE <- file.path(TABLE_DIR, "t1_initiator_balance_summary.csv")
COUNTS_INFILE <- file.path(TABLE_DIR, "t1_initiator_cohort_counts.csv")
OUTFILE <- file.path(TABLE_DIR, "t1_weight_diagnostic.csv")

num <- function(x) suppressWarnings(as.numeric(x))

read_csv_required <- function(path) {
  if (!file.exists(path)) stop("Required input not found: ", path)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

first_col <- function(dat, candidates) {
  hit <- intersect(candidates, names(dat))
  if (length(hit) == 0L) return(rep(NA_real_, nrow(dat)))
  dat[[hit[[1]]]]
}

ess_ratio <- function(ess, n) {
  out <- num(ess) / num(n)
  ifelse(is.finite(out), out, NA_real_)
}

standardize_weight_rows <- function(dat) {
  specs <- tibble::tribble(
    ~weight_type, ~mean_cols, ~sd_cols, ~min_cols, ~p1_cols, ~p25_cols, ~median_cols, ~p75_cols, ~p99_cols, ~max_cols, ~ess_cols, ~lo_cols, ~hi_cols,
    "raw_stabilized_iptw", c("iptw_raw_mean"), c("iptw_raw_sd"), c("iptw_raw_min"), c("iptw_raw_p1"), c("iptw_raw_p25"), c("iptw_raw_median"), c("iptw_raw_p75"), c("iptw_raw_p99"), c("iptw_raw_max"), c("iptw_raw_ess"), c("iptw_raw_lo"), c("iptw_raw_hi"),
    "raw_interval_ipcw", c("ipcw_mean"), c("ipcw_sd"), c("ipcw_min"), c("ipcw_p1"), c("ipcw_p25"), c("ipcw_median"), c("ipcw_p75"), c("ipcw_p99"), c("ipcw_max"), c("ipcw_ess_patient_last"), c("ipcw_lo"), c("ipcw_hi"),
    "raw_composite_iptw_x_ipcw", c("composite_raw_mean"), c("composite_raw_sd"), c("composite_raw_min"), c("composite_raw_p1"), c("composite_raw_p25"), c("composite_raw_median"), c("composite_raw_p75"), c("composite_raw_p99"), c("composite_raw_max"), c("composite_ess_rows"), c("composite_raw_lo"), c("composite_raw_hi"),
    "trimmed_composite_iptw_x_ipcw", c("composite_trim_mean"), c("composite_trim_sd"), c("composite_trim_min"), c("composite_trim_p1"), c("composite_trim_p25"), c("composite_trim_median"), c("composite_trim_p75"), c("composite_trim_p99"), c("composite_trim_max"), c("composite_ess_patient_last", "composite_ess_rows"), c("composite_trim_lo"), c("composite_trim_hi")
  )

  dplyr::bind_rows(lapply(seq_len(nrow(specs)), function(i) {
    sp <- specs[i, ]
    n <- num(first_col(dat, c("n_patients", "n")))
    tibble::tibble(
      diagnostic_domain = "weight_distribution",
      analysis_population = "initiator",
      analysis_layer = "clinical_iptw_ipcw",
      source_file = basename(WEIGHT_INFILE),
      outcome = as.character(first_col(dat, "outcome")),
      horizon_days = num(first_col(dat, "horizon_days")),
      horizon_months = num(first_col(dat, "horizon_months")),
      n_patients = n,
      n_rows = num(first_col(dat, "n_rows")),
      weight_type = sp$weight_type,
      mean = num(first_col(dat, unlist(sp$mean_cols))),
      sd = num(first_col(dat, unlist(sp$sd_cols))),
      min = num(first_col(dat, unlist(sp$min_cols))),
      p1 = num(first_col(dat, unlist(sp$p1_cols))),
      p25 = num(first_col(dat, unlist(sp$p25_cols))),
      median = num(first_col(dat, unlist(sp$median_cols))),
      p75 = num(first_col(dat, unlist(sp$p75_cols))),
      p99 = num(first_col(dat, unlist(sp$p99_cols))),
      max = num(first_col(dat, unlist(sp$max_cols))),
      ess = num(first_col(dat, unlist(sp$ess_cols))),
      ess_ratio = ess_ratio(first_col(dat, unlist(sp$ess_cols)), n),
      trim_low = num(first_col(dat, unlist(sp$lo_cols))),
      trim_high = num(first_col(dat, unlist(sp$hi_cols))),
      trimmed_low_n = if (sp$weight_type == "trimmed_composite_iptw_x_ipcw") num(first_col(dat, "composite_trimmed_low_n")) else NA_real_,
      trimmed_high_n = if (sp$weight_type == "trimmed_composite_iptw_x_ipcw") num(first_col(dat, "composite_trimmed_high_n")) else NA_real_,
      trimmed_low_pct = if (sp$weight_type == "trimmed_composite_iptw_x_ipcw") num(first_col(dat, "composite_trimmed_low_pct")) else NA_real_,
      trimmed_high_pct = if (sp$weight_type == "trimmed_composite_iptw_x_ipcw") num(first_col(dat, "composite_trimmed_high_pct")) else NA_real_,
      diagnostic_note = "Weights follow script 25: stabilized IPTW x interval IPCW, composite 1%/99% truncation."
    )
  })) %>%
    dplyr::filter(!(is.na(mean) & is.na(min) & is.na(p99) & is.na(max) & is.na(ess)))
}

cohort_rows <- function(counts) {
  total_n <- counts$n[counts$metric == "included_total"]
  glp_n <- counts$n[counts$metric == "glp1ra"]
  sglt_n <- counts$n[counts$metric == "sglt2i"]
  dual_n <- counts$n[counts$metric == "dual_overlap_30d_excluded"]

  tibble::tibble(
    diagnostic_domain = "cohort_size",
    analysis_population = "initiator",
    analysis_layer = "clinical_iptw_ipcw",
    source_file = basename(COUNTS_INFILE),
    outcome = NA_character_,
    horizon_days = NA_real_,
    horizon_months = NA_real_,
    n_patients = num(total_n),
    n_rows = NA_real_,
    weight_type = "not_applicable",
    mean = NA_real_, sd = NA_real_, min = NA_real_, p1 = NA_real_,
    p25 = NA_real_, median = NA_real_, p75 = NA_real_, p99 = NA_real_,
    max = NA_real_, ess = NA_real_, ess_ratio = NA_real_,
    trim_low = NA_real_, trim_high = NA_real_,
    trimmed_low_n = NA_real_, trimmed_high_n = NA_real_,
    trimmed_low_pct = NA_real_, trimmed_high_pct = NA_real_,
    diagnostic_note = paste0(
      "Included n=", total_n, " (GLP1RA=", glp_n,
      "; SGLT2I=", sglt_n, "); excluded early dual initiators n=", dual_n, "."
    )
  )
}

balance_rows <- function(balance) {
  tibble::tibble(
    diagnostic_domain = "baseline_balance",
    analysis_population = "initiator",
    analysis_layer = "clinical_iptw",
    source_file = basename(BALANCE_INFILE),
    outcome = NA_character_,
    horizon_days = NA_real_,
    horizon_months = NA_real_,
    n_patients = NA_real_,
    n_rows = NA_real_,
    weight_type = "raw_stabilized_iptw",
    mean = num(balance$mean_abs_smd_iptw_raw),
    sd = NA_real_,
    min = NA_real_,
    p1 = NA_real_,
    p25 = NA_real_,
    median = num(balance$median_abs_smd_iptw_raw),
    p75 = NA_real_,
    p99 = NA_real_,
    max = num(balance$max_abs_smd_iptw_raw),
    ess = NA_real_,
    ess_ratio = NA_real_,
    trim_low = NA_real_,
    trim_high = NA_real_,
    trimmed_low_n = NA_real_,
    trimmed_high_n = NA_real_,
    trimmed_low_pct = NA_real_,
    trimmed_high_pct = NA_real_,
    diagnostic_note = paste0(
      "Baseline balance: terms=", balance$covariate_terms,
      "; unweighted max |SMD|=", signif(num(balance$max_abs_smd_unweighted), 4),
      "; IPTW max |SMD|=", signif(num(balance$max_abs_smd_iptw_raw), 4),
      "; IPTW terms >0.10=", balance$n_abs_smd_iptw_raw_gt_0_10, "."
    )
  )
}

main <- function() {
  weights <- read_csv_required(WEIGHT_INFILE)
  counts <- read_csv_required(COUNTS_INFILE)
  balance <- read_csv_required(BALANCE_INFILE)

  index <- dplyr::bind_rows(
    cohort_rows(counts),
    balance_rows(balance),
    standardize_weight_rows(weights)
  )

  utils::write.csv(index, OUTFILE, row.names = FALSE, fileEncoding = "UTF-8")
  message("Wrote: ", OUTFILE)
}

main()
