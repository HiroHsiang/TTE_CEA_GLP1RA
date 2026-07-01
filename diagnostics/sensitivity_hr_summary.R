#!/usr/bin/env Rscript

# Build manuscript-ready summaries for T1 sensitivity analyses.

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
SENS_OUT <- file.path(TABLE_DIR, "t1_sensitivity_summary.csv")
NCO_OUT <- file.path(TABLE_DIR, "t1_negative_control_summary.csv")
EVALUE_OUT <- file.path(TABLE_DIR, "t1_evalue_sensitivity.csv")

read_csv <- function(name) {
  path <- file.path(TABLE_DIR, name)
  if (!file.exists(path)) stop("Required file not found: ", path)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

fmt_horizon <- function(x) {
  x <- as.character(x)
  ifelse(grepl("m$", x), as.integer(sub("m$", "", x)), as.integer(x))
}

keep_core <- function(dat) {
  dat %>% dplyr::filter(.data$outcome %in% c("Recurrent ischemic stroke", "MACE-H composite"))
}

std_weighted <- function(dat, analysis, population, n_col = "n",
                         glp_col = "n_glp1ra", sglt_col = "n_sglt2i",
                         ev_glp_col = "events_glp1ra", ev_sglt_col = "events_sglt2i",
                         extra_note = NA_character_) {
  dat$horizon_months_std <- fmt_horizon(if ("horizon_months" %in% names(dat)) dat$horizon_months else dat$horizon)
  keep_core(dat) %>%
    dplyr::transmute(
      analysis = analysis,
      population = population,
      horizon_months = .data$horizon_months_std,
      outcome = .data$outcome,
      n = as.integer(.data[[n_col]]),
      n_glp1ra = as.integer(.data[[glp_col]]),
      n_sglt2i = as.integer(.data[[sglt_col]]),
      events_glp1ra = as.integer(.data[[ev_glp_col]]),
      events_sglt2i = as.integer(.data[[ev_sglt_col]]),
      hr = as.numeric(.data$hr),
      ci_low = as.numeric(.data$ci_low),
      ci_high = as.numeric(.data$ci_high),
      p_value = as.numeric(.data$p_value),
      note = extra_note
    )
}

std_matched <- function(dat, analysis, population) {
  keep_core(dat) %>%
    dplyr::transmute(
      analysis = analysis,
      population = population,
      horizon_months = fmt_horizon(.data$horizon),
      outcome = .data$outcome,
      n = 2L * as.integer(.data$n_matched_pairs),
      n_glp1ra = as.integer(.data$n_glp1ra),
      n_sglt2i = as.integer(.data$n_sglt2i),
      events_glp1ra = as.integer(.data$events_glp1ra),
      events_sglt2i = as.integer(.data$events_sglt2i),
      hr = as.numeric(.data$hr),
      ci_low = as.numeric(.data$ci_low),
      ci_high = as.numeric(.data$ci_high),
      p_value = as.numeric(.data$p_value),
      note = paste0("Matched pairs: ", .data$n_matched_pairs)
    )
}

evalue_hr_lt1 <- function(hr) {
  hr <- as.numeric(hr)
  rr <- ifelse(is.na(hr), NA_real_, 1 / hr)
  ifelse(is.na(rr) | rr < 1, NA_real_, rr + sqrt(rr * (rr - 1)))
}

primary <- std_weighted(
  read_csv("t1_initiator_iptw_ipcw_results.csv"),
  "Primary IPTW x IPCW",
  "initiators"
)
iptw_only <- std_weighted(
  read_csv("t1_iptw_only_results.csv"),
  "IPTW-only diagnostic",
  "initiators"
)
trim025 <- std_weighted(
  read_csv("t1_initiator_iptw_ipcw_trim025_results.csv"),
  "IPTW x IPCW, composite trim P2.5/P97.5",
  "initiators"
)
psm <- dplyr::bind_rows(
  std_matched(read_csv("t1_psm_results_12m.csv"), "Conventional PSM", "matched"),
  std_matched(read_csv("t1_psm_results_24m.csv"), "Conventional PSM", "matched")
)
hdpsm <- dplyr::bind_rows(
  std_matched(read_csv("t1_hdpsm_results_12m.csv"), "hdPSM", "hdPS matched"),
  std_matched(read_csv("t1_hdpsm_results_24m.csv"), "hdPSM", "hdPS matched")
)
hdps_iptw <- dplyr::bind_rows(
  std_weighted(read_csv("t1_hdps_iptw_results_12m.csv"), "hdPS IPTW", "initiators", glp_col = "n_glp1ra", sglt_col = "n_sglt2i", ev_glp_col = "events_glp1ra", ev_sglt_col = "events_sglt2i"),
  std_weighted(read_csv("t1_hdps_iptw_results_24m.csv"), "hdPS IPTW", "initiators", glp_col = "n_glp1ra", sglt_col = "n_sglt2i", ev_glp_col = "events_glp1ra", ev_sglt_col = "events_sglt2i")
)
hdps_iptw_ipcw <- dplyr::bind_rows(
  std_weighted(read_csv("t1_hdps_iptw_ipcw_results_12m.csv"), "hdPS IPTW x IPCW", "initiators", glp_col = "n_glp1ra", sglt_col = "n_sglt2i", ev_glp_col = "events_glp1ra", ev_sglt_col = "events_sglt2i"),
  std_weighted(read_csv("t1_hdps_iptw_ipcw_results_24m.csv"), "hdPS IPTW x IPCW", "initiators", glp_col = "n_glp1ra", sglt_col = "n_sglt2i", ev_glp_col = "events_glp1ra", ev_sglt_col = "events_sglt2i")
)
landmark <- std_weighted(
  read_csv("t1_30d_landmark_iptw_ipcw_results.csv") %>%
    dplyr::filter(.data$weight_variant == "iptw_x_ipcw"),
  "30-day landmark IPTW x IPCW",
  "patients alive/event-free at day 30",
  glp_col = "n_glp1ra",
  sglt_col = "n_sglt2i",
  ev_glp_col = "events_glp1ra",
  ev_sglt_col = "events_sglt2i",
  extra_note = "Landmark follow-up starts at day 30; outcome-specific risk set excludes events before day 30."
)
pp <- read_csv("t1_pp_hypothetical_cross_class_ipcw_results.csv") %>%
  keep_core() %>%
  dplyr::transmute(
    analysis = dplyr::case_when(
      .data$version == "primary_exclude_same_day_dual" ~ "PP/hypothetical cross-class IPCW: primary version",
      .data$version == "cleaner" ~ "PP/hypothetical cross-class IPCW: cleaner",
      TRUE ~ paste0("PP/hypothetical cross-class IPCW: ", .data$version)
    ),
    population = dplyr::case_when(
      .data$version == "primary_exclude_same_day_dual" ~ "All initiators excluding same-day dual starts",
      .data$version == "cleaner" ~ "initiators",
      TRUE ~ .data$version
    ),
    horizon_months = as.integer(.data$horizon_months),
    outcome = .data$outcome,
    n = as.integer(.data$n),
    n_glp1ra = as.integer(.data$n_glp1ra),
    n_sglt2i = as.integer(.data$n_sglt2i),
    events_glp1ra = as.integer(.data$events_glp1ra),
    events_sglt2i = as.integer(.data$events_sglt2i),
    hr = as.numeric(.data$hr),
    ci_low = as.numeric(.data$ci_low),
    ci_high = as.numeric(.data$ci_high),
    p_value = as.numeric(.data$p_value),
    note = paste0("Artificial censoring GLP/SGLT: ", .data$artificial_censored_glp1ra, "/", .data$artificial_censored_sglt2i)
  )

sensitivity <- dplyr::bind_rows(
  primary, iptw_only, trim025, psm, hdpsm, hdps_iptw, hdps_iptw_ipcw, landmark, pp
) %>%
  dplyr::arrange(
    factor(.data$analysis, levels = c(
      "Primary IPTW x IPCW",
      "IPTW-only diagnostic",
      "IPTW x IPCW, composite trim P2.5/P97.5",
      "Conventional PSM",
      "hdPSM",
      "hdPS IPTW",
      "hdPS IPTW x IPCW",
      "30-day landmark IPTW x IPCW",
      "PP/hypothetical cross-class IPCW: primary version",
      "PP/hypothetical cross-class IPCW: cleaner"
    )),
    .data$horizon_months,
    .data$outcome
  )

utils::write.csv(sensitivity, SENS_OUT, row.names = FALSE, fileEncoding = "UTF-8")

nco <- read_csv("t1_negative_control_iptw_ipcw_results.csv") %>%
  dplyr::filter(grepl("malignant|neoplasm|cancer", .data$outcome, ignore.case = TRUE)) %>%
  dplyr::mutate(
    crude_prop_glp1ra_pct = 100 * as.numeric(.data$crude_prop_glp1ra),
    crude_prop_sglt2i_pct = 100 * as.numeric(.data$crude_prop_sglt2i),
    nco_reporting_judgment = dplyr::case_when(
      .data$outcome == "malignant_c00_c97_no_baseline_cancer" ~ "Primary cancer negative-control outcome; sparse events, interpreted as exploratory diagnostic.",
      grepl("neoplasm", .data$outcome) ~ "Broad neoplasm definition; supplementary cancer negative-control diagnostic.",
      TRUE ~ "Cancer negative-control diagnostic."
    )
  )
utils::write.csv(nco, NCO_OUT, row.names = FALSE, fileEncoding = "UTF-8")

evalues <- primary %>%
  dplyr::filter(.data$horizon_months == 12) %>%
  dplyr::transmute(
    outcome,
    horizon_months,
    hr,
    ci_low,
    ci_high,
    evalue_point = evalue_hr_lt1(hr),
    evalue_ci_limit = evalue_hr_lt1(ci_high),
    note = "For protective HRs, E-value computed after inverting HR and upper CI limit."
  )
utils::write.csv(evalues, EVALUE_OUT, row.names = FALSE, fileEncoding = "UTF-8")

message("Wrote: ", SENS_OUT)
message("Wrote: ", NCO_OUT)
message("Wrote: ", EVALUE_OUT)
print(sensitivity %>% dplyr::filter(horizon_months == 12, outcome %in% c("Recurrent ischemic stroke", "MACE-H composite")))
