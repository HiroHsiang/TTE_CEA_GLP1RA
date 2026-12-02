#!/usr/bin/env Rscript

# T1 GLP-1RA vs SGLT2i: IPTW-only diagnostic analysis.
#
# Input:
#   analysis/07_t1_glp1ra_vs_sglt2i/input/t1_same_cohort_main_analysis_input.csv
#
# Outputs:
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_iptw_only_results.csv
#   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_iptw_only_weight_summary.csv
#
# Notes:
#   This diagnostic keeps the new initiator cohort and baseline
#   stabilized IPTW, but omits interval IPCW. It is not the primary analysis.

suppressPackageStartupMessages({
  for (pkg in c("dplyr", "survival", "tibble")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
    library(pkg, character.only = TRUE)
  }
})

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
OUTPUT_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")

Sys.setenv(T1_INITIATOR_AUTORUN = "0")
source(file.path(PIPELINE_DIR, "25_t1_initiator_iptw_ipcw.R"))

RESULTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_iptw_only_results.csv")
WEIGHT_OUTFILE <- file.path(OUTPUT_DIR, "t1_iptw_only_weight_summary.csv")

OUTCOMES <- tibble::tribble(
  ~outcome, ~outcome_day_var,
  "Recurrent ischemic stroke", "event_stroke_recur_day",
  "MACE-H composite", "event_maceh_day",
  "Any stroke", "event_stroke_any_day",
  "Acute MI", "event_mi_day",
  "HHF", "event_hhf_day",
  "Hemorrhagic stroke", "event_hemorrhagic_stroke_day"
)

build_outcome_dataset <- function(dat, outcome_name, outcome_day_var, horizon_spec, iptw) {
  outcome_day <- dat[[outcome_day_var]]
  effective_end <- pmin(dat$follow_end_day, horizon_spec$horizon_days)
  dat %>%
    dplyr::transmute(
      pid = pid,
      exposure = exposure,
      outcome = outcome_name,
      horizon_days = horizon_spec$horizon_days,
      horizon_months = horizon_spec$horizon_months,
      time = dplyr::if_else(
        !is.na(outcome_day) & outcome_day <= effective_end,
        pmin(outcome_day, effective_end),
        effective_end
      ),
      event = as.integer(!is.na(outcome_day) & outcome_day <= effective_end),
      iptw_raw = iptw$raw
    )
}

fit_iptw_only <- function(dat, outcome_name, outcome_day_var, horizon_spec, iptw) {
  d <- build_outcome_dataset(dat, outcome_name, outcome_day_var, horizon_spec, iptw)
  tw <- trim_weights(d$iptw_raw, probs = c(0.01, 0.99))
  d$iptw_trimmed <- tw$weights

  base <- d %>%
    dplyr::summarise(
      outcome = outcome_name,
      horizon_days = dplyr::first(horizon_days),
      horizon_months = dplyr::first(horizon_months),
      n = dplyr::n_distinct(pid),
      n_glp1ra = dplyr::n_distinct(pid[exposure == 1L]),
      n_sglt2i = dplyr::n_distinct(pid[exposure == 0L]),
      events_total = sum(event, na.rm = TRUE),
      events_glp1ra = sum(event[exposure == 1L], na.rm = TRUE),
      events_sglt2i = sum(event[exposure == 0L], na.rm = TRUE),
      .groups = "drop"
    )

  cox_result <- if (base$events_total < 5L ||
                    base$events_glp1ra == 0L ||
                    base$events_sglt2i == 0L) {
    tibble::tibble(hr = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_,
                   estimability = "not_estimable_sparse_or_zero_event_arm")
  } else {
    fit <- tryCatch(
      survival::coxph(
        survival::Surv(time, event) ~ exposure + cluster(pid),
        data = d,
        weights = iptw_trimmed,
        ties = "efron"
      ),
      error = function(e) e
    )
    if (inherits(fit, "error")) {
      tibble::tibble(hr = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_,
                     estimability = paste0("not_estimable: ", conditionMessage(fit)))
    } else {
      s <- summary(fit)
      tibble::tibble(
        hr = unname(s$conf.int["exposure", "exp(coef)"]),
        ci_low = unname(s$conf.int["exposure", "lower .95"]),
        ci_high = unname(s$conf.int["exposure", "upper .95"]),
        p_value = unname(s$coefficients["exposure", "Pr(>|z|)"]),
        estimability = "estimable"
      )
    }
  }

  list(
    result = dplyr::bind_cols(base, cox_result) %>%
      dplyr::mutate(
        weight_method = "stabilized_iptw_only_trim_1_99",
        estimand_direction = "GLP1RA_vs_SGLT2I"
      ),
    weights = d %>%
      dplyr::summarise(
        outcome = outcome_name,
        horizon_days = dplyr::first(horizon_days),
        horizon_months = dplyr::first(horizon_months),
        n_patients = dplyr::n_distinct(pid),
        iptw_raw_min = min(iptw_raw, na.rm = TRUE),
        iptw_raw_p1 = unname(stats::quantile(iptw_raw, 0.01, na.rm = TRUE)),
        iptw_raw_median = stats::median(iptw_raw, na.rm = TRUE),
        iptw_raw_p99 = unname(stats::quantile(iptw_raw, 0.99, na.rm = TRUE)),
        iptw_raw_max = max(iptw_raw, na.rm = TRUE),
        iptw_trim_lo = tw$trim_lo,
        iptw_trim_hi = tw$trim_hi,
        iptw_trimmed_max = max(iptw_trimmed, na.rm = TRUE),
        iptw_trimmed_ess = ess(iptw_trimmed),
        .groups = "drop"
      )
  )
}

main <- function() {
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  dat <- read_main_input(INPUT_MAIN)
  patient_level <- build_patient_level(dat) %>%
    dplyr::filter(initiator_class %in% c("GLP1RA", "SGLT2I"))
  n_total <- nrow(patient_level)
  n_glp <- sum(patient_level$exposure == 1L, na.rm = TRUE)
  n_sglt <- sum(patient_level$exposure == 0L, na.rm = TRUE)
  message("cohort: n=", n_total, " | GLP1RA=", n_glp, " | SGLT2I=", n_sglt)
  if (n_total != 1274L || n_glp != 183L || n_sglt != 1091L) {
    stop("Unexpected counts: n=", n_total, ", GLP1RA=", n_glp, ", SGLT2I=", n_sglt)
  }
  iptw <- fit_iptw(patient_level)

  fits <- list()
  for (h in seq_len(nrow(HORIZON_SPECS))) {
    horizon <- HORIZON_SPECS[h, ]
    for (i in seq_len(nrow(OUTCOMES))) {
      fits[[length(fits) + 1L]] <- fit_iptw_only(
        patient_level,
        OUTCOMES$outcome[[i]],
        OUTCOMES$outcome_day_var[[i]],
        horizon,
        iptw
      )
    }
  }

  results <- dplyr::bind_rows(lapply(fits, `[[`, "result"))
  weights <- dplyr::bind_rows(lapply(fits, `[[`, "weights"))
  write_utf8_csv(results, RESULTS_OUTFILE)
  write_utf8_csv(weights, WEIGHT_OUTFILE)
  message("Outputs written:")
  message("  ", RESULTS_OUTFILE)
  message("  ", WEIGHT_OUTFILE)
  print(results %>% dplyr::filter(outcome %in% c("Recurrent ischemic stroke", "MACE-H composite")))
}

main()
