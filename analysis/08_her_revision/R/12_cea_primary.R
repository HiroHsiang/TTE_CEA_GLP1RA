#!/usr/bin/env Rscript
# HER revision -- primary 12-month cost-effectiveness analysis (revised design).
# Same cohort and weights as 11_clinical_primary.R. Estimator (published pipeline,
# scripts 28 -> 14 -> 13): stabilized IPTW x quarterly IPCW (baseline covariates),
# composite weight truncated at the 1st/99th percentiles within the horizon;
# per-quarter weighted (Hajek) means of costs prorated by the observed fraction,
# summed over quarters; three-state QALY model; joint nonparametric patient-level
# bootstrap with the PS model, the IPCW models and the truncation limits
# re-estimated in every replicate (env HER_CEA_B, default 1000).
# Costs: claims settled after time zero (first dispensing) up to 365 days, the
# index episode excluded; inpatient costs classified by merged episode consistent
# with the outcome definition. WTP = 199,330 CNY/QALY.
# Env: HER_COHORT, HER_CLEAN, HER_DESIGN, HER_TAG, HER_TRIM ("0.01,0.99").

TRIM_ENV <- Sys.getenv("HER_TRIM", "")
if (nzchar(TRIM_ENV)) Sys.setenv(T1_CEA_TRIM_PROBS = TRIM_ENV)
source("analysis/08_her_revision/R/her_core.R")
B <- as.integer(Sys.getenv("HER_CEA_B", "1000"))
COHORT <- Sys.getenv("HER_COHORT", "first_class")
CLEAN <- as.integer(Sys.getenv("HER_CLEAN", "7"))
DESIGN <- Sys.getenv("HER_DESIGN", "A")
TAG <- Sys.getenv("HER_TAG", "primary")
out <- function(x, f) write_utf8_csv(x, file.path(REV_TAB, paste0("cea_", TAG, "_", f, ".csv")))

# 8-quarter (24-month) panel: the common IPCW is fitted on all quarters and the composite
# weight is truncated within each horizon (as in the published pipeline). Primary = 12 months
# undiscounted; extended = 24 months at 4.5% (0% and 5% as discount-rate sensitivity).
S <- her_setup(bootstrap_b = B, horizon_quarters = "8,4", discount_rates = "0,0.045,0.05")
co <- build_cohort(S$pl_all, S$epi, CLEAN, COHORT, DESIGN)
pat <- co$pat
panel <- build_cost_panel(co, S$ci, S$epi$lsh_class, 730L)
stopifnot(dplyr::n_distinct(panel$pid) == nrow(pat))
message(sprintf("CEA %s: GLP-1RA %d, SGLT2i %d; panel rows %d; B = %d; trim = %s",
                TAG, sum(pat$exposure == 1L), sum(pat$exposure == 0L), nrow(panel), B,
                paste(TRIM_PROBS, collapse = "/")))

iptw <- fit_iptw(pat)
p <- prepare_cea_panel(panel, pat, iptw) %>% coerce_cost_columns() %>% fit_common_ipcw()
point <- combine_cost_qaly(estimate_all_costs_joint(p), estimate_all_qaly(p)$results)
out(point, "point")
out(weight_diagnostics(p), "weight_diagnostics")
out(state_days_qc(p), "qaly_state_days_qc")

if (B > 0L) {
  # Utility uncertainty (primary since 2026-12-08; env HER_UTIL_PSA = "decrement" | "fixed").
  # Zhou et al. Front Neurol 2023;14:1219679 report random-effects pooled EQ-5D-3L values from different
  # study sets per time point (no covariances): 6 months 0.65 (0.52-0.78) = stable; 3 months 0.55
  # (0.43-0.68) = chronic post-recurrence; within 1 month 0.42 (0.13-0.71) = acute post-recurrence.
  # Decrement model, so that acute <= chronic <= stable in every draw:
  #   stable ~ Beta (method of moments, SE = (ucl - lcl) / 3.92)
  #   chronic = stable - d1, d1 ~ Gamma(mean 0.10, SE = sqrt(SE_stable^2 + SE_chronic^2))
  #   acute   = chronic - d2, d2 ~ Gamma(mean 0.13, SE = sqrt(SE_chronic^2 + SE_acute^2))
  #   (decrement SEs assume independent time-point estimates: conservative); acute floored at -0.594 (EQ-5D-3L UK).
  # Utilities are drawn up front from a separate seed, and the bootstrap then uses the same seed as before,
  # so the resampled cohorts, weights and costs are identical to the fixed-utility bootstrap.
  UTIL_PSA <- Sys.getenv("HER_UTIL_PSA", "decrement")
  se_ci <- function(l, u) (u - l) / (2 * 1.96)
  s_st <- se_ci(.52, .78); s_ch <- se_ci(.43, .68); s_ac <- se_ci(.13, .71)
  k_st <- .65 * .35 / s_st^2 - 1
  UP <- tibble::tibble(
    parameter = c("stable", "decrement_stable_to_chronic", "decrement_chronic_to_acute"),
    distribution = c("Beta", "Gamma", "Gamma"), mean = c(.65, .10, .13),
    se = c(s_st, sqrt(s_st^2 + s_ch^2), sqrt(s_ch^2 + s_ac^2))) %>%
    dplyr::mutate(par1 = c(.65 * k_st, (mean[2] / se[2])^2, (mean[3] / se[3])^2),   # Beta a / Gamma shape
                  par2 = c(.35 * k_st, se[2]^2 / mean[2], se[3]^2 / mean[3]))      # Beta b / Gamma scale
  set.seed(20261208)
  u_st <- stats::rbeta(B, UP$par1[1], UP$par2[1])
  u_ch <- u_st - stats::rgamma(B, shape = UP$par1[2], scale = UP$par2[2])
  u_ac <- pmax(u_ch - stats::rgamma(B, shape = UP$par1[3], scale = UP$par2[3]), -0.594)
  if (UTIL_PSA == "fixed") { u_st[] <- .65; u_ch[] <- .55; u_ac[] <- .42 }
  out(UP, "utility_psa_parameters")
  out(tibble::tibble(bootstrap_id = seq_len(B), u_stable = u_st, u_chronic = u_ch, u_acute = u_ac), "utility_draws")
  message(sprintf("Utility PSA (%s): stable %.3f, chronic %.3f, acute %.3f (means); ordered in %.1f%% of draws",
                  UTIL_PSA, mean(u_st), mean(u_ch), mean(u_ac), 100 * mean(u_ac <= u_ch & u_ch <= u_st)))

  set.seed(JOINT_BOOTSTRAP_SEED)  # same resampling sequence as run_joint_bootstrap()
  reps <- vector("list", B)
  for (i in seq_len(B)) {
    if (i == 1L || i %% 100L == 0L) message("Joint CEA bootstrap replicate ", i, " / ", B, " | ", format(Sys.time(), "%H:%M:%S"))
    assign("UTILITY_STABLE", u_st[i], envir = globalenv())
    assign("UTILITY_CHRONIC_RECURRENT", u_ch[i], envir = globalenv())
    assign("UTILITY_ACUTE_RECURRENT", u_ac[i], envir = globalenv())
    reps[[i]] <- fit_joint_bootstrap_once(pat, panel, i) %>%
      dplyr::mutate(u_stable = u_st[i], u_chronic = u_ch[i], u_acute = u_ac[i])
  }
  reps <- dplyr::bind_rows(reps)
  assign("UTILITY_STABLE", .65, envir = globalenv())
  assign("UTILITY_CHRONIC_RECURRENT", .55, envir = globalenv())
  assign("UTILITY_ACUTE_RECURRENT", .42, envir = globalenv())
  out(reps, "bootstrap_replicates")
  summ <- summarise_joint_bootstrap(reps, point)
  out(summ, "bootstrap_summary")
  key <- reps %>% dplyr::filter(cost_name %in% c("primary_disease_relevant_total", "all_cause_total"), is.na(error)) %>%
    dplyr::group_by(cost_name, horizon_months, discount_rate) %>%
    dplyr::summarise(dC_min = min(incremental_cost_glp1ra_minus_sglt2i), dC_max = max(incremental_cost_glp1ra_minus_sglt2i),
                     dQ_min = min(incremental_qaly_glp1ra_minus_sglt2i), dQ_max = max(incremental_qaly_glp1ra_minus_sglt2i),
                     share_SE = mean(incremental_cost_glp1ra_minus_sglt2i < 0 & incremental_qaly_glp1ra_minus_sglt2i > 0),
                     share_NE = mean(incremental_cost_glp1ra_minus_sglt2i >= 0 & incremental_qaly_glp1ra_minus_sglt2i > 0),
                     share_SW = mean(incremental_cost_glp1ra_minus_sglt2i < 0 & incremental_qaly_glp1ra_minus_sglt2i <= 0),
                     share_NW = mean(incremental_cost_glp1ra_minus_sglt2i >= 0 & incremental_qaly_glp1ra_minus_sglt2i <= 0),
                     .groups = "drop")
  out(key, "bootstrap_quadrants")
}

options(width = 220)
print(as.data.frame(point %>% dplyr::filter(cost_name %in% c("primary_disease_relevant_total", "all_cause_total",
    "primary_payer_proxy", "study_drug_total", "recurrent_stroke_hosp_total", "hhf_hosp_total", "mi_hosp_total",
    "hemorrhagic_stroke_hosp_total", "other_antidiabetic_total", "cv_prevention_drug_total")) %>%
  dplyr::select(cost_name, glp1ra_cumulative_mean_cost, sglt2i_cumulative_mean_cost, incremental_cost_glp1ra_minus_sglt2i,
                glp1ra_cumulative_mean_qaly, sglt2i_cumulative_mean_qaly, incremental_qaly_glp1ra_minus_sglt2i,
                incremental_net_benefit) %>% dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 4)))))
