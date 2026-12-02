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
  reps <- run_joint_bootstrap(pat, panel, B)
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
