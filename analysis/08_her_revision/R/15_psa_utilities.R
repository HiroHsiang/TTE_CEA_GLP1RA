#!/usr/bin/env Rscript
# DEPRECATED 2026-12-08: superseded by the decrement-model utility draws in 12_cea_primary.R (primary analysis).
# Independent beta draws reversed the clinical order of the utilities in ~25% of replicates; kept for the record only.
# HER revision -- probabilistic analysis adding utility-parameter uncertainty to the
# patient-level bootstrap (12-month horizon, primary disease-relevant cost).
# In each replicate the cohort is resampled, all weighting models are re-estimated (as in
# the primary bootstrap) and the three utilities are drawn independently from beta
# distributions matched to the pooled EQ-5D-3L estimates of Zhou et al. 2023 (Front Neurol
# 14:1219679; abstract): 0.65 (6 months; 95% CI 0.52-0.78) for the stable post-stroke state,
# 0.42 (within 1 month; 0.13-0.71) for the acute post-recurrence state and 0.55 (3 months;
# 0.43-0.68) for the chronic post-recurrence state. SE = (upper - lower) / (2 x 1.96).
# Output: outputs/tables/cea_psa_utilities_{replicates,summary}.csv. Env HER_PSA_B (default 1000).

source("analysis/08_her_revision/R/her_core.R")
B <- as.integer(Sys.getenv("HER_PSA_B", "1000"))
S <- her_setup(horizon_quarters = "4", discount_rates = "0")
co <- build_cohort(S$pl_all, S$epi, 7L, "first_class", "A")
pat <- co$pat
panel <- build_cost_panel(co, S$ci, S$epi$lsh_class, 365L)

UT <- tibble::tibble(state = c("stable", "acute", "chronic"), mean = c(0.65, 0.42, 0.55),
                     lcl = c(0.52, 0.13, 0.43), ucl = c(0.78, 0.71, 0.68)) %>%
  dplyr::mutate(se = (ucl - lcl) / (2 * 1.96),
                k = mean * (1 - mean) / se^2 - 1, a = mean * k, b = (1 - mean) * k)
write_utf8_csv(UT, file.path(REV_TAB, "cea_psa_utility_beta_parameters.csv"))

set.seed(20261202)
reps <- vector("list", B)
for (i in seq_len(B)) {
  if (i %% 100 == 0) message("PSA replicate ", i)
  u <- stats::rbeta(3, UT$a, UT$b)
  assign("UTILITY_STABLE", u[1], envir = globalenv())
  assign("UTILITY_ACUTE_RECURRENT", u[2], envir = globalenv())
  assign("UTILITY_CHRONIC_RECURRENT", u[3], envir = globalenv())
  reps[[i]] <- fit_joint_bootstrap_once(pat, panel, i) %>%
    dplyr::filter(cost_name == "primary_disease_relevant_total") %>%
    dplyr::mutate(u_stable = u[1], u_acute = u[2], u_chronic = u[3])
}
reps <- dplyr::bind_rows(reps)
write_utf8_csv(reps, file.path(REV_TAB, "cea_psa_utilities_replicates.csv"))
ok <- reps %>% dplyr::filter(is.na(error) | error == "")
q <- function(x, p) unname(stats::quantile(x, p, na.rm = TRUE))
summ <- tibble::tibble(
  n_rep = nrow(ok),
  d_cost_median = stats::median(ok$incremental_cost_glp1ra_minus_sglt2i),
  d_cost_lcl = q(ok$incremental_cost_glp1ra_minus_sglt2i, .025), d_cost_ucl = q(ok$incremental_cost_glp1ra_minus_sglt2i, .975),
  d_qaly_median = stats::median(ok$incremental_qaly_glp1ra_minus_sglt2i),
  d_qaly_lcl = q(ok$incremental_qaly_glp1ra_minus_sglt2i, .025), d_qaly_ucl = q(ok$incremental_qaly_glp1ra_minus_sglt2i, .975),
  nmb_median = stats::median(ok$incremental_net_benefit),
  nmb_lcl = q(ok$incremental_net_benefit, .025), nmb_ucl = q(ok$incremental_net_benefit, .975),
  p_cost_effective = mean(ok$incremental_net_benefit > 0),
  p_cost_saving = mean(ok$incremental_cost_glp1ra_minus_sglt2i < 0),
  p_qaly_gain = mean(ok$incremental_qaly_glp1ra_minus_sglt2i > 0))
write_utf8_csv(summ, file.path(REV_TAB, "cea_psa_utilities_summary.csv"))
print(as.data.frame(UT)); print(as.data.frame(summ))
