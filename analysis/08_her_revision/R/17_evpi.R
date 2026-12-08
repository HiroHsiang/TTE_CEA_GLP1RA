#!/usr/bin/env Rscript
# HER revision -- expected value of perfect information (EVPI), primary analysis.
# Input : outputs/tables/cea_primary_bootstrap_replicates.csv (joint bootstrap: cohort resampled, PS / IPCW /
#         truncation re-estimated and utilities drawn from the decrement model in each replicate).
# Per-patient EVPI(lambda) = E[max(INB, 0)] - max(E[INB], 0), INB = lambda * dQALY - dCost (GLP-1RA - SGLT2i),
# with Monte Carlo SE from resampling the replicates. Population EVPI = per-patient EVPI x annual eligible
# patients in the study province x sum_{t=0}^{4} 1.045^-t (5-year decision horizon, 4.5% discounting).
# Annual eligible = primary-cohort size / accrual years (first to last time zero).
# Output: outputs/tables/cea_primary_evpi.csv, cea_primary_evpi_curve.csv. Validation: test_her/T12_test_evpi.R.

source("analysis/08_her_revision/R/her_core.R")
S <- her_setup(horizon_quarters = "4", discount_rates = "0")
co <- build_cohort(S$pl_all, S$epi, 7L, "first_class", "A")
t0 <- ADMIN_END - co$pat$follow_end_day
accrual_years <- as.numeric(max(t0) - min(t0)) / 365.25
annual_n <- nrow(co$pat) / accrual_years
pv5 <- sum(1.045^-(0:4))
message(sprintf("Cohort %d; time zero %s to %s (%.2f years); annual eligible %.0f; 5-year PV factor %.3f",
                nrow(co$pat), min(t0), max(t0), accrual_years, annual_n, pv5))

reps <- utils::read.csv(file.path(REV_TAB, "cea_primary_bootstrap_replicates.csv"), stringsAsFactors = FALSE)
reps <- reps[(is.na(reps$error) | reps$error == "") & reps$cost_name == "primary_disease_relevant_total", ]
GDP <- 99665
ev <- function(x) mean(pmax(x, 0)) - max(mean(x), 0)
set.seed(20261209)
grid <- sort(unique(c(seq(0, 3 * GDP, length.out = 61), GDP, 2 * GDP, 3 * GDP)))
curve <- list(); key <- list()
for (g in split(reps, list(reps$horizon_months, reps$discount_rate), drop = TRUE)) {
  dc <- g$incremental_cost_glp1ra_minus_sglt2i; dq <- g$incremental_qaly_glp1ra_minus_sglt2i
  for (l in grid) {
    inb <- l * dq - dc
    row <- data.frame(horizon_months = g$horizon_months[1], discount_rate = g$discount_rate[1], n_rep = nrow(g),
                      wtp = l, mean_inb = mean(inb), p_cost_effective = mean(inb > 0), evpi_per_patient = ev(inb))
    curve[[length(curve) + 1]] <- row
    if (l %in% c(GDP, 2 * GDP, 3 * GDP)) {
      mc <- replicate(2000, ev(sample(inb, replace = TRUE)))
      row$evpi_mc_lcl <- unname(stats::quantile(mc, .025)); row$evpi_mc_ucl <- unname(stats::quantile(mc, .975))
      row$annual_eligible <- annual_n; row$accrual_years <- accrual_years
      row$population_evpi_5y <- row$evpi_per_patient * annual_n * pv5
      key[[length(key) + 1]] <- row
    }
  }
}
curve <- dplyr::bind_rows(curve); key <- dplyr::bind_rows(key)
write_utf8_csv(curve, file.path(REV_TAB, "cea_primary_evpi_curve.csv"))
write_utf8_csv(key, file.path(REV_TAB, "cea_primary_evpi.csv"))
options(width = 200)
print(key, digits = 4, row.names = FALSE)
