#!/usr/bin/env Rscript

# Summarize deterministic CEA sensitivity analyses.

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
TABLE_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")
OUT <- file.path(TABLE_DIR, "t1_cea_sensitivity_summary.csv")

read_scenario <- function(file, scenario) {
  path <- file.path(TABLE_DIR, file)
  if (!file.exists(path)) return(data.frame())
  dat <- utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  dat$scenario <- scenario
  dat
}

rows <- rbind(
  read_scenario("t1_cea_joint_qaly_cost_results.csv", "Primary P1/P99 trim"),
  read_scenario("t1_cea_joint_qaly_cost_trim025_results.csv", "P2.5/P97.5 trim"),
  read_scenario("t1_cea_joint_qaly_cost_utility_loss_minus10_results.csv", "Utility decrement -10%"),
  read_scenario("t1_cea_joint_qaly_cost_utility_loss_plus10_results.csv", "Utility decrement +10%")
)

rows <- rows[
  rows$cost_name %in% c("primary_disease_relevant_total", "all_cause_total") &
    ((rows$horizon_months == 12 & abs(rows$discount_rate - 0) < 1e-9) |
       (rows$horizon_months == 24 & abs(rows$discount_rate - 0.045) < 1e-9)),
]

rows <- rows[order(rows$horizon_months, rows$cost_name, rows$scenario), ]
utils::write.csv(rows, OUT, row.names = FALSE, fileEncoding = "UTF-8")
message("Wrote: ", OUT)
print(rows[, c("scenario", "cost_name", "horizon_months", "incremental_cost_glp1ra_minus_sglt2i", "incremental_qaly_glp1ra_minus_sglt2i", "incremental_net_benefit", "quadrant")])
