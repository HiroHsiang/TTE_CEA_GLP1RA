#!/usr/bin/env Rscript

# T1 deterministic CEA utility-decrement sensitivity.
#
# Runs script 28 with B=0 under ischemic-stroke utility decrement +/-10%.

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
OUTPUT_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")

run_utility_scenario <- function(label, loss_multiplier, outfile) {
  # Three-state base utilities (Zhou et al. 2023)
  utility_stable_base        <- 0.65   # stable post-stroke; shared baseline, held fixed
  utility_acute_base         <- 0.42   # acute recurrent stroke (days 1-90)
  utility_chronic_base       <- 0.55   # chronic post-recurrent (day 91+)

  # Scale the deficit from stable: new_utility = stable - multiplier * (stable - base)
  utility_acute_scenario   <- utility_stable_base - loss_multiplier * (utility_stable_base - utility_acute_base)
  utility_chronic_scenario <- utility_stable_base - loss_multiplier * (utility_stable_base - utility_chronic_base)

  Sys.setenv(
    T1_CEA_AUTORUN                  = "0",
    T1_CEA_JOINT_BOOTSTRAP_B                     = "0",
    T1_CEA_UTILITY_STABLE_POST_INDEX_STROKE_T2DM = as.character(utility_stable_base),
    T1_CEA_UTILITY_ACUTE_RECURRENT_STROKE        = as.character(utility_acute_scenario),
    T1_CEA_UTILITY_CHRONIC_RECURRENT_STROKE      = as.character(utility_chronic_scenario)
  )

  env <- new.env(parent = .GlobalEnv)
  sys.source(file.path(PIPELINE_DIR, "28_t1_cea_bootstrap.R"), envir = env)
  env$RESULTS_OUTFILE <- outfile
  env$BOOT_REP_OUTFILE <- file.path(OUTPUT_DIR, paste0("t1_cea_joint_qaly_cost_", label, "_bootstrap_replicates.csv"))
  env$BOOT_SUMMARY_OUTFILE <- file.path(OUTPUT_DIR, paste0("t1_cea_joint_qaly_cost_", label, "_bootstrap_summary.csv"))
  env$COUNTS_OUTFILE <- file.path(OUTPUT_DIR, paste0("t1_cea_", label, "_cohort_counts.csv"))
  env$main()
}

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
run_utility_scenario(
  "utility_loss_minus10",
  0.90,
  file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost_utility_loss_minus10_results.csv")
)
run_utility_scenario(
  "utility_loss_plus10",
  1.10,
  file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost_utility_loss_plus10_results.csv")
)

message("utility sensitivity outputs written.")
