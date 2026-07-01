#!/usr/bin/env Rscript

# T1 deterministic CEA composite-weight trimming sensitivity.
#
# Runs script 28 with B=0 and P2.5/P97.5 CEA composite-weight truncation.

PIPELINE_DIR <- "analysis/07_t1_glp1ra_vs_sglt2i"
OUTPUT_DIR <- file.path(PIPELINE_DIR, "outputs", "tables")

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(
  T1_CEA_AUTORUN = "0",
  T1_CEA_JOINT_BOOTSTRAP_B = "0",
  T1_CEA_TRIM_PROBS = "0.025,0.975"
)

env <- new.env(parent = .GlobalEnv)
sys.source(file.path(PIPELINE_DIR, "28_t1_cea_bootstrap.R"), envir = env)
env$RESULTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost_trim025_results.csv")
env$BOOT_REP_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost_trim025_bootstrap_replicates.csv")
env$BOOT_SUMMARY_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_joint_qaly_cost_trim025_bootstrap_summary.csv")
env$COUNTS_OUTFILE <- file.path(OUTPUT_DIR, "t1_cea_trim025_cohort_counts.csv")
env$main()

message("CEA trim025 sensitivity output written.")
