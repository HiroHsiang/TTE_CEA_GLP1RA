# Revised analysis (Health Economics Review, first revision)

This folder contains the code for the revised target trial emulation and the embedded
patient-level cost-effectiveness analysis of GLP-1 receptor agonist (GLP-1RA) versus
SGLT2 inhibitor (SGLT2i) initiation after acute ischaemic stroke in patients with type 2
diabetes.

## What changed from the original submission

| Element | Original submission | Revised analysis |
|---|---|---|
| Time zero | Discharge from the index stroke hospitalization | First GLP-1RA or SGLT2i dispensing within 30 days after discharge |
| Treatment assignment | Any dispensing in the 30 days after discharge | Class dispensed first (same-day dispensing of both classes excluded) |
| Eligibility at time zero | — | Alive, observable, no outcome event on or before time zero |
| Contiguous inpatient stays | Counted separately | Stays starting ≤1 day after the previous discharge merged into one episode; continuation of the index episode is not an outcome |
| Clean period | None | Outcome episodes must start >7 days after the end of the index episode (delayed entry) |
| Event date | Settlement date | Admission date of the outcome episode |
| Clinical estimand reported first | Hazard ratio | 12- and 24-month cumulative incidence and risk difference (hazard ratio secondary) |
| Weights for risks | — | Stabilized IPTW × time-varying interval IPCW, composite weight truncated at the 1st/99th percentiles — the same weights as the hazard ratios, costs and QALYs (IPTW only as a sensitivity analysis) |
| Utility uncertainty | Not included | Drawn in every bootstrap replicate from a decrement model (stable ~ Beta; decrements to the chronic and acute states ~ Gamma), so that acute ≤ chronic ≤ stable |
| Value of information | — | Expected value of perfect information (EVPI) from the bootstrap replicates |
| Cost window | Claims after discharge | Claims after time zero; costs classified by merged episode with the outcome rules |

## Pipeline

Run from the project root (the folder containing `analysis/`).

| Step | Script | Purpose |
|---|---|---|
| 0 | `analysis/07_t1_glp1ra_vs_sglt2i/01_create_t1_ccw_cohort.sql`, `03_create_t1_same_cohort_analysis_input.sql`, `06_create_t1_cea_cost_panel.sql`, `analysis/04_covariates/01_create_tte_severity_proxy.sql` | Upstream cohort, baseline covariates, Medical Intensity Index and CEA cost staging tables (MySQL) |
| 1 | `py/01_export_revision_inputs.py` | Cohort dates, inpatient claims with diagnosis flags, claim-level costs |
| 2 | `py/02_export_sensitivity_inputs.py` | Post-discharge dispensing dates (per-protocol analysis), Medical Intensity Index components |
| 3 | `py/03_export_claims_extension.py` | Claims 731–760 days after discharge for the 24-month horizon (reproduces the staging-table cost logic) |
| 4 | `R/11_clinical_primary.R` | Cohort flow, balance, IPTW × IPCW cumulative incidence and risk differences (bootstrap with the PS and IPCW models re-estimated), hazard ratios |
| 5 | `R/12_cea_primary.R` | 12- and 24-month joint cost and QALY estimation with 1,000 bootstrap replicates; utilities drawn from the decrement model in each replicate (`HER_UTIL_PSA=fixed` reproduces the fixed-utility sensitivity analysis) |
| 6 | `R/13_sensitivity.R` | Sensitivity analyses (point estimates) |
| 7 | `py/04_export_molecules.py`, `R/14_tables.R` | Molecules dispensed at time zero; formatted tables |
| 8 | `R/15_psa_utilities.R` | Deprecated (independent beta draws reversed the order of the utilities in about a quarter of replicates); superseded by step 5 |
| 9 | `R/16_persistence.R` | Descriptive treatment patterns after time zero (refill-interval coverage, discontinuation, switching and add-on) |
| 9a | `R/17_evpi.R` | Per-patient and population expected value of perfect information from the primary bootstrap replicates |
| 10 | `py/fig1_design.py`, `py/fig2_flow.py`, `R/fig3_cea_and_supplementary.R`, `R/fig4_cumulative_incidence.R` | Figures |

`R/her_core.R` holds the shared functions (episode merging, outcome derivation, cohort
construction, cost panel). It sources the estimation engine of the original pipeline:

- `analysis/07_t1_glp1ra_vs_sglt2i/25_t1_single_class_initiator_iptw_ipcw.R` — IPTW, interval IPCW, weighted Cox
- `analysis/07_t1_glp1ra_vs_sglt2i/28_t1_single_class_cea_bootstrap.R` → `14_t1_cea_joint_qaly_cost_bootstrap.R` → `13_t1_cea_qaly_analysis.R` — joint cost/QALY estimator, three-state QALY model, patient-level bootstrap

## Data

The analyses use individual-level health insurance claims from S Province, China, which
cannot be shared. No patient-level data, intermediate files or outputs are included in this
repository. Export scripts read database connection settings at run time from a local
configuration file (`.mcp.json`) that is not part of the repository.

## Software

R 4.4 (dplyr, tidyr, tibble, survival, WeightIt, ggplot2, patchwork, splines) and
Python 3 (pymysql, matplotlib).
