/*
Purpose:
  Export the finished T1 CEA cost panel for R cost analysis.

How to use:
  Run this read-only SELECT after 06_create_t1_cea_cost_panel.sql has created
  `health s`.`t1_cea_cost_panel`, then export the result as CSV to:

    analysis/07_t1_glp1ra_vs_sglt2i/input/t1_cea_cost_panel.csv

Notes:
  - This query does not create or modify any table.
  - Keep UTF-8 column names/header in the exported CSV.
  - R script 07_t1_cea_cost_analysis.R reads this CSV directly and does not
    need a database connection.
*/

SELECT
  `pid`,
  `actual_drug`,
  `index_dt`,
  `index_discharge_dt`,
  `t0_dt`,
  `actual_drug_dt`,
  `quarter`,
  `interval_start_day`,
  `interval_end_day`,
  `planned_days_in_interval`,
  `interval_start_dt`,
  `interval_end_dt`,
  `observed_interval_end_dt`,
  `observed_days_in_interval`,
  `observed_fraction_in_interval`,
  `admin_end_dt`,
  `horizon_end_dt`,
  `loss_to_followup_dt`,
  `cea_end_dt`,
  `is_observed_interval`,
  `censored_interval`,
  `n_claims`,
  `cea_primary_total_cost`,
  `cea_primary_self_paid_cost`,
  `cea_primary_payer_proxy_cost`,
  `all_cause_total_cost`,
  `all_cause_payer_cost`,
  `all_cause_self_paid_cost`,
  `all_cause_oop_cost`,
  `study_drug_total_cost`,
  `study_drug_transaction_cost`,
  `study_drug_self_paid_cost`,
  `other_antidiabetic_total_cost`,
  `other_antidiabetic_transaction_cost`,
  `other_antidiabetic_self_paid_cost`,
  `cv_prevention_drug_total_cost`,
  `cv_prevention_drug_transaction_cost`,
  `cv_prevention_drug_self_paid_cost`,
  `recurrent_stroke_hosp_total_cost`,
  `recurrent_stroke_hosp_payer_cost`,
  `recurrent_stroke_hosp_self_paid_cost`,
  `hemorrhagic_stroke_hosp_total_cost`,
  `hemorrhagic_stroke_hosp_payer_cost`,
  `hemorrhagic_stroke_hosp_self_paid_cost`,
  `mi_hosp_total_cost`,
  `mi_hosp_payer_cost`,
  `mi_hosp_self_paid_cost`,
  `hhf_hosp_total_cost`,
  `hhf_hosp_payer_cost`,
  `hhf_hosp_self_paid_cost`,
  `noncv_hosp_total_cost`,
  `noncv_hosp_payer_cost`,
  `noncv_hosp_self_paid_cost`,
  `all_cause_outpatient_total_cost`,
  `all_cause_outpatient_payer_cost`,
  `all_cause_outpatient_self_paid_cost`
FROM `health s`.`t1_cea_cost_panel`
ORDER BY `pid`, `quarter`;
