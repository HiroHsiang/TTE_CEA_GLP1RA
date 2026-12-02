/*
Purpose:
  Export a patient-quarter panel for CEA-aligned absolute effectiveness and
  descriptive recurrent-event / claim-activity QC.

How to use:
  1) Run 06_create_t1_cea_cost_panel.sql first.
  2) Run this read-only SELECT.
  3) Export the result as CSV to:

     analysis/07_t1_glp1ra_vs_sglt2i/input/t1_cea_event_counts_activity_panel.csv

Notes:
  - This query does not create or modify any table.
  - It uses the staged claim table created by 06_create_t1_cea_cost_panel.sql:
      `health s`.`t1_cea_cost_stage_claims_enriched`
    This avoids a fresh full scan of the raw settlement table.
  - Event counts are distinct settlement serial numbers (`lsh`) within each
    patient-quarter. They are intended for burden/QC outputs, not to replace
    the first-event outcome dates in `t1_ccw_main_analysis_input.csv`.
  - The no-claim and severe-terminal-hospitalization variables are proxies only.
    They must not be interpreted as confirmed death.
*/

WITH
cost_panel AS (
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
    `censored_interval`
  FROM `health s`.`t1_cea_cost_panel`
),
patient_base AS (
  SELECT DISTINCT
    `pid`,
    `actual_drug`,
    `index_dt`,
    `index_discharge_dt`,
    `t0_dt`,
    `actual_drug_dt`,
    `admin_end_dt`,
    `horizon_end_dt`,
    `loss_to_followup_dt`,
    `cea_end_dt`
  FROM cost_panel
),
claim_counts AS (
  SELECT
    c.`pid`,
    c.`quarter`,
    COUNT(DISTINCT c.`lsh`) AS `n_followup_claim_lsh`,
    COUNT(DISTINCT CASE WHEN c.`is_inpatient` = 1 THEN c.`lsh` END) AS `n_inpatient_claim_lsh`,
    COUNT(DISTINCT CASE WHEN c.`is_inpatient` = 0 THEN c.`lsh` END) AS `n_non_inpatient_claim_lsh`,

    COUNT(DISTINCT CASE WHEN c.`event_hosp_class` = 'recurrent_stroke' THEN c.`lsh` END) AS `n_recurrent_stroke_hosp_lsh`,
    COUNT(DISTINCT CASE WHEN c.`event_hosp_class` = 'hemorrhagic_stroke' THEN c.`lsh` END) AS `n_hemorrhagic_stroke_hosp_lsh`,
    COUNT(DISTINCT CASE WHEN c.`event_hosp_class` = 'mi' THEN c.`lsh` END) AS `n_mi_hosp_lsh`,
    COUNT(DISTINCT CASE WHEN c.`event_hosp_class` = 'hhf' THEN c.`lsh` END) AS `n_hhf_hosp_lsh`,
    COUNT(DISTINCT CASE WHEN c.`event_hosp_class` = 'noncv_hosp' THEN c.`lsh` END) AS `n_noncv_hosp_lsh`,

    MIN(CASE WHEN c.`event_hosp_class` = 'recurrent_stroke' THEN c.`claim_dt` END) AS `first_recurrent_stroke_hosp_dt_in_q`,
    MAX(CASE WHEN c.`event_hosp_class` = 'recurrent_stroke' THEN c.`claim_dt` END) AS `last_recurrent_stroke_hosp_dt_in_q`,
    MIN(CASE WHEN c.`event_hosp_class` = 'hemorrhagic_stroke' THEN c.`claim_dt` END) AS `first_hemorrhagic_stroke_hosp_dt_in_q`,
    MIN(CASE WHEN c.`event_hosp_class` = 'mi' THEN c.`claim_dt` END) AS `first_mi_hosp_dt_in_q`,
    MIN(CASE WHEN c.`event_hosp_class` = 'hhf' THEN c.`claim_dt` END) AS `first_hhf_hosp_dt_in_q`,
    MIN(CASE WHEN c.`event_hosp_class` = 'noncv_hosp' THEN c.`claim_dt` END) AS `first_noncv_hosp_dt_in_q`,

    MIN(c.`claim_dt`) AS `first_claim_dt_in_q`,
    MAX(c.`claim_dt`) AS `last_claim_dt_in_q`
  FROM `health s`.`t1_cea_cost_stage_claims_enriched` c
  WHERE c.`quarter` BETWEEN 1 AND 8
  GROUP BY c.`pid`, c.`quarter`
),
severe_terminal_dx_claims AS (
  SELECT DISTINCT
    c.`pid`,
    c.`quarter`,
    c.`lsh`,
    c.`claim_dt`
  FROM `health s`.`t1_cea_cost_stage_claims_enriched` c
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = c.`lsh`
  WHERE c.`quarter` BETWEEN 1 AND 8
    AND c.`is_inpatient` = 1
    AND (
      /*
        Death-enriched but non-confirmatory severe hospitalization proxy:
        cardiac arrest, respiratory failure, shock, sepsis, coma, or palliative
        care coding. This is QC/sensitivity material only.
      */
      dx.`诊断编码` LIKE 'I46%'
      OR dx.`诊断编码` LIKE 'J96%'
      OR dx.`诊断编码` LIKE 'R57%'
      OR dx.`诊断编码` LIKE 'A40%'
      OR dx.`诊断编码` LIKE 'A41%'
      OR dx.`诊断编码` LIKE 'R40%'
      OR dx.`诊断编码` LIKE 'Z51.5%'
    )
),
severe_terminal_counts AS (
  SELECT
    `pid`,
    `quarter`,
    COUNT(DISTINCT `lsh`) AS `n_severe_terminal_proxy_hosp_lsh`,
    MIN(`claim_dt`) AS `first_severe_terminal_proxy_hosp_dt_in_q`,
    MAX(`claim_dt`) AS `last_severe_terminal_proxy_hosp_dt_in_q`
  FROM severe_terminal_dx_claims
  GROUP BY `pid`, `quarter`
),
patient_claim_activity AS (
  SELECT
    c.`pid`,
    COUNT(DISTINCT c.`lsh`) AS `n_followup_claim_lsh_24m`,
    COUNT(DISTINCT CASE WHEN c.`is_inpatient` = 1 THEN c.`lsh` END) AS `n_inpatient_claim_lsh_24m`,
    COUNT(DISTINCT CASE WHEN c.`is_inpatient` = 0 THEN c.`lsh` END) AS `n_non_inpatient_claim_lsh_24m`,
    MIN(c.`claim_dt`) AS `first_claim_dt_24m`,
    MAX(c.`claim_dt`) AS `last_claim_dt_24m`,
    MIN(CASE WHEN c.`is_inpatient` = 1 THEN c.`claim_dt` END) AS `first_inpatient_claim_dt_24m`,
    MAX(CASE WHEN c.`is_inpatient` = 1 THEN c.`claim_dt` END) AS `last_inpatient_claim_dt_24m`,
    MIN(CASE WHEN c.`event_hosp_class` <> 'non_inpatient' THEN c.`claim_dt` END) AS `first_hosp_dt_24m`,
    MAX(CASE WHEN c.`event_hosp_class` <> 'non_inpatient' THEN c.`claim_dt` END) AS `last_hosp_dt_24m`,

    COUNT(DISTINCT CASE WHEN c.`event_hosp_class` = 'recurrent_stroke' THEN c.`lsh` END) AS `n_recurrent_stroke_hosp_lsh_24m`,
    COUNT(DISTINCT CASE WHEN c.`event_hosp_class` = 'hemorrhagic_stroke' THEN c.`lsh` END) AS `n_hemorrhagic_stroke_hosp_lsh_24m`,
    COUNT(DISTINCT CASE WHEN c.`event_hosp_class` = 'mi' THEN c.`lsh` END) AS `n_mi_hosp_lsh_24m`,
    COUNT(DISTINCT CASE WHEN c.`event_hosp_class` = 'hhf' THEN c.`lsh` END) AS `n_hhf_hosp_lsh_24m`,
    COUNT(DISTINCT CASE WHEN c.`event_hosp_class` = 'noncv_hosp' THEN c.`lsh` END) AS `n_noncv_hosp_lsh_24m`,

    MIN(CASE WHEN c.`event_hosp_class` = 'recurrent_stroke' THEN c.`claim_dt` END) AS `first_recurrent_stroke_hosp_dt_24m`,
    MAX(CASE WHEN c.`event_hosp_class` = 'recurrent_stroke' THEN c.`claim_dt` END) AS `last_recurrent_stroke_hosp_dt_24m`
  FROM `health s`.`t1_cea_cost_stage_claims_enriched` c
  WHERE c.`quarter` BETWEEN 1 AND 8
  GROUP BY c.`pid`
),
patient_severe_activity AS (
  SELECT
    `pid`,
    COUNT(DISTINCT `lsh`) AS `n_severe_terminal_proxy_hosp_lsh_24m`,
    MIN(`claim_dt`) AS `first_severe_terminal_proxy_hosp_dt_24m`,
    MAX(`claim_dt`) AS `last_severe_terminal_proxy_hosp_dt_24m`
  FROM severe_terminal_dx_claims
  GROUP BY `pid`
),
patient_activity AS (
  SELECT
    pb.`pid`,
    COALESCE(pa.`n_followup_claim_lsh_24m`, 0) AS `n_followup_claim_lsh_24m`,
    COALESCE(pa.`n_inpatient_claim_lsh_24m`, 0) AS `n_inpatient_claim_lsh_24m`,
    COALESCE(pa.`n_non_inpatient_claim_lsh_24m`, 0) AS `n_non_inpatient_claim_lsh_24m`,
    pa.`first_claim_dt_24m`,
    pa.`last_claim_dt_24m`,
    pa.`first_inpatient_claim_dt_24m`,
    pa.`last_inpatient_claim_dt_24m`,
    pa.`first_hosp_dt_24m`,
    pa.`last_hosp_dt_24m`,
    COALESCE(pa.`n_recurrent_stroke_hosp_lsh_24m`, 0) AS `n_recurrent_stroke_hosp_lsh_24m`,
    COALESCE(pa.`n_hemorrhagic_stroke_hosp_lsh_24m`, 0) AS `n_hemorrhagic_stroke_hosp_lsh_24m`,
    COALESCE(pa.`n_mi_hosp_lsh_24m`, 0) AS `n_mi_hosp_lsh_24m`,
    COALESCE(pa.`n_hhf_hosp_lsh_24m`, 0) AS `n_hhf_hosp_lsh_24m`,
    COALESCE(pa.`n_noncv_hosp_lsh_24m`, 0) AS `n_noncv_hosp_lsh_24m`,
    pa.`first_recurrent_stroke_hosp_dt_24m`,
    pa.`last_recurrent_stroke_hosp_dt_24m`,
    COALESCE(psa.`n_severe_terminal_proxy_hosp_lsh_24m`, 0) AS `n_severe_terminal_proxy_hosp_lsh_24m`,
    psa.`first_severe_terminal_proxy_hosp_dt_24m`,
    psa.`last_severe_terminal_proxy_hosp_dt_24m`,

    CASE WHEN pa.`last_claim_dt_24m` IS NULL THEN 1 ELSE 0 END AS `no_followup_claim_after_t0`,
    DATEDIFF(
      STR_TO_DATE(CAST(pb.`cea_end_dt` AS CHAR), '%Y%m%d'),
      STR_TO_DATE(CAST(pb.`t0_dt` AS CHAR), '%Y%m%d')
    ) AS `days_t0_to_cea_end`,
    CASE
      WHEN pa.`last_claim_dt_24m` IS NULL THEN NULL
      ELSE DATEDIFF(
        STR_TO_DATE(CAST(pb.`cea_end_dt` AS CHAR), '%Y%m%d'),
        STR_TO_DATE(CAST(pa.`last_claim_dt_24m` AS CHAR), '%Y%m%d')
      )
    END AS `days_last_claim_to_cea_end`,
    CASE
      WHEN pa.`last_claim_dt_24m` IS NULL THEN 1
      WHEN DATEDIFF(
        STR_TO_DATE(CAST(pb.`cea_end_dt` AS CHAR), '%Y%m%d'),
        STR_TO_DATE(CAST(pa.`last_claim_dt_24m` AS CHAR), '%Y%m%d')
      ) >= 180 THEN 1
      ELSE 0
    END AS `no_claim_ge_180d_before_cea_end_proxy`,
    CASE
      WHEN COALESCE(psa.`n_severe_terminal_proxy_hosp_lsh_24m`, 0) > 0 THEN 1
      ELSE 0
    END AS `any_severe_terminal_proxy_hosp_24m`
  FROM patient_base pb
  LEFT JOIN patient_claim_activity pa
    ON pa.`pid` = pb.`pid`
  LEFT JOIN patient_severe_activity psa
    ON psa.`pid` = pb.`pid`
)
SELECT
  cp.`pid`,
  cp.`actual_drug`,
  cp.`index_dt`,
  cp.`index_discharge_dt`,
  cp.`t0_dt`,
  cp.`actual_drug_dt`,
  cp.`quarter`,
  cp.`interval_start_day`,
  cp.`interval_end_day`,
  cp.`planned_days_in_interval`,
  cp.`interval_start_dt`,
  cp.`interval_end_dt`,
  cp.`observed_interval_end_dt`,
  cp.`observed_days_in_interval`,
  cp.`observed_fraction_in_interval`,
  cp.`admin_end_dt`,
  cp.`horizon_end_dt`,
  cp.`loss_to_followup_dt`,
  cp.`cea_end_dt`,
  cp.`is_observed_interval`,
  cp.`censored_interval`,

  COALESCE(cc.`n_followup_claim_lsh`, 0) AS `n_followup_claim_lsh`,
  COALESCE(cc.`n_inpatient_claim_lsh`, 0) AS `n_inpatient_claim_lsh`,
  COALESCE(cc.`n_non_inpatient_claim_lsh`, 0) AS `n_non_inpatient_claim_lsh`,
  cc.`first_claim_dt_in_q`,
  cc.`last_claim_dt_in_q`,

  COALESCE(cc.`n_recurrent_stroke_hosp_lsh`, 0) AS `n_recurrent_stroke_hosp_lsh`,
  CASE WHEN COALESCE(cc.`n_recurrent_stroke_hosp_lsh`, 0) > 0 THEN 1 ELSE 0 END AS `any_recurrent_stroke_hosp`,
  cc.`first_recurrent_stroke_hosp_dt_in_q`,
  cc.`last_recurrent_stroke_hosp_dt_in_q`,

  COALESCE(cc.`n_hemorrhagic_stroke_hosp_lsh`, 0) AS `n_hemorrhagic_stroke_hosp_lsh`,
  CASE WHEN COALESCE(cc.`n_hemorrhagic_stroke_hosp_lsh`, 0) > 0 THEN 1 ELSE 0 END AS `any_hemorrhagic_stroke_hosp`,
  cc.`first_hemorrhagic_stroke_hosp_dt_in_q`,

  COALESCE(cc.`n_mi_hosp_lsh`, 0) AS `n_mi_hosp_lsh`,
  CASE WHEN COALESCE(cc.`n_mi_hosp_lsh`, 0) > 0 THEN 1 ELSE 0 END AS `any_mi_hosp`,
  cc.`first_mi_hosp_dt_in_q`,

  COALESCE(cc.`n_hhf_hosp_lsh`, 0) AS `n_hhf_hosp_lsh`,
  CASE WHEN COALESCE(cc.`n_hhf_hosp_lsh`, 0) > 0 THEN 1 ELSE 0 END AS `any_hhf_hosp`,
  cc.`first_hhf_hosp_dt_in_q`,

  COALESCE(cc.`n_noncv_hosp_lsh`, 0) AS `n_noncv_hosp_lsh`,
  CASE WHEN COALESCE(cc.`n_noncv_hosp_lsh`, 0) > 0 THEN 1 ELSE 0 END AS `any_noncv_hosp`,
  cc.`first_noncv_hosp_dt_in_q`,

  COALESCE(stc.`n_severe_terminal_proxy_hosp_lsh`, 0) AS `n_severe_terminal_proxy_hosp_lsh`,
  CASE WHEN COALESCE(stc.`n_severe_terminal_proxy_hosp_lsh`, 0) > 0 THEN 1 ELSE 0 END AS `any_severe_terminal_proxy_hosp`,
  stc.`first_severe_terminal_proxy_hosp_dt_in_q`,
  stc.`last_severe_terminal_proxy_hosp_dt_in_q`,

  pa.`n_followup_claim_lsh_24m`,
  pa.`n_inpatient_claim_lsh_24m`,
  pa.`n_non_inpatient_claim_lsh_24m`,
  pa.`first_claim_dt_24m`,
  pa.`last_claim_dt_24m`,
  pa.`first_inpatient_claim_dt_24m`,
  pa.`last_inpatient_claim_dt_24m`,
  pa.`first_hosp_dt_24m`,
  pa.`last_hosp_dt_24m`,
  pa.`n_recurrent_stroke_hosp_lsh_24m`,
  pa.`n_hemorrhagic_stroke_hosp_lsh_24m`,
  pa.`n_mi_hosp_lsh_24m`,
  pa.`n_hhf_hosp_lsh_24m`,
  pa.`n_noncv_hosp_lsh_24m`,
  pa.`first_recurrent_stroke_hosp_dt_24m`,
  pa.`last_recurrent_stroke_hosp_dt_24m`,
  pa.`n_severe_terminal_proxy_hosp_lsh_24m`,
  pa.`first_severe_terminal_proxy_hosp_dt_24m`,
  pa.`last_severe_terminal_proxy_hosp_dt_24m`,
  pa.`no_followup_claim_after_t0`,
  pa.`days_t0_to_cea_end`,
  pa.`days_last_claim_to_cea_end`,
  pa.`no_claim_ge_180d_before_cea_end_proxy`,
  pa.`any_severe_terminal_proxy_hosp_24m`
FROM cost_panel cp
LEFT JOIN claim_counts cc
  ON cc.`pid` = cp.`pid`
 AND cc.`quarter` = cp.`quarter`
LEFT JOIN severe_terminal_counts stc
  ON stc.`pid` = cp.`pid`
 AND stc.`quarter` = cp.`quarter`
LEFT JOIN patient_activity pa
  ON pa.`pid` = cp.`pid`
ORDER BY cp.`pid`, cp.`quarter`;
