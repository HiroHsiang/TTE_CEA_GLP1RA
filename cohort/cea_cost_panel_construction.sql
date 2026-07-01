/*
Purpose:
  Build `health s`.`t1_cea_cost_panel` for the T1 CEA analysis.

Why this version:
  The earlier single-CTE version could run for many hours in MySQL because large
  CTEs were materialized without useful intermediate indexes. This staged version
  first reduces claims to the T1 cohort and 24-month horizon, adds indexes, and
  then aggregates by patient-quarter.

Inputs:
  `health s`.`t1_ccw_cohort`
  `health s`.`t1_cohort_full`
  `health s`.`cohort_结算记录`
  `health s`.`cohort_明细记录`
  `health s`.`cohort_住院诊断记录`
  `health s`.`tte_drug_codebook`

Outputs:
  Main:
    `health s`.`t1_cea_cost_panel`
  Staging:
    `health s`.`t1_cea_cost_stage_claims`
    `health s`.`t1_cea_cost_stage_claim_dx`
    `health s`.`t1_cea_cost_stage_claims_enriched`
    `health s`.`t1_cea_cost_stage_patient_quarters`
    `health s`.`t1_cea_cost_stage_drug_items`
    `health s`.`t1_cea_cost_stage_settlement_q`
    `health s`.`t1_cea_cost_stage_drug_q`

Design:
  - T0 = index_discharge_dt from `t1_ccw_cohort`.
  - Cost horizon = 24 months, split into 8 approximately 3-month intervals:
      0, 91, 183, 274, 365, 456, 548, 639, 730 days.
  - Index hospitalization cost is excluded:
      * claims on or before T0 are excluded;
      * the index_lsh claim is excluded even if a settlement record appears
        after T0.
  - Cost follow-up is NOT censored at recurrent stroke or MACE-H. Post-event
    costs remain part of the CEA.
  - Empty claim intervals are treated as observed zero-cost intervals unless
    explicit loss_to_followup occurs before the interval ends.
  - Main CEA cost is disease-relevant total medical cost, approximating the
    claims-captured direct medical cost component under a societal perspective:
      non-inpatient disease-relevant drug total cost
      + mutually exclusive CV/neurovascular event hospitalization total cost.
  - Sensitivity/QC cost perspectives are retained:
      * all-cause total medical cost;
      * fund-paid payer cost from settlement-level fund payment fields;
      * self-borne/self-paid cost captured in claims.
        In this script, `self_paid` means the patient-borne amount defined as
        insurance-settlement-outside self-pay plus classified self-burden
        (xianxing zifu). It is not a narrow cash-payment-only field.
  - Negative payment/cost rows are retained. They usually represent refund or
    reversal records and should offset corresponding positive rows when costs
    are aggregated. The final QC flags negative patient-quarter sums.
  - `t1_cea_cost_stage_drug_items` intentionally retains all non-inpatient
    detail rows, including `other_detail`, so the final QC can inspect large
    uncaptured drug/detail categories without rescanning the raw detail table.
  - Varchar payer fields may contain '.', so numeric casting is guarded by REGEXP.

How to run:
  Execute this SQL locally in MySQL after `t1_ccw_cohort` has been built.
  This script creates/drops tables and scans claims tables; Codex should not run
  it automatically.
*/

SET NAMES utf8mb4;

DROP TABLE IF EXISTS `health s`.`t1_cea_cost_panel`;
DROP TABLE IF EXISTS `health s`.`t1_cea_cost_stage_drug_q`;
DROP TABLE IF EXISTS `health s`.`t1_cea_cost_stage_settlement_q`;
DROP TABLE IF EXISTS `health s`.`t1_cea_cost_stage_drug_items`;
DROP TABLE IF EXISTS `health s`.`t1_cea_cost_stage_patient_quarters`;
DROP TABLE IF EXISTS `health s`.`t1_cea_cost_stage_claims_enriched`;
DROP TABLE IF EXISTS `health s`.`t1_cea_cost_stage_claim_dx`;
DROP TABLE IF EXISTS `health s`.`t1_cea_cost_stage_claims`;

CREATE TABLE `health s`.`t1_cea_cost_stage_claims` AS
WITH
cohort AS (
  SELECT
    c.`人员编号` AS `pid`,
    c.`arm` AS `actual_drug`,
    c.`index_lsh`,
    c.`index_dt`,
    c.`index_discharge_dt`,
    c.`t0_dt`,
    c.`actual_drug_dt`,
    STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d') AS `t0_date`,
    CAST(DATE_FORMAT(
      DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 730 DAY),
      '%Y%m%d'
    ) AS UNSIGNED) AS `horizon_end_dt`,
    CASE
      WHEN f.`censor_reason` = 'loss_followup'
      THEN CAST(NULLIF(f.`loss_to_followup_dt`, 0) AS UNSIGNED)
      ELSE NULL
    END AS `loss_to_followup_dt`,
    LEAST(
      CAST(DATE_FORMAT(
        DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 730 DAY),
        '%Y%m%d'
      ) AS UNSIGNED),
      20241231,
      COALESCE(
        CASE
          WHEN f.`censor_reason` = 'loss_followup'
          THEN CAST(NULLIF(f.`loss_to_followup_dt`, 0) AS UNSIGNED)
          ELSE NULL
        END,
        20241231
      )
    ) AS `cea_end_dt`
  FROM `health s`.`t1_ccw_cohort` c
  LEFT JOIN `health s`.`t1_cohort_full` f
    ON f.`人员编号` = c.`人员编号`
),
claims_raw AS (
  SELECT
    c.`pid`,
    c.`actual_drug`,
    c.`index_lsh`,
    c.`index_dt`,
    c.`index_discharge_dt`,
    c.`t0_dt`,
    c.`actual_drug_dt`,
    j.`lsh`,
    j.`结算日期` AS `claim_dt`,
    DATEDIFF(
      STR_TO_DATE(CAST(j.`结算日期` AS CHAR), '%Y%m%d'),
      c.`t0_date`
    ) AS `days_since_t0`,
    j.`结算类型（大类）`,
    j.`结算类型（小类）`,
    j.`定点医疗机构或药店类型`,
    COALESCE(j.`总费用`, 0) AS `all_cause_total_cost`,
    /*
      Patient-borne cost sensitivity:
        settlement-level self pay outside the insurance settlement range
        + classified self-burden / prior self-pay.
      This deliberately includes both components instead of using a narrower
      payment-only field.
    */
    (
      COALESCE(j.`医保结算范围外自费（全自费和超限价自费）`, 0) +
      COALESCE(j.`分类自负（先行自负）`, 0)
    ) AS `all_cause_self_paid_cost`,
    REPLACE(TRIM(COALESCE(j.`统筹段统筹基金支付`, '')), ',', '') AS `tc_pay_clean`,
    REPLACE(TRIM(COALESCE(j.`附加段附加基金支付`, '')), ',', '') AS `fj_pay_clean`
  FROM cohort c
  INNER JOIN `health s`.`cohort_结算记录` j
    ON j.`人员编号` = c.`pid`
   AND j.`结算日期` > c.`t0_dt`
   AND j.`结算日期` <= c.`cea_end_dt`
   AND j.`lsh` <> c.`index_lsh`
)
SELECT
  r.`pid`,
  r.`actual_drug`,
  r.`index_dt`,
  r.`index_discharge_dt`,
  r.`t0_dt`,
  r.`actual_drug_dt`,
  r.`lsh`,
  r.`claim_dt`,
  r.`days_since_t0`,
  CASE
    WHEN r.`days_since_t0` > 0 AND r.`days_since_t0` <= 91 THEN 1
    WHEN r.`days_since_t0` > 91 AND r.`days_since_t0` <= 183 THEN 2
    WHEN r.`days_since_t0` > 183 AND r.`days_since_t0` <= 274 THEN 3
    WHEN r.`days_since_t0` > 274 AND r.`days_since_t0` <= 365 THEN 4
    WHEN r.`days_since_t0` > 365 AND r.`days_since_t0` <= 456 THEN 5
    WHEN r.`days_since_t0` > 456 AND r.`days_since_t0` <= 548 THEN 6
    WHEN r.`days_since_t0` > 548 AND r.`days_since_t0` <= 639 THEN 7
    WHEN r.`days_since_t0` > 639 AND r.`days_since_t0` <= 730 THEN 8
    ELSE NULL
  END AS `quarter`,
  r.`结算类型（大类）`,
  r.`结算类型（小类）`,
  r.`定点医疗机构或药店类型`,
  CAST(r.`all_cause_total_cost` AS DECIMAL(18, 2)) AS `all_cause_total_cost`,
  CAST(r.`all_cause_self_paid_cost` AS DECIMAL(18, 2)) AS `all_cause_self_paid_cost`,
  CAST((
    CASE
      WHEN r.`tc_pay_clean` REGEXP '^-?[0-9]+(\\.[0-9]+)?$'
      THEN CAST(r.`tc_pay_clean` AS DECIMAL(18, 2))
      ELSE 0
    END +
    CASE
      WHEN r.`fj_pay_clean` REGEXP '^-?[0-9]+(\\.[0-9]+)?$'
      THEN CAST(r.`fj_pay_clean` AS DECIMAL(18, 2))
      ELSE 0
    END
  ) AS DECIMAL(18, 2)) AS `all_cause_payer_cost`,
  CASE
    WHEN r.`tc_pay_clean` <> '' AND r.`tc_pay_clean` NOT REGEXP '^-?[0-9]+(\\.[0-9]+)?$'
    THEN 1 ELSE 0
  END AS `invalid_tc_pay`,
  CASE
    WHEN r.`fj_pay_clean` <> '' AND r.`fj_pay_clean` NOT REGEXP '^-?[0-9]+(\\.[0-9]+)?$'
    THEN 1 ELSE 0
  END AS `invalid_fj_pay`,
  CASE
    WHEN r.`结算类型（大类）` = '住院急观'
      OR r.`结算类型（小类）` LIKE '%出院%'
      OR r.`结算类型（小类）` LIKE '%住院%'
      OR r.`结算类型（小类）` LIKE '%急观%'
    THEN 1 ELSE 0
  END AS `is_inpatient`,
  CASE
    WHEN r.`结算类型（大类）` = '门急诊'
      OR r.`结算类型（小类）` LIKE '%门诊%'
      OR r.`结算类型（小类）` LIKE '%急诊%'
      OR r.`结算类型（小类）` LIKE '%挂号%'
    THEN 1 ELSE 0
  END AS `is_outpatient`
FROM claims_raw r
WHERE r.`days_since_t0` > 0
  AND r.`days_since_t0` <= 730;

ALTER TABLE `health s`.`t1_cea_cost_stage_claims`
  ADD KEY `idx_t1_cea_claims_pid_q` (`pid`, `quarter`),
  ADD KEY `idx_t1_cea_claims_lsh` (`lsh`),
  ADD KEY `idx_t1_cea_claims_q` (`quarter`),
  ADD KEY `idx_t1_cea_claims_inp` (`is_inpatient`);

CREATE TABLE `health s`.`t1_cea_cost_stage_claim_dx` AS
SELECT
  c.`lsh`,
  MAX(CASE WHEN dx.`诊断编码` LIKE 'I63%' THEN 1 ELSE 0 END) AS `has_recurrent_stroke_dx`,
  MAX(CASE WHEN dx.`诊断编码` LIKE 'I21%' OR dx.`诊断编码` LIKE 'I22%' THEN 1 ELSE 0 END) AS `has_mi_dx`,
  MAX(CASE WHEN dx.`诊断编码` LIKE 'I50%' THEN 1 ELSE 0 END) AS `has_hhf_dx`,
  MAX(CASE
    WHEN dx.`诊断编码` LIKE 'I60%'
      OR dx.`诊断编码` LIKE 'I61%'
      OR dx.`诊断编码` LIKE 'I62%'
    THEN 1 ELSE 0 END) AS `has_hemorrhagic_stroke_dx`
FROM `health s`.`t1_cea_cost_stage_claims` c
LEFT JOIN `health s`.`cohort_住院诊断记录` dx
  ON dx.`流水号` = c.`lsh`
GROUP BY c.`lsh`;

ALTER TABLE `health s`.`t1_cea_cost_stage_claim_dx`
  ADD PRIMARY KEY (`lsh`);

CREATE TABLE `health s`.`t1_cea_cost_stage_claims_enriched` AS
SELECT
  c.*,
  /*
    Keep a legacy OOP alias for downstream readability, but its content is the
    claims-captured self-borne/self-paid amount:
      range-outside self-pay + classification self-borne amount.
    We do not force non-negativity because refund/reversal rows should offset
    positive payment rows during aggregation.
  */
  c.`all_cause_self_paid_cost` AS `all_cause_oop_cost`,
  COALESCE(dx.`has_recurrent_stroke_dx`, 0) AS `has_recurrent_stroke_dx`,
  COALESCE(dx.`has_mi_dx`, 0) AS `has_mi_dx`,
  COALESCE(dx.`has_hhf_dx`, 0) AS `has_hhf_dx`,
  COALESCE(dx.`has_hemorrhagic_stroke_dx`, 0) AS `has_hemorrhagic_stroke_dx`,
  CASE
    WHEN c.`is_inpatient` = 1 AND COALESCE(dx.`has_recurrent_stroke_dx`, 0) = 1
    THEN 'recurrent_stroke'
    WHEN c.`is_inpatient` = 1 AND COALESCE(dx.`has_hemorrhagic_stroke_dx`, 0) = 1
    THEN 'hemorrhagic_stroke'
    WHEN c.`is_inpatient` = 1 AND COALESCE(dx.`has_mi_dx`, 0) = 1
    THEN 'mi'
    WHEN c.`is_inpatient` = 1 AND COALESCE(dx.`has_hhf_dx`, 0) = 1
    THEN 'hhf'
    WHEN c.`is_inpatient` = 1
    THEN 'noncv_hosp'
    ELSE 'non_inpatient'
  END AS `event_hosp_class`
FROM `health s`.`t1_cea_cost_stage_claims` c
LEFT JOIN `health s`.`t1_cea_cost_stage_claim_dx` dx
  ON dx.`lsh` = c.`lsh`;

ALTER TABLE `health s`.`t1_cea_cost_stage_claims_enriched`
  ADD KEY `idx_t1_cea_claims_e_pid_q` (`pid`, `quarter`),
  ADD KEY `idx_t1_cea_claims_e_lsh` (`lsh`),
  ADD KEY `idx_t1_cea_claims_e_class` (`event_hosp_class`),
  ADD KEY `idx_t1_cea_claims_e_inp` (`is_inpatient`),
  ADD KEY `idx_t1_cea_claims_e_inp_lsh` (`is_inpatient`, `lsh`);

CREATE TABLE `health s`.`t1_cea_cost_stage_patient_quarters` AS
WITH
cohort AS (
  SELECT
    c.`人员编号` AS `pid`,
    c.`arm` AS `actual_drug`,
    c.`index_dt`,
    c.`index_discharge_dt`,
    c.`t0_dt`,
    c.`actual_drug_dt`,
    STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d') AS `t0_date`,
    CAST(DATE_FORMAT(
      DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 730 DAY),
      '%Y%m%d'
    ) AS UNSIGNED) AS `horizon_end_dt`,
    CASE
      WHEN f.`censor_reason` = 'loss_followup'
      THEN CAST(NULLIF(f.`loss_to_followup_dt`, 0) AS UNSIGNED)
      ELSE NULL
    END AS `loss_to_followup_dt`,
    LEAST(
      CAST(DATE_FORMAT(
        DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 730 DAY),
        '%Y%m%d'
      ) AS UNSIGNED),
      20241231,
      COALESCE(
        CASE
          WHEN f.`censor_reason` = 'loss_followup'
          THEN CAST(NULLIF(f.`loss_to_followup_dt`, 0) AS UNSIGNED)
          ELSE NULL
        END,
        20241231
      )
    ) AS `cea_end_dt`
  FROM `health s`.`t1_ccw_cohort` c
  LEFT JOIN `health s`.`t1_cohort_full` f
    ON f.`人员编号` = c.`人员编号`
),
quarter_grid AS (
  SELECT 1 AS `quarter`, 0 AS `start_day`, 91 AS `end_day`
  UNION ALL SELECT 2, 91, 183
  UNION ALL SELECT 3, 183, 274
  UNION ALL SELECT 4, 274, 365
  UNION ALL SELECT 5, 365, 456
  UNION ALL SELECT 6, 456, 548
  UNION ALL SELECT 7, 548, 639
  UNION ALL SELECT 8, 639, 730
)
SELECT
  c.`pid`,
  c.`actual_drug`,
  c.`index_dt`,
  c.`index_discharge_dt`,
  c.`t0_dt`,
  c.`actual_drug_dt`,
  q.`quarter`,
  q.`start_day` AS `interval_start_day`,
  q.`end_day` AS `interval_end_day`,
  (q.`end_day` - q.`start_day`) AS `planned_days_in_interval`,
  CAST(DATE_FORMAT(DATE_ADD(c.`t0_date`, INTERVAL q.`start_day` DAY), '%Y%m%d') AS UNSIGNED) AS `interval_start_dt`,
  CAST(DATE_FORMAT(DATE_ADD(c.`t0_date`, INTERVAL q.`end_day` DAY), '%Y%m%d') AS UNSIGNED) AS `interval_end_dt`,
  20241231 AS `admin_end_dt`,
  c.`horizon_end_dt`,
  c.`loss_to_followup_dt`,
  c.`cea_end_dt`,
  LEAST(
    CAST(DATE_FORMAT(DATE_ADD(c.`t0_date`, INTERVAL q.`end_day` DAY), '%Y%m%d') AS UNSIGNED),
    c.`cea_end_dt`
  ) AS `observed_interval_end_dt`,
  /*
    This is the denominator that downstream R code should use whenever a row is
    only partly observed because loss-to-follow-up occurs inside the interval.
    Do not subtract YYYYMMDD integers directly; use DATEDIFF on real dates.
  */
  GREATEST(
    DATEDIFF(
      STR_TO_DATE(CAST(LEAST(
        CAST(DATE_FORMAT(DATE_ADD(c.`t0_date`, INTERVAL q.`end_day` DAY), '%Y%m%d') AS UNSIGNED),
        c.`cea_end_dt`
      ) AS CHAR), '%Y%m%d'),
      DATE_ADD(c.`t0_date`, INTERVAL q.`start_day` DAY)
    ),
    0
  ) AS `observed_days_in_interval`,
  ROUND(
    GREATEST(
      DATEDIFF(
        STR_TO_DATE(CAST(LEAST(
          CAST(DATE_FORMAT(DATE_ADD(c.`t0_date`, INTERVAL q.`end_day` DAY), '%Y%m%d') AS UNSIGNED),
          c.`cea_end_dt`
        ) AS CHAR), '%Y%m%d'),
        DATE_ADD(c.`t0_date`, INTERVAL q.`start_day` DAY)
      ),
      0
    ) / NULLIF(q.`end_day` - q.`start_day`, 0),
    6
  ) AS `observed_fraction_in_interval`,
  CASE
    WHEN CAST(DATE_FORMAT(DATE_ADD(c.`t0_date`, INTERVAL q.`start_day` DAY), '%Y%m%d') AS UNSIGNED)
         < LEAST(
             CAST(DATE_FORMAT(DATE_ADD(c.`t0_date`, INTERVAL q.`end_day` DAY), '%Y%m%d') AS UNSIGNED),
             c.`cea_end_dt`
           )
    THEN 1 ELSE 0
  END AS `is_observed_interval`,
  CASE
    WHEN c.`loss_to_followup_dt` IS NOT NULL
     AND c.`loss_to_followup_dt` <
         CAST(DATE_FORMAT(DATE_ADD(c.`t0_date`, INTERVAL q.`end_day` DAY), '%Y%m%d') AS UNSIGNED)
     AND c.`loss_to_followup_dt` >
         CAST(DATE_FORMAT(DATE_ADD(c.`t0_date`, INTERVAL q.`start_day` DAY), '%Y%m%d') AS UNSIGNED)
    THEN 1 ELSE 0
  END AS `censored_interval`
FROM cohort c
CROSS JOIN quarter_grid q;

ALTER TABLE `health s`.`t1_cea_cost_stage_patient_quarters`
  ADD PRIMARY KEY (`pid`, `quarter`),
  ADD KEY `idx_t1_cea_pq_arm_q` (`actual_drug`, `quarter`),
  ADD KEY `idx_t1_cea_pq_obs` (`is_observed_interval`, `quarter`);

CREATE TABLE `health s`.`t1_cea_cost_stage_settlement_q` AS
SELECT
  c.`pid`,
  c.`quarter`,
  COUNT(DISTINCT c.`lsh`) AS `n_claims`,
  SUM(COALESCE(c.`all_cause_total_cost`, 0)) AS `all_cause_total_cost`,
  SUM(COALESCE(c.`all_cause_payer_cost`, 0)) AS `all_cause_payer_cost`,
  SUM(COALESCE(c.`all_cause_self_paid_cost`, 0)) AS `all_cause_self_paid_cost`,
  SUM(COALESCE(c.`all_cause_oop_cost`, 0)) AS `all_cause_oop_cost`,
  SUM(CASE WHEN c.`is_outpatient` = 1 THEN COALESCE(c.`all_cause_total_cost`, 0) ELSE 0 END) AS `all_cause_outpatient_total_cost`,
  SUM(CASE WHEN c.`is_outpatient` = 1 THEN COALESCE(c.`all_cause_payer_cost`, 0) ELSE 0 END) AS `all_cause_outpatient_payer_cost`,
  SUM(CASE WHEN c.`is_outpatient` = 1 THEN COALESCE(c.`all_cause_self_paid_cost`, 0) ELSE 0 END) AS `all_cause_outpatient_self_paid_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'recurrent_stroke'
           THEN COALESCE(c.`all_cause_total_cost`, 0) ELSE 0 END) AS `recurrent_stroke_hosp_total_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'recurrent_stroke'
           THEN COALESCE(c.`all_cause_payer_cost`, 0) ELSE 0 END) AS `recurrent_stroke_hosp_payer_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'recurrent_stroke'
           THEN COALESCE(c.`all_cause_self_paid_cost`, 0) ELSE 0 END) AS `recurrent_stroke_hosp_self_paid_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'hemorrhagic_stroke'
           THEN COALESCE(c.`all_cause_total_cost`, 0) ELSE 0 END) AS `hemorrhagic_stroke_hosp_total_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'hemorrhagic_stroke'
           THEN COALESCE(c.`all_cause_payer_cost`, 0) ELSE 0 END) AS `hemorrhagic_stroke_hosp_payer_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'hemorrhagic_stroke'
           THEN COALESCE(c.`all_cause_self_paid_cost`, 0) ELSE 0 END) AS `hemorrhagic_stroke_hosp_self_paid_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'mi'
           THEN COALESCE(c.`all_cause_total_cost`, 0) ELSE 0 END) AS `mi_hosp_total_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'mi'
           THEN COALESCE(c.`all_cause_payer_cost`, 0) ELSE 0 END) AS `mi_hosp_payer_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'mi'
           THEN COALESCE(c.`all_cause_self_paid_cost`, 0) ELSE 0 END) AS `mi_hosp_self_paid_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'hhf'
           THEN COALESCE(c.`all_cause_total_cost`, 0) ELSE 0 END) AS `hhf_hosp_total_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'hhf'
           THEN COALESCE(c.`all_cause_payer_cost`, 0) ELSE 0 END) AS `hhf_hosp_payer_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'hhf'
           THEN COALESCE(c.`all_cause_self_paid_cost`, 0) ELSE 0 END) AS `hhf_hosp_self_paid_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'noncv_hosp'
           THEN COALESCE(c.`all_cause_total_cost`, 0) ELSE 0 END) AS `noncv_hosp_total_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'noncv_hosp'
           THEN COALESCE(c.`all_cause_payer_cost`, 0) ELSE 0 END) AS `noncv_hosp_payer_cost`,
  SUM(CASE WHEN c.`event_hosp_class` = 'noncv_hosp'
           THEN COALESCE(c.`all_cause_self_paid_cost`, 0) ELSE 0 END) AS `noncv_hosp_self_paid_cost`
FROM `health s`.`t1_cea_cost_stage_claims_enriched` c
GROUP BY c.`pid`, c.`quarter`;

ALTER TABLE `health s`.`t1_cea_cost_stage_settlement_q`
  ADD PRIMARY KEY (`pid`, `quarter`);

CREATE TABLE `health s`.`t1_cea_cost_stage_drug_items` AS
WITH codebook_flags AS (
  SELECT
    `drug_code`,
    MAX(CASE WHEN `drug_class` IN ('GLP1RA', 'SGLT2I') THEN 1 ELSE 0 END) AS `is_study_drug_code`,
    MAX(CASE WHEN `drug_class` IN ('INSULIN', 'METFORMIN', 'SU', 'DPP4I', 'AGI', 'GLINIDE', 'TZD') THEN 1 ELSE 0 END) AS `is_other_antidiabetic_code`,
    MAX(CASE WHEN `drug_class` IN ('STATIN', 'ACEI', 'ARB', 'rivaroxaban', 'apixaban', 'dabigatran', 'edoxaban') THEN 1 ELSE 0 END) AS `is_cv_prevention_code`
  FROM `health s`.`tte_drug_codebook`
  GROUP BY `drug_code`
),
detail_raw AS (
  SELECT
    c.`pid`,
    c.`quarter`,
    c.`lsh`,
    d.`明细项目编码`,
    d.`明细项目名称`,
    /*
      Detail-level total cost is the main cost input for non-inpatient
      disease-relevant drugs. Negative values are retained as refund/reversal
      records and offset positives in patient-quarter sums.

      Detail-level patient-borne cost is computed as total detail cost minus
      transaction cost. Given the database definition of transaction cost
      (insurance-range cost minus classified self-burden), this equals
      out-of-insurance-range self-pay plus classified self-burden.
    */
    COALESCE(d.`明细项目费用（医保范围内+范围外自费）`, 0) AS `detail_total_cost`,
    COALESCE(d.`明细项目交易费用（=明细项目医保范围内费用-分类自负）`, 0) AS `detail_transaction_cost`,
    (
      COALESCE(d.`明细项目费用（医保范围内+范围外自费）`, 0) -
      COALESCE(d.`明细项目交易费用（=明细项目医保范围内费用-分类自负）`, 0)
    ) AS `detail_self_paid_cost`,
    COALESCE(cb.`is_study_drug_code`, 0) AS `is_study_drug_code`,
    COALESCE(cb.`is_other_antidiabetic_code`, 0) AS `is_other_antidiabetic_code`,
    COALESCE(cb.`is_cv_prevention_code`, 0) AS `is_cv_prevention_code`
  FROM `health s`.`t1_cea_cost_stage_claims_enriched` c
  INNER JOIN `health s`.`cohort_明细记录` d
    ON d.`流水号` = c.`lsh`
  LEFT JOIN codebook_flags cb
    ON cb.`drug_code` = d.`明细项目编码`
  WHERE c.`is_inpatient` = 0
),
detail_classified AS (
  SELECT
    d.*,
    CASE
      WHEN d.`is_study_drug_code` = 1 THEN 'study_drug'
      WHEN d.`is_other_antidiabetic_code` = 1
        OR d.`明细项目名称` LIKE '%胰岛素%'
        OR d.`明细项目名称` LIKE '%二甲双胍%'
        OR d.`明细项目名称` LIKE '%格列%'
        OR d.`明细项目名称` LIKE '%阿卡波糖%'
        OR d.`明细项目名称` LIKE '%伏格列波糖%'
        OR d.`明细项目名称` LIKE '%米格列醇%'
        OR d.`明细项目名称` LIKE '%吡格列酮%'
      THEN 'other_antidiabetic'
      WHEN d.`is_cv_prevention_code` = 1
        OR d.`明细项目名称` LIKE '%他汀%'
        OR d.`明细项目名称` LIKE '%阿司匹林%'
        OR d.`明细项目名称` LIKE '%氯吡格雷%'
        OR d.`明细项目名称` LIKE '%替格瑞洛%'
        OR d.`明细项目名称` LIKE '%华法林%'
        OR d.`明细项目名称` LIKE '%利伐沙班%'
        OR d.`明细项目名称` LIKE '%阿哌沙班%'
        OR d.`明细项目名称` LIKE '%达比加群%'
        OR d.`明细项目名称` LIKE '%依度沙班%'
        OR d.`明细项目名称` LIKE '%普利%'
        OR d.`明细项目名称` LIKE '%沙坦%'
        OR d.`明细项目名称` LIKE '%地平%'
        OR d.`明细项目名称` LIKE '%洛尔%'
        OR d.`明细项目名称` LIKE '%呋塞米%'
        OR d.`明细项目名称` LIKE '%托拉塞米%'
        OR d.`明细项目名称` LIKE '%螺内酯%'
        OR d.`明细项目名称` LIKE '%氢氯噻嗪%'
      THEN 'cv_prevention_drug'
      ELSE 'other_detail'
    END AS `detail_cost_class`
  FROM detail_raw d
)
SELECT
  `pid`,
  `quarter`,
  `lsh`,
  `明细项目编码`,
  `明细项目名称`,
  `detail_cost_class`,
  CAST(`detail_total_cost` AS DECIMAL(18, 2)) AS `detail_total_cost`,
  CAST(`detail_transaction_cost` AS DECIMAL(18, 2)) AS `detail_transaction_cost`,
  CAST(`detail_self_paid_cost` AS DECIMAL(18, 2)) AS `detail_self_paid_cost`
FROM detail_classified;

ALTER TABLE `health s`.`t1_cea_cost_stage_drug_items`
  ADD KEY `idx_t1_cea_drug_items_pid_q` (`pid`, `quarter`),
  ADD KEY `idx_t1_cea_drug_items_lsh` (`lsh`),
  ADD KEY `idx_t1_cea_drug_items_class` (`detail_cost_class`);

CREATE TABLE `health s`.`t1_cea_cost_stage_drug_q` AS
SELECT
  `pid`,
  `quarter`,
  SUM(CASE WHEN `detail_cost_class` = 'study_drug' THEN `detail_total_cost` ELSE 0 END) AS `study_drug_total_cost`,
  SUM(CASE WHEN `detail_cost_class` = 'study_drug' THEN `detail_transaction_cost` ELSE 0 END) AS `study_drug_transaction_cost`,
  SUM(CASE WHEN `detail_cost_class` = 'study_drug' THEN `detail_self_paid_cost` ELSE 0 END) AS `study_drug_self_paid_cost`,
  SUM(CASE WHEN `detail_cost_class` = 'other_antidiabetic' THEN `detail_total_cost` ELSE 0 END) AS `other_antidiabetic_total_cost`,
  SUM(CASE WHEN `detail_cost_class` = 'other_antidiabetic' THEN `detail_transaction_cost` ELSE 0 END) AS `other_antidiabetic_transaction_cost`,
  SUM(CASE WHEN `detail_cost_class` = 'other_antidiabetic' THEN `detail_self_paid_cost` ELSE 0 END) AS `other_antidiabetic_self_paid_cost`,
  SUM(CASE WHEN `detail_cost_class` = 'cv_prevention_drug' THEN `detail_total_cost` ELSE 0 END) AS `cv_prevention_drug_total_cost`,
  SUM(CASE WHEN `detail_cost_class` = 'cv_prevention_drug' THEN `detail_transaction_cost` ELSE 0 END) AS `cv_prevention_drug_transaction_cost`,
  SUM(CASE WHEN `detail_cost_class` = 'cv_prevention_drug' THEN `detail_self_paid_cost` ELSE 0 END) AS `cv_prevention_drug_self_paid_cost`
FROM `health s`.`t1_cea_cost_stage_drug_items`
GROUP BY `pid`, `quarter`;

ALTER TABLE `health s`.`t1_cea_cost_stage_drug_q`
  ADD PRIMARY KEY (`pid`, `quarter`);

CREATE TABLE `health s`.`t1_cea_cost_panel` AS
SELECT
  pq.`pid`,
  pq.`actual_drug`,
  pq.`index_dt`,
  pq.`index_discharge_dt`,
  pq.`t0_dt`,
  pq.`actual_drug_dt`,
  pq.`quarter`,
  pq.`interval_start_day`,
  pq.`interval_end_day`,
  pq.`planned_days_in_interval`,
  pq.`interval_start_dt`,
  pq.`interval_end_dt`,
  pq.`observed_interval_end_dt`,
  pq.`observed_days_in_interval`,
  pq.`observed_fraction_in_interval`,
  pq.`admin_end_dt`,
  pq.`horizon_end_dt`,
  pq.`loss_to_followup_dt`,
  pq.`cea_end_dt`,
  pq.`is_observed_interval`,
  pq.`censored_interval`,
  COALESCE(sq.`n_claims`, 0) AS `n_claims`,
  /*
    Primary analysis cost:
      disease-relevant, claims-captured total medical cost.
    This is the cost column to use for the main CEA denominator/numerator
    work, depending on whether the downstream model is cost-only, NMB, or ICER.
  */
  (
    COALESCE(dq.`study_drug_total_cost`, 0) +
    COALESCE(dq.`other_antidiabetic_total_cost`, 0) +
    COALESCE(dq.`cv_prevention_drug_total_cost`, 0) +
    COALESCE(sq.`recurrent_stroke_hosp_total_cost`, 0) +
    COALESCE(sq.`hemorrhagic_stroke_hosp_total_cost`, 0) +
    COALESCE(sq.`mi_hosp_total_cost`, 0) +
    COALESCE(sq.`hhf_hosp_total_cost`, 0)
  ) AS `cea_primary_total_cost`,
  /*
    Sensitivity perspective: self-borne/self-paid cost captured in claims.
    For non-inpatient drug details this is approximated as total detail cost
    minus detail transaction cost. For event hospitalizations this uses the
    settlement-level patient-borne definition:
      insurance-settlement-outside self-pay + classified self-burden.
  */
  (
    COALESCE(dq.`study_drug_self_paid_cost`, 0) +
    COALESCE(dq.`other_antidiabetic_self_paid_cost`, 0) +
    COALESCE(dq.`cv_prevention_drug_self_paid_cost`, 0) +
    COALESCE(sq.`recurrent_stroke_hosp_self_paid_cost`, 0) +
    COALESCE(sq.`hemorrhagic_stroke_hosp_self_paid_cost`, 0) +
    COALESCE(sq.`mi_hosp_self_paid_cost`, 0) +
    COALESCE(sq.`hhf_hosp_self_paid_cost`, 0)
  ) AS `cea_primary_self_paid_cost`,
  /*
    Auxiliary transaction/fund-paid proxy retained for QC and exploratory
    payer-perspective checks. It is not the main CEA cost because detail-level
    transaction cost and settlement-level fund payment are not identical
    payment constructs.
  */
  (
    COALESCE(dq.`study_drug_transaction_cost`, 0) +
    COALESCE(dq.`other_antidiabetic_transaction_cost`, 0) +
    COALESCE(dq.`cv_prevention_drug_transaction_cost`, 0) +
    COALESCE(sq.`recurrent_stroke_hosp_payer_cost`, 0) +
    COALESCE(sq.`hemorrhagic_stroke_hosp_payer_cost`, 0) +
    COALESCE(sq.`mi_hosp_payer_cost`, 0) +
    COALESCE(sq.`hhf_hosp_payer_cost`, 0)
  ) AS `cea_primary_payer_proxy_cost`,
  COALESCE(sq.`all_cause_total_cost`, 0) AS `all_cause_total_cost`,
  COALESCE(sq.`all_cause_payer_cost`, 0) AS `all_cause_payer_cost`,
  COALESCE(sq.`all_cause_self_paid_cost`, 0) AS `all_cause_self_paid_cost`,
  COALESCE(sq.`all_cause_oop_cost`, 0) AS `all_cause_oop_cost`,
  COALESCE(dq.`study_drug_total_cost`, 0) AS `study_drug_total_cost`,
  COALESCE(dq.`study_drug_transaction_cost`, 0) AS `study_drug_transaction_cost`,
  COALESCE(dq.`study_drug_self_paid_cost`, 0) AS `study_drug_self_paid_cost`,
  COALESCE(dq.`other_antidiabetic_total_cost`, 0) AS `other_antidiabetic_total_cost`,
  COALESCE(dq.`other_antidiabetic_transaction_cost`, 0) AS `other_antidiabetic_transaction_cost`,
  COALESCE(dq.`other_antidiabetic_self_paid_cost`, 0) AS `other_antidiabetic_self_paid_cost`,
  COALESCE(dq.`cv_prevention_drug_total_cost`, 0) AS `cv_prevention_drug_total_cost`,
  COALESCE(dq.`cv_prevention_drug_transaction_cost`, 0) AS `cv_prevention_drug_transaction_cost`,
  COALESCE(dq.`cv_prevention_drug_self_paid_cost`, 0) AS `cv_prevention_drug_self_paid_cost`,
  COALESCE(sq.`recurrent_stroke_hosp_total_cost`, 0) AS `recurrent_stroke_hosp_total_cost`,
  COALESCE(sq.`recurrent_stroke_hosp_payer_cost`, 0) AS `recurrent_stroke_hosp_payer_cost`,
  COALESCE(sq.`recurrent_stroke_hosp_self_paid_cost`, 0) AS `recurrent_stroke_hosp_self_paid_cost`,
  COALESCE(sq.`hemorrhagic_stroke_hosp_total_cost`, 0) AS `hemorrhagic_stroke_hosp_total_cost`,
  COALESCE(sq.`hemorrhagic_stroke_hosp_payer_cost`, 0) AS `hemorrhagic_stroke_hosp_payer_cost`,
  COALESCE(sq.`hemorrhagic_stroke_hosp_self_paid_cost`, 0) AS `hemorrhagic_stroke_hosp_self_paid_cost`,
  COALESCE(sq.`mi_hosp_total_cost`, 0) AS `mi_hosp_total_cost`,
  COALESCE(sq.`mi_hosp_payer_cost`, 0) AS `mi_hosp_payer_cost`,
  COALESCE(sq.`mi_hosp_self_paid_cost`, 0) AS `mi_hosp_self_paid_cost`,
  COALESCE(sq.`hhf_hosp_total_cost`, 0) AS `hhf_hosp_total_cost`,
  COALESCE(sq.`hhf_hosp_payer_cost`, 0) AS `hhf_hosp_payer_cost`,
  COALESCE(sq.`hhf_hosp_self_paid_cost`, 0) AS `hhf_hosp_self_paid_cost`,
  COALESCE(sq.`noncv_hosp_total_cost`, 0) AS `noncv_hosp_total_cost`,
  COALESCE(sq.`noncv_hosp_payer_cost`, 0) AS `noncv_hosp_payer_cost`,
  COALESCE(sq.`noncv_hosp_self_paid_cost`, 0) AS `noncv_hosp_self_paid_cost`,
  COALESCE(sq.`all_cause_outpatient_total_cost`, 0) AS `all_cause_outpatient_total_cost`,
  COALESCE(sq.`all_cause_outpatient_payer_cost`, 0) AS `all_cause_outpatient_payer_cost`,
  COALESCE(sq.`all_cause_outpatient_self_paid_cost`, 0) AS `all_cause_outpatient_self_paid_cost`
FROM `health s`.`t1_cea_cost_stage_patient_quarters` pq
LEFT JOIN `health s`.`t1_cea_cost_stage_settlement_q` sq
  ON sq.`pid` = pq.`pid`
 AND sq.`quarter` = pq.`quarter`
LEFT JOIN `health s`.`t1_cea_cost_stage_drug_q` dq
  ON dq.`pid` = pq.`pid`
 AND dq.`quarter` = pq.`quarter`;

ALTER TABLE `health s`.`t1_cea_cost_panel`
  ADD PRIMARY KEY (`pid`, `quarter`),
  ADD KEY `idx_t1_cea_cost_arm_quarter` (`actual_drug`, `quarter`),
  ADD KEY `idx_t1_cea_cost_observed` (`is_observed_interval`, `quarter`);

SELECT
  COUNT(*) AS `n_rows`,
  COUNT(DISTINCT `pid`) AS `n_patients`,
  SUM(`is_observed_interval`) AS `n_observed_intervals`,
  SUM(`censored_interval`) AS `n_censored_intervals`,
  SUM(CASE
    WHEN `is_observed_interval` = 1
     AND `observed_days_in_interval` < `planned_days_in_interval`
    THEN 1 ELSE 0
  END) AS `n_partly_observed_intervals`,
  ROUND(AVG(CASE
    WHEN `is_observed_interval` = 1
    THEN `observed_fraction_in_interval`
  END), 6) AS `mean_observed_fraction_among_observed`
FROM `health s`.`t1_cea_cost_panel`;

SELECT
  SUM(`invalid_tc_pay`) AS `n_invalid_tc_pay_in_t1_claims`,
  SUM(`invalid_fj_pay`) AS `n_invalid_fj_pay_in_t1_claims`,
  COUNT(*) AS `n_t1_claims_24mo`,
  SUM(CASE WHEN `all_cause_total_cost` < 0 THEN 1 ELSE 0 END) AS `n_negative_total_cost_claims`,
  SUM(CASE WHEN `all_cause_payer_cost` < 0 THEN 1 ELSE 0 END) AS `n_negative_payer_cost_claims`,
  SUM(CASE WHEN `all_cause_self_paid_cost` < 0 THEN 1 ELSE 0 END) AS `n_negative_self_paid_cost_claims`
FROM `health s`.`t1_cea_cost_stage_claims`;

SELECT
  `actual_drug`,
  `quarter`,
  COUNT(*) AS `n_rows`,
  SUM(`is_observed_interval`) AS `n_observed`,
  SUM(`censored_interval`) AS `n_censored`,
  SUM(CASE
    WHEN `is_observed_interval` = 1
     AND `observed_days_in_interval` < `planned_days_in_interval`
    THEN 1 ELSE 0
  END) AS `n_partly_observed`,
  ROUND(AVG(CASE
    WHEN `is_observed_interval` = 1
    THEN `observed_fraction_in_interval`
  END), 6) AS `mean_observed_fraction`,
  ROUND(AVG(CASE WHEN `is_observed_interval` = 1 THEN `cea_primary_total_cost` END), 2) AS `mean_cea_primary_total_cost`,
  ROUND(AVG(CASE WHEN `is_observed_interval` = 1 THEN `cea_primary_self_paid_cost` END), 2) AS `mean_cea_primary_self_paid_cost`,
  ROUND(AVG(CASE WHEN `is_observed_interval` = 1 THEN `cea_primary_payer_proxy_cost` END), 2) AS `mean_cea_primary_payer_proxy_cost`,
  ROUND(AVG(CASE WHEN `is_observed_interval` = 1 THEN `all_cause_total_cost` END), 2) AS `mean_all_cause_total_cost`,
  ROUND(AVG(CASE WHEN `is_observed_interval` = 1 THEN `all_cause_self_paid_cost` END), 2) AS `mean_all_cause_self_paid_cost`,
  ROUND(AVG(CASE WHEN `is_observed_interval` = 1 THEN `all_cause_payer_cost` END), 2) AS `mean_all_cause_payer_cost`,
  ROUND(AVG(CASE WHEN `is_observed_interval` = 1 THEN `study_drug_total_cost` END), 2) AS `mean_study_drug_total_cost`,
  ROUND(
    SUM(CASE WHEN `is_observed_interval` = 1 THEN `cea_primary_total_cost` ELSE 0 END) /
    NULLIF(SUM(CASE WHEN `is_observed_interval` = 1 THEN `all_cause_total_cost` ELSE 0 END), 0),
    4
  ) AS `primary_to_all_cause_total_ratio`
FROM `health s`.`t1_cea_cost_panel`
GROUP BY `actual_drug`, `quarter`
ORDER BY `actual_drug`, `quarter`;

SELECT
  `detail_cost_class`,
  COUNT(*) AS `n_detail_rows`,
  COUNT(DISTINCT `lsh`) AS `n_claims`,
  ROUND(SUM(`detail_total_cost`), 2) AS `sum_detail_total_cost`,
  ROUND(SUM(ABS(`detail_total_cost`)), 2) AS `sum_abs_detail_total_cost`,
  ROUND(SUM(`detail_self_paid_cost`), 2) AS `sum_detail_self_paid_cost`
FROM `health s`.`t1_cea_cost_stage_drug_items`
GROUP BY `detail_cost_class`
ORDER BY `sum_abs_detail_total_cost` DESC;

/*
  Diagnostic list for uncaptured non-inpatient detail items. Review this after
  the first run to see whether important diabetes or cardiovascular prevention
  drugs were missed by the codebook/name fallback. This is QC only; it does not
  affect the cost panel already built above.
*/
SELECT
  `明细项目编码`,
  `明细项目名称`,
  COUNT(*) AS `n_rows`,
  COUNT(DISTINCT `lsh`) AS `n_claims`,
  ROUND(SUM(`detail_total_cost`), 2) AS `sum_detail_total_cost`,
  ROUND(SUM(ABS(`detail_total_cost`)), 2) AS `sum_abs_detail_total_cost`
FROM `health s`.`t1_cea_cost_stage_drug_items`
WHERE `detail_cost_class` = 'other_detail'
GROUP BY `明细项目编码`, `明细项目名称`
ORDER BY `sum_abs_detail_total_cost` DESC
LIMIT 100;

SELECT
  SUM(CASE WHEN `cea_primary_total_cost` < 0 THEN 1 ELSE 0 END) AS `n_negative_primary_total_cost`,
  SUM(CASE WHEN `all_cause_total_cost` < 0 THEN 1 ELSE 0 END) AS `n_negative_all_cause_total_cost`,
  SUM(CASE WHEN `cea_primary_self_paid_cost` < 0 THEN 1 ELSE 0 END) AS `n_negative_primary_self_paid_cost`,
  SUM(CASE WHEN `all_cause_self_paid_cost` < 0 THEN 1 ELSE 0 END) AS `n_negative_all_cause_self_paid_cost`,
  SUM(CASE WHEN `cea_primary_total_cost` > `all_cause_total_cost` THEN 1 ELSE 0 END) AS `n_primary_gt_all_cause_total`,
  SUM(CASE WHEN `cea_primary_self_paid_cost` > `all_cause_self_paid_cost` THEN 1 ELSE 0 END) AS `n_primary_gt_all_cause_self_paid`
FROM `health s`.`t1_cea_cost_panel`;
