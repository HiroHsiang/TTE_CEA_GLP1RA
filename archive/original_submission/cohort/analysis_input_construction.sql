/*
Purpose:
  Fully self-contained pipeline for the T1 CCW input tables.
  Reads only from raw source tables.

Creates:
  Part 0: `health s`.`t1_ccw_cohort`
  Part 1: `health s`.`t1_ccw_contact_claims_post_t0`
  Part 2: `health s`.`t1_ccw_main_analysis_input`
  Part 3: `health s`.`t1_ccw_maceh_cost_first_event`

Design:
  - T0 = index_discharge_dt
  - Grace period = 30 days after discharge
  - New-user active-comparator design: GLP-1RA vs SGLT2i
  - GLP1RA_30D arm deviates on first SGLT2i start during follow-up
  - SGLT2I_30D arm deviates on first GLP-1RA start during follow-up
*/

SET NAMES utf8mb4;
SET SESSION cte_max_recursion_depth = 10000;

DROP TABLE IF EXISTS `health s`.`t1_ccw_cohort`;

CREATE TABLE `health s`.`t1_ccw_cohort` AS
WITH
base_index AS (
  SELECT
    ie.`人员编号`,
    ie.`index_lsh`,
    ie.`index_dt`,
    ie.`index_discharge_dt`,
    ie.`index_discharge_dt` AS `t0_dt`,
    ie.`index_dx_code`,
    ie.`index_los`,
    CAST(DATE_FORMAT(
      DATE_SUB(STR_TO_DATE(CAST(ie.`index_dt` AS CHAR), '%Y%m%d'), INTERVAL 12 MONTH),
      '%Y%m%d'
    ) AS UNSIGNED) AS `washout_start_dt`,
    CAST(DATE_FORMAT(
      DATE_ADD(STR_TO_DATE(CAST(ie.`index_discharge_dt` AS CHAR), '%Y%m%d'), INTERVAL 30 DAY),
      '%Y%m%d'
    ) AS UNSIGNED) AS `grace_window_end_dt`,
    CAST(DATE_FORMAT(
      DATE_SUB(STR_TO_DATE(CAST(ie.`index_dt` AS CHAR), '%Y%m%d'), INTERVAL 6 MONTH),
      '%Y%m%d'
    ) AS UNSIGNED) AS `min_required_history_dt`
  FROM `health s`.`naogeng_index_event` ie
  WHERE ie.`index_dt` BETWEEN 20201201 AND 20240630
),
step1_t2dm AS (
  SELECT
    b.*,
    CASE
      WHEN p.`出生日期` IS NULL OR p.`出生日期` IN (0, 99990909) THEN NULL
      ELSE TIMESTAMPDIFF(
        YEAR,
        STR_TO_DATE(CAST(p.`出生日期` AS CHAR), '%Y%m%d'),
        STR_TO_DATE(CAST(b.`index_dt` AS CHAR), '%Y%m%d')
      )
    END AS `age_at_index`
  FROM base_index b
  INNER JOIN `health s`.`naogengid_t2dm` t
    ON t.`人员编号` = b.`人员编号`
  LEFT JOIN `health s`.`人员信息` p
    ON p.`zhhHashed` = b.`人员编号`
),
step1_t2dm_aged AS (
  SELECT *
  FROM step1_t2dm
  WHERE `age_at_index` >= 18
),
step2_data_adequate AS (
  SELECT s1.*
  FROM step1_t2dm_aged s1
  WHERE EXISTS (
    SELECT 1
    FROM `health s`.`cohort_结算记录` js
    WHERE js.`人员编号` = s1.`人员编号`
      AND js.`结算日期` >= s1.`min_required_history_dt`
      AND js.`结算日期` < s1.`index_dt`
  )
),
glp1ra_codebook AS (
  SELECT DISTINCT `drug_code`
  FROM `health s`.`tte_drug_codebook`
  WHERE `drug_class` = 'GLP1RA'
),
sglt2i_codebook AS (
  SELECT DISTINCT `drug_code`
  FROM `health s`.`tte_drug_codebook`
  WHERE `drug_class` = 'SGLT2I'
),
glp1ra_claims AS (
  SELECT DISTINCT
    s.`人员编号`,
    s.`lsh`,
    s.`结算日期` AS `claim_dt`
  FROM glp1ra_codebook c
  STRAIGHT_JOIN `health s`.`cohort_明细记录` d
    ON d.`明细项目编码` = c.`drug_code`
  STRAIGHT_JOIN `health s`.`cohort_结算记录` s
    ON s.`lsh` = d.`流水号`
  STRAIGHT_JOIN step2_data_adequate e
    ON e.`人员编号` = s.`人员编号`
),
sglt2i_claims AS (
  SELECT DISTINCT
    s.`人员编号`,
    s.`lsh`,
    s.`结算日期` AS `claim_dt`
  FROM sglt2i_codebook c
  STRAIGHT_JOIN `health s`.`cohort_明细记录` d
    ON d.`明细项目编码` = c.`drug_code`
  STRAIGHT_JOIN `health s`.`cohort_结算记录` s
    ON s.`lsh` = d.`流水号`
  STRAIGHT_JOIN step2_data_adequate e
    ON e.`人员编号` = s.`人员编号`
),
step3_new_user AS (
  SELECT e.*
  FROM step2_data_adequate e
  WHERE NOT EXISTS (
    SELECT 1
    FROM glp1ra_claims c
    WHERE c.`人员编号` = e.`人员编号`
      AND c.`claim_dt` >= e.`washout_start_dt`
      AND c.`claim_dt` < e.`index_dt`
  )
    AND NOT EXISTS (
      SELECT 1
      FROM sglt2i_claims c
      WHERE c.`人员编号` = e.`人员编号`
        AND c.`claim_dt` >= e.`washout_start_dt`
        AND c.`claim_dt` < e.`index_dt`
    )
),
first_glp1ra_in_grace AS (
  SELECT ranked.`人员编号`, ranked.`lsh` AS `glp1ra_init_lsh`, ranked.`claim_dt` AS `glp1ra_init_dt`
  FROM (
    SELECT
      e.`人员编号`,
      c.`lsh`,
      c.`claim_dt`,
      ROW_NUMBER() OVER (PARTITION BY e.`人员编号` ORDER BY c.`claim_dt`, c.`lsh`) AS rn
    FROM step3_new_user e
    INNER JOIN glp1ra_claims c
      ON c.`人员编号` = e.`人员编号`
     AND c.`claim_dt` > e.`index_discharge_dt`
     AND c.`claim_dt` <= e.`grace_window_end_dt`
  ) ranked
  WHERE ranked.rn = 1
),
first_sglt2i_in_grace AS (
  SELECT ranked.`人员编号`, ranked.`lsh` AS `sglt2i_init_lsh`, ranked.`claim_dt` AS `sglt2i_init_dt`
  FROM (
    SELECT
      e.`人员编号`,
      c.`lsh`,
      c.`claim_dt`,
      ROW_NUMBER() OVER (PARTITION BY e.`人员编号` ORDER BY c.`claim_dt`, c.`lsh`) AS rn
    FROM step3_new_user e
    INNER JOIN sglt2i_claims c
      ON c.`人员编号` = e.`人员编号`
     AND c.`claim_dt` > e.`index_discharge_dt`
     AND c.`claim_dt` <= e.`grace_window_end_dt`
  ) ranked
  WHERE ranked.rn = 1
),
arm_assigned AS (
  SELECT
    e.`人员编号`,
    g.`glp1ra_init_dt`,
    g.`glp1ra_init_lsh`,
    s.`sglt2i_init_dt`,
    s.`sglt2i_init_lsh`,
    CASE
      WHEN g.`glp1ra_init_dt` IS NOT NULL
       AND s.`sglt2i_init_dt` IS NOT NULL
       AND g.`glp1ra_init_dt` = s.`sglt2i_init_dt` THEN 'GLP1RA'
      WHEN g.`glp1ra_init_dt` IS NOT NULL
       AND (s.`sglt2i_init_dt` IS NULL OR g.`glp1ra_init_dt` < s.`sglt2i_init_dt`) THEN 'GLP1RA'
      WHEN s.`sglt2i_init_dt` IS NOT NULL
       AND (g.`glp1ra_init_dt` IS NULL OR s.`sglt2i_init_dt` < g.`glp1ra_init_dt`) THEN 'SGLT2I'
      ELSE NULL
    END AS `arm`,
    CASE
      WHEN g.`glp1ra_init_dt` IS NOT NULL
       AND (s.`sglt2i_init_dt` IS NULL OR g.`glp1ra_init_dt` <= s.`sglt2i_init_dt`) THEN g.`glp1ra_init_dt`
      ELSE s.`sglt2i_init_dt`
    END AS `actual_drug_dt`,
    CASE
      WHEN g.`glp1ra_init_dt` IS NOT NULL
       AND (s.`sglt2i_init_dt` IS NULL OR g.`glp1ra_init_dt` <= s.`sglt2i_init_dt`) THEN g.`glp1ra_init_lsh`
      ELSE s.`sglt2i_init_lsh`
    END AS `actual_drug_lsh`
  FROM step3_new_user e
  LEFT JOIN first_glp1ra_in_grace g
    ON g.`人员编号` = e.`人员编号`
  LEFT JOIN first_sglt2i_in_grace s
    ON s.`人员编号` = e.`人员编号`
),
severe_ckd AS (
  SELECT DISTINCT a.`人员编号`
  FROM arm_assigned a
  INNER JOIN step3_new_user e
    ON e.`人员编号` = a.`人员编号`
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = a.`人员编号`
   AND s.`结算日期` <= e.`t0_dt`
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
  WHERE dx.`诊断编码` LIKE 'N18.5%'
     OR dx.`诊断编码` LIKE 'N18.6%'
),
assembled AS (
  SELECT
    e.`人员编号`,
    a.`arm`,
    a.`actual_drug_dt`,
    a.`actual_drug_lsh`,
    a.`glp1ra_init_dt`,
    a.`sglt2i_init_dt`,
    e.`index_dt`,
    e.`index_discharge_dt`,
    e.`t0_dt`,
    e.`grace_window_end_dt`,
    e.`washout_start_dt`,
    e.`index_dx_code`,
    e.`index_los`,
    e.`index_lsh`,
    DATEDIFF(
      STR_TO_DATE(CAST(a.`actual_drug_dt` AS CHAR), '%Y%m%d'),
      STR_TO_DATE(CAST(e.`index_discharge_dt` AS CHAR), '%Y%m%d')
    ) AS `discharge_to_drug_days`
  FROM step3_new_user e
  INNER JOIN arm_assigned a
    ON a.`人员编号` = e.`人员编号`
   AND a.`arm` IS NOT NULL
  LEFT JOIN severe_ckd ckd
    ON ckd.`人员编号` = e.`人员编号`
  WHERE ckd.`人员编号` IS NULL
)
SELECT *
FROM assembled;

ALTER TABLE `health s`.`t1_ccw_cohort`
  ADD PRIMARY KEY (`人员编号`),
  ADD KEY `idx_t1_ccw_arm` (`arm`),
  ADD KEY `idx_t1_ccw_t0` (`t0_dt`),
  ADD KEY `idx_t1_ccw_actual_drug_dt` (`actual_drug_dt`),
  ADD KEY `idx_t1_ccw_index_lsh` (`index_lsh`);

SELECT
  `arm`,
  COUNT(*) AS n,
  MIN(`actual_drug_dt`) AS earliest_drug_dt,
  MAX(`actual_drug_dt`) AS latest_drug_dt,
  ROUND(AVG(`discharge_to_drug_days`), 1) AS avg_discharge_to_drug_days,
  MAX(`discharge_to_drug_days`) AS max_discharge_to_drug_days
FROM `health s`.`t1_ccw_cohort`
GROUP BY `arm`;

DROP TABLE IF EXISTS `health s`.`t1_ccw_contact_claims_post_t0`;

CREATE TABLE `health s`.`t1_ccw_contact_claims_post_t0` AS
SELECT DISTINCT
  CAST(c.`人员编号` AS CHAR(64)) AS `pid`,
  CAST(j.`结算日期` AS UNSIGNED) AS `claim_dt`
FROM `health s`.`t1_ccw_cohort` c
INNER JOIN `health s`.`cohort_结算记录` j
  ON j.`人员编号` = c.`人员编号`
WHERE j.`结算日期` IS NOT NULL
  AND j.`结算日期` > c.`t0_dt`
  AND j.`结算日期` <= 20241231;

CREATE INDEX `idx_t1_ccw_contact_pid_dt`
  ON `health s`.`t1_ccw_contact_claims_post_t0` (`pid`, `claim_dt`);

DROP TABLE IF EXISTS `health s`.`t1_ccw_glp1ra_claims_post_t0`;

CREATE TABLE `health s`.`t1_ccw_glp1ra_claims_post_t0` AS
SELECT DISTINCT
  CAST(c.`人员编号` AS CHAR(64)) AS `pid`,
  CAST(s.`结算日期` AS UNSIGNED) AS `claim_dt`
FROM `health s`.`t1_ccw_cohort` c
INNER JOIN `health s`.`cohort_结算记录` s
  ON s.`人员编号` = c.`人员编号`
INNER JOIN `health s`.`cohort_明细记录` d
  ON d.`流水号` = s.`lsh`
INNER JOIN `health s`.`tte_drug_codebook` cb
  ON cb.`drug_code` = d.`明细项目编码`
WHERE s.`结算日期` IS NOT NULL
  AND s.`结算日期` > c.`t0_dt`
  AND s.`结算日期` <= 20241231
  AND cb.`drug_class` = 'GLP1RA';

CREATE INDEX `idx_t1_ccw_glp1ra_pid_dt`
  ON `health s`.`t1_ccw_glp1ra_claims_post_t0` (`pid`, `claim_dt`);

DROP TABLE IF EXISTS `health s`.`t1_ccw_sglt2i_claims_post_t0`;

CREATE TABLE `health s`.`t1_ccw_sglt2i_claims_post_t0` AS
SELECT DISTINCT
  CAST(c.`人员编号` AS CHAR(64)) AS `pid`,
  CAST(s.`结算日期` AS UNSIGNED) AS `claim_dt`
FROM `health s`.`t1_ccw_cohort` c
INNER JOIN `health s`.`cohort_结算记录` s
  ON s.`人员编号` = c.`人员编号`
INNER JOIN `health s`.`cohort_明细记录` d
  ON d.`流水号` = s.`lsh`
INNER JOIN `health s`.`tte_drug_codebook` cb
  ON cb.`drug_code` = d.`明细项目编码`
WHERE s.`结算日期` IS NOT NULL
  AND s.`结算日期` > c.`t0_dt`
  AND s.`结算日期` <= 20241231
  AND cb.`drug_class` = 'SGLT2I';

CREATE INDEX `idx_t1_ccw_sglt2i_pid_dt`
  ON `health s`.`t1_ccw_sglt2i_claims_post_t0` (`pid`, `claim_dt`);

DROP TABLE IF EXISTS `health s`.`t1_ccw_main_analysis_input`;

CREATE TABLE `health s`.`t1_ccw_main_analysis_input` AS
WITH RECURSIVE
base AS (
  SELECT
    CAST(c.`人员编号` AS CHAR(64)) AS `pid`,
    CAST(c.`t0_dt` AS UNSIGNED) AS `t0_dt`,
    STR_TO_DATE(CAST(c.`t0_dt` AS CHAR(8)), '%Y%m%d') AS `t0_date`,
    CAST(c.`actual_drug_dt` AS UNSIGNED) AS `actual_drug_dt`,
    CASE
      WHEN c.`actual_drug_dt` IS NULL THEN NULL
      ELSE STR_TO_DATE(CAST(c.`actual_drug_dt` AS CHAR(8)), '%Y%m%d')
    END AS `actual_drug_date`,
    c.`arm` AS `actual_drug`,
    CAST(c.`grace_window_end_dt` AS UNSIGNED) AS `early_window_end_dt`,
    STR_TO_DATE(CAST(c.`grace_window_end_dt` AS CHAR(8)), '%Y%m%d') AS `early_window_end_date`,
    CAST(fup.`follow_up_end_dt` AS UNSIGNED) AS `follow_up_end_dt`,
    STR_TO_DATE(CAST(fup.`follow_up_end_dt` AS CHAR(8)), '%Y%m%d') AS `follow_up_end_date`,
    CAST(c.`glp1ra_init_dt` AS UNSIGNED) AS `glp1ra_init_30d_dt`,
    CASE
      WHEN c.`glp1ra_init_dt` IS NULL THEN NULL
      ELSE STR_TO_DATE(CAST(c.`glp1ra_init_dt` AS CHAR(8)), '%Y%m%d')
    END AS `glp1ra_init_30d_date`,
    CAST(c.`sglt2i_init_dt` AS UNSIGNED) AS `sglt2i_init_30d_dt`,
    CASE
      WHEN c.`sglt2i_init_dt` IS NULL THEN NULL
      ELSE STR_TO_DATE(CAST(c.`sglt2i_init_dt` AS CHAR(8)), '%Y%m%d')
    END AS `sglt2i_init_30d_date`,
    CAST(fup.`event_maceh_dt` AS UNSIGNED) AS `event_maceh_dt`,
    CAST(fup.`event_stroke_recur_dt` AS UNSIGNED) AS `event_stroke_recur_dt`,
    CAST(fup.`event_stroke_any_dt` AS UNSIGNED) AS `event_stroke_any_dt`,
    CAST(fup.`event_mi_dt` AS UNSIGNED) AS `event_mi_dt`,
    CAST(fup.`event_hhf_dt` AS UNSIGNED) AS `event_hhf_dt`,
    CAST(fup.`event_hemorrhagic_stroke_dt` AS UNSIGNED) AS `event_hemorrhagic_stroke_dt`,
    CASE
      WHEN CAST(pi.`性别` AS CHAR(32)) IN ('2', 'F', 'f', '女') THEN 1
      WHEN CAST(pi.`性别` AS CHAR(32)) IN ('1', 'M', 'm', '男') THEN 0
      ELSE NULL
    END AS `female`,
    pi.`性别` AS `sex`,
    CASE
      WHEN pi.`出生日期` IS NULL OR pi.`出生日期` IN (0, 99990909) THEN NULL
      ELSE TIMESTAMPDIFF(
        YEAR,
        STR_TO_DATE(CAST(pi.`出生日期` AS CHAR), '%Y%m%d'),
        STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d')
      )
    END AS `age_at_t0`,
    COALESCE(c.`discharge_to_drug_days`, 0) AS `discharge_to_t0_days`,
    COALESCE(sev.`mii_score`, 0) AS `mii_score`,
    COALESCE(tdm.`t2dm_duration_days`, 0) / 365.25 AS `t2dm_dur_yr`,
    idx_claim.`险种（大类）` AS `insurance_type`,
    idx_claim.`定点医疗机构医保结算等级` AS `index_hospital_level`,
    COALESCE(cmb.`cmb_hf`, 0) AS `cmb_hf`,
    COALESCE(cmb.`cmb_cad`, 0) AS `cmb_cad`,
    COALESCE(cmb.`cmb_hypertension`, 0) AS `cmb_hypertension`,
    COALESCE(cmb.`cmb_pad`, 0) AS `cmb_pad`,
    COALESCE(cmb.`cmb_ckd_any`, 0) AS `cmb_ckd_any`,
    COALESCE(cmb.`cmb_ckd_moderate`, 0) AS `cmb_ckd_moderate`,
    COALESCE(cmb.`cmb_ckd_severe`, 0) AS `cmb_ckd_severe`,
    COALESCE(cmb.`cmb_dyslipidemia`, 0) AS `cmb_dyslipidemia`,
    COALESCE(cmb.`cmb_obesity`, 0) AS `cmb_obesity`,
    COALESCE(cmb.`cmb_diabetic_nephropathy`, 0) AS `cmb_diabetic_nephropathy`,
    COALESCE(cmb.`cmb_diabetic_neuropathy`, 0) AS `cmb_diabetic_neuropathy`,
    COALESCE(cmb.`cmb_pancreatitis_hx`, 0) AS `cmb_pancreatitis_hx`,
    COALESCE(cmb.`cmb_hypoglycemia_hx`, 0) AS `cmb_hypoglycemia_hx`,
    COALESCE(cmb.`cmb_prior_stroke`, 0) AS `cmb_prior_stroke`,
    COALESCE(cmb.`cmb_prior_mi`, 0) AS `cmb_prior_mi`,
    COALESCE(cmb.`cmb_cancer`, 0) AS `cmb_cancer`,
    COALESCE(cmb.`cmb_af_baseline`, 0) AS `cmb_af_baseline`,
    COALESCE(cmb.`cmb_gi_disease`, 0) AS `cmb_gi_disease`,
    COALESCE(cmb.`cmb_copd`, 0) AS `cmb_copd`,
    COALESCE(cmb.`cmb_diabetic_retinopathy`, 0) AS `cmb_diabetic_retinopathy`,
    COALESCE(med.`med_insulin_prior`, 0) AS `med_insulin_prior`,
    COALESCE(med.`med_metformin_prior`, 0) AS `med_metformin_prior`,
    COALESCE(med.`med_su_prior`, 0) AS `med_su_prior`,
    COALESCE(med.`med_dpp4i_prior`, 0) AS `med_dpp4i_prior`,
    COALESCE(med.`med_statin_prior`, 0) AS `med_statin_prior`,
    COALESCE(med.`med_acei_arb_prior`, 0) AS `med_acei_arb_prior`,
    COALESCE(med.`med_ccb_prior`, 0) AS `med_ccb_prior`,
    COALESCE(med.`med_diuretic_prior`, 0) AS `med_diuretic_prior`,
    COALESCE(med.`med_antiplatelet_prior`, 0) AS `med_antiplatelet_prior`,
    COALESCE(med.`med_anticoag_prior`, 0) AS `med_anticoag_prior`,
    COALESCE(med.`med_acarbose_prior`, 0) AS `med_acarbose_prior`,
    COALESCE(med.`med_betablocker_prior`, 0) AS `med_betablocker_prior`,
    COALESCE(med.`med_glitazone_prior`, 0) AS `med_glitazone_prior`,
    COALESCE(med.`med_glinide_prior`, 0) AS `med_glinide_prior`,
    COALESCE(util.`n_hosp_prior_12m`, 0) AS `n_hosp_prior_12m`,
    CASE WHEN c.`glp1ra_init_dt` IS NOT NULL THEN 1 ELSE 0 END AS `glp1ra_in_window`,
    CASE WHEN c.`sglt2i_init_dt` IS NOT NULL THEN 1 ELSE 0 END AS `sglt2i_in_window`
  FROM `health s`.`t1_ccw_cohort` c
  LEFT JOIN `health s`.`人员信息` pi
    ON pi.`zhhHashed` = c.`人员编号`
  LEFT JOIN `health s`.`tte_severity_proxy` sev
    ON sev.`人员编号` = c.`人员编号`
   AND sev.`index_lsh` = c.`index_lsh`
  LEFT JOIN `health s`.`cohort_结算记录` idx_claim
    ON idx_claim.`人员编号` = c.`人员编号`
   AND idx_claim.`lsh` = c.`index_lsh`
  LEFT JOIN (
    SELECT
      b_ev.`人员编号`,
      ev_sr.`first_dt` AS `event_stroke_recur_dt`,
      ev_sa.`first_dt` AS `event_stroke_any_dt`,
      ev_hs.`first_dt` AS `event_hemorrhagic_stroke_dt`,
      ev_mi.`first_dt` AS `event_mi_dt`,
      ev_hhf.`first_dt` AS `event_hhf_dt`,
      CASE
        WHEN LEAST(
          COALESCE(ev_sr.`first_dt`, 99991231),
          COALESCE(ev_mi.`first_dt`, 99991231),
          COALESCE(ev_hhf.`first_dt`, 99991231)
        ) < 99991231
          THEN LEAST(
            COALESCE(ev_sr.`first_dt`, 99991231),
            COALESCE(ev_mi.`first_dt`, 99991231),
            COALESCE(ev_hhf.`first_dt`, 99991231)
          )
        ELSE NULL
      END AS `event_maceh_dt`,
      LEAST(
        COALESCE(
          CASE
            WHEN LEAST(
              COALESCE(ev_sr.`first_dt`, 99991231),
              COALESCE(ev_mi.`first_dt`, 99991231),
              COALESCE(ev_hhf.`first_dt`, 99991231)
            ) < 99991231
              THEN LEAST(
                COALESCE(ev_sr.`first_dt`, 99991231),
                COALESCE(ev_mi.`first_dt`, 99991231),
                COALESCE(ev_hhf.`first_dt`, 99991231)
              )
            ELSE 99991231
          END,
          99991231
        ),
        20241231
      ) AS `follow_up_end_dt`
    FROM `health s`.`t1_ccw_cohort` b_ev
    LEFT JOIN (
      SELECT s.`人员编号`, MIN(s.`结算日期`) AS `first_dt`
      FROM `health s`.`cohort_结算记录` s
      INNER JOIN `health s`.`cohort_住院诊断记录` dx
        ON dx.`流水号` = s.`lsh`
      INNER JOIN `health s`.`t1_ccw_cohort` c2
        ON c2.`人员编号` = s.`人员编号`
      WHERE s.`结算日期` > c2.`t0_dt`
        AND s.`结算日期` <= 20241231
        AND dx.`诊断编码` LIKE 'I63%'
        AND dx.`诊断编码` NOT LIKE 'I63.6%'
        AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
      GROUP BY s.`人员编号`
    ) ev_sr
      ON ev_sr.`人员编号` = b_ev.`人员编号`
    LEFT JOIN (
      SELECT s.`人员编号`, MIN(s.`结算日期`) AS `first_dt`
      FROM `health s`.`cohort_结算记录` s
      INNER JOIN `health s`.`cohort_住院诊断记录` dx
        ON dx.`流水号` = s.`lsh`
      INNER JOIN `health s`.`t1_ccw_cohort` c2
        ON c2.`人员编号` = s.`人员编号`
      WHERE s.`结算日期` > c2.`t0_dt`
        AND s.`结算日期` <= 20241231
        AND (
          dx.`诊断编码` LIKE 'I60%'
          OR (dx.`诊断编码` LIKE 'I63%' AND dx.`诊断编码` NOT LIKE 'I63.6%')
        )
        AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
      GROUP BY s.`人员编号`
    ) ev_sa
      ON ev_sa.`人员编号` = b_ev.`人员编号`
    LEFT JOIN (
      SELECT s.`人员编号`, MIN(s.`结算日期`) AS `first_dt`
      FROM `health s`.`cohort_结算记录` s
      INNER JOIN `health s`.`cohort_住院诊断记录` dx
        ON dx.`流水号` = s.`lsh`
      INNER JOIN `health s`.`t1_ccw_cohort` c2
        ON c2.`人员编号` = s.`人员编号`
      WHERE s.`结算日期` > c2.`t0_dt`
        AND s.`结算日期` <= 20241231
        AND dx.`诊断编码` LIKE 'I60%'
        AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
      GROUP BY s.`人员编号`
    ) ev_hs
      ON ev_hs.`人员编号` = b_ev.`人员编号`
    LEFT JOIN (
      SELECT s.`人员编号`, MIN(s.`结算日期`) AS `first_dt`
      FROM `health s`.`cohort_结算记录` s
      INNER JOIN `health s`.`cohort_住院诊断记录` dx
        ON dx.`流水号` = s.`lsh`
      INNER JOIN `health s`.`t1_ccw_cohort` c2
        ON c2.`人员编号` = s.`人员编号`
      WHERE s.`结算日期` > c2.`t0_dt`
        AND s.`结算日期` <= 20241231
        AND (dx.`诊断编码` LIKE 'I21%' OR dx.`诊断编码` LIKE 'I22%')
        AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
      GROUP BY s.`人员编号`
    ) ev_mi
      ON ev_mi.`人员编号` = b_ev.`人员编号`
    LEFT JOIN (
      SELECT s.`人员编号`, MIN(s.`结算日期`) AS `first_dt`
      FROM `health s`.`cohort_结算记录` s
      INNER JOIN `health s`.`cohort_住院诊断记录` dx
        ON dx.`流水号` = s.`lsh`
      INNER JOIN `health s`.`t1_ccw_cohort` c2
        ON c2.`人员编号` = s.`人员编号`
      WHERE s.`结算日期` > c2.`t0_dt`
        AND s.`结算日期` <= 20241231
        AND (dx.`诊断编码` LIKE 'I50%' OR dx.`诊断编码` LIKE 'I11.0%')
        AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
      GROUP BY s.`人员编号`
    ) ev_hhf
      ON ev_hhf.`人员编号` = b_ev.`人员编号`
  ) fup
    ON fup.`人员编号` = c.`人员编号`
  LEFT JOIN (
    SELECT
      c.`人员编号`,
      DATEDIFF(
        STR_TO_DATE(CAST(c.`index_dt` AS CHAR), '%Y%m%d'),
        STR_TO_DATE(CAST(MIN(s.`结算日期`) AS CHAR), '%Y%m%d')
      ) AS `t2dm_duration_days`
    FROM `health s`.`t1_ccw_cohort` c
    INNER JOIN `health s`.`cohort_结算记录` s
      ON s.`人员编号` = c.`人员编号`
     AND s.`结算日期` <= c.`index_discharge_dt`
    INNER JOIN `health s`.`cohort_住院诊断记录` dx
      ON dx.`流水号` = s.`lsh`
     AND dx.`诊断编码` LIKE 'E11%'
    GROUP BY c.`人员编号`, c.`index_dt`
  ) tdm
    ON tdm.`人员编号` = c.`人员编号`
  LEFT JOIN (
    SELECT
      c.`人员编号`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'I50%' OR dx.`诊断编码` LIKE 'I11.0%' THEN 1 ELSE 0 END) AS `cmb_hf`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'I20%' OR dx.`诊断编码` LIKE 'I21%' OR dx.`诊断编码` LIKE 'I22%' OR dx.`诊断编码` LIKE 'I23%' OR dx.`诊断编码` LIKE 'I24%' OR dx.`诊断编码` LIKE 'I25%' THEN 1 ELSE 0 END) AS `cmb_cad`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'I10%' THEN 1 ELSE 0 END) AS `cmb_hypertension`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'I73%' THEN 1 ELSE 0 END) AS `cmb_pad`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'N18%' THEN 1 ELSE 0 END) AS `cmb_ckd_any`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'N18.3%' THEN 1 ELSE 0 END) AS `cmb_ckd_moderate`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'N18.4%' OR dx.`诊断编码` LIKE 'N18.5%' OR dx.`诊断编码` LIKE 'N18.6%' THEN 1 ELSE 0 END) AS `cmb_ckd_severe`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'E78%' THEN 1 ELSE 0 END) AS `cmb_dyslipidemia`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'E66%' THEN 1 ELSE 0 END) AS `cmb_obesity`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'N08.3%' OR dx.`诊断编码` LIKE 'E11.2%' THEN 1 ELSE 0 END) AS `cmb_diabetic_nephropathy`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'E11.4%' THEN 1 ELSE 0 END) AS `cmb_diabetic_neuropathy`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'K85%' THEN 1 ELSE 0 END) AS `cmb_pancreatitis_hx`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'E16.0%' OR dx.`诊断编码` LIKE 'E16.2%' THEN 1 ELSE 0 END) AS `cmb_hypoglycemia_hx`,
      MAX(CASE WHEN (dx.`诊断编码` LIKE 'I60%' OR dx.`诊断编码` LIKE 'I61%' OR dx.`诊断编码` LIKE 'I62%' OR dx.`诊断编码` LIKE 'I63%' OR dx.`诊断编码` LIKE 'I64%' OR dx.`诊断编码` LIKE 'I65%' OR dx.`诊断编码` LIKE 'I66%' OR dx.`诊断编码` LIKE 'I67%' OR dx.`诊断编码` LIKE 'I68%' OR dx.`诊断编码` LIKE 'I69%') AND s.`lsh` <> c.`index_lsh` THEN 1 ELSE 0 END) AS `cmb_prior_stroke`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'I21%' OR dx.`诊断编码` LIKE 'I22%' THEN 1 ELSE 0 END) AS `cmb_prior_mi`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'C%' THEN 1 ELSE 0 END) AS `cmb_cancer`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'I48%' AND s.`结算日期` <= c.`index_discharge_dt` THEN 1 ELSE 0 END) AS `cmb_af_baseline`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'K21%' OR dx.`诊断编码` LIKE 'K25%' OR dx.`诊断编码` LIKE 'K26%' OR dx.`诊断编码` LIKE 'K57%' OR dx.`诊断编码` LIKE 'K92.1%' THEN 1 ELSE 0 END) AS `cmb_gi_disease`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'J44%' OR dx.`诊断编码` LIKE 'J43%' THEN 1 ELSE 0 END) AS `cmb_copd`,
      MAX(CASE WHEN dx.`诊断编码` LIKE 'E11.3%' OR dx.`诊断编码` LIKE 'H36.0%' THEN 1 ELSE 0 END) AS `cmb_diabetic_retinopathy`
    FROM `health s`.`t1_ccw_cohort` c
    INNER JOIN `health s`.`cohort_结算记录` s
      ON s.`人员编号` = c.`人员编号`
     AND s.`结算日期` >= c.`washout_start_dt`
     AND s.`结算日期` < c.`index_dt`
    INNER JOIN `health s`.`cohort_住院诊断记录` dx
      ON dx.`流水号` = s.`lsh`
    GROUP BY c.`人员编号`
  ) cmb
    ON cmb.`人员编号` = c.`人员编号`
  LEFT JOIN (
    SELECT
      c.`人员编号`,
      MAX(CASE WHEN cb.`drug_class` = 'INSULIN' OR d.`明细项目名称` LIKE '%胰岛素%' THEN 1 ELSE 0 END) AS `med_insulin_prior`,
      MAX(CASE WHEN cb.`drug_class` = 'METFORMIN' OR d.`明细项目名称` LIKE '%二甲双胍%' THEN 1 ELSE 0 END) AS `med_metformin_prior`,
      MAX(CASE WHEN cb.`drug_class` = 'SU' OR (d.`明细项目名称` LIKE '%格列%' AND d.`明细项目名称` NOT LIKE '%列奈%' AND d.`明细项目名称` NOT LIKE '%列酮%') THEN 1 ELSE 0 END) AS `med_su_prior`,
      MAX(CASE WHEN cb.`drug_class` = 'DPP4I' THEN 1 ELSE 0 END) AS `med_dpp4i_prior`,
      MAX(CASE WHEN cb.`drug_class` = 'STATIN' OR d.`明细项目名称` LIKE '%他汀%' THEN 1 ELSE 0 END) AS `med_statin_prior`,
      MAX(CASE WHEN cb.`drug_class` IN ('ACEI', 'ARB') OR d.`明细项目名称` LIKE '%普利%' OR d.`明细项目名称` LIKE '%沙坦%' THEN 1 ELSE 0 END) AS `med_acei_arb_prior`,
      MAX(CASE WHEN d.`明细项目名称` LIKE '%地平%' THEN 1 ELSE 0 END) AS `med_ccb_prior`,
      MAX(CASE WHEN d.`明细项目名称` LIKE '%呋塞米%' OR d.`明细项目名称` LIKE '%托拉塞米%' OR d.`明细项目名称` LIKE '%螺内酯%' OR d.`明细项目名称` LIKE '%氢氯噻嗪%' THEN 1 ELSE 0 END) AS `med_diuretic_prior`,
      MAX(CASE WHEN d.`明细项目名称` LIKE '%阿司匹林%' OR d.`明细项目名称` LIKE '%氯吡格雷%' OR d.`明细项目名称` LIKE '%替格瑞洛%' THEN 1 ELSE 0 END) AS `med_antiplatelet_prior`,
      MAX(CASE WHEN d.`明细项目名称` LIKE '%华法林%' OR d.`明细项目名称` LIKE '%利伐沙班%' OR d.`明细项目名称` LIKE '%达比加群%' OR d.`明细项目名称` LIKE '%阿哌沙班%' THEN 1 ELSE 0 END) AS `med_anticoag_prior`,
      MAX(CASE WHEN cb.`drug_class` = 'AGI' OR d.`明细项目名称` LIKE '%阿卡波糖%' OR d.`明细项目名称` LIKE '%伏格列波糖%' OR d.`明细项目名称` LIKE '%米格列醇%' THEN 1 ELSE 0 END) AS `med_acarbose_prior`,
      MAX(CASE WHEN d.`明细项目名称` LIKE '%美托洛尔%' OR d.`明细项目名称` LIKE '%比索洛尔%' OR d.`明细项目名称` LIKE '%阿替洛尔%' OR d.`明细项目名称` LIKE '%普萘洛尔%' OR d.`明细项目名称` LIKE '%卡维地洛%' OR d.`明细项目名称` LIKE '%拉贝洛尔%' OR d.`明细项目名称` LIKE '%艾司洛尔%' THEN 1 ELSE 0 END) AS `med_betablocker_prior`,
      MAX(CASE WHEN cb.`drug_class` = 'TZD' OR d.`明细项目名称` LIKE '%吡格列酮%' OR d.`明细项目名称` LIKE '%罗格列酮%' THEN 1 ELSE 0 END) AS `med_glitazone_prior`,
      MAX(CASE WHEN cb.`drug_class` = 'GLINIDE' OR d.`明细项目名称` LIKE '%瑞格列奈%' OR d.`明细项目名称` LIKE '%那格列奈%' OR d.`明细项目名称` LIKE '%米格列奈%' THEN 1 ELSE 0 END) AS `med_glinide_prior`
    FROM `health s`.`t1_ccw_cohort` c
    INNER JOIN `health s`.`cohort_结算记录` s
      ON s.`人员编号` = c.`人员编号`
     AND s.`结算日期` >= c.`washout_start_dt`
     AND s.`结算日期` < c.`index_dt`
    INNER JOIN `health s`.`cohort_明细记录` d
      ON d.`流水号` = s.`lsh`
    LEFT JOIN `health s`.`tte_drug_codebook` cb
      ON cb.`drug_code` = d.`明细项目编码`
    GROUP BY c.`人员编号`
  ) med
    ON med.`人员编号` = c.`人员编号`
  LEFT JOIN (
    SELECT
      c.`人员编号`,
      COUNT(DISTINCT s.`lsh`) AS `n_hosp_prior_12m`
    FROM `health s`.`t1_ccw_cohort` c
    INNER JOIN `health s`.`cohort_结算记录` s
      ON s.`人员编号` = c.`人员编号`
     AND s.`结算日期` >= c.`washout_start_dt`
     AND s.`结算日期` < c.`index_dt`
    GROUP BY c.`人员编号`
  ) util
    ON util.`人员编号` = c.`人员编号`
),
glp1ra_claims_ranked AS (
  SELECT
    b.`pid`,
    b.`follow_up_end_date`,
    STR_TO_DATE(CAST(gc.`claim_dt` AS CHAR(8)), '%Y%m%d') AS `claim_date`,
    (
      SELECT MIN(STR_TO_DATE(CAST(gc2.`claim_dt` AS CHAR(8)), '%Y%m%d'))
      FROM `health s`.`t1_ccw_glp1ra_claims_post_t0` gc2
      WHERE gc2.`pid` = b.`pid`
        AND gc2.`claim_dt` > gc.`claim_dt`
    ) AS `next_claim_date`
  FROM base b
  INNER JOIN `health s`.`t1_ccw_glp1ra_claims_post_t0` gc
    ON gc.`pid` = b.`pid`
  WHERE b.`glp1ra_init_30d_dt` IS NOT NULL
    AND gc.`claim_dt` >= b.`glp1ra_init_30d_dt`
),
sglt2i_claims_ranked AS (
  SELECT
    b.`pid`,
    b.`follow_up_end_date`,
    STR_TO_DATE(CAST(sc.`claim_dt` AS CHAR(8)), '%Y%m%d') AS `claim_date`,
    (
      SELECT MIN(STR_TO_DATE(CAST(sc2.`claim_dt` AS CHAR(8)), '%Y%m%d'))
      FROM `health s`.`t1_ccw_sglt2i_claims_post_t0` sc2
      WHERE sc2.`pid` = b.`pid`
        AND sc2.`claim_dt` > sc.`claim_dt`
    ) AS `next_claim_date`
  FROM base b
  INNER JOIN `health s`.`t1_ccw_sglt2i_claims_post_t0` sc
    ON sc.`pid` = b.`pid`
  WHERE b.`sglt2i_init_30d_dt` IS NOT NULL
    AND sc.`claim_dt` >= b.`sglt2i_init_30d_dt`
),
glp1ra_gap_failure AS (
  SELECT
    r.`pid`,
    MIN(
      CASE
        WHEN r.`next_claim_date` IS NOT NULL
         AND DATEDIFF(r.`next_claim_date`, r.`claim_date`) > 90
          THEN DATE_ADD(r.`claim_date`, INTERVAL 90 DAY)
        WHEN r.`next_claim_date` IS NULL
         AND DATE_ADD(r.`claim_date`, INTERVAL 90 DAY) <= r.`follow_up_end_date`
          THEN DATE_ADD(r.`claim_date`, INTERVAL 90 DAY)
        ELSE NULL
      END
    ) AS `gap_failure_date`
  FROM glp1ra_claims_ranked r
  GROUP BY r.`pid`
),
sglt2i_gap_failure AS (
  SELECT
    r.`pid`,
    MIN(
      CASE
        WHEN r.`next_claim_date` IS NOT NULL
         AND DATEDIFF(r.`next_claim_date`, r.`claim_date`) > 90
          THEN DATE_ADD(r.`claim_date`, INTERVAL 90 DAY)
        WHEN r.`next_claim_date` IS NULL
         AND DATE_ADD(r.`claim_date`, INTERVAL 90 DAY) <= r.`follow_up_end_date`
          THEN DATE_ADD(r.`claim_date`, INTERVAL 90 DAY)
        ELSE NULL
      END
    ) AS `gap_failure_date`
  FROM sglt2i_claims_ranked r
  GROUP BY r.`pid`
),
clones AS (
  SELECT b.*, 'PERSISTENT_GLP1RA_30D_90GAP' AS `strategy`, 1 AS `assign`
  FROM base b
  UNION ALL
  SELECT b.*, 'PERSISTENT_SGLT2I_30D_90GAP' AS `strategy`, 0 AS `assign`
  FROM base b
),
clone_deviation_candidates AS (
  SELECT
    cl.*,
    CONCAT(cl.`pid`, '__', cl.`strategy`) AS `clone_id`,
    CASE
      WHEN cl.`glp1ra_init_30d_dt` IS NULL THEN NULL
      ELSE (
        SELECT MIN(STR_TO_DATE(CAST(sc.`claim_dt` AS CHAR(8)), '%Y%m%d'))
        FROM `health s`.`t1_ccw_sglt2i_claims_post_t0` sc
        WHERE sc.`pid` = cl.`pid`
          AND sc.`claim_dt` >= cl.`glp1ra_init_30d_dt`
      )
    END AS `glp1ra_switch_date`,
    CASE
      WHEN cl.`sglt2i_init_30d_dt` IS NULL THEN NULL
      ELSE (
        SELECT MIN(STR_TO_DATE(CAST(gc.`claim_dt` AS CHAR(8)), '%Y%m%d'))
        FROM `health s`.`t1_ccw_glp1ra_claims_post_t0` gc
        WHERE gc.`pid` = cl.`pid`
          AND gc.`claim_dt` >= cl.`sglt2i_init_30d_dt`
      )
    END AS `sglt2i_switch_date`,
    ggf.`gap_failure_date` AS `glp1ra_gap_failure_date`,
    sgf.`gap_failure_date` AS `sglt2i_gap_failure_date`
  FROM clones cl
  LEFT JOIN glp1ra_gap_failure ggf
    ON ggf.`pid` = cl.`pid`
  LEFT JOIN sglt2i_gap_failure sgf
    ON sgf.`pid` = cl.`pid`
),
clone_deviation_dates AS (
  SELECT
    cdc.*,
    CASE
      WHEN cdc.`strategy` = 'PERSISTENT_GLP1RA_30D_90GAP'
       AND cdc.`glp1ra_init_30d_date` IS NULL
        THEN DATE_ADD(cdc.`early_window_end_date`, INTERVAL 1 DAY)
      WHEN cdc.`strategy` = 'PERSISTENT_GLP1RA_30D_90GAP'
        THEN CASE
          WHEN LEAST(
            COALESCE(cdc.`glp1ra_switch_date`, STR_TO_DATE('99991231', '%Y%m%d')),
            COALESCE(cdc.`glp1ra_gap_failure_date`, STR_TO_DATE('99991231', '%Y%m%d'))
          ) < STR_TO_DATE('99991231', '%Y%m%d')
            THEN LEAST(
              COALESCE(cdc.`glp1ra_switch_date`, STR_TO_DATE('99991231', '%Y%m%d')),
              COALESCE(cdc.`glp1ra_gap_failure_date`, STR_TO_DATE('99991231', '%Y%m%d'))
            )
          ELSE NULL
        END
      WHEN cdc.`strategy` = 'PERSISTENT_SGLT2I_30D_90GAP'
       AND cdc.`sglt2i_init_30d_date` IS NULL
        THEN DATE_ADD(cdc.`early_window_end_date`, INTERVAL 1 DAY)
      WHEN cdc.`strategy` = 'PERSISTENT_SGLT2I_30D_90GAP'
        THEN CASE
          WHEN LEAST(
            COALESCE(cdc.`sglt2i_switch_date`, STR_TO_DATE('99991231', '%Y%m%d')),
            COALESCE(cdc.`sglt2i_gap_failure_date`, STR_TO_DATE('99991231', '%Y%m%d'))
          ) < STR_TO_DATE('99991231', '%Y%m%d')
            THEN LEAST(
              COALESCE(cdc.`sglt2i_switch_date`, STR_TO_DATE('99991231', '%Y%m%d')),
              COALESCE(cdc.`sglt2i_gap_failure_date`, STR_TO_DATE('99991231', '%Y%m%d'))
            )
          ELSE NULL
        END
      ELSE NULL
    END AS `deviation_date`
  FROM clone_deviation_candidates cdc
),
clone_days AS (
  SELECT
    cdd.*,
    CASE
      WHEN cdd.`deviation_date` IS NULL THEN NULL
      ELSE DATEDIFF(cdd.`deviation_date`, cdd.`t0_date`)
    END AS `deviation_day`,
    DATEDIFF(cdd.`follow_up_end_date`, cdd.`t0_date`) AS `follow_end_day`,
    CASE WHEN cdd.`event_maceh_dt` IS NULL THEN NULL ELSE DATEDIFF(STR_TO_DATE(CAST(cdd.`event_maceh_dt` AS CHAR(8)), '%Y%m%d'), cdd.`t0_date`) END AS `event_maceh_day`,
    CASE WHEN cdd.`event_stroke_recur_dt` IS NULL THEN NULL ELSE DATEDIFF(STR_TO_DATE(CAST(cdd.`event_stroke_recur_dt` AS CHAR(8)), '%Y%m%d'), cdd.`t0_date`) END AS `event_stroke_recur_day`,
    CASE WHEN cdd.`event_stroke_any_dt` IS NULL THEN NULL ELSE DATEDIFF(STR_TO_DATE(CAST(cdd.`event_stroke_any_dt` AS CHAR(8)), '%Y%m%d'), cdd.`t0_date`) END AS `event_stroke_any_day`,
    CASE WHEN cdd.`event_mi_dt` IS NULL THEN NULL ELSE DATEDIFF(STR_TO_DATE(CAST(cdd.`event_mi_dt` AS CHAR(8)), '%Y%m%d'), cdd.`t0_date`) END AS `event_mi_day`,
    CASE WHEN cdd.`event_hhf_dt` IS NULL THEN NULL ELSE DATEDIFF(STR_TO_DATE(CAST(cdd.`event_hhf_dt` AS CHAR(8)), '%Y%m%d'), cdd.`t0_date`) END AS `event_hhf_day`,
    CASE WHEN cdd.`event_hemorrhagic_stroke_dt` IS NULL THEN NULL ELSE DATEDIFF(STR_TO_DATE(CAST(cdd.`event_hemorrhagic_stroke_dt` AS CHAR(8)), '%Y%m%d'), cdd.`t0_date`) END AS `event_hemorrhagic_stroke_day`
  FROM clone_deviation_dates cdd
),
clone_bounds AS (
  SELECT
    cd.*,
    GREATEST(0, cd.`follow_end_day`) AS `follow_end_day_nonneg`,
    GREATEST(1, cd.`follow_end_day` + 1) AS `follow_end_excl`,
    CEILING(GREATEST(1, cd.`follow_end_day` + 1) / 30.0) AS `max_interval`
  FROM clone_days cd
),
seq AS (
  SELECT 1 AS `interval`
  UNION ALL
  SELECT `interval` + 1
  FROM seq
  WHERE `interval` < 1000
)
SELECT
  cb.`clone_id`,
  cb.`pid`,
  cb.`strategy`,
  cb.`assign`,
  1 AS `boot_freq`,
  seq.`interval`,
  (seq.`interval` - 1) * 30 AS `interval_start_day`,
  LEAST(seq.`interval` * 30, cb.`follow_end_excl`) AS `interval_end_day`,
  1 AS `grace_interval`,
  LEAST((seq.`interval` * 30) - 1, cb.`follow_end_day_nonneg`) AS `interval_end_capped_day`,
  CASE WHEN ((seq.`interval` - 1) * 30) < 30 THEN 1 ELSE 0 END AS `in_grace`,
  cb.`deviation_day`,
  CASE WHEN cb.`deviation_day` IS NOT NULL AND cb.`deviation_day` <= cb.`follow_end_day_nonneg` THEN 1 ELSE 0 END AS `deviation_within_follow`,
  cb.`glp1ra_in_window`,
  cb.`sglt2i_in_window`,
  cb.`actual_drug`,
  cb.`follow_end_day_nonneg` AS `follow_end_day`,
  cb.`follow_end_excl`,
  cb.`event_maceh_day`,
  cb.`event_stroke_recur_day`,
  cb.`event_stroke_any_day`,
  cb.`event_mi_day`,
  cb.`event_hhf_day`,
  cb.`event_hemorrhagic_stroke_day`,
  cb.`age_at_t0`,
  cb.`sex`,
  cb.`female`,
  cb.`insurance_type`,
  cb.`index_hospital_level`,
  cb.`mii_score`,
  cb.`t2dm_dur_yr`,
  cb.`discharge_to_t0_days`,
  cb.`cmb_hf`,
  cb.`cmb_cad`,
  cb.`cmb_hypertension`,
  cb.`cmb_pad`,
  cb.`cmb_ckd_any`,
  cb.`cmb_ckd_moderate`,
  cb.`cmb_ckd_severe`,
  cb.`cmb_dyslipidemia`,
  cb.`cmb_obesity`,
  cb.`cmb_diabetic_nephropathy`,
  cb.`cmb_diabetic_neuropathy`,
  cb.`cmb_pancreatitis_hx`,
  cb.`cmb_hypoglycemia_hx`,
  cb.`cmb_prior_stroke`,
  cb.`cmb_prior_mi`,
  cb.`cmb_cancer`,
  cb.`cmb_af_baseline`,
  cb.`cmb_gi_disease`,
  cb.`cmb_copd`,
  cb.`cmb_diabetic_retinopathy`,
  cb.`med_insulin_prior`,
  cb.`med_metformin_prior`,
  cb.`med_su_prior`,
  cb.`med_dpp4i_prior`,
  cb.`med_statin_prior`,
  cb.`med_acei_arb_prior`,
  cb.`med_ccb_prior`,
  cb.`med_diuretic_prior`,
  cb.`med_antiplatelet_prior`,
  cb.`med_anticoag_prior`,
  cb.`med_acarbose_prior`,
  cb.`med_betablocker_prior`,
  cb.`med_glitazone_prior`,
  cb.`med_glinide_prior`,
  cb.`n_hosp_prior_12m`,
  (
    SELECT COUNT(*)
    FROM `health s`.`t1_ccw_contact_claims_post_t0` hc
    WHERE hc.`pid` = cb.`pid`
      AND STR_TO_DATE(CAST(hc.`claim_dt` AS CHAR(8)), '%Y%m%d')
          < DATE_ADD(
              cb.`t0_date`,
              INTERVAL ((seq.`interval` - 1) * 30) DAY
            )
  ) AS `n_healthcare_contacts_to_date`
FROM clone_bounds cb
JOIN seq
  ON seq.`interval` <= cb.`max_interval`;

CREATE INDEX `idx_t1_ccw_main_clone_interval`
  ON `health s`.`t1_ccw_main_analysis_input` (`clone_id`, `interval`);

CREATE INDEX `idx_t1_ccw_main_pid_strategy_interval`
  ON `health s`.`t1_ccw_main_analysis_input` (`pid`, `strategy`, `interval`);

SELECT
  `strategy`,
  `actual_drug`,
  COUNT(DISTINCT `pid`) AS n_patients,
  COUNT(*) AS n_rows,
  SUM(`deviation_within_follow`) AS n_deviations,
  ROUND(100.0 * SUM(`deviation_within_follow`) / COUNT(*), 1) AS pct_deviation_rows
FROM `health s`.`t1_ccw_main_analysis_input`
WHERE `interval` = 1
GROUP BY `strategy`, `actual_drug`;
DROP TABLE IF EXISTS `health s`.`t1_ccw_maceh_cost_first_event`;

CREATE TABLE `health s`.`t1_ccw_maceh_cost_first_event` AS
WITH first_maceh AS (
  SELECT
    s2.`人员编号`,
    MIN(s2.`结算日期`) AS `maceh_dt`
  FROM `health s`.`cohort_结算记录` s2
  INNER JOIN `health s`.`cohort_住院诊断记录` dx2
    ON dx2.`流水号` = s2.`lsh`
  INNER JOIN `health s`.`t1_ccw_cohort` c2
    ON c2.`人员编号` = s2.`人员编号`
  WHERE s2.`结算日期` > c2.`t0_dt`
    AND s2.`结算日期` <= 20241231
    AND (
      (dx2.`诊断编码` LIKE 'I63%' AND dx2.`诊断编码` NOT LIKE 'I63.6%')
      OR dx2.`诊断编码` LIKE 'I21%'
      OR dx2.`诊断编码` LIKE 'I22%'
      OR dx2.`诊断编码` LIKE 'I50%'
      OR dx2.`诊断编码` LIKE 'I11.0%'
    )
    AND dx2.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
  GROUP BY s2.`人员编号`
)
SELECT
  CAST(c.`人员编号` AS CHAR(64)) AS `pid`,
  fm.`maceh_dt` AS `maceh_event_dt`,
  SUM(
    CASE
      WHEN s.`统筹段统筹基金支付` IS NULL THEN 0
      WHEN TRIM(CAST(s.`统筹段统筹基金支付` AS CHAR(255))) REGEXP '^-?[0-9]+(\\.[0-9]+)?$'
        THEN CAST(TRIM(CAST(s.`统筹段统筹基金支付` AS CHAR(255))) AS DECIMAL(18, 2))
      ELSE 0
    END
    + COALESCE(CAST(s.`分类自负（先行自负）` AS DECIMAL(18, 2)), 0)
  ) AS `maceh_event_cost`
FROM `health s`.`t1_ccw_cohort` c
INNER JOIN first_maceh fm
  ON fm.`人员编号` = c.`人员编号`
INNER JOIN `health s`.`cohort_结算记录` s
  ON s.`人员编号` = c.`人员编号`
 AND s.`结算日期` = fm.`maceh_dt`
GROUP BY c.`人员编号`, fm.`maceh_dt`;

SELECT
  COUNT(*) AS n_patients_with_maceh,
  ROUND(AVG(`maceh_event_cost`), 0) AS avg_cost_rmb
FROM `health s`.`t1_ccw_maceh_cost_first_event`;

/*
Run the export step separately after Parts 0-3 succeed.
If the target files already exist, remove or rename them first because MySQL `INTO OUTFILE` will not overwrite.
*/

SELECT 'clone_id','pid','strategy','assign','boot_freq','interval','interval_start_day','interval_end_day','grace_interval','interval_end_capped_day','in_grace','deviation_day','deviation_within_follow','glp1ra_in_window','sglt2i_in_window','actual_drug','follow_end_day','follow_end_excl','event_maceh_day','event_stroke_recur_day','event_stroke_any_day','event_mi_day','event_hhf_day','event_hemorrhagic_stroke_day','age_at_t0','sex','female','insurance_type','index_hospital_level','mii_score','t2dm_dur_yr','discharge_to_t0_days','cmb_hf','cmb_cad','cmb_hypertension','cmb_pad','cmb_ckd_any','cmb_ckd_moderate','cmb_ckd_severe','cmb_dyslipidemia','cmb_obesity','cmb_diabetic_nephropathy','cmb_diabetic_neuropathy','cmb_pancreatitis_hx','cmb_hypoglycemia_hx','cmb_prior_stroke','cmb_prior_mi','cmb_cancer','cmb_af_baseline','cmb_gi_disease','cmb_copd','cmb_diabetic_retinopathy','med_insulin_prior','med_metformin_prior','med_su_prior','med_dpp4i_prior','med_statin_prior','med_acei_arb_prior','med_ccb_prior','med_diuretic_prior','med_antiplatelet_prior','med_anticoag_prior','med_acarbose_prior','med_betablocker_prior','med_glitazone_prior','med_glinide_prior','n_hosp_prior_12m','n_healthcare_contacts_to_date'
UNION ALL
SELECT *
FROM `health s`.`t1_ccw_main_analysis_input`
INTO OUTFILE 'E:/sql91/Uploads/t1_ccw_main_analysis_input.csv'
CHARACTER SET utf8mb4
FIELDS TERMINATED BY ',' OPTIONALLY ENCLOSED BY '"'
LINES TERMINATED BY '\n';

SELECT 'pid','maceh_event_dt','maceh_event_cost'
UNION ALL
SELECT *
FROM `health s`.`t1_ccw_maceh_cost_first_event`
INTO OUTFILE 'E:/sql91/Uploads/t1_ccw_maceh_cost_first_event.csv'
CHARACTER SET utf8mb4
FIELDS TERMINATED BY ',' OPTIONALLY ENCLOSED BY '"'
LINES TERMINATED BY '\n';

