/*
Purpose:
  Export current flow-count rows for the T1 GLP-1RA vs SGLT2i manuscript
  Figure 1, using the same cohort logic as 01_create_t1_ccw_cohort.sql.

Inputs:
  `health s`.`naogeng_index_event`
  `health s`.`naogengid_t2dm`
  `health s`.`人员信息`
  `health s`.`tte_drug_codebook`
  `health s`.`cohort_明细记录`
  `health s`.`cohort_结算记录`
  `health s`.`cohort_住院诊断记录`

Output:
  A read-only result set with columns:
    row_order, node_label, n

Notes:
  - This script is intentionally SELECT-only. It does not create tables.
  - Run directly in MySQL and save the result to:
      manuscript/figures/figure1_flow_counts_current.csv
  - Counts should be checked against the current final analysis cohort
    (expected final n=1,394; GLP-1RA n=272; SGLT2i n=1,122).
*/

SET NAMES utf8mb4;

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
      '%Y%m%d') AS UNSIGNED) AS `washout_start_dt`,
    CAST(DATE_FORMAT(
      DATE_ADD(STR_TO_DATE(CAST(ie.`index_discharge_dt` AS CHAR), '%Y%m%d'), INTERVAL 30 DAY),
      '%Y%m%d') AS UNSIGNED) AS `grace_window_end_dt`,
    CAST(DATE_FORMAT(
      DATE_SUB(STR_TO_DATE(CAST(ie.`index_dt` AS CHAR), '%Y%m%d'), INTERVAL 6 MONTH),
      '%Y%m%d') AS UNSIGNED) AS `min_required_history_dt`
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
      AND js.`结算日期` <  s1.`index_dt`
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
      AND c.`claim_dt` <  e.`index_dt`
  )
  AND NOT EXISTS (
    SELECT 1
    FROM sglt2i_claims c
    WHERE c.`人员编号` = e.`人员编号`
      AND c.`claim_dt` >= e.`washout_start_dt`
      AND c.`claim_dt` <  e.`index_dt`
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
     AND c.`claim_dt` >  e.`index_discharge_dt`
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
     AND c.`claim_dt` >  e.`index_discharge_dt`
     AND c.`claim_dt` <= e.`grace_window_end_dt`
  ) ranked
  WHERE ranked.rn = 1
),
arm_assigned AS (
  SELECT
    e.`人员编号`,
    CASE
      WHEN g.`glp1ra_init_dt` IS NOT NULL
       AND s.`sglt2i_init_dt` IS NOT NULL
       AND g.`glp1ra_init_dt` = s.`sglt2i_init_dt` THEN 'GLP1RA'
      WHEN g.`glp1ra_init_dt` IS NOT NULL
       AND (s.`sglt2i_init_dt` IS NULL OR g.`glp1ra_init_dt` < s.`sglt2i_init_dt`) THEN 'GLP1RA'
      WHEN s.`sglt2i_init_dt` IS NOT NULL
       AND (g.`glp1ra_init_dt` IS NULL OR s.`sglt2i_init_dt` < g.`glp1ra_init_dt`) THEN 'SGLT2I'
      ELSE NULL
    END AS `arm`
  FROM step3_new_user e
  LEFT JOIN first_glp1ra_in_grace g ON g.`人员编号` = e.`人员编号`
  LEFT JOIN first_sglt2i_in_grace s ON s.`人员编号` = e.`人员编号`
),
severe_ckd AS (
  SELECT DISTINCT a.`人员编号`
  FROM arm_assigned a
  INNER JOIN step3_new_user e ON e.`人员编号` = a.`人员编号`
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = a.`人员编号`
   AND s.`结算日期` <= e.`t0_dt`
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
  WHERE a.`arm` IS NOT NULL
    AND (dx.`诊断编码` LIKE 'N18.5%' OR dx.`诊断编码` LIKE 'N18.6%')
),
assembled AS (
  SELECT e.`人员编号`, a.`arm`
  FROM step3_new_user e
  INNER JOIN arm_assigned a
    ON a.`人员编号` = e.`人员编号`
   AND a.`arm` IS NOT NULL
  LEFT JOIN severe_ckd ckd
    ON ckd.`人员编号` = e.`人员编号`
  WHERE ckd.`人员编号` IS NULL
)
SELECT 1 AS `row_order`, 'AIS candidate patients within study window' AS `node_label`, COUNT(DISTINCT `人员编号`) AS `n`
FROM base_index
UNION ALL
SELECT 2, 'Excluded: no T2DM evidence', COUNT(DISTINCT b.`人员编号`) - COUNT(DISTINCT s.`人员编号`)
FROM base_index b
LEFT JOIN step1_t2dm s ON s.`人员编号` = b.`人员编号`
UNION ALL
SELECT 3, 'AIS + T2DM candidate patients', COUNT(DISTINCT `人员编号`)
FROM step1_t2dm
UNION ALL
SELECT 4, 'Excluded: age <18 or missing age', COUNT(DISTINCT s.`人员编号`) - COUNT(DISTINCT a.`人员编号`)
FROM step1_t2dm s
LEFT JOIN step1_t2dm_aged a ON a.`人员编号` = s.`人员编号`
UNION ALL
SELECT 5, 'Excluded: insufficient baseline observability', COUNT(DISTINCT a.`人员编号`) - COUNT(DISTINCT d.`人员编号`)
FROM step1_t2dm_aged a
LEFT JOIN step2_data_adequate d ON d.`人员编号` = a.`人员编号`
UNION ALL
SELECT 6, 'Excluded: not new users during baseline washout', COUNT(DISTINCT d.`人员编号`) - COUNT(DISTINCT n.`人员编号`)
FROM step2_data_adequate d
LEFT JOIN step3_new_user n ON n.`人员编号` = d.`人员编号`
UNION ALL
SELECT 7, 'Excluded: no GLP-1RA/SGLT2i initiation within 30 days', COUNT(DISTINCT n.`人员编号`) - COUNT(DISTINCT CASE WHEN a.`arm` IS NOT NULL THEN a.`人员编号` END)
FROM step3_new_user n
LEFT JOIN arm_assigned a ON a.`人员编号` = n.`人员编号`
UNION ALL
SELECT 8, 'Excluded: severe CKD before or at time zero', COUNT(DISTINCT `人员编号`)
FROM severe_ckd
UNION ALL
SELECT 9, 'Final emulated trial cohort', COUNT(DISTINCT `人员编号`)
FROM assembled
UNION ALL
SELECT 10, 'GLP-1RA arm', COUNT(DISTINCT `人员编号`)
FROM assembled
WHERE `arm` = 'GLP1RA'
UNION ALL
SELECT 11, 'SGLT2i arm', COUNT(DISTINCT `人员编号`)
FROM assembled
WHERE `arm` = 'SGLT2I'
ORDER BY `row_order`;
