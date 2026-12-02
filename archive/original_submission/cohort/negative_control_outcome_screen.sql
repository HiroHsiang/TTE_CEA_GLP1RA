/*
Purpose:
  Read-only screening query for T1 same-cohort negative control outcome (NCO)
  candidates within 12 months after stroke discharge (T0).

Inputs:
  `health s`.`t1_ccw_cohort`                 -- current T1 same-cohort, n = 1,394
  `health s`.`cohort_结算记录`               -- hospitalization/claim dates
  `health s`.`cohort_住院诊断记录`           -- inpatient diagnoses
  `health s`.`cohort_住院手术记录`           -- inpatient procedures

Outputs:
  Query 1: candidate-level event counts by treatment group.
  Query 2: patient-level first event dates for candidates suitable for modeling.

Notes:
  - No CREATE TABLE, no temporary table, no INTO OUTFILE.
  - T0 is `t1_ccw_cohort`.`t0_dt` (stroke discharge date).
  - Follow-up window is T0 + 1 through T0 + 365 days, capped at 2024-12-31.
  - Diagnosis candidates use the same primary-diagnosis flag convention used in
    the existing T1 outcome SQL: `主诊断标志（ "00"/"是" 表示主诊断）` = 0.
  - Candidate interpretation should remain clinical: gallstone outcomes are
    screened for event-count feasibility but are not mechanistically ideal NCOs
    for GLP-1RA because GLP-1RA may plausibly affect biliary disease.
*/

/* Query 1: screen all candidate NCOs. */
WITH candidate_defs AS (
  SELECT 'fracture_trauma_s72_s52_s42_t14' AS candidate,
         'Fracture/trauma: S72/S52/S42/T14' AS label,
         'fracture_trauma' AS mechanism_group
  UNION ALL SELECT 'hip_fracture_s72', 'Hip/femur fracture: S72', 'fracture_trauma'
  UNION ALL SELECT 'upper_limb_fracture_s42_s52', 'Shoulder/upper limb/forearm fracture: S42/S52', 'fracture_trauma'
  UNION ALL SELECT 'unspecified_injury_t14', 'Unspecified injury: T14', 'fracture_trauma'
  UNION ALL SELECT 'cataract_h25_h26', 'Cataract diagnosis hospitalization: H25/H26', 'ophthalmology'
  UNION ALL SELECT 'cataract_surgery_13_or_name', 'Cataract/lens surgery: procedure 13.* or cataract/lens name', 'ophthalmology'
  UNION ALL SELECT 'cataract_dx_or_surgery', 'Cataract diagnosis or surgery: H25/H26 or lens/cataract procedure', 'ophthalmology'
  UNION ALL SELECT 'appendicitis_k35_k37', 'Appendicitis: K35-K37', 'acute_abdomen'
  UNION ALL SELECT 'cholelithiasis_k80', 'Cholelithiasis: K80', 'biliary'
),
event_claims AS (
  SELECT c.`人员编号`, 'fracture_trauma_s72_s52_s42_t14' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
   AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
  WHERE dx.`诊断编码` LIKE 'S72%'
     OR dx.`诊断编码` LIKE 'S52%'
     OR dx.`诊断编码` LIKE 'S42%'
     OR dx.`诊断编码` LIKE 'T14%'

  UNION ALL
  SELECT c.`人员编号`, 'hip_fracture_s72' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
   AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
  WHERE dx.`诊断编码` LIKE 'S72%'

  UNION ALL
  SELECT c.`人员编号`, 'upper_limb_fracture_s42_s52' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
   AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
  WHERE dx.`诊断编码` LIKE 'S42%'
     OR dx.`诊断编码` LIKE 'S52%'

  UNION ALL
  SELECT c.`人员编号`, 'unspecified_injury_t14' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
   AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
  WHERE dx.`诊断编码` LIKE 'T14%'

  UNION ALL
  SELECT c.`人员编号`, 'cataract_h25_h26' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
   AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
  WHERE dx.`诊断编码` LIKE 'H25%'
     OR dx.`诊断编码` LIKE 'H26%'

  UNION ALL
  SELECT c.`人员编号`, 'cataract_surgery_13_or_name' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  INNER JOIN `health s`.`cohort_住院手术记录` op
    ON op.`流水号` = s.`lsh`
  WHERE op.`手术编码` LIKE '13.%'
     OR op.`手术名称` LIKE '%白内障%'
     OR op.`手术名称` LIKE '%晶状体%'

  UNION ALL
  SELECT c.`人员编号`, 'cataract_dx_or_surgery' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  LEFT JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
   AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
   AND (dx.`诊断编码` LIKE 'H25%' OR dx.`诊断编码` LIKE 'H26%')
  LEFT JOIN `health s`.`cohort_住院手术记录` op
    ON op.`流水号` = s.`lsh`
   AND (op.`手术编码` LIKE '13.%' OR op.`手术名称` LIKE '%白内障%' OR op.`手术名称` LIKE '%晶状体%')
  WHERE dx.`流水号` IS NOT NULL OR op.`流水号` IS NOT NULL

  UNION ALL
  SELECT c.`人员编号`, 'appendicitis_k35_k37' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
   AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
  WHERE dx.`诊断编码` LIKE 'K35%'
     OR dx.`诊断编码` LIKE 'K36%'
     OR dx.`诊断编码` LIKE 'K37%'

  UNION ALL
  SELECT c.`人员编号`, 'cholelithiasis_k80' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
   AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
  WHERE dx.`诊断编码` LIKE 'K80%'
),
first_events AS (
  SELECT `人员编号`, candidate, MIN(event_dt) AS first_event_dt
  FROM event_claims
  GROUP BY `人员编号`, candidate
),
by_arm AS (
  SELECT
    cd.candidate,
    cd.label,
    cd.mechanism_group,
    c.`arm`,
    COUNT(DISTINCT c.`人员编号`) AS n_patients,
    COUNT(DISTINCT fe.`人员编号`) AS n_events
  FROM candidate_defs cd
  CROSS JOIN `health s`.`t1_ccw_cohort` c
  LEFT JOIN first_events fe
    ON fe.`人员编号` = c.`人员编号`
   AND fe.candidate = cd.candidate
  GROUP BY cd.candidate, cd.label, cd.mechanism_group, c.`arm`
)
SELECT
  candidate,
  label,
  mechanism_group,
  SUM(n_events) AS total_events,
  MAX(CASE WHEN `arm` = 'GLP1RA' THEN n_patients END) AS n_glp1ra,
  MAX(CASE WHEN `arm` = 'GLP1RA' THEN n_events END) AS events_glp1ra,
  ROUND(MAX(CASE WHEN `arm` = 'GLP1RA' THEN n_events / n_patients END), 4) AS crude_prop_glp1ra,
  MAX(CASE WHEN `arm` = 'SGLT2I' THEN n_patients END) AS n_sglt2i,
  MAX(CASE WHEN `arm` = 'SGLT2I' THEN n_events END) AS events_sglt2i,
  ROUND(MAX(CASE WHEN `arm` = 'SGLT2I' THEN n_events / n_patients END), 4) AS crude_prop_sglt2i,
  ROUND(SUM(n_events) / SUM(n_patients), 4) AS crude_prop_total
FROM by_arm
GROUP BY candidate, label, mechanism_group
ORDER BY total_events DESC, candidate;

/* Query 2: export these rows for the R model as
   analysis/07_t1_glp1ra_vs_sglt2i/outputs/tables/t1_negative_control_outcome_events.csv
   if re-running outside Codex. */
WITH candidate_defs AS (
  SELECT 'cataract_dx_or_surgery' AS candidate,
         'Cataract diagnosis or surgery: H25/H26 or lens/cataract procedure' AS label
  UNION ALL SELECT 'cataract_surgery_13_or_name', 'Cataract/lens surgery: procedure 13.* or cataract/lens name'
  UNION ALL SELECT 'cholelithiasis_k80', 'Cholelithiasis: K80'
),
event_claims AS (
  SELECT c.`人员编号`, 'cataract_dx_or_surgery' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  LEFT JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
   AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
   AND (dx.`诊断编码` LIKE 'H25%' OR dx.`诊断编码` LIKE 'H26%')
  LEFT JOIN `health s`.`cohort_住院手术记录` op
    ON op.`流水号` = s.`lsh`
   AND (op.`手术编码` LIKE '13.%' OR op.`手术名称` LIKE '%白内障%' OR op.`手术名称` LIKE '%晶状体%')
  WHERE dx.`流水号` IS NOT NULL OR op.`流水号` IS NOT NULL

  UNION ALL
  SELECT c.`人员编号`, 'cataract_surgery_13_or_name' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  INNER JOIN `health s`.`cohort_住院手术记录` op
    ON op.`流水号` = s.`lsh`
  WHERE op.`手术编码` LIKE '13.%'
     OR op.`手术名称` LIKE '%白内障%'
     OR op.`手术名称` LIKE '%晶状体%'

  UNION ALL
  SELECT c.`人员编号`, 'cholelithiasis_k80' AS candidate, s.`结算日期` AS event_dt
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = c.`人员编号`
   AND s.`结算日期` > c.`t0_dt`
   AND s.`结算日期` <= LEAST(
     20241231,
     CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL 365 DAY), '%Y%m%d') AS UNSIGNED)
   )
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
   AND dx.`主诊断标志（ "00"/"是" 表示主诊断）` = 0
  WHERE dx.`诊断编码` LIKE 'K80%'
),
first_events AS (
  SELECT `人员编号`, candidate, MIN(event_dt) AS first_event_dt
  FROM event_claims
  GROUP BY `人员编号`, candidate
)
SELECT
  fe.candidate,
  cd.label,
  c.`人员编号` AS pid,
  c.`arm`,
  c.`t0_dt`,
  fe.first_event_dt,
  DATEDIFF(
    STR_TO_DATE(CAST(fe.first_event_dt AS CHAR), '%Y%m%d'),
    STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d')
  ) AS event_day
FROM first_events fe
INNER JOIN candidate_defs cd
  ON cd.candidate = fe.candidate
INNER JOIN `health s`.`t1_ccw_cohort` c
  ON c.`人员编号` = fe.`人员编号`
ORDER BY fe.candidate, c.`arm`, c.`人员编号`;
