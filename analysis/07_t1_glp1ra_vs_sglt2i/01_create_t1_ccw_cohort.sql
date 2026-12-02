/*
Purpose:
  Build `health s`.`t1_ccw_cohort` for the T1 CCW analysis:
  T2DM patients after AIS who initiated GLP-1RA OR SGLT2i within 30 days
  after discharge (mutually exclusive, active comparator new-user design).

  This is a fresh build from raw source tables — does NOT depend on
  `t1_cohort` or `t1_cohort_full`, which may be outdated.

Inputs:
  `health s`.`naogeng_index_event`
  `health s`.`naogengid_t2dm`
  `health s`.`人员信息`
  `health s`.`tte_drug_codebook`
  `health s`.`cohort_明细记录`
  `health s`.`cohort_结算记录`
  `health s`.`cohort_住院诊断记录`

Output:
  `health s`.`t1_ccw_cohort`   (~1,200 rows expected; one row per patient)

Design notes:
  - T0 (time zero) = index_discharge_dt (stroke discharge date).
    All CCW follow-up is measured from this date.
  - Grace period = 30 days from T0. Patients must initiate GLP-1RA or SGLT2i
    within this window to be eligible.
  - arm = 'GLP1RA' if the first eligible drug within 30d is GLP-1RA.
    arm = 'SGLT2I' if the first eligible drug within 30d is SGLT2i.
  - Tie-breaking (same day, both drugs): GLP-1RA takes precedence.
  - New-user restriction: no GLP-1RA AND no SGLT2i in the 12 months before
    index_dt (washout period).
  - Exclusions (same as T4):
      * Not in naogengid_t2dm
      * Age < 18 at index_dt
      * < 6 months data before index_dt
      * Severe CKD (N18.5 / N18.6) on or before t0_dt
      * No GLP-1RA or SGLT2i dispensing within 30 days of discharge
        (patients who initiated neither are excluded — not part of T1)

Downstream:
  This table feeds 03_create_t1_ccw_main_analysis_input.sql which builds
  the person-period CCW input CSV for R script 01_main_ccw_ipcw_from_input.R.
*/

SET NAMES utf8mb4;
DROP TABLE IF EXISTS `health s`.`t1_ccw_cohort`;

CREATE TABLE `health s`.`t1_ccw_cohort` AS
WITH
-- ── Step 0: index events within study window ──────────────────────────────────
base_index AS (
  SELECT
    ie.`人员编号`,
    ie.`index_lsh`,
    ie.`index_dt`,
    ie.`index_discharge_dt`,
    ie.`index_discharge_dt`                                     AS `t0_dt`,  -- T0 = discharge date
    ie.`index_dx_code`,
    ie.`index_los`,
    CAST(DATE_FORMAT(
      DATE_SUB(STR_TO_DATE(CAST(ie.`index_dt` AS CHAR), '%Y%m%d'), INTERVAL 12 MONTH),
      '%Y%m%d') AS UNSIGNED)                                    AS `washout_start_dt`,
    CAST(DATE_FORMAT(
      DATE_ADD(STR_TO_DATE(CAST(ie.`index_discharge_dt` AS CHAR), '%Y%m%d'), INTERVAL 30 DAY),
      '%Y%m%d') AS UNSIGNED)                                    AS `grace_window_end_dt`,
    CAST(DATE_FORMAT(
      DATE_SUB(STR_TO_DATE(CAST(ie.`index_dt` AS CHAR), '%Y%m%d'), INTERVAL 6 MONTH),
      '%Y%m%d') AS UNSIGNED)                                    AS `min_required_history_dt`
  FROM `health s`.`naogeng_index_event` ie
  WHERE ie.`index_dt` BETWEEN 20201201 AND 20240630
),

-- ── Step 1: T2DM confirmation + age ≥ 18 ─────────────────────────────────────
step1_t2dm AS (
  SELECT
    b.*,
    CASE
      WHEN p.`出生日期` IS NULL OR p.`出生日期` IN (0, 99990909) THEN NULL
      ELSE TIMESTAMPDIFF(
        YEAR,
        STR_TO_DATE(CAST(p.`出生日期` AS CHAR), '%Y%m%d'),
        STR_TO_DATE(CAST(b.`index_dt`  AS CHAR), '%Y%m%d')
      )
    END AS `age_at_index`
  FROM base_index b
  INNER JOIN `health s`.`naogengid_t2dm` t
    ON t.`人员编号` = b.`人员编号`
  LEFT JOIN `health s`.`人员信息` p
    ON p.`zhhHashed` = b.`人员编号`
  -- age filter applied in next CTE for clarity
),
step1_t2dm_aged AS (
  SELECT * FROM step1_t2dm
  WHERE `age_at_index` >= 18
),

-- ── Step 2: ≥ 6 months data before index ─────────────────────────────────────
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

-- ── Drug codebooks ────────────────────────────────────────────────────────────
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

-- All GLP1RA claims for eligible patients (any time)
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

-- All SGLT2i claims for eligible patients (any time)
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

-- ── Step 3: New-user restriction — no prior GLP1RA or SGLT2i in washout ──────
step3_new_user AS (
  SELECT e.*
  FROM step2_data_adequate e
  WHERE NOT EXISTS (
    SELECT 1 FROM glp1ra_claims c
    WHERE c.`人员编号` = e.`人员编号`
      AND c.`claim_dt` >= e.`washout_start_dt`
      AND c.`claim_dt` <  e.`index_dt`
  )
  AND NOT EXISTS (
    SELECT 1 FROM sglt2i_claims c
    WHERE c.`人员编号` = e.`人员编号`
      AND c.`claim_dt` >= e.`washout_start_dt`
      AND c.`claim_dt` <  e.`index_dt`
  )
),

-- ── Step 4: First GLP1RA within grace window ──────────────────────────────────
first_glp1ra_in_grace AS (
  SELECT ranked.`人员编号`, ranked.`lsh` AS `glp1ra_init_lsh`, ranked.`claim_dt` AS `glp1ra_init_dt`
  FROM (
    SELECT e.`人员编号`, c.`lsh`, c.`claim_dt`,
      ROW_NUMBER() OVER (PARTITION BY e.`人员编号` ORDER BY c.`claim_dt`, c.`lsh`) AS rn
    FROM step3_new_user e
    INNER JOIN glp1ra_claims c
      ON c.`人员编号` = e.`人员编号`
     AND c.`claim_dt` >  e.`index_discharge_dt`
     AND c.`claim_dt` <= e.`grace_window_end_dt`
  ) ranked
  WHERE ranked.rn = 1
),

-- ── Step 5: First SGLT2i within grace window ──────────────────────────────────
first_sglt2i_in_grace AS (
  SELECT ranked.`人员编号`, ranked.`lsh` AS `sglt2i_init_lsh`, ranked.`claim_dt` AS `sglt2i_init_dt`
  FROM (
    SELECT e.`人员编号`, c.`lsh`, c.`claim_dt`,
      ROW_NUMBER() OVER (PARTITION BY e.`人员编号` ORDER BY c.`claim_dt`, c.`lsh`) AS rn
    FROM step3_new_user e
    INNER JOIN sglt2i_claims c
      ON c.`人员编号` = e.`人员编号`
     AND c.`claim_dt` >  e.`index_discharge_dt`
     AND c.`claim_dt` <= e.`grace_window_end_dt`
  ) ranked
  WHERE ranked.rn = 1
),

-- ── Step 6: Arm assignment — must have at least one drug; tie → GLP1RA ────────
arm_assigned AS (
  SELECT
    e.`人员编号`,
    g.`glp1ra_init_dt`,
    g.`glp1ra_init_lsh`,
    s.`sglt2i_init_dt`,
    s.`sglt2i_init_lsh`,
    CASE
      -- Both on same day → GLP1RA wins
      WHEN g.`glp1ra_init_dt` IS NOT NULL
       AND s.`sglt2i_init_dt` IS NOT NULL
       AND g.`glp1ra_init_dt` = s.`sglt2i_init_dt`  THEN 'GLP1RA'
      -- GLP1RA first
      WHEN g.`glp1ra_init_dt` IS NOT NULL
       AND (s.`sglt2i_init_dt` IS NULL OR g.`glp1ra_init_dt` < s.`sglt2i_init_dt`) THEN 'GLP1RA'
      -- SGLT2i first
      WHEN s.`sglt2i_init_dt` IS NOT NULL
       AND (g.`glp1ra_init_dt` IS NULL OR s.`sglt2i_init_dt` < g.`glp1ra_init_dt`) THEN 'SGLT2I'
      ELSE NULL  -- neither initiated (will be excluded below)
    END AS `arm`,
    CASE
      WHEN g.`glp1ra_init_dt` IS NOT NULL
       AND (s.`sglt2i_init_dt` IS NULL OR g.`glp1ra_init_dt` <= s.`sglt2i_init_dt`)
        THEN g.`glp1ra_init_dt`
      ELSE s.`sglt2i_init_dt`
    END AS `actual_drug_dt`,   -- date of first eligible drug (= t0_dt in old design, here used for deviation logic)
    CASE
      WHEN g.`glp1ra_init_dt` IS NOT NULL
       AND (s.`sglt2i_init_dt` IS NULL OR g.`glp1ra_init_dt` <= s.`sglt2i_init_dt`)
        THEN g.`glp1ra_init_lsh`
      ELSE s.`sglt2i_init_lsh`
    END AS `actual_drug_lsh`
  FROM step3_new_user e
  LEFT JOIN first_glp1ra_in_grace g ON g.`人员编号` = e.`人员编号`
  LEFT JOIN first_sglt2i_in_grace s ON s.`人员编号` = e.`人员编号`
),

-- ── Step 7: Severe CKD exclusion ─────────────────────────────────────────────
severe_ckd AS (
  SELECT DISTINCT a.`人员编号`
  FROM arm_assigned a
  INNER JOIN step3_new_user e ON e.`人员编号` = a.`人员编号`
  INNER JOIN `health s`.`cohort_结算记录` s
    ON s.`人员编号` = a.`人员编号`
   AND s.`结算日期` <= e.`t0_dt`
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = s.`lsh`
  WHERE dx.`诊断编码` LIKE 'N18.5%'
     OR dx.`诊断编码` LIKE 'N18.6%'
),

-- ── Final assembly ────────────────────────────────────────────────────────────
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
    e.`t0_dt`,                         -- = index_discharge_dt (CCW time zero)
    e.`grace_window_end_dt`,
    e.`washout_start_dt`,
    e.`index_dx_code`,
    e.`index_los`,
    e.`index_lsh`,
    -- days from discharge to actual drug initiation (always <= 30 by design)
    DATEDIFF(
      STR_TO_DATE(CAST(a.`actual_drug_dt` AS CHAR), '%Y%m%d'),
      STR_TO_DATE(CAST(e.`index_discharge_dt` AS CHAR), '%Y%m%d')
    ) AS `discharge_to_drug_days`
  FROM step3_new_user e
  INNER JOIN arm_assigned a
    ON a.`人员编号` = e.`人员编号`
    AND a.`arm` IS NOT NULL            -- exclude patients who initiated neither drug
  LEFT JOIN severe_ckd ckd
    ON ckd.`人员编号` = e.`人员编号`
  WHERE ckd.`人员编号` IS NULL         -- exclude severe CKD
)
SELECT * FROM assembled;

-- ── Indexes ───────────────────────────────────────────────────────────────────
ALTER TABLE `health s`.`t1_ccw_cohort`
  ADD PRIMARY KEY (`人员编号`),
  ADD KEY `idx_t1_ccw_arm`              (`arm`),
  ADD KEY `idx_t1_ccw_t0`               (`t0_dt`),
  ADD KEY `idx_t1_ccw_actual_drug_dt`   (`actual_drug_dt`),
  ADD KEY `idx_t1_ccw_index_lsh`        (`index_lsh`);

-- ── Validation ────────────────────────────────────────────────────────────────
SELECT
  `arm`,
  COUNT(*)                                      AS n,
  MIN(`actual_drug_dt`)                         AS earliest_drug_dt,
  MAX(`actual_drug_dt`)                         AS latest_drug_dt,
  ROUND(AVG(`discharge_to_drug_days`), 1)       AS avg_discharge_to_drug_days,
  MAX(`discharge_to_drug_days`)                 AS max_discharge_to_drug_days
FROM `health s`.`t1_ccw_cohort`
GROUP BY `arm`;
-- Expected: GLP1RA ~200, SGLT2I ~1000; max_discharge_to_drug_days <= 30
