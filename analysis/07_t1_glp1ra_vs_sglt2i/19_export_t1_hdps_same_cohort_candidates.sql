/*
Purpose:
  Export empirical hdPS candidate codes for the T1 CCW same-cohort hdPSM
  sensitivity analysis.

Output:
  CSV long table with columns:
    pid, source, code

Expected destination:
  Copy the exported file to:
    analysis/07_t1_glp1ra_vs_sglt2i/input/t1_hdps_same_cohort_candidates_long.csv

Design:
  - Same source cohort as `t1_ccw_main_analysis_input`: `health s`.`t1_ccw_cohort`
  - T0 = `t0_dt` = index discharge date
  - Baseline window = 12 months before index admission through before T0
  - Excludes index hospitalization (`index_lsh`) to avoid encoding acute index-stroke
    severity directly into the empirical hdPS channel.
  - Exports long rows; R script `19_t1_hdpsm_ccw_cohort.R` selects top empirical
    variables and pivots to a patient-level matrix.

How to run:
  1. Confirm `health s`.`t1_ccw_cohort` exists and is current. If not, rerun the
     upstream cohort build script first.
  2. Edit the INTO OUTFILE path below if your MySQL secure_file_priv directory
     differs from `E:/sql91/Uploads/`.
  3. Run this SQL in MySQL.
  4. Move/copy the exported CSV into the project input path listed above.

This query is read-only against source tables, but it can be heavy because it scans
diagnosis/detail/procedure records for the baseline window.
*/

SET NAMES utf8mb4;

SELECT export_rows.`pid`, export_rows.`source`, export_rows.`code`
INTO OUTFILE 'E:/sql91/Uploads/t1_hdps_same_cohort_candidates_long.csv'
CHARACTER SET utf8mb4
FIELDS TERMINATED BY ','
OPTIONALLY ENCLOSED BY '"'
LINES TERMINATED BY '\n'
FROM (
  SELECT 'pid' AS `pid`, 'source' AS `source`, 'code' AS `code`

  UNION ALL
  SELECT DISTINCT
    CAST(c.`人员编号` AS CHAR(64)) AS `pid`,
    'dx' AS `source`,
    LEFT(REPLACE(CAST(dx.`诊断编码` AS CHAR), '.', ''), 3) AS `code`
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` js
    ON js.`人员编号` = c.`人员编号`
   AND js.`结算日期` >= c.`washout_start_dt`
   AND js.`结算日期` < c.`t0_dt`
   AND js.`lsh` <> c.`index_lsh`
  INNER JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = js.`lsh`
  WHERE dx.`诊断编码` IS NOT NULL
    AND TRIM(CAST(dx.`诊断编码` AS CHAR)) <> ''

  UNION ALL
  SELECT DISTINCT
    CAST(c.`人员编号` AS CHAR(64)) AS `pid`,
    'detail' AS `source`,
    LEFT(CAST(dt.`明细项目编码` AS CHAR), 4) AS `code`
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` js
    ON js.`人员编号` = c.`人员编号`
   AND js.`结算日期` >= c.`washout_start_dt`
   AND js.`结算日期` < c.`t0_dt`
   AND js.`lsh` <> c.`index_lsh`
  INNER JOIN `health s`.`cohort_明细记录` dt
    ON dt.`流水号` = js.`lsh`
  WHERE dt.`明细项目编码` IS NOT NULL
    AND TRIM(CAST(dt.`明细项目编码` AS CHAR)) <> ''

  UNION ALL
  SELECT DISTINCT
    CAST(c.`人员编号` AS CHAR(64)) AS `pid`,
    'proc' AS `source`,
    LEFT(REPLACE(CAST(pr.`手术编码` AS CHAR), '.', ''), 4) AS `code`
  FROM `health s`.`t1_ccw_cohort` c
  INNER JOIN `health s`.`cohort_结算记录` js
    ON js.`人员编号` = c.`人员编号`
   AND js.`结算日期` >= c.`washout_start_dt`
   AND js.`结算日期` < c.`t0_dt`
   AND js.`lsh` <> c.`index_lsh`
  INNER JOIN `health s`.`cohort_住院手术记录` pr
    ON pr.`流水号` = js.`lsh`
  WHERE pr.`手术编码` IS NOT NULL
    AND TRIM(CAST(pr.`手术编码` AS CHAR)) <> ''
) export_rows;

/*
Optional QC after export:

SELECT
  COUNT(DISTINCT `人员编号`) AS n_patients
FROM `health s`.`t1_ccw_cohort`;

SELECT
  COUNT(*) AS n_patient_period_rows,
  COUNT(DISTINCT `pid`) AS n_patients
FROM `health s`.`t1_ccw_main_analysis_input`;
*/
