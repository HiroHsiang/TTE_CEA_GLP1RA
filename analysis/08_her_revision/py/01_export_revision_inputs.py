"""HER revision -- read-only export of claim-level inputs for the revised design.

Revised design: time zero = first GLP-1RA or SGLT2i dispensing after index-stroke
discharge; contiguous inpatient stays merged; 7-day clean period for outcomes.
The existing cohort table (t1_ccw_cohort) and CEA staging tables
(t1_cea_cost_stage_claims_enriched, t1_cea_cost_stage_drug_items; built by
06_create_t1_cea_cost_panel.sql) are read, never modified.

Outputs (analysis/08_her_revision/data/, patient-level -- never commit):
  cohort_dates.csv     one row per cohort member: index/discharge/initiation dates
  inpatient_claims.csv one row per inpatient settlement from index admission to
                       2024-12-31, with length of stay, hospital and diagnosis flags
  claim_costs.csv      one row per claim in the CEA staging window, with
                       settlement-level costs and drug costs summed by class

Database credentials are read at runtime from the project .mcp.json (never stored here).
Run from the worktree root:  python analysis/08_her_revision/py/01_export_revision_inputs.py
"""
import csv
import json
import pathlib

import pymysql

HERE = pathlib.Path(__file__).resolve()
OUT = HERE.parents[1] / "data"
OUT.mkdir(exist_ok=True)
# Locate the nearest .mcp.json above this file (project root on the analysis machine).
MCP = next(p / ".mcp.json" for p in HERE.parents if (p / ".mcp.json").exists())
cfg = json.loads(MCP.read_text(encoding="utf-8"))["mcpServers"]["mysql"]["env"]

# Integer-coded diagnosis flag; 0 corresponds to "00"/"是". In many claims every
# diagnosis carries 0, so this captures listed (not strictly principal) diagnoses.
FLAG0 = '`主诊断标志（ "00"/"是" 表示主诊断）` = 0'

SQL_COHORT = """
SELECT c.`人员编号` AS pid, c.`arm`, c.`index_dt`, c.`index_discharge_dt`, c.`t0_dt`,
       c.`actual_drug_dt`, c.`actual_drug_lsh`, c.`index_lsh`, c.`index_los`,
       c.`glp1ra_init_dt`, c.`sglt2i_init_dt`, c.`discharge_to_drug_days`,
       CASE WHEN s.`结算类型（大类）` = '住院急观' THEN 1 ELSE 0 END AS drug_claim_inpatient
FROM `health s`.`t1_ccw_cohort` c
LEFT JOIN `health s`.`cohort_结算记录` s ON s.`lsh` = c.`actual_drug_lsh`
"""

SQL_INPATIENT = f"""
SELECT
  c.`人员编号` AS pid, s.`lsh`, s.`结算日期` AS settle_dt, s.`结算类型（小类）` AS settle_subtype,
  s.`住院天数` AS los, s.`定点医疗机构或药店编码` AS hosp_code,
  CASE WHEN s.`lsh` = c.`index_lsh` THEN 1 ELSE 0 END AS is_index,
  MAX(CASE WHEN dx.`诊断编码` LIKE 'I63%' AND dx.`诊断编码` NOT LIKE 'I63.6%' AND dx.{FLAG0} THEN 1 ELSE 0 END) AS f_stroke,
  MAX(CASE WHEN (dx.`诊断编码` LIKE 'I21%' OR dx.`诊断编码` LIKE 'I22%') AND dx.{FLAG0} THEN 1 ELSE 0 END) AS f_mi,
  MAX(CASE WHEN (dx.`诊断编码` LIKE 'I50%' OR dx.`诊断编码` LIKE 'I11.0%') AND dx.{FLAG0} THEN 1 ELSE 0 END) AS f_hhf,
  MAX(CASE WHEN (dx.`诊断编码` LIKE 'I60%' OR dx.`诊断编码` LIKE 'I61%' OR dx.`诊断编码` LIKE 'I62%') AND dx.{FLAG0} THEN 1 ELSE 0 END) AS f_hem
FROM `health s`.`t1_ccw_cohort` c
INNER JOIN `health s`.`cohort_结算记录` s ON s.`人员编号` = c.`人员编号`
LEFT JOIN `health s`.`cohort_住院诊断记录` dx ON dx.`流水号` = s.`lsh`
WHERE (s.`结算类型（大类）` = '住院急观' OR s.`lsh` = c.`index_lsh`)
  AND s.`结算日期` >= c.`index_dt` AND s.`结算日期` <= 20241231
GROUP BY c.`人员编号`, s.`lsh`, s.`结算日期`, s.`结算类型（小类）`, s.`住院天数`,
         s.`定点医疗机构或药店编码`, c.`index_lsh`
"""

DRUG_CLASSES = ["study_drug", "other_antidiabetic", "cv_prevention_drug"]
drug_sums = ",\n    ".join(
    f"SUM(CASE WHEN `detail_cost_class` = '{k}' THEN `detail_{m}_cost` ELSE 0 END) AS `{k}_{m}_cost`"
    for k in DRUG_CLASSES for m in ("total", "transaction", "self_paid")
)
drug_cols = ",\n  ".join(
    f"COALESCE(d.`{k}_{m}_cost`, 0) AS `{k}_{m}_cost`" for k in DRUG_CLASSES for m in ("total", "transaction", "self_paid")
)
SQL_COSTS = f"""
SELECT c.`pid`, c.`lsh`, c.`claim_dt`, c.`is_inpatient`, c.`is_outpatient`,
  c.`all_cause_total_cost`, c.`all_cause_payer_cost`, c.`all_cause_self_paid_cost`,
  c.`event_hosp_class`,
  {drug_cols}
FROM `health s`.`t1_cea_cost_stage_claims_enriched` c
LEFT JOIN (
  SELECT `lsh`,
    {drug_sums}
  FROM `health s`.`t1_cea_cost_stage_drug_items`
  WHERE `detail_cost_class` IN ('study_drug', 'other_antidiabetic', 'cv_prevention_drug')
  GROUP BY `lsh`
) d ON d.`lsh` = c.`lsh`
"""


def dump(cur, sql, name):
    cur.execute(sql)
    cols = [d[0] for d in cur.description]
    rows = cur.fetchall()
    with open(OUT / name, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(cols)
        w.writerows(rows)
    print(f"{name}: {len(rows)} rows")


conn = pymysql.connect(
    host=cfg["MYSQL_HOST"], port=int(cfg["MYSQL_PORT"]), user=cfg["MYSQL_USER"],
    password=cfg["MYSQL_PASSWORD"], database=cfg["MYSQL_DATABASE"], charset="utf8mb4",
    read_timeout=1800,
)
try:
    with conn.cursor() as cur:
        dump(cur, SQL_COHORT, "cohort_dates.csv")
        dump(cur, SQL_INPATIENT, "inpatient_claims.csv")
        dump(cur, SQL_COSTS, "claim_costs.csv")
finally:
    conn.close()
