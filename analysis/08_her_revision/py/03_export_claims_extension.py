"""HER revision -- read-only export of claims beyond the CEA staging window (24-month horizon).

The staging table t1_cea_cost_stage_claims_enriched covers claims settled in
(discharge, discharge + 730 days]. With time zero at first dispensing (<= 30 days after
discharge), a 24-month horizon needs claims up to discharge + 760 days. This script
reproduces the 06_create_t1_cea_cost_panel.sql cost logic (settlement-level costs, fund
payments, non-inpatient drug detail classes, any-position diagnosis class) for claims in
(discharge + 730, min(discharge + 760, 2024-12-31, loss-to-follow-up date)].

Output: analysis/08_her_revision/data/claim_costs_extension.csv (same columns as claim_costs.csv)
"""
import csv
import json
import pathlib
import re

import pymysql

HERE = pathlib.Path(__file__).resolve()
OUT = HERE.parents[1] / "data"
MCP = next(p / ".mcp.json" for p in HERE.parents if (p / ".mcp.json").exists())
cfg = json.loads(MCP.read_text(encoding="utf-8"))["mcpServers"]["mysql"]["env"]

import os
EXT_START = int(os.environ.get("EXT_START", "730"))
EXT_END = int(os.environ.get("EXT_END", "760"))
EXT_FILE = os.environ.get("EXT_FILE", "claim_costs_extension.csv")
COHORT_CTE = f"""
cohort AS (
  SELECT c.`人员编号` AS pid, c.`index_lsh`,
    CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL {EXT_START} DAY), '%Y%m%d') AS UNSIGNED) AS start_dt,
    LEAST(
      CAST(DATE_FORMAT(DATE_ADD(STR_TO_DATE(CAST(c.`t0_dt` AS CHAR), '%Y%m%d'), INTERVAL {EXT_END} DAY), '%Y%m%d') AS UNSIGNED),
      20241231,
      COALESCE(CASE WHEN f.`censor_reason` = 'loss_followup' THEN CAST(NULLIF(f.`loss_to_followup_dt`, 0) AS UNSIGNED) END, 20241231)
    ) AS end_dt
  FROM `health s`.`t1_ccw_cohort` c
  LEFT JOIN `health s`.`t1_cohort_full` f ON f.`人员编号` = c.`人员编号`
),
claims AS (
  SELECT c.pid, j.`lsh`, j.`结算日期` AS claim_dt, j.`结算类型（大类）` AS t1, j.`结算类型（小类）` AS t2,
    COALESCE(j.`总费用`, 0) AS all_cause_total_cost,
    COALESCE(j.`医保结算范围外自费（全自费和超限价自费）`, 0) + COALESCE(j.`分类自负（先行自负）`, 0) AS all_cause_self_paid_cost,
    REPLACE(TRIM(COALESCE(j.`统筹段统筹基金支付`, '')), ',', '') AS tc_pay,
    REPLACE(TRIM(COALESCE(j.`附加段附加基金支付`, '')), ',', '') AS fj_pay
  FROM cohort c
  JOIN `health s`.`cohort_结算记录` j
    ON j.`人员编号` = c.pid AND j.`结算日期` > c.start_dt AND j.`结算日期` <= c.end_dt AND j.`lsh` <> c.`index_lsh`
)
"""

SQL_CLAIMS = "WITH " + COHORT_CTE + """
SELECT cl.*,
  MAX(CASE WHEN dx.`诊断编码` LIKE 'I63%' THEN 1 ELSE 0 END) AS dx_stroke,
  MAX(CASE WHEN dx.`诊断编码` LIKE 'I60%' OR dx.`诊断编码` LIKE 'I61%' OR dx.`诊断编码` LIKE 'I62%' THEN 1 ELSE 0 END) AS dx_hem,
  MAX(CASE WHEN dx.`诊断编码` LIKE 'I21%' OR dx.`诊断编码` LIKE 'I22%' THEN 1 ELSE 0 END) AS dx_mi,
  MAX(CASE WHEN dx.`诊断编码` LIKE 'I50%' THEN 1 ELSE 0 END) AS dx_hhf
FROM claims cl
LEFT JOIN `health s`.`cohort_住院诊断记录` dx ON dx.`流水号` = cl.`lsh`
GROUP BY cl.pid, cl.lsh, cl.claim_dt, cl.t1, cl.t2, cl.all_cause_total_cost, cl.all_cause_self_paid_cost, cl.tc_pay, cl.fj_pay
"""

NAME_OAD = ["胰岛素", "二甲双胍", "格列", "阿卡波糖", "伏格列波糖", "米格列醇", "吡格列酮"]
NAME_CV = ["他汀", "阿司匹林", "氯吡格雷", "替格瑞洛", "华法林", "利伐沙班", "阿哌沙班", "达比加群", "依度沙班",
           "普利", "沙坦", "地平", "洛尔", "呋塞米", "托拉塞米", "螺内酯", "氢氯噻嗪"]
like = lambda names: " OR ".join(f"d.`明细项目名称` LIKE '%{n}%'" for n in names)
SQL_DRUGS = "WITH " + COHORT_CTE + f""",
codebook_flags AS (
  SELECT `drug_code`,
    MAX(CASE WHEN `drug_class` IN ('GLP1RA', 'SGLT2I') THEN 1 ELSE 0 END) AS is_study,
    MAX(CASE WHEN `drug_class` IN ('INSULIN', 'METFORMIN', 'SU', 'DPP4I', 'AGI', 'GLINIDE', 'TZD') THEN 1 ELSE 0 END) AS is_oad,
    MAX(CASE WHEN `drug_class` IN ('STATIN', 'ACEI', 'ARB', 'rivaroxaban', 'apixaban', 'dabigatran', 'edoxaban') THEN 1 ELSE 0 END) AS is_cv
  FROM `health s`.`tte_drug_codebook` GROUP BY `drug_code`
),
det AS (
  SELECT cl.`lsh`,
    COALESCE(d.`明细项目费用（医保范围内+范围外自费）`, 0) AS tot,
    COALESCE(d.`明细项目交易费用（=明细项目医保范围内费用-分类自负）`, 0) AS txn,
    CASE WHEN COALESCE(cb.is_study, 0) = 1 THEN 'study_drug'
         WHEN COALESCE(cb.is_oad, 0) = 1 OR {like(NAME_OAD)} THEN 'other_antidiabetic'
         WHEN COALESCE(cb.is_cv, 0) = 1 OR {like(NAME_CV)} THEN 'cv_prevention_drug'
         ELSE 'other_detail' END AS cls
  FROM claims cl
  JOIN `health s`.`cohort_明细记录` d ON d.`流水号` = cl.`lsh`
  LEFT JOIN codebook_flags cb ON cb.`drug_code` = d.`明细项目编码`
  WHERE NOT (cl.t1 = '住院急观' OR cl.t2 LIKE '%出院%' OR cl.t2 LIKE '%住院%' OR cl.t2 LIKE '%急观%')
)
SELECT `lsh`, cls, SUM(tot) AS tot, SUM(txn) AS txn FROM det
WHERE cls <> 'other_detail' GROUP BY `lsh`, cls
"""

NUM = re.compile(r"^-?[0-9]+(\.[0-9]+)?$")
num = lambda s: float(s) if s and NUM.match(s) else 0.0

conn = pymysql.connect(
    host=cfg["MYSQL_HOST"], port=int(cfg["MYSQL_PORT"]), user=cfg["MYSQL_USER"],
    password=cfg["MYSQL_PASSWORD"], database=cfg["MYSQL_DATABASE"], charset="utf8mb4",
    read_timeout=3600,
)
try:
    with conn.cursor() as cur:
        cur.execute(SQL_CLAIMS)
        cols = [d[0] for d in cur.description]
        claims = [dict(zip(cols, r)) for r in cur.fetchall()]
        cur.execute(SQL_DRUGS)
        drugs = {}
        for lsh, cls, tot, txn in cur.fetchall():
            drugs.setdefault(lsh, {})[cls] = (float(tot), float(txn))
finally:
    conn.close()

header = ["pid", "lsh", "claim_dt", "is_inpatient", "is_outpatient", "all_cause_total_cost", "all_cause_payer_cost",
          "all_cause_self_paid_cost", "event_hosp_class"] + [
    f"{k}_{m}_cost" for k in ("study_drug", "other_antidiabetic", "cv_prevention_drug") for m in ("total", "transaction", "self_paid")]
with open(OUT / EXT_FILE, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(header)
    for c in claims:
        t1, t2 = c["t1"] or "", c["t2"] or ""
        inp = int(t1 == "住院急观" or any(x in t2 for x in ("出院", "住院", "急观")))
        outp = int(t1 == "门急诊" or any(x in t2 for x in ("门诊", "急诊", "挂号")))
        cls = ("recurrent_stroke" if c["dx_stroke"] else "hemorrhagic_stroke" if c["dx_hem"] else
               "mi" if c["dx_mi"] else "hhf" if c["dx_hhf"] else "noncv_hosp") if inp else "non_inpatient"
        row = [c["pid"], c["lsh"], c["claim_dt"], inp, outp, float(c["all_cause_total_cost"]),
               num(c["tc_pay"]) + num(c["fj_pay"]), float(c["all_cause_self_paid_cost"]), cls]
        for k in ("study_drug", "other_antidiabetic", "cv_prevention_drug"):
            tot, txn = drugs.get(c["lsh"], {}).get(k, (0.0, 0.0))
            row += [tot, txn, tot - txn]
        w.writerow(row)
print(f"{EXT_FILE}: {len(claims)} claims; drug-detail claims {len(drugs)}")
