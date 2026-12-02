"""HER revision -- read-only export of inputs for sensitivity analyses.

Outputs (analysis/08_her_revision/data/, patient-level -- never commit):
  target_dispensing_post_discharge.csv  all GLP-1RA / SGLT2i dispensing dates after
                                        discharge (per-protocol cross-class censoring)
  index_severity.csv                    MII components, index length of stay and index
                                        hospitalization cost (tte_severity_proxy)
"""
import csv
import json
import pathlib

import pymysql

HERE = pathlib.Path(__file__).resolve()
OUT = HERE.parents[1] / "data"
MCP = next(p / ".mcp.json" for p in HERE.parents if (p / ".mcp.json").exists())
cfg = json.loads(MCP.read_text(encoding="utf-8"))["mcpServers"]["mysql"]["env"]

SQL_DISP = """
SELECT g.`pid`, 'GLP1RA' AS drug_class, g.`claim_dt` FROM `health s`.`t1_ccw_glp1ra_claims_post_t0` g
UNION ALL
SELECT s.`pid`, 'SGLT2I' AS drug_class, s.`claim_dt` FROM `health s`.`t1_ccw_sglt2i_claims_post_t0` s
"""

SQL_SEV = """
SELECT c.`人员编号` AS pid, p.`index_los`, p.`total_cost` AS index_total_cost, p.`los_q4`, p.`cost_q4`,
       p.`sev_coma`, p.`sev_aphasia`, p.`sev_dysarthria`, p.`sev_dysphagia`, p.`sev_aspiration_pneumonia`,
       p.`sev_hemiplegia`, p.`sev_resp_failure`, p.`sev_urinary`, p.`proc_tracheotomy`, p.`proc_ventilation`,
       p.`proc_ngt`, p.`proc_foley`, p.`drug_mannitol`, p.`drug_albumin`, p.`mii_score`, p.`mii_group`
FROM `health s`.`t1_ccw_cohort` c
LEFT JOIN `health s`.`tte_severity_proxy` p
  ON p.`人员编号` = c.`人员编号` AND p.`index_lsh` = c.`index_lsh`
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
        dump(cur, SQL_DISP, "target_dispensing_post_discharge.csv")
        dump(cur, SQL_SEV, "index_severity.csv")
finally:
    conn.close()
