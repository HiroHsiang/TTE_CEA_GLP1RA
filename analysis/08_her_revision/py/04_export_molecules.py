"""HER revision -- read-only export of the molecule(s) dispensed at time zero.

For every cohort member: active ingredient(s) of the assigned class dispensed on the
first-dispensing date (time zero). Output: analysis/08_her_revision/data/t0_molecules.csv
"""
import csv
import json
import pathlib

import pymysql

HERE = pathlib.Path(__file__).resolve()
OUT = HERE.parents[1] / "data"
MCP = next(p / ".mcp.json" for p in HERE.parents if (p / ".mcp.json").exists())
cfg = json.loads(MCP.read_text(encoding="utf-8"))["mcpServers"]["mysql"]["env"]

EN = {"司美格鲁肽": "Semaglutide", "利拉鲁肽": "Liraglutide", "度拉糖肽": "Dulaglutide",
      "洛塞那肽": "Polyethylene glycol loxenatide", "艾塞那肽": "Exenatide", "贝那鲁肽": "Beinaglutide",
      "利司那肽": "Lixisenatide", "达格列净": "Dapagliflozin", "恩格列净": "Empagliflozin",
      "卡格列净": "Canagliflozin", "艾托格列净": "Ertugliflozin", "恒格列净": "Henagliflozin",
      "脯氨酸恒格列净": "Henagliflozin", "托格列净": "Tofogliflozin"}

SQL = """
SELECT DISTINCT c.`人员编号` AS pid, cb.`drug_class`, cb.`active_ingredient`
FROM `health s`.`t1_ccw_cohort` c
JOIN `health s`.`cohort_结算记录` s ON s.`人员编号` = c.`人员编号` AND s.`结算日期` = c.`actual_drug_dt`
JOIN `health s`.`cohort_明细记录` d ON d.`流水号` = s.`lsh`
JOIN `health s`.`tte_drug_codebook` cb ON cb.`drug_code` = d.`明细项目编码`
WHERE cb.`drug_class` IN ('GLP1RA', 'SGLT2I')
"""

conn = pymysql.connect(host=cfg["MYSQL_HOST"], port=int(cfg["MYSQL_PORT"]), user=cfg["MYSQL_USER"],
                       password=cfg["MYSQL_PASSWORD"], database=cfg["MYSQL_DATABASE"], charset="utf8mb4",
                       read_timeout=1800)
try:
    with conn.cursor() as cur:
        cur.execute(SQL)
        rows = cur.fetchall()
finally:
    conn.close()
with open(OUT / "t0_molecules.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["pid", "drug_class", "molecule"])
    for pid, cls, ing in rows:
        w.writerow([pid, cls, EN.get(ing, ing)])
print(f"t0_molecules.csv: {len(rows)} rows")
