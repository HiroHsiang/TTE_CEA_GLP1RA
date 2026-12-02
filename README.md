# GLP-1RA vs SGLT2i after ischaemic stroke in type 2 diabetes: analysis code

Analysis code for the manuscript:

"Real-World Cost-Effectiveness of GLP-1 Receptor Agonists versus SGLT2 Inhibitors after Ischemic Stroke in Type 2 Diabetes in China: A Target Trial Emulation"

The repository contains the code of the **revised analysis** (first revision) and, for transparency, the code of the analysis as originally submitted.

---

## Study design (revised analysis)

- **Design**: target trial emulation with an embedded patient-level cost-effectiveness analysis, using health insurance claims from S Province, China (2021–2024)
- **Population**: adults with type 2 diabetes discharged after acute ischaemic stroke who initiated a GLP-1RA or an SGLT2i within 30 days after discharge (new users)
- **Time zero**: date of the first GLP-1RA or SGLT2i dispensing; arm = class dispensed first; same-day dispensing of both classes excluded; patients must be alive, observable and event-free on day 0
- **Outcomes**: recurrent ischaemic stroke (primary clinical outcome) and hospitalization-based MACE; contiguous inpatient stays merged; 7-day clean period after the index episode
- **Clinical estimands**: 12- and 24-month IPTW-weighted cumulative incidence and risk difference (treatment policy); hazard ratios as secondary estimates
- **Economic evaluation**: disease-relevant direct medical cost and QALYs (three-state utility model) over 12 months (primary) and 24 months (extended, 4.5% discounting); stabilized IPTW × quarterly IPCW; 1,000 patient-level bootstrap replicates with all weighting models re-estimated; willingness to pay 199,330 CNY per QALY (2× GDP per capita)

---

## Repository structure

```text
analysis/
├── 04_covariates/                    # Medical Intensity Index (claims-based stroke-severity proxy), SQL
├── 07_t1_glp1ra_vs_sglt2i/           # Upstream cohort and cost-panel SQL; estimation engine (R) sourced by the revision
└── 08_her_revision/                  # Revised analysis pipeline — start here (see its README)
    ├── py/                           # Read-only data exports; Figures 1–2
    └── R/                            # Shared core, clinical, CEA, sensitivity analyses, tables, Figures 3–4
archive/
└── original_submission/              # Code of the analysis as originally submitted (time zero at discharge)
```

The run order, the changes from the original submission and the software requirements are described in [`analysis/08_her_revision/README.md`](analysis/08_her_revision/README.md).

---

## Data availability

The patient-level data come from a provincial health insurance database and cannot be shared because of privacy regulations. No patient-level data, intermediate files or outputs are included. Database connection settings are read at run time from a local configuration file that is not part of this repository.

---

## Citation

> [Citation to be added upon acceptance]

## License

Code is released under the MIT License.

---

# 中文说明

本仓库为以下论文的分析代码：《中国 2 型糖尿病患者缺血性卒中后 GLP-1 受体激动剂与 SGLT2 抑制剂的真实世界成本效果：目标试验模拟》。仓库包含**修回后的分析代码**，并保留原投稿版本的代码以示透明。

**修回设计要点**：零点为出院后 30 天内首次取到 GLP-1RA 或 SGLT2i 的日期；按首次取到的药物类别分组，同日取两类药者排除；要求零点时存活、可观测且未发生结局事件。结局为复发缺血性卒中和基于住院的 MACE；连续住院合并，指数住院后设 7 天清洁期。临床结局主报 12 个月和 24 个月 IPTW 加权累积发生率及风险差，HR 为次要估计。经济学评价采用疾病相关直接医疗成本和三状态 QALY 模型，主时间窗 12 个月，延长时间窗 24 个月（贴现率 4.5%）；稳定化 IPTW × 季度 IPCW；1,000 次患者层面 bootstrap，每次重抽样都重新估计全部加权模型。

**目录**：`analysis/08_her_revision/` 是修回流水线（从这里开始，运行顺序见其 README）；`analysis/07_t1_glp1ra_vs_sglt2i/` 是上游队列与成本 SQL 以及被调用的估计引擎；`analysis/04_covariates/` 是医疗强度指数（MII）SQL；`archive/original_submission/` 是原投稿版本代码（零点为出院日）。

**数据可及性**：个体数据来自省级医保数据库，因隐私规定不能公开；仓库不含任何个体数据、中间文件或结果文件。数据库连接参数在运行时从本地配置文件读取，该文件不在仓库中。

代码以 MIT 许可证发布。
