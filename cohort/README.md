# cohort/ — Cohort Construction and Data Export (SQL)

SQL scripts (MySQL) that build the study cohort and export analysis-ready datasets for downstream R scripts. Run in the order listed below.

---

## Execution Order and File Descriptions

| Step | File | Description | Manuscript use |
| ---- | ---- | ----------- | -------------- |
| 1 | `cohort_construction.sql` | Defines the study cohort: patients with acute ischemic stroke discharge who initiated GLP-1RA or SGLT2i within 30 days. Applies all inclusion and exclusion criteria. Produces the all-initiator base (n = 1,394) and flags initiators (n = 1,274). | Methods — Study population |
| 2 | `analysis_input_construction.sql` | Constructs the patient-level and calendar-interval analysis input table. Each row represents one patient-interval. Computes time-varying treatment status, censoring indicators, and covariate values used by all R scripts. | Methods — Statistical analysis |
| 3 | `cea_cost_panel_construction.sql` | Builds the longitudinal cost panel. Maps all insurance claims to cost components (study drug, other antidiabetic drugs, cardiovascular prevention drugs, stroke hospitalization, other cardiovascular hospitalization, non-cardiovascular hospitalization, outpatient/non-inpatient, patient-borne costs) by quarter for each patient. | Methods — Cost measurement |
| 4 | `export_cost_panel_for_r.sql` | Exports the cost panel to a flat file for import into the CEA bootstrap scripts (`cea_bootstrap_primary.R`). | — |
| 5 | `export_event_counts_for_r.sql` | Exports recurrent ischemic stroke and MACE-H event counts, dates, and follow-up timing for use in effectiveness and QALY analyses. | — |
| 6 | `export_hdps_candidates_for_r.sql` | Exports high-dimensional propensity score candidate variables (empirical covariates derived from prior claims) for use in hdPS sensitivity analyses. | eTable 7 |
| 7 | `export_flow_counts_for_figure1.sql` | Extracts patient counts at each inclusion/exclusion step for the study flow diagram. | Figure 1 |
| 8 | `negative_control_outcome_screen.sql` | Identifies negative-control outcome events (accidental injury hospitalizations) within the cohort follow-up period, for residual confounding assessment. | eTable 7 |

---

## Notes

- All scripts target a MySQL database. Reserved words and Chinese-character field names are backtick-quoted.
- Scripts 1–2 must be run before any R analysis script.
- Scripts 3–5 must be run before `cea_bootstrap_primary.R`.
- Script 6 must be run before `hdps_iptw_sensitivity.R` and `hdps_iptw_ipcw_sensitivity.R`.

---

---

# 中文说明

## cohort/ — 队列建立与数据导出（SQL）

本文件夹包含用于构建研究队列并为下游 R 脚本导出分析数据集的 MySQL 脚本，请按下列顺序执行。

---

## 执行顺序与文件说明

| 步骤 | 文件 | 说明 | 对应稿件位置 |
| ---- | ---- | ---- | ------------ |
| 1 | `cohort_construction.sql` | 定义研究队列：筛选急性缺血性卒中出院后30天内启动GLP-1RA或SGLT2i的患者，应用全部纳入/排除标准，生成全体启动者基础队列（n = 1,394），并标记单类别启动者（n = 1,274） | 方法 — 研究人群 |
| 2 | `analysis_input_construction.sql` | 构建患者水平与日历区间水平的分析输入表，每行代表一个患者-区间，计算时变治疗状态、截尾指示变量及所有 R 脚本所需的协变量值 | 方法 — 统计分析 |
| 3 | `cea_cost_panel_construction.sql` | 构建纵向费用面板，将所有医保理赔按费用组成（研究药物、其他降糖药、心血管预防药物、卒中复发住院、其他心血管住院、非心血管住院、门诊/非住院、患者自费）逐季度分配至每位患者 | 方法 — 费用测量 |
| 4 | `export_cost_panel_for_r.sql` | 将费用面板导出为平面文件，供 CEA Bootstrap 脚本（`cea_bootstrap_primary.R`）导入 | — |
| 5 | `export_event_counts_for_r.sql` | 导出复发性缺血性卒中与 MACE-H 事件计数、发生日期及随访时间，用于有效性与 QALY 分析 | — |
| 6 | `export_hdps_candidates_for_r.sql` | 导出高维倾向评分候选变量（来源于历史理赔的经验性协变量），用于 hdPS 敏感性分析 | eTable 7 |
| 7 | `export_flow_counts_for_figure1.sql` | 提取各纳入/排除步骤的患者计数，用于生成研究流程图 | Figure 1 |
| 8 | `negative_control_outcome_screen.sql` | 在队列随访期内识别阴性对照结局事件（意外伤害住院），用于评估残余混杂 | eTable 7 |

---

## 注意事项

- 所有脚本针对 MySQL 数据库，保留字及中文字段名均使用反引号标注。
- 脚本 1–2 必须在运行任何 R 分析脚本前完成。
- 脚本 3–5 必须在运行 `cea_bootstrap_primary.R` 前完成。
- 脚本 6 必须在运行 `hdps_iptw_sensitivity.R` 与 `hdps_iptw_ipcw_sensitivity.R` 前完成。
