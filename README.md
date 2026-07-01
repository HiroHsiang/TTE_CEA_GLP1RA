# GLP-1RA vs SGLT2i in Post-Stroke Type 2 Diabetes: Analysis Code

This repository contains the statistical analysis code for the manuscript:

"Comparative Effectiveness and Cost-Effectiveness of GLP-1 Receptor Agonists versus SGLT2 Inhibitors in Patients with Post-Stroke Type 2 Diabetes: A Target Trial Emulation"

---

## Study Overview

- **Design**: Target trial emulation using a real-world administrative claims database
- **Population**: initiators of GLP-1RA or SGLT2i within 30 days of acute ischemic stroke discharge (n = 1,274; GLP-1RA n = 183, SGLT2i n = 1,091)
- **Primary outcome**: Recurrent ischemic stroke at 12 months
- **Economic outcome**: Incremental cost per QALY gained (ICER), payer perspective, 12-month time horizon
- **Causal model**: Stabilized IPTW (treatment-policy estimand) × IPCW (administrative censoring)
- **Implementation**: R 4.4.0

---

## Repository Structure

```text
├── clinical/          # Clinical effectiveness analyses (R)
├── cea/               # Cost-effectiveness analyses and engines (R)
├── diagnostics/       # Weight diagnostics and descriptive analyses (R)
└── figures/           # Figure and table generation scripts (R/Python)
```

Each subfolder contains its own `README.md` with a file-level description.

---

## clinical/

Clinical effectiveness analyses using IPTW × IPCW weighted Cox regression.

| File | Description | Manuscript use |
|------|-------------|----------------|
| `iptw_ipcw_primary.R` | **Primary analysis**: stabilized IPTW × IPCW Cox, n = 1,274. Outputs HR for recurrent ischemic stroke and MACE-H. | Table 3, main results |
| `pp_cross_class_ipcw.R` | Per-protocol sensitivity: IPCW for post-window cross-class drug initiation | eTable 7 |
| `iptw_ipcw_trim025_sensitivity.R` | Stricter weight trimming (P2.5–P97.5) sensitivity analysis | eTable 7 |
| `iptw_only_diagnostic.R` | IPTW-only analysis (no IPCW) as a diagnostic for administrative censoring assumption | eTable 7 |
| `landmark_30d_iptw_ipcw.R` | 30-day landmark analysis to exclude early-switchers | eTable 7 |
| `psm_sensitivity.R` | Conventional 1:1 propensity score matching (177 matched pairs) | eTable 7 |
| `hdpsm_sensitivity.R` | High-dimensional propensity score matching (hdPSM, 163 pairs) | eTable 7 |
| `hdps_iptw_sensitivity.R` | High-dimensional PS IPTW (hdPS-IPTW) | eTable 7 |
| `hdps_iptw_ipcw_sensitivity.R` | hdPS IPTW × IPCW | eTable 7 |
| `negative_control_outcome.R` | Negative-control outcome screening (accidental injury) | eTable 7 |

---

## cea/

Cost-effectiveness analysis. The three `*_engine.R` files are sourced internally by the bootstrap script and are not run directly.

| File | Description | Manuscript use |
|------|-------------|----------------|
| `qaly_engine.R` | QALY calculation engine: three-state utility model (stable post-stroke / acute recurrent stroke / chronic post-recurrent) | Sourced by `joint_cea_bootstrap_engine.R` |
| `joint_cea_bootstrap_engine.R` | Joint cost and QALY bootstrap engine (1,000 nonparametric resamples) | Sourced by `cea_bootstrap_primary.R` |
| `ceac_engine.R` | Cost-effectiveness acceptability curve (CEAC) and incremental net benefit (INB) engine | Sourced by `ceac_wtp.R` |
| `cea_bootstrap_primary.R` | **Primary CEA**: runs joint bootstrap, outputs ICER, NMB, CE plane coordinates | Table 4, Figure 3 |
| `ceac_wtp.R` | Generates CEAC and INB at WTP = CNY 199,330/QALY (2× per-capita GDP) | Figure 3 |
| `utility_sensitivity.R` | Utility ±10% one-way sensitivity analysis | eTable 6 |
| `cea_weight_trim025_sensitivity.R` | CEA with P2.5–P97.5 weight trimming | eTable 6 |
| `cea_sensitivity_summary.R` | Compiles all CEA sensitivity scenario results into a single summary table | eTable 6 |
| `cea_figures.R` | Produces CE plane and CEAC figures for all sensitivity scenarios | eTable 6, supplementary figures |

---

## diagnostics/

Weight diagnostics and descriptive summaries.

| File | Description | Manuscript use |
|------|-------------|----------------|
| `weight_diagnostics.R` | Computes IPTW, IPCW, and composite weight summaries: mean, max, ESS, trimming proportions | eTable 2 |
| `early_dual_initiator_descriptive.R` | Descriptive statistics for early dual initiators (n = 120) excluded from causal analysis | eTable 11 |
| `on_treatment_pdc_descriptive.R` | On-treatment persistence: proportion of days covered (PDC), cross-class use, any-target-class coverage | eTable 10 |
| `sensitivity_hr_summary.R` | Compiles HR and 95% CI from all clinical sensitivity analyses into a forest-plot-ready table | eTable 7 |

---

## figures/

Figure and table generation scripts.

| File | Language | Description | Manuscript use |
|------|----------|-------------|----------------|
| `build_figure2.py` | Python | Multi-panel Figure 2: key 12-month clinical and economic results | Figure 2 |
| `weighted_km_curves.R` | R | IPTW-weighted Kaplan–Meier and cumulative incidence curves | Figure 2, eFigure 3 |
| `baseline_characteristics_table.R` | R | Weighted and unweighted baseline characteristics by treatment arm | Table 2 |
| `ps_overlap_plot.R` | R | Propensity score overlap mirror density plot | eFigure 1 |
| `weight_distribution_plot.R` | R | Distribution of IPTW, IPCW, and composite weights | eFigure 2 |
| `sensitivity_forest_plot.R` | R | Forest plot of HR across all clinical sensitivity analyses | eFigure |
| `ipcw_balance_over_time_plot.R` | R | Covariate balance (SMD) over follow-up intervals after IPCW | eFigure |

---

## Data Availability

The underlying patient-level data are derived from a provincial administrative health insurance database and cannot be shared due to patient privacy regulations. Aggregated results are reported in the manuscript tables and supplementary materials.

---

## Dependencies

**R packages** (R ≥ 4.4.0): `survival`, `WeightIt`, `cobalt`, `sandwich`, `boot`, `ggplot2`, `data.table`, `tidyverse`

**Python packages**: `python-docx`, `matplotlib`, `pandas`

---

## Citation

> [Citation to be added upon acceptance]

---

## License

Code is released under the MIT License.

---

---

# 中文说明

## 卒中后2型糖尿病患者中GLP-1RA与SGLT2i对比：分析代码

本仓库包含以下论文的统计分析代码：

"卒中后2型糖尿病患者中GLP-1受体激动剂与SGLT2抑制剂的比较效果与卫生经济学评估：目标试验模拟研究"

---

## 研究概述（中文）

- **设计**：基于真实世界医保理赔数据库的目标试验模拟
- **研究人群**：急性缺血性卒中出院后30天内单一启动GLP-1RA或SGLT2i的患者（n = 1,274；GLP-1RA n = 183，SGLT2i n = 1,091）
- **主要结局**：12个月内复发性缺血性卒中
- **经济学结局**：每获得1个QALY的增量成本（ICER），支付方视角，12个月时间跨度
- **因果模型**：稳定化IPTW（治疗策略估计量）× IPCW（行政截尾）
- **实现语言**：R 4.4.0

---

## 仓库结构（中文）

```text
├── clinical/          # 临床有效性分析（R）
├── cea/               # 卫生经济学分析与计算引擎（R）
├── diagnostics/       # 权重诊断与描述性分析（R）
└── figures/           # 图表生成脚本（R/Python）
```

每个子文件夹内均有独立的 `README.md`，说明各文件的具体作用。

---

## clinical/ — 临床有效性分析

基于 IPTW × IPCW 加权 Cox 回归的临床有效性分析。

| 文件 | 说明 | 对应稿件位置 |
|------|------|-------------|
| `iptw_ipcw_primary.R` | **主分析**：稳定化 IPTW × IPCW Cox 回归，n = 1,274，输出复发性缺血性卒中与 MACE-H 的 HR | 正文 Table 3 |
| `pp_cross_class_ipcw.R` | 符合方案敏感性分析：对窗口期后跨类别用药的 IPCW 校正 | eTable 7 |
| `iptw_ipcw_trim025_sensitivity.R` | 更严格的权重截断（P2.5–P97.5）敏感性分析 | eTable 7 |
| `iptw_only_diagnostic.R` | 仅使用 IPTW（无 IPCW）的诊断性分析，用于验证行政截尾假设 | eTable 7 |
| `landmark_30d_iptw_ipcw.R` | 30天界标分析，排除早期换药患者 | eTable 7 |
| `psm_sensitivity.R` | 传统1:1倾向评分匹配（177对） | eTable 7 |
| `hdpsm_sensitivity.R` | 高维倾向评分匹配（hdPSM，163对） | eTable 7 |
| `hdps_iptw_sensitivity.R` | 高维倾向评分 IPTW（hdPS-IPTW） | eTable 7 |
| `hdps_iptw_ipcw_sensitivity.R` | hdPS IPTW × IPCW | eTable 7 |
| `negative_control_outcome.R` | 阴性对照结局筛查（意外伤害），用于评估残余混杂 | eTable 7 |

---

## cea/ — 卫生经济学分析

卫生经济学分析。三个 `*_engine.R` 文件由 Bootstrap 脚本内部调用，不需要单独运行。

| 文件 | 说明 | 对应稿件位置 |
|------|------|-------------|
| `qaly_engine.R` | QALY 计算引擎：三状态效用模型（卒中后稳定期 / 复发急性期 / 复发慢性期） | 由 `joint_cea_bootstrap_engine.R` 调用 |
| `joint_cea_bootstrap_engine.R` | 费用与 QALY 联合 Bootstrap 引擎（1,000次非参数重抽样） | 由 `cea_bootstrap_primary.R` 调用 |
| `ceac_engine.R` | 成本效果可接受曲线（CEAC）与增量净效益（INB）计算引擎 | 由 `ceac_wtp.R` 调用 |
| `cea_bootstrap_primary.R` | **主 CEA 分析**：运行联合 Bootstrap，输出 ICER、NMB 及成本效果平面坐标 | 正文 Table 4，Figure 3 |
| `ceac_wtp.R` | 生成 CEAC 及 WTP = 19.9万元/QALY（2倍人均GDP）下的 INB | Figure 3 |
| `utility_sensitivity.R` | 效用值 ±10% 单因素敏感性分析 | eTable 6 |
| `cea_weight_trim025_sensitivity.R` | P2.5–P97.5 权重截断下的 CEA 敏感性分析 | eTable 6 |
| `cea_sensitivity_summary.R` | 汇总所有 CEA 敏感性情景结果至单一表格 | eTable 6 |
| `cea_figures.R` | 生成各敏感性情景的成本效果平面图与 CEAC 图 | eTable 6，补充图 |

---

## diagnostics/ — 权重诊断与描述性分析

| 文件 | 说明 | 对应稿件位置 |
|------|------|-------------|
| `weight_diagnostics.R` | 计算 IPTW、IPCW 及复合权重的均值、最大值、有效样本量（ESS）及截断比例 | eTable 2 |
| `early_dual_initiator_descriptive.R` | 早期双联启动患者（n = 120，已从因果分析中排除）的描述性统计 | eTable 11 |
| `on_treatment_pdc_descriptive.R` | 在治依从性描述：PDC、跨类别用药、任意目标类别覆盖情况 | eTable 10 |
| `sensitivity_hr_summary.R` | 汇总所有临床敏感性分析的 HR 及95% CI，用于生成森林图数据 | eTable 7 |

---

## figures/ — 图表生成脚本

| 文件 | 语言 | 说明 | 对应稿件位置 |
|------|------|------|-------------|
| `build_figure2.py` | Python | 多面板 Figure 2：12个月临床与经济主要结果 | Figure 2 |
| `weighted_km_curves.R` | R | IPTW 加权 Kaplan–Meier 与累积发生率曲线 | Figure 2，eFigure 3 |
| `baseline_characteristics_table.R` | R | 加权与未加权基线特征（按治疗组） | Table 2 |
| `ps_overlap_plot.R` | R | 倾向评分重叠镜像密度图 | eFigure 1 |
| `weight_distribution_plot.R` | R | IPTW、IPCW 及复合权重分布图 | eFigure 2 |
| `sensitivity_forest_plot.R` | R | 各临床敏感性分析 HR 森林图 | eFigure |
| `ipcw_balance_over_time_plot.R` | R | IPCW 后随访各区间内的协变量均衡性（SMD）变化图 | eFigure |

---

## 数据可及性

原始患者个体数据来源于省级医保行政数据库，因患者隐私法规限制，无法对外共享。汇总分析结果已报告于论文正文表格及补充材料中。

---

## 依赖包

**R 包**（R ≥ 4.4.0）：`survival`、`WeightIt`、`cobalt`、`sandwich`、`boot`、`ggplot2`、`data.table`、`tidyverse`

**Python 包**：`python-docx`、`matplotlib`、`pandas`

---

## 引用（中文）

> 接受后补充引用信息

---

## 许可证（中文）

代码以 MIT 许可证发布。
