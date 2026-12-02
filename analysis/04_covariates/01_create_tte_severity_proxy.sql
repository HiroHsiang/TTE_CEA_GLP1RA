/*
Purpose:
  Create `health s`.`tte_severity_proxy` for index-admission stroke severity proxies and acute-treatment proxies.

Input tables:
  `health s`.`naogeng_index_event`
  `health s`.`cohort_住院诊断记录`
  `health s`.`cohort_住院手术记录`
  `health s`.`cohort_明细记录`
  `health s`.`cohort_结算记录`

Output:
  `health s`.`tte_severity_proxy`

Notes:
  - All variables are extracted within the index admission only (`index_lsh`).
  - Cohort-compressed source tables are used where available to reduce scanning without changing the proxy definitions.
  - Diagnosis matching uses raw-code prefix patterns to accommodate dotted and locally-extended ICD encodings (for example `R47.000x001`).
  - Procedure matching uses both code prefix and name keyword, following `stroke_severity_proxy_spec.md`.
  - Acute-treatment expansion keeps cerebrovascular endovascular rescue/recanalization terms but avoids broad non-cerebral stent / angioplasty labels.
  - Thrombolytic-drug matching prefers exact reimbursement item codes from `医保项目_统一字典`, with detail-name keywords as a fallback.
  - NGT and Foley proxies combine procedure-table signals with detail-record keyword signals because these actions are often billed outside the procedure table.
  - `proc_thrombectomy` and `drug_tpa` are kept as separate covariates and excluded from MII by design.
  - `sev_pressure_ulcer` is retained as a supplementary/sensitivity covariate and is not included in MII.
*/

DROP TABLE IF EXISTS `health s`.`tte_severity_proxy`;

CREATE TABLE `health s`.`tte_severity_proxy` AS
WITH
index_event AS (
  SELECT
    `人员编号`,
    `index_lsh`,
    `index_dt`,
    `index_discharge_dt`,
    `index_los`
  FROM `health s`.`naogeng_index_event`
),
dx_agg AS (
  SELECT
    ie.`人员编号`,
    ie.`index_lsh`,
    MAX(CASE WHEN dx.`诊断编码` LIKE 'R40%' THEN 1 ELSE 0 END) AS sev_coma,
    MAX(CASE WHEN dx.`诊断编码` LIKE 'R47.0%' THEN 1 ELSE 0 END) AS sev_aphasia,
    MAX(CASE WHEN dx.`诊断编码` LIKE 'R47.1%' THEN 1 ELSE 0 END) AS sev_dysarthria,
    MAX(CASE
      WHEN dx.`诊断编码` LIKE 'R13%'
        OR dx.`诊断编码` LIKE 'I69.391%'
      THEN 1 ELSE 0 END) AS sev_dysphagia,
    MAX(CASE WHEN dx.`诊断编码` LIKE 'J69.0%' THEN 1 ELSE 0 END) AS sev_aspiration_pneumonia,
    MAX(CASE WHEN dx.`诊断编码` LIKE 'G81%' OR dx.`诊断编码` LIKE 'G83%' THEN 1 ELSE 0 END) AS sev_hemiplegia,
    MAX(CASE WHEN dx.`诊断编码` LIKE 'J96%' THEN 1 ELSE 0 END) AS sev_resp_failure,
    MAX(CASE WHEN dx.`诊断编码` LIKE 'R32%' OR dx.`诊断编码` LIKE 'R33%' THEN 1 ELSE 0 END) AS sev_urinary,
    MAX(CASE WHEN dx.`诊断编码` LIKE 'L89%' THEN 1 ELSE 0 END) AS sev_pressure_ulcer,
    MAX(CASE
      WHEN dx.`诊断编码` LIKE 'R41.3%'
        OR dx.`诊断编码` LIKE 'R41.4%'
        OR dx.`诊断编码` LIKE 'G46.3%'
      THEN 1 ELSE 0 END) AS sev_neglect
  FROM index_event ie
  LEFT JOIN `health s`.`cohort_住院诊断记录` dx
    ON dx.`流水号` = ie.`index_lsh`
  GROUP BY ie.`人员编号`, ie.`index_lsh`
),
proc_agg AS (
  SELECT
    ie.`人员编号`,
    ie.`index_lsh`,
    MAX(CASE
      WHEN pr.`手术编码` LIKE '31.1%'
        OR pr.`手术编码` LIKE '31.21%'
        OR pr.`手术编码` LIKE '31.29%'
        OR pr.`手术名称` LIKE '%气管切开%'
        OR pr.`手术名称` LIKE '%气管造口%'
      THEN 1 ELSE 0 END) AS proc_tracheotomy,
    MAX(CASE
      WHEN pr.`手术编码` LIKE '96.70%'
        OR pr.`手术编码` LIKE '96.71%'
        OR pr.`手术编码` LIKE '96.72%'
        OR pr.`手术名称` LIKE '%机械通气%'
        OR pr.`手术名称` LIKE '%呼吸机%'
        OR pr.`手术名称` LIKE '%辅助通气%'
      THEN 1 ELSE 0 END) AS proc_ventilation,
    MAX(CASE
      WHEN pr.`手术编码` LIKE '96.07%'
        OR pr.`手术编码` LIKE '96.6%'
        OR pr.`手术名称` LIKE '%鼻胃管%'
        OR pr.`手术名称` LIKE '%胃管置入%'
        OR pr.`手术名称` LIKE '%鼻饲%'
      THEN 1 ELSE 0 END) AS proc_ngt,
    MAX(CASE
      WHEN pr.`手术编码` LIKE '57.94%'
        OR pr.`手术编码` LIKE '57.17%'
        OR pr.`手术名称` LIKE '%导尿%'
        OR pr.`手术名称` LIKE '%留置导尿%'
        OR pr.`手术名称` LIKE '%尿管%'
      THEN 1 ELSE 0 END) AS proc_foley,
    MAX(CASE
      WHEN pr.`手术编码` LIKE '39.74%'
        OR pr.`手术编码` LIKE '39.79%'
        OR pr.`手术编码` LIKE '39.75%'
        OR pr.`手术名称` LIKE '%取栓%'
        OR pr.`手术名称` LIKE '%血管内治疗%'
        OR pr.`手术名称` LIKE '%支架取栓%'
        OR pr.`手术名称` LIKE '%机械取栓%'
        OR pr.`手术名称` LIKE '%导管取栓%'
        OR pr.`手术名称` LIKE '%导管抽吸%'
        OR pr.`手术名称` LIKE '%抽吸取栓%'
        OR pr.`手术名称` LIKE '%血栓去除%'
        OR pr.`手术名称` LIKE '%Solitaire%'
        OR pr.`手术名称` LIKE '%Trevo%'
        OR pr.`手术名称` LIKE '%颅内动脉再通%'
        OR (
          (
            pr.`手术名称` LIKE '%颅内动脉%'
            OR pr.`手术名称` LIKE '%大脑中动脉%'
            OR pr.`手术名称` LIKE '%大脑前动脉%'
            OR pr.`手术名称` LIKE '%基底动脉%'
            OR pr.`手术名称` LIKE '%颈动脉%'
            OR pr.`手术名称` LIKE '%椎动脉%'
          )
          AND (
            pr.`手术名称` LIKE '%支架置入%'
            OR pr.`手术名称` LIKE '%球囊扩张成形%'
          )
        )
      THEN 1 ELSE 0 END) AS proc_thrombectomy,
    MAX(CASE
      WHEN pr.`手术编码` LIKE '01.24%'
        OR pr.`手术编码` LIKE '01.25%'
        OR pr.`手术名称` LIKE '%去骨瓣%'
        OR pr.`手术名称` LIKE '%减压颅骨%'
      THEN 1 ELSE 0 END) AS proc_decompressive_crani
  FROM index_event ie
  LEFT JOIN `health s`.`cohort_住院手术记录` pr
    ON pr.`流水号` = ie.`index_lsh`
  GROUP BY ie.`人员编号`, ie.`index_lsh`
),
thrombolytic_item_code AS (
  SELECT DISTINCT
    d.`编码` AS item_code
  FROM `health s`.`医保项目_统一字典` d
  WHERE d.`中西药标志` = '西药'
    AND (
      d.`通用名` LIKE '%阿替普酶%'
      OR d.`通用名` LIKE '%尿激酶%'
      OR d.`通用名` LIKE '%重组人尿激酶原%'
      OR d.`通用名` LIKE '%替奈普酶%'
      OR d.`通用名` LIKE '%瑞替普酶%'
      OR d.`商品名` LIKE '%爱通立%'
      OR d.`商品名` LIKE '%普佑克%'
      OR d.`商品名` LIKE '%阿替普酶%'
      OR d.`商品名` LIKE '%尿激酶%'
      OR d.`商品名` LIKE '%重组人尿激酶原%'
      OR d.`商品名` LIKE '%替奈普酶%'
      OR d.`商品名` LIKE '%瑞替普酶%'
    )
),
drug_agg AS (
  SELECT
    ie.`人员编号`,
    ie.`index_lsh`,
    MAX(CASE
      WHEN tic.item_code IS NOT NULL
        OR dt.`明细项目名称` LIKE '%阿替普酶%'
        OR dt.`明细项目名称` LIKE '%rt-PA%'
        OR dt.`明细项目名称` LIKE '%rtPA%'
        OR dt.`明细项目名称` LIKE '%爱通立%'
        OR dt.`明细项目名称` LIKE '%尿激酶%'
        OR dt.`明细项目名称` LIKE '%重组人尿激酶原%'
        OR dt.`明细项目名称` LIKE '%普佑克%'
        OR dt.`明细项目名称` LIKE '%替奈普酶%'
        OR dt.`明细项目名称` LIKE '%瑞替普酶%'
      THEN 1 ELSE 0 END) AS drug_tpa,
    MAX(CASE WHEN dt.`明细项目名称` LIKE '%甘露醇%' THEN 1 ELSE 0 END) AS drug_mannitol,
    MAX(CASE WHEN dt.`明细项目名称` LIKE '%阿司匹林%' THEN 1 ELSE 0 END) AS drug_antiplatelet_aspirin,
    MAX(CASE WHEN dt.`明细项目名称` LIKE '%氯吡格雷%' THEN 1 ELSE 0 END) AS drug_antiplatelet_clopidogrel,
    MAX(CASE WHEN dt.`明细项目名称` LIKE '%替格瑞洛%' THEN 1 ELSE 0 END) AS drug_antiplatelet_ticagrelor,
    MAX(CASE
      WHEN dt.`明细项目名称` LIKE '%华法林%'
        OR dt.`明细项目名称` LIKE '%利伐沙班%'
        OR dt.`明细项目名称` LIKE '%达比加群%'
        OR dt.`明细项目名称` LIKE '%阿哌沙班%'
      THEN 1 ELSE 0 END) AS drug_anticoag,
    MAX(CASE
      WHEN dt.`明细项目名称` LIKE '%人血白蛋白%'
      THEN 1 ELSE 0 END) AS drug_albumin,
    MAX(CASE
      WHEN dt.`明细项目名称` LIKE '%白蛋白%'
      THEN 1 ELSE 0 END) AS drug_albumin_broad,
    MAX(CASE
      WHEN dt.`明细项目名称` LIKE '%鼻饲%'
        OR dt.`明细项目名称` LIKE '%胃管%'
        OR dt.`明细项目名称` LIKE '%肠内营养%'
      THEN 1 ELSE 0 END) AS detail_ngt,
    MAX(CASE
      WHEN dt.`明细项目名称` LIKE '%导尿%'
        OR dt.`明细项目名称` LIKE '%尿管%'
        OR dt.`明细项目名称` LIKE '%留置导尿%'
      THEN 1 ELSE 0 END) AS detail_foley,
    MAX(CASE
      WHEN dt.`明细项目名称` LIKE '%ICU%'
        OR dt.`明细项目名称` LIKE '%重症监护%'
      THEN 1 ELSE 0 END) AS icu_keyword_flag
  FROM index_event ie
  LEFT JOIN `health s`.`cohort_明细记录` dt
    ON dt.`流水号` = ie.`index_lsh`
  LEFT JOIN thrombolytic_item_code tic
    ON tic.item_code = dt.`明细项目编码`
  GROUP BY ie.`人员编号`, ie.`index_lsh`
),
bill_base AS (
  SELECT
    ie.`人员编号`,
    ie.`index_lsh`,
    ie.`index_dt`,
    ie.`index_discharge_dt`,
    ie.`index_los`,
    CAST(NULLIF(NULLIF(CAST(js.`总费用` AS CHAR), '.'), '') AS DECIMAL(15,2)) AS total_cost
  FROM index_event ie
  LEFT JOIN `health s`.`cohort_结算记录` js
    ON js.`lsh` = ie.`index_lsh`
),
bill_ranked AS (
  SELECT
    bb.*,
    NTILE(4) OVER (ORDER BY bb.`index_los`) AS los_q4,
    NTILE(4) OVER (ORDER BY bb.`total_cost`) AS cost_q4
  FROM bill_base bb
),
assembled AS (
  SELECT
    bb.`人员编号`,
    bb.`index_lsh`,
    bb.`index_dt`,
    bb.`index_discharge_dt`,
    bb.`index_los`,
    bb.`los_q4`,
    bb.`total_cost`,
    bb.`cost_q4`,
    COALESCE(dx.sev_coma, 0) AS sev_coma,
    COALESCE(dx.sev_aphasia, 0) AS sev_aphasia,
    COALESCE(dx.sev_dysarthria, 0) AS sev_dysarthria,
    COALESCE(dx.sev_dysphagia, 0) AS sev_dysphagia,
    COALESCE(dx.sev_aspiration_pneumonia, 0) AS sev_aspiration_pneumonia,
    COALESCE(dx.sev_hemiplegia, 0) AS sev_hemiplegia,
    COALESCE(dx.sev_resp_failure, 0) AS sev_resp_failure,
    COALESCE(dx.sev_urinary, 0) AS sev_urinary,
    COALESCE(dx.sev_pressure_ulcer, 0) AS sev_pressure_ulcer,
    COALESCE(dx.sev_neglect, 0) AS sev_neglect,
    COALESCE(pr.proc_tracheotomy, 0) AS proc_tracheotomy,
    COALESCE(pr.proc_ventilation, 0) AS proc_ventilation,
    CASE
      WHEN COALESCE(pr.proc_ngt, 0) = 1 OR COALESCE(dr.detail_ngt, 0) = 1 THEN 1
      ELSE 0
    END AS proc_ngt,
    CASE
      WHEN COALESCE(pr.proc_foley, 0) = 1 OR COALESCE(dr.detail_foley, 0) = 1 THEN 1
      ELSE 0
    END AS proc_foley,
    COALESCE(pr.proc_thrombectomy, 0) AS proc_thrombectomy,
    COALESCE(pr.proc_decompressive_crani, 0) AS proc_decompressive_crani,
    COALESCE(dr.drug_tpa, 0) AS drug_tpa,
    COALESCE(dr.drug_mannitol, 0) AS drug_mannitol,
    COALESCE(dr.drug_antiplatelet_aspirin, 0) AS drug_antiplatelet_aspirin,
    COALESCE(dr.drug_antiplatelet_clopidogrel, 0) AS drug_antiplatelet_clopidogrel,
    COALESCE(dr.drug_antiplatelet_ticagrelor, 0) AS drug_antiplatelet_ticagrelor,
    COALESCE(dr.drug_anticoag, 0) AS drug_anticoag,
    COALESCE(dr.drug_albumin, 0) AS drug_albumin,
    COALESCE(dr.drug_albumin_broad, 0) AS drug_albumin_broad,
    COALESCE(dr.icu_keyword_flag, 0) AS icu_keyword_flag
  FROM bill_ranked bb
  LEFT JOIN dx_agg dx
    ON dx.`人员编号` = bb.`人员编号`
   AND dx.`index_lsh` = bb.`index_lsh`
  LEFT JOIN proc_agg pr
    ON pr.`人员编号` = bb.`人员编号`
   AND pr.`index_lsh` = bb.`index_lsh`
  LEFT JOIN drug_agg dr
    ON dr.`人员编号` = bb.`人员编号`
   AND dr.`index_lsh` = bb.`index_lsh`
),
scored AS (
  SELECT
    a.*,
    CASE
      WHEN a.proc_ventilation = 1
        OR a.proc_tracheotomy = 1
        OR (a.total_cost IS NOT NULL AND a.cost_q4 = 4 AND a.index_los >= 14)
        OR a.icu_keyword_flag = 1
      THEN 1 ELSE 0
    END AS high_intensity_care_flag,
    (
        23 * a.sev_coma
      + 10 * CASE WHEN a.proc_tracheotomy = 1 OR a.proc_ventilation = 1 THEN 1 ELSE 0 END
      +  6 * CASE WHEN a.proc_ngt = 1 OR a.drug_albumin = 1 THEN 1 ELSE 0 END
      +  6 * a.sev_hemiplegia
      +  5 * a.sev_aphasia
      +  4 * CASE WHEN a.sev_dysphagia = 1 OR a.sev_aspiration_pneumonia = 1 THEN 1 ELSE 0 END
      +  3 * a.drug_mannitol
      +  2 * a.sev_resp_failure
      +  2 * a.sev_urinary
      +  1 * CASE WHEN a.index_los >= 14 THEN 1 ELSE 0 END
      +  1 * CASE WHEN a.cost_q4 = 4 THEN 1 ELSE 0 END
    ) AS mii_score
  FROM assembled a
)
SELECT
  s.`人员编号`,
  s.`index_lsh`,
  s.`index_dt`,
  s.`index_discharge_dt`,
  s.`index_los`,
  s.`los_q4`,
  s.`total_cost`,
  s.`cost_q4`,
  s.sev_coma,
  s.sev_aphasia,
  s.sev_dysarthria,
  s.sev_dysphagia,
  s.sev_aspiration_pneumonia,
  s.sev_hemiplegia,
  s.sev_resp_failure,
  s.sev_urinary,
  s.sev_pressure_ulcer,
  s.sev_neglect,
  s.proc_tracheotomy,
  s.proc_ventilation,
  s.proc_ngt,
  s.proc_foley,
  s.proc_thrombectomy,
  s.proc_decompressive_crani,
  s.drug_tpa,
  s.drug_mannitol,
  s.drug_antiplatelet_aspirin,
  s.drug_antiplatelet_clopidogrel,
  s.drug_antiplatelet_ticagrelor,
  s.drug_anticoag,
  s.drug_albumin,
  s.drug_albumin_broad,
  s.icu_keyword_flag,
  s.high_intensity_care_flag,
  s.mii_score,
  CASE
    WHEN s.mii_score = 0 THEN 'mild'
    WHEN s.mii_score BETWEEN 1 AND 9 THEN 'moderate'
    ELSE 'severe'
  END AS mii_group
FROM scored s;

ALTER TABLE `health s`.`tte_severity_proxy`
  ADD PRIMARY KEY (`人员编号`),
  ADD KEY idx_tte_severity_proxy_lsh (`index_lsh`);
