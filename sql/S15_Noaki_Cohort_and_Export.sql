-- ============================================================
-- S15  ICU patients without AKI (comparison group for the cancer x AKI interaction)
-- Needs: sql/S2 and S3 already run (tables aki_cancer.cohort and aki_cancer.cohort_ctrl).
-- Check the row counts of the validation query (Block 2) before exporting.
-- Design (see Supplementary methods):
--   * adults, first ICU stay of first hospitalization, same exclusions as S2/S3 (ESRD/chronic dialysis, RRT, urgent indication)
--   * no pseudo-t0 exists for patients without AKI: pseudo_t0 = ICU admission + offset (hours), where the offset is
--     drawn from the empirical distribution of (t0 - ICU admission) in both AKI cohorts, by a hash of stay_id (reproducible)
--   * alive, still in ICU and with >=1 creatinine between ICU admission and pseudo_t0
--   * aki_group = 'never_aki' (primary) or 'aki_later' (sensitivity: no stage >=2 by pseudo_t0, AKI after it)
-- Run the 4 blocks in order. Replace YOUR_PROJECT by your BigQuery project id.
-- Exports: Block 3 -> noaki_all.csv; Block 4 -> aki_t0_offset.csv (both contain stay_id; do not commit).
-- ============================================================

-- Block 1: offsets of AKI onset after ICU admission (1,001 quantile points, pooled cancer + non-cancer AKI cohorts)
CREATE OR REPLACE TABLE `YOUR_PROJECT.aki_cancer.t0_offset_quantiles` AS
WITH off AS (
  SELECT stay_id, GREATEST(0, DATETIME_DIFF(t0, icu_intime, MINUTE) / 60.0) AS h
  FROM `YOUR_PROJECT.aki_cancer.cohort`
  UNION ALL
  SELECT stay_id, GREATEST(0, DATETIME_DIFF(t0, icu_intime, MINUTE) / 60.0) AS h
  FROM `YOUR_PROJECT.aki_cancer.cohort_ctrl`
)
SELECT q, offset_h
FROM (SELECT APPROX_QUANTILES(h, 1000) AS qs FROM off),
     UNNEST(qs) AS offset_h WITH OFFSET AS q;

-- Block 2: the non-AKI cohort
CREATE OR REPLACE TABLE `YOUR_PROJECT.aki_cancer.cohort_noaki` AS
WITH
icu AS (
  SELECT stay_id, subject_id, hadm_id, icu_intime, icu_outtime, admission_age, hospital_expire_flag
  FROM `physionet-data.mimiciv_3_1_derived.icustay_detail`
  WHERE admission_age >= 18 AND first_hosp_stay AND first_icu_stay
),
cancer AS (   -- same definition as S2
  SELECT hadm_id,
    MAX(CASE WHEN icd_version = 10 AND SUBSTR(icd_code,1,1) = 'C' AND SUBSTR(icd_code,1,3) BETWEEN 'C81' AND 'C96' THEN 1
             WHEN icd_version = 9 AND SAFE_CAST(SUBSTR(icd_code,1,3) AS INT64) BETWEEN 200 AND 208 THEN 1 ELSE 0 END) AS heme,
    MAX(CASE WHEN icd_version = 10 AND SUBSTR(icd_code,1,1) = 'C' AND SUBSTR(icd_code,1,3) BETWEEN 'C00' AND 'C80' AND SUBSTR(icd_code,1,3) != 'C44' THEN 1
             WHEN icd_version = 9 AND SAFE_CAST(SUBSTR(icd_code,1,3) AS INT64) BETWEEN 140 AND 199 AND SUBSTR(icd_code,1,3) != '173' THEN 1 ELSE 0 END) AS solid
  FROM `physionet-data.mimiciv_3_1_hosp.diagnoses_icd`
  GROUP BY hadm_id HAVING heme = 1 OR solid = 1
),
anycancer AS (  -- same definition as S3
  SELECT DISTINCT hadm_id
  FROM `physionet-data.mimiciv_3_1_hosp.diagnoses_icd`
  WHERE (icd_version = 10 AND (SUBSTR(icd_code,1,1) = 'C' OR SUBSTR(icd_code,1,3) = 'Z85'))
     OR (icd_version = 9 AND (SAFE_CAST(SUBSTR(icd_code,1,3) AS INT64) BETWEEN 140 AND 209 OR SUBSTR(icd_code,1,3) = 'V10'))
),
esrd AS (
  SELECT DISTINCT hadm_id FROM `physionet-data.mimiciv_3_1_hosp.diagnoses_icd`
  WHERE (icd_version = 10 AND icd_code IN ('N186','Z992')) OR (icd_version = 9 AND icd_code IN ('5856','V451','V4511','V4512'))
),
aki_first AS (   -- first time KDIGO stage >= 2 (any time in the ICU stay); NULL = never
  SELECT stay_id, MIN(IF(GREATEST(COALESCE(aki_stage_creat,0), COALESCE(aki_stage_uo,0)) >= 2, charttime, NULL)) AS aki_t0
  FROM `physionet-data.mimiciv_3_1_derived.kdigo_stages` GROUP BY stay_id
),
rrt1 AS (
  SELECT stay_id, MIN(charttime) AS rrt_time
  FROM `physionet-data.mimiciv_3_1_derived.rrt` WHERE dialysis_active = 1 GROUP BY stay_id
),
cand AS (
  SELECT i.*, a.admittime, a.dischtime, a.deathtime,
         (c.hadm_id IS NOT NULL) AS cancer, COALESCE(c.heme,0) AS heme, COALESCE(c.solid,0) AS solid,
         f.aki_t0, r.rrt_time,
         MOD(ABS(FARM_FINGERPRINT(CAST(i.stay_id AS STRING))), 1001) AS qidx
  FROM icu i
  JOIN `physionet-data.mimiciv_3_1_hosp.admissions` a ON a.hadm_id = i.hadm_id
  LEFT JOIN cancer c ON c.hadm_id = i.hadm_id
  LEFT JOIN aki_first f ON f.stay_id = i.stay_id
  LEFT JOIN rrt1 r ON r.stay_id = i.stay_id
  WHERE i.hadm_id NOT IN (SELECT hadm_id FROM esrd)
    AND (c.hadm_id IS NOT NULL OR i.hadm_id NOT IN (SELECT hadm_id FROM anycancer))   -- cancer, or no neoplasm code at all
),
idx AS (
  SELECT cand.*, q.offset_h,
         DATETIME_ADD(cand.icu_intime, INTERVAL CAST(ROUND(q.offset_h * 60) AS INT64) MINUTE) AS t0
  FROM cand JOIN `YOUR_PROJECT.aki_cancer.t0_offset_quantiles` q ON q.q = cand.qidx
),
elig AS (
  SELECT idx.*,
         IF(aki_t0 IS NULL, 'never_aki', 'aki_later') AS aki_group
  FROM idx
  WHERE t0 < icu_outtime                                          -- still in the ICU
    AND (deathtime IS NULL OR deathtime > t0)                     -- alive
    AND (aki_t0 IS NULL OR aki_t0 > t0)                           -- never AKI, or AKI only after pseudo-t0 (sensitivity group)
    AND (rrt_time IS NULL OR (aki_t0 IS NOT NULL AND rrt_time > t0))   -- no RRT in never-AKI patients; none before pseudo-t0 otherwise
    AND EXISTS (SELECT 1 FROM `physionet-data.mimiciv_3_1_hosp.labevents` l
                WHERE l.hadm_id = idx.hadm_id AND l.itemid = 50912 AND l.valuenum IS NOT NULL
                  AND l.charttime BETWEEN idx.icu_intime AND idx.t0)   -- creatinine measured, so absence of AKI is observable
),
urgent AS (
  SELECT DISTINCT e.stay_id
  FROM elig e JOIN `physionet-data.mimiciv_3_1_hosp.labevents` l
    ON l.hadm_id = e.hadm_id AND l.charttime BETWEEN DATETIME_SUB(e.t0, INTERVAL 6 HOUR) AND e.t0
  WHERE (l.itemid IN (50971, 52610) AND l.valuenum > 6.0) OR (l.itemid = 50820 AND l.valuenum < 7.15)
)
SELECT e.stay_id, e.hadm_id, d.subject_id, d.gender, d.race, d.admission_age,
       e.cancer, e.heme, e.solid, e.aki_group, e.offset_h AS pseudo_offset_h, e.t0,
       d.icu_intime, d.icu_outtime, d.admittime, d.dischtime, d.dod, e.deathtime,
       d.los_icu, d.los_hospital, e.hospital_expire_flag, e.rrt_time
FROM elig e
JOIN `physionet-data.mimiciv_3_1_derived.icustay_detail` d ON d.stay_id = e.stay_id
WHERE e.stay_id NOT IN (SELECT stay_id FROM urgent);

-- Validation: counts by cancer x group; inspect before exporting
SELECT cancer, aki_group, COUNT(*) AS n FROM `YOUR_PROJECT.aki_cancer.cohort_noaki` GROUP BY 1, 2 ORDER BY 1, 2;

-- Block 3: export noaki_all.csv  (one row per stay_id; baseline, outcomes, extra confounders)
SELECT
  c.stay_id, c.cancer, c.heme, c.solid, c.aki_group, c.pseudo_offset_h, c.t0, c.dod, c.deathtime,
  c.gender, c.admission_age, sf.sofa AS sofa_day1, sf.renal AS sofa_renal,
  COALESCE(s3.sepsis3, FALSE) AS sepsis3,
  ch.congestive_heart_failure, ch.renal_disease, ch.chronic_pulmonary_disease,
  ch.diabetes_without_cc, ch.diabetes_with_cc, ch.mild_liver_disease, ch.severe_liver_disease,
  c.hospital_expire_flag,
  (c.dod IS NOT NULL AND DATE_DIFF(c.dod, DATE(c.t0), DAY) <= 28) AS death_28d,
  (c.dod IS NOT NULL AND DATE_DIFF(c.dod, DATE(c.t0), DAY) <= 90) AS death_90d,
  (c.rrt_time IS NOT NULL) AS any_rrt,
  a.admission_type, i.first_careunit, p.anchor_year_group, s.curr_service AS first_service
FROM `YOUR_PROJECT.aki_cancer.cohort_noaki` c
LEFT JOIN `physionet-data.mimiciv_3_1_derived.first_day_sofa` sf ON sf.stay_id = c.stay_id
LEFT JOIN `physionet-data.mimiciv_3_1_derived.sepsis3`        s3 ON s3.stay_id = c.stay_id
LEFT JOIN `physionet-data.mimiciv_3_1_derived.charlson`       ch ON ch.hadm_id = c.hadm_id
JOIN `physionet-data.mimiciv_3_1_hosp.admissions` a ON a.hadm_id = c.hadm_id
JOIN `physionet-data.mimiciv_3_1_icu.icustays`    i ON i.stay_id = c.stay_id
JOIN `physionet-data.mimiciv_3_1_hosp.patients`   p ON p.subject_id = c.subject_id
LEFT JOIN (SELECT hadm_id, curr_service, ROW_NUMBER() OVER (PARTITION BY hadm_id ORDER BY transfertime) AS rn
           FROM `physionet-data.mimiciv_3_1_hosp.services`) s ON s.hadm_id = c.hadm_id AND s.rn = 1
ORDER BY c.stay_id;

-- Block 4: export aki_t0_offset.csv (hours from ICU admission to t0 in the AKI cohorts; used as a covariate)
SELECT stay_id, cancer, GREATEST(0, DATETIME_DIFF(t0, icu_intime, MINUTE) / 60.0) AS offset_h FROM (
  SELECT stay_id, 1 AS cancer, t0, icu_intime FROM `YOUR_PROJECT.aki_cancer.cohort`
  UNION ALL
  SELECT stay_id, 0 AS cancer, t0, icu_intime FROM `YOUR_PROJECT.aki_cancer.cohort_ctrl`)
ORDER BY stay_id;
