-- ============================================================
-- S16  AKI etiology flags (both AKI cohorts) and anticancer-therapy flags (cancer cohort)
-- Needs: sql/S2 and S3 run (aki_cancer.cohort, aki_cancer.cohort_ctrl). Export: etiology_therapy_flags.csv
-- The flags are descriptive markers, not adjudicated causes of AKI or documented treatment courses.
-- The diagnosis codes and drug-name patterns are listed below and can be edited.
-- Replace YOUR_PROJECT by your BigQuery project id. The export contains stay_id; do not commit it.
-- Timing caveats:
--   * diagnoses_icd is hospitalization-level and has NO timing: a diagnosis flag can reflect an event after AKI onset.
--   * prescriptions, inputevents and procedures_icd are time-stamped and are limited to the time before t0
--     (procedures_icd has only a date: chartdate <= DATE(t0)).
--   * MIMIC-IV has no outpatient orders: therapy before admission is captured only through codes.
--   * Iodinated contrast exposure is not captured.
-- ============================================================
WITH coh AS (
  SELECT stay_id, hadm_id, subject_id, t0, 1 AS cancer FROM `YOUR_PROJECT.aki_cancer.cohort`
  UNION ALL
  SELECT stay_id, hadm_id, subject_id, t0, 0 AS cancer FROM `YOUR_PROJECT.aki_cancer.cohort_ctrl`
),
dx AS (   -- hospitalization-level diagnosis flags (normalised code, no dots)
  SELECT hadm_id,
    MAX(IF((icd_version = 10 AND REGEXP_CONTAINS(icd_code, r'^(E86|R571|D62|K920|K921|K922|I60|I61|I62|T794)'))
        OR (icd_version = 9  AND REGEXP_CONTAINS(icd_code, r'^(2765|78559|2851|578|430|431|432)')), 1, 0)) AS dx_hypovol_hemorrhage,
    MAX(IF((icd_version = 10 AND REGEXP_CONTAINS(icd_code, r'^(I50|R570)'))
        OR (icd_version = 9  AND REGEXP_CONTAINS(icd_code, r'^(428|78551)')), 1, 0)) AS dx_cardiorenal,
    MAX(IF((icd_version = 10 AND REGEXP_CONTAINS(icd_code, r'^(N13|N20|N21|N320)'))
        OR (icd_version = 9  AND REGEXP_CONTAINS(icd_code, r'^(591|592|594|5960|5996)')), 1, 0)) AS dx_obstruction,
    MAX(IF((icd_version = 10 AND icd_code = 'E883') OR (icd_version = 9 AND icd_code = '27788'), 1, 0)) AS dx_tumor_lysis,
    MAX(IF((icd_version = 10 AND icd_code = 'Z5111') OR (icd_version = 9 AND icd_code = 'V5811'), 1, 0)) AS dx_chemo_encounter,
    MAX(IF((icd_version = 10 AND icd_code = 'Z9221') OR (icd_version = 9 AND icd_code = 'V8741'), 1, 0)) AS dx_chemo_history,
    MAX(IF((icd_version = 10 AND icd_code IN ('Z9481','Z9484')) OR (icd_version = 9 AND icd_code IN ('V4281','V4282')), 1, 0)) AS dx_hsct_status
  FROM `physionet-data.mimiciv_3_1_hosp.diagnoses_icd`
  WHERE hadm_id IN (SELECT hadm_id FROM coh)
  GROUP BY hadm_id
),
proc AS (  -- time-stamped (date): obstruction relief before t0; HSCT / cellular therapy before t0
  SELECT c.stay_id,
    MAX(IF((p.icd_version = 10 AND SUBSTR(p.icd_code,1,3) IN ('0T9','0T7'))
        OR (p.icd_version = 9  AND p.icd_code IN ('5502','5503','598','5981','5982')), 1, 0)) AS proc_obstruction_relief,
    MAX(IF((p.icd_version = 10 AND (REGEXP_CONTAINS(p.icd_code, r'^(30233G|30233Y|30243G|30243Y|30253G|30263G)') OR SUBSTR(p.icd_code,1,3) = 'XW0'))
        OR (p.icd_version = 9  AND SUBSTR(p.icd_code,1,3) = '410'), 1, 0)) AS proc_hsct_cell
  FROM coh c JOIN `physionet-data.mimiciv_3_1_hosp.procedures_icd` p
    ON p.hadm_id = c.hadm_id AND p.chartdate <= DATE(c.t0)
  GROUP BY c.stay_id
),
sepsis AS (
  SELECT c.stay_id, MAX(IF(s.sepsis3 AND s.suspected_infection_time
        BETWEEN DATETIME_SUB(c.t0, INTERVAL 24 HOUR) AND DATETIME_ADD(c.t0, INTERVAL 24 HOUR), 1, 0)) AS sepsis_near_t0
  FROM coh c JOIN `physionet-data.mimiciv_3_1_derived.sepsis3` s ON s.stay_id = c.stay_id
  GROUP BY c.stay_id
),
transf AS (  -- red-cell transfusion in the 24 h before t0 (inputevents itemid 225168)
  SELECT c.stay_id, 1 AS rbc_24h
  FROM coh c JOIN `physionet-data.mimiciv_3_1_icu.inputevents` ie
    ON ie.stay_id = c.stay_id AND ie.itemid = 225168
   AND ie.starttime BETWEEN DATETIME_SUB(c.t0, INTERVAL 24 HOUR) AND c.t0
  GROUP BY c.stay_id
),
rx AS (   -- inpatient orders before t0 (drug-name patterns; review lists)
  SELECT c.stay_id,
    MAX(IF(REGEXP_CONTAINS(LOWER(r.drug), r'gentamicin|tobramycin|amikacin|streptomycin|vancomycin|amphotericin|polymyxin|colistin|cisplatin|carboplatin|oxaliplatin|methotrexate|acyclovir|ibuprofen|ketorolac|naproxen|indomethacin|diclofenac|celecoxib')
           AND r.starttime >= DATETIME_SUB(c.t0, INTERVAL 7 DAY), 1, 0)) AS nephrotoxin_7d,
    MAX(IF(REGEXP_CONTAINS(LOWER(r.drug), r'cisplatin|carboplatin|oxaliplatin'), 1, 0)) AS rx_platinum,
    MAX(IF(REGEXP_CONTAINS(LOWER(r.drug), r'methotrexate|cyclophosphamide|doxorubicin|daunorubicin|idarubicin|epirubicin|cytarabine|fluorouracil|gemcitabine|paclitaxel|docetaxel|etoposide|vincristine|vinblastine|vinorelbine|irinotecan|topotecan|bendamustine|fludarabine|azacitidine|decitabine|ifosfamide|melphalan|busulfan|mitomycin|bleomycin|pemetrexed|capecitabine|temozolomide'), 1, 0)) AS rx_cytotoxic,
    MAX(IF(REGEXP_CONTAINS(LOWER(r.drug), r'pembrolizumab|nivolumab|ipilimumab|atezolizumab|durvalumab|avelumab|cemiplimab'), 1, 0)) AS rx_ici,
    MAX(IF(REGEXP_CONTAINS(LOWER(r.drug), r'rituximab|bevacizumab|trastuzumab|cetuximab|imatinib|dasatinib|nilotinib|ibrutinib|venetoclax|bortezomib|carfilzomib|lenalidomide|erlotinib|osimertinib|sunitinib|sorafenib'), 1, 0)) AS rx_targeted
  FROM coh c JOIN `physionet-data.mimiciv_3_1_hosp.prescriptions` r
    ON r.hadm_id = c.hadm_id AND r.starttime < c.t0
  GROUP BY c.stay_id
)
SELECT c.stay_id, c.cancer,
  COALESCE(dx.dx_tumor_lysis,0)                                    AS f_tumor_lysis,
  GREATEST(COALESCE(dx.dx_obstruction,0), COALESCE(p.proc_obstruction_relief,0)) AS f_obstruction,
  GREATEST(COALESCE(dx.dx_hypovol_hemorrhage,0), COALESCE(t.rbc_24h,0))          AS f_hypovol_hemorrhage,
  COALESCE(dx.dx_cardiorenal,0)                                    AS f_cardiorenal,
  COALESCE(s.sepsis_near_t0,0)                                     AS f_sepsis,
  COALESCE(rx.nephrotoxin_7d,0)                                    AS f_nephrotoxin,
  COALESCE(rx.rx_platinum,0) AS rx_platinum, COALESCE(rx.rx_cytotoxic,0) AS rx_cytotoxic,
  COALESCE(rx.rx_ici,0) AS rx_ici, COALESCE(rx.rx_targeted,0) AS rx_targeted,
  COALESCE(dx.dx_chemo_encounter,0) AS dx_chemo_encounter, COALESCE(dx.dx_chemo_history,0) AS dx_chemo_history,
  GREATEST(COALESCE(p.proc_hsct_cell,0), COALESCE(dx.dx_hsct_status,0)) AS f_hsct_cell
FROM coh c
LEFT JOIN dx ON dx.hadm_id = c.hadm_id
LEFT JOIN proc p ON p.stay_id = c.stay_id
LEFT JOIN sepsis s ON s.stay_id = c.stay_id
LEFT JOIN transf t ON t.stay_id = c.stay_id
LEFT JOIN rx ON rx.stay_id = c.stay_id
ORDER BY c.stay_id;
-- Validation: row count = 4,213 + control cohort size; no duplicated stay_id.
-- Therapy columns (rx_*, dx_chemo_*, f_hsct_cell) are meaningful in the cancer cohort only.
