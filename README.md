# Is the excess mortality of critically ill patients with cancer attributable to acute kidney injury? A matched cohort study with a comparison group without acute kidney injury

Code for the manuscript *Is the excess mortality of critically ill patients with cancer attributable to acute kidney injury? A matched cohort study with a comparison group without acute kidney injury* (MIMIC-IV v3.1, with an external comparison in eICU-CRD v2.0; the eICU-CRD part is described in `README_eicu.md`).

This repository contains code and aggregate result tables only. **It contains no patient-level data.** MIMIC-IV and eICU-CRD are credentialed-access databases; their data use agreements do not allow redistribution of the data or of files derived from them (including exports with `stay_id`, `hadm_id`, `subject_id` or `patientunitstayid`). Please do not add such files.

## Requirements

- Credentialed access to MIMIC-IV v3.1 on PhysioNet (training completed, data use agreement signed).
- Google BigQuery access to `physionet-data` with the `mimiciv_3_1_hosp`, `mimiciv_3_1_icu` and `mimiciv_3_1_derived` datasets (derived tables used: `kdigo_stages`, `rrt`, `icustay_detail`, `first_day_sofa`, `sepsis3`, `charlson`).
- R 4.6.1 (R 3.6.0 or later is needed to reproduce the fixed-seed results) with the packages `dplyr`, `readr`, `readxl`, `survival`, `MatchIt` (version 4.8.1), `sandwich`, `lmtest`, `car`, `pROC` and `ggplot2`.
- A BigQuery dataset of your own for the cohort tables. In the SQL files replace `YOUR_PROJECT` by your BigQuery project id; the scripts create and read `YOUR_PROJECT.aki_cancer.cohort` (cancer cohort) and `YOUR_PROJECT.aki_cancer.cohort_ctrl` (non-cancer cohort).

## Folder layout

- `sql/`: S1 to S16, cohort definitions and exports (run in BigQuery)
- `R/`: scripts 05 to 10 and `traj6.R`, the original analysis scripts; `16_noaki_interaction_etiology.R`, the comparison with patients without AKI, the AKI etiology flags and the antineoplastic therapy flags (Tables S16 to S18; Step 4)
- `reproduce/`: `00_export_inputs.R` and `reproduce_all.R`, which regenerate and check the MIMIC-IV results of the cancer versus non-cancer comparison in patients with AKI (893 checks; see Step 3 for what is and is not covered)
- `sql/eicu/` and `R/eicu/`: cohort queries and analysis scripts of the eICU-CRD external comparison (instructions in `README_eicu.md`)
- `results/eicu/`: aggregate result tables of the eICU-CRD analysis (estimates, comparison with MIMIC-IV, interactions, gradient within cancer, trajectory distribution and covariate balance, as CSV files)

## Effect measures

Matching uses nine covariates (age, sex, first-day SOFA, sepsis, congestive heart failure, chronic kidney disease, chronic pulmonary disease, diabetes, liver disease). Because admission type, first ICU unit, admitting service and calendar period remained imbalanced after matching, **all outcome models in the manuscript are adjusted for these four variables in addition to the nine matching covariates** (the primary adjustment set, called set B in the code). Sensitivity analyses use the nine matching covariates only (set A) and set B plus the last code status charted at or before t0 (set C); see Section 15 of `reproduce/reproduce_all.R`.

The manuscript reports adjusted **risk ratios (RR)**, estimated by modified Poisson regression with robust variance, and adjusted **risk differences (RD)**, estimated by linear probability models with robust variance (RD in percentage points). In matched analyses standard errors are clustered on matched set; analyses restricted to cancer patients and the unmatched sensitivity analysis use heteroscedasticity-robust standard errors. All of these are computed in `reproduce/reproduce_all.R`. The scripts in `R/` are the earlier analysis scripts. They perform the matching and report odds ratios adjusted for the nine matching covariates only (`07`, `09`, `10` and `traj6.R`); the risk ratios and risk differences in the manuscript, which use the primary adjustment set, are those recomputed by `reproduce/reproduce_all.R`.

## Step 1. SQL (BigQuery)

Run the files in numerical order. Save each exported result as CSV under the name given here, and do not re-save the files in a spreadsheet program.

| SQL | Content | Exported file |
|---|---|---|
| S1 | feasibility counts | (counts only) |
| S2 | cancer cohort (creates `aki_cancer.cohort`) | |
| S3 | non-cancer cohort (creates `aki_cancer.cohort_ctrl`) | |
| S4 | baseline variables, cancer cohort | `baseline.csv` |
| S5 | baseline variables, non-cancer cohort | `baseline_ctrl.csv` |
| S6 | raw creatinine | `creatinine_raw.csv` |
| S7 | KDIGO series (hourly) | `kdigo_series.csv` |
| S8 | daily stage, cancer cohort (used to check the stage derived in R) | `daily_stage_cancer_check.csv` |
| S9 | daily stage, non-cancer cohort | `daily_stage_ctrl.csv` |
| S10 | outcomes, cancer cohort | `outcomes.csv` |
| S11 | outcomes, non-cancer cohort | `outcomes_ctrl.csv` |
| S12 | discharge location (hospice sensitivity analysis) | `adm_hospice.csv` |
| S13 | first-day SOFA and renal SOFA (sensitivity analysis) | `sofa_renal.csv` |
| S14 | extra baseline covariates for both cohorts: admission type, first ICU unit, admitting service, calendar period (anchor-year group) and code status at or before t0 | `extra_confounders.csv` |
| S15 | ICU patients without stage 2 or higher AKI (creates `aki_cancer.cohort_noaki` and `aki_cancer.t0_offset_quantiles`; needs S2 and S3); four blocks | `noaki_all.csv` (Block 3), `aki_t0_offset.csv` (Block 4) |
| S16 | AKI etiology flags (both AKI cohorts) and antineoplastic therapy flags (cancer cohort) | `etiology_therapy_flags.csv` |

Put all exported files in one folder and set `data_dir` to that folder before running the R scripts. `extra_confounders.csv` (required), `adm_hospice.csv` and `sofa_renal.csv` are only read by `reproduce_all.R` (see Step 3); `noaki_all.csv`, `aki_t0_offset.csv` and `etiology_therapy_flags.csv` are only read by `R/16_noaki_interaction_etiology.R` (Step 4). These files contain `stay_id` and must not be committed.

## Step 2. R analysis scripts

Run in one R session, in this order (each script uses objects left by the previous ones):

1. `05_check_data.R` reads the exported files and checks them.
2. `06_rule_based_trajectories.R` derives the daily stage and the rule-based trajectory classes and writes `daily_stage.rds` and `traj_rule_based.rds`.
3. `08_table1_and_figures.R` Table 1 by trajectory, Figure 1 (daily stage) and Figure 2 (Kaplan-Meier from the 72-hour landmark).
4. `09_control_group_comparison.R` adds the non-cancer cohort, performs propensity matching and compares trajectories between cancer and non-cancer patients.
5. `07_followup_checks.R` trajectory analysis in the matched cohort (72-hour landmark, early deaths excluded).
6. `10_cancer_type_subgroups.R` subgroup analysis by cancer type.

`traj6.R` is a stand-alone copy of the six-class trajectory rule (`make_traj6`), which `reproduce_all.R` also defines.

## Step 3. Reproduce and check the reported results

Run in R:

    REPO      <- 'path/to/this/repository'
    PROJ_DIR  <- 'path/to/folder/for/inputs_final.rds'   # also receives reproduce_output/
    ADM_PATH  <- 'path/to/adm_hospice.csv'                # from S12
    SOFA_PATH <- 'path/to/sofa_renal.csv'                 # from S13 (optional)
    EXTRA_PATH <- 'path/to/extra_confounders.csv'         # from S14 (required)
    source(file.path(REPO, 'reproduce', '00_export_inputs.R'))   # run in the session of Step 2: saves inputs_final.rds
    source(file.path(REPO, 'reproduce', 'reproduce_all.R'), echo = FALSE)

`reproduce_all.R` recomputes the tables and compares each number with the value reported in the manuscript; `checks.csv` lists every comparison as OK or DIFF. On the final data (R 4.6.1) all 893 checks were OK with no DIFF (with `EXTRA_PATH`, `ADM_PATH` and `SOFA_PATH` set; Section 13 not run). `EXTRA_PATH` is required; if `ADM_PATH` or `SOFA_PATH` is missing, Sections 12 and 12b are skipped.

The script labels its outputs with an earlier table numbering. They correspond to the manuscript as follows:

| Label in `reproduce_all.R` | Content | Manuscript |
|---|---|---|
| Table 1 (counts), Table 3 | trajectory classes and outcomes, cancer cohort; trajectory distribution in the matched cohort | Table 2; Table S12 |
| Table 2 | balance of the nine matching covariates | Table S11 |
| Table 4 and its interaction tests | cancer versus non-cancer by trajectory, RR and RD | Table 4 |
| Table 6 | kidney outcomes by peak stage and trajectory, cancer patients | Table 3 |
| Table S1 | same, pooled matched sample | Table S1 |
| Supplementary Figure S1 | early ICU exit class added back | Table S2 |
| Table 5 | by cancer type | Table S13 |
| Table 7 | kidney outcomes, cancer versus non-cancer | Table S14 |
| Section 15 | three adjustment sets, E-values, balance of added covariates | Tables S3 to S5 |

It also covers the analysis within cancer patients (peak stage and trajectory, likelihood-ratio test, cross-validated AUC), the unmatched analysis, the hospice sensitivity analysis and the sensitivity analysis adjusting for SOFA without its renal component.

It does **not** regenerate the eICU-CRD analysis (see `README_eicu.md`, `results/eicu/`), the sex interaction (Table S15) or the analyses of Tables S16 to S18, which are produced by `R/16_noaki_interaction_etiology.R` (Step 4).

Optional: setting `PE_PATH` to `procedureevents.csv(.gz)` of MIMIC-IV runs Section 13, which looks for the item ids that reproduce the RRT flag. It is not needed for the reported numbers and its output is informational.

The cross-validated AUC uses five folds assigned at random by matched set in the pooled matched sample (`set.seed(1)`), then restricted to cancer patients; the bootstrap interval of the AUC difference uses `set.seed(2)` and 2,000 resamples. The interval depends on this fold assignment.

## Step 4. Comparison with patients without AKI, etiology and therapy flags (Tables S16 to S18)

Run S15 and S16 in BigQuery (after S2 and S3) and export `noaki_all.csv`, `aki_t0_offset.csv` and `etiology_therapy_flags.csv`. Then, in the R session of Step 3 (the script uses objects left by `reproduce_all.R`: `md`, `ex_cov`, `cov_names`, `build_cov`, `fit_rr`, `fit_rd`, `tidy_fit`, `baseline_c`, `baseline_k`, `outc_c`, `outc_k`, `OUT_DIR`):

    NOAKI_PATH  <- 'path/to/noaki_all.csv'                # from S15, Block 3
    OFFSET_PATH <- 'path/to/aki_t0_offset.csv'            # from S15, Block 4
    FLAGS_PATH  <- 'path/to/etiology_therapy_flags.csv'   # from S16
    SOFA_PATH   <- 'path/to/sofa_renal.csv'               # from S13 (optional; sensitivity analysis without the renal SOFA component)
    source(file.path(REPO, 'R', '16_noaki_interaction_etiology.R'), encoding = 'UTF-8')

The script writes `s16_*.csv`, `s17_*.csv` and `s18_*.csv` to `reproduce_output/` (Tables S16, S17 and S18, and their sensitivity analyses). Unlike `reproduce_all.R` it has no automatic comparison with the reported values; it only checks cohort sizes (23,548 patients with AKI; 27,915 patients in the S15 export, of whom 17,865 never had stage 2 or higher AKI).

## Definitions in the code that matter for reading the results

- Index time t0 is the first time with KDIGO stage 2 or higher by creatinine or urine output. RRT is not used to define t0 or any daily stage.
- RRT is the first charted time with active dialysis in the derived `rrt` table, during the ICU stay. The time to RRT (`rrt_h`) is the difference between clock hours (both times truncated to the hour).
- Date of death comes from the post-discharge death records of MIMIC-IV; a patient without a recorded date of death is counted as alive. 90-day death is a date of death within 90 calendar days of the date of t0.
- Discharge to hospice is a `discharge_location` containing "HOSPICE".
- SOFA is the first-day SOFA from the derived `first_day_sofa` table.
- Admission type is grouped as elective or same-day surgical, emergency or urgent, and observation or other; first ICU unit as medical, medical-surgical, cardiac, neuro, and surgical, trauma or other; admitting service as surgical (first service in SURG, CSURG, TSURG, VSURG, NSURG, ORTHO, TRAUM, PSURG, ENT, GU, GYN) or medical/other; calendar period is the three-year `anchor_year_group`. MIMIC-IV has no direct marker of surgery, so these variables are proxies.
- Patients without AKI (S15): adults in their first ICU stay of their first hospitalization with the same exclusions as the AKI cohorts, no stage 2 or higher AKI at any time in the ICU stay (`never_aki`, the comparison group), alive and still in the ICU at a pseudo index time with at least one creatinine measured before it. No t0 exists for these patients: the pseudo t0 is the ICU admission plus an offset drawn, by a hash of `stay_id`, from the observed distribution of (t0 minus ICU admission) in the two AKI cohorts. `aki_later` (no stage 2 or higher AKI by the pseudo t0, AKI afterwards) is used for a descriptive sensitivity analysis only.
- AKI etiology and therapy flags (S16) are descriptive markers. Diagnosis codes are hospitalization-level and have no timing; prescriptions, red-cell transfusion and procedures are limited to the time before t0; contrast exposure and outpatient therapy are not captured.
- Code status is the last chart entry (item ids 128 and 223758) at or before t0, grouped as full code, DNR/DNI, comfort measures only or not documented; it is documented for only about a third of patients and is used in a sensitivity analysis only.
- E-values follow VanderWeele and Ding (Ann Intern Med 2017;167:268-274).

## Files that must not be committed

`.rds`, `.csv` and `.RData` files, `reproduce_output/` and command histories. The `.gitignore` of this repository already excludes them.

## License and citation

See the `LICENSE` file.

Please cite the code archive:

> Wu Y, Xu J. Analysis code for: Is the excess mortality of critically ill patients with cancer attributable to acute kidney injury? A matched cohort study with a comparison group without acute kidney injury (version 4.0.0) [software]. Zenodo. 2026. https://doi.org/10.5281/zenodo.24267701

[Add the article reference once it is published.]
