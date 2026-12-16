# =============================================================================
# 16_noaki_interaction_etiology.R
# (1) 肿瘤 x AKI 交互:AKI 队列(全部,未匹配)+ 无 >=2 期 AKI 的 ICU 患者(never_aki)
# (2) "AKI 发生前"描述性敏感性分析(aki_later):不进入交互模型
# (3) AKI 病因标志(Table S17)与抗肿瘤治疗标志(Table S18)的描述性分析
#
# 本脚本没有逐项对照稿子的自动检查(与 reproduce_all.R 不同);只有队列人数的 stopifnot()。
#       运行后请把输出表与稿子的 Table S16–S18 逐项对照。
# 用法:先 rm(list=ls()),完整运行 reproduce_all.R(同一 R 会话,保留全局对象),再
#   NOAKI_PATH  <- file.choose()   # noaki_all.csv
#   OFFSET_PATH <- file.choose()   # aki_t0_offset.csv
#   FLAGS_PATH  <- file.choose()   # etiology_therapy_flags.csv
#   SOFA_PATH   <- file.choose()   # S13_Export_SOFA_Renal 的导出文件(可选;列 stay_id, sofa, renal;用于去肾脏成分 SOFA 的敏感性分析)
#   source("16_noaki_interaction_etiology.R", encoding = "UTF-8")
# 依赖 reproduce_all.R 里的对象/函数:md, ex_cov, cov_names, fit_rr, fit_rd, tidy_fit,
#   num01, z0, OUT_DIR, build_cov, baseline_c/k, outc_c/k(allp 不再使用)
# 输出: reproduce_output/s16_*.csv, s17_*.csv, s18_*.csv(设了 SOFA_PATH 时另有 *_sofa_nr.csv)
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(sandwich); library(lmtest) })
for (v in c("NOAKI_PATH", "OFFSET_PATH", "FLAGS_PATH"))
  if (!exists(v) || !file.exists(get(v))) stop("请先设置 ", v, " <- file.choose()")
stopifnot(exists("md"), exists("cov_names"), exists("fit_rr"), exists("build_cov"), exists("ex_cov"),
          exists("baseline_c"), exists("baseline_k"), exists("outc_c"), exists("outc_k"))
# 不使用全局的 allp(工作区可能残留旧对象):用 baseline_*/outc_* 重建完整 AKI 队列
allx <- rbind(build_cov(baseline_c, outc_c, 1), build_cov(baseline_k, outc_k, 0)) |>
  left_join(ex_cov, by = "stay_id")
cat("AKI 队列(重建):癌症", sum(allx$cancer == 1), " 非癌症", sum(allx$cancer == 0), "\n")
stopifnot(sum(allx$cancer == 1) == 4213, sum(allx$cancer == 0) == 19335, !anyDuplicated(allx$stay_id),
          !anyNA(allx$adm_type))

pp <- function(x, d = 2) formatC(x, format = "f", digits = d)
# RR / RD(百分点)两种尺度;term 为要报告的系数名;cl 为聚类变量名或 NULL
eff2 <- function(d, y, terms, term, cl = NULL) {
  out <- NULL
  for (sc in c("RR", "RD")) {
    fit <- tryCatch((if (sc == "RR") fit_rr else fit_rd)(d, y, terms, cl), error = function(e) NULL)
    if (is.null(fit)) next
    t <- tryCatch(tidy_fit(fit, term), error = function(e) NULL)
    if (is.null(t)) next
    if (sc == "RD") t[, c("estimate", "lo", "hi")] <- 100 * t[, c("estimate", "lo", "hi")]
    out <- rbind(out, cbind(scale = sc, t))
  }
  out
}
cell <- function(e, sc) if (is.null(e) || !(sc %in% e$scale)) NA_character_ else {
  r <- e[e$scale == sc, ]; sprintf("%s (%s to %s)", pp(r$estimate), pp(r$lo), pp(r$hi)) }

# ---- 1. 读取并统一协变量(与 reproduce_all.R 的 ex_cov / build_cov 口径相同)-----------------
no  <- read.csv(NOAKI_PATH, stringsAsFactors = FALSE)
off <- read.csv(OFFSET_PATH, stringsAsFactors = FALSE)
flg <- read.csv(FLAGS_PATH, stringsAsFactors = FALSE)
stopifnot(nrow(no) == 27915, !anyDuplicated(no$stay_id),
          nrow(off) == 23548, !anyDuplicated(off$stay_id),
          nrow(flg) == 23548, !anyDuplicated(flg$stay_id), setequal(off$stay_id, flg$stay_id))

# BigQuery 导出的布尔列是小写 true/false;reproduce_all.R 的 num01 只认大写 TRUE,会把它们全当成 0
b01 <- function(x) as.numeric(toupper(trimws(as.character(x))) %in% c("1", "TRUE", "T"))
no <- no |> mutate(
  cancer = b01(cancer),
  adm_type = case_when(
    admission_type %in% c("ELECTIVE", "SURGICAL SAME DAY ADMISSION") ~ "elective/surgical",
    admission_type %in% c("EW EMER.", "DIRECT EMER.", "URGENT")      ~ "emergency/urgent",
    TRUE                                                              ~ "observation/other"),
  unit = case_when(
    grepl("MICU/SICU|Medical/Surgical", first_careunit)               ~ "MICU/SICU",
    grepl("Medical Intensive|\\(MICU\\)", first_careunit)             ~ "MICU",
    grepl("Cardiac|Coronary|CVICU|CCU", first_careunit)               ~ "Cardiac",
    grepl("Neuro", first_careunit)                                    ~ "Neuro",
    TRUE                                                              ~ "Surgical/trauma/other"),
  period = ifelse(is.na(anchor_year_group) | anchor_year_group == "", "unknown", anchor_year_group),
  svc = ifelse(first_service %in% c("SURG", "CSURG", "TSURG", "VSURG", "NSURG", "ORTHO", "TRAUM",
                                    "PSURG", "ENT", "GU", "GYN"), "surgical", "medical/other"),
  age = admission_age, male = as.numeric(gender == "M"), sofa = sofa_day1,
  sepsis = z0(b01(sepsis3)), chf = z0(b01(congestive_heart_failure)),
  ckd = z0(b01(renal_disease)), copd = z0(b01(chronic_pulmonary_disease)),
  dm = pmax(z0(b01(diabetes_without_cc)), z0(b01(diabetes_with_cc))),
  liver = pmax(z0(b01(mild_liver_disease)), z0(b01(severe_liver_disease))),
  hosp_death = b01(hospital_expire_flag), d28 = b01(death_28d), d90 = b01(death_90d),
  any_rrt = b01(any_rrt), log_off = log1p(pseudo_offset_h))
print(table(no$aki_group, no$cancer))
stopifnot(sum(no$cancer == 1) == 4487, sum(no$cancer == 0) == 23428,      # 2,847+1,640 / 15,018+8,410
          sum(no$sepsis) > 0, sum(no$d90) > 0, sum(no$d28) > 0)

keep <- c("stay_id", "cancer", "aki", cov_names, "log_off", "hosp_death", "d90")
aki_d <- allx |> left_join(off[, c("stay_id", "offset_h")], by = "stay_id") |>
  mutate(aki = 1, log_off = log1p(offset_h)) |> select(all_of(keep))
nv_d  <- no |> filter(aki_group == "never_aki") |> mutate(aki = 0) |> select(all_of(keep))
dat   <- rbind(aki_d, nv_d)
dat$aki_f <- dat$aki
adj   <- c(cov_names, "log_off")
cat("AKI 队列 n =", nrow(aki_d), " never_aki n =", nrow(nv_d),
    " 完整协变量后 =", sum(complete.cases(dat[, c("d90", "hosp_death", adj)])), "\n")
stopifnot(nrow(aki_d) == 23548, nrow(nv_d) == 17865, !any(nv_d$stay_id %in% aki_d$stay_id))

# ---- 2. 交互:AKI 对死亡的作用在肿瘤与非肿瘤中是否不同 ----------------------------------
# 乘法交互 = cancer:aki 的 RR 比(修正泊松);加性交互 = cancer:aki 的 RD 差(线性概率模型,百分点)
# full = TRUE:协变量也与 cancer 交互(协变量效应允许在肿瘤/非肿瘤中不同;cancer:aki 等于分层估计之差)
# full = FALSE:协变量效应在两组中强制相同(旧写法;基线风险差异大时会使乘法交互偏离分层结果)
run_int <- function(d, y, label, terms_adj = adj, full = TRUE) {
  it <- if (full) c("cancer*aki", terms_adj, paste0("cancer:", terms_adj)) else c("cancer*aki", terms_adj)
  big_rr <- eff2(d, y, it, "cancer:aki")
  s1 <- eff2(d[d$cancer == 1, ], y, c("aki", terms_adj), "aki")     # 肿瘤患者中 AKI 的作用
  s0 <- eff2(d[d$cancer == 0, ], y, c("aki", terms_adj), "aki")     # 非肿瘤患者中 AKI 的作用
  risk <- function(c_, a_) mean(d[[y]][d$cancer == c_ & d$aki == a_], na.rm = TRUE) * 100
  data.frame(analysis = label, outcome = y, cov_effects_by_cancer = full,
    n_cancer_aki = sum(d$cancer == 1 & d$aki == 1), n_cancer_noaki = sum(d$cancer == 1 & d$aki == 0),
    n_non_aki = sum(d$cancer == 0 & d$aki == 1),    n_non_noaki = sum(d$cancer == 0 & d$aki == 0),
    crude_risk_cancer_aki = risk(1, 1), crude_risk_cancer_noaki = risk(1, 0),
    crude_risk_non_aki = risk(0, 1),    crude_risk_non_noaki = risk(0, 0),
    RR_aki_in_cancer = cell(s1, "RR"), RR_aki_in_noncancer = cell(s0, "RR"),
    ratio_of_RR = cell(big_rr, "RR"),
    RD_aki_in_cancer = cell(s1, "RD"), RD_aki_in_noncancer = cell(s0, "RD"),
    RD_difference = cell(eff2(d, y, it, "cancer:aki"), "RD"),
    p_mult = { e <- big_rr; if (is.null(e)) NA else e$p[e$scale == "RR"] },
    p_add  = { e <- eff2(d, y, it, "cancer:aki"); if (is.null(e)) NA else e$p[e$scale == "RD"] },
    stringsAsFactors = FALSE)
}
res_int <- rbind(
  run_int(dat, "d90",        "Primary: all AKI vs never >=stage-2 AKI, adjusted"),
  run_int(dat, "hosp_death", "Hospital death, adjusted"),
  run_int(dat[dat$stay_id %in% c(md$stay_id, nv_d$stay_id), ], "d90",
          "AKI restricted to the 1:2 matched sample"),
  run_int(dat, "d90", "Minimal adjustment (9 matching covariates only)",
          terms_adj = c("age", "male", "sofa", "sepsis", "chf", "ckd", "copd", "dm", "liver")),
  run_int(dat, "d90",        "Common covariate effects in both groups (earlier specification)", full = FALSE),
  run_int(dat, "hosp_death", "Hospital death, common covariate effects", full = FALSE))
print(res_int[, c("analysis", "ratio_of_RR", "p_mult", "RD_difference", "p_add")], row.names = FALSE)
write.csv(res_int, file.path(OUT_DIR, "s16_interaction.csv"), row.names = FALSE)

# ---- 2b. 敏感性分析:校正去掉肾脏成分的 SOFA(总分减肾脏分)-------------------------------
# 原因:第 1 天 SOFA 的肾脏分项本身受 AKI 影响(AKI 多在入 ICU 后约 17-20 小时发生,仍在第 1 天内),
#       校正它等于校正结果通路上的变量,可能压低 AKI 的 RR。需要 SOFA_PATH <- file.choose() # S13_Export_SOFA_Renal 的导出文件
if (exists("SOFA_PATH") && file.exists(SOFA_PATH)) {
  cat("[2b] 读取:", SOFA_PATH, "\n"); print(readLines(SOFA_PATH, n = 3, warn = FALSE))   # 先看文件前 3 行,确认是 CSV 而不是 .sql
  sf <- tryCatch(read.csv(SOFA_PATH, stringsAsFactors = FALSE),
                 error = function(e) stop("SOFA 文件读取失败(", conditionMessage(e), "):请确认选的是 BigQuery 导出的 CSV,不是 .sql 文件;",
                                          "表头应含 stay_id, sofa, renal"))
  stopifnot(all(c("stay_id", "sofa", "renal") %in% names(sf)), !anyDuplicated(sf$stay_id))
  if (nrow(sf) != 23548) warning("SOFA 文件行数为 ", nrow(sf), ",AKI 队列应为 23548(4213 + 19335),请核对 S13 的导出")
  nr <- rbind(data.frame(stay_id = sf$stay_id, sofa_nr = sf$sofa - sf$renal),
              data.frame(stay_id = nv_d$stay_id,
                         sofa_nr = no$sofa_day1[match(nv_d$stay_id, no$stay_id)] - no$sofa_renal[match(nv_d$stay_id, no$stay_id)]))
  dat_nr <- dat
  dat_nr$sofa_tot <- dat_nr$sofa
  dat_nr$sofa <- nr$sofa_nr[match(dat_nr$stay_id, nr$stay_id)]          # 模型里的 sofa 换成不含肾脏分的版本
  cat("sofa_nr 缺失:", sum(is.na(dat_nr$sofa)), "/", nrow(dat_nr),
      "; 与总分一致性(AKI 队列 sofa 与导出值相同的比例):",
      round(mean(abs(dat_nr$sofa_tot[dat_nr$aki == 1] - sf$sofa[match(dat_nr$stay_id[dat_nr$aki == 1], sf$stay_id)]) < 1e-9, na.rm = TRUE), 3), "\n")
  res_nr <- rbind(
    run_int(dat_nr, "d90",        "SOFA without renal component, 90-day death"),
    run_int(dat_nr, "hosp_death", "SOFA without renal component, hospital death"))
  print(res_nr[, c("analysis", "RR_aki_in_cancer", "RR_aki_in_noncancer", "ratio_of_RR", "p_mult",
                   "RD_difference", "p_add")], row.names = FALSE)
  write.csv(res_nr, file.path(OUT_DIR, "s16_interaction_sofa_nr.csv"), row.names = FALSE)
} else cat("[2b] 未设置 SOFA_PATH,跳过去肾脏成分 SOFA 的敏感性分析\n")

# ---- 3. "AKI 发生前"描述性敏感性分析(aki_later;不进入交互模型)--------------------------
# aki_later 的 10,050 人中约 9,961 人同时在 AKI 队列里(同一批人在发生 AKI 之前/之后),
# 与 AKI 队列合并会重复计入同一患者,所以只做描述,不做交互。
ov <- sum(no$aki_group == "aki_later" & no$stay_id %in% aki_d$stay_id)
cat("aki_later 同时在 AKI 队列:", ov, "/", sum(no$aki_group == "aki_later"), "\n")
pre <- no |> group_by(aki_group, cancer) |>
  summarise(n = n(), hosp_death_pct = 100 * mean(hosp_death), death28_pct = 100 * mean(d28),
            death90_pct = 100 * mean(d90), any_rrt_pct = 100 * mean(any_rrt),
            median_pseudo_offset_h = median(pseudo_offset_h), .groups = "drop")
pre_eff <- do.call(rbind, lapply(c("never_aki", "aki_later"), function(g) {
  d <- no[no$aki_group == g, ]
  e <- eff2(d, "d90", c("cancer", cov_names, "log_off"), "cancer")
  data.frame(aki_group = g, RR_cancer = cell(e, "RR"), RD_cancer = cell(e, "RD"))
}))
print(pre); print(pre_eff)
write.csv(pre, file.path(OUT_DIR, "s16_pre_aki_descriptive.csv"), row.names = FALSE)
write.csv(pre_eff, file.path(OUT_DIR, "s16_pre_aki_cancer_effect.csv"), row.names = FALSE)

# ---- 4. Table S17:AKI 病因标志(描述性)--------------------------------------------------
# 一个主病因标签,优先级(需肾内科确认,可改下面 case_when 的顺序):
#   肿瘤溶解 > 梗阻 > 脓毒症 > 心肾 > 低血容量/出血 > 肾毒性药物 > 未分类
# 注意:诊断类标志来自住院级编码、没有时间,只能称"描述性标志",不是病因判定。
flg <- flg |> mutate(etio = case_when(
  f_tumor_lysis == 1       ~ "1 Tumour lysis",
  f_obstruction == 1       ~ "2 Obstruction",
  f_sepsis == 1            ~ "3 Sepsis",
  f_cardiorenal == 1       ~ "4 Cardiorenal",
  f_hypovol_hemorrhage == 1 ~ "5 Hypovolaemia/haemorrhage",
  f_nephrotoxin == 1       ~ "6 Nephrotoxin exposure",
  TRUE                     ~ "7 Unclassified"))
MIN_N <- 30; MIN_EV <- 5        # 低于此数不给估计值,只给人数和粗率
ca <- allx[allx$cancer == 1, ] |> left_join(flg[, c("stay_id", setdiff(names(flg), "cancer"))], by = "stay_id")
stopifnot(!anyNA(ca$etio))
s17_desc <- ca |> group_by(etio) |>
  summarise(n = n(), pct_of_cancer = 100 * n() / nrow(ca),
            hosp_death_pct = 100 * mean(hosp_death), death90_pct = 100 * mean(d90), .groups = "drop")
mm <- md |> select(stay_id, cancer, subclass, all_of(cov_names), hosp_death, d90) |>
  left_join(flg[, c("stay_id", "etio")], by = "stay_id")
stopifnot(!anyNA(mm$etio))
s17_adj <- do.call(rbind, lapply(sort(unique(mm$etio)), function(k) {
  d <- mm[mm$etio == k, ]
  ok <- sum(d$cancer == 1) >= MIN_N && sum(d$cancer == 0) >= MIN_N && sum(d$d90) >= MIN_EV
  e <- if (ok) eff2(d, "d90", c("cancer", cov_names), "cancer", "subclass") else NULL
  h <- if (ok) eff2(d, "hosp_death", c("cancer", cov_names), "cancer", "subclass") else NULL
  data.frame(etio = k, n_cancer = sum(d$cancer == 1), n_noncancer = sum(d$cancer == 0),
             d90_cancer_pct = 100 * mean(d$d90[d$cancer == 1]), d90_non_pct = 100 * mean(d$d90[d$cancer == 0]),
             RR_d90 = cell(e, "RR"), RD_d90 = cell(e, "RD"), RR_hosp = cell(h, "RR"), RD_hosp = cell(h, "RD"))
}))
s17 <- left_join(s17_desc, s17_adj, by = "etio")
print(s17)
write.csv(s17, file.path(OUT_DIR, "s17_etiology.csv"), row.names = FALSE)
# 非互斥标志(同一患者可同时有多个)的人数与 90 天粗死亡率
flag_cols <- c("f_tumor_lysis", "f_obstruction", "f_hypovol_hemorrhage", "f_cardiorenal", "f_sepsis", "f_nephrotoxin")
s17_flags <- do.call(rbind, lapply(flag_cols, function(f) data.frame(flag = f,
  n_cancer = sum(ca[[f]] == 1), pct_cancer = 100 * mean(ca[[f]] == 1), d90_cancer_pct = 100 * mean(ca$d90[ca[[f]] == 1]),
  n_non = sum(flg[[f]][flg$cancer == 0] == 1), pct_non = 100 * mean(flg[[f]][flg$cancer == 0] == 1))))
write.csv(s17_flags, file.path(OUT_DIR, "s17_flags_nonexclusive.csv"), row.names = FALSE)

# ---- 5. Table S18:抗肿瘤治疗(仅肿瘤队列;描述性)----------------------------------------
# 参照 = 没有任何文档记录的治疗标志。免疫检查点抑制剂在本数据中为 0 例,无法估计(表中写明)。
ca <- ca |> mutate(
  tx_platinum = rx_platinum, tx_cytotoxic = rx_cytotoxic, tx_ici = rx_ici, tx_targeted = rx_targeted,
  tx_chemo_code = pmax(dx_chemo_encounter, dx_chemo_history), tx_hsct_cell = f_hsct_cell)
tx_cols <- c("tx_platinum", "tx_cytotoxic", "tx_ici", "tx_targeted", "tx_chemo_code", "tx_hsct_cell")
ca$tx_none <- as.numeric(rowSums(ca[, tx_cols]) == 0)
cat("无任何治疗标志:", sum(ca$tx_none), "/", nrow(ca), "\n")
ref <- ca[ca$tx_none == 1, ]
s18 <- do.call(rbind, lapply(tx_cols, function(f) {
  n1 <- sum(ca[[f]] == 1); ev <- if (n1) sum(ca$d90[ca[[f]] == 1]) else 0
  ok <- n1 >= MIN_N && ev >= MIN_EV
  e <- NULL
  if (ok) {
    d <- rbind(cbind(ref, grp = 0), cbind(ca[ca[[f]] == 1, ], grp = 1))
    e <- eff2(d, "d90", c("grp", cov_names), "grp")
  }
  data.frame(therapy_flag = f, n = n1, hosp_death_pct = if (n1) 100 * mean(ca$hosp_death[ca[[f]] == 1]) else NA,
             death90_pct = if (n1) 100 * mean(ca$d90[ca[[f]] == 1]) else NA,
             RR_vs_none = cell(e, "RR"), RD_vs_none = cell(e, "RD"),
             note = if (n1 == 0) "no patients; not estimable" else if (!ok) "too few patients/events; no estimate" else "")
}))
s18 <- rbind(data.frame(therapy_flag = "none documented (reference)", n = nrow(ref),
                        hosp_death_pct = 100 * mean(ref$hosp_death), death90_pct = 100 * mean(ref$d90),
                        RR_vs_none = NA, RD_vs_none = NA, note = "reference"), s18)
print(s18)
write.csv(s18, file.path(OUT_DIR, "s18_therapy.csv"), row.names = FALSE)
# ---- 5b. 敏感性分析:S17/S18 改用去肾脏成分的 SOFA(需要 2b 节已读入 SOFA_PATH)-------------
# S17/S18 的暴露是肿瘤/治疗标志,不是 AKI;肾脏分项反映 AKI 严重度,可能位于"肿瘤 -> AKI 严重度 -> 死亡"的通路上。
if (exists("nr")) {
  nr_of <- function(d) { d$sofa <- nr$sofa_nr[match(d$stay_id, nr$stay_id)]; d }
  # S17:各病因类别内,肿瘤 vs 非肿瘤(匹配样本)
  mm_nr <- nr_of(mm)
  s17_nr <- do.call(rbind, lapply(sort(unique(mm_nr$etio)), function(k) {
    d <- mm_nr[mm_nr$etio == k, ]
    ok <- sum(d$cancer == 1) >= MIN_N && sum(d$cancer == 0) >= MIN_N && sum(d$d90) >= MIN_EV
    e <- if (ok) eff2(d, "d90", c("cancer", cov_names), "cancer", "subclass") else NULL
    h <- if (ok) eff2(d, "hosp_death", c("cancer", cov_names), "cancer", "subclass") else NULL
    data.frame(etio = k, RR_d90 = cell(e, "RR"), RD_d90 = cell(e, "RD"), RR_hosp = cell(h, "RR"), RD_hosp = cell(h, "RD"))
  }))
  print(s17_nr)
  write.csv(s17_nr, file.path(OUT_DIR, "s17_etiology_sofa_nr.csv"), row.names = FALSE)
  # S18:各治疗标志 vs 无标志(肿瘤队列)
  ca_nr <- nr_of(ca); ref_nr <- ca_nr[ca_nr$tx_none == 1, ]
  s18_nr <- do.call(rbind, lapply(tx_cols, function(f) {
    n1 <- sum(ca_nr[[f]] == 1); ev <- if (n1) sum(ca_nr$d90[ca_nr[[f]] == 1]) else 0
    ok <- n1 >= MIN_N && ev >= MIN_EV; e <- NULL
    if (ok) {
      d <- rbind(cbind(ref_nr, grp = 0), cbind(ca_nr[ca_nr[[f]] == 1, ], grp = 1))
      e <- eff2(d, "d90", c("grp", cov_names), "grp")
    }
    data.frame(therapy_flag = f, n = n1, RR_vs_none = cell(e, "RR"), RD_vs_none = cell(e, "RD"))
  }))
  print(s18_nr)
  write.csv(s18_nr, file.path(OUT_DIR, "s18_therapy_sofa_nr.csv"), row.names = FALSE)
} else cat("[5b] 未读入 SOFA_PATH,跳过 S17/S18 的去肾脏成分 SOFA 敏感性分析\n")

cat("\n[16] 完成:s16_*.csv / s17_*.csv / s18_*.csv 已写入", OUT_DIR, "\n")
