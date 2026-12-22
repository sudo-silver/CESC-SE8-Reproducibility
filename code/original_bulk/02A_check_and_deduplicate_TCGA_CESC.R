# CESC SE8 analysis; run in a separate local project.
local({
  p <- Sys.getenv('CESC_PROJECT_ROOT', unset='')
  if (!nzchar(p) || !dir.exists(p) ||
      !identical(Sys.getenv('CESC_REPO_EXECUTION_APPROVED'), 'YES_ISOLATED_REPRODUCTION'))
    stop('Set an approved isolated project root.')
  p <- normalizePath(p,winslash='/',mustWork=TRUE)
  mark <- file.path(p,'.CESC_REPRODUCTION_ROOT')
  if (!file.exists(mark) || !identical(readLines(mark,warn=FALSE),'CESC ISOLATED REPRODUCTION ONLY'))
    stop('Missing isolated-root marker.')
  setwd(p)
})

# ============================================================
# 02A_check_and_deduplicate_TCGA_CESC.R
# 目的：
# 1) 检查 CESC_SE_clinical_merged.csv 是否有同一患者多条记录；
# 2) 优先保留 TCGA 原发实体瘤样本（sample type code 01）；
# 3) 同一患者同一类型仍有多条时，按样本条码字母数字顺序固定保留第一条；
# 4) 输出患者级数据、重复明细和删除记录清单。
# ============================================================

library(tidyverse)

project_dir <- Sys.getenv("CESC_PROJECT_ROOT")
setwd(project_dir)

input_file <- "data/processed/CESC_SE_clinical_merged.csv"
output_file <- "data/processed/CESC_SE_clinical_merged_patient_level.csv"
duplicate_detail_file <- "results/tables/CESC_duplicate_patient_records_before_dedup.csv"
removed_file <- "results/tables/CESC_records_removed_by_dedup.csv"
selection_file <- "results/tables/CESC_duplicate_selection_audit.csv"

if (!file.exists(input_file)) {
  stop("没有找到：", input_file,
       "\n请先成功运行 R/02_merge_TCGA_clinical_and_survival.R")
}

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

dat <- read_csv(input_file, show_col_types = FALSE)

required_cols <- c("patient_id", "Sample")
missing_cols <- setdiff(required_cols, names(dat))
if (length(missing_cols) > 0) {
  stop("输入文件缺少列：", paste(missing_cols, collapse = ", "))
}

# 统一 TCGA 条码格式：有些文件可能把连字符变为点
dat2 <- dat |>
  mutate(
    Sample_original = Sample,
    Sample_clean = str_replace_all(as.character(Sample), "\\.", "-"),
    patient_id = substr(as.character(patient_id), 1, 12),

    # TCGA 完整样本条码示例：PROJECT-XX-XXXX-01A
    # 第 14–15 个字符是样本类型代码
    sample_type_code = if_else(
      nchar(Sample_clean) >= 15,
      substr(Sample_clean, 14, 15),
      NA_character_
    ),

    sample_type_name = case_when(
      sample_type_code == "01" ~ "Primary Solid Tumor",
      sample_type_code == "02" ~ "Recurrent Solid Tumor",
      sample_type_code == "05" ~ "Additional New Primary",
      sample_type_code == "06" ~ "Metastatic",
      sample_type_code == "07" ~ "Additional Metastatic",
      sample_type_code == "08" ~ "Human Tumor Original Cells",
      sample_type_code == "10" ~ "Blood Derived Normal",
      sample_type_code == "11" ~ "Solid Tissue Normal",
      is.na(sample_type_code) ~ "Unknown / barcode too short",
      TRUE ~ paste0("Other code ", sample_type_code)
    ),

    # 主分析的预设优先顺序：
    # 原发肿瘤 > 新原发 > 复发 > 转移 > 其他
    sample_priority = case_when(
      sample_type_code == "01" ~ 1L,
      sample_type_code == "05" ~ 2L,
      sample_type_code == "02" ~ 3L,
      sample_type_code == "06" ~ 4L,
      sample_type_code == "07" ~ 5L,
      sample_type_code == "08" ~ 6L,
      TRUE ~ 99L
    )
  ) |>
  add_count(patient_id, name = "n_records_before_dedup")

cat("\n========== 去重前检查 ==========\n")
cat("总记录数：", nrow(dat2), "\n")
cat("独立患者数：", n_distinct(dat2$patient_id), "\n")
cat("多出的重复记录数：",
    nrow(dat2) - n_distinct(dat2$patient_id), "\n")
cat("存在重复的患者数：",
    n_distinct(dat2$patient_id[dat2$n_records_before_dedup > 1]),
    "\n")

duplicate_detail <- dat2 |>
  filter(n_records_before_dedup > 1) |>
  arrange(patient_id, sample_priority, Sample_clean)

write_csv(duplicate_detail, duplicate_detail_file)

if (nrow(duplicate_detail) > 0) {
  cat("\n重复患者明细：\n")
  print(
    duplicate_detail |>
      select(
        patient_id, Sample_original, Sample_clean,
        sample_type_code, sample_type_name,
        n_records_before_dedup
      ),
    n = Inf
  )
} else {
  cat("\n没有发现患者重复，不需要去重。\n")
}

# 排序后，每位患者保留第一条：
# 先按预设样本类型优先级，再按完整样本条码排序。
ranked <- dat2 |>
  arrange(patient_id, sample_priority, Sample_clean) |>
  group_by(patient_id) |>
  mutate(
    record_rank_within_patient = row_number(),
    keep_for_patient_level = record_rank_within_patient == 1
  ) |>
  ungroup()

selection_audit <- ranked |>
  filter(n_records_before_dedup > 1) |>
  select(
    patient_id, Sample_original, Sample_clean,
    sample_type_code, sample_type_name, sample_priority,
    record_rank_within_patient, keep_for_patient_level,
    everything()
  )

write_csv(selection_audit, selection_file)

removed <- ranked |>
  filter(!keep_for_patient_level)

write_csv(removed, removed_file)

patient_level <- ranked |>
  filter(keep_for_patient_level) |>
  select(
    -Sample_original,
    -Sample_clean,
    -sample_type_code,
    -sample_type_name,
    -sample_priority,
    -n_records_before_dedup,
    -record_rank_within_patient,
    -keep_for_patient_level
  )

# 最终严格验证：每位患者只能一行
if (anyDuplicated(patient_level$patient_id) != 0) {
  stop("去重失败：输出文件仍存在重复 patient_id。")
}

write_csv(patient_level, output_file)

cat("\n========== 去重后检查 ==========\n")
cat("患者级记录数：", nrow(patient_level), "\n")
cat("独立患者数：", n_distinct(patient_level$patient_id), "\n")
cat("患者编号重复数：", anyDuplicated(patient_level$patient_id), "\n")
cat("死亡事件数：", sum(patient_level$OS_event, na.rm = TRUE), "\n")
cat("有分期资料人数：", sum(!is.na(patient_level$stage_group)), "\n")

cat("\n输出文件：\n")
cat("1. 患者级数据：", output_file, "\n")
cat("2. 去重前重复明细：", duplicate_detail_file, "\n")
cat("3. 删除记录清单：", removed_file, "\n")
cat("4. 选择审计表：", selection_file, "\n")

cat(
  "\n下一步：用患者级文件重新做 Cox，",
  "并让 HPV 注释脚本读取 patient_level 文件。\n"
)
