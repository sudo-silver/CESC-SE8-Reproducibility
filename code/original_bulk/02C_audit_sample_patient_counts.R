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
# 02C_audit_sample_patient_counts.R
# 目的：解释 307样本→305患者→293记录→291患者 的每一步
# ============================================================

library(tidyverse)

project_dir <- Sys.getenv("CESC_PROJECT_ROOT")
setwd(project_dir)

s13_file <- "data/processed/CESC_SE_original_S13.csv"
merged_file <- "data/processed/CESC_SE_clinical_merged.csv"
patient_file <- "data/processed/CESC_SE_clinical_merged_patient_level.csv"

for (f in c(s13_file, merged_file, patient_file)) {
  if (!file.exists(f)) {
    stop("缺少文件：", f)
  }
}

s13 <- read_csv(s13_file, show_col_types = FALSE) |>
  mutate(
    patient_id = substr(patient_id, 1, 12),
    Sample_clean = str_replace_all(Sample, "\\.", "-")
  )

merged <- read_csv(merged_file, show_col_types = FALSE) |>
  mutate(
    patient_id = substr(patient_id, 1, 12),
    Sample_clean = str_replace_all(Sample, "\\.", "-")
  )

patient <- read_csv(patient_file, show_col_types = FALSE) |>
  mutate(
    patient_id = substr(patient_id, 1, 12),
    Sample_clean = str_replace_all(Sample, "\\.", "-")
  )

summary_counts <- tibble(
  stage = c(
    "Original S13 sample-level",
    "Original S13 patient-level",
    "After clinical/survival merge",
    "After patient-level deduplication"
  ),
  n = c(
    nrow(s13),
    n_distinct(s13$patient_id),
    nrow(merged),
    nrow(patient)
  )
)

print(summary_counts)

# S13 中存在多个样本的患者
s13_duplicates <- s13 |>
  add_count(patient_id, name = "n_samples") |>
  filter(n_samples > 1) |>
  arrange(patient_id, Sample_clean)

write_csv(
  s13_duplicates,
  "results/tables/CESC_S13_patients_with_multiple_samples.csv"
)

# 从 307 到 293 时被排除的样本
excluded_after_merge <- s13 |>
  anti_join(
    merged |> select(Sample_clean),
    by = "Sample_clean"
  )

write_csv(
  excluded_after_merge,
  "results/tables/CESC_S13_samples_excluded_after_clinical_survival_merge.csv"
)

# 从 293 到 291 时被去除的重复记录
removed_by_dedup <- merged |>
  anti_join(
    patient |> select(Sample_clean),
    by = "Sample_clean"
  )

write_csv(
  removed_by_dedup,
  "results/tables/CESC_samples_removed_at_patient_deduplication.csv"
)

cat("\n========== 数量解释 ==========\n")
cat("S13 样本数：", nrow(s13), "\n")
cat("S13 独立患者数：", n_distinct(s13$patient_id), "\n")
cat("S13 多出的样本记录数：",
    nrow(s13) - n_distinct(s13$patient_id), "\n")
cat("临床/生存合并后记录数：", nrow(merged), "\n")
cat("因临床匹配或生存终点不可用而排除的样本数：",
    nrow(excluded_after_merge), "\n")
cat("合并后独立患者数：", n_distinct(merged$patient_id), "\n")
cat("患者级去重删除记录数：", nrow(removed_by_dedup), "\n")
cat("最终独立患者数：", nrow(patient), "\n")

cat("\n被排除的 14 条记录请查看：\n")
cat("results/tables/CESC_S13_samples_excluded_after_clinical_survival_merge.csv\n")
