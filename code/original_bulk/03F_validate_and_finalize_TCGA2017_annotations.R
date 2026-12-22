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
# 03F_validate_and_finalize_TCGA2017_annotations.R
# 目的：
# 1. 检查 cesc_hpv_subtype_filled.csv；
# 2. 将 hpv_group 改成更准确的 Other_non16_18_HPV；
# 3. 随机抽取10例供人工核对；
# 4. 输出14例病理-分子亚型交叉病例；
# 5. 只有把 FINALIZE 改成 TRUE 后，才替换正式注释文件。
# ============================================================

library(tidyverse)

project_dir <- Sys.getenv("CESC_PROJECT_ROOT")
setwd(project_dir)

filled_file <- "data/raw/cesc_hpv_subtype_filled.csv"
official_file <- "data/raw/cesc_hpv_subtype.csv"

# 第一次运行必须保持 FALSE。
# 完成人工核对后，再改成 TRUE 并重新运行。
FINALIZE <- identical(Sys.getenv("CESC_ANNOTATION_FINALIZE"), "YES_ISOLATED_ONLY")

if (!file.exists(filled_file)) {
  stop("没有找到：", filled_file)
}

filled <- read_csv(filled_file, show_col_types = FALSE)

# ---------- A. 基础QC ----------
stopifnot(nrow(filled) == 291)
stopifnot(n_distinct(filled$patient_id) == 291)
stopifnot(anyDuplicated(filled$patient_id) == 0)

required <- c(
  "patient_id", "hpv_group", "hpv_genotype",
  "hpv_integration", "histology_group",
  "molecular_subtype", "source_note"
)
missing_cols <- setdiff(required, names(filled))
if (length(missing_cols) > 0) {
  stop("缺少列：", paste(missing_cols, collapse = ", "))
}

# ---------- B. 修正HPV大组名称 ----------
# 不把所有非16/18型都称作“其他高危型”。
# 保留具体型别，在大组分析中统一写成 Other_non16_18_HPV。
filled <- filled |>
  mutate(
    hpv_group = case_when(
      hpv_genotype == "HPV16" ~ "HPV16",
      hpv_genotype == "HPV18" ~ "HPV18",
      hpv_genotype == "HPV_negative" ~ "HPV_negative",
      hpv_genotype == "Unknown" | is.na(hpv_genotype) ~ "Unknown",
      TRUE ~ "Other_non16_18_HPV"
    )
  )

write_csv(
  filled,
  "data/raw/cesc_hpv_subtype_filled_qc.csv",
  na = ""
)

cat("\n========== 注释汇总 ==========\n")
cat("患者数：", nrow(filled), "\n")
cat("重复患者：", anyDuplicated(filled$patient_id), "\n")

cat("\nHPV大组：\n")
print(table(filled$hpv_group, useNA = "ifany"))

cat("\nHPV具体型别：\n")
print(sort(table(filled$hpv_genotype, useNA = "ifany"), decreasing = TRUE))

cat("\nHPV整合：\n")
print(table(filled$hpv_integration, useNA = "ifany"))

cat("\n分子亚型：\n")
print(table(filled$molecular_subtype, useNA = "ifany"))

# ---------- C. 逻辑检查 ----------
logic_issues <- filled |>
  filter(
    (hpv_genotype == "HPV_negative" &
       hpv_integration != "HPV_negative") |
      (hpv_group == "HPV16" &
         hpv_genotype != "HPV16") |
      (hpv_group == "HPV18" &
         hpv_genotype != "HPV18") |
      (hpv_group == "Other_non16_18_HPV" &
         hpv_genotype %in% c("HPV16", "HPV18", "HPV_negative", "Unknown"))
  )

write_csv(
  logic_issues,
  "results/tables/TCGA2017_annotation_logic_issues_after_qc.csv"
)

cat("\n逻辑矛盾数：", nrow(logic_issues), "\n")

if (nrow(logic_issues) > 0) {
  stop("存在逻辑矛盾，请先检查输出表。")
}

# ---------- D. 修复随机抽样代码 ----------
eligible <- filled |>
  filter(
    hpv_group != "Unknown",
    molecular_subtype != "Unknown"
  )

sample_n <- min(10L, nrow(eligible))

set.seed(2026)
check10 <- eligible |>
  slice_sample(n = sample_n) |>
  mutate(
    expected_iCluster_code = case_when(
      molecular_subtype == "Keratin-low Squamous" ~ "C1",
      molecular_subtype == "Keratin-high Squamous" ~ "C2",
      molecular_subtype == "Adenocarcinoma-rich" ~ "C3",
      TRUE ~ NA_character_
    ),
    manual_check_Table3_HPV = "",
    manual_check_Table1_integration = "",
    manual_check_Table1_iCluster = "",
    manual_check_result = "",
    reviewer_note = ""
  ) |>
  arrange(patient_id)

write_csv(
  check10,
  "results/tables/TCGA2017_random_manual_check_10.csv",
  na = ""
)

cat(
  "\n已生成随机人工核对表：",
  "results/tables/TCGA2017_random_manual_check_10.csv\n"
)

# ---------- E. 14例病理-亚型交叉病例 ----------
review14 <- filled |>
  filter(
    molecular_subtype != "Unknown",
    (
      histology_group == "Adenocarcinoma" &
        molecular_subtype != "Adenocarcinoma-rich"
    ) |
      (
        histology_group == "Squamous" &
          molecular_subtype == "Adenocarcinoma-rich"
      )
  ) |>
  mutate(
    expected_iCluster_code = case_when(
      molecular_subtype == "Keratin-low Squamous" ~ "C1",
      molecular_subtype == "Keratin-high Squamous" ~ "C2",
      molecular_subtype == "Adenocarcinoma-rich" ~ "C3",
      TRUE ~ NA_character_
    ),
    manual_review_result = "",
    reviewer_note = ""
  ) |>
  arrange(molecular_subtype, histology_group, patient_id)

write_csv(
  review14,
  "results/tables/TCGA2017_histology_subtype_manual_review_with_check_columns.csv",
  na = ""
)

cat(
  "需人工复核的病理-亚型交叉病例数：",
  nrow(review14), "\n"
)

# ---------- F. 是否正式替换 ----------
if (!FINALIZE) {
  cat(
    "\n当前 FINALIZE = FALSE，因此没有覆盖正式文件。\n",
    "请先完成：\n",
    "1. 随机10例核对；\n",
    "2. 14例病理-亚型交叉病例核对；\n",
    "3. 确认逻辑矛盾为0。\n",
    "完成后把脚本中的 FINALIZE <- FALSE 改为 TRUE，再运行一次。\n"
  )
} else {
  backup_file <- paste0(
    "data/raw/cesc_hpv_subtype_before_finalize_",
    format(Sys.time(), "%Y%m%d_%H%M%S"),
    ".csv"
  )

  if (file.exists(official_file)) {
    file.copy(
      official_file,
      backup_file,
      overwrite = TRUE
    )
  }

  file.copy(
    "data/raw/cesc_hpv_subtype_filled_qc.csv",
    official_file,
    overwrite = TRUE
  )

  final <- read_csv(official_file, show_col_types = FALSE)

  stopifnot(nrow(final) == 291)
  stopifnot(n_distinct(final$patient_id) == 291)
  stopifnot(anyDuplicated(final$patient_id) == 0)

  cat("\n正式注释文件已更新：", official_file, "\n")
  cat("旧文件备份：", backup_file, "\n")
}
