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
# 03A_create_cesc_hpv_annotation_file_patient_level.R
# 目的：
# 使用患者级数据生成一位患者一行的 HPV/组织学/分子亚型注释表
# ============================================================

library(tidyverse)

project_dir <- Sys.getenv("CESC_PROJECT_ROOT")
setwd(project_dir)

input_file <- paste0(
  "data/processed/",
  "CESC_SE_clinical_merged_patient_level.csv"
)

output_file <- "data/raw/cesc_hpv_subtype.csv"
codebook_file <- "data/raw/cesc_hpv_subtype_codebook.csv"

if (!file.exists(input_file)) {
  stop(
    "没有找到患者级文件：", input_file, "\n",
    "请先运行 02A_check_and_deduplicate_TCGA_CESC.R"
  )
}

dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)

dat <- read_csv(input_file, show_col_types = FALSE)

if (!"patient_id" %in% names(dat)) {
  stop("患者级文件缺少 patient_id 列。")
}

stopifnot(anyDuplicated(dat$patient_id) == 0)
stopifnot(nrow(dat) == n_distinct(dat$patient_id))

# 若已有 HPV 注释文件，则优先保留已经人工填写的内容
old_annotation <- NULL

if (file.exists(output_file)) {
  old_annotation <- read_csv(output_file, show_col_types = FALSE) |>
    mutate(patient_id = substr(patient_id, 1, 12)) |>
    distinct(patient_id, .keep_all = TRUE)

  backup_name <- paste0(
    "data/raw/cesc_hpv_subtype_backup_",
    format(Sys.time(), "%Y%m%d_%H%M%S"),
    ".csv"
  )

  file.copy(
    output_file,
    backup_name,
    overwrite = TRUE
  )

  cat("旧 HPV 注释文件已备份为：", backup_name, "\n")
}

new_annotation <- dat |>
  mutate(patient_id = substr(patient_id, 1, 12)) |>
  arrange(patient_id) |>
  distinct(patient_id, .keep_all = TRUE) |>
  transmute(
    patient_id = patient_id,
    hpv_group = NA_character_,
    hpv_genotype = NA_character_,
    hpv_integration = NA_character_,
    histology_group = if ("histology_group" %in% names(dat)) {
      as.character(histology_group)
    } else {
      NA_character_
    },
    molecular_subtype = NA_character_,
    source_note = NA_character_
  )

if (!is.null(old_annotation)) {

  keep_old_cols <- intersect(
    c(
      "patient_id", "hpv_group", "hpv_genotype",
      "hpv_integration", "molecular_subtype",
      "source_note"
    ),
    names(old_annotation)
  )

  old_small <- old_annotation |>
    select(all_of(keep_old_cols))

  new_annotation <- new_annotation |>
    left_join(
      old_small,
      by = "patient_id",
      suffix = c("", "_old")
    )

  for (v in c(
    "hpv_group", "hpv_genotype",
    "hpv_integration", "molecular_subtype",
    "source_note"
  )) {
    old_v <- paste0(v, "_old")

    if (old_v %in% names(new_annotation)) {
      new_annotation[[v]] <- coalesce(
        new_annotation[[old_v]],
        new_annotation[[v]]
      )
    }
  }

  new_annotation <- new_annotation |>
    select(
      patient_id,
      hpv_group,
      hpv_genotype,
      hpv_integration,
      histology_group,
      molecular_subtype,
      source_note
    )
}

write_csv(
  new_annotation,
  output_file,
  na = ""
)

codebook <- tribble(
  ~column, ~recommended_values, ~meaning,
  "patient_id",
  "PROJECT-XX-XXXX",
  "TCGA 患者编号，固定前 12 个字符",
  "hpv_group",
  "HPV16; HPV18; Other_high_risk_HPV; HPV_negative; Unknown",
  "主要 HPV 分组",
  "hpv_genotype",
  "HPV16; HPV18; HPV31; HPV33; HPV45; HPV52; HPV58; etc.",
  "具体 HPV 型别",
  "hpv_integration",
  "Integrated; Non-integrated; HPV_negative; Unknown",
  "HPV 整合状态",
  "histology_group",
  "Squamous; Adenocarcinoma; Adenosquamous; Other/unknown",
  "组织学类型",
  "molecular_subtype",
  "Keratin-low Squamous; Keratin-high Squamous; Adenocarcinoma-rich; Unknown",
  "TCGA 2017 分子亚型",
  "source_note",
  "TCGA2017_Table3; TCGA2017_supplement; GDC_clinical",
  "记录数据来源"
)

write_csv(
  codebook,
  codebook_file
)

cat("\n========== HPV 注释表生成完成 ==========\n")
cat("患者数：", nrow(new_annotation), "\n")
cat("独立患者数：", n_distinct(new_annotation$patient_id), "\n")
cat("重复患者编号：", anyDuplicated(new_annotation$patient_id), "\n")
cat("输出：", output_file, "\n")
cat("字段说明：", codebook_file, "\n")

cat("\n组织学分组：\n")
print(
  table(
    new_annotation$histology_group,
    useNA = "ifany"
  )
)
