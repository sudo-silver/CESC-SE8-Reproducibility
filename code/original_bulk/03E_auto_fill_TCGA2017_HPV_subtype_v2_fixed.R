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
# 03E_auto_fill_TCGA2017_HPV_subtype_v2.R
#
# 目的：
# 直接读取 TCGA 2017 官方原始 Supplementary Table 1 和 Table 3，
# 自动把 HPV 型别、HPV 分组、HPV 整合、组织学和分子亚型
# 合并到 291 位患者的 data/raw/cesc_hpv_subtype.csv。
#
# 不会覆盖原空白表。主要输出：
# data/raw/cesc_hpv_subtype_filled.csv
# ============================================================

library(tidyverse)
library(readxl)
library(janitor)

# ---------- 0. 项目目录 ----------
project_dir <- Sys.getenv("CESC_PROJECT_ROOT")
setwd(project_dir)

dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

target_file <- "data/raw/cesc_hpv_subtype.csv"
output_file <- "data/raw/cesc_hpv_subtype_filled.csv"

if (!file.exists(target_file)) {
  stop(
    "没有找到患者级空白注释表：", target_file, "\n",
    "请先运行 03A_create_cesc_hpv_annotation_file_patient_level.R。"
  )
}

# ---------- 1. 在整个项目目录中寻找两张官方 Excel ----------
all_xlsx <- list.files(
  path = ".",
  pattern = "\\.xlsx$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

find_one_file <- function(pattern, description) {
  hits <- all_xlsx[
    str_detect(
      basename(all_xlsx),
      regex(pattern, ignore_case = TRUE)
    )
  ]

  if (length(hits) == 0) {
    stop(
      "没有找到", description, "。\n",
      "预期文件名含：", pattern, "\n",
      "请确认官方补充表已解压在 the isolated project 内。"
    )
  }

  if (length(hits) > 1) stop("Multiple workbook candidates; retain the exact source.")

  hits[1]
}

table1_file <- find_one_file(
  "Supplemental Table 1.*CESC_Data_Summary",
  "Supplementary Table 1"
)

table3_file <- find_one_file(
  "Supplemental Table 3.*HPV_Consensus",
  "Supplementary Table 3"
)

cat("\n找到 Table 1：", normalizePath(table1_file), "\n")
cat("找到 Table 3：", normalizePath(table3_file), "\n")

# ---------- 2. 检查工作表 ----------
table1_sheets <- excel_sheets(table1_file)
table3_sheets <- excel_sheets(table3_file)

cat("\nTable 1 工作表：\n")
print(table1_sheets)
cat("\nTable 3 工作表：\n")
print(table3_sheets)

sheet1 <- table1_sheets[
  str_detect(
    table1_sheets,
    regex("^supplemental table$", ignore_case = TRUE)
  )
]

sheet3 <- table3_sheets[
  str_detect(
    table3_sheets,
    regex("^HPV main$", ignore_case = TRUE)
  )
]

if (length(sheet1) == 0) {
  stop("Table 1 中没有找到工作表：supplemental table")
}
if (length(sheet3) == 0) {
  stop("Table 3 中没有找到工作表：HPV main")
}

sheet1 <- sheet1[1]
sheet3 <- sheet3[1]

# ---------- 3. 读取原始表 ----------
# 第一行作为列名。repair 保留唯一列名。
t1_raw <- read_excel(
  table1_file,
  sheet = sheet1,
  col_names = TRUE,
  .name_repair = "unique"
)

t3_raw <- read_excel(
  table3_file,
  sheet = sheet3,
  col_names = TRUE,
  .name_repair = "unique"
)

cat("\nTable 1：", nrow(t1_raw), "行，", ncol(t1_raw), "列\n")
cat("Table 3：", nrow(t3_raw), "行，", ncol(t3_raw), "列\n")

# 保存列名，方便审计
write_csv(
  tibble(
    table = "Table1",
    column_number = seq_along(names(t1_raw)),
    original_column_name = names(t1_raw),
    clean_column_name = make_clean_names(names(t1_raw))
  ),
  "results/tables/TCGA2017_Table1_column_names.csv"
)

write_csv(
  tibble(
    table = "Table3",
    column_number = seq_along(names(t3_raw)),
    original_column_name = names(t3_raw),
    clean_column_name = make_clean_names(names(t3_raw))
  ),
  "results/tables/TCGA2017_Table3_column_names.csv"
)

# 为方便匹配，内部使用 clean_names
t1 <- t1_raw |> clean_names()
t3 <- t3_raw |> clean_names()

# ---------- 4. 通用列识别函数 ----------
tcga_pattern <- "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}"

count_tcga <- function(x) {
  sum(
    str_detect(
      str_to_upper(as.character(x)),
      tcga_pattern
    ),
    na.rm = TRUE
  )
}

find_id_column <- function(df, table_name) {
  scores <- vapply(df, count_tcga, numeric(1))
  best <- names(scores)[which.max(scores)]

  if (max(scores) < 20) {
    stop(
      table_name,
      "中没有识别到可靠的 TCGA 编号列。最大命中数仅为：",
      max(scores)
    )
  }

  cat(
    table_name, "识别的患者/样本编号列：",
    best, "（TCGA命中", max(scores), "条）\n"
  )

  best
}

find_name_column <- function(df, patterns, description, required = TRUE) {
  nm <- names(df)

  hit <- nm[
    reduce(
      patterns,
      ~ .x | str_detect(nm, regex(.y, ignore_case = TRUE)),
      .init = rep(FALSE, length(nm))
    )
  ]

  if (length(hit) == 0) {
    if (required) {
      stop(
        "无法按列名找到", description, "。\n",
        "请查看 results/tables 中的列名清单。"
      )
    }
    return(NA_character_)
  }

  cat(description, "候选列：", paste(hit, collapse = ", "), "\n")
  hit[1]
}

normalize_patient_id <- function(x) {
  x <- str_replace_all(as.character(x), "\\.", "-")
  x <- str_to_upper(str_squish(x))
  if_else(
    str_detect(x, tcga_pattern),
    str_extract(x, "TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}"),
    NA_character_
  )
}

# ---------- 5. 提取 Table 1 ----------
t1_id_col <- find_id_column(t1, "Table 1")

# 根据您扫描结果中的官方字段名识别
# 组织学不再从 Table 1 自动猜测。
# 原患者级目标表已经含有来自 GDC 的 histology_group；
# 旧版曾把 age_at_initial_pathologic_diagnosis 误识别为组织学列。
t1_hist_col <- NA_character_
cat(
  "Table 1 组织学列：不自动读取；",
  "正式分析保留患者级 GDC histology_group。\n"
)

t1_int_col <- find_name_column(
  t1,
  c(
    "^clin_hpv_int1$",
    "hpv_int1",
    "primary.*hpv.*integr",
    "hpv.*integr"
  ),
  "Table 1 HPV整合列",
  required = TRUE
)

t1_subtype_col <- find_name_column(
  t1,
  c(
    "^samp_i_cluster_all_k3$",
    "i_cluster_all_k3",
    "icluster_all_k3",
    "icluster.*k3"
  ),
  "Table 1 iCluster三分类列",
  required = TRUE
)

# Table 1 也可能有 HPV Hcall，用作 Table 3 未覆盖病例的后备
t1_hpv_col <- find_name_column(
  t1,
  c(
    "^clin_hpv_hcall$",
    "hpv_hcall",
    "hpv.*call"
  ),
  "Table 1 HPV Hcall列",
  required = FALSE
)

pull_or_na <- function(df, col_name) {
  if (is.na(col_name) || !col_name %in% names(df)) {
    rep(NA_character_, nrow(df))
  } else {
    as.character(df[[col_name]])
  }
}

t1_extract <- tibble(
  patient_id = normalize_patient_id(t1[[t1_id_col]]),
  histology_raw_t1 = pull_or_na(t1, t1_hist_col),
  hpv_raw_t1 = pull_or_na(t1, t1_hpv_col),
  integration_raw_t1 = pull_or_na(t1, t1_int_col),
  subtype_raw_t1 = pull_or_na(t1, t1_subtype_col)
) |>
  filter(!is.na(patient_id)) |>
  distinct(patient_id, .keep_all = TRUE)

cat("Table 1 提取到独立患者：", nrow(t1_extract), "\n")

# ---------- 6. 提取 Table 3 ----------
t3_id_col <- find_id_column(t3, "Table 3")

# HPV型别：优先按列值识别。
# 从非ID列中选择最像 HPV16/18/45 等型别的一列。
hpv_value_score <- function(x) {
  z <- str_to_upper(str_squish(as.character(x)))

  sum(
    str_detect(
      z,
      "^HPV[- _]?[0-9]+$|^HPV[ _-]?NEG|^NEGATIVE$|^NO HPV$"
    ),
    na.rm = TRUE
  )
}

t3_non_id <- setdiff(names(t3), t3_id_col)
hpv_scores <- vapply(t3[t3_non_id], hpv_value_score, numeric(1))
t3_hpv_col <- names(hpv_scores)[which.max(hpv_scores)]

if (max(hpv_scores) < 20) {
  stop(
    "Table 3 中没有识别到可靠的 HPV 型别列；最大命中数：",
    max(hpv_scores)
  )
}

cat(
  "Table 3 识别的HPV型别列：",
  t3_hpv_col,
  "（HPV型别命中", max(hpv_scores), "条）\n"
)

t3_extract <- tibble(
  patient_id = normalize_patient_id(t3[[t3_id_col]]),
  hpv_raw_t3 = as.character(t3[[t3_hpv_col]])
) |>
  filter(!is.na(patient_id)) |>
  distinct(patient_id, .keep_all = TRUE)

cat("Table 3 提取到独立患者：", nrow(t3_extract), "\n")

# ---------- 7. 标准化字段 ----------
clean_blank <- function(x) {
  x <- str_squish(as.character(x))
  x[x %in% c("", "NA", "N/A", "na", "n/a", "-", ".", "null")] <-
    NA_character_
  x
}

normalize_hpv <- function(x) {
  x <- clean_blank(x)
  z <- str_to_upper(
    str_replace_all(x, "[ _-]", "")
  )

  case_when(
    is.na(x) ~ NA_character_,
    z %in% c(
      "HPVNEGATIVE", "NEGATIVE", "NOHPV",
      "NONE", "HPVNEG", "NEG"
    ) ~ "HPV_negative",
    str_detect(z, "^HPV[0-9]+$") ~ z,
    str_detect(z, "^[0-9]+$") ~ paste0("HPV", z),
    TRUE ~ x
  )
}

normalize_hpv_group <- function(genotype) {
  case_when(
    genotype == "HPV16" ~ "HPV16",
    genotype == "HPV18" ~ "HPV18",
    genotype == "HPV_negative" ~ "HPV_negative",
    str_detect(genotype, "^HPV[0-9]+$") ~ "Other_high_risk_HPV",
    TRUE ~ "Unknown"
  )
}

normalize_integration <- function(x, genotype) {
  x <- clean_blank(x)
  z <- str_to_lower(x)

  case_when(
    genotype == "HPV_negative" ~ "HPV_negative",
    is.na(x) ~ "Unknown",

    # 先识别否定表达，必须放在 Integrated 之前
    str_detect(
      z,
      "non.?integrat|not.?integrat|no integration|not detected|episom"
    ) ~ "Non-integrated",

    z %in% c(
      "no", "n", "0", "false", "negative", "absent"
    ) ~ "Non-integrated",

    str_detect(z, "integrat|fusion") ~ "Integrated",

    z %in% c(
      "yes", "y", "1", "true", "positive", "present"
    ) ~ "Integrated",

    TRUE ~ "Unknown"
  )
}

normalize_histology <- function(x) {
  z <- str_to_lower(clean_blank(x))

  case_when(
    str_detect(z, "adenosquamous") ~ "Adenosquamous",
    str_detect(z, "squamous") ~ "Squamous",
    str_detect(z, "adenocarcinoma|adeno") ~ "Adenocarcinoma",
    is.na(z) ~ NA_character_,
    TRUE ~ "Other/unknown"
  )
}

normalize_subtype <- function(x) {
  x <- clean_blank(x)
  z <- str_to_lower(x)

  case_when(
    is.na(x) ~ NA_character_,

    # TCGA 2017 Supplementary Table 1 的官方 SAMP:iCluster_All_k3 编码：
    # C1 = Keratin-low；C2 = Keratin-high；C3 = Adenocarcinoma-rich。
    z == "c1" ~ "Keratin-low Squamous",
    z == "c2" ~ "Keratin-high Squamous",
    z == "c3" ~ "Adenocarcinoma-rich",

    str_detect(
      z,
      "keratin.?low|squamous.?low|low.?keratin"
    ) ~ "Keratin-low Squamous",

    str_detect(
      z,
      "keratin.?high|squamous.?high|high.?keratin"
    ) ~ "Keratin-high Squamous",

    str_detect(
      z,
      "adenocarcinoma.?rich|^adenocarcinoma$|^adeno$"
    ) ~ "Adenocarcinoma-rich",

    TRUE ~ as.character(x)
  )
}

# 先保存原始取值，便于判断分子亚型是否已经是文字标签
raw_value_audit <- bind_rows(
  t1_extract |>
    count(subtype_raw_t1, name = "n") |>
    mutate(variable = "Table1 subtype_raw"),
  t1_extract |>
    count(integration_raw_t1, name = "n") |>
    rename(subtype_raw_t1 = integration_raw_t1) |>
    mutate(variable = "Table1 integration_raw"),
  t3_extract |>
    count(hpv_raw_t3, name = "n") |>
    rename(subtype_raw_t1 = hpv_raw_t3) |>
    mutate(variable = "Table3 HPV_raw")
) |>
  rename(raw_value = subtype_raw_t1) |>
  select(variable, raw_value, n)

write_csv(
  raw_value_audit,
  "results/tables/TCGA2017_raw_annotation_values.csv"
)

t1_clean <- t1_extract |>
  mutate(
    histology_from_t1 = normalize_histology(histology_raw_t1),
    hpv_from_t1 = normalize_hpv(hpv_raw_t1),
    integration_from_t1 = normalize_integration(
      integration_raw_t1,
      hpv_from_t1
    ),
    subtype_from_t1 = normalize_subtype(subtype_raw_t1)
  )

t3_clean <- t3_extract |>
  mutate(
    hpv_from_t3 = normalize_hpv(hpv_raw_t3)
  )

# 保存 iCluster 编码映射审计表
icluster_mapping_audit <- t1_clean |>
  count(
    subtype_raw_t1,
    subtype_from_t1,
    name = "n"
  ) |>
  arrange(subtype_raw_t1)

write_csv(
  icluster_mapping_audit,
  "results/tables/TCGA2017_iCluster_code_mapping_audit.csv"
)

cat("\nTCGA 2017 iCluster编码映射：\n")
print(icluster_mapping_audit, n = Inf)

# ---------- 8. 防止错误映射数字iCluster ----------
subtype_unresolved <- t1_clean |>
  filter(
    !is.na(subtype_raw_t1),
    !subtype_from_t1 %in% c(
      "Keratin-low Squamous",
      "Keratin-high Squamous",
      "Adenocarcinoma-rich"
    )
  ) |>
  count(subtype_raw_t1, subtype_from_t1, name = "n")

if (nrow(subtype_unresolved) > 0) {
  write_csv(
    subtype_unresolved,
    "results/tables/TCGA2017_unresolved_iCluster_values.csv"
  )

  cat("\n警告：发现尚未映射的iCluster原始值：\n")
  print(subtype_unresolved, n = Inf)

  stop(
    "iCluster列不是明确的文字标签，程序拒绝猜测数字与亚型的对应关系。\n",
    "请查看 results/tables/TCGA2017_unresolved_iCluster_values.csv，",
    "并把结果发给指导者后再设定映射。"
  )
}

# ---------- 9. 读取291位患者目标表并自动合并 ----------
target <- read_csv(
  target_file,
  show_col_types = FALSE
) |>
  mutate(
    patient_id = normalize_patient_id(patient_id)
  ) |>
  distinct(patient_id, .keep_all = TRUE)

if (nrow(target) != 291) {
  warning(
    "目标注释表不是291行，实际为：", nrow(target),
    "。请确认使用的是患者级文件。"
  )
}

if (anyDuplicated(target$patient_id) != 0) {
  stop("目标注释表中仍有重复 patient_id。")
}

filled <- target |>
  left_join(
    t1_clean |>
      select(
        patient_id,
        histology_from_t1,
        hpv_from_t1,
        integration_from_t1,
        subtype_from_t1
      ),
    by = "patient_id"
  ) |>
  left_join(
    t3_clean |>
      select(
        patient_id,
        hpv_from_t3
      ),
    by = "patient_id"
  ) |>
  mutate(
    # HPV型别优先使用Table 3，Table 1作为后备
    hpv_genotype = coalesce(
      hpv_from_t3,
      hpv_from_t1,
      clean_blank(hpv_genotype),
      "Unknown"
    ),

    hpv_group = normalize_hpv_group(hpv_genotype),

    # HPV整合使用Table 1官方 primary variable CLIN:HPV_int1
    hpv_integration = case_when(
      hpv_genotype == "HPV_negative" ~ "HPV_negative",
      !is.na(integration_from_t1) ~ integration_from_t1,
      TRUE ~ coalesce(clean_blank(hpv_integration), "Unknown")
    ),

    # GDC组织学已存在时保留；只有不明时才用Table 1补充
    histology_group = case_when(
      is.na(histology_group) |
        histology_group == "" |
        histology_group == "Other/unknown" ~
        coalesce(histology_from_t1, "Other/unknown"),
      TRUE ~ histology_group
    ),

    molecular_subtype = coalesce(
      subtype_from_t1,
      clean_blank(molecular_subtype),
      "Unknown"
    ),

    source_note = case_when(
      !is.na(hpv_from_t3) &
        !is.na(integration_from_t1) &
        !is.na(subtype_from_t1) ~
        paste0(
          "HPV genotype:TCGA2017_Table3;",
          " integration/subtype:TCGA2017_Table1"
        ),

      !is.na(hpv_from_t3) &
        !is.na(integration_from_t1) ~
        "HPV genotype:TCGA2017_Table3; integration:TCGA2017_Table1",

      !is.na(hpv_from_t3) ~
        "HPV genotype:TCGA2017_Table3",

      !is.na(hpv_from_t1) |
        !is.na(integration_from_t1) |
        !is.na(subtype_from_t1) ~
        "TCGA2017_Table1",

      TRUE ~ "No_TCGA2017_annotation"
    )
  ) |>
  select(
    patient_id,
    hpv_group,
    hpv_genotype,
    hpv_integration,
    histology_group,
    molecular_subtype,
    source_note
  )

stopifnot(nrow(filled) == n_distinct(filled$patient_id))
stopifnot(anyDuplicated(filled$patient_id) == 0)

write_csv(
  filled,
  output_file,
  na = ""
)

# 分子亚型与GDC组织学交叉表，作为映射合理性检查
histology_subtype_crosstab <- filled |>
  count(
    molecular_subtype,
    histology_group,
    name = "n"
  ) |>
  arrange(molecular_subtype, desc(n))

write_csv(
  histology_subtype_crosstab,
  "results/tables/TCGA2017_iCluster_by_GDC_histology.csv"
)

cat("\n分子亚型 × GDC组织学：\n")
print(histology_subtype_crosstab, n = Inf)

# ---------- 10. 生成覆盖率和一致性审计 ----------
audit <- tibble(
  item = c(
    "Target patient-level cohort",
    "Matched to TCGA2017 Table 1",
    "Matched to TCGA2017 Table 3",
    "HPV16",
    "HPV18",
    "Other high-risk HPV",
    "HPV negative",
    "HPV unknown",
    "Integrated",
    "Non-integrated",
    "Integration unknown",
    "Keratin-low Squamous",
    "Keratin-high Squamous",
    "Adenocarcinoma-rich",
    "Molecular subtype unknown"
  ),
  n = c(
    nrow(filled),
    sum(filled$patient_id %in% t1_clean$patient_id),
    sum(filled$patient_id %in% t3_clean$patient_id),
    sum(filled$hpv_group == "HPV16"),
    sum(filled$hpv_group == "HPV18"),
    sum(filled$hpv_group == "Other_high_risk_HPV"),
    sum(filled$hpv_group == "HPV_negative"),
    sum(filled$hpv_group == "Unknown"),
    sum(filled$hpv_integration == "Integrated"),
    sum(filled$hpv_integration == "Non-integrated"),
    sum(filled$hpv_integration == "Unknown"),
    sum(filled$molecular_subtype == "Keratin-low Squamous"),
    sum(filled$molecular_subtype == "Keratin-high Squamous"),
    sum(filled$molecular_subtype == "Adenocarcinoma-rich"),
    sum(filled$molecular_subtype == "Unknown")
  )
)

write_csv(
  audit,
  "results/tables/TCGA2017_annotation_coverage_audit.csv"
)

# HPV型别和整合状态逻辑不一致
logic_issues <- filled |>
  filter(
    (hpv_genotype == "HPV_negative" &
       hpv_integration != "HPV_negative") |
      (hpv_group == "HPV_negative" &
         hpv_genotype != "HPV_negative") |
      (hpv_group == "HPV16" &
         hpv_genotype != "HPV16") |
      (hpv_group == "HPV18" &
         hpv_genotype != "HPV18")
  )

write_csv(
  logic_issues,
  "results/tables/TCGA2017_annotation_logic_issues.csv"
)

# 病理与分子亚型不是绝对一致，但明显冲突需人工复核
histology_subtype_review <- filled |>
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
  )

write_csv(
  histology_subtype_review,
  "results/tables/TCGA2017_histology_subtype_manual_review.csv"
)

unmatched <- filled |>
  filter(
    hpv_group == "Unknown" |
      hpv_integration == "Unknown" |
      molecular_subtype == "Unknown"
  )

write_csv(
  unmatched,
  "results/tables/TCGA2017_annotation_missing_or_unknown.csv"
)

# ---------- 11. 最终输出 ----------
cat("\n========== 自动填充完成 ==========\n")
print(audit, n = Inf)

cat("\n逻辑矛盾记录数：", nrow(logic_issues), "\n")
cat("建议人工复核的病理-亚型记录数：",
    nrow(histology_subtype_review), "\n")

cat("\n生成文件：\n")
cat("1. 正式待核对表：", output_file, "\n")
cat("2. 覆盖率审计：results/tables/TCGA2017_annotation_coverage_audit.csv\n")
cat("3. 原始取值：results/tables/TCGA2017_raw_annotation_values.csv\n")
cat("4. 逻辑问题：results/tables/TCGA2017_annotation_logic_issues.csv\n")
cat("5. 病理-亚型复核：results/tables/TCGA2017_histology_subtype_manual_review.csv\n")
cat("6. 缺失清单：results/tables/TCGA2017_annotation_missing_or_unknown.csv\n")

cat(
  "\n注意：先核对输出，不要立即覆盖原 cesc_hpv_subtype.csv。\n",
  "确认无误后再复制 filled 文件为正式文件。\n"
)
