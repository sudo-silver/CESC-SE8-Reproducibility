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
# 01_extract_original_CESC_SE.R
# 目的：
# 1) 从 Nature 补充表 S13 提取 TCGA-CESC 的九个 SE 丰度；
# 2) 从补充表 S14 提取原文 CESC 生存关联；
# 3) 输出可用于后续分析的标准 CSV。
# ============================================================

library(tidyverse)
library(readxl)
library(janitor)

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

supp_file <- "data/raw/Nature_2026_SpatialEcoTyper_Supplementary_Tables.xlsx"

if (!file.exists(supp_file)) {
  stop(
    "没有找到补充表：\n", supp_file,
    "\n请从 Nature 论文网页下载 Supplementary Tables，",
    "按 README 指定名称放入 data/raw/。"
  )
}

# ---------- A. 补充表 S13：每个 TCGA 样本的 SE 丰度 ----------
s13 <- read_excel(
  supp_file,
  sheet = "Table S13",
  skip = 3,
  .name_repair = "unique"
) |>
  select(Cancer, Sample, starts_with("SE")) |>
  mutate(
    Cancer = as.character(Cancer),
    Sample = as.character(Sample)
  )

se_cols <- paste0("SE", 1:9)

stopifnot(all(se_cols %in% colnames(s13)))

cesc_se <- s13 |>
  filter(Cancer == "CESC") |>
  mutate(
    patient_id = substr(Sample, 1, 12),
    across(all_of(se_cols), as.numeric),
    NonSE = pmax(0, 1 - rowSums(across(all_of(se_cols)), na.rm = TRUE))
  ) |>
  relocate(patient_id, Cancer, Sample, NonSE)

cat("CESC 样本数：", nrow(cesc_se), "\n")
cat("CESC 患者数：", n_distinct(cesc_se$patient_id), "\n")

if (nrow(cesc_se) < 250) {
  warning("CESC 样本数明显少于预期，请检查是否下载了正确补充表。")
}

# 检查丰度范围
range_check <- cesc_se |>
  summarise(
    min_value = min(c_across(c(NonSE, all_of(se_cols))), na.rm = TRUE),
    max_value = max(c_across(c(NonSE, all_of(se_cols))), na.rm = TRUE)
  )

print(range_check)

sum_check <- cesc_se |>
  mutate(total = rowSums(across(c(NonSE, all_of(se_cols))))) |>
  summarise(
    min_sum = min(total, na.rm = TRUE),
    median_sum = median(total, na.rm = TRUE),
    max_sum = max(total, na.rm = TRUE)
  )

print(sum_check)

write_csv(
  cesc_se,
  "data/processed/CESC_SE_original_S13.csv"
)

# ---------- B. 补充表 S14：原文 CESC 生存关联 ----------
# S14 内有三组并排表格：
# 1) age + sex；
# 2) age + sex + stage；
# 3) univariable。
#
# 注意：readxl 会自动删除工作表最左侧/最右侧的全空白列，
# 因此不能把三组表格的起始列写死为 2、8、14。
# 下面通过表头自动寻找三个 “SE” 起始列，兼容不同下载版本。

s14_raw <- read_excel(
  supp_file,
  sheet = "Table S14",
  col_names = FALSE,
  .name_repair = "minimal"
)

# 将每一行转换为字符，寻找同时含有三个 “Cancer” 的表头行。
# 在当前补充表中，该行对应 Excel 第 17 行。
count_exact_value <- function(one_row, target) {
  values <- as.character(unlist(one_row, use.names = FALSE))
  sum(!is.na(values) & values == target)
}

cancer_header_counts <- vapply(
  seq_len(nrow(s14_raw)),
  function(i) count_exact_value(s14_raw[i, , drop = FALSE], "Cancer"),
  numeric(1)
)

header_candidates <- which(cancer_header_counts >= 3)

if (length(header_candidates) == 0) {
  stop(
    "无法在 Table S14 中自动找到 cancer-specific Cox 表头。\n",
    "请检查下载的补充表是否完整，或把 Table S14 截图发来。"
  )
}

# 取第一个符合条件的 cancer-specific 表头行
s14_header_row <- header_candidates[1]

header_values <- as.character(
  unlist(s14_raw[s14_header_row, , drop = FALSE], use.names = FALSE)
)

start_cols <- which(!is.na(header_values) & header_values == "SE")

if (length(start_cols) != 3) {
  stop(
    "Table S14 中预期找到 3 个并排的 SE 表格，实际找到 ",
    length(start_cols), " 个。\n",
    "识别到的起始列：", paste(start_cols, collapse = ", ")
  )
}

cat(
  "Table S14 自动识别：表头行为第 ", s14_header_row,
  " 行；三组结果起始列为 ",
  paste(start_cols, collapse = ", "), "\n",
  sep = ""
)

model_names <- c(
  "Age + sex",
  "Age + sex + stage",
  "Univariable"
)

extract_block <- function(raw, start_col, model_name, data_start_row) {

  end_col <- start_col + 4

  if (end_col > ncol(raw)) {
    stop(
      "提取 ", model_name, " 时列范围超出工作表：",
      start_col, "–", end_col,
      "；当前工作表只有 ", ncol(raw), " 列。"
    )
  }

  out <- raw[
    data_start_row:nrow(raw),
    start_col:end_col,
    drop = FALSE
  ]

  colnames(out) <- c(
    "SE", "Cancer", "z_score",
    "p_value", "adjusted_covariates"
  )

  out |>
    as_tibble() |>
    mutate(
      SE = as.character(SE),
      Cancer = as.character(Cancer),
      z_score = suppressWarnings(as.numeric(z_score)),
      p_value = suppressWarnings(as.numeric(p_value)),
      adjusted_covariates = as.character(adjusted_covariates),
      model = model_name
    ) |>
    filter(
      Cancer == "CESC",
      SE %in% se_cols
    ) |>
    select(
      model, SE, Cancer, z_score,
      p_value, adjusted_covariates
    )
}

s14_cesc <- purrr::map2_dfr(
  start_cols,
  model_names,
  ~ extract_block(
    raw = s14_raw,
    start_col = .x,
    model_name = .y,
    data_start_row = s14_header_row + 1
  )
) |>
  group_by(model) |>
  mutate(
    q_value_within_CESC = p.adjust(p_value, method = "BH"),
    direction = case_when(
      z_score > 0 ~ "Higher SE associated with shorter survival",
      z_score < 0 ~ "Higher SE associated with longer survival",
      TRUE ~ "No direction"
    )
  ) |>
  ungroup()

# 每个模型应当正好得到 SE1–SE9 共 9 行
model_qc <- s14_cesc |>
  count(model, name = "n_SE")

print(model_qc)

if (nrow(model_qc) != 3 || any(model_qc$n_SE != 9)) {
  stop(
    "Table S14 提取后数量异常。\n",
    "每个模型应该恰好有 9 个 SE，请查看上方 model_qc。"
  )
}

print(s14_cesc, n = Inf)

write_csv(
  s14_cesc,
  "results/tables/CESC_original_survival_S14.csv"
)

# ---------- C. 画原文 CESC 生存关联方向图 ----------
plot_df <- s14_cesc |>
  filter(model == "Age + sex") |>
  mutate(
    SE = factor(SE, levels = paste0("SE", 9:1)),
    signed_log10p = sign(z_score) * -log10(p_value),
    significant_nominal = p_value < 0.05
  )

p <- ggplot(plot_df, aes(x = signed_log10p, y = SE)) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_point(aes(shape = significant_nominal), size = 3) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1)) +
  labs(
    title = "Original Nature analysis: TCGA-CESC survival associations",
    subtitle = "Positive: adverse; negative: favorable",
    x = "Directional -log10(P)",
    y = NULL,
    shape = "Nominal P < 0.05"
  ) +
  theme_classic(base_size = 12)

ggsave(
  "results/figures/Figure_original_CESC_S14_survival.png",
  p,
  width = 8,
  height = 5,
  dpi = 300
)

cat(
  "\n理想检查：SE2、SE5 z > 0；SE8 z < 0；",
  "且其名义 P 值小于 0.05。\n"
)
