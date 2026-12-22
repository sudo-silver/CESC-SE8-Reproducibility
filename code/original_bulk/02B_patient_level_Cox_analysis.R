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
# 02B_patient_level_Cox_analysis.R
# 目的：使用已经去重后的患者级数据重新完成 Cox 和 KM 分析
# 输入：
#   data/processed/CESC_SE_clinical_merged_patient_level.csv
# ============================================================

library(tidyverse)
library(survival)
library(survminer)
library(broom)

project_dir <- Sys.getenv("CESC_PROJECT_ROOT")
setwd(project_dir)

input_file <- "data/processed/CESC_SE_clinical_merged_patient_level.csv"

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

if (!file.exists(input_file)) {
  stop(
    "没有找到患者级文件：", input_file, "\n",
    "请先运行 02A_check_and_deduplicate_TCGA_CESC.R"
  )
}

dat <- read_csv(input_file, show_col_types = FALSE)

required_cols <- c(
  "patient_id", "OS_months", "OS_event", "age",
  "stage_group", "histology_group", paste0("SE", 1:9)
)

missing_cols <- setdiff(required_cols, names(dat))
if (length(missing_cols) > 0) {
  stop("患者级数据缺少列：", paste(missing_cols, collapse = ", "))
}

# ---------- A. 患者级严格 QC ----------
cat("\n========== 患者级数据检查 ==========\n")
cat("记录数：", nrow(dat), "\n")
cat("独立患者数：", n_distinct(dat$patient_id), "\n")
cat("重复患者编号：", anyDuplicated(dat$patient_id), "\n")
cat("死亡事件数：", sum(dat$OS_event, na.rm = TRUE), "\n")
cat("有分期资料人数：", sum(!is.na(dat$stage_group)), "\n")

stopifnot(nrow(dat) == n_distinct(dat$patient_id))
stopifnot(anyDuplicated(dat$patient_id) == 0)

dat <- dat |>
  filter(
    !is.na(OS_months),
    OS_months > 0,
    !is.na(OS_event)
  )

se_cols <- paste0("SE", 1:9)

# ---------- B. 单因素 Cox：每增加 1 SD ----------
fit_uni_cox <- function(se_name, data) {

  d <- data |>
    select(OS_months, OS_event, all_of(se_name)) |>
    drop_na() |>
    mutate(se_z = as.numeric(scale(.data[[se_name]])))

  if (nrow(d) < 30 || sum(d$OS_event) < 10) {
    return(tibble(
      SE = se_name,
      n = nrow(d),
      events = sum(d$OS_event),
      HR = NA_real_,
      lower95 = NA_real_,
      upper95 = NA_real_,
      p_value = NA_real_,
      PH_p = NA_real_
    ))
  }

  fit <- coxph(
    Surv(OS_months, OS_event) ~ se_z,
    data = d,
    x = TRUE
  )

  td <- tidy(fit, exponentiate = TRUE, conf.int = TRUE)
  ph <- cox.zph(fit)

  tibble(
    SE = se_name,
    n = nrow(d),
    events = sum(d$OS_event),
    HR = td$estimate[1],
    lower95 = td$conf.low[1],
    upper95 = td$conf.high[1],
    p_value = td$p.value[1],
    PH_p = ph$table["se_z", "p"]
  )
}

uni_results <- map_dfr(
  se_cols,
  fit_uni_cox,
  data = dat
) |>
  mutate(
    q_value = p.adjust(p_value, method = "BH")
  )

write_csv(
  uni_results,
  "results/tables/CESC_patient_level_univariable_Cox_all_SE.csv"
)

cat("\n========== 患者级单因素 Cox ==========\n")
print(uni_results, n = Inf)

# ---------- C. 多因素 Cox ----------
# 每次只放 1 个 SE，调整年龄、分期、组织学。
fit_multi_cox <- function(se_name, data) {

  d <- data |>
    transmute(
      OS_months = OS_months,
      OS_event = OS_event,
      se_z = as.numeric(scale(.data[[se_name]])),
      age10 = as.numeric(age) / 10,
      stage_group = factor(stage_group),
      histology_group = factor(histology_group)
    ) |>
    drop_na()

  if (nrow(d) < 40 || sum(d$OS_event) < 15) {
    return(list(
      result = tibble(
        SE = se_name,
        n = nrow(d),
        events = sum(d$OS_event),
        HR = NA_real_,
        lower95 = NA_real_,
        upper95 = NA_real_,
        p_value = NA_real_,
        PH_p = NA_real_
      ),
      fit = NULL
    ))
  }

  fit <- coxph(
    Surv(OS_months, OS_event) ~
      se_z + age10 + stage_group + histology_group,
    data = d,
    x = TRUE
  )

  td <- tidy(fit, exponentiate = TRUE, conf.int = TRUE)
  se_row <- td |> filter(term == "se_z")
  ph <- cox.zph(fit)

  list(
    result = tibble(
      SE = se_name,
      n = nrow(d),
      events = sum(d$OS_event),
      HR = se_row$estimate,
      lower95 = se_row$conf.low,
      upper95 = se_row$conf.high,
      p_value = se_row$p.value,
      PH_p = ph$table["se_z", "p"]
    ),
    fit = fit
  )
}

multi_fits <- setNames(
  map(se_cols, fit_multi_cox, data = dat),
  se_cols
)

multi_results <- map_dfr(
  multi_fits,
  "result"
) |>
  mutate(
    q_value = p.adjust(p_value, method = "BH")
  )

write_csv(
  multi_results,
  "results/tables/CESC_patient_level_multivariable_Cox_all_SE.csv"
)

cat("\n========== 患者级多因素 Cox ==========\n")
print(multi_results, n = Inf)

# 保存各 SE 完整模型和比例风险假设
for (se_name in names(multi_fits)) {
  obj <- multi_fits[[se_name]]

  if (!is.null(obj$fit)) {
    write_csv(
      tidy(obj$fit, exponentiate = TRUE, conf.int = TRUE),
      paste0(
        "results/tables/CESC_patient_level_Cox_full_",
        se_name,
        ".csv"
      )
    )

    capture.output(
      cox.zph(obj$fit),
      file = paste0(
        "results/tables/CESC_patient_level_PH_test_",
        se_name,
        ".txt"
      )
    )
  }
}

# ---------- D. 患者级多因素森林图 ----------
forest_df <- multi_results |>
  mutate(
    SE = factor(SE, levels = rev(se_cols))
  )

p_forest <- ggplot(
  forest_df,
  aes(x = HR, y = SE)
) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbar(
    aes(xmin = lower95, xmax = upper95),
    orientation = "y",
    width = 0.20,
    na.rm = TRUE
  ) +
  geom_point(size = 2.7, na.rm = TRUE) +
  scale_x_log10() +
  labs(
    title = "TCGA-CESC patient-level multivariable Cox models",
    subtitle = "HR per 1-SD increase; adjusted for age, stage and histology",
    x = "Hazard ratio (log scale)",
    y = NULL
  ) +
  theme_classic(base_size = 12)

ggsave(
  "results/figures/CESC_patient_level_multivariable_forest.png",
  p_forest,
  width = 8,
  height = 5.5,
  dpi = 300
)

# ---------- E. KM 图：仅作展示 ----------
plot_km <- function(se_name, data) {

  d <- data |>
    select(OS_months, OS_event, all_of(se_name)) |>
    drop_na() |>
    mutate(
      group = if_else(
        .data[[se_name]] >= median(.data[[se_name]], na.rm = TRUE),
        "High",
        "Low"
      ),
      group = factor(group, levels = c("Low", "High"))
    )

  fit <- survfit(
    Surv(OS_months, OS_event) ~ group,
    data = d
  )

  g <- ggsurvplot(
    fit,
    data = d,
    risk.table = TRUE,
    pval = TRUE,
    conf.int = FALSE,
    xlab = "Overall survival (months)",
    ylab = "Overall survival probability",
    title = paste0("TCGA-CESC patient-level: ", se_name),
    legend.title = se_name,
    legend.labs = c("Low", "High"),
    ggtheme = theme_classic(base_size = 12)
  )

  png(
    paste0(
      "results/figures/CESC_patient_level_KM_",
      se_name,
      ".png"
    ),
    width = 2200,
    height = 1800,
    res = 250
  )
  print(g)
  dev.off()
}

walk(
  c("SE2", "SE5", "SE8"),
  plot_km,
  data = dat
)

# ---------- F. 与样本级旧结果比较（若存在） ----------
old_uni_file <- "results/tables/CESC_TCGA_univariable_Cox_all_SE.csv"
old_multi_file <- "results/tables/CESC_TCGA_multivariable_Cox_all_SE.csv"

if (file.exists(old_uni_file)) {
  old_uni <- read_csv(old_uni_file, show_col_types = FALSE) |>
    select(SE, old_HR = HR, old_p = p_value)

  compare_uni <- uni_results |>
    select(SE, patient_HR = HR, patient_p = p_value) |>
    left_join(old_uni, by = "SE") |>
    mutate(
      HR_absolute_change = patient_HR - old_HR,
      same_direction = (patient_HR > 1) == (old_HR > 1)
    )

  write_csv(
    compare_uni,
    "results/tables/CESC_sample_vs_patient_level_univariable_comparison.csv"
  )
}

if (file.exists(old_multi_file)) {
  old_multi <- read_csv(old_multi_file, show_col_types = FALSE) |>
    select(SE, old_HR = HR, old_p = p_value)

  compare_multi <- multi_results |>
    select(SE, patient_HR = HR, patient_p = p_value) |>
    left_join(old_multi, by = "SE") |>
    mutate(
      HR_absolute_change = patient_HR - old_HR,
      same_direction = (patient_HR > 1) == (old_HR > 1)
    )

  write_csv(
    compare_multi,
    "results/tables/CESC_sample_vs_patient_level_multivariable_comparison.csv"
  )
}

cat(
  "\n分析完成。\n",
  "正式论文应使用带有 patient_level 字样的结果文件。\n",
  "主要观察 SE2、SE5 是否 HR > 1，以及 SE8 是否 HR < 1。\n"
)
