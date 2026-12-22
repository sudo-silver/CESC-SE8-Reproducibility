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
# 02_merge_TCGA_clinical_and_survival.R
# 目的：
# 1) 下载 TCGA-CESC 临床资料；
# 2) 与原文补充表 S13 的 SE 丰度合并；
# 3) 做连续变量 Cox、多变量 Cox、PH 假设、KM 图。
# ============================================================

library(tidyverse)
library(TCGAbiolinks)
library(janitor)
library(survival)
library(survminer)
library(broom)

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

se_file <- "data/processed/CESC_SE_original_S13.csv"
if (!file.exists(se_file)) {
  stop("请先运行 R/01_extract_original_CESC_SE.R")
}

se_dat <- read_csv(se_file, show_col_types = FALSE)

# ---------- A. 下载临床资料 ----------
clinical_cache <- "data/raw/TCGA_CESC_clinical_GDC.csv"
if (!file.exists(clinical_cache)) stop("Supply the original frozen GDC clinical CSV.")
clinical_raw <- read_csv(clinical_cache, show_col_types = FALSE)

clinical_raw <- clinical_raw |> clean_names()

# ---------- B. 用“候选列名”稳健提取临床字段 ----------
first_existing <- function(df, candidates, default = NA) {
  hit <- intersect(candidates, colnames(df))
  if (length(hit) == 0) {
    return(rep(default, nrow(df)))
  }
  out <- df[[hit[1]]]
  for (nm in hit[-1]) {
    idx <- is.na(out) | out == "" | out == "not reported" | out == "Not Reported"
    out[idx] <- df[[nm]][idx]
  }
  out
}

id_value <- first_existing(
  clinical_raw,
  c("submitter_id", "case_submitter_id", "bcr_patient_barcode")
)

age_value <- suppressWarnings(as.numeric(first_existing(
  clinical_raw,
  c("age_at_index", "age_at_diagnosis")
)))

# 某些 GDC 文件 age_at_diagnosis 以“天”为单位
if (median(age_value, na.rm = TRUE) > 200) {
  age_value <- age_value / 365.25
}

vital_value <- first_existing(
  clinical_raw,
  c("vital_status")
)

death_days <- suppressWarnings(as.numeric(first_existing(
  clinical_raw,
  c("days_to_death")
)))

follow_days <- suppressWarnings(as.numeric(first_existing(
  clinical_raw,
  c("days_to_last_follow_up", "days_to_last_known_alive")
)))

stage_value <- first_existing(
  clinical_raw,
  c(
    "figo_stage", "ajcc_pathologic_stage", "ajcc_clinical_stage",
    "tumor_stage"
  )
)

diagnosis_value <- first_existing(
  clinical_raw,
  c("primary_diagnosis", "morphology", "histological_type")
)

clinical <- tibble(
  patient_id = substr(as.character(id_value), 1, 12),
  age = age_value,
  vital_status = as.character(vital_value),
  days_to_death = death_days,
  days_to_last_follow_up = follow_days,
  stage_raw = as.character(stage_value),
  diagnosis_raw = as.character(diagnosis_value)
) |>
  filter(!is.na(patient_id), str_detect(patient_id, "^TCGA-")) |>
  mutate(
    OS_event = if_else(
      str_to_lower(vital_status) %in% c("dead", "deceased"),
      1L, 0L
    ),
    OS_days = if_else(
      OS_event == 1L,
      days_to_death,
      days_to_last_follow_up
    ),
    OS_months = OS_days / 30.4375,
    stage_upper = str_to_upper(stage_raw),
    stage_group = case_when(
      str_detect(stage_upper, "IV") ~ "III-IV",
      str_detect(stage_upper, "III") ~ "III-IV",
      str_detect(stage_upper, "II") ~ "I-II",
      str_detect(stage_upper, "I") ~ "I-II",
      TRUE ~ NA_character_
    ),
    diagnosis_lower = str_to_lower(diagnosis_raw),
    histology_group = case_when(
      str_detect(diagnosis_lower, "squamous") ~ "Squamous",
      str_detect(diagnosis_lower, "adenocarcinoma") ~ "Adenocarcinoma",
      TRUE ~ "Other/unknown"
    )
  ) |>
  arrange(patient_id, desc(!is.na(OS_months))) |>
  distinct(patient_id, .keep_all = TRUE) |>
  select(
    patient_id, age, vital_status, OS_event, OS_days, OS_months,
    stage_raw, stage_group, diagnosis_raw, histology_group
  )

# ---------- C. 合并 ----------
analysis_dat <- se_dat |>
  mutate(patient_id = substr(patient_id, 1, 12)) |>
  inner_join(clinical, by = "patient_id") |>
  filter(!is.na(OS_months), OS_months > 0, !is.na(OS_event))

write_csv(
  analysis_dat,
  "data/processed/CESC_SE_clinical_merged.csv"
)

cat("合并后样本数：", nrow(analysis_dat), "\n")
cat("死亡事件数：", sum(analysis_dat$OS_event, na.rm = TRUE), "\n")
cat("有分期资料人数：", sum(!is.na(analysis_dat$stage_group)), "\n")

# ---------- D. 连续变量单因素 Cox：每增加 1 SD ----------
se_cols <- paste0("SE", 1:9)

fit_uni_cox <- function(se_name, dat) {
  d <- dat |>
    select(OS_months, OS_event, all_of(se_name)) |>
    drop_na() |>
    mutate(se_z = as.numeric(scale(.data[[se_name]])))

  if (nrow(d) < 30 || sum(d$OS_event) < 10) {
    return(tibble(
      SE = se_name, n = nrow(d), events = sum(d$OS_event),
      HR = NA_real_, lower95 = NA_real_, upper95 = NA_real_,
      p_value = NA_real_, PH_p = NA_real_
    ))
  }

  fit <- coxph(Surv(OS_months, OS_event) ~ se_z, data = d)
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

uni_results <- map_dfr(se_cols, fit_uni_cox, dat = analysis_dat) |>
  mutate(q_value = p.adjust(p_value, method = "BH"))

write_csv(
  uni_results,
  "results/tables/CESC_TCGA_univariable_Cox_all_SE.csv"
)

print(uni_results)

# ---------- E. 多变量 Cox ----------
# TCGA-CESC 全部是女性，通常不需要加 sex。
# 事件数有限，模型只放年龄、分期、组织学和一个 SE。
fit_multi_cox <- function(se_name, dat) {
  d <- dat |>
    transmute(
      OS_months, OS_event,
      se_z = as.numeric(scale(.data[[se_name]])),
      age10 = age / 10,
      stage_group = factor(stage_group),
      histology_group = factor(histology_group)
    ) |>
    drop_na()

  if (nrow(d) < 40 || sum(d$OS_event) < 15) {
    return(list(
      result = tibble(
        SE = se_name, n = nrow(d), events = sum(d$OS_event),
        HR = NA_real_, lower95 = NA_real_, upper95 = NA_real_,
        p_value = NA_real_, PH_p = NA_real_
      ),
      fit = NULL,
      data = d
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
    fit = fit,
    data = d
  )
}

multi_fits <- setNames(
  map(se_cols, fit_multi_cox, dat = analysis_dat),
  se_cols
)

multi_results <- map_dfr(multi_fits, "result") |>
  mutate(q_value = p.adjust(p_value, method = "BH"))

write_csv(
  multi_results,
  "results/tables/CESC_TCGA_multivariable_Cox_all_SE.csv"
)

print(multi_results)

# 保存每个模型完整系数和 PH 检验
for (se_name in names(multi_fits)) {
  obj <- multi_fits[[se_name]]
  if (!is.null(obj$fit)) {
    write_csv(
      tidy(obj$fit, exponentiate = TRUE, conf.int = TRUE),
      paste0("results/tables/Cox_full_", se_name, ".csv")
    )
    capture.output(
      cox.zph(obj$fit),
      file = paste0("results/tables/Cox_PH_test_", se_name, ".txt")
    )
  }
}

# ---------- F. 森林图 ----------
forest_df <- multi_results |>
  mutate(
    SE = factor(SE, levels = rev(se_cols)),
    label = sprintf("%.2f (%.2f–%.2f)", HR, lower95, upper95)
  )

p_forest <- ggplot(
  forest_df,
  aes(x = HR, y = SE)
) +
  geom_vline(xintercept = 1, linetype = 2) +
  geom_errorbarh(
    aes(xmin = lower95, xmax = upper95),
    height = 0.2,
    na.rm = TRUE
  ) +
  geom_point(size = 2.5, na.rm = TRUE) +
  scale_x_log10() +
  labs(
    title = "TCGA-CESC multivariable Cox models",
    subtitle = "HR per 1-SD increase; adjusted for age, stage and histology",
    x = "Hazard ratio (log scale)",
    y = NULL
  ) +
  theme_classic(base_size = 12)

ggsave(
  "results/figures/Figure_TCGA_CESC_multivariable_forest.png",
  p_forest,
  width = 8,
  height = 5.5,
  dpi = 300
)

# ---------- G. KM 图：只用于直观展示 ----------
plot_km <- function(se_name, dat) {
  d <- dat |>
    select(OS_months, OS_event, all_of(se_name)) |>
    drop_na() |>
    mutate(
      group = if_else(
        .data[[se_name]] >= median(.data[[se_name]], na.rm = TRUE),
        "High", "Low"
      ),
      group = factor(group, levels = c("Low", "High"))
    )

  fit <- survfit(Surv(OS_months, OS_event) ~ group, data = d)

  g <- ggsurvplot(
    fit,
    data = d,
    risk.table = TRUE,
    pval = TRUE,
    conf.int = FALSE,
    xlab = "Overall survival (months)",
    ylab = "Overall survival probability",
    title = paste0("TCGA-CESC: ", se_name),
    legend.title = se_name,
    legend.labs = c("Low", "High"),
    ggtheme = theme_classic(base_size = 12)
  )

  png(
    paste0("results/figures/KM_", se_name, "_median_split.png"),
    width = 2200,
    height = 1800,
    res = 250
  )
  print(g)
  dev.off()
}

walk(c("SE2", "SE5", "SE8"), plot_km, dat = analysis_dat)

cat(
  "\n解释原则：连续变量 Cox 是主要分析；",
  "中位数 KM 仅用于展示，不用于选择最佳截点。\n"
)
