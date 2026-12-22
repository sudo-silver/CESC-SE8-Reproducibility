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

library(tidyverse)
library(survival)
library(survminer)
library(broom)

setwd(Sys.getenv("CESC_PROJECT_ROOT"))

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

se_cols <- paste0("SE", 1:9)
focus_se <- c("SE2", "SE5", "SE8")

patient <- read_csv(
  "data/processed/CESC_SE_clinical_merged_patient_level.csv",
  show_col_types = FALSE
)

anno <- read_csv(
  "data/raw/cesc_hpv_subtype.csv",
  show_col_types = FALSE
)

if (!"histology_group" %in% names(patient)) {
  patient$histology_group <- NA_character_
}

anno2 <- anno |>
  transmute(
    patient_id,
    hpv_group = na_if(hpv_group, ""),
    hpv_integration = na_if(hpv_integration, ""),
    histology_group_anno = na_if(histology_group, ""),
    molecular_subtype = na_if(molecular_subtype, "")
  )

dat <- patient |>
  left_join(anno2, by = "patient_id") |>
  mutate(
    hpv_group = replace_na(hpv_group, "Unknown"),
    hpv_integration = replace_na(hpv_integration, "Unknown"),
    histology_group = coalesce(histology_group, histology_group_anno, "Unknown"),
    molecular_subtype = replace_na(molecular_subtype, "Unknown")
  )

first_existing <- function(candidates, nms) {
  hit <- intersect(candidates, nms)
  if (length(hit) == 0) NA_character_ else hit[1]
}

age_col <- first_existing(
  c(
    "age",
    "age_years",
    "age_at_diagnosis",
    "age_at_initial_pathologic_diagnosis"
  ),
  names(dat)
)

stage_col <- first_existing(
  c(
    "stage_group",
    "clinical_stage_group",
    "figo_stage_group",
    "stage",
    "ajcc_pathologic_stage"
  ),
  names(dat)
)

time_col <- first_existing(
  c(
    "OS_months",
    "os_months",
    "overall_survival_months",
    "OS_time",
    "os_time",
    "time"
  ),
  names(dat)
)

event_col <- first_existing(
  c(
    "OS_event",
    "os_event",
    "overall_survival_event",
    "death_event",
    "event",
    "vital_status",
    "status"
  ),
  names(dat)
)

if (is.na(time_col) || is.na(event_col)) {
  stop(
    "没有找到 OS 生存时间或结局列。请运行 names(dat) 查看实际列名。"
  )
}

dat <- dat |>
  mutate(
    OS_months = suppressWarnings(as.numeric(.data[[time_col]])),
    OS_event_raw = .data[[event_col]]
  )

if (is.numeric(dat$OS_event_raw) || is.integer(dat$OS_event_raw)) {
  dat <- dat |>
    mutate(OS_event = as.integer(OS_event_raw > 0))
} else {
  dat <- dat |>
    mutate(
      OS_event_text = str_to_lower(as.character(OS_event_raw)),
      OS_event = case_when(
        OS_event_text %in% c("1", "dead", "deceased", "death", "true", "yes") ~ 1L,
        OS_event_text %in% c("0", "alive", "censored", "false", "no") ~ 0L,
        TRUE ~ NA_integer_
      )
    )
}

if (!is.na(age_col)) {
  dat <- dat |>
    mutate(age_for_model = suppressWarnings(as.numeric(.data[[age_col]])))
} else {
  dat$age_for_model <- NA_real_
}

if (!is.na(stage_col)) {
  dat <- dat |>
    mutate(stage_for_model = as.factor(.data[[stage_col]]))
} else {
  dat$stage_for_model <- NA_character_
}

dat <- dat |>
  mutate(
    histology_group = factor(
      histology_group,
      levels = c("Adenocarcinoma", "Squamous")
    ),
    molecular_subtype = if_else(
      molecular_subtype %in% c(
        "Adenocarcinoma-rich",
        "Keratin-high Squamous",
        "Keratin-low Squamous"
      ),
      molecular_subtype,
      NA_character_
    ),
    molecular_subtype = factor(
      molecular_subtype,
      levels = c(
        "Adenocarcinoma-rich",
        "Keratin-high Squamous",
        "Keratin-low Squamous"
      )
    ),
    hpv_group = if_else(
      hpv_group %in% c("HPV16", "HPV18", "Other_non16_18_HPV"),
      hpv_group,
      NA_character_
    ),
    hpv_group = factor(
      hpv_group,
      levels = c("HPV16", "HPV18", "Other_non16_18_HPV")
    )
  )

dat0 <- dat |>
  filter(
    !is.na(OS_months),
    !is.na(OS_event),
    OS_months > 0
  )

cat("\nSurvival data check:\n")
print(
  tibble(
    n_patients = nrow(dat0),
    n_events = sum(dat0$OS_event == 1, na.rm = TRUE),
    median_followup_months = median(dat0$OS_months, na.rm = TRUE)
  )
)

valid_covars <- function(d, vars) {
  vars[
    map_lgl(
      vars,
      function(v) {
        v %in% names(d) &&
          sum(!is.na(d[[v]])) > 0 &&
          n_distinct(na.omit(d[[v]])) > 1
      }
    )
  ]
}

run_cox_one <- function(data, se, model_name, covars, subset_expr = NULL) {
  d <- data
  
  if (
    !is.null(subset_expr) &&
    length(subset_expr) == 1 &&
    !is.na(subset_expr) &&
    nzchar(subset_expr)
  ) {
    d <- d |> filter(!!rlang::parse_expr(subset_expr))
  }
  
  
  d <- d |>
    mutate(
      se_z = as.numeric(scale(.data[[se]]))
    )
  
  covars2 <- valid_covars(d, covars)
  
  keep_cols <- c("OS_months", "OS_event", "se_z", covars2)
  
  d_model <- d |>
    select(all_of(keep_cols)) |>
    drop_na()
  
  if (nrow(d_model) < 30 || sum(d_model$OS_event == 1) < 10) {
    return(
      tibble(
        model = model_name,
        SE = se,
        n = nrow(d_model),
        events = sum(d_model$OS_event == 1),
        term = "se_z",
        estimate = NA_real_,
        conf.low = NA_real_,
        conf.high = NA_real_,
        p.value = NA_real_,
        note = "Too few samples or events"
      )
    )
  }
  
  form <- as.formula(
    paste(
      "Surv(OS_months, OS_event) ~",
      paste(c("se_z", covars2), collapse = " + ")
    )
  )
  
  fit <- coxph(form, data = d_model)
  
  broom::tidy(
    fit,
    exponentiate = TRUE,
    conf.int = TRUE
  ) |>
    filter(term == "se_z") |>
    mutate(
      model = model_name,
      SE = se,
      n = nrow(d_model),
      events = sum(d_model$OS_event == 1),
      formula = paste(deparse(form), collapse = " "),
      note = NA_character_
    ) |>
    select(
      model, SE, n, events, term,
      estimate, conf.low, conf.high,
      statistic, p.value,
      formula, note
    )
}

model_list <- tribble(
  ~model, ~covars, ~subset_expr,
  "M0_Univariable",
  list(character(0)),
  NA_character_,
  
  "M1_Age_stage",
  list(c("age_for_model", "stage_for_model")),
  NA_character_,
  
  "M2_Age_stage_histology",
  list(c("age_for_model", "stage_for_model", "histology_group")),
  NA_character_,
  
  "M3_Age_stage_molecular_known",
  list(c("age_for_model", "stage_for_model", "molecular_subtype")),
  "!is.na(molecular_subtype)",
  
  "M4_Age_stage_histology_HPV_known",
  list(c("age_for_model", "stage_for_model", "histology_group", "hpv_group")),
  "!is.na(hpv_group)"
)

cox_all <- pmap_dfr(
  model_list,
  function(model, covars, subset_expr) {
    map_dfr(
      se_cols,
      function(se) {
        run_cox_one(
          data = dat0,
          se = se,
          model_name = model,
          covars = covars[[1]],
          subset_expr = subset_expr
        )
      }
    )
  }
) |>
  group_by(model) |>
  mutate(q_value = p.adjust(p.value, method = "BH")) |>
  ungroup()

write_csv(
  cox_all,
  "results/tables/SE_survival_Cox_all_SE_all_models.csv"
)

cox_focus <- cox_all |>
  filter(SE %in% focus_se) |>
  arrange(model, q_value)

write_csv(
  cox_focus,
  "results/tables/SE_survival_Cox_focus_SE2_SE5_SE8.csv"
)

cat("\n===== Cox results for SE2, SE5, SE8 =====\n")
print(
  cox_focus |>
    select(
      model, SE, n, events,
      estimate, conf.low, conf.high,
      p.value, q_value, note
    ),
  n = Inf
)

plot_df <- cox_focus |>
  filter(!is.na(estimate)) |>
  mutate(
    model = factor(
      model,
      levels = c(
        "M0_Univariable",
        "M1_Age_stage",
        "M2_Age_stage_histology",
        "M3_Age_stage_molecular_known",
        "M4_Age_stage_histology_HPV_known"
      )
    )
  )

p_forest <- ggplot(
  plot_df,
  aes(
    x = SE,
    y = estimate,
    ymin = conf.low,
    ymax = conf.high
  )
) +
  geom_hline(yintercept = 1, linetype = 2) +
  geom_pointrange() +
  scale_y_log10() +
  facet_wrap(~ model, nrow = 1) +
  labs(
    title = "Cox models for SE2, SE5 and SE8",
    x = "Spatial ecotype",
    y = "Hazard ratio per 1 SD increase"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

ggsave(
  "results/figures/Figure_Cox_forest_SE2_SE5_SE8.png",
  p_forest,
  width = 12,
  height = 4,
  dpi = 300
)

make_km <- function(se) {
  d <- dat0 |>
    filter(!is.na(.data[[se]])) |>
    mutate(
      SE_group = if_else(
        .data[[se]] >= median(.data[[se]], na.rm = TRUE),
        paste0(se, "_high"),
        paste0(se, "_low")
      ),
      SE_group = factor(
        SE_group,
        levels = c(paste0(se, "_low"), paste0(se, "_high"))
      )
    )
  
  fit <- survfit(
    Surv(OS_months, OS_event) ~ SE_group,
    data = d
  )
  
  p <- ggsurvplot(
    fit,
    data = d,
    pval = TRUE,
    risk.table = TRUE,
    conf.int = FALSE,
    xlab = "Time, months",
    ylab = "Overall survival probability",
    title = paste0("Overall survival by ", se, " abundance"),
    legend.title = se,
    legend.labs = c("Low", "High")
  )
  
  png(
    filename = file.path(
      "results/figures",
      paste0("Figure_KM_", se, "_median_split.png")
    ),
    width = 1800,
    height = 1600,
    res = 220
  )
  print(p)
  dev.off()
}

walk(focus_se, make_km)

cat("\nFiles written:\n")
cat("results/tables/SE_survival_Cox_all_SE_all_models.csv\n")
cat("results/tables/SE_survival_Cox_focus_SE2_SE5_SE8.csv\n")
cat("results/figures/Figure_Cox_forest_SE2_SE5_SE8.png\n")
cat("results/figures/Figure_KM_SE2_median_split.png\n")
cat("results/figures/Figure_KM_SE5_median_split.png\n")
cat("results/figures/Figure_KM_SE8_median_split.png\n")
