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
library(broom)

setwd(Sys.getenv("CESC_PROJECT_ROOT"))

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

cox_focus <- read_csv(
  "results/tables/SE_survival_Cox_focus_SE2_SE5_SE8.csv",
  show_col_types = FALSE
)

se8_main_table <- cox_focus |>
  filter(SE == "SE8") |>
  mutate(
    HR_95CI = sprintf(
      "%.3f (%.3f–%.3f)",
      estimate, conf.low, conf.high
    ),
    P_value = case_when(
      p.value < 0.001 ~ formatC(p.value, format = "e", digits = 2),
      TRUE ~ sprintf("%.3f", p.value)
    ),
    model_label = recode(
      model,
      "M0_Univariable" = "Univariable",
      "M1_Age_stage" = "Age + stage",
      "M2_Age_stage_histology" = "Age + stage + histology",
      "M3_Age_stage_molecular_known" = "Age + stage + molecular subtype",
      "M4_Age_stage_histology_HPV_known" = "Age + stage + histology + HPV group"
    )
  ) |>
  select(
    model_label, n, events, HR_95CI, P_value, q_value
  )

write_csv(
  se8_main_table,
  "results/tables/Manuscript_Table_SE8_Cox_main.csv"
)

focus_table <- cox_focus |>
  mutate(
    HR_95CI = sprintf(
      "%.3f (%.3f–%.3f)",
      estimate, conf.low, conf.high
    ),
    P_value = case_when(
      p.value < 0.001 ~ formatC(p.value, format = "e", digits = 2),
      TRUE ~ sprintf("%.3f", p.value)
    )
  ) |>
  select(
    model, SE, n, events, HR_95CI, P_value, q_value
  )

write_csv(
  focus_table,
  "results/tables/Supplementary_Table_Cox_SE2_SE5_SE8.csv"
)

cat("\nMain SE8 Cox table:\n")
print(se8_main_table, n = Inf)

cat("\nSupplementary Cox table:\n")
print(focus_table, n = Inf)
