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

rm(list = ls())

setwd(Sys.getenv("CESC_PROJECT_ROOT"))

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(survival)
  library(tibble)
  library(ggplot2)
})

dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "results/figures",
  recursive = TRUE,
  showWarnings = FALSE
)

# -------------------------------------------------------------------------
# 1. Locate the patient-level merged TCGA-CESC file.
# -------------------------------------------------------------------------
input_candidates <- c(
  "data/processed/CESC_SE_clinical_merged_patient_level.csv",
  "data/CESC_SE_clinical_merged_patient_level.csv",
  "CESC_SE_clinical_merged_patient_level.csv"
)

input_file <- input_candidates[
  file.exists(input_candidates)
][1]

if (is.na(input_file)) {
  stop(
    paste0(
      "CESC_SE_clinical_merged_patient_level.csv was not found.\n",
      "Expected one of:\n",
      paste(
        input_candidates,
        collapse = "\n"
      )
    )
  )
}

raw_data <- read_csv(
  input_file,
  show_col_types = FALSE
)

required_columns <- c(
  "patient_id",
  "SE8",
  "age",
  "OS_event",
  "OS_days",
  "stage_group",
  "histology_group"
)

missing_columns <- setdiff(
  required_columns,
  names(raw_data)
)

if (length(missing_columns) > 0) {
  stop(
    paste(
      "The patient-level input is missing required columns:",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  )
}

# -------------------------------------------------------------------------
# 2. Reconstruct the complete-case cohort used by the age/stage/histology
#    Cox model and standardise SE8 within that cohort.
# -------------------------------------------------------------------------
analysis_data <- raw_data %>%
  transmute(
    patient_id = as.character(patient_id),
    OS_days = as.numeric(OS_days),
    OS_event = as.integer(OS_event),
    SE8 = as.numeric(SE8),
    age = as.numeric(age),
    age10 = age / 10,
    stage_group = factor(
      as.character(stage_group),
      levels = c(
        "I-II",
        "III-IV"
      )
    ),
    histology_group = factor(
      as.character(histology_group),
      levels = c(
        "Adenocarcinoma",
        "Squamous"
      )
    )
  ) %>%
  filter(
    is.finite(OS_days),
    OS_days > 0,
    OS_event %in% c(
      0L,
      1L
    ),
    is.finite(SE8),
    is.finite(age10),
    !is.na(stage_group),
    !is.na(histology_group)
  ) %>%
  mutate(
    se_z = as.numeric(
      scale(SE8)
    )
  )

if (nrow(analysis_data) < 100) {
  stop(
    paste(
      "Unexpectedly small complete-case cohort:",
      nrow(analysis_data)
    )
  )
}

if (sum(analysis_data$OS_event) < 20) {
  stop(
    paste(
      "Unexpectedly few events:",
      sum(analysis_data$OS_event)
    )
  )
}

if (anyDuplicated(analysis_data$patient_id) > 0) {
  stop(
    "Duplicate patient IDs remain in the analysis cohort."
  )
}

cat(
  "[1/6] Complete-case survival cohort prepared:",
  nrow(analysis_data),
  "patients and",
  sum(analysis_data$OS_event),
  "events.\n"
)

# -------------------------------------------------------------------------
# 3. Standard proportional-hazards model and Schoenfeld test.
# -------------------------------------------------------------------------
ph_model <- coxph(
  Surv(
    OS_days,
    OS_event
  ) ~
    se_z +
    age10 +
    stage_group +
    histology_group,
  data = analysis_data,
  ties = "efron",
  x = TRUE,
  y = TRUE,
  model = TRUE
)

ph_test <- cox.zph(
  ph_model,
  transform = "km",
  global = TRUE
)

ph_test_table <- as.data.frame(
  ph_test$table
) %>%
  rownames_to_column(
    "term"
  ) %>%
  as_tibble() %>%
  rename(
    chisq = chisq,
    df = df,
    p_value = p
  )

write_csv(
  ph_test_table,
  "results/tables/SE8_PH_test_detailed.csv"
)

cat(
  "[2/6] Standard Cox model and Schoenfeld test completed.\n"
)

# -------------------------------------------------------------------------
# 4. Cox model with a smooth time-varying SE8 coefficient.
#
#    The interaction is SE8_z × log(time / 1 year). Therefore:
#      beta_se_z = log-HR at exactly 1 year;
#      beta_tt   = change in log-HR for a one-unit increase in log-time.
# -------------------------------------------------------------------------
time_transform <- function(
    x,
    t,
    ...
) {
  x *
    log(
      pmax(
        t,
        1
      ) /
        365.25
    )
}

time_varying_model <- coxph(
  Surv(
    OS_days,
    OS_event
  ) ~
    se_z +
    age10 +
    stage_group +
    histology_group +
    tt(se_z),
  data = analysis_data,
  ties = "efron",
  tt = time_transform,
  x = TRUE,
  y = TRUE
)

coefficient_names <- names(
  coef(
    time_varying_model
  )
)

se_term <- which(
  coefficient_names == "se_z"
)

time_term <- grep(
  "tt\\(se_z\\)",
  coefficient_names
)

if (
  length(se_term) != 1 ||
    length(time_term) != 1
) {
  stop(
    paste0(
      "Could not identify se_z and tt(se_z) coefficients.\n",
      "Coefficient names were:\n",
      paste(
        coefficient_names,
        collapse = ", "
      )
    )
  )
}

beta <- coef(
  time_varying_model
)

variance_matrix <- vcov(
  time_varying_model
)

beta_se <- unname(
  beta[se_term]
)

beta_time <- unname(
  beta[time_term]
)

var_se <- variance_matrix[
  se_term,
  se_term
]

var_time <- variance_matrix[
  time_term,
  time_term
]

cov_se_time <- variance_matrix[
  se_term,
  time_term
]

interaction_se <- sqrt(
  var_time
)

interaction_z <- beta_time /
  interaction_se

interaction_p <- 2 *
  pnorm(
    -abs(
      interaction_z
    )
  )

cat(
  "[3/6] Time-varying SE8 Cox model completed.\n"
)

# -------------------------------------------------------------------------
# 5. Calculate adjusted SE8 HRs at prespecified follow-up times.
# -------------------------------------------------------------------------
report_times_years <- c(
  1,
  3,
  5
)

time_specific_HR <- tibble(
  time_years =
    report_times_years,
  time_days =
    report_times_years *
      365.25
) %>%
  mutate(
    log_time_relative_to_1_year =
      log(
        time_years
      ),
    log_HR =
      beta_se +
      beta_time *
      log_time_relative_to_1_year,
    variance_log_HR =
      var_se +
      (
        log_time_relative_to_1_year^2
      ) *
      var_time +
      2 *
      log_time_relative_to_1_year *
      cov_se_time,
    SE_log_HR =
      sqrt(
        pmax(
          variance_log_HR,
          0
        )
      ),
    HR =
      exp(
        log_HR
      ),
    CI_lower_95 =
      exp(
        log_HR -
          1.96 *
          SE_log_HR
      ),
    CI_upper_95 =
      exp(
        log_HR +
          1.96 *
          SE_log_HR
      ),
    z_value =
      log_HR /
      SE_log_HR,
    p_value =
      2 *
      pnorm(
        -abs(
          z_value
        )
      ),
    n_at_risk =
      vapply(
        time_days,
        function(current_time) {
          sum(
            analysis_data$OS_days >=
              current_time
          )
        },
        integer(1)
      ),
    cumulative_events =
      vapply(
        time_days,
        function(current_time) {
          sum(
            analysis_data$OS_event == 1L &
              analysis_data$OS_days <=
              current_time
          )
        },
        integer(1)
      ),
    time_interaction_beta =
      beta_time,
    time_interaction_SE =
      interaction_se,
    time_interaction_p =
      interaction_p,
    model =
      "Adjusted Cox model with SE8_z x log(time/1 year)",
    covariates =
      "age per 10 years + stage group + histology"
  ) %>%
  select(
    time_years,
    time_days,
    n_at_risk,
    cumulative_events,
    HR,
    CI_lower_95,
    CI_upper_95,
    p_value,
    log_HR,
    SE_log_HR,
    time_interaction_beta,
    time_interaction_SE,
    time_interaction_p,
    model,
    covariates
  )

write_csv(
  time_specific_HR,
  "results/tables/SE8_time_specific_HR.csv"
)

cat(
  "[4/6] Time-specific adjusted hazard ratios written.\n"
)

# -------------------------------------------------------------------------
# 6. Save model summaries, PH diagnostics and an HR-over-time figure.
# -------------------------------------------------------------------------
standard_model_table <- summary(
  ph_model
)$coefficients %>%
  as.data.frame() %>%
  rownames_to_column(
    "term"
  ) %>%
  as_tibble()

time_varying_model_table <- summary(
  time_varying_model
)$coefficients %>%
  as.data.frame() %>%
  rownames_to_column(
    "term"
  ) %>%
  as_tibble()

write_csv(
  standard_model_table,
  "results/tables/SE8_standard_Cox_model_coefficients.csv"
)

write_csv(
  time_varying_model_table,
  "results/tables/SE8_time_varying_Cox_model_coefficients.csv"
)

log_likelihood_PH <- as.numeric(
  logLik(
    ph_model
  )
)

log_likelihood_TV <- as.numeric(
  logLik(
    time_varying_model
  )
)

LRT_statistic <- 2 *
  (
    log_likelihood_TV -
      log_likelihood_PH
  )

LRT_p <- pchisq(
  LRT_statistic,
  df = 1,
  lower.tail = FALSE
)

model_comparison <- tibble(
  PH_log_likelihood =
    log_likelihood_PH,
  time_varying_log_likelihood =
    log_likelihood_TV,
  LRT_statistic =
    LRT_statistic,
  df = 1,
  LRT_p_value =
    LRT_p,
  AIC_PH =
    AIC(
      ph_model
    ),
  AIC_time_varying =
    AIC(
      time_varying_model
    ),
  delta_AIC_PH_minus_time_varying =
    AIC(
      ph_model
    ) -
    AIC(
      time_varying_model
    )
)

write_csv(
  model_comparison,
  "results/tables/SE8_PH_vs_time_varying_model_comparison.csv"
)

diagnostic_lines <- c(
  "SE8 proportional-hazards and time-varying-effect analysis",
  paste0(
    "Input file: ",
    input_file
  ),
  paste0(
    "Complete-case patients: ",
    nrow(
      analysis_data
    )
  ),
  paste0(
    "Deaths: ",
    sum(
      analysis_data$OS_event
    )
  ),
  "",
  "Standard adjusted Cox model:",
  capture.output(
    print(
      summary(
        ph_model
      )
    )
  ),
  "",
  "Scaled Schoenfeld residual test (KM time transform):",
  capture.output(
    print(
      ph_test
    )
  ),
  "",
  "Time-varying SE8 model:",
  capture.output(
    print(
      summary(
        time_varying_model
      )
    )
  ),
  "",
  paste0(
    "SE8 x log(time/1 year) interaction beta: ",
    signif(
      beta_time,
      6
    )
  ),
  paste0(
    "SE8 x log(time/1 year) interaction p-value: ",
    signif(
      interaction_p,
      6
    )
  ),
  paste0(
    "Likelihood-ratio p-value, PH versus time-varying model: ",
    signif(
      LRT_p,
      6
    )
  ),
  "",
  "Time-specific adjusted hazard ratios:",
  capture.output(
    print(
      time_specific_HR,
      n = nrow(
        time_specific_HR
      ),
      width = Inf
    )
  ),
  "",
  paste0(
    "Interpretation: the reported HR at year t equals ",
    "exp[beta(SE8_z) + beta(time interaction) x log(t years)]."
  )
)

writeLines(
  diagnostic_lines,
  "results/tables/SE8_PH_test_detailed.txt"
)

plot_times_years <- seq(
  0.25,
  min(
    8,
    max(
      analysis_data$OS_days,
      na.rm = TRUE
    ) /
      365.25
  ),
  length.out = 300
)

plot_data <- tibble(
  time_years =
    plot_times_years
) %>%
  mutate(
    log_time =
      log(
        time_years
      ),
    log_HR =
      beta_se +
      beta_time *
      log_time,
    variance_log_HR =
      var_se +
      log_time^2 *
      var_time +
      2 *
      log_time *
      cov_se_time,
    SE_log_HR =
      sqrt(
        pmax(
          variance_log_HR,
          0
        )
      ),
    HR =
      exp(
        log_HR
      ),
    CI_lower_95 =
      exp(
        log_HR -
          1.96 *
          SE_log_HR
      ),
    CI_upper_95 =
      exp(
        log_HR +
          1.96 *
          SE_log_HR
      )
  )

HR_plot <- ggplot(
  plot_data,
  aes(
    x = time_years,
    y = HR
  )
) +
  geom_hline(
    yintercept = 1,
    linetype = 2
  ) +
  geom_ribbon(
    aes(
      ymin = CI_lower_95,
      ymax = CI_upper_95
    ),
    alpha = 0.2
  ) +
  geom_line(
    linewidth = 0.9
  ) +
  geom_point(
    data = time_specific_HR,
    aes(
      x = time_years,
      y = HR
    ),
    size = 2.5
  ) +
  scale_y_log10() +
  labs(
    title =
      "Time-varying adjusted association between SE8 and overall survival",
    subtitle =
      "HR per 1-SD increase in SE8; adjusted for age, stage and histology",
    x =
      "Time since diagnosis (years)",
    y =
      "Time-specific hazard ratio (log scale)"
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    panel.grid.minor =
      element_blank()
  )

ggsave(
  "results/figures/SE8_time_specific_HR.png",
  plot = HR_plot,
  width = 8,
  height = 5.5,
  dpi = 300
)

ggsave(
  "results/figures/SE8_time_specific_HR.pdf",
  plot = HR_plot,
  width = 8,
  height = 5.5
)

output_files <- c(
  "results/tables/SE8_PH_test_detailed.txt",
  "results/tables/SE8_PH_test_detailed.csv",
  "results/tables/SE8_time_specific_HR.csv",
  "results/tables/SE8_standard_Cox_model_coefficients.csv",
  "results/tables/SE8_time_varying_Cox_model_coefficients.csv",
  "results/tables/SE8_PH_vs_time_varying_model_comparison.csv",
  "results/figures/SE8_time_specific_HR.png",
  "results/figures/SE8_time_specific_HR.pdf"
)

output_check <- tibble(
  file =
    output_files,
  exists =
    file.exists(
      output_files
    ),
  size_bytes =
    file.info(
      output_files
    )$size
)

print(
  ph_test_table,
  n = nrow(
    ph_test_table
  ),
  width = Inf
)

print(
  time_specific_HR,
  n = nrow(
    time_specific_HR
  ),
  width = Inf
)

print(
  model_comparison,
  n = nrow(
    model_comparison
  ),
  width = Inf
)

print(
  output_check,
  n = nrow(
    output_check
  ),
  width = Inf
)

if (!all(output_check$exists)) {
  stop(
    "One or more time-specific survival outputs were not generated."
  )
}

cat(
  paste0(
    "\n[5/6] Detailed PH diagnostics and time-specific HR outputs completed.\n",
    "[6/6] Do not replace the primary Cox model with this model; ",
    "use it as the prespecified sensitivity analysis for the borderline ",
    "SE8 proportional-hazards result.\n"
  )
)
