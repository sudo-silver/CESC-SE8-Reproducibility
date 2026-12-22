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
  library(tibble)
  library(stringr)
})

dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)

required_files <- c(
  correlations =
    "results/tables/TCGA_CESC_SE8_purity_correlations.csv",
  survival =
    "results/tables/TCGA_CESC_SE8_CPE_survival_models.csv",
  survival_attenuation =
    "results/tables/TCGA_CESC_SE8_CPE_survival_effect_attenuation.csv",
  survival_comparison =
    "results/tables/TCGA_CESC_SE8_CPE_survival_model_comparison.csv",
  survival_PH =
    "results/tables/TCGA_CESC_SE8_CPE_survival_PH_test.csv",
  survival_VIF =
    "results/tables/TCGA_CESC_SE8_CPE_survival_VIF.csv",
  sensitivity =
    "results/tables/TCGA_CESC_SE8_purity_sensitivity_survival_models.csv",
  histology =
    "results/tables/TCGA_CESC_SE8_CPE_histology_models.csv",
  histology_attenuation =
    "results/tables/TCGA_CESC_SE8_CPE_histology_effect_attenuation.csv",
  CPE_histology =
    "results/tables/TCGA_CESC_CPE_by_histology_adjusted_model.csv",
  time_specific =
    "results/tables/TCGA_CESC_SE8_CPE_time_specific_HR.csv",
  time_comparison =
    "results/tables/TCGA_CESC_SE8_CPE_PH_vs_time_varying_comparison.csv"
)

missing_files <- required_files[
  !file.exists(
    required_files
  )
]

if (length(missing_files) > 0) {
  stop(
    paste0(
      "Missing purity-analysis outputs:\n",
      paste(
        missing_files,
        collapse = "\n"
      )
    )
  )
}

purity_correlations <- read_csv(
  required_files[["correlations"]],
  show_col_types = FALSE
)

survival_results <- read_csv(
  required_files[["survival"]],
  show_col_types = FALSE
)

survival_attenuation <- read_csv(
  required_files[["survival_attenuation"]],
  show_col_types = FALSE
)

survival_comparison <- read_csv(
  required_files[["survival_comparison"]],
  show_col_types = FALSE
)

survival_PH <- read_csv(
  required_files[["survival_PH"]],
  show_col_types = FALSE
)

survival_VIF <- read_csv(
  required_files[["survival_VIF"]],
  show_col_types = FALSE
)

sensitivity_results <- read_csv(
  required_files[["sensitivity"]],
  show_col_types = FALSE
)

histology_results <- read_csv(
  required_files[["histology"]],
  show_col_types = FALSE
)

histology_attenuation <- read_csv(
  required_files[["histology_attenuation"]],
  show_col_types = FALSE
)

CPE_histology <- read_csv(
  required_files[["CPE_histology"]],
  show_col_types = FALSE
)

time_specific <- read_csv(
  required_files[["time_specific"]],
  show_col_types = FALSE
)

time_comparison <- read_csv(
  required_files[["time_comparison"]],
  show_col_types = FALSE
)

CPE_correlation <- purity_correlations %>%
  filter(
    purity_measure == "CPE"
  )

SE8_CPE_survival <- survival_results %>%
  filter(
    model == "CPE-adjusted model",
    term == "se_z"
  )

CPE_survival_term <- survival_results %>%
  filter(
    model == "CPE-adjusted model",
    term == "CPE_z"
  )

SE8_histology_before <- histology_results %>%
  filter(
    model ==
      "Same-sample histology model without purity",
    term ==
      "histology_groupSquamous"
  )

SE8_histology_after <- histology_results %>%
  filter(
    model ==
      "CPE-adjusted histology model",
    term ==
      "histology_groupSquamous"
  )

CPE_effect_on_SE8 <- histology_results %>%
  filter(
    model ==
      "CPE-adjusted histology model",
    term ==
      "CPE_z"
  )

adjusted_sensitivity <- sensitivity_results %>%
  filter(
    model ==
      "Purity-adjusted model"
  )

all_adjusted_HR_below_one <- all(
  adjusted_sensitivity$HR < 1,
  na.rm = TRUE
)

all_adjusted_p_below_005 <- all(
  adjusted_sensitivity$p_value < 0.05,
  na.rm = TRUE
)

maximum_survival_attenuation <- max(
  adjusted_sensitivity$absolute_beta_attenuation_percentage,
  na.rm = TRUE
)

maximum_VIF <- max(
  survival_VIF$VIF,
  na.rm = TRUE
)

SE8_PH_p <- survival_PH %>%
  filter(
    term == "se_z"
  ) %>%
  pull(
    p_value
  )

global_PH_p <- survival_PH %>%
  filter(
    term == "GLOBAL"
  ) %>%
  pull(
    p_value
  )

final_summary <- tibble(
  metric = c(
    "SE8_vs_CPE_Spearman_rho",
    "SE8_vs_CPE_Spearman_q",
    "CPE_adjusted_SE8_HR",
    "CPE_adjusted_SE8_CI_lower_95",
    "CPE_adjusted_SE8_CI_upper_95",
    "CPE_adjusted_SE8_p",
    "CPE_survival_term_HR",
    "CPE_survival_term_p",
    "SE8_survival_beta_attenuation_percent",
    "CPE_survival_model_LRT_p",
    "CPE_survival_model_delta_AIC",
    "Squamous_SE8_coefficient_before_CPE",
    "Squamous_SE8_coefficient_after_CPE",
    "Squamous_SE8_attenuation_percent",
    "CPE_effect_on_SE8_logit",
    "CPE_effect_on_SE8_p",
    "Squamous_effect_on_CPE",
    "Squamous_effect_on_CPE_p",
    "CPE_adjusted_time_interaction_p",
    "CPE_adjusted_HR_at_1_year",
    "CPE_adjusted_HR_at_3_years",
    "CPE_adjusted_HR_at_5_years",
    "All_purity_adjusted_HR_below_1",
    "All_purity_adjusted_p_below_0.05",
    "Maximum_survival_attenuation_percent",
    "Maximum_survival_VIF",
    "CPE_adjusted_SE8_PH_p",
    "CPE_adjusted_global_PH_p"
  ),
  value = c(
    CPE_correlation$Spearman_rho,
    CPE_correlation$Spearman_q,
    SE8_CPE_survival$HR,
    SE8_CPE_survival$CI_lower_95,
    SE8_CPE_survival$CI_upper_95,
    SE8_CPE_survival$p_value,
    CPE_survival_term$HR,
    CPE_survival_term$p_value,
    survival_attenuation$absolute_beta_attenuation_percentage,
    survival_comparison$LRT_p,
    survival_comparison$delta_AIC_without_minus_with,
    SE8_histology_before$estimate,
    SE8_histology_after$estimate,
    histology_attenuation$absolute_coefficient_attenuation_percentage,
    CPE_effect_on_SE8$estimate,
    CPE_effect_on_SE8$p_value,
    CPE_histology$estimate,
    CPE_histology$p_value,
    unique(
      time_specific$time_interaction_p
    ),
    time_specific$HR[
      time_specific$time_years == 1
    ],
    time_specific$HR[
      time_specific$time_years == 3
    ],
    time_specific$HR[
      time_specific$time_years == 5
    ],
    all_adjusted_HR_below_one,
    all_adjusted_p_below_005,
    maximum_survival_attenuation,
    maximum_VIF,
    SE8_PH_p,
    global_PH_p
  )
)

write_csv(
  final_summary,
  "results/tables/TCGA_CESC_SE8_purity_final_summary.csv"
)

claim_summary <- tibble(
  domain = c(
    "Purity association",
    "Survival robustness",
    "Histology robustness",
    "Time dependence",
    "Collinearity",
    "Overall interpretation"
  ),
  conclusion = c(
    paste0(
      "SE8 was moderately inversely correlated with CPE purity ",
      "(Spearman rho = ",
      formatC(
        CPE_correlation$Spearman_rho,
        digits = 3,
        format = "f"
      ),
      ")."
    ),
    paste0(
      "After CPE adjustment, the SE8 hazard ratio was ",
      formatC(
        SE8_CPE_survival$HR,
        digits = 3,
        format = "f"
      ),
      " (95% CI ",
      formatC(
        SE8_CPE_survival$CI_lower_95,
        digits = 3,
        format = "f"
      ),
      "-",
      formatC(
        SE8_CPE_survival$CI_upper_95,
        digits = 3,
        format = "f"
      ),
      "), with ",
      formatC(
        survival_attenuation$absolute_beta_attenuation_percentage,
        digits = 1,
        format = "f"
      ),
      "% attenuation of the SE8 coefficient."
    ),
    paste0(
      "The squamous-histology coefficient remained positive after ",
      "CPE adjustment and was attenuated by ",
      formatC(
        histology_attenuation$absolute_coefficient_attenuation_percentage,
        digits = 1,
        format = "f"
      ),
      "%."
    ),
    paste0(
      "The favourable association remained strongest at 1 year ",
      "(HR ",
      formatC(
        time_specific$HR[
          time_specific$time_years == 1
        ],
        digits = 3,
        format = "f"
      ),
      ") and attenuated over time; the interaction p-value was ",
      formatC(
        unique(
          time_specific$time_interaction_p
        ),
        digits = 4,
        format = "f"
      ),
      "."
    ),
    paste0(
      "The maximum VIF in the CPE-adjusted survival model was ",
      formatC(
        maximum_VIF,
        digits = 2,
        format = "f"
      ),
      ", indicating no important multicollinearity."
    ),
    paste0(
      "Tumour purity explains part, but not most, of the SE8-histology ",
      "association and does not account for the favourable survival ",
      "association."
    )
  )
)

write_csv(
  claim_summary,
  "results/tables/TCGA_CESC_SE8_purity_manuscript_claims.csv"
)

print(
  final_summary,
  n = nrow(
    final_summary
  ),
  width = Inf
)

print(
  claim_summary,
  n = nrow(
    claim_summary
  ),
  width = Inf
)

# Optional ESTIMATE component status
estimate_component_files <- c(
  scores =
    "results/tables/TCGA_CESC_ESTIMATE_scores_patient_level.csv",
  correlations =
    "results/tables/TCGA_CESC_SE8_ESTIMATE_correlation_summary.csv"
)

estimate_status <- tibble(
  component = names(
    estimate_component_files
  ),
  file = unname(
    estimate_component_files
  ),
  exists = file.exists(
    estimate_component_files
  )
)

write_csv(
  estimate_status,
  "results/tables/TCGA_CESC_ESTIMATE_component_analysis_status.csv"
)

# Archive final purity update
freeze_root <- "results/final_analysis_freeze_20260620"

if (!dir.exists(freeze_root)) {
  dir.create(
    freeze_root,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

purity_freeze_dir <- file.path(
  freeze_root,
  "purity_update"
)

dir.create(
  purity_freeze_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

archive_candidates <- unique(
  c(
    unname(
      required_files
    ),
    "results/tables/TCGA_CESC_SE8_purity_final_summary.csv",
    "results/tables/TCGA_CESC_SE8_purity_manuscript_claims.csv",
    "results/tables/TCGA_CESC_ESTIMATE_component_analysis_status.csv",
    "results/tables/TCGA_CESC_purity_availability_and_distribution.csv",
    "results/tables/TCGA_CESC_purity_matching_audit.csv",
    "results/tables/TCGA_CESC_SE8_clinical_purity_merged_patient_level.csv",
    "results/tables/TCGA_CESC_SE8_purity_sensitivity_survival_models.csv",
    "results/tables/TCGA_CESC_SE8_CPE_histology_VIF.csv",
    "results/figures/TCGA_CESC_SE8_vs_CPE_purity.png",
    "results/figures/TCGA_CESC_SE8_vs_CPE_purity.pdf",
    "results/figures/TCGA_CESC_SE8_purity_adjusted_survival_forest.png",
    "results/figures/TCGA_CESC_SE8_purity_adjusted_survival_forest.pdf",
    "R/28b_TCGA_CESC_CPE_purity_adjusted_models_v3.R",
    "data/processed/Aran2015_TCGA_CESC_tumor_purity.csv",
    "data/external/Aran2015_TCGA_tumor_purity_Supplementary_Data1.xlsx",
    unname(
      estimate_component_files
    ),
    "R/28a_TCGA_CESC_ESTIMATE_scores.R"
  )
)

archive_files <- archive_candidates[
  file.exists(
    archive_candidates
  )
]

copy_status <- file.copy(
  from = archive_files,
  to = purity_freeze_dir,
  overwrite = TRUE
)

if (!all(copy_status)) {
  stop(
    "One or more purity-analysis files could not be archived."
  )
}

archived_files <- list.files(
  purity_freeze_dir,
  full.names = TRUE
)

purity_manifest <- tibble(
  file =
    basename(
      archived_files
    ),
  size_bytes =
    file.info(
      archived_files
    )$size,
  md5 =
    unname(
      tools::md5sum(
        archived_files
      )
    )
)

write_csv(
  purity_manifest,
  file.path(
    purity_freeze_dir,
    "purity_update_manifest_md5.csv"
  )
)

cat(
  paste0(
    "\nFinal purity synthesis completed.\n",
    "Summary: results/tables/TCGA_CESC_SE8_purity_final_summary.csv\n",
    "Claims: results/tables/TCGA_CESC_SE8_purity_manuscript_claims.csv\n",
    "Archive: ",
    purity_freeze_dir,
    "\n"
  )
)
