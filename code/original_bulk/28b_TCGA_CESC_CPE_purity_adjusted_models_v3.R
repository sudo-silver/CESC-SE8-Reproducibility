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
  library(survival)
  library(ggplot2)
})

set.seed(20260620)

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

# =============================================================================
# 1. Locate required input files
# =============================================================================
clinical_candidates <- c(
  "data/processed/CESC_SE_clinical_merged_patient_level.csv",
  "data/CESC_SE_clinical_merged_patient_level.csv",
  "CESC_SE_clinical_merged_patient_level.csv"
)

clinical_file <- clinical_candidates[
  file.exists(clinical_candidates)
][1]

if (is.na(clinical_file)) {
  stop(
    paste0(
      "Patient-level SE8/clinical file was not found.\nExpected one of:\n",
      paste(clinical_candidates, collapse = "\n")
    )
  )
}

purity_candidates <- c(
  "data/processed/Aran2015_TCGA_CESC_tumor_purity.csv",
  "data/Aran2015_TCGA_CESC_tumor_purity.csv",
  "Aran2015_TCGA_CESC_tumor_purity.csv"
)

purity_file <- purity_candidates[
  file.exists(purity_candidates)
][1]

if (is.na(purity_file)) {
  stop(
    paste0(
      "Processed TCGA-CESC purity file was not found.\nExpected one of:\n",
      paste(purity_candidates, collapse = "\n")
    )
  )
}

cat("[1/10] Required clinical and purity files located.\n")

# =============================================================================
# 2. Helper functions
# =============================================================================
normalise_patient_id <- function(x) {
  x <- str_replace_all(
    as.character(x),
    "\\.",
    "-"
  )

  str_sub(
    x,
    1,
    12
  )
}

pick_first_column <- function(data, candidates, required = TRUE) {
  present <- candidates[
    candidates %in% names(data)
  ]

  if (length(present) == 0) {
    if (required) {
      stop(
        paste(
          "None of the required columns were found:",
          paste(candidates, collapse = ", ")
        )
      )
    }

    return(NA_character_)
  }

  present[1]
}

safe_z <- function(x) {
  x <- as.numeric(x)

  if (
    sum(is.finite(x)) < 2 ||
      sd(x, na.rm = TRUE) == 0
  ) {
    return(
      rep(
        NA_real_,
        length(x)
      )
    )
  }

  as.numeric(
    scale(x)
  )
}

extract_cox_term <- function(
    fitted_model,
    term,
    model_name,
    purity_measure
) {
  coefficient_table <- summary(
    fitted_model
  )$coefficients

  confidence_table <- summary(
    fitted_model
  )$conf.int

  model_n <- as.integer(
    fitted_model$n
  )

  model_events <- as.integer(
    fitted_model$nevent
  )

  if (!term %in% rownames(coefficient_table)) {
    return(
      tibble(
        model = model_name,
        purity_measure = purity_measure,
        term = term,
        beta = NA_real_,
        standard_error = NA_real_,
        HR = NA_real_,
        CI_lower_95 = NA_real_,
        CI_upper_95 = NA_real_,
        p_value = NA_real_,
        n = model_n,
        events = model_events
      )
    )
  }

  tibble(
    model = model_name,
    purity_measure = purity_measure,
    term = term,
    beta = unname(
      coefficient_table[
        term,
        "coef"
      ]
    ),
    standard_error = unname(
      coefficient_table[
        term,
        "se(coef)"
      ]
    ),
    HR = unname(
      confidence_table[
        term,
        "exp(coef)"
      ]
    ),
    CI_lower_95 = unname(
      confidence_table[
        term,
        "lower .95"
      ]
    ),
    CI_upper_95 = unname(
      confidence_table[
        term,
        "upper .95"
      ]
    ),
    p_value = unname(
      coefficient_table[
        term,
        "Pr(>|z|)"
      ]
    ),
    n = model_n,
    events = model_events
  )
}

model_row_count <- function(fitted_model) {
  model_frame <- tryCatch(
    stats::model.frame(
      fitted_model
    ),
    error = function(error_condition) {
      NULL
    }
  )

  if (
    !is.null(model_frame) &&
      !is.null(
        nrow(
          model_frame
        )
      )
  ) {
    return(
      as.integer(
        nrow(
          model_frame
        )
      )
    )
  }

  residual_values <- tryCatch(
    stats::residuals(
      fitted_model
    ),
    error = function(error_condition) {
      NULL
    }
  )

  if (!is.null(residual_values)) {
    return(
      as.integer(
        length(
          residual_values
        )
      )
    )
  }

  NA_integer_
}

extract_lm_term <- function(
    fitted_model,
    term,
    model_name,
    purity_measure
) {
  coefficient_table <- summary(
    fitted_model
  )$coefficients

  model_n <- model_row_count(
    fitted_model
  )

  if (!term %in% rownames(coefficient_table)) {
    return(
      tibble(
        model = model_name,
        purity_measure = purity_measure,
        term = term,
        estimate = NA_real_,
        standard_error = NA_real_,
        CI_lower_95 = NA_real_,
        CI_upper_95 = NA_real_,
        p_value = NA_real_,
        n = model_n
      )
    )
  }

  estimate_value <- unname(
    coefficient_table[
      term,
      "Estimate"
    ]
  )

  standard_error_value <- unname(
    coefficient_table[
      term,
      "Std. Error"
    ]
  )

  tibble(
    model = model_name,
    purity_measure = purity_measure,
    term = term,
    estimate = estimate_value,
    standard_error = standard_error_value,
    CI_lower_95 =
      estimate_value -
      1.96 *
      standard_error_value,
    CI_upper_95 =
      estimate_value +
      1.96 *
      standard_error_value,
    p_value = unname(
      coefficient_table[
        term,
        "Pr(>|t|)"
      ]
    ),
    n = model_n
  )
}

calculate_vif <- function(model) {
  design_matrix <- model.matrix(model)

  if ("(Intercept)" %in% colnames(design_matrix)) {
    design_matrix <- design_matrix[
      ,
      colnames(design_matrix) != "(Intercept)",
      drop = FALSE
    ]
  }

  if (ncol(design_matrix) < 2) {
    return(
      tibble(
        term = colnames(design_matrix),
        VIF = NA_real_
      )
    )
  }

  vif_values <- vapply(
    seq_len(ncol(design_matrix)),
    function(column_index) {
      response <- design_matrix[
        ,
        column_index
      ]

      predictors <- design_matrix[
        ,
        -column_index,
        drop = FALSE
      ]

      auxiliary_model <- lm(
        response ~ predictors
      )

      r_squared <- summary(
        auxiliary_model
      )$r.squared

      if (
        !is.finite(r_squared) ||
          r_squared >= 1
      ) {
        return(Inf)
      }

      1 /
        (
          1 -
          r_squared
        )
    },
    numeric(1)
  )

  tibble(
    term = colnames(design_matrix),
    VIF = vif_values
  )
}

# =============================================================================
# 3. Read and standardise the clinical table
# =============================================================================
clinical_raw <- read_csv(
  clinical_file,
  show_col_types = FALSE
)

required_clinical_columns <- c(
  "patient_id",
  "SE8",
  "age",
  "OS_event",
  "OS_days",
  "stage_group",
  "histology_group"
)

missing_clinical_columns <- setdiff(
  required_clinical_columns,
  names(clinical_raw)
)

if (length(missing_clinical_columns) > 0) {
  stop(
    paste(
      "Clinical file is missing required columns:",
      paste(
        missing_clinical_columns,
        collapse = ", "
      )
    )
  )
}

clinical_data <- clinical_raw %>%
  mutate(
    patient_id =
      normalise_patient_id(
        patient_id
      ),
    SE8 =
      as.numeric(
        SE8
      ),
    age =
      as.numeric(
        age
      ),
    age10 =
      age / 10,
    OS_event =
      as.integer(
        OS_event
      ),
    OS_days =
      as.numeric(
        OS_days
      ),
    stage_group =
      factor(
        as.character(
          stage_group
        ),
        levels = c(
          "I-II",
          "III-IV"
        )
      ),
    histology_group =
      factor(
        as.character(
          histology_group
        ),
        levels = c(
          "Adenocarcinoma",
          "Squamous"
        )
      )
  )

if (anyDuplicated(clinical_data$patient_id) > 0) {
  stop(
    "Duplicate patient IDs were found in the patient-level clinical table."
  )
}

cat(
  "[2/10] Clinical table standardised:",
  nrow(clinical_data),
  "patients.\n"
)

# =============================================================================
# 4. Read, validate and collapse the Aran purity table to patient level
# =============================================================================
purity_raw <- read_csv(
  purity_file,
  show_col_types = FALSE
)

purity_patient_column <- pick_first_column(
  purity_raw,
  c(
    "patient_id",
    "Patient_ID",
    "patient"
  )
)

purity_sample_type_column <- pick_first_column(
  purity_raw,
  c(
    "sample_type_code",
    "Sample_type_code",
    "sample_type"
  ),
  required = FALSE
)

CPE_column <- pick_first_column(
  purity_raw,
  c(
    "CPE_purity",
    "CPE"
  )
)

ESTIMATE_purity_column <- pick_first_column(
  purity_raw,
  c(
    "ESTIMATE_purity",
    "ESTIMATE"
  ),
  required = FALSE
)

LUMP_column <- pick_first_column(
  purity_raw,
  c(
    "LUMP_purity",
    "LUMP"
  ),
  required = FALSE
)

IHC_column <- pick_first_column(
  purity_raw,
  c(
    "IHC_purity",
    "IHC"
  ),
  required = FALSE
)

purity_standardised <- purity_raw %>%
  transmute(
    patient_id =
      normalise_patient_id(
        .data[[purity_patient_column]]
      ),
    sample_type_code =
      if (
        !is.na(
          purity_sample_type_column
        )
      ) {
        str_pad(
          as.character(
            .data[[purity_sample_type_column]]
          ),
          width = 2,
          side = "left",
          pad = "0"
        )
      } else {
        NA_character_
      },
    CPE_purity =
      as.numeric(
        .data[[CPE_column]]
      ),
    ESTIMATE_purity =
      if (
        !is.na(
          ESTIMATE_purity_column
        )
      ) {
        as.numeric(
          .data[[ESTIMATE_purity_column]]
        )
      } else {
        NA_real_
      },
    LUMP_purity =
      if (
        !is.na(
          LUMP_column
        )
      ) {
        as.numeric(
          .data[[LUMP_column]]
        )
      } else {
        NA_real_
      },
    IHC_purity =
      if (
        !is.na(
          IHC_column
        )
      ) {
        as.numeric(
          .data[[IHC_column]]
        )
      } else {
        NA_real_
      }
  )

if (
  any(
    purity_standardised$CPE_purity < 0 |
      purity_standardised$CPE_purity > 1,
    na.rm = TRUE
  )
) {
  stop(
    "CPE purity values outside the expected 0-1 range were found."
  )
}

if (
  any(
    !is.na(
      purity_standardised$sample_type_code
    )
  )
) {
  purity_for_patient <- purity_standardised %>%
    filter(
      is.na(sample_type_code) |
        sample_type_code == "01"
    )
} else {
  purity_for_patient <- purity_standardised
}

purity_patient_level <- purity_for_patient %>%
  group_by(
    patient_id
  ) %>%
  summarise(
    n_purity_rows =
      n(),
    CPE_purity =
      if (
        all(
          is.na(
            CPE_purity
          )
        )
      ) {
        NA_real_
      } else {
        mean(
          CPE_purity,
          na.rm = TRUE
        )
      },
    ESTIMATE_purity =
      if (
        all(
          is.na(
            ESTIMATE_purity
          )
        )
      ) {
        NA_real_
      } else {
        mean(
          ESTIMATE_purity,
          na.rm = TRUE
        )
      },
    LUMP_purity =
      if (
        all(
          is.na(
            LUMP_purity
          )
        )
      ) {
        NA_real_
      } else {
        mean(
          LUMP_purity,
          na.rm = TRUE
        )
      },
    IHC_purity =
      if (
        all(
          is.na(
            IHC_purity
          )
        )
      ) {
        NA_real_
      } else {
        mean(
          IHC_purity,
          na.rm = TRUE
        )
      },
    .groups = "drop"
  )

purity_availability <- purity_patient_level %>%
  summarise(
    n_purity_patients =
      n(),
    CPE_available =
      sum(
        is.finite(
          CPE_purity
        )
      ),
    ESTIMATE_available =
      sum(
        is.finite(
          ESTIMATE_purity
        )
      ),
    LUMP_available =
      sum(
        is.finite(
          LUMP_purity
        )
      ),
    IHC_available =
      sum(
        is.finite(
          IHC_purity
        )
      ),
    CPE_min =
      min(
        CPE_purity,
        na.rm = TRUE
      ),
    CPE_median =
      median(
        CPE_purity,
        na.rm = TRUE
      ),
    CPE_max =
      max(
        CPE_purity,
        na.rm = TRUE
      )
  )

write_csv(
  purity_availability,
  "results/tables/TCGA_CESC_purity_availability_and_distribution.csv"
)

print(
  purity_availability,
  n = Inf,
  width = Inf
)

cat("[3/10] Aran purity table validated and collapsed to patient level.\n")

# =============================================================================
# 5. Merge SE8/clinical data with purity
# =============================================================================
merged_data <- clinical_data %>%
  left_join(
    purity_patient_level,
    by = "patient_id"
  ) %>%
  mutate(
    se_z =
      safe_z(
        SE8
      ),
    CPE_z =
      safe_z(
        CPE_purity
      ),
    ESTIMATE_purity_z =
      safe_z(
        ESTIMATE_purity
      ),
    LUMP_purity_z =
      safe_z(
        LUMP_purity
      ),
    IHC_purity_z =
      safe_z(
        IHC_purity
      ),
    SE8_logit =
      qlogis(
        pmin(
          pmax(
            SE8,
            1e-6
          ),
          1 -
            1e-6
        )
      )
  )

matching_audit <- tibble(
  clinical_patients =
    n_distinct(
      clinical_data$patient_id
    ),
  purity_patients =
    n_distinct(
      purity_patient_level$patient_id
    ),
  matched_any_purity =
    sum(
      clinical_data$patient_id %in%
        purity_patient_level$patient_id
    ),
  CPE_matched =
    sum(
      is.finite(
        merged_data$CPE_purity
      )
    ),
  clinical_without_CPE =
    sum(
      !is.finite(
        merged_data$CPE_purity
      )
    )
)

write_csv(
  matching_audit,
  "results/tables/TCGA_CESC_purity_matching_audit.csv"
)

write_csv(
  merged_data,
  "results/tables/TCGA_CESC_SE8_clinical_purity_merged_patient_level.csv"
)

print(
  matching_audit,
  n = Inf,
  width = Inf
)

if (matching_audit$CPE_matched < 250) {
  stop(
    paste(
      "Only",
      matching_audit$CPE_matched,
      "clinical patients have CPE purity. Check barcode harmonisation."
    )
  )
}

cat("[4/10] Clinical and purity data merged successfully.\n")

# =============================================================================
# 6. SE8-purity correlations and purity distribution by histology
# =============================================================================
purity_measure_specification <- tibble(
  purity_measure = c(
    "CPE",
    "ESTIMATE_purity",
    "LUMP",
    "IHC"
  ),
  purity_column = c(
    "CPE_purity",
    "ESTIMATE_purity",
    "LUMP_purity",
    "IHC_purity"
  ),
  purity_z_column = c(
    "CPE_z",
    "ESTIMATE_purity_z",
    "LUMP_purity_z",
    "IHC_purity_z"
  )
)

purity_correlations <- bind_rows(
  lapply(
    seq_len(
      nrow(
        purity_measure_specification
      )
    ),
    function(index) {
      measure_name <-
        purity_measure_specification$purity_measure[
          index
        ]

      measure_column <-
        purity_measure_specification$purity_column[
          index
        ]

      analysis_data <- merged_data %>%
        filter(
          is.finite(
            SE8
          ),
          is.finite(
            .data[[measure_column]]
          )
        )

      if (nrow(analysis_data) < 10) {
        return(
          tibble(
            purity_measure = measure_name,
            n = nrow(analysis_data),
            Spearman_rho = NA_real_,
            Spearman_p = NA_real_,
            Pearson_r = NA_real_,
            Pearson_p = NA_real_
          )
        )
      }

      spearman_test <- cor.test(
        analysis_data$SE8,
        analysis_data[[measure_column]],
        method = "spearman",
        exact = FALSE
      )

      pearson_test <- cor.test(
        analysis_data$SE8,
        analysis_data[[measure_column]],
        method = "pearson"
      )

      tibble(
        purity_measure = measure_name,
        n = nrow(analysis_data),
        Spearman_rho =
          unname(
            spearman_test$estimate
          ),
        Spearman_p =
          spearman_test$p.value,
        Pearson_r =
          unname(
            pearson_test$estimate
          ),
        Pearson_p =
          pearson_test$p.value
      )
    }
  )
) %>%
  mutate(
    Spearman_q =
      p.adjust(
        Spearman_p,
        method = "BH"
      ),
    Pearson_q =
      p.adjust(
        Pearson_p,
        method = "BH"
      )
  )

write_csv(
  purity_correlations,
  "results/tables/TCGA_CESC_SE8_purity_correlations.csv"
)

print(
  purity_correlations,
  n = Inf,
  width = Inf
)

CPE_histology_summary <- merged_data %>%
  filter(
    is.finite(
      CPE_purity
    ),
    !is.na(
      histology_group
    )
  ) %>%
  group_by(
    histology_group
  ) %>%
  summarise(
    n = n(),
    CPE_mean =
      mean(
        CPE_purity
      ),
    CPE_median =
      median(
        CPE_purity
      ),
    CPE_SD =
      sd(
        CPE_purity
      ),
    .groups = "drop"
  )

CPE_histology_model_data <- merged_data %>%
  filter(
    is.finite(
      CPE_purity
    ),
    is.finite(
      age10
    ),
    !is.na(
      stage_group
    ),
    !is.na(
      histology_group
    )
  )

CPE_histology_model <- lm(
  CPE_purity ~
    histology_group +
    age10 +
    stage_group,
  data = CPE_histology_model_data
)

CPE_histology_model_result <- extract_lm_term(
  CPE_histology_model,
  "histology_groupSquamous",
  "CPE purity by histology, adjusted for age and stage",
  "CPE"
)

write_csv(
  CPE_histology_summary,
  "results/tables/TCGA_CESC_CPE_by_histology_summary.csv"
)

write_csv(
  CPE_histology_model_result,
  "results/tables/TCGA_CESC_CPE_by_histology_adjusted_model.csv"
)

cat("[5/10] Purity-correlation and histology-purity analyses completed.\n")

# =============================================================================
# 7. CPE-adjusted survival models on the same complete-case cohort
# =============================================================================
survival_CPE_data <- merged_data %>%
  filter(
    is.finite(
      OS_days
    ),
    OS_days > 0,
    OS_event %in% c(
      0L,
      1L
    ),
    is.finite(
      se_z
    ),
    is.finite(
      age10
    ),
    !is.na(
      stage_group
    ),
    !is.na(
      histology_group
    ),
    is.finite(
      CPE_z
    )
  )

if (
  nrow(
    survival_CPE_data
  ) < 200 ||
    sum(
      survival_CPE_data$OS_event
    ) < 40
) {
  stop(
    paste0(
      "Unexpectedly small CPE survival cohort: ",
      nrow(
        survival_CPE_data
      ),
      " patients and ",
      sum(
        survival_CPE_data$OS_event
      ),
      " events."
    )
  )
}

survival_model_base_same_sample <- coxph(
  Surv(
    OS_days,
    OS_event
  ) ~
    se_z +
    age10 +
    stage_group +
    histology_group,
  data = survival_CPE_data,
  ties = "efron",
  x = TRUE,
  y = TRUE,
  model = TRUE
)

survival_model_CPE <- coxph(
  Surv(
    OS_days,
    OS_event
  ) ~
    se_z +
    age10 +
    stage_group +
    histology_group +
    CPE_z,
  data = survival_CPE_data,
  ties = "efron",
  x = TRUE,
  y = TRUE,
  model = TRUE
)

survival_CPE_results <- bind_rows(
  extract_cox_term(
    survival_model_base_same_sample,
    "se_z",
    "Same-sample model without purity",
    "None"
  ),
  extract_cox_term(
    survival_model_CPE,
    "se_z",
    "CPE-adjusted model",
    "CPE"
  ),
  extract_cox_term(
    survival_model_CPE,
    "CPE_z",
    "CPE-adjusted model",
    "CPE"
  )
)

base_SE8_beta <- survival_CPE_results %>%
  filter(
    model ==
      "Same-sample model without purity",
    term ==
      "se_z"
  ) %>%
  pull(
    beta
  )

CPE_adjusted_SE8_beta <- survival_CPE_results %>%
  filter(
    model ==
      "CPE-adjusted model",
    term ==
      "se_z"
  ) %>%
  pull(
    beta
  )

survival_effect_attenuation <- tibble(
  comparison =
    "SE8 coefficient before versus after CPE adjustment",
  beta_before =
    base_SE8_beta,
  beta_after =
    CPE_adjusted_SE8_beta,
  absolute_beta_attenuation_percentage =
    100 *
    (
      abs(
        base_SE8_beta
      ) -
      abs(
        CPE_adjusted_SE8_beta
      )
    ) /
    abs(
      base_SE8_beta
    ),
  sign_preserved =
    sign(
      base_SE8_beta
    ) ==
    sign(
      CPE_adjusted_SE8_beta
    )
)

survival_model_comparison <- tibble(
  n =
    survival_model_CPE$n,
  events =
    survival_model_CPE$nevent,
  logLik_without_CPE =
    as.numeric(
      logLik(
        survival_model_base_same_sample
      )
    ),
  logLik_with_CPE =
    as.numeric(
      logLik(
        survival_model_CPE
      )
    ),
  LRT_statistic =
    2 *
    (
      as.numeric(
        logLik(
          survival_model_CPE
        )
      ) -
      as.numeric(
        logLik(
          survival_model_base_same_sample
        )
      )
    ),
  LRT_df = 1
) %>%
  mutate(
    LRT_p =
      pchisq(
        LRT_statistic,
        df = LRT_df,
        lower.tail = FALSE
      ),
    AIC_without_CPE =
      AIC(
        survival_model_base_same_sample
      ),
    AIC_with_CPE =
      AIC(
        survival_model_CPE
      ),
    delta_AIC_without_minus_with =
      AIC_without_CPE -
      AIC_with_CPE
  )

survival_CPE_PH_test <- as.data.frame(
  cox.zph(
    survival_model_CPE,
    transform = "km",
    global = TRUE
  )$table
) %>%
  rownames_to_column(
    "term"
  ) %>%
  as_tibble() %>%
  rename(
    p_value = p
  )

survival_CPE_vif <- calculate_vif(
  survival_model_CPE
)

write_csv(
  survival_CPE_results,
  "results/tables/TCGA_CESC_SE8_CPE_survival_models.csv"
)

write_csv(
  survival_effect_attenuation,
  "results/tables/TCGA_CESC_SE8_CPE_survival_effect_attenuation.csv"
)

write_csv(
  survival_model_comparison,
  "results/tables/TCGA_CESC_SE8_CPE_survival_model_comparison.csv"
)

write_csv(
  survival_CPE_PH_test,
  "results/tables/TCGA_CESC_SE8_CPE_survival_PH_test.csv"
)

write_csv(
  survival_CPE_vif,
  "results/tables/TCGA_CESC_SE8_CPE_survival_VIF.csv"
)

print(
  survival_CPE_results,
  n = Inf,
  width = Inf
)

print(
  survival_effect_attenuation,
  n = Inf,
  width = Inf
)

print(
  survival_model_comparison,
  n = Inf,
  width = Inf
)

cat("[6/10] CPE-adjusted survival models completed.\n")

# =============================================================================
# 8. Sensitivity survival models using all available purity measures
# =============================================================================
purity_survival_sensitivity <- bind_rows(
  lapply(
    seq_len(
      nrow(
        purity_measure_specification
      )
    ),
    function(index) {
      measure_name <-
        purity_measure_specification$purity_measure[
          index
        ]

      measure_z_column <-
        purity_measure_specification$purity_z_column[
          index
        ]

      analysis_data <- merged_data %>%
        filter(
          is.finite(
            OS_days
          ),
          OS_days > 0,
          OS_event %in% c(
            0L,
            1L
          ),
          is.finite(
            se_z
          ),
          is.finite(
            age10
          ),
          !is.na(
            stage_group
          ),
          !is.na(
            histology_group
          ),
          is.finite(
            .data[[measure_z_column]]
          )
        )

      if (
        nrow(
          analysis_data
        ) < 100 ||
          sum(
            analysis_data$OS_event
          ) < 20
      ) {
        return(
          tibble(
            model = c(
              "Same-sample model without purity",
              "Purity-adjusted model"
            ),
            purity_measure = measure_name,
            term = "se_z",
            beta = NA_real_,
            standard_error = NA_real_,
            HR = NA_real_,
            CI_lower_95 = NA_real_,
            CI_upper_95 = NA_real_,
            p_value = NA_real_,
            n = nrow(
              analysis_data
            ),
            events = sum(
              analysis_data$OS_event
            )
          )
        )
      }

      model_without_purity <- coxph(
        Surv(
          OS_days,
          OS_event
        ) ~
          se_z +
          age10 +
          stage_group +
          histology_group,
        data = analysis_data,
        ties = "efron"
      )

      purity_formula <- as.formula(
        paste0(
          "Surv(OS_days, OS_event) ~ ",
          "se_z + age10 + stage_group + histology_group + ",
          measure_z_column
        )
      )

      model_with_purity <- coxph(
        purity_formula,
        data = analysis_data,
        ties = "efron"
      )

      bind_rows(
        extract_cox_term(
          model_without_purity,
          "se_z",
          "Same-sample model without purity",
          measure_name
        ),
        extract_cox_term(
          model_with_purity,
          "se_z",
          "Purity-adjusted model",
          measure_name
        )
      )
    }
  )
) %>%
  group_by(
    purity_measure
  ) %>%
  mutate(
    beta_without_purity =
      beta[
        model ==
          "Same-sample model without purity"
      ][1],
    beta_with_purity =
      beta[
        model ==
          "Purity-adjusted model"
      ][1],
    absolute_beta_attenuation_percentage =
      100 *
      (
        abs(
          beta_without_purity
        ) -
        abs(
          beta_with_purity
        )
      ) /
      abs(
        beta_without_purity
      )
  ) %>%
  ungroup() %>%
  mutate(
    SE8_p_BH_across_adjusted_purity_models =
      if_else(
        model ==
          "Purity-adjusted model",
        p.adjust(
          p_value[
            model ==
              "Purity-adjusted model"
          ],
          method = "BH"
        )[
          match(
            purity_measure,
            purity_measure[
              model ==
                "Purity-adjusted model"
            ]
          )
        ],
        NA_real_
      )
  )

write_csv(
  purity_survival_sensitivity,
  "results/tables/TCGA_CESC_SE8_purity_sensitivity_survival_models.csv"
)

print(
  purity_survival_sensitivity,
  n = Inf,
  width = Inf
)

cat("[7/10] Multi-purity survival sensitivity analysis completed.\n")

# =============================================================================
# 9. Histology association before and after CPE adjustment
# =============================================================================
histology_CPE_data <- merged_data %>%
  filter(
    is.finite(
      SE8_logit
    ),
    is.finite(
      age10
    ),
    !is.na(
      stage_group
    ),
    !is.na(
      histology_group
    ),
    is.finite(
      CPE_z
    )
  )

histology_model_base_same_sample <- lm(
  SE8_logit ~
    histology_group +
    age10 +
    stage_group,
  data = histology_CPE_data
)

histology_model_CPE <- lm(
  SE8_logit ~
    histology_group +
    age10 +
    stage_group +
    CPE_z,
  data = histology_CPE_data
)

histology_CPE_results <- bind_rows(
  extract_lm_term(
    histology_model_base_same_sample,
    "histology_groupSquamous",
    "Same-sample histology model without purity",
    "None"
  ),
  extract_lm_term(
    histology_model_CPE,
    "histology_groupSquamous",
    "CPE-adjusted histology model",
    "CPE"
  ),
  extract_lm_term(
    histology_model_CPE,
    "CPE_z",
    "CPE-adjusted histology model",
    "CPE"
  )
)

histology_beta_before <- histology_CPE_results %>%
  filter(
    model ==
      "Same-sample histology model without purity",
    term ==
      "histology_groupSquamous"
  ) %>%
  pull(
    estimate
  )

histology_beta_after <- histology_CPE_results %>%
  filter(
    model ==
      "CPE-adjusted histology model",
    term ==
      "histology_groupSquamous"
  ) %>%
  pull(
    estimate
  )

histology_effect_attenuation <- tibble(
  comparison =
    "Squamous histology coefficient before versus after CPE adjustment",
  coefficient_before =
    histology_beta_before,
  coefficient_after =
    histology_beta_after,
  absolute_coefficient_attenuation_percentage =
    100 *
    (
      abs(
        histology_beta_before
      ) -
      abs(
        histology_beta_after
      )
    ) /
    abs(
      histology_beta_before
    ),
  sign_preserved =
    sign(
      histology_beta_before
    ) ==
    sign(
      histology_beta_after
    )
)

histology_CPE_vif <- calculate_vif(
  histology_model_CPE
)

write_csv(
  histology_CPE_results,
  "results/tables/TCGA_CESC_SE8_CPE_histology_models.csv"
)

write_csv(
  histology_effect_attenuation,
  "results/tables/TCGA_CESC_SE8_CPE_histology_effect_attenuation.csv"
)

write_csv(
  histology_CPE_vif,
  "results/tables/TCGA_CESC_SE8_CPE_histology_VIF.csv"
)

print(
  histology_CPE_results,
  n = Inf,
  width = Inf
)

print(
  histology_effect_attenuation,
  n = Inf,
  width = Inf
)

cat("[8/10] CPE-adjusted histology association completed.\n")

# =============================================================================
# 10. CPE-adjusted time-varying SE8 survival model
# =============================================================================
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

survival_model_CPE_time_varying <- coxph(
  Surv(
    OS_days,
    OS_event
  ) ~
    se_z +
    age10 +
    stage_group +
    histology_group +
    CPE_z +
    tt(se_z),
  data = survival_CPE_data,
  ties = "efron",
  tt = time_transform,
  x = TRUE,
  y = TRUE
)

coefficient_names <- names(
  coef(
    survival_model_CPE_time_varying
  )
)

se_term_index <- which(
  coefficient_names == "se_z"
)

time_term_index <- grep(
  "tt\\(se_z\\)",
  coefficient_names
)

if (
  length(
    se_term_index
  ) != 1 ||
    length(
      time_term_index
    ) != 1
) {
  stop(
    paste0(
      "Could not identify se_z and tt(se_z) coefficients in the CPE-adjusted time-varying model.\n",
      "Coefficient names:\n",
      paste(
        coefficient_names,
        collapse = ", "
      )
    )
  )
}

time_varying_beta <- coef(
  survival_model_CPE_time_varying
)

time_varying_variance <- vcov(
  survival_model_CPE_time_varying
)

beta_SE8 <- unname(
  time_varying_beta[
    se_term_index
  ]
)

beta_time <- unname(
  time_varying_beta[
    time_term_index
  ]
)

variance_SE8 <- time_varying_variance[
  se_term_index,
  se_term_index
]

variance_time <- time_varying_variance[
  time_term_index,
  time_term_index
]

covariance_SE8_time <- time_varying_variance[
  se_term_index,
  time_term_index
]

time_interaction_SE <- sqrt(
  variance_time
)

time_interaction_p <- 2 *
  pnorm(
    -abs(
      beta_time /
        time_interaction_SE
    )
  )

report_times_years <- c(
  1,
  3,
  5
)

CPE_time_specific_HR <- tibble(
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
      beta_SE8 +
      beta_time *
      log_time_relative_to_1_year,
    variance_log_HR =
      variance_SE8 +
      log_time_relative_to_1_year^2 *
      variance_time +
      2 *
      log_time_relative_to_1_year *
      covariance_SE8_time,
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
    p_value =
      2 *
      pnorm(
        -abs(
          log_HR /
            SE_log_HR
        )
      ),
    n_at_risk =
      vapply(
        time_days,
        function(current_time) {
          sum(
            survival_CPE_data$OS_days >=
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
            survival_CPE_data$OS_event == 1L &
              survival_CPE_data$OS_days <=
              current_time
          )
        },
        integer(1)
      ),
    time_interaction_beta =
      beta_time,
    time_interaction_SE =
      time_interaction_SE,
    time_interaction_p =
      time_interaction_p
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
    time_interaction_p
  )

CPE_time_model_comparison <- tibble(
  PH_log_likelihood =
    as.numeric(
      logLik(
        survival_model_CPE
      )
    ),
  time_varying_log_likelihood =
    as.numeric(
      logLik(
        survival_model_CPE_time_varying
      )
    )
) %>%
  mutate(
    LRT_statistic =
      2 *
      (
        time_varying_log_likelihood -
          PH_log_likelihood
      ),
    LRT_df = 1,
    LRT_p =
      pchisq(
        LRT_statistic,
        df = LRT_df,
        lower.tail = FALSE
      ),
    AIC_PH =
      AIC(
        survival_model_CPE
      ),
    AIC_time_varying =
      AIC(
        survival_model_CPE_time_varying
      ),
    delta_AIC_PH_minus_time_varying =
      AIC_PH -
      AIC_time_varying
  )

write_csv(
  CPE_time_specific_HR,
  "results/tables/TCGA_CESC_SE8_CPE_time_specific_HR.csv"
)

write_csv(
  CPE_time_model_comparison,
  "results/tables/TCGA_CESC_SE8_CPE_PH_vs_time_varying_comparison.csv"
)

print(
  CPE_time_specific_HR,
  n = Inf,
  width = Inf
)

print(
  CPE_time_model_comparison,
  n = Inf,
  width = Inf
)

# =============================================================================
# 11. Optional purity-adjusted molecular-subtype analysis
# =============================================================================
subtype_candidates <- c(
  "molecular_subtype",
  "molecular_subtype_group",
  "subtype_group",
  "TCGA_subtype"
)

subtype_column <- pick_first_column(
  merged_data,
  subtype_candidates,
  required = FALSE
)

external_subtype_candidates <- c(
  "data/processed/TCGA_CESC_molecular_subtype_patient_level.csv",
  "data/processed/CESC_molecular_subtype_patient_level.csv"
)

external_subtype_file <- external_subtype_candidates[
  file.exists(
    external_subtype_candidates
  )
][1]

if (
  is.na(
    subtype_column
  ) &&
    !is.na(
      external_subtype_file
    )
) {
  subtype_external <- read_csv(
    external_subtype_file,
    show_col_types = FALSE
  )

  subtype_patient_column <- pick_first_column(
    subtype_external,
    c(
      "patient_id",
      "Patient_ID",
      "patient"
    )
  )

  subtype_value_column <- pick_first_column(
    subtype_external,
    subtype_candidates
  )

  subtype_external <- subtype_external %>%
    transmute(
      patient_id =
        normalise_patient_id(
          .data[[subtype_patient_column]]
        ),
      molecular_subtype =
        as.character(
          .data[[subtype_value_column]]
        )
    ) %>%
    distinct(
      patient_id,
      .keep_all = TRUE
    )

  merged_data <- merged_data %>%
    left_join(
      subtype_external,
      by = "patient_id"
    )

  subtype_column <- "molecular_subtype"
}

if (!is.na(subtype_column)) {
  subtype_values <- as.character(
    merged_data[[subtype_column]]
  )

  subtype_reference_candidates <- unique(
    subtype_values[
      !is.na(
        subtype_values
      ) &
        str_detect(
          str_to_lower(
            subtype_values
          ),
          "adeno"
        )
    ]
  )

  if (length(subtype_reference_candidates) == 0) {
    subtype_reference <- sort(
      unique(
        subtype_values[
          !is.na(
            subtype_values
          )
        ]
      )
    )[1]
  } else {
    subtype_reference <-
      subtype_reference_candidates[
        1
      ]
  }

  subtype_data <- merged_data %>%
    mutate(
      molecular_subtype_final =
        relevel(
          factor(
            as.character(
              .data[[subtype_column]]
            )
          ),
          ref =
            subtype_reference
        )
    ) %>%
    filter(
      is.finite(
        SE8_logit
      ),
      is.finite(
        age10
      ),
      !is.na(
        stage_group
      ),
      !is.na(
        molecular_subtype_final
      ),
      is.finite(
        CPE_z
      )
    )

  subtype_model_base <- lm(
    SE8_logit ~
      molecular_subtype_final +
      age10 +
      stage_group,
    data = subtype_data
  )

  subtype_model_CPE <- lm(
    SE8_logit ~
      molecular_subtype_final +
      age10 +
      stage_group +
      CPE_z,
    data = subtype_data
  )

  subtype_terms <- grep(
    "^molecular_subtype_final",
    rownames(
      summary(
        subtype_model_CPE
      )$coefficients
    ),
    value = TRUE
  )

  subtype_results <- bind_rows(
    lapply(
      subtype_terms,
      function(term_name) {
        bind_rows(
          extract_lm_term(
            subtype_model_base,
            term_name,
            "Same-sample subtype model without purity",
            "None"
          ),
          extract_lm_term(
            subtype_model_CPE,
            term_name,
            "CPE-adjusted subtype model",
            "CPE"
          )
        )
      }
    )
  ) %>%
    group_by(
      term
    ) %>%
    mutate(
      coefficient_without_CPE =
        estimate[
          model ==
            "Same-sample subtype model without purity"
        ][1],
      coefficient_with_CPE =
        estimate[
          model ==
            "CPE-adjusted subtype model"
        ][1],
      absolute_coefficient_attenuation_percentage =
        100 *
        (
          abs(
            coefficient_without_CPE
          ) -
          abs(
            coefficient_with_CPE
          )
        ) /
        abs(
          coefficient_without_CPE
        )
    ) %>%
    ungroup()

  write_csv(
    subtype_results,
    "results/tables/TCGA_CESC_SE8_CPE_molecular_subtype_models.csv"
  )

  writeLines(
    c(
      "Purity-adjusted molecular-subtype analysis completed.",
      paste0(
        "Subtype source column: ",
        subtype_column
      ),
      paste0(
        "Reference subtype: ",
        subtype_reference
      ),
      paste0(
        "Complete-case patients: ",
        nrow(
          subtype_data
        )
      )
    ),
    "results/tables/TCGA_CESC_purity_adjusted_subtype_status.txt"
  )

  print(
    subtype_results,
    n = Inf,
    width = Inf
  )
} else {
  writeLines(
    c(
      "Purity-adjusted molecular-subtype analysis was not run.",
      "Reason: no patient-level molecular-subtype column or external subtype file was found.",
      "To enable it, create:",
      "data/processed/TCGA_CESC_molecular_subtype_patient_level.csv",
      "with columns:",
      "patient_id,molecular_subtype"
    ),
    "results/tables/TCGA_CESC_purity_adjusted_subtype_status.txt"
  )

  message(
    paste0(
      "Molecular-subtype analysis skipped. Create ",
      "data/processed/TCGA_CESC_molecular_subtype_patient_level.csv ",
      "with patient_id and molecular_subtype to enable it."
    )
  )
}

cat("[9/10] CPE-adjusted time-varying and optional subtype analyses completed.\n")

# =============================================================================
# 12. Figures and final output audit
# =============================================================================
CPE_scatter_data <- merged_data %>%
  filter(
    is.finite(
      SE8
    ),
    is.finite(
      CPE_purity
    )
  )

CPE_scatter_plot <- ggplot(
  CPE_scatter_data,
  aes(
    x = CPE_purity,
    y = SE8
  )
) +
  geom_point(
    alpha = 0.55
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE
  ) +
  labs(
    title =
      "SE8 abundance and consensus tumour purity in TCGA-CESC",
    subtitle =
      "CPE is the primary external tumour-purity estimate",
    x =
      "Consensus purity estimate (CPE)",
    y =
      "SE8 abundance"
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    panel.grid.minor =
      element_blank()
  )

ggsave(
  "results/figures/TCGA_CESC_SE8_vs_CPE_purity.png",
  plot = CPE_scatter_plot,
  width = 7,
  height = 5.5,
  dpi = 300
)

ggsave(
  "results/figures/TCGA_CESC_SE8_vs_CPE_purity.pdf",
  plot = CPE_scatter_plot,
  width = 7,
  height = 5.5
)

forest_data <- purity_survival_sensitivity %>%
  filter(
    model ==
      "Purity-adjusted model",
    is.finite(
      HR
    )
  ) %>%
  mutate(
    purity_measure =
      factor(
        purity_measure,
        levels = rev(
          purity_measure_specification$purity_measure
        )
      )
  )

purity_forest_plot <- ggplot(
  forest_data,
  aes(
    x = HR,
    y = purity_measure
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = 2
  ) +
  geom_errorbarh(
    aes(
      xmin = CI_lower_95,
      xmax = CI_upper_95
    ),
    height = 0.15
  ) +
  geom_point(
    size = 2.6
  ) +
  scale_x_log10() +
  labs(
    title =
      "SE8 survival association after adjustment for tumour purity",
    subtitle =
      "HR per 1-SD increase in SE8; each row uses the matched cohort for that purity measure",
    x =
      "Adjusted hazard ratio (log scale)",
    y =
      "Purity measure"
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    panel.grid.minor =
      element_blank()
  )

ggsave(
  "results/figures/TCGA_CESC_SE8_purity_adjusted_survival_forest.png",
  plot = purity_forest_plot,
  width = 8,
  height = 5.5,
  dpi = 300
)

ggsave(
  "results/figures/TCGA_CESC_SE8_purity_adjusted_survival_forest.pdf",
  plot = purity_forest_plot,
  width = 8,
  height = 5.5
)

output_files <- c(
  "results/tables/TCGA_CESC_purity_availability_and_distribution.csv",
  "results/tables/TCGA_CESC_purity_matching_audit.csv",
  "results/tables/TCGA_CESC_SE8_clinical_purity_merged_patient_level.csv",
  "results/tables/TCGA_CESC_SE8_purity_correlations.csv",
  "results/tables/TCGA_CESC_CPE_by_histology_summary.csv",
  "results/tables/TCGA_CESC_CPE_by_histology_adjusted_model.csv",
  "results/tables/TCGA_CESC_SE8_CPE_survival_models.csv",
  "results/tables/TCGA_CESC_SE8_CPE_survival_effect_attenuation.csv",
  "results/tables/TCGA_CESC_SE8_CPE_survival_model_comparison.csv",
  "results/tables/TCGA_CESC_SE8_CPE_survival_PH_test.csv",
  "results/tables/TCGA_CESC_SE8_CPE_survival_VIF.csv",
  "results/tables/TCGA_CESC_SE8_purity_sensitivity_survival_models.csv",
  "results/tables/TCGA_CESC_SE8_CPE_histology_models.csv",
  "results/tables/TCGA_CESC_SE8_CPE_histology_effect_attenuation.csv",
  "results/tables/TCGA_CESC_SE8_CPE_histology_VIF.csv",
  "results/tables/TCGA_CESC_SE8_CPE_time_specific_HR.csv",
  "results/tables/TCGA_CESC_SE8_CPE_PH_vs_time_varying_comparison.csv",
  "results/tables/TCGA_CESC_purity_adjusted_subtype_status.txt",
  "results/figures/TCGA_CESC_SE8_vs_CPE_purity.png",
  "results/figures/TCGA_CESC_SE8_vs_CPE_purity.pdf",
  "results/figures/TCGA_CESC_SE8_purity_adjusted_survival_forest.png",
  "results/figures/TCGA_CESC_SE8_purity_adjusted_survival_forest.pdf"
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
  output_check,
  n = Inf,
  width = Inf
)

if (!all(output_check$exists)) {
  stop(
    "One or more required purity-adjustment outputs were not generated."
  )
}

cat(
  paste0(
    "\n[10/10] TCGA-CESC purity-adjusted SE8 analysis completed successfully.\n",
    "Interpret CPE adjustment as a mechanistic sensitivity analysis: ",
    "purity may be a confounder, mediator or component of the SE8 biological signal.\n",
    "Do not automatically describe a changed SE8 coefficient as proof of confounding.\n"
  )
)
