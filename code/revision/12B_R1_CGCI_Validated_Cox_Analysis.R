# CESC SE8 analysis; run in a separate local project.
# Run only in an isolated project copy, never in an original analysis project.
local({
  p <- Sys.getenv('CESC_PROJECT_ROOT', unset='')
  if (!identical(Sys.getenv('CESC_REPO_EXECUTION_APPROVED', unset=''),
                 'YES_ISOLATED_REPRODUCTION') || !nzchar(p) || !dir.exists(p))
    stop('Execution blocked: prepare and approve an isolated reproduction root.')
  p <- normalizePath(p, winslash='/', mustWork=TRUE)
  mark <- file.path(p, '.CESC_REPRODUCTION_ROOT')
  if (!file.exists(mark) || !identical(readLines(mark, warn=FALSE),
                 'CESC ISOLATED REPRODUCTION ONLY'))
    stop('Missing isolated-root marker. Never create it in the original project.')
  if (!dir.exists(file.path(p,'R1_Revision')))
    stop('Isolated root must contain R1_Revision.')
  cg <- Sys.getenv('CGCI_LEGACY_ROOT', unset='')
  if (nzchar(cg)) {
    cg <- normalizePath(cg, winslash='/', mustWork=TRUE)
    if (!startsWith(tolower(cg),paste0(tolower(p),'/'))) 
      stop('CGCI_LEGACY_ROOT must be a directory inside the isolated root.')
  }
})

# ============================================================
# 12B_R1_CGCI_Validated_Cox_Analysis.R
# ============================================================

library(survival)

out <- paste0(
  paste0(file.path(Sys.getenv("CESC_PROJECT_ROOT", unset = ""), "R1_Revision"), "/"),
  "04_Results/11_CGCI_Survival"
)

d <- read.csv(
  file.path(out, "03_CGCI_Validated_OS_Cohort.csv")
)

stopifnot(
  nrow(d) == 112,
  sum(d$OS_event) == 71,
  !anyDuplicated(d$patient_id)
)

# 1. Clinical covariate coding

d$stage_group <- ifelse(
  grepl("^Stage (III|IV)", d$stage),
  "III-IV",
  ifelse(
    grepl("^Stage (I|II)", d$stage),
    "I-II",
    NA
  )
)

d$stage_group <- factor(
  d$stage_group,
  levels = c("I-II", "III-IV")
)

d$histology_group <- ifelse(
  d$histology == "Squamous",
  "Squamous",
  "Non-squamous"
)

d$histology_group <- factor(
  d$histology_group,
  levels = c("Squamous", "Non-squamous")
)

d$HIV_group <- factor(
  d$HIV,
  levels = c("Negative", "Positive")
)

# 2. Model function

run_cox <- function(data, se, covariates, label) {
  
  data$SE_z <- as.numeric(scale(data[[se]]))
  
  formula <- reformulate(
    c("SE_z", covariates),
    response = "Surv(OS_days, OS_event)"
  )
  
  fit <- coxph(
    formula,
    data = data,
    ties = "efron",
    x = TRUE,
    na.action = na.fail
  )
  
  sm <- summary(fit)
  ci <- exp(confint(fit))["SE_z", ]
  
  ph <- cox.zph(fit)
  
  data.frame(
    Model = label,
    SE = se,
    N = fit$n,
    Events = fit$nevent,
    Beta = unname(coef(fit)["SE_z"]),
    HR = unname(exp(coef(fit)["SE_z"])),
    CI_lower = unname(ci[1]),
    CI_upper = unname(ci[2]),
    P = sm$coefficients["SE_z", "Pr(>|z|)"],
    C_index = unname(sm$concordance[1]),
    AIC = AIC(fit),
    PH_SE8 = ph$table["SE_z", "p"],
    PH_global = ph$table["GLOBAL", "p"]
  )
}

# 3. Nine SE univariate Cox models

univ <- do.call(
  rbind,
  lapply(paste0("SE", 1:9), function(s) {
    run_cox(d, s, character(0), "Univariate")
  })
)

univ$FDR <- p.adjust(univ$P, method = "BH")

write.csv(
  univ,
  file.path(out, "04_CGCI_Nine_SE_Univariate_Cox.csv"),
  row.names = FALSE
)

cat("\n===== NINE SE UNIVARIATE COX =====\n")
print(univ)

# 4. HIV-only matched analysis

hiv_data <- d[
  complete.cases(d[, c("SE8", "HIV_group")]),
]

hiv_results <- rbind(
  run_cox(
    hiv_data, "SE8",
    character(0),
    "Unadjusted_HIV_matched"
  ),
  run_cox(
    hiv_data, "SE8",
    "HIV_group",
    "HIV_adjusted"
  )
)

write.csv(
  hiv_results,
  file.path(out, "05_CGCI_HIV_Matched_Cox.csv"),
  row.names = FALSE
)

# 5. Identical complete-case cohort

vars <- c(
  "SE8", "age", "stage_group",
  "histology_group", "HIV_group"
)

cc <- d[complete.cases(d[, vars]), ]

stopifnot(
  nrow(cc) == 109,
  sum(cc$OS_event) == 69
)

clinical_cov <- c(
  "age",
  "stage_group",
  "histology_group"
)

nested <- rbind(
  run_cox(
    cc, "SE8",
    character(0),
    "Unadjusted"
  ),
  run_cox(
    cc, "SE8",
    clinical_cov,
    "Clinical_adjusted"
  ),
  run_cox(
    cc, "SE8",
    c(clinical_cov, "HIV_group"),
    "Clinical_HIV_adjusted"
  )
)

nested$Attenuation_pct <- 100 * (
  abs(nested$Beta[1]) - abs(nested$Beta)
) / abs(nested$Beta[1])

write.csv(
  nested,
  file.path(out, "06_CGCI_Nested_Cox_Models.csv"),
  row.names = FALSE
)

cat("\n===== CGCI NESTED COX MODELS =====\n")
print(nested)

# 6. Squamous-only sensitivity

scc <- d[d$histology_group %in% "Squamous", ]

scc_result <- run_cox(
  scc, "SE8",
  character(0),
  "Squamous_only"
)

write.csv(
  scc_result,
  file.path(out, "07_CGCI_Squamous_Sensitivity.csv"),
  row.names = FALSE
)

# 7. Legacy death-time assumption sensitivity

all_audit <- read.csv(
  file.path(out, "01_CGCI_118_Patient_OS_Audit.csv")
)

legacy_case <- all_audit[
  !is.na(all_audit$Inclusion) & all_audit$Inclusion == "Missing valid death time" &
    is.na(all_audit$OS_days) &
    !is.na(all_audit$Old_OS_days) & all_audit$Old_OS_days == 418 &
    !is.na(all_audit$Old_OS_event) & all_audit$Old_OS_event == 1,
]

se_file <- paste0(
  paste0(file.path(Sys.getenv("CESC_PROJECT_ROOT", unset = ""), "R1_Revision"), "/"),
  "02_Data/Uniform_SE_Deconvolution/",
  "CGCI_SE_recomputed_from_TPM.csv"
)

se <- read.csv(se_file)

stopifnot(
  nrow(legacy_case) == 1,
  is.na(legacy_case$OS_days),
  legacy_case$Old_OS_days == 418,
  legacy_case$Old_OS_event == 1
)

legacy_data <- rbind(
  d[, c("patient_id", "OS_days", "OS_event", "SE8")],
  data.frame(
    patient_id = legacy_case$patient_id,
    OS_days = 418,
    OS_event = 1,
    SE8 = se$SE8[
      se$patient_id == legacy_case$patient_id
    ]
  )
)

legacy_result <- run_cox(
  legacy_data,
  "SE8",
  character(0),
  "Legacy_death_time_assumption"
)

write.csv(
  legacy_result,
  file.path(out, "08_CGCI_Legacy_OS_Sensitivity.csv"),
  row.names = FALSE
)

# 8. Reverse Kaplan-Meier follow-up

reverse_km <- survfit(
  Surv(OS_days, 1 - OS_event) ~ 1,
  data = d
)

median_days <- unname(
  summary(reverse_km)$table["median"]
)

cat("\n===== MEDIAN FOLLOW-UP =====\n")
cat("Days:", median_days, "\n")
cat("Months:", median_days / 30.4375, "\n")

write.csv(
  data.frame(
    N = nrow(d),
    Deaths = sum(d$OS_event),
    Censored = sum(d$OS_event == 0),
    Median_followup_days = median_days,
    Median_followup_months = median_days / 30.4375
  ),
  file.path(out, "09_CGCI_Cohort_Summary.csv"),
  row.names = FALSE
)

cat("\n===== CGCI SQUAMOUS SENSITIVITY =====\n")
print(scc_result)

cat("\n===== CGCI LEGACY OS SENSITIVITY =====\n")
print(legacy_result)

writeLines(
  capture.output(sessionInfo()),
  file.path(out, "R_SessionInfo.txt")
)

cat("\n===== CGCI COX ANALYSIS COMPLETED =====\n")

# END OF SCRIPT
