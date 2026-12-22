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
# 10_R1_Compare_Original_and_Recomputed_SE8.R
#
# Reviewer 1 - Major Comment 5
# Correlation, Bland-Altman and survival sensitivity
# ============================================================

options(stringsAsFactors = FALSE)

library(survival)
library(ggplot2)

# ------------------------------------------------------------
# 1. Define paths
# ------------------------------------------------------------

project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")

revision_dir <- file.path(
  project_dir,
  "R1_Revision"
)

out_dir <- file.path(
  revision_dir,
  "04_Results",
  "10_SE_Deconvolution_Agreement"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

original_file <- file.path(
  project_dir,
  "data",
  "processed",
  "CESC_SE_original_S13.csv"
)

clinical_file <- file.path(
  project_dir,
  "data",
  "processed",
  "CESC_SE_clinical_merged_patient_level.csv"
)

recomputed_file <- file.path(
  revision_dir,
  "02_Data",
  "Uniform_SE_Deconvolution",
  "TCGA_CESC_SE_recomputed_from_TPM.csv"
)

if (!file.exists(original_file)) {
  
  cat("\nSelect CESC_SE_original_S13.csv\n")
  
  original_file <- file.choose()
}

if (!file.exists(clinical_file)) {
  
  cat(
    "\nSelect original TCGA clinical merged file\n"
  )
  
  clinical_file <- file.choose()
}

stopifnot(
  file.exists(original_file),
  file.exists(clinical_file),
  file.exists(recomputed_file)
)

# ------------------------------------------------------------
# 2. Read input data
# ------------------------------------------------------------

original <- read.csv(
  original_file,
  check.names = FALSE
)

recomputed <- read.csv(
  recomputed_file,
  check.names = FALSE
)

clinical <- read.csv(
  clinical_file,
  check.names = FALSE
)

components <- c(
  "NonSE",
  paste0("SE", 1:9)
)

normalize_id <- function(x) {
  
  toupper(
    trimws(
      gsub(".", "-", x, fixed = TRUE)
    )
  )
}

cat("\n===== ORIGINAL DATA =====\n")

print(dim(original))

cat("\n===== RECOMPUTED DATA =====\n")

print(dim(recomputed))

cat("\n===== CLINICAL DATA =====\n")

print(dim(clinical))

# ------------------------------------------------------------
# 3. Retain primary tumor samples only
# ------------------------------------------------------------

original$Sample_clean <- normalize_id(
  original$Sample
)

recomputed$Sample_clean <- normalize_id(
  recomputed$Sample
)

original$sample_type <- substr(
  original$Sample_clean,
  14,
  15
)

recomputed$sample_type <- substr(
  recomputed$Sample_clean,
  14,
  15
)

cat("\n===== ORIGINAL SAMPLE TYPES =====\n")

print(table(original$sample_type))

original <- original[
  original$sample_type %in% "01",
  ,
  drop = FALSE
]

recomputed <- recomputed[
  recomputed$sample_type %in% "01",
  ,
  drop = FALSE
]

original$patient_id <- substr(
  original$Sample_clean,
  1,
  12
)

recomputed$patient_id <- substr(
  recomputed$Sample_clean,
  1,
  12
)

clinical$patient_id <- normalize_id(
  clinical$patient_id
)

stopifnot(
  nrow(original) == 305,
  nrow(recomputed) == 304,
  !anyDuplicated(original$patient_id),
  !anyDuplicated(recomputed$patient_id),
  !anyDuplicated(clinical$patient_id)
)

# ------------------------------------------------------------
# 4. Match original and recomputed SE abundance
# ------------------------------------------------------------

original_sub <- original[
  ,
  c("patient_id", components)
]

recomputed_sub <- recomputed[
  ,
  c("patient_id", components)
]

names(original_sub)[-1] <- paste0(
  components,
  "_original"
)

names(recomputed_sub)[-1] <- paste0(
  components,
  "_recomputed"
)

paired <- merge(
  original_sub,
  recomputed_sub,
  by = "patient_id",
  all = FALSE
)

stopifnot(
  nrow(paired) == 304
)

cat("\n===== MATCHED PATIENTS =====\n")

cat(
  "Original primary tumors:",
  nrow(original_sub),
  "\n"
)

cat(
  "Recomputed primary tumors:",
  nrow(recomputed_sub),
  "\n"
)

cat(
  "Paired patients:",
  nrow(paired),
  "\n"
)

cat("\nOriginal patients without recomputed data:\n")

print(
  setdiff(
    original_sub$patient_id,
    recomputed_sub$patient_id
  )
)

write.csv(
  paired,
  file.path(
    out_dir,
    "01_Paired_SE_Abundance.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Correlation and Bland-Altman analysis
# ------------------------------------------------------------

agreement_results <- lapply(
  components,
  function(se) {
    
    x <- paired[[
      paste0(se, "_original")
    ]]
    
    y <- paired[[
      paste0(se, "_recomputed")
    ]]
    
    stopifnot(
      all(is.finite(x)),
      all(is.finite(y))
    )
    
    spearman <- cor.test(
      x,
      y,
      method = "spearman",
      exact = FALSE
    )
    
    pearson <- cor.test(
      x,
      y,
      method = "pearson"
    )
    
    difference <- y - x
    
    bias <- mean(difference)
    
    sd_diff <- sd(difference)
    
    data.frame(
      
      SE = se,
      
      N = length(x),
      
      Spearman_rho = unname(
        spearman$estimate
      ),
      
      Spearman_P = spearman$p.value,
      
      Pearson_r = unname(
        pearson$estimate
      ),
      
      Pearson_P = pearson$p.value,
      
      Mean_original = mean(x),
      
      Mean_recomputed = mean(y),
      
      Mean_difference = bias,
      
      SD_difference = sd_diff,
      
      Lower_LoA = bias - 1.96 * sd_diff,
      
      Upper_LoA = bias + 1.96 * sd_diff,
      
      MAE = mean(abs(difference)),
      
      RMSE = sqrt(
        mean(difference^2)
      )
    )
  }
)

agreement_results <- do.call(
  rbind,
  agreement_results
)

agreement_results$Spearman_FDR <- p.adjust(
  agreement_results$Spearman_P,
  method = "BH"
)

cat("\n===== SE AGREEMENT RESULTS =====\n")

print(
  agreement_results[
    ,
    c(
      "SE",
      "N",
      "Spearman_rho",
      "Pearson_r",
      "Mean_difference",
      "Lower_LoA",
      "Upper_LoA"
    )
  ]
)

write.csv(
  agreement_results,
  file.path(
    out_dir,
    "02_SE_Agreement_Statistics.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. SE8 correlation plot
# ------------------------------------------------------------

plot_data <- data.frame(
  
  Original = paired$SE8_original * 100,
  
  Recomputed = paired$SE8_recomputed * 100
)

plot_data$Average <- rowMeans(
  plot_data[, c("Original", "Recomputed")]
)

plot_data$Difference <-
  plot_data$Recomputed -
  plot_data$Original

se8_stat <- agreement_results[
  agreement_results$SE == "SE8",
  ,
  drop = FALSE
]

plot_limit <- max(
  plot_data$Original,
  plot_data$Recomputed
)

plot_label <- paste0(
  "n = ", nrow(plot_data),
  "\nSpearman rho = ",
  sprintf("%.3f", se8_stat$Spearman_rho),
  "\nPearson r = ",
  sprintf("%.3f", se8_stat$Pearson_r)
)

p1 <- ggplot(
  plot_data,
  aes(
    x = Original,
    y = Recomputed
  )
) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "grey40",
    linewidth = 0.6
  ) +
  
  geom_point(
    color = "#276C83",
    size = 1.7,
    alpha = 0.7
  ) +
  
  annotate(
    "text",
    x = 0,
    y = plot_limit,
    label = plot_label,
    hjust = 0,
    vjust = 1,
    size = 3.5
  ) +
  
  coord_equal(
    xlim = c(0, plot_limit),
    ylim = c(0, plot_limit)
  ) +
  
  labs(
    x = "Published SE8 abundance (%)",
    y = "Recomputed SE8 abundance (%)"
  ) +
  
  theme_classic(base_size = 12)

ggsave(
  file.path(
    out_dir,
    "Figure_SE8_Original_vs_Recomputed.pdf"
  ),
  p1,
  width = 5,
  height = 5
)

ggsave(
  file.path(
    out_dir,
    "Figure_SE8_Original_vs_Recomputed.tiff"
  ),
  p1,
  width = 5,
  height = 5,
  dpi = 600,
  compression = "lzw"
)

# ------------------------------------------------------------
# 7. SE8 Bland-Altman plot
# ------------------------------------------------------------

bias <- mean(plot_data$Difference)

upper <- bias +
  1.96 * sd(plot_data$Difference)

lower <- bias -
  1.96 * sd(plot_data$Difference)

p2 <- ggplot(
  plot_data,
  aes(
    x = Average,
    y = Difference
  )
) +
  
  geom_point(
    color = "#276C83",
    size = 1.7,
    alpha = 0.7
  ) +
  
  geom_hline(
    yintercept = 0,
    color = "grey70",
    linewidth = 0.5
  ) +
  
  geom_hline(
    yintercept = bias,
    color = "#B64F44",
    linewidth = 0.8
  ) +
  
  geom_hline(
    yintercept = c(lower, upper),
    linetype = "dashed",
    color = "grey30",
    linewidth = 0.6
  ) +
  
  labs(
    
    x = "Mean SE8 abundance (%)",
    
    y = paste0(
      "Recomputed minus published ",
      "(percentage points)"
    ),
    
    subtitle = sprintf(
      paste0(
        "Bias = %.3f; ",
        "95%% LoA: %.3f to %.3f"
      ),
      bias,
      lower,
      upper
    )
  ) +
  
  theme_classic(base_size = 12)

ggsave(
  file.path(
    out_dir,
    "Figure_SE8_Bland_Altman.pdf"
  ),
  p2,
  width = 6,
  height = 5
)

ggsave(
  file.path(
    out_dir,
    "Figure_SE8_Bland_Altman.tiff"
  ),
  p2,
  width = 6,
  height = 5,
  dpi = 600,
  compression = "lzw"
)

# ------------------------------------------------------------
# 8. Match original survival cohort
# ------------------------------------------------------------

clinical_cols <- c(
  "patient_id",
  "OS_months",
  "OS_event",
  "age",
  "stage_group",
  "histology_group"
)

stopifnot(
  all(
    clinical_cols %in%
      names(clinical)
  )
)

surv_data <- merge(
  paired,
  clinical[, clinical_cols],
  by = "patient_id",
  all = FALSE
)

surv_data <- surv_data[
  !is.na(surv_data$OS_months) &
    surv_data$OS_months > 0 &
    surv_data$OS_event %in% c(0, 1),
  ,
  drop = FALSE
]

stopifnot(
  nrow(surv_data) == 291,
  sum(surv_data$OS_event) == 72
)

# Verify that original S13 values match the old cohort

old_index <- match(
  surv_data$patient_id,
  clinical$patient_id
)

stopifnot(
  !anyNA(old_index),
  max(
    abs(
      surv_data$SE8_original -
        clinical$SE8[old_index]
    )
  ) < 1e-8
)

cat("\n===== PAIRED SURVIVAL COHORT =====\n")

cat(
  "Patients:",
  nrow(surv_data),
  "\n"
)

cat(
  "Events:",
  sum(surv_data$OS_event),
  "\n"
)

write.csv(
  surv_data,
  file.path(
    out_dir,
    "03_Paired_TCGA_Survival_Cohort.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 9. Cox regression across SE1-SE9
# ------------------------------------------------------------

fit_cox <- function(data, variable, source_name) {
  
  data$SE_z <- as.numeric(
    scale(data[[variable]])
  )
  
  fit <- coxph(
    Surv(OS_months, OS_event) ~ SE_z,
    data = data,
    ties = "efron",
    x = TRUE
  )
  
  s <- summary(fit)
  
  ci <- exp(confint(fit))[1, ]
  
  ph <- cox.zph(fit)
  
  data.frame(
    
    Source = source_name,
    
    SE = sub(
      "_(original|recomputed)$",
      "",
      variable
    ),
    
    N = fit$n,
    
    Events = fit$nevent,
    
    Beta = unname(coef(fit)[1]),
    
    HR = unname(
      exp(coef(fit)[1])
    ),
    
    CI_lower = unname(ci[1]),
    
    CI_upper = unname(ci[2]),
    
    P = s$coefficients[1, "Pr(>|z|)"],
    
    C_index = unname(
      s$concordance[1]
    ),
    
    AIC = AIC(fit),
    
    PH_P = ph$table["SE_z", "p"]
  )
}

cox_results <- do.call(
  rbind,
  lapply(
    c("original", "recomputed"),
    function(src) {
      
      do.call(
        rbind,
        lapply(
          paste0("SE", 1:9),
          function(se) {
            
            fit_cox(
              data = surv_data,
              variable = paste0(
                se,
                "_",
                src
              ),
              source_name = src
            )
          }
        )
      )
    }
  )
)

# BH correction separately within each
# nine-ecotype analysis family

cox_results$FDR <- ave(
  cox_results$P,
  cox_results$Source,
  FUN = function(x) {
    
    p.adjust(
      x,
      method = "BH"
    )
  }
)

write.csv(
  cox_results,
  file.path(
    out_dir,
    "04_Paired_SE_Cox_Results.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. Compare SE8 survival estimates
# ------------------------------------------------------------

se8_cox <- cox_results[
  cox_results$SE == "SE8",
  ,
  drop = FALSE
]

cat("\n===== SE8 SURVIVAL COMPARISON =====\n")

print(se8_cox)

write.csv(
  se8_cox,
  file.path(
    out_dir,
    "05_SE8_Cox_Comparison.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 11. SE8 forest plot
# ------------------------------------------------------------

se8_cox$Source_label <- factor(
  se8_cox$Source,
  levels = c(
    "recomputed",
    "original"
  ),
  labels = c(
    "Recomputed TPM",
    "Published S13"
  )
)

p3 <- ggplot(
  se8_cox,
  aes(
    x = HR,
    y = Source_label
  )
) +
  
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "grey50"
  ) +
  
  geom_segment(
    aes(
      x = CI_lower,
      xend = CI_upper,
      yend = Source_label
    ),
    linewidth = 0.8,
    color = "#276C83"
  ) +
  
  geom_point(
    size = 3,
    color = "#276C83"
  ) +
  
  scale_x_log10() +
  
  labs(
    x = "Hazard ratio per 1-SD increase in SE8",
    y = NULL,
    subtitle = "Paired TCGA cohort: n = 291; events = 72"
  ) +
  
  theme_classic(base_size = 12)

ggsave(
  file.path(
    out_dir,
    "Figure_SE8_Cox_Comparison.pdf"
  ),
  p3,
  width = 6,
  height = 3
)

ggsave(
  file.path(
    out_dir,
    "Figure_SE8_Cox_Comparison.tiff"
  ),
  p3,
  width = 6,
  height = 3,
  dpi = 600,
  compression = "lzw"
)

# ------------------------------------------------------------
# 12. Save reproducibility information
# ------------------------------------------------------------

writeLines(
  capture.output(sessionInfo()),
  file.path(
    out_dir,
    "R_SessionInfo.txt"
  )
)

cat("\n===== FINAL SE8 AGREEMENT =====\n")

print(se8_stat)

cat("\n===== FINAL SE8 COX RESULTS =====\n")

print(se8_cox)

cat("\n===== OUTPUT DIRECTORY =====\n")

print(out_dir)

print(list.files(out_dir))

cat(
  "\n===== SE AGREEMENT ANALYSIS COMPLETED =====\n"
)
