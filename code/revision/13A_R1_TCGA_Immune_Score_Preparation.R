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
# 13A_R1_TCGA_Immune_Score_Preparation.R
# ============================================================

library(data.table)
library(estimate)

root <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")
r1 <- file.path(root, "R1_Revision")

out <- file.path(
  r1,
  "04_Results",
  "12_Immune_Adjusted_Analysis"
)

dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 1. Input files

tpm_file <- file.path(
  r1,
  "02_Data",
  "Harmonized_TPM",
  "TCGA_CESC_TPM_harmonized.rds"
)

paired_file <- file.path(
  r1,
  "04_Results",
  "10_SE_Deconvolution_Agreement",
  "03_Paired_TCGA_Survival_Cohort.csv"
)

old_score_file <- file.path(
  root,
  "results",
  "tables",
  "TCGA_CESC_ESTIMATE_scores_patient_level.csv"
)

if (!file.exists(old_score_file)) {
  
  cat("\nSelect original patient-level ESTIMATE scores\n")
  
  old_score_file <- file.choose()
}

stopifnot(
  all(
    file.exists(
      c(tpm_file, paired_file, old_score_file)
    )
  )
)

# 2. Read data

tpm <- readRDS(tpm_file)

paired <- read.csv(
  paired_file,
  check.names = FALSE
)

old_scores <- read.csv(
  old_score_file,
  check.names = FALSE
)

stopifnot(
  is.matrix(tpm),
  is.numeric(tpm),
  ncol(tpm) == 304,
  all(is.finite(tpm)),
  all(tpm >= 0),
  !anyDuplicated(rownames(tpm)),
  nrow(paired) == 291,
  sum(paired$OS_event) == 72,
  all(
    c("patient_id", "ImmuneScore") %in%
      names(old_scores)
  )
)

# 3. Normalize patient IDs

normalize_id <- function(x) {
  
  toupper(
    trimws(
      gsub(".", "-", x, fixed = TRUE)
    )
  )
}

patient_ids <- substr(
  normalize_id(colnames(tpm)),
  1,
  12
)

stopifnot(
  !anyDuplicated(patient_ids),
  all(
    grepl(
      "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$",
      patient_ids
    )
  )
)

colnames(tpm) <- patient_ids

# 4. Check immune marker genes

marker_genes <- c(
  "CD8A",
  "GZMB",
  "GZMA",
  "PRF1"
)

cat("\n===== IMMUNE MARKER GENE CHECK =====\n")

gene_check <- data.frame(
  Gene = marker_genes,
  Present = marker_genes %in% rownames(tpm)
)

print(gene_check)

stopifnot(all(gene_check$Present))

# 5. Calculate TPM-based immune signatures

marker_scores <- data.frame(
  
  patient_id = patient_ids,
  
  CD8A_TPM = as.numeric(tpm["CD8A", ]),
  
  GZMB_TPM = as.numeric(tpm["GZMB", ]),
  
  GZMA_TPM = as.numeric(tpm["GZMA", ]),
  
  PRF1_TPM = as.numeric(tpm["PRF1", ]),
  
  CD8_GZMB = colMeans(
    log2(
      tpm[c("CD8A", "GZMB"), ] + 1
    )
  ),
  
  CYT = sqrt(
    (tpm["GZMA", ] + 0.01) *
      (tpm["PRF1", ] + 0.01)
  )
)

marker_scores$log2_CYT <- log2(
  marker_scores$CYT
)

# 6. Prepare ESTIMATE input

estimate_input <- file.path(
  out,
  "TCGA_TPM_ESTIMATE_Input.txt"
)

estimate_common <- file.path(
  out,
  "TCGA_TPM_ESTIMATE_Common_Genes.gct"
)

estimate_output <- file.path(
  out,
  "TCGA_TPM_ESTIMATE_Scores.gct"
)

expr_log <- log2(tpm + 1)

fwrite(
  as.data.table(
    expr_log,
    keep.rownames = "GeneSymbol"
  ),
  estimate_input,
  sep = "\t",
  quote = FALSE
)

cat("\n===== RUNNING ESTIMATE =====\n")

estimate::filterCommonGenes(
  input.f = estimate_input,
  output.f = estimate_common,
  id = "GeneSymbol"
)

estimate::estimateScore(
  input.ds = estimate_common,
  output.ds = estimate_output,
  platform = "illumina"
)

stopifnot(file.exists(estimate_output))

# 7. Read new ESTIMATE scores

score_raw <- read.delim(
  estimate_output,
  skip = 2,
  row.names = 1,
  check.names = FALSE
)

score_mat <- as.matrix(
  score_raw[, -1, drop = FALSE]
)

storage.mode(score_mat) <- "numeric"

score_names <- c(
  "StromalScore",
  "ImmuneScore",
  "ESTIMATEScore"
)

stopifnot(
  all(score_names %in% rownames(score_mat))
)

new_scores <- as.data.frame(
  t(score_mat[score_names, , drop = FALSE])
)

new_scores$patient_id <- normalize_id(
  rownames(new_scores)
)

rownames(new_scores) <- NULL

names(new_scores)[
  names(new_scores) %in% score_names
] <- paste0(score_names, "_TPM")

stopifnot(
  nrow(new_scores) == 304,
  !anyDuplicated(new_scores$patient_id),
  setequal(new_scores$patient_id, patient_ids),
  all(is.finite(new_scores$ImmuneScore_TPM))
)

# 8. Combine new immune scores

immune_tpm <- merge(
  marker_scores,
  new_scores,
  by = "patient_id"
)

write.csv(
  immune_tpm,
  file.path(out, "01_TCGA_Immune_Scores_From_TPM.csv"),
  row.names = FALSE
)

# 9. Prepare old ImmuneScore

old_scores$patient_id <- substr(
  normalize_id(old_scores$patient_id),
  1,
  12
)

stopifnot(
  !anyDuplicated(old_scores$patient_id)
)

old_immune <- data.frame(
  patient_id = old_scores$patient_id,
  ImmuneScore_original = old_scores$ImmuneScore
)

# 10. Match the original survival cohort

d <- merge(
  paired,
  immune_tpm,
  by = "patient_id",
  all.x = TRUE
)

d <- merge(
  d,
  old_immune,
  by = "patient_id",
  all.x = TRUE
)

stopifnot(
  nrow(d) == 291,
  !anyDuplicated(d$patient_id),
  sum(d$OS_event) == 72
)

# 11. ImmuneScore matching

cat("\n===== IMMUNE SCORE MATCHING =====\n")

cat(
  "Original ImmuneScore:",
  sum(is.finite(d$ImmuneScore_original)),
  "\n"
)

cat(
  "TPM ImmuneScore:",
  sum(is.finite(d$ImmuneScore_TPM)),
  "\n"
)

cat(
  "CD8_GZMB:",
  sum(is.finite(d$CD8_GZMB)),
  "\n"
)

cat(
  "CYT:",
  sum(is.finite(d$log2_CYT)),
  "\n"
)

# 12. Correlation check

vars <- c(
  "SE8_original",
  "SE8_recomputed",
  "ImmuneScore_original",
  "ImmuneScore_TPM",
  "CD8_GZMB",
  "log2_CYT"
)

cor_mat <- cor(
  d[, vars],
  method = "spearman",
  use = "complete.obs"
)

cat("\n===== IMMUNE CORRELATION MATRIX =====\n")

print(round(cor_mat, 4))

write.csv(
  cor_mat,
  file.path(out, "02_Immune_Correlation_Matrix.csv")
)

write.csv(
  d,
  file.path(out, "03_TCGA_SE8_Immune_Model_Data.csv"),
  row.names = FALSE
)

# 13. Record scoring definitions

definitions <- data.frame(
  Variable = c(
    "ImmuneScore_original",
    "ImmuneScore_TPM",
    "CD8_GZMB",
    "CYT",
    "log2_CYT"
  ),
  Definition = c(
    "Original ESTIMATE patient-level score",
    "ESTIMATE on log2(TPM+1), platform=illumina",
    "Mean log2(TPM+1) of CD8A and GZMB",
    "Geometric mean of GZMA and PRF1 TPM+0.01",
    "Log2-transformed CYT"
  )
)

write.csv(
  definitions,
  file.path(out, "04_Immune_Scoring_Definitions.csv"),
  row.names = FALSE
)

cat("\n===== MODEL DATA DIMENSIONS =====\n")
print(dim(d))

cat("\n===== ESTIMATE PACKAGE VERSION =====\n")
print(packageVersion("estimate"))

cat("\n===== IMMUNE SCORE PREPARATION COMPLETED =====\n")

# END OF SCRIPT
