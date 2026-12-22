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

if (!nzchar(Sys.getenv("CGCI_LEGACY_ROOT", unset=""))) stop("Set CGCI_LEGACY_ROOT inside the isolated copy.")
# ============================================================
# 08B_R1_Extract_CGCI_TPM_Patient_Level.R
# CGCI patient-level TPM expression matrix
# File -> Sample -> Patient
# ============================================================

options(stringsAsFactors = FALSE)

if (!requireNamespace("data.table", quietly = TRUE)) {
  install.packages("data.table")
}

library(data.table)

# ------------------------------------------------------------
# 1. Define paths
# ------------------------------------------------------------

project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")

cgci_dir <- file.path(Sys.getenv("CGCI_LEGACY_ROOT", unset = ""), "08_CGCI_external_validation")

out_dir <- file.path(
  project_dir,
  "R1_Revision",
  "02_Data",
  "CGCI_Official_Discovery"
)
dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

meta_file <- file.path(
  cgci_dir,
  "gdc_sample_sheet.tsv"
)

clinical_file <- file.path(
  cgci_dir,
  "CGCI_clinical_survival.csv"
)

raw_dir <- file.path(
  cgci_dir,
  "GDC_raw_data"
)

stopifnot(
  file.exists(meta_file),
  file.exists(clinical_file),
  dir.exists(raw_dir)
)

# ------------------------------------------------------------
# 2. Read metadata and clinical data
# ------------------------------------------------------------

meta <- fread(
  meta_file,
  data.table = FALSE,
  check.names = FALSE
)

clinical <- read.csv(
  clinical_file,
  check.names = FALSE
)

required_cols <- c(
  "File ID",
  "File Name",
  "Project ID",
  "Case ID",
  "Sample ID",
  "Tissue Type",
  "Tumor Descriptor"
)

stopifnot(
  all(required_cols %in% names(meta)),
  all(c("sample", "OS.time", "OS") %in% names(clinical))
)

clinical$sample <- toupper(
  trimws(as.character(clinical$sample))
)

stopifnot(
  !anyNA(clinical$sample),
  !anyDuplicated(clinical$sample),
  all(nzchar(clinical$sample))
)

cat("\n===== CLINICAL COHORT =====\n")

cat("Clinical patients:", nrow(clinical), "\n")

print(table(clinical$OS, useNA = "ifany"))

# ------------------------------------------------------------
# 3. Retain primary cervical tumor RNA files
# ------------------------------------------------------------

meta <- meta[
  trimws(meta[["Project ID"]]) %in% "CGCI-HTMCP-CC" &
    tolower(trimws(meta[["Tissue Type"]])) %in% "tumor" &
    tolower(trimws(meta[["Tumor Descriptor"]])) %in% "primary" &
    grepl(
      "augmented_star_gene_counts\\.tsv$",
      meta[["File Name"]]
    ),
  ,
  drop = FALSE
]

meta$patient_id <- toupper(
  trimws(as.character(meta[["Case ID"]]))
)

meta$sample_id <- toupper(
  trimws(as.character(meta[["Sample ID"]]))
)

stopifnot(
  !anyNA(meta$patient_id),
  !anyNA(meta$sample_id),
  all(nzchar(meta$patient_id)),
  all(nzchar(meta$sample_id)),
  !anyDuplicated(meta[["File ID"]]),
  !anyDuplicated(meta[["File Name"]])
)

cat("\n===== ORIGINAL RNA COHORT =====\n")

cat("Files:", nrow(meta), "\n")
cat("Samples:", length(unique(meta$sample_id)), "\n")
cat("Patients:", length(unique(meta$patient_id)), "\n")

# ------------------------------------------------------------
# 4. Define the official published discovery cohort
# ------------------------------------------------------------

if (!requireNamespace("readxl", quietly = TRUE)) {
  install.packages("readxl")
}

library(readxl)

supp_file <- file.path(
  project_dir,
  "R1_Revision",
  "02_Data",
  "NIHMS1607577-supplement-2.xlsx"
)

stopifnot(file.exists(supp_file))

published <- read_excel(
  supp_file,
  sheet = "Supplementary Table 2",
  skip = 3,
  na = c("", "NA")
)

published <- as.data.frame(published)

published$Patient <- toupper(
  trimws(as.character(published$Patient))
)

published <- published[
  !is.na(published$Patient) &
    nzchar(published$Patient),
  ,
  drop = FALSE
]

cat("\n===== PUBLISHED COHORTS =====\n")

print(
  table(
    published$Cohort,
    useNA = "ifany"
  )
)

# Keep official discovery patients

discovery <- published[
  published$Cohort %in% "Discovery",
  ,
  drop = FALSE
]

stopifnot(
  nrow(discovery) == 118,
  !anyDuplicated(discovery$Patient),
  all(discovery$Patient %in% meta$patient_id)
)

# Audit patients outside the discovery cohort

excluded <- setdiff(
  unique(meta$patient_id),
  discovery$Patient
)

cat("\n===== EXCLUDED PATIENTS =====\n")

print(excluded)

write.csv(
  published[
    published$Patient %in% excluded,
    ,
    drop = FALSE
  ],
  file.path(
    out_dir,
    "CGCI_Official_Excluded_Patients.csv"
  ),
  row.names = FALSE
)

# Restrict RNA files to official discovery cohort

meta <- meta[
  meta$patient_id %in% discovery$Patient,
  ,
  drop = FALSE
]

# Match existing survival information

clinical_old <- clinical

idx <- match(
  discovery$Patient,
  clinical_old$sample
)

cat("\n===== SURVIVAL MATCHING =====\n")

cat(
  "Matched survival records:",
  sum(!is.na(idx)),
  "\n"
)

cat(
  "Missing survival records:",
  sum(is.na(idx)),
  "\n"
)

print(
  discovery$Patient[is.na(idx)]
)

# Preserve all 118 patients
# Unmatched survival records remain NA

clinical <- clinical_old[
  idx,
  ,
  drop = FALSE
]

rownames(clinical) <- NULL

clinical$sample <- discovery$Patient

clinical$old_survival_record <- !is.na(idx)

# Add published clinical annotations

clinical$cohort <- discovery$Cohort

clinical$age_published <- as.numeric(
  discovery$Age
)

clinical$stage_published <- discovery$Stage

clinical$grade_published <- discovery$Grade

clinical$histology_published <-
  discovery[["Final histology"]]

clinical$HIV_status <-
  discovery[["HIV status"]]

clinical$HPV_type <-
  discovery[["HPV type"]]

clinical$HPV_clade <-
  discovery[["HPV clade"]]

clinical$purity_published <-
  discovery[["Tumour purity"]]

clinical$HAART_prior_dx <-
  discovery[["HAART therapy prior to dx"]]

# Check outcome availability without imputing survival

clinical$OS_available <-
  !is.na(clinical$OS.time) &
  clinical$OS.time > 0 &
  clinical$OS %in% c(0, 1)

stopifnot(
  setequal(
    unique(meta$patient_id),
    clinical$sample
  )
)

cat("\n===== OFFICIAL DISCOVERY COHORT =====\n")

cat("Files:", nrow(meta), "\n")

cat(
  "Samples:",
  length(unique(meta$sample_id)),
  "\n"
)

cat(
  "Patients:",
  length(unique(meta$patient_id)),
  "\n"
)

cat(
  "Available OS:",
  sum(clinical$OS_available),
  "\n"
)

cat("\nOS event distribution:\n")

print(
  table(
    clinical$OS,
    useNA = "ifany"
  )
)

cat("\nHistology distribution:\n")

print(
  table(
    clinical$histology_published,
    useNA = "ifany"
  )
)

cat("\nHIV distribution:\n")

print(
  table(
    clinical$HIV_status,
    useNA = "ifany"
  )
)

write.csv(
  discovery,
  file.path(
    out_dir,
    "CGCI_Published_Discovery_Annotation.csv"
  ),
  row.names = FALSE
)

write.csv(
  clinical[
    !clinical$OS_available,
    ,
    drop = FALSE
  ],
  file.path(
    out_dir,
    "CGCI_Missing_OS_Records.csv"
  ),
  row.names = FALSE
)

write.csv(
  clinical,
  file.path(
    out_dir,
    "CGCI_Official_Discovery_Clinical.csv"
  ),
  row.names = FALSE
)
# ------------------------------------------------------------
# 5. Locate actual STAR TSV files
# ------------------------------------------------------------

star_files <- list.files(
  raw_dir,
  pattern = "augmented_star_gene_counts\\.tsv$",
  recursive = TRUE,
  full.names = TRUE
)

stopifnot(
  !anyDuplicated(basename(star_files))
)

file_index <- match(
  meta[["File Name"]],
  basename(star_files)
)

if (anyNA(file_index)) {
  stop("Some required STAR files are missing.")
}

meta$local_file <- star_files[file_index]

stopifnot(
  all(file.exists(meta$local_file))
)

# ------------------------------------------------------------
# 6. Verify file integrity using GDC manifest
# ------------------------------------------------------------

manifest_file <- file.path(
  cgci_dir,
  "gdc_manifest.2026-06-04.083233.txt"
)

stopifnot(file.exists(manifest_file))

manifest <- fread(
  manifest_file,
  data.table = FALSE
)

stopifnot(
  all(
    c("id", "filename", "size", "md5") %in%
      names(manifest)
  )
)

manifest_index <- match(
  meta[["File ID"]],
  manifest$id
)

stopifnot(
  !anyNA(manifest_index),
  all(
    meta[["File Name"]] ==
      manifest$filename[manifest_index]
  )
)

size_ok <- file.info(meta$local_file)$size ==
  as.numeric(manifest$size[manifest_index])

md5_ok <- tolower(
  unname(tools::md5sum(meta$local_file))
) == tolower(
  manifest$md5[manifest_index]
)

cat("\n===== FILE INTEGRITY CHECK =====\n")

cat("Correct file sizes:", sum(size_ok), "\n")
cat("Correct MD5:", sum(md5_ok), "\n")

stopifnot(
  all(size_ok),
  all(md5_ok)
)

# ------------------------------------------------------------
# 7. Function to extract raw TPM
# ------------------------------------------------------------

read_star_tpm <- function(f) {
  
  x <- fread(
    f,
    skip = "gene_id",
    select = c(
      "gene_id",
      "gene_name",
      "tpm_unstranded"
    )
  )
  
  # Exclude STAR summary rows
  
  x <- x[
    grepl("^ENSG", gene_id)
  ]
  
  stopifnot(
    !anyDuplicated(x$gene_id),
    all(is.finite(x$tpm_unstranded)),
    all(x$tpm_unstranded >= 0)
  )
  
  return(x)
}

# ------------------------------------------------------------
# 8. Establish reference gene annotation
# ------------------------------------------------------------

reference <- read_star_tpm(
  meta$local_file[1]
)

ref_ids <- reference$gene_id

ref_symbols <- reference$gene_name

valid_symbol <- !is.na(ref_symbols) &
  nzchar(trimws(ref_symbols))

annotation_ref <- readLines(
  meta$local_file[1],
  n = 1
)

cat("\n===== REFERENCE ANNOTATION =====\n")

print(annotation_ref)

cat("Ensembl genes:", length(ref_ids), "\n")

# ------------------------------------------------------------
# 9. Construct file-level TPM matrix
# ------------------------------------------------------------

file_mat <- matrix(
  NA_real_,
  nrow = length(ref_ids),
  ncol = nrow(meta),
  dimnames = list(
    ref_ids,
    meta[["File ID"]]
  )
)

for (i in seq_len(nrow(meta))) {
  
  current_file <- meta$local_file[i]
  
  current_annotation <- readLines(
    current_file,
    n = 1
  )
  
  if (!identical(
    current_annotation,
    annotation_ref
  )) {
    stop("Inconsistent gene annotation.")
  }
  
  x <- read_star_tpm(current_file)
  
  idx <- match(ref_ids, x$gene_id)
  
  if (
    nrow(x) != length(ref_ids) ||
    anyNA(idx)
  ) {
    stop(
      paste(
        "Inconsistent gene IDs:",
        current_file
      )
    )
  }
  
  if (!identical(
    ref_symbols,
    x$gene_name[idx]
  )) {
    stop("Inconsistent gene symbols.")
  }
  
  file_mat[, i] <- x$tpm_unstranded[idx]
  
  if (i %% 10 == 0 || i == nrow(meta)) {
    
    cat(
      "Processed",
      i,
      "/",
      nrow(meta),
      "files\n"
    )
  }
}

stopifnot(
  all(is.finite(file_mat)),
  all(file_mat >= 0)
)

# ------------------------------------------------------------
# 10. Raw TPM quality control
# ------------------------------------------------------------

file_tpm_sum <- colSums(file_mat)

cat("\n===== RAW TPM SUM =====\n")

print(summary(file_tpm_sum))

if (
  any(abs(file_tpm_sum - 1e6) > 1000)
) {
  stop("Unexpected TPM column sums.")
}

# ------------------------------------------------------------
# 11. Collapse duplicated gene symbols
# ------------------------------------------------------------

gene_mat <- rowsum(
  file_mat[valid_symbol, , drop = FALSE],
  group = ref_symbols[valid_symbol],
  reorder = FALSE
)

stopifnot(
  !anyDuplicated(rownames(gene_mat))
)

cat("\n===== GENE SYMBOL MATRIX =====\n")

print(dim(gene_mat))

# ------------------------------------------------------------
# 12. File-level to sample-level TPM
# ------------------------------------------------------------

sample_map <- unique(
  meta[, c("sample_id", "patient_id")]
)

stopifnot(
  !anyDuplicated(sample_map$sample_id)
)

sample_ids <- sample_map$sample_id

sample_mat <- vapply(
  sample_ids,
  function(s) {
    
    rowMeans(
      gene_mat[
        ,
        meta$sample_id == s,
        drop = FALSE
      ]
    )
  },
  FUN.VALUE = numeric(nrow(gene_mat))
)

rownames(sample_mat) <- rownames(gene_mat)
colnames(sample_mat) <- sample_ids

cat("\n===== SAMPLE-LEVEL TPM MATRIX =====\n")

print(dim(sample_mat))

# ------------------------------------------------------------
# 13. Sample-level to patient-level TPM
# ------------------------------------------------------------

patient_ids <- clinical$sample

patient_mat <- vapply(
  patient_ids,
  function(p) {
    
    rowMeans(
      sample_mat[
        ,
        sample_map$patient_id == p,
        drop = FALSE
      ]
    )
  },
  FUN.VALUE = numeric(nrow(sample_mat))
)

rownames(patient_mat) <- rownames(sample_mat)
colnames(patient_mat) <- patient_ids

stopifnot(
  !anyDuplicated(colnames(patient_mat)),
  all(is.finite(patient_mat)),
  all(patient_mat >= 0),
  ncol(patient_mat) == nrow(clinical)
)

# ------------------------------------------------------------
# 14. Patient-level quality control
# ------------------------------------------------------------

patient_qc <- data.frame(
  patient_id = patient_ids,
  
  n_files = as.integer(
    table(meta$patient_id)[patient_ids]
  ),
  
  n_samples = as.integer(
    table(sample_map$patient_id)[patient_ids]
  ),
  
  TPM_sum = colSums(patient_mat)
)

cat("\n===== PATIENT-LEVEL MATRIX =====\n")

print(dim(patient_mat))

cat("\nFiles per patient:\n")
print(table(patient_qc$n_files))

cat("\nSamples per patient:\n")
print(table(patient_qc$n_samples))

cat("\nPatient-level TPM summary:\n")

print(summary(as.vector(patient_mat)))

# ------------------------------------------------------------
# 15. Save all outputs
# ------------------------------------------------------------

fwrite(
  as.data.table(
    patient_mat,
    keep.rownames = "GeneSymbol"
  ),
  file.path(
    out_dir,
    "CGCI_TPM_gene_by_patient.tsv"
  ),
  sep = "\t"
)

saveRDS(
  patient_mat,
  file.path(
    out_dir,
    "CGCI_TPM_gene_by_patient.rds"
  )
)

saveRDS(
  list(
    expression = sample_mat,
    sample_mapping = sample_map
  ),
  file.path(
    out_dir,
    "CGCI_TPM_gene_by_sample.rds"
  )
)

write.csv(
  patient_qc,
  file.path(
    out_dir,
    "CGCI_patient_level_TPM_QC.csv"
  ),
  row.names = FALSE
)

write.csv(
  meta,
  file.path(
    out_dir,
    "CGCI_file_sample_patient_mapping.csv"
  ),
  row.names = FALSE
)

write.csv(
  clinical,
  file.path(
    out_dir,
    "CGCI_matched_clinical_survival.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    file = meta[["File Name"]],
    patient_id = meta$patient_id,
    sample_id = meta$sample_id,
    size_ok = size_ok,
    md5_ok = md5_ok,
    raw_TPM_sum = file_tpm_sum
  ),
  file.path(
    out_dir,
    "CGCI_file_integrity_QC.csv"
  ),
  row.names = FALSE
)

cat("\n===== FINAL OUTPUT =====\n")

cat("Genes:", nrow(patient_mat), "\n")
cat("Patients:", ncol(patient_mat), "\n")
cat("Output directory:", out_dir, "\n")

print(list.files(out_dir))

cat("\n===== CGCI TPM EXTRACTION COMPLETED =====\n")
