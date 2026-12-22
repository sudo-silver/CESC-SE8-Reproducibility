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
# 08_R1_Extract_CGCI_TPM.R
# Extract TPM expression from original CGCI STAR files
# ============================================================

library(data.table)

project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")

cgci_dir <- file.path(Sys.getenv("CGCI_LEGACY_ROOT", unset = ""), "08_CGCI_external_validation")

raw_dir <- file.path(
  cgci_dir,
  "GDC_raw_data"
)

out_dir <- file.path(
  project_dir,
  "R1_Revision/02_Data/CGCI_GDC_TPM"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 1. Read CGCI sample sheet
# ============================================================

sample_sheet_file <- file.path(
  cgci_dir,
  "gdc_sample_sheet.tsv"
)

stopifnot(file.exists(sample_sheet_file))

meta <- fread(
  sample_sheet_file,
  data.table = FALSE,
  check.names = FALSE
)

cat("\n===== SAMPLE SHEET COLUMNS =====\n")
print(names(meta))
# Adapt to the new GDC sample sheet format

if (!"Sample Type" %in% names(meta)) {
  
  stopifnot(
    all(
      c(
        "Tissue Type",
        "Tumor Descriptor"
      ) %in% names(meta)
    )
  )
  
  cat("\n===== TISSUE AND TUMOR TYPE =====\n")
  
  print(
    table(
      meta[["Tissue Type"]],
      meta[["Tumor Descriptor"]],
      useNA = "ifany"
    )
  )
  
  tissue <- tolower(
    trimws(
      as.character(meta[["Tissue Type"]])
    )
  )
  
  descriptor <- tolower(
    trimws(
      as.character(meta[["Tumor Descriptor"]])
    )
  )
  
  # Derive a compatibility label for the old script
  
  meta[["Sample Type"]] <- ifelse(
    
    tissue %in% "tumor" &
      descriptor %in% "primary",
    
    "Primary Tumor",
    
    "Not primary tumor"
    
  )
  
  cat("\n===== DERIVED SAMPLE TYPE =====\n")
  
  print(
    table(
      meta[["Sample Type"]],
      useNA = "ifany"
    )
  )
}

required_cols <- c(
  "File Name",
  "Project ID",
  "Sample Type",
  "Case ID",
  "Sample ID"
)

stopifnot(
  all(required_cols %in% names(meta))
)

cat("\n===== PROJECT DISTRIBUTION =====\n")

print(
  table(meta[["Project ID"]], useNA = "ifany")
)

cat("\n===== SAMPLE TYPE DISTRIBUTION =====\n")

print(
  table(meta[["Sample Type"]], useNA = "ifany")
)

# ============================================================
# 2. Find actual expression files
# Exclude .parcel and other log files
# ============================================================

star_files <- list.files(
  raw_dir,
  pattern = "augmented_star_gene_counts\\.tsv$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

cat("\n===== ACTUAL STAR FILES =====\n")

cat("Actual expression files:", length(star_files), "\n")

stopifnot(length(star_files) > 0)
stopifnot(!anyDuplicated(basename(star_files)))

# ============================================================
# 3. Select CGCI primary tumors
# ============================================================

meta_primary <- meta[
  
  trimws(meta[["Project ID"]]) ==
    "CGCI-HTMCP-CC" &
    
    tolower(trimws(meta[["Sample Type"]])) %in%
    c("primary tumor", "primary solid tumor") &
    
    grepl(
      "augmented_star_gene_counts\\.tsv$",
      meta[["File Name"]]
    ),
  
  ,
  drop = FALSE
]

cat("\n===== CGCI PRIMARY TUMOR COHORT =====\n")

cat("Primary tumor files:", nrow(meta_primary), "\n")

cat(
  "Unique patients:",
  length(unique(meta_primary[["Case ID"]])),
  "\n"
)

cat(
  "Unique samples:",
  length(unique(meta_primary[["Sample ID"]])),
  "\n"
)

stopifnot(nrow(meta_primary) > 0)

# Check whether there are duplicate files or patients

stopifnot(
  !anyDuplicated(meta_primary[["File Name"]])
)

duplicate_case <- duplicated(
  meta_primary[["Case ID"]]
) | duplicated(
  meta_primary[["Case ID"]],
  fromLast = TRUE
)

if (any(duplicate_case)) {
  
  write.csv(
    meta_primary[duplicate_case, ],
    file.path(
      out_dir,
      "CGCI_Duplicate_Patients.csv"
    ),
    row.names = FALSE
  )
  
  stop(
    "Duplicate patient records detected. ",
    "Please inspect CGCI_Duplicate_Patients.csv."
  )
  
}

if (nrow(meta_primary) != 79) {
  
  warning(
    "The current cohort does not contain exactly ",
    "79 primary tumor files. Cohort size requires verification."
  )
  
}

# ============================================================
# 4. Match sample sheet with actual STAR files
# ============================================================

file_index <- match(
  meta_primary[["File Name"]],
  basename(star_files)
)

cat("\n===== FILE MATCHING =====\n")

cat(
  "Matched files:",
  sum(!is.na(file_index)),
  "/",
  nrow(meta_primary),
  "\n"
)

if (anyNA(file_index)) {
  
  write.csv(
    meta_primary[is.na(file_index), ],
    file.path(
      out_dir,
      "CGCI_Missing_Files.csv"
    ),
    row.names = FALSE
  )
  
  stop("Some primary tumor files are missing.")
}

meta_primary$file_path <- star_files[file_index]

meta_primary$patient_id <- trimws(
  as.character(meta_primary[["Case ID"]])
)

stopifnot(
  !anyNA(meta_primary$patient_id),
  all(meta_primary$patient_id != ""),
  !anyDuplicated(meta_primary$patient_id)
)

write.csv(
  meta_primary,
  file.path(
    out_dir,
    "CGCI_Primary_Tumor_File_Mapping.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 5. Check original GDC manifest
# ============================================================

manifest_file <- file.path(
  cgci_dir,
  "gdc_manifest.2026-06-04.083233.txt"
)

stopifnot(file.exists(manifest_file))

manifest <- read.delim(
  manifest_file,
  stringsAsFactors = FALSE
)

stopifnot(
  all(c("filename", "size", "md5") %in%
        names(manifest))
)

stopifnot(!anyDuplicated(manifest$filename))

manifest_index <- match(
  meta_primary[["File Name"]],
  manifest$filename
)

stopifnot(!anyNA(manifest_index))

manifest_matched <- manifest[
  manifest_index,
  ,
  drop = FALSE
]

files <- meta_primary$file_path

size_ok <- (
  file.info(files)$size ==
    as.numeric(manifest_matched$size)
)

stopifnot(all(size_ok))

cat("\n===== MD5 VERIFICATION =====\n")

md5_ok <- (
  tolower(unname(tools::md5sum(files))) ==
    tolower(manifest_matched$md5)
)

cat("MD5 passed:", sum(md5_ok), "/", length(files), "\n")

stopifnot(all(md5_ok))

# ============================================================
# 6. Read STAR expression
# ============================================================

read_star <- function(f) {
  
  d <- fread(
    f,
    skip = "gene_id",
    select = c(
      "gene_id",
      "gene_name",
      "tpm_unstranded"
    )
  )
  
  d <- d[grepl("^ENSG", gene_id)]
  
  stopifnot(
    !anyDuplicated(d$gene_id),
    is.numeric(d$tpm_unstranded),
    all(is.finite(d$tpm_unstranded)),
    all(d$tpm_unstranded >= 0)
  )
  
  d
}

first <- read_star(files[1])

gene_ids <- first$gene_id

gene_names <- first$gene_name

valid_gene <- (
  !is.na(gene_names) &
    gene_names != ""
)

# Aggregate duplicate gene symbols by summing TPM

first_merged <- rowsum(
  
  matrix(
    first$tpm_unstranded[valid_gene],
    ncol = 1
  ),
  
  group = gene_names[valid_gene],
  
  reorder = FALSE
)

gene_symbols <- rownames(first_merged)

# ============================================================
# 7. Construct CGCI TPM matrix
# ============================================================

tpm_matrix <- matrix(
  
  NA_real_,
  
  nrow = length(gene_symbols),
  
  ncol = nrow(meta_primary),
  
  dimnames = list(
    gene_symbols,
    meta_primary$patient_id
  )
)

raw_tpm_sum <- numeric(nrow(meta_primary))

merged_tpm_sum <- numeric(nrow(meta_primary))

gene_model <- character(nrow(meta_primary))

for (i in seq_len(nrow(meta_primary))) {
  
  d <- read_star(files[i])
  
  idx <- match(
    gene_ids,
    d$gene_id
  )
  
  stopifnot(
    !anyNA(idx),
    nrow(d) == length(gene_ids)
  )
  
  d <- d[idx, ]
  
  stopifnot(
    identical(d$gene_id, gene_ids),
    identical(d$gene_name, gene_names)
  )
  
  raw_tpm_sum[i] <- sum(d$tpm_unstranded)
  
  merged <- rowsum(
    
    matrix(
      d$tpm_unstranded[valid_gene],
      ncol = 1
    ),
    
    group = gene_names[valid_gene],
    
    reorder = FALSE
  )
  
  stopifnot(
    identical(
      rownames(merged),
      gene_symbols
    )
  )
  
  tpm_matrix[, i] <- merged[, 1]
  
  merged_tpm_sum[i] <- sum(tpm_matrix[, i])
  
  gene_model[i] <- readLines(
    files[i],
    n = 1
  )
  
  if (
    i %% 10 == 0 ||
    i == nrow(meta_primary)
  ) {
    
    cat(
      "Processed",
      i,
      "/",
      nrow(meta_primary),
      "samples\n"
    )
    
  }
}

# ============================================================
# 8. Quality control
# ============================================================

stopifnot(
  all(is.finite(tpm_matrix)),
  all(tpm_matrix >= 0),
  !anyDuplicated(rownames(tpm_matrix)),
  !anyDuplicated(colnames(tpm_matrix))
)

cat("\n===== CGCI TPM DIMENSIONS =====\n")
print(dim(tpm_matrix))

cat("\n===== RAW TPM COLUMN SUMS =====\n")
print(summary(raw_tpm_sum))

cat("\n===== MERGED TPM COLUMN SUMS =====\n")
print(summary(merged_tpm_sum))

cat("\n===== GENE ANNOTATION =====\n")
print(table(gene_model))

qc <- data.frame(
  
  Patient_ID = meta_primary$patient_id,
  
  Sample = meta_primary[["Sample ID"]],
  
  Raw_TPM_sum = raw_tpm_sum,
  
  Gene_symbol_TPM_sum = merged_tpm_sum,
  
  Gene_model = gene_model
  
)

write.csv(
  qc,
  file.path(
    out_dir,
    "CGCI_TPM_QC.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 9. Save raw TPM matrix
# ============================================================

fwrite(
  
  as.data.table(
    tpm_matrix,
    keep.rownames = "GeneSymbol"
  ),
  
  file.path(
    out_dir,
    "CGCI_TPM_gene_by_patient.tsv"
  ),
  
  sep = "\t"
  
)

cat("\n===== CGCI TPM EXTRACTION COMPLETED =====\n")

print(out_dir)
