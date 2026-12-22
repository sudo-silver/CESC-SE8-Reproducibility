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
# Confirm original expression matrix provenance
# Compare with UCSC Xena TCGA-CESC HiSeqV2
# ============================================================

project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")

out_dir <- file.path(
  project_dir,
  "R1_Revision/04_Results/TPM_Provenance"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 1. Check whether the three existing matrices are identical
# ============================================================

existing_files <- c(
  
  file.path(
    project_dir,
    "data/raw/TCGA_expression_matrix.tsv"
  ),
  
  file.path(
    project_dir,
    "data/processed/TCGA_CESC_expression_gene_by_sample.tsv"
  ),
  
  file.path(
    project_dir,
    paste0(
      "data/processed/",
      "TCGA_expression_matrix_extracted/",
      "TCGA_expression_matrix.tsv"
    )
  )
)

cat("\n===== EXISTING MATRIX MD5 CHECK =====\n")

print(
  tools::md5sum(
    existing_files[file.exists(existing_files)]
  )
)

# ============================================================
# 2. Download the Xena reference matrix
# ============================================================

xena_url <- paste0(
  "https://tcga.xenahubs.net/download/",
  "TCGA.CESC.sampleMap/HiSeqV2.gz"
)

xena_file <- file.path(
  out_dir,
  "Xena_TCGA_CESC_HiSeqV2.gz"
)

options(timeout = 600)

if (!file.exists(xena_file)) {
  
  download.file(
    url = xena_url,
    destfile = xena_file,
    mode = "wb"
  )
}

stopifnot(file.exists(xena_file))

# ============================================================
# 3. Read original and Xena expression matrices
# ============================================================

original <- read.delim(
  existing_files[1],
  check.names = FALSE,
  stringsAsFactors = FALSE
)

reference <- read.delim(
  gzfile(xena_file),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat("\n===== MATRIX DIMENSIONS =====\n")

cat("Original:\n")
print(dim(original))

cat("Xena reference:\n")
print(dim(reference))

# ============================================================
# 4. Match gene names
# ============================================================

gene_original <- toupper(
  trimws(as.character(original[[1]]))
)

gene_reference <- toupper(
  trimws(as.character(reference[[1]]))
)

unique_genes <- function(x) {
  
  x[
    !is.na(x) &
      x != "" &
      !duplicated(x) &
      !duplicated(x, fromLast = TRUE)
  ]
}

common_genes <- intersect(
  unique_genes(gene_original),
  unique_genes(gene_reference)
)

cat("\nCommon unique genes:\n")
print(length(common_genes))

# ============================================================
# 5. Match sample IDs
# ============================================================

normalize_sample <- function(x) {
  
  toupper(
    gsub("\\.", "-", trimws(x))
  )
}

sample_original <- normalize_sample(
  names(original)[-1]
)

sample_reference <- normalize_sample(
  names(reference)[-1]
)

stopifnot(!anyDuplicated(sample_original))
stopifnot(!anyDuplicated(sample_reference))

common_samples <- intersect(
  sample_original,
  sample_reference
)

cat("\nCommon sample IDs:\n")
print(length(common_samples))

stopifnot(length(common_genes) > 0)
stopifnot(length(common_samples) > 0)

# ============================================================
# 6. Extract matched expression values
# ============================================================

original_mat <- as.matrix(
  
  original[
    match(common_genes, gene_original),
    match(common_samples, sample_original) + 1,
    drop = FALSE
  ]
)

reference_mat <- as.matrix(
  
  reference[
    match(common_genes, gene_reference),
    match(common_samples, sample_reference) + 1,
    drop = FALSE
  ]
)

stopifnot(
  is.numeric(original_mat),
  is.numeric(reference_mat)
)

valid <- is.finite(original_mat) &
  is.finite(reference_mat)

stopifnot(any(valid))

difference <- abs(
  original_mat[valid] -
    reference_mat[valid]
)

# ============================================================
# 7. Compare the actual expression values
# ============================================================

comparison <- data.frame(
  
  Original_genes = nrow(original),
  
  Reference_genes = nrow(reference),
  
  Original_samples = ncol(original) - 1,
  
  Reference_samples = ncol(reference) - 1,
  
  Common_genes = length(common_genes),
  
  Common_samples = length(common_samples),
  
  Compared_values = sum(valid),
  
  Maximum_absolute_difference = max(difference),
  
  Mean_absolute_difference = mean(difference),
  
  Match_within_1e8 = mean(
    difference <= 1e-8
  ) * 100,
  
  Match_within_1e4 = mean(
    difference <= 1e-4
  ) * 100
)

cat("\n===== FINAL EXPRESSION COMPARISON =====\n")

print(
  comparison,
  row.names = FALSE
)

write.csv(
  comparison,
  file.path(
    out_dir,
    "Xena_Expression_Source_Comparison.csv"
  ),
  row.names = FALSE
)

cat("\n===== SOURCE CHECK COMPLETED =====\n")
