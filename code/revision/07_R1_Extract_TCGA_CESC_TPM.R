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
# 07_R1_Extract_TCGA_CESC_TPM.R
# Extract gene-symbol TPM matrix
# ============================================================

library(data.table)

project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")

data_dir <- file.path(
  project_dir,
  "R1_Revision/02_Data/TCGA_CESC_GDC_TPM"
)

raw_dir <- file.path(
  data_dir,
  "GDC_Raw"
)

meta <- read.csv(
  file.path(
    project_dir,
    "R1_Revision/04_Results/TCGA_TPM_Query",
    "TCGA_CESC_STAR_Counts_Metadata.csv"
  ),
  stringsAsFactors = FALSE
)

manifest <- read.delim(
  file.path(
    data_dir,
    "TCGA_CESC_GDC_manifest.txt"
  ),
  stringsAsFactors = FALSE
)

manifest <- manifest[
  match(meta$file_id, manifest$id),
]

stopifnot(
  identical(
    as.character(manifest$id),
    as.character(meta$file_id)
  )
)

# ============================================================
# 1. Verify downloaded files
# ============================================================

files <- file.path(
  raw_dir,
  meta$file_id,
  meta$file_name
)

stopifnot(all(file.exists(files)))

size_ok <- (
  file.info(files)$size ==
    as.numeric(manifest$size)
)

stopifnot(all(size_ok))

cat("\n===== MD5 INTEGRITY CHECK =====\n")

observed_md5 <- unname(
  tools::md5sum(files)
)

md5_ok <- (
  tolower(observed_md5) ==
    tolower(manifest$md5)
)

cat(
  "MD5 passed:",
  sum(md5_ok),
  "/",
  length(files),
  "\n"
)

stopifnot(all(md5_ok))

# ============================================================
# 2. Function for reading STAR files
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
  
  d <- d[
    grepl("^ENSG", gene_id)
  ]
  
  stopifnot(
    !anyDuplicated(d$gene_id),
    is.numeric(d$tpm_unstranded),
    all(is.finite(d$tpm_unstranded)),
    all(d$tpm_unstranded >= 0)
  )
  
  d
}

# ============================================================
# 3. Inspect the first sample
# ============================================================

first <- read_star(files[1])

cat("\n===== FIRST TPM FILE =====\n")

print(head(first))

cat("\nGene model header:\n")

print(
  readLines(
    files[1],
    n = 2
  )
)

gene_ids <- first$gene_id

gene_names <- first$gene_name

valid_gene <- (
  !is.na(gene_names) &
    gene_names != ""
)

# Merge duplicate gene symbols by summing TPM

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
# 4. Create expression matrix
# ============================================================

tpm_matrix <- matrix(
  
  NA_real_,
  
  nrow = length(gene_symbols),
  
  ncol = nrow(meta),
  
  dimnames = list(
    gene_symbols,
    meta$cases
  )
  
)

sum_raw_tpm <- numeric(
  nrow(meta)
)

sum_gene_tpm <- numeric(
  nrow(meta)
)

gene_model <- character(
  nrow(meta)
)

# ============================================================
# 5. Extract each sample
# ============================================================

for (i in seq_len(nrow(meta))) {
  
  d <- read_star(files[i])
  
  # Match by Ensembl gene ID
  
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
    identical(
      d$gene_id,
      gene_ids
    ),
    identical(
      d$gene_name,
      gene_names
    )
  )
  
  sum_raw_tpm[i] <- sum(
    d$tpm_unstranded
  )
  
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
  
  sum_gene_tpm[i] <- sum(
    tpm_matrix[, i]
  )
  
  gene_model[i] <- readLines(
    files[i],
    n = 1
  )
  
  if (
    i %% 10 == 0 ||
    i == nrow(meta)
  ) {
    
    cat(
      "Processed",
      i,
      "/",
      nrow(meta),
      "samples\n"
    )
    
  }
}

# ============================================================
# 6. Final quality control
# ============================================================

stopifnot(
  all(is.finite(tpm_matrix)),
  all(tpm_matrix >= 0),
  !anyDuplicated(rownames(tpm_matrix)),
  !anyDuplicated(colnames(tpm_matrix))
)

cat("\n===== TPM MATRIX DIMENSIONS =====\n")

print(dim(tpm_matrix))

cat("\n===== ORIGINAL TPM COLUMN SUMS =====\n")

print(summary(sum_raw_tpm))

cat("\n===== GENE-SYMBOL TPM COLUMN SUMS =====\n")

print(summary(sum_gene_tpm))

cat("\n===== GENE ANNOTATION =====\n")

print(table(gene_model))

qc <- data.frame(
  
  Sample = meta$cases,
  
  Patient_ID = substr(meta$cases, 1, 12),
  
  Raw_TPM_sum = sum_raw_tpm,
  
  Gene_symbol_TPM_sum = sum_gene_tpm,
  
  Gene_model = gene_model
  
)

write.csv(
  qc,
  file.path(
    data_dir,
    "TCGA_CESC_TPM_QC.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 7. Save TPM matrix without log transformation
# ============================================================

tpm_output <- as.data.table(
  tpm_matrix,
  keep.rownames = "GeneSymbol"
)

fwrite(
  
  tpm_output,
  
  file.path(
    data_dir,
    "CESC_TPM_gene_by_sample.tsv"
  ),
  
  sep = "\t"
  
)

cat("\n===== TPM EXTRACTION COMPLETED =====\n")

print(
  file.path(
    data_dir,
    "CESC_TPM_gene_by_sample.tsv"
  )
)
