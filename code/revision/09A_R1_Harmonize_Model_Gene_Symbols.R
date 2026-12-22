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
# 09A_R1_Harmonize_Model_Gene_Symbols.R
# Harmonize gene names for TCGA and CGCI TPM matrices
# ============================================================

library(data.table)

project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")

data_dir <- file.path(
  project_dir,
  "R1_Revision",
  "02_Data"
)

out_dir <- file.path(
  data_dir,
  "Harmonized_TPM"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 1. Input files
# ------------------------------------------------------------

model_file <- file.path(
  data_dir,
  "Models",
  "SE_deconvolution_model.rds"
)

cgci_file <- file.path(
  data_dir,
  "CGCI_Official_Discovery",
  "CGCI_TPM_gene_by_patient.rds"
)

tcga_file <- file.path(
  data_dir,
  "TCGA_CESC_GDC_TPM",
  "CESC_TPM_gene_by_sample.tsv"
)

if (!file.exists(tcga_file)) {
  
  cat(
    "\nPlease select the TCGA raw TPM matrix.\n"
  )
  
  tcga_file <- file.choose()
}

stopifnot(
  file.exists(model_file),
  file.exists(cgci_file),
  file.exists(tcga_file)
)

# ------------------------------------------------------------
# 2. Read model
# ------------------------------------------------------------

W <- readRDS(model_file)

stopifnot(
  is.matrix(W),
  identical(dim(W), c(500L, 10L))
)

model_genes <- unique(
  sub(
    "__(pos|neg)$",
    "",
    rownames(W)
  )
)

# ------------------------------------------------------------
# 3. Read expression matrices
# ------------------------------------------------------------

if (grepl("\\.rds$", tcga_file, ignore.case = TRUE)) {
  
  tcga_tpm <- readRDS(tcga_file)
  
} else {
  
  tcga_raw <- fread(
    tcga_file,
    data.table = FALSE,
    check.names = FALSE
  )
  
  tcga_tpm <- as.matrix(
    tcga_raw[, -1, drop = FALSE]
  )
  
  rownames(tcga_tpm) <- as.character(
    tcga_raw[[1]]
  )
  
  rm(tcga_raw)
}

cgci_tpm <- readRDS(cgci_file)

cat("\n===== EXPRESSION DIMENSIONS =====\n")

cat("TCGA:\n")
print(dim(tcga_tpm))

cat("CGCI:\n")
print(dim(cgci_tpm))

stopifnot(
  ncol(tcga_tpm) == 304,
  ncol(cgci_tpm) == 118
)

# ------------------------------------------------------------
# 4. Verified gene alias mapping
# ------------------------------------------------------------

alias_map <- data.frame(
  
  model_symbol = c(
    "CXorf36",
    "H2AFY",
    "MRVI1",
    "RARRES3",
    "WARS"
  ),
  
  current_symbol = c(
    "DIPK2B",
    "MACROH2A1",
    "IRAG1",
    "PLAAT4",
    "WARS1"
  ),
  
  NCBI_GeneID = c(
    79742,
    9555,
    10335,
    5920,
    7453
  )
)

write.csv(
  alias_map,
  file.path(
    out_dir,
    "Model_Gene_Alias_Mapping.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Harmonize function
# ------------------------------------------------------------

harmonize_genes <- function(mat, cohort) {
  
  stopifnot(
    is.matrix(mat),
    is.numeric(mat),
    !anyDuplicated(rownames(mat)),
    !anyDuplicated(colnames(mat)),
    all(is.finite(mat)),
    all(mat >= 0)
  )
  
  before <- sum(
    model_genes %in% rownames(mat)
  )
  
  audit <- alias_map
  
  audit$cohort <- cohort
  audit$status <- NA_character_
  
  for (i in seq_len(nrow(alias_map))) {
    
    old <- alias_map$model_symbol[i]
    new <- alias_map$current_symbol[i]
    
    old_exists <- old %in% rownames(mat)
    new_exists <- new %in% rownames(mat)
    
    if (old_exists && new_exists) {
      
      stop(
        "Ambiguous aliases: ",
        old,
        " and ",
        new
      )
      
    } else if (old_exists) {
      
      audit$status[i] <-
        "Original model symbol present"
      
    } else if (new_exists) {
      
      rownames(mat)[
        rownames(mat) == new
      ] <- old
      
      audit$status[i] <-
        "Renamed to model symbol"
      
    } else {
      
      audit$status[i] <-
        "Not found"
    }
  }
  
  stopifnot(
    !anyDuplicated(rownames(mat))
  )
  
  missing <- setdiff(
    model_genes,
    rownames(mat)
  )
  
  after <- sum(
    model_genes %in% rownames(mat)
  )
  
  cat(
    "\n===== ",
    cohort,
    " MODEL GENE COVERAGE =====\n",
    sep = ""
  )
  
  cat("Before:", before, "\n")
  cat("After:", after, "\n")
  
  cat(
    "Coverage:",
    round(
      after / length(model_genes) * 100,
      2
    ),
    "%\n"
  )
  
  print(audit)
  
  cat("\nMissing genes:\n")
  print(missing)
  
  write.csv(
    audit,
    file.path(
      out_dir,
      paste0(
        cohort,
        "_Gene_Alias_Audit.csv"
      )
    ),
    row.names = FALSE
  )
  
  # Do not silently discard missing model genes
  
  if (length(missing) > 0) {
    
    stop(
      cohort,
      ": Missing model genes remain."
    )
  }
  
  saveRDS(
    mat,
    file.path(
      out_dir,
      paste0(
        cohort,
        "_TPM_harmonized.rds"
      )
    )
  )
  
  return(mat)
}

# ------------------------------------------------------------
# 6. Harmonize both cohorts
# ------------------------------------------------------------

tcga_harmonized <- harmonize_genes(
  tcga_tpm,
  "TCGA_CESC"
)

cgci_harmonized <- harmonize_genes(
  cgci_tpm,
  "CGCI"
)

# ------------------------------------------------------------
# 7. Final model feature coverage
# ------------------------------------------------------------

cat("\n===== FINAL MODEL FEATURE CHECK =====\n")

feature_genes <- sub(
  "__(pos|neg)$",
  "",
  rownames(W)
)

cat(
  "TCGA matched features:",
  sum(
    feature_genes %in%
      rownames(tcga_harmonized)
  ),
  "/",
  nrow(W),
  "\n"
)

cat(
  "CGCI matched features:",
  sum(
    feature_genes %in%
      rownames(cgci_harmonized)
  ),
  "/",
  nrow(W),
  "\n"
)

cat("\n===== GENE HARMONIZATION COMPLETED =====\n")
