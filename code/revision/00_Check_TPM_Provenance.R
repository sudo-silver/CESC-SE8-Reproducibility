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
# Check original TPM data and expression provenance
# ============================================================

project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")

stopifnot(dir.exists(project_dir))

# 1. Check essential files

paths <- c(
  
  Original_Expression = file.path(
    project_dir,
    "data/raw/TCGA_expression_matrix.tsv"
  ),
  
  Raw_TPM = file.path(
    project_dir,
    "data/raw/CESC_TPM_gene_by_sample.tsv"
  ),
  
  Original_S13 = file.path(
    project_dir,
    "data/processed/CESC_SE_original_S13.csv"
  ),
  
  Recomputed_SE = file.path(
    project_dir,
    "data/processed/CESC_SE_recomputed_from_TPM.csv"
  ),
  
  Recomputed_QC = file.path(
    project_dir,
    "results/tables/CESC_SE_recomputed_QC.csv"
  ),
  
  SE_Comparison = file.path(
    project_dir,
    "results/tables/Recomputed_vs_original_S13_correlations.csv"
  )
  
)

file_check <- data.frame(
  File = names(paths),
  Exists = file.exists(paths),
  Size_MB = round(
    file.info(paths)$size / 1024^2,
    2
  ),
  Modified = file.info(paths)$mtime,
  Path = unname(paths)
)

cat("\n===== ESSENTIAL FILE CHECK =====\n")

print(
  file_check,
  row.names = FALSE
)

# 2. Search for TPM and expression files

all_files <- list.files(
  project_dir,
  recursive = TRUE,
  full.names = TRUE
)

# Exclude current revision files

all_files <- all_files[
  !grepl(
    "/R1_Revision/",
    all_files,
    ignore.case = TRUE
  )
]

candidate_files <- all_files[
  grepl(
    "TPM|FPKM|RSEM|expression|STAR|SummarizedExperiment",
    basename(all_files),
    ignore.case = TRUE
  )
]

cat("\n===== CANDIDATE EXPRESSION FILES =====\n")

if (length(candidate_files) > 0) {
  
  print(
    data.frame(
      File = candidate_files,
      Size_MB = round(
        file.info(candidate_files)$size / 1024^2,
        2
      )
    ),
    row.names = FALSE
  )
  
} else {
  
  cat("No candidate expression files found.\n")
  
}

# 3. Search old scripts for expression provenance

script_files <- all_files[
  grepl(
    "\\.R$|README.*\\.md$",
    all_files,
    ignore.case = TRUE
  )
]

cat("\n===== EXPRESSION PROVENANCE REFERENCES =====\n")

pattern <- paste(
  c(
    "TCGA_expression_matrix\\.tsv",
    "CESC_TPM_gene_by_sample\\.tsv",
    "tpm_unstrand",
    "FPKM",
    "RSEM",
    "Xena"
  ),
  collapse = "|"
)

for (f in script_files) {
  
  lines <- tryCatch(
    readLines(f, warn = FALSE),
    error = function(e) character(0)
  )
  
  hits <- grep(
    pattern,
    lines,
    ignore.case = TRUE
  )
  
  if (length(hits) > 0) {
    
    cat("\nFILE:", f, "\n")
    
    for (i in hits) {
      
      cat(
        "Line", i, ":",
        lines[i],
        "\n"
      )
      
    }
  }
}

# 4. Inspect TPM matrix if present

if (file.exists(paths["Raw_TPM"])) {
  
  cat("\n===== RAW TPM MATRIX CHECK =====\n")
  
  tpm_data <- read.delim(
    paths["Raw_TPM"],
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  cat("\nMatrix dimensions:\n")
  print(dim(tpm_data))
  
  tpm_matrix <- as.matrix(
    tpm_data[, -1, drop = FALSE]
  )
  
  if (is.numeric(tpm_matrix)) {
    
    cat("\nExpression range:\n")
    
    print(
      range(
        tpm_matrix,
        na.rm = TRUE
      )
    )
    
    cat("\nColumn sums:\n")
    
    print(
      summary(
        colSums(tpm_matrix, na.rm = TRUE)
      )
    )
    
    cat("\nMissing values:\n")
    print(sum(is.na(tpm_matrix)))
    
  } else {
    
    cat("Warning: non-numeric expression values.\n")
    
  }
  
} else {
  
  cat("\nExpected raw TPM file is missing.\n")
  
}

cat("\n===== TPM CHECK COMPLETED =====\n")
