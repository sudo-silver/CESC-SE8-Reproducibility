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
# 00C_Query_TCGA_CESC_TPM.R
# Purpose: Query TCGA-CESC primary tumor RNA-seq data
# ============================================================

project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")

out_dir <- file.path(
  project_dir,
  "R1_Revision/04_Results/TCGA_TPM_Query"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 1. Set CRAN mirror
# ============================================================

options(
  repos = c(
    CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"
  )
)

options(timeout = 600)

# ============================================================
# 2. Check and install packages
# ============================================================

if (!requireNamespace(
  "BiocManager",
  quietly = TRUE
)) {
  
  install.packages("BiocManager")
  
}

if (!requireNamespace(
  "TCGAbiolinks",
  quietly = TRUE
)) {
  
  BiocManager::install(
    "TCGAbiolinks",
    update = FALSE,
    ask = FALSE
  )
  
}

library(TCGAbiolinks)

# ============================================================
# 3. Query TCGA-CESC primary tumor expression data
# ============================================================

cat("\n===== QUERYING GDC =====\n")

query <- GDCquery(
  
  project = "TCGA-CESC",
  
  data.category = "Transcriptome Profiling",
  
  data.type = "Gene Expression Quantification",
  
  workflow.type = "STAR - Counts",
  
  sample.type = "Primary Tumor"
  
)

# ============================================================
# 4. Inspect query results
# ============================================================

query_results <- getResults(query)

cat("\n===== TCGA-CESC GDC QUERY =====\n")

cat("\nNumber of records:\n")

print(nrow(query_results))

cat("\nAvailable columns:\n")

print(names(query_results))

candidate_cols <- intersect(
  
  c(
    "file_id",
    "file_name",
    "cases",
    "sample_type",
    "file_size",
    "workflow_type"
  ),
  
  names(query_results)
  
)

cat("\nFirst records:\n")

print(
  head(
    query_results[
      ,
      candidate_cols,
      drop = FALSE
    ]
  )
)

# ============================================================
# 5. Check overlap with original clinical cohort
# ============================================================

clinical_file <- file.path(
  project_dir,
  "data/processed/CESC_SE_clinical_merged_patient_level.csv"
)

clinical <- read.csv(
  clinical_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat("\n===== ORIGINAL CLINICAL COHORT =====\n")

cat("Number of original clinical records:\n")

print(nrow(clinical))

if (
  "cases" %in% names(query_results) &&
  "patient_id" %in% names(clinical)
) {
  
  case_ids <- as.character(query_results$cases)
  
  valid_barcode <- grepl(
    "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}",
    toupper(case_ids)
  )
  
  if (any(valid_barcode)) {
    
    gdc_patients <- unique(
      substr(
        toupper(case_ids[valid_barcode]),
        1,
        12
      )
    )
    
    clinical_patients <- unique(
      substr(
        toupper(
          as.character(clinical$patient_id)
        ),
        1,
        12
      )
    )
    
    matched_patients <- intersect(
      gdc_patients,
      clinical_patients
    )
    
    cat("\nUnique GDC patients:\n")
    print(length(gdc_patients))
    
    cat("\nMatched original clinical patients:\n")
    print(length(matched_patients))
    
  } else {
    
    cat(
      "\nPatient barcodes require further inspection.\n"
    )
    
  }
  
}

# ============================================================
# 6. Save query object
# ============================================================

saveRDS(
  
  query,
  
  file.path(
    out_dir,
    "TCGA_CESC_STAR_Counts_Query.rds"
  )
  
)

# Save selected metadata

if (length(candidate_cols) > 0) {
  
  metadata <- query_results[
    ,
    candidate_cols,
    drop = FALSE
  ]
  
  metadata[] <- lapply(
    metadata,
    function(x) {
      
      if (is.list(x)) {
        
        vapply(
          x,
          function(y) {
            paste(y, collapse = ";")
          },
          character(1)
        )
        
      } else {
        
        x
        
      }
    }
  )
  
  write.csv(
    
    metadata,
    
    file.path(
      out_dir,
      "TCGA_CESC_STAR_Counts_Metadata.csv"
    ),
    
    row.names = FALSE
    
  )
  
}

cat("\n===== QUERY COMPLETED =====\n")

cat("\nResults saved to:\n")

print(out_dir)
