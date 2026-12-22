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
# 06_R1_Download_TCGA_CESC_TPM.R
# Download GDC STAR-Counts expression files
# ============================================================

project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")

query_dir <- file.path(
  project_dir,
  "R1_Revision/04_Results/TCGA_TPM_Query"
)

data_dir <- file.path(
  project_dir,
  "R1_Revision/02_Data/TCGA_CESC_GDC_TPM"
)

raw_dir <- file.path(
  data_dir,
  "GDC_Raw"
)

dir.create(
  raw_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ============================================================
# 1. Read previous GDC query metadata
# ============================================================

meta_file <- file.path(
  query_dir,
  "TCGA_CESC_STAR_Counts_Metadata.csv"
)

stopifnot(file.exists(meta_file))

meta <- read.csv(
  meta_file,
  stringsAsFactors = FALSE
)

stopifnot(
  !anyDuplicated(meta$file_id),
  all(meta$sample_type == "Primary Tumor")
)

meta$patient_id <- substr(
  meta$cases,
  1,
  12
)

stopifnot(
  !anyDuplicated(meta$patient_id)
)

# ============================================================
# 2. Check overlap with original 291 patients
# ============================================================

clinical <- read.csv(
  file.path(
    project_dir,
    "data/processed/CESC_SE_clinical_merged_patient_level.csv"
  ),
  stringsAsFactors = FALSE
)

clinical_ids <- unique(
  substr(
    toupper(
      gsub("\\.", "-", clinical$patient_id)
    ),
    1,
    12
  )
)

matched <- intersect(
  meta$patient_id,
  clinical_ids
)

cat("\n===== PATIENT MATCHING =====\n")

cat("GDC patients:", nrow(meta), "\n")

cat(
  "Original clinical patients:",
  length(clinical_ids),
  "\n"
)

cat(
  "Matched patients:",
  length(matched),
  "\n"
)

# ============================================================
# 3. Obtain official GDC manifest
# ============================================================

library(httr)

manifest_file <- file.path(
  data_dir,
  "TCGA_CESC_GDC_manifest.txt"
)

if (!file.exists(manifest_file)) {
  
  response <- POST(
    
    url = "https://api.gdc.cancer.gov/manifest",
    
    body = list(
      ids = as.character(meta$file_id)
    ),
    
    encode = "json",
    
    timeout(120)
    
  )
  
  stop_for_status(response)
  
  manifest_text <- content(
    response,
    as = "text",
    encoding = "UTF-8"
  )
  
  writeLines(
    manifest_text,
    manifest_file
  )
  
}

manifest <- read.delim(
  manifest_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

stopifnot(
  all(
    c("id", "filename", "md5", "size") %in%
      names(manifest)
  )
)

stopifnot(
  setequal(manifest$id, meta$file_id),
  !anyDuplicated(manifest$id)
)

manifest <- manifest[
  match(meta$file_id, manifest$id),
]

stopifnot(
  identical(
    as.character(manifest$filename),
    as.character(meta$file_name)
  ),
  all(
    as.numeric(manifest$size) == 
      as.numeric(meta$file_size)
  )
)

cat("\n===== MANIFEST CHECK =====\n")

cat(
  "Number of files:",
  nrow(manifest),
  "\n"
)

cat(
  "Total size in GB:",
  round(
    sum(manifest$size) / 1024^3,
    2
  ),
  "\n"
)

# ============================================================
# 4. Create manifest for 5 test files
# ============================================================

test_index <- head(
  which(meta$patient_id %in% matched),
  5
)

stopifnot(length(test_index) == 5)

test_manifest <- file.path(
  data_dir,
  "TCGA_CESC_GDC_test5_manifest.txt"
)

write.table(
  
  manifest[test_index, ],
  
  test_manifest,
  
  sep = "\t",
  
  quote = FALSE,
  
  row.names = FALSE
  
)

# ============================================================
# 5. Select GDC client
# ============================================================

if (
  !exists("gdc_client") ||
  !file.exists(gdc_client)
) {
  
  cat("\nPlease select gdc-client.exe\n")
  
  gdc_client <- file.choose()
  
}

stopifnot(file.exists(gdc_client))

# ============================================================
# 6. Test or complete download
# ============================================================

# First run: FALSE
# After successful test: TRUE

download_all <- TRUE

selected_manifest <- if (download_all) {
  
  manifest_file
  
} else {
  
  test_manifest
  
}

cat("\n===== STARTING DOWNLOAD =====\n")

print(selected_manifest)

status <- system2(
  
  command = gdc_client,
  
  args = c(
    
    "download",
    
    "-m", shQuote(selected_manifest),
    
    "-d", shQuote(raw_dir),
    
    "-n", "4"
    
  )
  
)

cat("\n===== DOWNLOAD EXIT STATUS =====\n")

print(status)

if (status != 0) {
  
  warning(
    "Download interrupted or failed. ",
    "Run the same script again to continue."
  )
  
}

# ============================================================
# 7. Check downloaded files
# ============================================================

expected_paths <- file.path(
  raw_dir,
  meta$file_id,
  meta$file_name
)

exists_check <- file.exists(expected_paths)

size_check <- rep(
  FALSE,
  nrow(meta)
)

size_check[exists_check] <- (
  file.info(
    expected_paths[exists_check]
  )$size ==
    meta$file_size[exists_check]
)

download_check <- data.frame(
  
  patient_id = meta$patient_id,
  
  file_id = meta$file_id,
  
  file_name = meta$file_name,
  
  Exists = exists_check,
  
  Size_correct = size_check
  
)

write.csv(
  download_check,
  file.path(
    data_dir,
    "TCGA_CESC_TPM_Download_Check.csv"
  ),
  row.names = FALSE
)

cat("\n===== DOWNLOAD CHECK =====\n")

cat(
  "Expected files:",
  nrow(meta),
  "\n"
)

cat(
  "Downloaded files:",
  sum(exists_check),
  "\n"
)

cat(
  "Correct file sizes:",
  sum(size_check),
  "\n"
)

cat("\nDownload directory:\n")

print(raw_dir)
