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
# Fast Xena expression source verification
# ============================================================

library(UCSCXenaTools)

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

# 1. Read original expression matrix

original <- read.delim(
  file.path(
    project_dir,
    "data/raw/TCGA_expression_matrix.tsv"
  ),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

genes <- toupper(
  trimws(as.character(original[[1]]))
)

normalize_sample <- function(x) {
  
  toupper(
    gsub("\\.", "-", trimws(x))
  )
}

local_samples <- normalize_sample(
  names(original)[-1]
)

# 2. Select representative genes

test_genes <- c(
  "CD8A",
  "GZMB",
  "GZMA",
  "PRF1",
  "CD3D",
  "CD3E",
  "TP53",
  "ACTB",
  "GAPDH",
  "EPCAM",
  "KRT19",
  "VIM",
  "CHIT1",
  "GNG8",
  "GTSF1L",
  "PLA2G2D"
)

test_genes <- test_genes[
  sapply(
    test_genes,
    function(g) sum(genes == g, na.rm = TRUE)
  ) == 1
]

# 3. Xena dataset information

host <- "https://tcga.xenahubs.net"

dataset <- "TCGA.CESC.sampleMap/HiSeqV2"

# 4. Retrieve only the sample ID list

remote_samples <- as.character(
  unlist(
    fetch_dataset_samples(host, dataset)
  )
)

remote_normalized <- normalize_sample(
  remote_samples
)

stopifnot(!anyDuplicated(local_samples))
stopifnot(!anyDuplicated(remote_normalized))

matched <- intersect(
  local_samples,
  remote_normalized
)

cat("\n===== MATCHED SAMPLE IDS =====\n")

print(length(matched))

stopifnot(length(matched) >= 12)

# Select 12 samples at different positions

test_samples <- matched[
  round(
    seq(
      1,
      length(matched),
      length.out = 12
    )
  )
]

remote_ids <- remote_samples[
  match(test_samples, remote_normalized)
]

# 5. Query selected expression values

cat("\n===== FETCHING SELECTED VALUES =====\n")

reference <- fetch_dense_values(
  
  host = host,
  
  dataset = dataset,
  
  identifiers = test_genes,
  
  samples = remote_ids,
  
  check = FALSE,
  
  use_probeMap = FALSE,
  
  time_limit = 120
  
)

reference <- as.matrix(reference)

# 6. Match local expression values

local_mat <- as.matrix(
  
  original[
    match(test_genes, genes),
    match(test_samples, local_samples) + 1,
    drop = FALSE
  ]
  
)

rownames(local_mat) <- test_genes
colnames(local_mat) <- remote_ids

stopifnot(
  all(test_genes %in% rownames(reference)),
  all(remote_ids %in% colnames(reference))
)

reference <- reference[
  test_genes,
  remote_ids,
  drop = FALSE
]

# 7. Compare actual values

valid <- is.finite(local_mat) &
  is.finite(reference)

stopifnot(any(valid))

difference <- abs(
  local_mat[valid] - reference[valid]
)

result <- data.frame(
  
  Genes_checked = length(test_genes),
  
  Samples_checked = length(test_samples),
  
  Expected_values = length(local_mat),
  
  Compared_values = sum(valid),
  
  Max_absolute_difference = max(difference),
  
  Mean_absolute_difference = mean(difference),
  
  Match_percent = mean(
    difference <= 1e-4
  ) * 100
  
)

cat("\n===== FAST SOURCE CHECK RESULTS =====\n")

print(
  result,
  row.names = FALSE
)

write.csv(
  result,
  file.path(
    out_dir,
    "Fast_Xena_Source_Check.csv"
  ),
  row.names = FALSE
)

write.csv(
  local_mat,
  file.path(
    out_dir,
    "Fast_Check_Local_Values.csv"
  )
)

write.csv(
  reference,
  file.path(
    out_dir,
    "Fast_Check_Xena_Values.csv"
  )
)

cat("\n===== CHECK COMPLETED =====\n")
