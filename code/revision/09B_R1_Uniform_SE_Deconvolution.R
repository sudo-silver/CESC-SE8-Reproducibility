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
# 09B_R1_Uniform_SE_Deconvolution.R
#
# Recompute spatial ecotype abundances in:
# 1. TCGA-CESC (n = 304)
# 2. CGCI official discovery cohort (n = 118)
#
# Identical pretrained model and parameters
# ============================================================

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------
# 1. Define paths
# ------------------------------------------------------------

project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")

revision_dir <- file.path(
  project_dir,
  "R1_Revision"
)

data_dir <- file.path(
  revision_dir,
  "02_Data"
)

out_dir <- file.path(
  revision_dir,
  "02_Data",
  "Uniform_SE_Deconvolution"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

model_file <- file.path(
  data_dir,
  "Models",
  "SE_deconvolution_model.rds"
)

tcga_file <- file.path(
  data_dir,
  "Harmonized_TPM",
  "TCGA_CESC_TPM_harmonized.rds"
)

cgci_file <- file.path(
  data_dir,
  "Harmonized_TPM",
  "CGCI_TPM_harmonized.rds"
)

clinical_file <- file.path(
  data_dir,
  "CGCI_Official_Discovery",
  "CGCI_Official_Discovery_Clinical.csv"
)

input_files <- c(
  model_file,
  tcga_file,
  cgci_file,
  clinical_file
)

cat("\n===== INPUT FILE CHECK =====\n")

print(
  data.frame(
    File = basename(input_files),
    Exists = file.exists(input_files)
  )
)

stopifnot(
  all(file.exists(input_files))
)

# ------------------------------------------------------------
# 2. Check SpatialEcoTyper package
# ------------------------------------------------------------

pkg_candidates <- c(
  "SpatialEcoTyper",
  "spatialecotyper"
)

available_pkgs <- pkg_candidates[
  vapply(
    pkg_candidates,
    requireNamespace,
    FUN.VALUE = logical(1),
    quietly = TRUE
  )
]

if (length(available_pkgs) == 0) {
  stop("SpatialEcoTyper package is not installed.")
}

pkg_versions <- vapply(
  available_pkgs,
  function(p) {
    as.character(packageVersion(p))
  },
  FUN.VALUE = character(1)
)

selected <- which(pkg_versions == "1.0.3")

if (length(selected) == 0) {
  stop("Expected SpatialEcoTyper version 1.0.3.")
}

pkg <- available_pkgs[selected[1]]

deconv_fun <- getExportedValue(
  pkg,
  "DeconvoluteSE"
)

required_args <- c(
  "dat",
  "scale",
  "W",
  "nsample.per.run",
  "sum2one",
  "ncores"
)

stopifnot(
  all(
    required_args %in%
      names(formals(deconv_fun))
  )
)

cat("\n===== SOFTWARE VERSION =====\n")

cat("Package:", pkg, "\n")

print(packageVersion(pkg))

print(formals(deconv_fun))

# ------------------------------------------------------------
# 3. Read and verify the pretrained model
# ------------------------------------------------------------

W <- readRDS(model_file)

expected_se <- c(
  "NonSE",
  paste0("SE", 1:9)
)

model_md5 <- unname(
  tools::md5sum(model_file)
)

expected_md5 <- 
  "d2f3dc115b60927a16a9c6795e662258"

stopifnot(
  is.matrix(W),
  is.numeric(W),
  identical(dim(W), c(500L, 10L)),
  !anyDuplicated(rownames(W)),
  setequal(colnames(W), expected_se),
  all(is.finite(W)),
  all(W >= 0),
  identical(model_md5, expected_md5)
)

model_genes <- unique(
  sub(
    "__(pos|neg)$",
    "",
    rownames(W)
  )
)

cat("\n===== MODEL CHECK =====\n")

print(dim(W))

print(colnames(W))

cat("Model MD5:", model_md5, "\n")

cat(
  "Unique model genes:",
  length(model_genes),
  "\n"
)

# ------------------------------------------------------------
# 4. Record analysis parameters
# ------------------------------------------------------------

params <- data.frame(
  
  Parameter = c(
    "Package",
    "Package_version",
    "Model_MD5",
    "Input_expression",
    "Scale",
    "Sum2one",
    "Nsample_per_run",
    "Ncores",
    "Random_seed",
    "Standardization",
    "TCGA_expected_n",
    "CGCI_expected_n"
  ),
  
  Value = c(
    pkg,
    as.character(packageVersion(pkg)),
    model_md5,
    "Untransformed TPM",
    "TRUE",
    "TRUE",
    "500",
    "1",
    "20260614",
    "Within each cohort separately",
    "304",
    "118"
  )
)

write.csv(
  params,
  file.path(
    out_dir,
    "SE_Deconvolution_Parameters.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    File = input_files,
    MD5 = unname(
      tools::md5sum(input_files)
    )
  ),
  file.path(
    out_dir,
    "SE_Deconvolution_Input_MD5.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Read official CGCI patient IDs
# ------------------------------------------------------------

cgci_clinical <- read.csv(
  clinical_file,
  check.names = FALSE
)

stopifnot(
  "sample" %in% names(cgci_clinical),
  nrow(cgci_clinical) == 118,
  !anyDuplicated(cgci_clinical$sample)
)

normalize_id <- function(x) {
  
  toupper(
    trimws(
      gsub(".", "-", x, fixed = TRUE)
    )
  )
}

# ------------------------------------------------------------
# 6. Define the deconvolution function
# ------------------------------------------------------------

run_deconvolution <- function(
    input_file,
    cohort,
    expected_n
) {
  
  cat(
    "\n===== STARTING ",
    cohort,
    " DECONVOLUTION =====\n",
    sep = ""
  )
  
  expr <- readRDS(input_file)
  
  # A. Input matrix verification
  
  stopifnot(
    is.matrix(expr),
    is.numeric(expr),
    ncol(expr) == expected_n,
    !is.null(rownames(expr)),
    !is.null(colnames(expr)),
    !anyDuplicated(rownames(expr)),
    !anyDuplicated(colnames(expr)),
    all(is.finite(expr)),
    all(expr >= 0)
  )
  
  sample_ids <- colnames(expr)
  
  if (cohort == "TCGA_CESC") {
    
    patient_ids <- substr(
      normalize_id(sample_ids),
      1,
      12
    )
    
    stopifnot(
      all(
        grepl(
          "^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$",
          patient_ids
        )
      ),
      !anyDuplicated(patient_ids)
    )
    
  } else if (cohort == "CGCI") {
    
    patient_ids <- normalize_id(
      sample_ids
    )
    
    stopifnot(
      !anyDuplicated(patient_ids),
      setequal(
        patient_ids,
        normalize_id(
          cgci_clinical$sample
        )
      )
    )
  }
  
  cat("\nInput dimensions:\n")
  print(dim(expr))
  
  cat("\nInput TPM range:\n")
  print(range(expr))
  
  cat("\nInput TPM column sums:\n")
  print(summary(colSums(expr)))
  
  # B. Model gene coverage
  
  missing <- setdiff(
    model_genes,
    rownames(expr)
  )
  
  if (length(missing) > 0) {
    
    print(missing)
    
    stop(
      cohort,
      ": Missing model genes."
    )
  }
  
  cat(
    "\nMatched model genes:",
    length(model_genes),
    "/",
    length(model_genes),
    "\n"
  )
  
  # C. Check variation of model genes
  
  model_gene_sd <- apply(
    expr[
      model_genes,
      ,
      drop = FALSE
    ],
    1,
    sd
  )
  
  constant_genes <- names(
    model_gene_sd
  )[
    !is.finite(model_gene_sd) |
      model_gene_sd == 0
  ]
  
  if (length(constant_genes) > 0) {
    
    cat(
      "\nConstant model genes:\n"
    )
    
    print(constant_genes)
    
    stop(
      "Check constant model genes before proceeding."
    )
  }
  
  # D. Run official SpatialEcoTyper function
  #
  # Do not manually log-transform, Z-score,
  # or construct signed gene features.
  
  set.seed(20260614)
  
  start_time <- Sys.time()
  
  result <- deconv_fun(
    dat = expr,
    scale = TRUE,
    W = W,
    nsample.per.run = 500,
    sum2one = TRUE,
    ncores = 1
  )
  
  end_time <- Sys.time()
  
  # Save the original function output
  
  saveRDS(
    result,
    file.path(
      out_dir,
      paste0(
        cohort,
        "_Raw_Deconvolution_Output.rds"
      )
    )
  )
  
  # E. Check output orientation
  
  se_mat <- as.matrix(result)
  
  if (
    nrow(se_mat) == 10 &&
    ncol(se_mat) == expected_n &&
    setequal(
      tolower(rownames(se_mat)),
      tolower(expected_se)
    )
  ) {
    se_mat <- t(se_mat)
  }
  
  stopifnot(
    is.numeric(se_mat),
    nrow(se_mat) == expected_n,
    ncol(se_mat) == 10,
    !is.null(rownames(se_mat)),
    !is.null(colnames(se_mat))
  )
  
  se_index <- match(
    tolower(expected_se),
    tolower(colnames(se_mat))
  )
  
  stopifnot(
    !anyNA(se_index),
    !anyDuplicated(se_index),
    !anyDuplicated(
      normalize_id(
        rownames(se_mat)
      )
    )
  )
  
  se_mat <- se_mat[
    ,
    se_index,
    drop = FALSE
  ]
  
  colnames(se_mat) <- expected_se
  
  # F. Match output to original sample IDs
  
  sample_index <- match(
    normalize_id(sample_ids),
    normalize_id(rownames(se_mat))
  )
  
  stopifnot(
    !anyNA(sample_index),
    !anyDuplicated(sample_index)
  )
  
  se_mat <- se_mat[
    sample_index,
    ,
    drop = FALSE
  ]
  
  rownames(se_mat) <- sample_ids
  
  stopifnot(
    all(is.finite(se_mat))
  )
  
  # G. Quality control
  
  qc <- data.frame(
    
    Sample = sample_ids,
    
    patient_id = patient_ids,
    
    Total_fraction = rowSums(
      se_mat
    ),
    
    Minimum_fraction = apply(
      se_mat,
      1,
      min
    ),
    
    Maximum_fraction = apply(
      se_mat,
      1,
      max
    )
  )
  
  qc$Sum_pass <- abs(
    qc$Total_fraction - 1
  ) <= 1e-4
  
  qc$Range_pass <-
    qc$Minimum_fraction >= -1e-8 &
    qc$Maximum_fraction <= 1 + 1e-8
  
  qc$QC_pass <-
    qc$Sum_pass &
    qc$Range_pass
  
  cat("\n===== ", cohort,
      " OUTPUT QC =====\n", sep = "")
  
  cat("Output dimensions:\n")
  print(dim(se_mat))
  
  cat("\nFraction range:\n")
  print(range(se_mat))
  
  cat("\nRow sum distribution:\n")
  print(summary(qc$Total_fraction))
  
  cat("\nQC passed:\n")
  print(table(qc$QC_pass))
  
  write.csv(
    qc,
    file.path(
      out_dir,
      paste0(
        cohort,
        "_SE_Deconvolution_QC.csv"
      )
    ),
    row.names = FALSE
  )
  
  stopifnot(
    all(qc$QC_pass)
  )
  
  # H. Final patient-level abundance table
  
  final <- data.frame(
    Sample = sample_ids,
    patient_id = patient_ids,
    se_mat,
    check.names = FALSE,
    row.names = NULL
  )
  
  write.csv(
    final,
    file.path(
      out_dir,
      paste0(
        cohort,
        "_SE_recomputed_from_TPM.csv"
      )
    ),
    row.names = FALSE
  )
  
  saveRDS(
    final,
    file.path(
      out_dir,
      paste0(
        cohort,
        "_SE_recomputed_from_TPM.rds"
      )
    )
  )
  
  # I. Component distribution summary
  
  component_summary <- data.frame(
    
    SE = expected_se,
    
    Minimum = apply(
      se_mat,
      2,
      min
    ),
    
    Median = apply(
      se_mat,
      2,
      median
    ),
    
    Mean = colMeans(
      se_mat
    ),
    
    SD = apply(
      se_mat,
      2,
      sd
    ),
    
    Maximum = apply(
      se_mat,
      2,
      max
    ),
    
    Zero_percent = colMeans(
      se_mat == 0
    ) * 100
  )
  
  write.csv(
    component_summary,
    file.path(
      out_dir,
      paste0(
        cohort,
        "_SE_Distribution_Summary.csv"
      )
    ),
    row.names = FALSE
  )
  
  cat(
    "\n===== ",
    cohort,
    " SE8 SUMMARY =====\n",
    sep = ""
  )
  
  print(
    summary(final$SE8)
  )
  
  cat(
    "SE8 SD:",
    sd(final$SE8),
    "\n"
  )
  
  cat(
    "SE8 zero values:",
    sum(final$SE8 == 0),
    "\n"
  )
  
  cat("\nFirst five patients:\n")
  
  print(
    head(final, 5)
  )
  
  cat("\nRuntime:\n")
  
  print(
    difftime(
      end_time,
      start_time,
      units = "mins"
    )
  )
  
  cat(
    "\n===== ",
    cohort,
    " COMPLETED =====\n",
    sep = ""
  )
  
  return(final)
}

# ------------------------------------------------------------
# 7. TCGA-CESC deconvolution
# ------------------------------------------------------------

tcga_se <- run_deconvolution(
  input_file = tcga_file,
  cohort = "TCGA_CESC",
  expected_n = 304
)

gc()

# ------------------------------------------------------------
# 8. CGCI deconvolution
# ------------------------------------------------------------

cgci_se <- run_deconvolution(
  input_file = cgci_file,
  cohort = "CGCI",
  expected_n = 118
)

gc()

# ------------------------------------------------------------
# 9. Final cohort summary
# ------------------------------------------------------------

final_summary <- data.frame(
  
  Cohort = c(
    "TCGA_CESC",
    "CGCI"
  ),
  
  Patients = c(
    nrow(tcga_se),
    nrow(cgci_se)
  ),
  
  SE8_Median = c(
    median(tcga_se$SE8),
    median(cgci_se$SE8)
  ),
  
  SE8_Mean = c(
    mean(tcga_se$SE8),
    mean(cgci_se$SE8)
  ),
  
  SE8_SD = c(
    sd(tcga_se$SE8),
    sd(cgci_se$SE8)
  ),
  
  SE8_Zero_n = c(
    sum(tcga_se$SE8 == 0),
    sum(cgci_se$SE8 == 0)
  )
)

write.csv(
  final_summary,
  file.path(
    out_dir,
    "Uniform_SE_Deconvolution_Summary.csv"
  ),
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(
    out_dir,
    "R_SessionInfo.txt"
  )
)

cat("\n===== FINAL DECONVOLUTION SUMMARY =====\n")

print(final_summary)

cat("\nOutput directory:\n")

print(out_dir)

cat("\nOutput files:\n")

print(list.files(out_dir))

cat(
  "\n===== UNIFORM SE DECONVOLUTION COMPLETED =====\n"
)
