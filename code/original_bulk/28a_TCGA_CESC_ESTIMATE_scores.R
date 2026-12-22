# CESC SE8 analysis; run in a separate local project.
local({
  p <- Sys.getenv('CESC_PROJECT_ROOT', unset='')
  if (!nzchar(p) || !dir.exists(p) ||
      !identical(Sys.getenv('CESC_REPO_EXECUTION_APPROVED'), 'YES_ISOLATED_REPRODUCTION'))
    stop('Set an approved isolated project root.')
  p <- normalizePath(p,winslash='/',mustWork=TRUE)
  mark <- file.path(p,'.CESC_REPRODUCTION_ROOT')
  if (!file.exists(mark) || !identical(readLines(mark,warn=FALSE),'CESC ISOLATED REPRODUCTION ONLY'))
    stop('Missing isolated-root marker.')
  setwd(p)
})

rm(list = ls())

setwd(Sys.getenv("CESC_PROJECT_ROOT"))

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(readr)
  library(tibble)
  library(stringr)
  library(estimate)
})

dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "results/estimate",
  recursive = TRUE,
  showWarnings = FALSE
)

# -------------------------------------------------------------------------
# 1. Input files
# -------------------------------------------------------------------------
expression_candidates <- c(
  "data/raw/TCGA_expression_matrix.tsv",
  "data/processed/TCGA_expression_matrix.tsv",
  "TCGA_expression_matrix.tsv"
)

expression_file <- expression_candidates[
  file.exists(expression_candidates)
][1]

if (is.na(expression_file)) {
  stop(
    paste0(
      "TCGA expression matrix was not found.\nExpected one of:\n",
      paste(expression_candidates, collapse = "\n")
    )
  )
}

clinical_candidates <- c(
  "data/processed/CESC_SE_clinical_merged_patient_level.csv",
  "data/CESC_SE_clinical_merged_patient_level.csv",
  "CESC_SE_clinical_merged_patient_level.csv"
)

clinical_file <- clinical_candidates[
  file.exists(clinical_candidates)
][1]

# -------------------------------------------------------------------------
# 2. Read and audit the expression matrix
# -------------------------------------------------------------------------
expr_dt <- fread(
  expression_file,
  check.names = FALSE,
  data.table = TRUE
)

if (ncol(expr_dt) < 3) {
  stop("Expression matrix has too few columns.")
}

gene_column <- names(expr_dt)[1]

if (gene_column != "Gene") {
  warning(
    paste(
      "The first column is named",
      gene_column,
      "rather than Gene. It will still be used as the gene-symbol column."
    )
  )
}

setnames(
  expr_dt,
  old = gene_column,
  new = "Gene"
)

expr_dt[
  ,
  Gene := trimws(
    as.character(Gene)
  )
]

expr_dt <- expr_dt[
  !is.na(Gene) &
    Gene != ""
]

sample_columns <- setdiff(
  names(expr_dt),
  "Gene"
)

for (column_name in sample_columns) {
  set(
    expr_dt,
    j = column_name,
    value = suppressWarnings(
      as.numeric(
        expr_dt[[column_name]]
      )
    )
  )
}

expression_matrix <- as.matrix(
  expr_dt[
    ,
    ..sample_columns
  ]
)

storage.mode(
  expression_matrix
) <- "numeric"

if (anyNA(expression_matrix)) {
  stop(
    paste(
      "Expression matrix contains",
      sum(is.na(expression_matrix)),
      "missing or non-numeric values."
    )
  )
}

if (any(expression_matrix < 0)) {
  stop(
    "Negative expression values were found. Do not run ESTIMATE until the transformation is verified."
  )
}

set.seed(20260620)

sampled_values <- sample(
  as.numeric(expression_matrix),
  size = min(
    100000,
    length(expression_matrix)
  ),
  replace = FALSE
)

integer_like_percentage <- 100 *
  mean(
    abs(
      sampled_values -
        round(sampled_values)
    ) < 1e-8
  )

expression_audit <- tibble(
  expression_file = expression_file,
  n_gene_rows_original = nrow(expr_dt),
  n_sample_columns_original = length(sample_columns),
  zero_percentage =
    100 *
    mean(expression_matrix == 0),
  integer_like_percentage =
    integer_like_percentage,
  minimum_value =
    min(expression_matrix),
  median_value =
    median(sampled_values),
  percentile_99 =
    unname(
      quantile(
        sampled_values,
        0.99
      )
    ),
  maximum_value =
    max(expression_matrix),
  inferred_scale =
    case_when(
      integer_like_percentage > 95 &
        max(expression_matrix) > 100 ~
        "Count-like; do not use this script without normalisation",

      integer_like_percentage < 50 &
        max(expression_matrix) <= 30 ~
        "Already normalised/log-like; do not log-transform again",

      TRUE ~
        "Ambiguous; verify source metadata before proceeding"
    )
)

print(
  expression_audit,
  n = Inf,
  width = Inf
)

if (
  expression_audit$inferred_scale !=
    "Already normalised/log-like; do not log-transform again"
) {
  stop(
    paste0(
      "Expression scale was not classified as already normalised/log-like.\n",
      "Inspect results/tables/TCGA_expression_matrix_audit_for_ESTIMATE.csv before proceeding."
    )
  )
}

write_csv(
  expression_audit,
  "results/tables/TCGA_expression_matrix_audit_for_ESTIMATE.csv"
)

cat("[1/7] Expression scale audit passed.\n")

# -------------------------------------------------------------------------
# 3. Sample-ID audit
# -------------------------------------------------------------------------
sample_audit <- tibble(
  expression_sample_id =
    sample_columns,
  sample_id_normalised =
    str_replace_all(
      expression_sample_id,
      "\\.",
      "-"
    ),
  patient_id =
    str_sub(
      sample_id_normalised,
      1,
      12
    ),
  sample_type_code =
    str_sub(
      sample_id_normalised,
      14,
      15
    )
) %>%
  mutate(
    is_primary_tumour =
      sample_type_code == "01"
  )

sample_type_summary <- sample_audit %>%
  count(
    sample_type_code,
    is_primary_tumour,
    name = "n_samples"
  ) %>%
  arrange(
    sample_type_code
  )

duplicate_patient_summary <- sample_audit %>%
  filter(
    is_primary_tumour
  ) %>%
  count(
    patient_id,
    name = "n_primary_samples"
  ) %>%
  filter(
    n_primary_samples > 1
  )

write_csv(
  sample_audit,
  "results/tables/TCGA_expression_sample_ID_audit.csv"
)

write_csv(
  sample_type_summary,
  "results/tables/TCGA_expression_sample_type_summary.csv"
)

write_csv(
  duplicate_patient_summary,
  "results/tables/TCGA_expression_duplicate_patient_audit.csv"
)

print(
  sample_type_summary,
  n = Inf,
  width = Inf
)

print(
  duplicate_patient_summary,
  n = Inf,
  width = Inf
)

primary_sample_ids <- sample_audit %>%
  filter(
    is_primary_tumour
  ) %>%
  pull(
    expression_sample_id
  )

if (length(primary_sample_ids) == 0) {
  stop("No TCGA primary tumour samples with sample-type code 01 were found.")
}

cat(
  "[2/7] Sample audit completed:",
  length(primary_sample_ids),
  "primary-tumour expression samples.\n"
)

# -------------------------------------------------------------------------
# 4. Collapse duplicated gene symbols on the existing log-like scale
# -------------------------------------------------------------------------
duplicate_gene_count <- sum(
  duplicated(
    expr_dt$Gene
  )
)

expr_primary_dt <- expr_dt[
  ,
  c(
    "Gene",
    primary_sample_ids
  ),
  with = FALSE
]

if (duplicate_gene_count > 0) {
  expr_primary_dt <- expr_primary_dt[
    ,
    lapply(
      .SD,
      mean,
      na.rm = TRUE
    ),
    by = Gene,
    .SDcols = primary_sample_ids
  ]
}

if (anyDuplicated(expr_primary_dt$Gene) > 0) {
  stop("Duplicated gene symbols remain after aggregation.")
}

gene_audit <- tibble(
  n_gene_rows_original =
    nrow(expr_dt),
  duplicated_gene_rows =
    duplicate_gene_count,
  n_unique_genes_for_ESTIMATE =
    nrow(expr_primary_dt)
)

write_csv(
  gene_audit,
  "results/tables/TCGA_ESTIMATE_gene_symbol_audit.csv"
)

print(
  gene_audit,
  n = Inf,
  width = Inf
)

cat("[3/7] Gene-symbol audit and duplicate handling completed.\n")

# -------------------------------------------------------------------------
# 5. Run ESTIMATE on the existing normalised/log-like RNA-seq matrix
# -------------------------------------------------------------------------
estimate_input_txt <-
  "results/estimate/TCGA_CESC_expression_for_ESTIMATE.txt"

estimate_common_gct <-
  "results/estimate/TCGA_CESC_ESTIMATE_common_genes.gct"

estimate_score_gct <-
  "results/estimate/TCGA_CESC_ESTIMATE_scores.gct"

fwrite(
  expr_primary_dt,
  file = estimate_input_txt,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

estimate::filterCommonGenes(
  input.f = estimate_input_txt,
  output.f = estimate_common_gct,
  id = "GeneSymbol"
)

estimate::estimateScore(
  input.ds = estimate_common_gct,
  output.ds = estimate_score_gct,
  platform = "illumina"
)

if (!file.exists(estimate_score_gct)) {
  stop("ESTIMATE score GCT file was not created.")
}

cat("[4/7] ESTIMATE scoring completed with platform = illumina.\n")

# -------------------------------------------------------------------------
# 6. Parse sample-level ESTIMATE scores
# -------------------------------------------------------------------------
score_gct <- read.delim(
  estimate_score_gct,
  header = TRUE,
  sep = "\t",
  skip = 2,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (ncol(score_gct) < 2) {
  stop("Parsed ESTIMATE score GCT has too few columns.")
}

score_matrix <- as.matrix(
  score_gct[
    ,
    -1,
    drop = FALSE
  ]
)

storage.mode(
  score_matrix
) <- "numeric"

required_score_rows <- c(
  "StromalScore",
  "ImmuneScore",
  "ESTIMATEScore"
)

missing_score_rows <- setdiff(
  required_score_rows,
  rownames(score_matrix)
)

if (length(missing_score_rows) > 0) {
  stop(
    paste(
      "ESTIMATE output is missing score rows:",
      paste(
        missing_score_rows,
        collapse = ", "
      )
    )
  )
}

estimate_scores_sample_level <- as.data.frame(
  t(
    score_matrix[
      required_score_rows,
      ,
      drop = FALSE
    ]
  )
) %>%
  rownames_to_column(
    "expression_sample_id"
  ) %>%
  as_tibble() %>%
  mutate(
    sample_id_normalised =
      str_replace_all(
        expression_sample_id,
        "\\.",
        "-"
      ),
    patient_id =
      str_sub(
        sample_id_normalised,
        1,
        12
      ),
    sample_type_code =
      str_sub(
        sample_id_normalised,
        14,
        15
      )
  ) %>%
  select(
    patient_id,
    expression_sample_id,
    sample_id_normalised,
    sample_type_code,
    StromalScore,
    ImmuneScore,
    ESTIMATEScore
  )

write_csv(
  estimate_scores_sample_level,
  "results/tables/TCGA_CESC_ESTIMATE_scores_sample_level.csv"
)

estimate_scores_patient_level <- estimate_scores_sample_level %>%
  filter(
    sample_type_code == "01"
  ) %>%
  group_by(
    patient_id
  ) %>%
  summarise(
    n_expression_samples =
      n(),
    StromalScore =
      mean(
        StromalScore,
        na.rm = TRUE
      ),
    ImmuneScore =
      mean(
        ImmuneScore,
        na.rm = TRUE
      ),
    ESTIMATEScore =
      mean(
        ESTIMATEScore,
        na.rm = TRUE
      ),
    .groups = "drop"
  )

write_csv(
  estimate_scores_patient_level,
  "results/tables/TCGA_CESC_ESTIMATE_scores_patient_level.csv"
)

score_summary <- estimate_scores_patient_level %>%
  summarise(
    n_patients = n(),
    StromalScore_min =
      min(StromalScore),
    StromalScore_median =
      median(StromalScore),
    StromalScore_max =
      max(StromalScore),
    ImmuneScore_min =
      min(ImmuneScore),
    ImmuneScore_median =
      median(ImmuneScore),
    ImmuneScore_max =
      max(ImmuneScore),
    ESTIMATEScore_min =
      min(ESTIMATEScore),
    ESTIMATEScore_median =
      median(ESTIMATEScore),
    ESTIMATEScore_max =
      max(ESTIMATEScore)
  )

write_csv(
  score_summary,
  "results/tables/TCGA_CESC_ESTIMATE_score_summary.csv"
)

print(
  score_summary,
  n = Inf,
  width = Inf
)

cat("[5/7] Sample- and patient-level ESTIMATE tables written.\n")

# -------------------------------------------------------------------------
# 7. Merge with the current patient-level SE8/clinical table when available
# -------------------------------------------------------------------------
if (!is.na(clinical_file)) {
  clinical_data <- read_csv(
    clinical_file,
    show_col_types = FALSE
  )

  if (!"patient_id" %in% names(clinical_data)) {
    stop(
      "The clinical file exists but does not contain patient_id."
    )
  }

  clinical_data <- clinical_data %>%
    mutate(
      patient_id =
        str_sub(
          str_replace_all(
            as.character(patient_id),
            "\\.",
            "-"
          ),
          1,
          12
        )
    )

  merged_data <- clinical_data %>%
    left_join(
      estimate_scores_patient_level,
      by = "patient_id"
    )

  write_csv(
    merged_data,
    "results/tables/TCGA_CESC_SE8_clinical_ESTIMATE_merged_patient_level.csv"
  )

  matching_audit <- tibble(
    clinical_patients =
      n_distinct(
        clinical_data$patient_id
      ),
    ESTIMATE_patients =
      n_distinct(
        estimate_scores_patient_level$patient_id
      ),
    matched_patients =
      sum(
        clinical_data$patient_id %in%
          estimate_scores_patient_level$patient_id
      ),
    clinical_without_ESTIMATE =
      sum(
        !clinical_data$patient_id %in%
          estimate_scores_patient_level$patient_id
      ),
    ESTIMATE_without_clinical =
      sum(
        !estimate_scores_patient_level$patient_id %in%
          clinical_data$patient_id
      )
  )

  write_csv(
    matching_audit,
    "results/tables/TCGA_CESC_ESTIMATE_clinical_matching_audit.csv"
  )

  print(
    matching_audit,
    n = Inf,
    width = Inf
  )

  if ("SE8" %in% names(merged_data)) {
    correlation_summary <- merged_data %>%
      filter(
        is.finite(SE8),
        is.finite(StromalScore),
        is.finite(ImmuneScore),
        is.finite(ESTIMATEScore)
      ) %>%
      summarise(
        n = n(),
        SE8_vs_Stromal_Spearman =
          cor(
            SE8,
            StromalScore,
            method = "spearman"
          ),
        SE8_vs_Immune_Spearman =
          cor(
            SE8,
            ImmuneScore,
            method = "spearman"
          ),
        SE8_vs_ESTIMATE_Spearman =
          cor(
            SE8,
            ESTIMATEScore,
            method = "spearman"
          ),
        SE8_vs_Stromal_Pearson =
          cor(
            SE8,
            StromalScore,
            method = "pearson"
          ),
        SE8_vs_Immune_Pearson =
          cor(
            SE8,
            ImmuneScore,
            method = "pearson"
          ),
        SE8_vs_ESTIMATE_Pearson =
          cor(
            SE8,
            ESTIMATEScore,
            method = "pearson"
          )
      )

    write_csv(
      correlation_summary,
      "results/tables/TCGA_CESC_SE8_ESTIMATE_correlation_summary.csv"
    )

    print(
      correlation_summary,
      n = Inf,
      width = Inf
    )
  }

  cat("[6/7] ESTIMATE scores merged with the patient-level clinical table.\n")
} else {
  warning(
    "Patient-level clinical file was not found; ESTIMATE scores were generated but not merged."
  )

  cat("[6/7] Clinical merge skipped because the clinical file was not found.\n")
}

output_files <- c(
  "results/tables/TCGA_expression_matrix_audit_for_ESTIMATE.csv",
  "results/tables/TCGA_expression_sample_ID_audit.csv",
  "results/tables/TCGA_expression_sample_type_summary.csv",
  "results/tables/TCGA_expression_duplicate_patient_audit.csv",
  "results/tables/TCGA_ESTIMATE_gene_symbol_audit.csv",
  "results/tables/TCGA_CESC_ESTIMATE_scores_sample_level.csv",
  "results/tables/TCGA_CESC_ESTIMATE_scores_patient_level.csv",
  "results/tables/TCGA_CESC_ESTIMATE_score_summary.csv"
)

output_check <- tibble(
  file = output_files,
  exists = file.exists(output_files),
  size_bytes = file.info(output_files)$size
)

print(
  output_check,
  n = Inf,
  width = Inf
)

if (!all(output_check$exists)) {
  stop("One or more required ESTIMATE outputs were not generated.")
}

cat(
  paste0(
    "\n[7/7] TCGA-CESC ESTIMATE scoring completed successfully.\n",
    "Important: platform='illumina' returns StromalScore, ImmuneScore ",
    "and ESTIMATEScore. It does not provide a calibrated RNA-seq ",
    "TumorPurity value. Use CPE or ABSOLUTE for a primary purity-adjusted ",
    "analysis; use ESTIMATEScore as an expression-derived non-tumour-content ",
    "sensitivity covariate.\n"
  )
)
