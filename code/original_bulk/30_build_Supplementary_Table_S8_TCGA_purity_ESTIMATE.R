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

required_packages <- c(
  "openxlsx",
  "readr",
  "dplyr",
  "tibble",
  "stringr"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_packages) > 0) {
  install.packages(
    missing_packages,
    dependencies = TRUE
  )
}

suppressPackageStartupMessages({
  library(openxlsx)
  library(readr)
  library(dplyr)
  library(tibble)
  library(stringr)
})

output_dir <- "results/supplementary"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

output_file <- file.path(
  output_dir,
  "Supplementary_Table_S8_TCGA_tumor_purity_and_ESTIMATE.xlsx"
)

input_files <- c(
  availability =
    "results/tables/TCGA_CESC_purity_availability_and_distribution.csv",
  matching =
    "results/tables/TCGA_CESC_purity_matching_audit.csv",
  purity_correlations =
    "results/tables/TCGA_CESC_SE8_purity_correlations.csv",
  estimate_summary =
    "results/tables/TCGA_CESC_ESTIMATE_score_summary.csv",
  estimate_correlations =
    "results/tables/TCGA_CESC_SE8_ESTIMATE_correlation_summary.csv",
  CPE_survival =
    "results/tables/TCGA_CESC_SE8_CPE_survival_models.csv",
  survival_attenuation =
    "results/tables/TCGA_CESC_SE8_CPE_survival_effect_attenuation.csv",
  survival_comparison =
    "results/tables/TCGA_CESC_SE8_CPE_survival_model_comparison.csv",
  purity_sensitivity =
    "results/tables/TCGA_CESC_SE8_purity_sensitivity_survival_models.csv",
  time_HR =
    "results/tables/TCGA_CESC_SE8_CPE_time_specific_HR.csv",
  time_comparison =
    "results/tables/TCGA_CESC_SE8_CPE_PH_vs_time_varying_comparison.csv",
  CPE_histology_summary =
    "results/tables/TCGA_CESC_CPE_by_histology_summary.csv",
  CPE_histology_model =
    "results/tables/TCGA_CESC_CPE_by_histology_adjusted_model.csv",
  SE8_histology =
    "results/tables/TCGA_CESC_SE8_CPE_histology_models.csv",
  histology_attenuation =
    "results/tables/TCGA_CESC_SE8_CPE_histology_effect_attenuation.csv",
  subtype_counts =
    "results/tables/TCGA_CESC_molecular_subtype_patient_counts.csv",
  subtype_models =
    "results/tables/TCGA_CESC_SE8_CPE_molecular_subtype_models.csv",
  PH_test =
    "results/tables/TCGA_CESC_SE8_CPE_survival_PH_test.csv",
  survival_VIF =
    "results/tables/TCGA_CESC_SE8_CPE_survival_VIF.csv",
  histology_VIF =
    "results/tables/TCGA_CESC_SE8_CPE_histology_VIF.csv",
  final_summary =
    "results/tables/TCGA_CESC_SE8_purity_final_summary.csv",
  claims =
    "results/tables/TCGA_CESC_SE8_purity_manuscript_claims.csv"
)

missing_files <- input_files[
  !file.exists(
    input_files
  )
]

if (length(missing_files) > 0) {
  stop(
    paste0(
      "The following required input files are missing:\n",
      paste(
        missing_files,
        collapse = "\n"
      )
    )
  )
}

tables <- lapply(
  input_files,
  function(file_name) {
    read_csv(
      file_name,
      show_col_types = FALSE
    )
  }
)

header_style <- createStyle(
  fontName = "Arial",
  fontSize = 10,
  fontColour = "#FFFFFF",
  fgFill = "#1F4E78",
  halign = "center",
  valign = "center",
  textDecoration = "bold",
  border = "TopBottomLeftRight",
  borderColour = "#D9E2F3",
  wrapText = TRUE
)

section_style <- createStyle(
  fontName = "Arial",
  fontSize = 11,
  fontColour = "#1F1F1F",
  fgFill = "#D9EAF7",
  textDecoration = "bold",
  border = "Bottom",
  borderColour = "#9EADBA"
)

body_style <- createStyle(
  fontName = "Arial",
  fontSize = 9,
  valign = "top",
  wrapText = TRUE
)

note_style <- createStyle(
  fontName = "Arial",
  fontSize = 9,
  fontColour = "#595959",
  fgFill = "#F2F2F2",
  valign = "top",
  wrapText = TRUE
)

decimal_style <- createStyle(
  numFmt = "0.000"
)

p_value_style <- createStyle(
  numFmt = "0.000E+00"
)

integer_style <- createStyle(
  numFmt = "0"
)

percent_style <- createStyle(
  numFmt = "0.0"
)

workbook <- createWorkbook(
  creator = "SE8 cervical cancer analysis"
)

sheet_names <- c(
  "ReadMe",
  "S8A_Availability",
  "S8B_Purity_Cor",
  "S8C_ESTIMATE",
  "S8D_CPE_Survival",
  "S8E_Purity_Sens",
  "S8F_Time_HR",
  "S8G_Histology",
  "S8H_Subtypes",
  "S8I_Diagnostics"
)

for (sheet_name in sheet_names) {
  addWorksheet(
    workbook,
    sheet_name,
    gridLines = FALSE
  )
}

write_section <- function(
    workbook,
    sheet,
    start_row,
    title,
    data,
    note = NULL
) {
  writeData(
    workbook,
    sheet,
    x = title,
    startRow = start_row,
    startCol = 1
  )

  mergeCells(
    workbook,
    sheet,
    cols = 1:max(
      2,
      ncol(data)
    ),
    rows = start_row
  )

  addStyle(
    workbook,
    sheet,
    style = section_style,
    rows = start_row,
    cols = 1:max(
      2,
      ncol(data)
    ),
    gridExpand = TRUE,
    stack = TRUE
  )

  table_start <- start_row + 1

  writeData(
    workbook,
    sheet,
    x = data,
    startRow = table_start,
    startCol = 1,
    headerStyle = header_style,
    borders = "rows"
  )

  if (nrow(data) > 0) {
    addStyle(
      workbook,
      sheet,
      style = body_style,
      rows = (table_start + 1):(table_start + nrow(data)),
      cols = seq_len(
        ncol(data)
      ),
      gridExpand = TRUE,
      stack = TRUE
    )
  }

  next_row <- table_start + nrow(data) + 2

  if (!is.null(note)) {
    writeData(
      workbook,
      sheet,
      x = note,
      startRow = next_row,
      startCol = 1
    )

    mergeCells(
      workbook,
      sheet,
      cols = 1:max(
        2,
        ncol(data)
      ),
      rows = next_row
    )

    addStyle(
      workbook,
      sheet,
      style = note_style,
      rows = next_row,
      cols = 1:max(
        2,
        ncol(data)
      ),
      gridExpand = TRUE,
      stack = TRUE
    )

    next_row <- next_row + 2
  }

  next_row
}

format_numeric_columns <- function(
    workbook,
    sheet,
    data,
    header_row
) {
  numeric_columns <- which(
    vapply(
      data,
      is.numeric,
      logical(1)
    )
  )

  if (
    length(numeric_columns) == 0 ||
      nrow(data) == 0
  ) {
    return(invisible(NULL))
  }

  for (column_index in numeric_columns) {
    column_name <- names(data)[column_index]
    current_style <- decimal_style

    if (
      str_detect(
        str_to_lower(column_name),
        "p_value|_p$|_q$|spearman_p|pearson_p|lrt_p"
      )
    ) {
      current_style <- p_value_style
    }

    if (
      str_detect(
        str_to_lower(column_name),
        "^n$|n_|events|df|n_patients|n_samples|n_rows|available|at_risk|cumulative_events"
      )
    ) {
      current_style <- integer_style
    }

    if (
      str_detect(
        str_to_lower(column_name),
        "attenuation_percentage|percent"
      )
    ) {
      current_style <- percent_style
    }

    addStyle(
      workbook,
      sheet,
      style = current_style,
      rows = (header_row + 1):(header_row + nrow(data)),
      cols = column_index,
      gridExpand = TRUE,
      stack = TRUE
    )
  }
}

set_sensible_widths <- function(
    workbook,
    sheet,
    max_columns
) {
  setColWidths(
    workbook,
    sheet,
    cols = 1:max_columns,
    widths = "auto"
  )

  setColWidths(
    workbook,
    sheet,
    cols = 1:max_columns,
    widths = pmin(
      35,
      pmax(
        10,
        rep(
          18,
          max_columns
        )
      )
    )
  )
}

# ReadMe
readme <- tibble(
  Item = c(
    "Workbook",
    "Study cohort",
    "Primary purity measure",
    "Complementary purity measures",
    "Expression decomposition",
    "Primary survival interpretation",
    "Molecular-subtype interpretation",
    "Statistical note",
    "Version"
  ),
  Description = c(
    "Supplementary Table S8: TCGA-CESC tumour-purity and ESTIMATE sensitivity analyses",
    "TCGA-CESC patient-level SE8 cohort",
    "Consensus purity estimate (CPE)",
    "ESTIMATE-derived purity, LUMP and IHC purity",
    "ESTIMATE StromalScore, ImmuneScore and ESTIMATEScore",
    "Purity adjustment minimally attenuated the favourable SE8 survival association",
    "Keratin-low remained significant after CPE adjustment; Keratin-high retained direction but not statistical significance",
    "All tests are two-sided. Purity-adjusted models were compared with unadjusted models fitted to the same complete-case cohort. These analyses are mechanistic sensitivity analyses, not causal mediation analyses.",
    "Final purity update frozen on 2026-06-20"
  )
)

writeData(
  workbook,
  "ReadMe",
  readme,
  startRow = 1,
  startCol = 1,
  headerStyle = header_style,
  borders = "rows"
)

addStyle(
  workbook,
  "ReadMe",
  body_style,
  rows = 2:(nrow(readme) + 1),
  cols = 1:2,
  gridExpand = TRUE,
  stack = TRUE
)

writeData(
  workbook,
  "ReadMe",
  "Final numeric summary",
  startRow = nrow(readme) + 4,
  startCol = 1
)

mergeCells(
  workbook,
  "ReadMe",
  cols = 1:2,
  rows = nrow(readme) + 4
)

addStyle(
  workbook,
  "ReadMe",
  section_style,
  rows = nrow(readme) + 4,
  cols = 1:2,
  gridExpand = TRUE
)

writeData(
  workbook,
  "ReadMe",
  tables$final_summary,
  startRow = nrow(readme) + 5,
  startCol = 1,
  headerStyle = header_style,
  borders = "rows"
)

addStyle(
  workbook,
  "ReadMe",
  body_style,
  rows = (nrow(readme) + 6):(nrow(readme) + 5 + nrow(tables$final_summary)),
  cols = 1:2,
  gridExpand = TRUE,
  stack = TRUE
)

# S8A
row_cursor <- 1
row_cursor <- write_section(
  workbook,
  "S8A_Availability",
  row_cursor,
  "A. Purity availability and distribution",
  tables$availability
)

row_cursor <- write_section(
  workbook,
  "S8A_Availability",
  row_cursor,
  "B. Matching to the 291-patient clinical cohort",
  tables$matching,
  "CPE was available for 289 of 291 clinical patients."
)

# S8B
write_section(
  workbook,
  "S8B_Purity_Cor",
  1,
  "SE8 correlations with external tumour-purity estimates",
  tables$purity_correlations,
  "CPE, ESTIMATE-derived purity and LUMP showed inverse associations with SE8; IHC purity did not."
)

# S8C
row_cursor <- 1
row_cursor <- write_section(
  workbook,
  "S8C_ESTIMATE",
  row_cursor,
  "A. ESTIMATE score distributions",
  tables$estimate_summary
)

row_cursor <- write_section(
  workbook,
  "S8C_ESTIMATE",
  row_cursor,
  "B. Correlations between SE8 and ESTIMATE components",
  tables$estimate_correlations,
  "SE8 was strongly related to ImmuneScore but was essentially unrelated to StromalScore."
)

# S8D
row_cursor <- 1
row_cursor <- write_section(
  workbook,
  "S8D_CPE_Survival",
  row_cursor,
  "A. CPE-adjusted Cox model",
  tables$CPE_survival
)

row_cursor <- write_section(
  workbook,
  "S8D_CPE_Survival",
  row_cursor,
  "B. SE8 coefficient attenuation after CPE adjustment",
  tables$survival_attenuation
)

row_cursor <- write_section(
  workbook,
  "S8D_CPE_Survival",
  row_cursor,
  "C. Model comparison",
  tables$survival_comparison,
  "The CPE-adjusted model did not improve fit relative to the same-sample model without CPE."
)

# S8E
write_section(
  workbook,
  "S8E_Purity_Sens",
  1,
  "SE8 survival association after adjustment for four purity measures",
  tables$purity_sensitivity,
  "Each adjusted model was compared with an unadjusted model fitted to the same complete-case cohort."
)

# S8F
row_cursor <- 1
row_cursor <- write_section(
  workbook,
  "S8F_Time_HR",
  row_cursor,
  "A. CPE-adjusted time-specific SE8 hazard ratios",
  tables$time_HR
)

row_cursor <- write_section(
  workbook,
  "S8F_Time_HR",
  row_cursor,
  "B. Proportional-hazards versus time-varying model",
  tables$time_comparison,
  "The favourable association was strongest at 1 year and attenuated over time."
)

# S8G
row_cursor <- 1
row_cursor <- write_section(
  workbook,
  "S8G_Histology",
  row_cursor,
  "A. CPE distribution by histology",
  tables$CPE_histology_summary
)

row_cursor <- write_section(
  workbook,
  "S8G_Histology",
  row_cursor,
  "B. Adjusted histology association with CPE",
  tables$CPE_histology_model
)

row_cursor <- write_section(
  workbook,
  "S8G_Histology",
  row_cursor,
  "C. SE8 histology association before and after CPE adjustment",
  tables$SE8_histology
)

row_cursor <- write_section(
  workbook,
  "S8G_Histology",
  row_cursor,
  "D. Histology coefficient attenuation",
  tables$histology_attenuation
)

# S8H
row_cursor <- 1
row_cursor <- write_section(
  workbook,
  "S8H_Subtypes",
  row_cursor,
  "A. Molecular-subtype patient counts",
  tables$subtype_counts
)

row_cursor <- write_section(
  workbook,
  "S8H_Subtypes",
  row_cursor,
  "B. SE8 molecular-subtype associations before and after CPE adjustment",
  tables$subtype_models,
  "Adenocarcinoma-rich was the reference group. Complete-case n = 166."
)

# S8I
row_cursor <- 1
row_cursor <- write_section(
  workbook,
  "S8I_Diagnostics",
  row_cursor,
  "A. Proportional-hazards diagnostics",
  tables$PH_test
)

row_cursor <- write_section(
  workbook,
  "S8I_Diagnostics",
  row_cursor,
  "B. Survival-model variance inflation factors",
  tables$survival_VIF
)

row_cursor <- write_section(
  workbook,
  "S8I_Diagnostics",
  row_cursor,
  "C. Histology-model variance inflation factors",
  tables$histology_VIF
)

row_cursor <- write_section(
  workbook,
  "S8I_Diagnostics",
  row_cursor,
  "D. Manuscript-ready interpretation summary",
  tables$claims
)

# Apply widths, panes and numeric formats.
for (sheet_name in sheet_names) {
  freezePane(
    workbook,
    sheet_name,
    firstActiveRow = 2
  )

  setRowHeights(
    workbook,
    sheet_name,
    rows = 1,
    heights = 25
  )

  max_columns <- switch(sheet_name,
    ReadMe = max(2L, ncol(readme), ncol(tables$final_summary)),
    S8A_Availability = max(2L, ncol(tables$availability), ncol(tables$matching)),
    S8B_Purity_Cor = max(2L, ncol(tables$purity_correlations)),
    S8C_ESTIMATE = max(2L, ncol(tables$estimate_summary), ncol(tables$estimate_correlations)),
    S8D_CPE_Survival = max(2L, ncol(tables$CPE_survival), ncol(tables$survival_attenuation), ncol(tables$survival_comparison)),
    S8E_Purity_Sens = max(2L, ncol(tables$purity_sensitivity)),
    S8F_Time_HR = max(2L, ncol(tables$time_HR), ncol(tables$time_comparison)),
    S8G_Histology = max(2L, ncol(tables$CPE_histology_summary), ncol(tables$CPE_histology_model), ncol(tables$SE8_histology), ncol(tables$histology_attenuation)),
    S8H_Subtypes = max(2L, ncol(tables$subtype_counts), ncol(tables$subtype_models)),
    S8I_Diagnostics = max(2L, ncol(tables$PH_test), ncol(tables$survival_VIF), ncol(tables$histology_VIF), ncol(tables$claims)))
  stopifnot(length(max_columns)==1L, is.finite(max_columns), max_columns>=2L)

  set_sensible_widths(
    workbook,
    sheet_name,
    max_columns
  )
}

setColWidths(
  workbook,
  "ReadMe",
  cols = 1,
  widths = 28
)

setColWidths(
  workbook,
  "ReadMe",
  cols = 2,
  widths = 75
)

# Apply numeric styles to the principal single-section sheets.
format_numeric_columns(
  workbook,
  "S8B_Purity_Cor",
  tables$purity_correlations,
  2
)

format_numeric_columns(
  workbook,
  "S8E_Purity_Sens",
  tables$purity_sensitivity,
  2
)

saveWorkbook(
  workbook,
  output_file,
  overwrite = TRUE
)

if (!file.exists(output_file)) {
  stop("Supplementary workbook was not created.")
}

if (file.info(output_file)$size < 20000) {
  stop("Supplementary workbook is unexpectedly small.")
}

workbook_check <- loadWorkbook(
  output_file
)

if (!identical(
  names(workbook_check),
  sheet_names
)) {
  stop(
    "Workbook sheet names do not match the expected structure."
  )
}

cat(
  paste0(
    "Supplementary workbook created successfully:\n",
    output_file,
    "\nFile size: ",
    file.info(output_file)$size,
    " bytes\nSheets: ",
    paste(
      sheet_names,
      collapse = ", "
    ),
    "\n"
  )
)
