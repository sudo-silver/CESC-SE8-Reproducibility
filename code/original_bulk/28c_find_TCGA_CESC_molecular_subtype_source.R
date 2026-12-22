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
  library(stringr)
  library(tibble)
})

dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)

search_roots <- c(
  "data/processed",
  "data/raw",
  "results/tables"
)

candidate_files <- unlist(
  lapply(
    search_roots,
    function(search_root) {
      if (!dir.exists(search_root)) {
        return(character(0))
      }

      list.files(
        search_root,
        pattern = "\\.(csv|tsv|txt)$",
        recursive = TRUE,
        full.names = TRUE,
        ignore.case = TRUE
      )
    }
  ),
  use.names = FALSE
)

candidate_files <- unique(
  candidate_files[
    file.exists(candidate_files)
  ]
)

column_pattern <- paste(
  c(
    "subtype",
    "cluster",
    "keratin",
    "adeno",
    "squamous",
    "histology",
    "tcga"
  ),
  collapse = "|"
)

scan_results <- bind_rows(
  lapply(
    candidate_files,
    function(file_name) {
      delimiter <- if (
        str_detect(
          str_to_lower(file_name),
          "\\.tsv$"
        )
      ) {
        "\t"
      } else {
        ","
      }

      header_data <- tryCatch(
        fread(
          file_name,
          sep = delimiter,
          nrows = 0,
          check.names = FALSE,
          data.table = FALSE,
          showProgress = FALSE
        ),
        error = function(error_condition) {
          NULL
        }
      )

      if (is.null(header_data)) {
        return(NULL)
      }

      matching_columns <- names(header_data)[
        str_detect(
          str_to_lower(
            names(header_data)
          ),
          column_pattern
        )
      ]

      if (length(matching_columns) == 0) {
        return(NULL)
      }

      tibble(
        file = file_name,
        matching_columns =
          paste(
            matching_columns,
            collapse = " | "
          ),
        n_matching_columns =
          length(
            matching_columns
          )
      )
    }
  )
) %>%
  arrange(
    desc(
      n_matching_columns
    ),
    file
  )

write_csv(
  scan_results,
  "results/tables/TCGA_CESC_molecular_subtype_source_candidates.csv"
)

print(
  scan_results,
  n = nrow(
    scan_results
  ),
  width = Inf
)

if (nrow(scan_results) == 0) {
  cat(
    paste0(
      "\nNo candidate subtype columns were found in the scanned text files.\n",
      "Check previously used RDS/RData objects or the original TCGA annotation file.\n"
    )
  )
} else {
  cat(
    paste0(
      "\nCandidate subtype sources were written to:\n",
      "results/tables/TCGA_CESC_molecular_subtype_source_candidates.csv\n",
      "Inspect the most relevant file and identify the patient-ID and subtype columns.\n"
    )
  )
}

cat(
  paste0(
    "\nRequired final subtype file format:\n",
    "data/processed/TCGA_CESC_molecular_subtype_patient_level.csv\n",
    "with exactly two columns:\n",
    "patient_id,molecular_subtype\n"
  )
)
