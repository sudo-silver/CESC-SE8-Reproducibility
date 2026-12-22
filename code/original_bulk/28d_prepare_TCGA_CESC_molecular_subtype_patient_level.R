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
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
})

dir.create(
  "data/processed",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "results/tables",
  recursive = TRUE,
  showWarnings = FALSE
)

# -------------------------------------------------------------------------
# 1. Candidate subtype annotation files, in preferred order.
# -------------------------------------------------------------------------
candidate_files <- c(
  "data/raw/cesc_hpv_subtype.csv",
  "data/raw/cesc_hpv_subtype_filled_qc.csv",
  "data/processed/CESC_SE_clinical_HPV_merged.csv",
  "data/raw/cesc_hpv_subtype_filled.csv"
)

existing_candidates <- candidate_files[
  file.exists(candidate_files)
]

if (length(existing_candidates) == 0) {
  stop(
    paste0(
      "No candidate molecular-subtype annotation file was found.\n",
      "Expected one of:\n",
      paste(candidate_files, collapse = "\n")
    )
  )
}

normalise_patient_id <- function(x) {
  str_sub(
    str_replace_all(
      as.character(x),
      "\\.",
      "-"
    ),
    1,
    12
  )
}

normalise_subtype <- function(x) {
  x_original <- as.character(x)
  x_clean <- str_squish(
    str_to_lower(
      x_original
    )
  )

  case_when(
    x_clean %in% c(
      "c1",
      "keratin-low",
      "keratin low",
      "keratin-low squamous",
      "keratin low squamous"
    ) ~
      "Keratin-low Squamous",

    x_clean %in% c(
      "c2",
      "keratin-high",
      "keratin high",
      "keratin-high squamous",
      "keratin high squamous"
    ) ~
      "Keratin-high Squamous",

    x_clean %in% c(
      "c3",
      "adenocarcinoma-rich",
      "adenocarcinoma rich",
      "adeno-rich",
      "adeno rich"
    ) ~
      "Adenocarcinoma-rich",

    is.na(x_original) |
      x_clean %in% c(
        "",
        "na",
        "n/a",
        "unknown",
        "other",
        "not available",
        "unclassified"
      ) ~
      NA_character_,

    TRUE ~
      x_original
  )
}

# -------------------------------------------------------------------------
# 2. Inspect every candidate and select the first valid final annotation file.
# -------------------------------------------------------------------------
candidate_audit <- list()
candidate_data <- list()

for (file_name in existing_candidates) {
  current_data <- read_csv(
    file_name,
    show_col_types = FALSE
  )

  patient_candidates <- c(
    "patient_id",
    "Patient_ID",
    "patient",
    "submitter_id",
    "case_id"
  )

  subtype_candidates <- c(
    "molecular_subtype",
    "molecular_subtype_anno",
    "subtype",
    "subtype_from_t1",
    "samp_i_cluster_all_k3",
    "iCluster",
    "icluster"
  )

  patient_columns <- patient_candidates[
    patient_candidates %in% names(current_data)
  ]

  subtype_columns <- subtype_candidates[
    subtype_candidates %in% names(current_data)
  ]

  patient_column <- if (
    length(patient_columns) > 0
  ) {
    patient_columns[1]
  } else {
    NA_character_
  }

  subtype_column <- if (
    length(subtype_columns) > 0
  ) {
    subtype_columns[1]
  } else {
    NA_character_
  }

  if (
    !is.na(patient_column) &&
      !is.na(subtype_column)
  ) {
    inspection_data <- current_data %>%
      transmute(
        patient_id =
          normalise_patient_id(
            .data[[patient_column]]
          ),
        molecular_subtype_raw =
          as.character(
            .data[[subtype_column]]
          ),
        molecular_subtype =
          normalise_subtype(
            .data[[subtype_column]]
          )
      )

    canonical_known_n <- sum(
      inspection_data$molecular_subtype %in%
        c(
          "Keratin-low Squamous",
          "Keratin-high Squamous",
          "Adenocarcinoma-rich"
        ),
      na.rm = TRUE
    )

    noncanonical_nonmissing <- inspection_data %>%
      filter(
        !is.na(molecular_subtype),
        !molecular_subtype %in%
          c(
            "Keratin-low Squamous",
            "Keratin-high Squamous",
            "Adenocarcinoma-rich"
          )
      ) %>%
      distinct(
        molecular_subtype_raw,
        molecular_subtype
      )

    duplicate_patient_n <- sum(
      duplicated(
        inspection_data$patient_id[
          !is.na(
            inspection_data$patient_id
          ) &
            inspection_data$patient_id != ""
        ]
      )
    )

    candidate_audit[[file_name]] <- tibble(
      file = file_name,
      n_rows = nrow(current_data),
      patient_column = patient_column,
      subtype_column = subtype_column,
      canonical_known_subtype_n = canonical_known_n,
      duplicate_patient_n = duplicate_patient_n,
      noncanonical_nonmissing_n =
        nrow(
          noncanonical_nonmissing
        ),
      valid_candidate =
        canonical_known_n >= 150 &&
        duplicate_patient_n == 0 &&
        nrow(
          noncanonical_nonmissing
        ) == 0
    )

    candidate_data[[file_name]] <- inspection_data
  } else {
    candidate_audit[[file_name]] <- tibble(
      file = file_name,
      n_rows = nrow(current_data),
      patient_column = patient_column,
      subtype_column = subtype_column,
      canonical_known_subtype_n = 0L,
      duplicate_patient_n = NA_integer_,
      noncanonical_nonmissing_n = NA_integer_,
      valid_candidate = FALSE
    )
  }
}

candidate_audit_table <- bind_rows(
  candidate_audit
)

write_csv(
  candidate_audit_table,
  "results/tables/TCGA_CESC_molecular_subtype_candidate_audit.csv"
)

print(
  candidate_audit_table,
  n = nrow(
    candidate_audit_table
  ),
  width = Inf
)

valid_files <- candidate_audit_table %>%
  filter(
    valid_candidate
  ) %>%
  pull(
    file
  )

if (length(valid_files) == 0) {
  stop(
    paste0(
      "No candidate passed molecular-subtype validation.\n",
      "Inspect results/tables/TCGA_CESC_molecular_subtype_candidate_audit.csv."
    )
  )
}

selected_file <- valid_files[1]
selected_data <- candidate_data[[selected_file]]

cat(
  "\nSelected molecular-subtype source:\n",
  selected_file,
  "\n"
)

# -------------------------------------------------------------------------
# 3. Keep only the three validated TCGA molecular subtypes.
#    Unknown/unclassified patients must not become a fourth model category.
# -------------------------------------------------------------------------
subtype_patient_level <- selected_data %>%
  filter(
    molecular_subtype %in%
      c(
        "Keratin-low Squamous",
        "Keratin-high Squamous",
        "Adenocarcinoma-rich"
      ),
    !is.na(
      patient_id
    ),
    patient_id != ""
  ) %>%
  select(
    patient_id,
    molecular_subtype
  ) %>%
  distinct(
    patient_id,
    .keep_all = TRUE
  ) %>%
  arrange(
    patient_id
  )

subtype_counts <- subtype_patient_level %>%
  count(
    molecular_subtype,
    name = "n_patients"
  ) %>%
  arrange(
    factor(
      molecular_subtype,
      levels = c(
        "Keratin-low Squamous",
        "Keratin-high Squamous",
        "Adenocarcinoma-rich"
      )
    )
  )

print(
  subtype_counts,
  n = Inf,
  width = Inf
)

expected_subtypes <- c(
  "Keratin-low Squamous",
  "Keratin-high Squamous",
  "Adenocarcinoma-rich"
)

if (
  !setequal(
    subtype_counts$molecular_subtype,
    expected_subtypes
  )
) {
  stop(
    "The final table does not contain exactly the three expected molecular subtypes."
  )
}

if (
  nrow(
    subtype_patient_level
  ) < 170 ||
    nrow(
      subtype_patient_level
    ) > 180
) {
  stop(
    paste(
      "Unexpected number of known-subtype patients:",
      nrow(
        subtype_patient_level
      ),
      "(expected approximately 176-178)."
    )
  )
}

if (anyDuplicated(subtype_patient_level$patient_id) > 0) {
  stop(
    "Duplicate patient IDs remain in the final molecular-subtype table."
  )
}

write_csv(
  subtype_patient_level,
  "data/processed/TCGA_CESC_molecular_subtype_patient_level.csv"
)

write_csv(
  subtype_counts,
  "results/tables/TCGA_CESC_molecular_subtype_patient_counts.csv"
)

source_record <- tibble(
  selected_source_file = selected_file,
  n_known_subtype_patients =
    nrow(
      subtype_patient_level
    ),
  output_file =
    "data/processed/TCGA_CESC_molecular_subtype_patient_level.csv"
)

write_csv(
  source_record,
  "results/tables/TCGA_CESC_molecular_subtype_source_record.csv"
)

cat(
  paste0(
    "\nMolecular-subtype patient-level file created successfully:\n",
    "data/processed/TCGA_CESC_molecular_subtype_patient_level.csv\n",
    "Known-subtype patients: ",
    nrow(
      subtype_patient_level
    ),
    "\n"
  )
)
