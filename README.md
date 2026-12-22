# Pan-cancer spatial ecotype SE8 in cervical cancer

Analysis code and derived ecotype abundance data accompanying the study *Pan-cancer spatial ecotype SE8 in cervical cancer: disease-specific prognostic associations and cross-cohort generalizability*.

## Contents

| Path | Contents |
| --- | --- |
| `code/original_bulk/` | Published ecotype analysis, clinical and HPV annotations, association and survival analyses, and tumour purity analyses |
| `code/revision/` | RNA-seq harmonization and deconvolution, cross-cohort and survival analyses, sensitivity analyses, evidence assembly, and figure/table generation |
| `data/` | Two derived abundance matrices and 20 aggregate tables used in supplementary assembly |
| `figures/` | Four main figures and five supplementary figures in PDF, PNG and 600-dpi LZW TIFF formats, with legends |
| `provenance/` | GDC download manifests for TCGA-CESC and CGCI-HTMCP-CC |
| `environment/` | Recorded R session information |
| `reference/supplementary_table_checksums.csv` | File checksums of the 95 supplementary-table exports |
| `reference/reproduction_summary.csv` | Summary of the independent local reproduction checks |
| `reference/core_reproduction_status.csv` | Checksummed core workflow scripts and final process exit codes |
| `DATA_ACCESS.md` | External data and pretrained model sources |
| `input_requirements.csv` | Expected input paths, availability, and recorded checksums |
| `legacy_input_manifest.csv` | Aggregate-table files and checksums |
| `workflow.csv` | Ordered analysis scripts; source-check and historical alternatives are retained separately |
| `file_manifest.csv` | File sizes and MD5 checksums for archived content, excluding this manifest itself |

## Derived abundance data

| File | Patients | Estimated components |
| --- | ---: | ---: |
| `data/TCGA_CESC_SE_recomputed_from_TPM.csv` | 304 | 10 |
| `data/CGCI_SE_recomputed_from_TPM.csv` | 118 | 10 |

Both matrices contain source sample and participant identifiers (`Sample`, `patient_id`) and ten fractions (`NonSE`, `SE1`–`SE9`) summing to one within each row, subject to floating-point precision. There is one row per patient. These files do not include linked outcomes, clinical covariates or gene-level expression data. Analysis-specific sample sizes depend on eligibility and missing data. The two GDC manifests contain 304 TCGA-CESC and 196 CGCI source file entries; the CGCI discovery selection yields 118 patients.

The 20 aggregate tables in `data/Legacy_Aggregate_Tables/` are retained as inputs to the final supplementary assembly. The 95-table reference manifest contains file hashes, not the 95 table files themselves.

## Software

Recorded sessions used R 4.6.0 on Windows. See `environment/sessionInfo/` and `validated_package_versions.csv` for the recorded versions; these are not a complete environment lockfile. Packages used in different stages include tidyverse, readxl, janitor, data.table, TCGAbiolinks, UCSCXenaTools, httr, survival, survminer, broom, estimate, ggplot2, patchwork and openxlsx. Install the packages needed for the chosen workflow.

The uniform deconvolution requires SpatialEcoTyper 1.0.3 and the fixed pretrained `SE_deconvolution_model.rds` (MD5: `d2f3dc115b60927a16a9c6795e662258`). The source data and model are obtained separately. The GDC Data Transfer Tool may be used to obtain STAR count files.

## Reproduction

Work in a new analysis directory. Do not run the scripts in the archive directory or an existing study project. Use `input_requirements.csv` to obtain external inputs and place each file at its listed `Relative_path` within the analysis directory; verify recorded checksums. See `DATA_ACCESS.md` for the source data and model references. The supplied manifest and clinical input files are distinct; the manifests alone do not provide clinical outcomes.

From R, set the repository and a new analysis directory explicitly:

```r
repo <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
stopifnot(file.exists(file.path(repo, "file_manifest.csv")))
project <- file.path(dirname(repo), "CESC_SE8_analysis")
stopifnot(!file.exists(project))
dir.create(file.path(project, "R1_Revision", "02_Data"), recursive = TRUE)
dir.create(file.path(project, "legacy_cgci", "08_CGCI_external_validation"), recursive = TRUE)
dir.create(file.path(project, "data", "raw"), recursive = TRUE)
dir.create(file.path(project, "data", "processed"), recursive = TRUE)
writeLines("CESC ISOLATED REPRODUCTION ONLY", file.path(project, ".CESC_REPRODUCTION_ROOT"))
Sys.setenv(CESC_PROJECT_ROOT = project,
           CESC_REPO_EXECUTION_APPROVED = "YES_ISOLATED_REPRODUCTION",
           CGCI_LEGACY_ROOT = file.path(project, "legacy_cgci"))
inputs <- read.csv(file.path(repo, "input_requirements.csv"), stringsAsFactors = FALSE)
included <- inputs[inputs$Included, ]
src <- file.path(repo, included$Archive_path)
dest <- file.path(project, included$Relative_path)
stopifnot(all(file.exists(src)), all(tolower(unname(tools::md5sum(src))) == tolower(included$MD5)))
for (i in seq_along(src)) {
  dir.create(dirname(dest[i]), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(src[i], dest[i], overwrite = FALSE))
}
```

After obtaining the external inputs, follow `workflow.csv`. Run each script in a fresh R session or a fresh Rscript process with the environment variables above. Step 03F uses `CESC_ANNOTATION_FINALIZE=YES_ISOLATED_ONLY` when finalizing the verified annotations. Steps 00C and 06 may be required for acquisition of the original TCGA STAR metadata and files; CGCI STAR files must also be acquired using its manifest. Preserve exact source file versions. The local STAR paths are `R1_Revision/02_Data/TCGA_CESC_GDC_TPM/GDC_Raw/` and `legacy_cgci/08_CGCI_external_validation/GDC_raw_data/`, with UUID subdirectories. Use the supplied abundance matrices for inspection or downstream reuse; some downstream analyses also require harmonized TPM matrices, clinical records and intermediate results generated by earlier steps.

Step 18A generates a dated evidence directory. Set `CESC_FREEZE_NAME` to that directory's basename before running step 20B. Step 20B regenerates the main figures, supplementary figures and tables; step 20A is a figure-only alternative. Compare regenerated tables with `reference/supplementary_table_checksums.csv`. Byte differences may arise from software or serialization differences and require examination of the numerical results. The archive provides source code, derived estimates and aggregate table inputs; raw third-party sources and linked clinical records are not bundled. It is not a self-contained distribution of the complete source datasets.

## Reproduction checks

In a separate analysis directory, 37 core workflow scripts completed successfully using the recorded source inputs. The archive also retains 11 supporting, source-check or alternative scripts that were not each run as part of that core sequence. The local reproduction checks verified all 500 manifest-listed STAR files, matching identifiers and a maximum absolute difference of zero for the 304 TCGA-CESC and 118 CGCI abundance rows, and identical MD5 checksums for all 95 supplementary CSV tables and nine TIFF figures. The original reviewed PDF and PNG exports are retained. The 20 historical aggregate input tables were reused as documented inputs for supplementary assembly, not regenerated solely from the matrices.

See the summary and core script records in `reference/` and the final assembly session records in `environment/`. These checks describe the recorded execution and do not establish analytical or clinical validity independently of the study design.

## Data access and citation

See `DATA_ACCESS.md` for source references. Use the source datasets and study identifiers in accordance with applicable data-use terms. Cite the manuscript, original data sources and the persistent identifier of this repository version.


## Archive citation and licenses

Version: 1.0.0

Archive DOI: [10.5281/zenodo.25517940](https://doi.org/10.5281/zenodo.25517940).

See `CITATION.cff` for citation metadata and `LICENSES.md` for the licensing scope.
See `DATA_ACCESS.md` for external data and model references.

