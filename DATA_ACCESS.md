# Data access

The ecotype abundance matrices included in this repository were derived from TCGA-CESC and CGCI-HTMCP-CC bulk RNA-seq data. The following external resources are required for analyses involving the original estimates, expression data, clinical annotations, or fixed pretrained model. Obtain the external files through their respective sources and follow their applicable access and data-use terms.

| Resource | Source |
| --- | --- |
| Published spatial ecotype estimates and associated supplementary data (S13/S14) | https://doi.org/10.1038/s41586-026-10452-4 |
| TCGA cervical cancer clinical, HPV and molecular subtype annotations | https://doi.org/10.1038/nature21386 |
| TCGA-CESC and CGCI-HTMCP-CC RNA-seq and clinical data | https://portal.gdc.cancer.gov/ |
| TCGA-CESC expression matrix source examined in the Xena provenance analysis | https://tcga.xenahubs.net/download/TCGA.CESC.sampleMap/HiSeqV2.gz |
| Pan-cancer tumour purity estimates, Supplementary Data 1 | https://doi.org/10.1038/ncomms9971 |
| TCGA Clinical Data Resource (TCGA-CDR) | https://doi.org/10.1016/j.cell.2018.02.052 |
| CGCI discovery cohort study and supplementary metadata | https://doi.org/10.1038/s41588-020-0673-7 |
| SpatialEcoTyper software and model access | https://github.com/digitalcytometry/spatialecotyper |

The uniform quantification analysis uses SpatialEcoTyper 1.0.3 and the fixed pretrained model `SE_deconvolution_model.rds` (MD5: `d2f3dc115b60927a16a9c6795e662258`), expected at `R1_Revision/02_Data/Models/SE_deconvolution_model.rds`.

The original TCGA-CDR workbook is `TCGA-CDR-SupplementalTableS1.xlsx`, available at https://gdc.cancer.gov/about-data/publications/PanCan-Clinical-2018. Save it as `R1_Revision/02_Data/TCGA-CDR.xlsx` (MD5: `a4591b2dcee39591f59e5e25a6ce75fa`). The CGCI discovery metadata workbook is expected at `R1_Revision/02_Data/NIHMS1607577-supplement-2.xlsx`.

See `input_requirements.csv` for external file names, analysis paths and recorded checksums, and `legacy_input_manifest.csv` for aggregate table inputs supplied in `data/Legacy_Aggregate_Tables/`. Original third-party data, clinical records, STAR count files, and pretrained model weights are not bundled with this repository.

The two original GDC download manifests are provided in `provenance/`. Their expected analysis paths and MD5 checksums are recorded in `input_requirements.csv`.
