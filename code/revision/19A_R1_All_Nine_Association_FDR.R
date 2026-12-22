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

# R1 Minor 2: reproduce original focused tests and compute all-nine BH.
# Reads original project inputs only; writes to a new R1 results folder.
# Do not change the historical eligibility filters to obtain smaller p-values.
project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")
pat_file <- file.path(project_dir, "data/processed/CESC_SE_clinical_merged_patient_level.csv")
anno_file <- file.path(project_dir, "data/raw/cesc_hpv_subtype.csv")
out_dir <- file.path(project_dir, "R1_Revision/04_Results/19A_All_Nine_Association_FDR")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(pat_file), file.exists(anno_file))
read_input <- function(f) read.csv(f, stringsAsFactors = FALSE, check.names = FALSE,
                                    na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM")
patient <- read_input(pat_file)
anno <- read_input(anno_file)
se_names <- paste0("SE", 1:9)
fields <- c("hpv_group", "hpv_integration", "molecular_subtype")
stopifnot(all(c("patient_id", "histology_group", se_names) %in% names(patient)),
          all(c("patient_id", fields) %in% names(anno)))
patient$patient_id <- toupper(trimws(substr(patient$patient_id, 1, 12)))
anno$patient_id <- toupper(trimws(substr(anno$patient_id, 1, 12)))
stopifnot(nrow(patient) == 291, !anyNA(patient$patient_id),
          !anyDuplicated(patient$patient_id), !anyNA(anno$patient_id),
          !anyDuplicated(anno$patient_id))
idx <- match(patient$patient_id, anno$patient_id)
stopifnot(!anyNA(idx))
d <- patient
for (f in fields) d[[f]] <- anno[[f]][idx]
for (f in c("histology_group", fields)) d[[f]] <- trimws(as.character(d[[f]]))
for (se in se_names) {
  d[[se]] <- suppressWarnings(as.numeric(d[[se]]))
  stopifnot(all(is.finite(d[[se]])), all(d[[se]] >= 0 & d[[se]] <= 1))
}

# Explicit group eligibility rules from archived Supplementary Table S1.
groups <- list(
  histology_group = c(Adenocarcinoma = 47L, Squamous = 244L),
  hpv_group = c(HPV16 = 103L, HPV18 = 27L, Other_non16_18_HPV = 37L),
  hpv_integration = c(Integrated = 140L, "Non-integrated" = 27L),
  molecular_subtype = c("Adenocarcinoma-rich" = 41L,
                       "Keratin-high Squamous" = 86L,
                       "Keratin-low Squamous" = 49L)
)
out_counts <- list()
all_results <- list()
for (v in names(groups)) {
  expected <- groups[[v]]
  f <- factor(d[[v]], levels = names(expected))
  observed <- as.integer(table(f))
  out_counts[[v]] <- data.frame(Exposure = v, Group = names(expected),
                                Expected = as.integer(expected), Observed = observed,
                                Match = observed == as.integer(expected))
}
counts <- do.call(rbind, out_counts)
write.csv(counts, file.path(out_dir, "01_Group_Count_QC.csv"), row.names = FALSE)
print(counts, row.names = FALSE)
if (!all(counts$Match)) {
  for (v in names(groups)) {
    cat("\nOriginal labels:", v, "\n"); print(table(d[[v]], useNA = "ifany"))
  }
  stop("The historical group counts do not match. Inspect 01_Group_Count_QC.csv; do not change filters automatically.")
}

focus <- c("SE2", "SE5", "SE8")
for (v in names(groups)) {
  keep <- d[[v]] %in% names(groups[[v]])
  g <- factor(d[[v]][keep], levels = names(groups[[v]]))
  tab <- do.call(rbind, lapply(se_names, function(se) {
    x <- d[[se]][keep]
    fit <- if (nlevels(g) == 2L) wilcox.test(x ~ g, exact = FALSE) else kruskal.test(x ~ g)
    data.frame(Exposure = v, SE = se, N = length(x), Groups = nlevels(g),
               Test = if (nlevels(g) == 2L) "Wilcoxon rank-sum" else "Kruskal-Wallis",
               Statistic = unname(fit$statistic), P = fit$p.value)
  }))
  tab$BH_all_nine <- p.adjust(tab$P, method = "BH", n = 9)
  tab$BH_focused_three_recomputed <- NA_real_
  ii <- tab$SE %in% focus
  tab$BH_focused_three_recomputed[ii] <- p.adjust(tab$P[ii], method = "BH", n = 3)
  all_results[[v]] <- tab
}
res <- do.call(rbind, all_results)
stopifnot(nrow(res) == 36L, all(is.finite(res$P)))
write.csv(res, file.path(out_dir, "02_All_Nine_Association_FDR.csv"), row.names = FALSE)

# Historical published values as read from original Supplementary Table S2.
# Preserve these, but do not assume that its q-values equal BH over exactly 3 tests.
old <- data.frame(
  Exposure = rep(c("histology_group", "hpv_group", "hpv_integration", "molecular_subtype"), each = 3),
  SE = rep(c("SE8", "SE2", "SE5"), 4),
  P_archived = c(3.44e-6, .00256, .774, .0921, .519, .664, .2, .469, .464,
                 .00316, .0131, .522),
  Q_archived = c(1.93e-5, .00329, .774, .276, .747, .747, .727, .727, .727,
                 .00948, .0197, .522)
)
qc <- merge(old, res, by = c("Exposure", "SE"), all.x = TRUE, sort = FALSE)
qc$Absolute_P_difference <- abs(qc$P - qc$P_archived)
qc$P_reproduced_with_rounding_tolerance <- qc$Absolute_P_difference <=
  pmax(1e-8, abs(qc$P_archived) * .01)
qc$Absolute_Q_difference <- abs(qc$Q_archived - qc$BH_focused_three_recomputed)
write.csv(qc, file.path(out_dir, "03_Focused_Reproduction_QC.csv"), row.names = FALSE)
write.csv(data.frame(Path = c(pat_file, anno_file), MD5 = as.character(tools::md5sum(c(pat_file, anno_file)))),
          file.path(out_dir, "04_Input_MD5.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "05_SessionInfo.txt"))
cat("\n===== ALL NINE ASSOCIATION FDR =====\n")
print(res, row.names = FALSE, digits = 5)
cat("\n===== LEGACY FOCUSED P-VALUE QC =====\n")
print(qc[, c("Exposure","SE","P_archived","P","Q_archived","BH_focused_three_recomputed",
             "BH_all_nine","P_reproduced_with_rounding_tolerance")], row.names = FALSE, digits = 5)
if (!all(qc$P_reproduced_with_rounding_tolerance)) {
  warning("Some archived raw p-values were not reproduced. Review QC before interpreting the new q-values.")
}
cat("\nOutput directory: ", out_dir, "\n", sep = "")
