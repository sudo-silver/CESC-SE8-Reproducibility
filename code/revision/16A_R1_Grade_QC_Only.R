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

# Step 16A: grade missingness and corrected comparison only.
# Base R only. No downloads, no re-analysis of RDS, no modification of source files.
# Clinicopathological grade audit.
root <- Sys.getenv("CESC_PROJECT_ROOT", unset="")
out <- file.path(root,"R1_Revision/04_Results/16A_Grade_QC")
stopifnot(dir.exists(root))
dir.create(out, recursive=TRUE, showWarnings=FALSE)
write_out <- function(x, f) write.csv(x, file.path(out,f), row.names=FALSE, na="")
read_csv <- function(p) read.csv(p, check.names=FALSE, stringsAsFactors=FALSE,
                                na.strings=c("", "NA"))
cat("\n===== STEP 1: GRADE CORRECTION =====\n")
grade_path <- file.path(root, "R1_Revision/04_Results/15_TCGA_Selection_Bias/06_305_Patient_Clinical_Selection_Audit.csv")
if (file.exists(grade_path)) {
  d <- read_csv(grade_path)
  stopifnot(all(c("Inclusion","grade") %in% names(d)))
  group <- factor(d$Inclusion, levels=c("Included","Excluded"))
  stopifnot(!anyNA(group))
  raw_grade <- toupper(trimws(as.character(d$grade)))
  valid <- !is.na(raw_grade) & raw_grade %in% paste0("G",1:4)
  grade <- factor(ifelse(valid,raw_grade,NA_character_), levels=paste0("G",1:4))
  counts <- table(group, grade)
  known <- rowSums(counts)
  n <- as.integer(table(group))
  missing <- n-known
  missing_tab <- cbind(Known=known, Missing=missing)
  p_grade <- if (all(known>0)) fisher.test(counts[, colSums(counts)>0,drop=FALSE])$p.value else NA_real_
  p_missing <- if (all(n>0) && all(colSums(missing_tab)>0)) fisher.test(missing_tab)$p.value else NA_real_
  g <- data.frame(Grade=colnames(counts),
                  Included_N=as.integer(counts[1,]),
                  Included_pct_of_known=100*as.integer(counts[1,])/known[1],
                  Excluded_N=as.integer(counts[2,]),
                  Excluded_pct_of_known=100*as.integer(counts[2,])/known[2],
                  Global_Fisher_P=p_grade)
  m <- data.frame(Group=levels(group), Total=n, Known=as.integer(known),
                  Missing=as.integer(missing), Missing_pct=100*missing/n,
                  Missingness_Fisher_P=p_missing)
  write_out(g,"01_Grade_Corrected_Comparison.csv")
  write_out(m,"02_Grade_Missingness.csv")
  write_out(as.data.frame(table(Group=group,
             Original_grade=ifelse(is.na(raw_grade),"(missing)",raw_grade))),
             "03_Grade_Original_Encoding.csv")
  print(g,row.names=FALSE); print(m,row.names=FALSE)
  cat("Grade source:",grade_path,"\n")
} else {
  stop("Required grade audit input missing: ",grade_path)
}
