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

# R1 step 18A: private evidence freeze for manuscript editing.
# No refitting, no downloads, no changes to source scripts or results.
# Copies aggregate result files and selected figures ONLY, not patient-level
# tables, expression matrices, clinical raw files, fitted RDS or archives.
# This is a PRIVATE review package, not a release package for Zenodo/GitHub.
root <- file.path(Sys.getenv("CESC_PROJECT_ROOT", unset = ""), "R1_Revision")
results <- file.path(root,"04_Results")
data_dir <- file.path(root,"02_Data")
script_dir <- file.path(root,"03_R_Scripts")
stopifnot(dir.exists(root),dir.exists(results))
freeze_root <- file.path(root,"05_Freeze")
dir.create(freeze_root,recursive=TRUE,showWarnings=FALSE)
stamp <- format(Sys.time(),"%Y%m%d_%H%M%S")
out <- file.path(freeze_root,paste0("R1_Evidence_",stamp))
if(dir.exists(out)) stop("Freeze directory already exists. Run again after one second.")
dir.create(out,recursive=TRUE)
write_out <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na="")
read_csv <- function(p) read.csv(p,stringsAsFactors=FALSE,check.names=FALSE,na.strings=c("","NA"))
norm <- function(p) normalizePath(p,winslash="/",mustWork=FALSE)
allfiles <- unique(unlist(lapply(c(results,data_dir)[dir.exists(c(results,data_dir))],
  function(p) list.files(p,recursive=TRUE,full.names=TRUE)),use.names=FALSE))
allfiles <- norm(allfiles[!dir.exists(allfiles)])
# Explicit directory names for verified recent steps; search by exact anchor when unknown.
# Optional override example (isolated project only):
# overrides <- c(Paired_SE=file.path(results,"10_SE_Deconvolution_Agreement"))
overrides <- character()
groups <- list()
add_group <- function(g,reviewer,anchor,preferred,required,optional=character()) {
 groups[[g]] <<- list(reviewer=reviewer,anchor=anchor,preferred=preferred,
                     required=unique(c(anchor,required)),optional=optional)
}
add_group("Uniform_deconvolution","R1 Major 5","Uniform_SE_Deconvolution_Summary.csv",NULL,
 c("SE_Deconvolution_Parameters.csv","TCGA_CESC_SE_Distribution_Summary.csv","CGCI_SE_Distribution_Summary.csv"),
 c("SE_Deconvolution_Input_MD5.csv","R_SessionInfo.txt"))
add_group("Paired_SE","R1 Major 5","02_SE_Agreement_Statistics.csv",NULL,
 c("04_Paired_SE_Cox_Results.csv","05_SE8_Cox_Comparison.csv"),
 c("Figure_SE8_Bland_Altman.pdf","Figure_SE8_Cox_Comparison.pdf",
   "Figure_SE8_Original_vs_Recomputed.pdf","R_SessionInfo.txt"))
add_group("CGCI_Survival","R1 Major 5; R2 5,7","06_CGCI_Nested_Cox_Models.csv",
 file.path(results,"11_CGCI_Survival"),
 c("04_CGCI_Nine_SE_Univariate_Cox.csv","05_CGCI_HIV_Matched_Cox.csv",
   "07_CGCI_Squamous_Sensitivity.csv","08_CGCI_Legacy_OS_Sensitivity.csv","09_CGCI_Cohort_Summary.csv"),
 c("R_SessionInfo.txt"))
add_group("Immune_Correlations","R1 Major 1","02_Immune_Correlation_Matrix.csv",
 file.path(results,"12_Immune_Adjusted_Analysis"),character())
add_group("Immune_Cox","R1 Major 1","02_Immune_Cox_Results.csv",
 file.path(results,"12_Immune_Adjusted_Analysis/13B_Cox_Immune_Adjusted"),
 c("01_Cohort_QC.csv","03_Immune_Nested_Model_Comparison.csv","04_SE8_Coefficient_Attenuation.csv",
   "05_Histology_Immune_Adjusted_Models.csv","06_PH_Diagnostics.csv"),"07_SessionInfo.txt")
add_group("Time_varying_OS","R1 Major 1; Minor 3; R2 7","04_Time_Varying_LRT.csv",
 file.path(results,"12_Immune_Adjusted_Analysis/13C_Time_Varying_Cox"),
 c("01_Time_Varying_Cohort_QC.csv","02_Time_Varying_Model_Fit.csv","03_Time_Varying_Coefficients.csv",
   "05_Time_Specific_HR.csv","06_Static_PH_Check.csv"),"07_SessionInfo.txt")
add_group("Compositional","R1 Major 3; Minor 2","04_SE8_Cox_ALR_CLR.csv",
 file.path(results,"12_Immune_Adjusted_Analysis/14A_Compositional_ALR_CLR"),
 c("01_Compositional_QC.csv","02_Component_Near_Zero_QC.csv","03_Cohort_QC.csv",
   "05_PH_Diagnostics_ALR_CLR.csv","06_Nine_SE_Univariate_FDR.csv","07_Histology_ALR_CLR.csv",
   "08_Exploratory_Joint_ALR.csv","09_Time_Varying_LRT_ALR_CLR.csv","10_Transform_Spearman_Correlations.csv"),
 "11_SessionInfo.txt")
add_group("Tertile_RCS","R1 Major 3","03_Tertile_Cox.csv",
 file.path(results,"12_Immune_Adjusted_Analysis/14B_14C_Tertile_and_RCS"),
 c("01_Tertile_Cutpoints_and_RCS_Knots.csv","02_Tertile_Group_QC.csv",
   "04_Tertile_Global_and_Trend_Tests.csv","05_RCS_Overall_and_Nonlinear_Tests.csv",
   "06_RCS_Curve_Data.csv","07_PH_Diagnostics.csv","08_KM_At_Risk_and_Logrank.csv"),
 c("09_SessionInfo.txt","Figure_RCS_Adjusted.pdf","Figure_Tertile_KM.pdf"))
add_group("Selection_Bias","R1 Major 7; R2 3","01_Cohort_Flow.csv",
 file.path(results,"15_TCGA_Selection_Bias"),
 c("04_Continuous_Baseline_Comparison.csv","07_Exclusion_Reasons.csv",
   "09_Archived_Cohort_Reproduction_QC.csv","10_Categorical_Baseline_Comparison.csv"),
 "11_SessionInfo.txt")
add_group("Grade_QC","R1 Major 7","01_Grade_Corrected_Comparison.csv",
 file.path(results,"16A_Grade_QC"),
 c("02_Grade_Missingness.csv","03_Grade_Original_Encoding.csv"))
add_group("Baseline_Endpoints","R1 Major 6,7","01_Cohort_Baseline_Table.csv",
 file.path(results,"17A_Endpoint_and_Baseline_Audit"),
 c("02_Median_Followup_Reverse_KM.csv","05_Endpoint_Availability.csv",
   "06_Archived_OS_vs_CDR_OS_QC.csv","12_Treatment_Source_Check.csv"),"09_SessionInfo.txt")
add_group("PFI_DSS","R1 Major 6","08_SE8_Endpoint_Cox_Summary.csv",
 file.path(results,"17B_PFI_DSS_Cox"),
 c("01_Fixed_Scaling_Parameters.csv","02_Endpoint_Model_Cohorts.csv","04_All_Cox_Coefficients.csv",
   "05_PH_Diagnostics.csv","06_Nested_Model_Comparisons.csv","07_SE8_Coefficient_Attenuation.csv",
   "09_PH_Flags.csv","10_Model_Warnings.csv","11_Analysis_Notes.txt"),
 c("12_SessionInfo.txt","Figure_TCGA_Endpoint_Forest.pdf"))
add_group("DSS_NonPH","R1 Major 6","06_DSS_Nested_LRT.csv",
 file.path(results,"17C_DSS_PH_Sensitivity"),
 c("01_Cohort_QC.csv","02_Stage_Stratum_QC.csv","03_Static_17B_Reproduction.csv",
   "04_DSS_Model_Fit.csv","05_DSS_Coefficients.csv","07_DSS_Time_Specific_HR.csv",
   "08_DSS_Static_PH.csv","09_Model_Warnings.csv","10_Analysis_Notes.txt"),"11_SessionInfo.txt")
# Exact expected folders take precedence. Conflicting alternatives are reported,
# never automatically used if the expected folder is absent.
status <- list(); candidates <- list(); manifest <- list()
group_paths <- list()
record_status <- function(g,req,name,src,st) {
 status[[length(status)+1L]] <<- data.frame(Group=g,Review_item=groups[[g]]$reviewer,
    Required=req,File=name,Source=src,Status=st,stringsAsFactors=FALSE)
}
for(g in names(groups)) {
 spec <- groups[[g]]
 hits <- allfiles[tolower(basename(allfiles))==tolower(spec$anchor)]
 if(length(hits)) {
  candidates[[length(candidates)+1L]] <- data.frame(Group=g,Anchor=spec$anchor,Path=hits,
                      MD5=unname(tools::md5sum(hits)),stringsAsFactors=FALSE)
 }
 folder <- NULL
 if(g%in%names(overrides)) {
  p <- overrides[[g]]
  if(file.exists(file.path(p,spec$anchor))) folder<-norm(p)
 } else if(!is.null(spec$preferred)&&file.exists(file.path(spec$preferred,spec$anchor))) {
  folder<-norm(spec$preferred)
 } else if(length(hits)==1L) {
  folder<-dirname(hits)
 } else if(length(hits)>1L) {
  # Identical anchors alone do not guarantee all other files are identical.
  # Require explicit folder choice when multiple candidates remain.
  folder<-NULL
 }
 if(is.null(folder)) {
  for(name in spec$required) record_status(g,TRUE,name,"",
      if(length(hits)>1L) "Ambiguous_anchor" else "Missing_anchor_or_invalid_override")
  for(name in spec$optional) record_status(g,FALSE,name,"","Group_not_resolved")
  next
 }
 group_paths[[g]] <- folder
 dir.create(file.path(out,"Evidence",g),recursive=TRUE,showWarnings=FALSE)
 for(name in unique(c(spec$required,spec$optional))) {
  required <- name%in%spec$required
  src <- file.path(folder,name)
  if(!file.exists(src)) {
   record_status(g,required,name,src,"Missing_file")
   next
  }
  dest <- file.path(out,"Evidence",g,name)
  info<-file.info(src)
  if(!isTRUE(info$size<=12*1024^2)) {
   record_status(g,required,name,src,"Size_cap")
   next
  }
  ok<-file.copy(src,dest,overwrite=FALSE)
  h1<-unname(tools::md5sum(src));h2<-unname(tools::md5sum(dest))
  verified<-isTRUE(ok)&&!is.na(h1)&&identical(h1,h2)
  record_status(g,required,name,src,if(verified)"Verified" else "Copy_or_hash_failed")
  if(verified) manifest[[length(manifest)+1L]]<-data.frame(Group=g,File=name,
     Source=src,Relative_copy=paste("Evidence",g,name,sep="/"),Bytes=info$size,
     Source_MD5=h1,Copy_MD5=h2,Source_modified=as.character(info$mtime))
 }
}
st<-do.call(rbind,status)
write_out(st,"01_Freeze_File_Status.csv")
mf<-if(length(manifest)) do.call(rbind,manifest) else data.frame()
ca<-if(length(candidates)) do.call(rbind,candidates) else data.frame()
write_out(mf,"02_Freeze_MD5_Manifest.csv")
write_out(ca,"03_Anchor_Candidates.csv")
# Script inventory, not a public code release: list versions for later selection.
scripts<-if(dir.exists(script_dir)) list.files(script_dir,pattern="\\.[Rr]$",recursive=TRUE,full.names=TRUE) else character()
if(length(scripts)) {
 si<-file.info(scripts)
 sc<-data.frame(File=basename(scripts),Path=norm(scripts),Bytes=si$size,
                Modified=as.character(si$mtime),MD5=unname(tools::md5sum(scripts)))
} else {
 sc<-data.frame(File=character(),Path=character(),Bytes=numeric(),Modified=character(),MD5=character())
}
write_out(sc,"04_R_Script_Inventory.csv")
# Verify key frozen cohort totals and 17B->17C static reproduction.
qc<-list()
add_qc<-function(name,pass,detail) qc[[length(qc)+1L]]<<-data.frame(Check=name,
 Status=if(isTRUE(pass))"PASS" else if(isFALSE(pass))"FAIL" else "NOT_CHECKED",Detail=detail)
get_copy<-function(g,n) file.path(out,"Evidence",g,n)
check_table<-function(g,n,fun) {
 p<-get_copy(g,n)
 if(!file.exists(p)) {
  add_qc(paste(g,n),NA,"File not frozen")
  return(invisible(NULL))
 }
 tryCatch(fun(read_csv(p)),error=function(e) add_qc(paste(g,n),FALSE,conditionMessage(e)))
}
check_table("PFI_DSS","02_Endpoint_Model_Cohorts.csv",function(d) {
 x<-d[match(c("OS_archive","OS_CDR","PFI_CDR","DSS_CDR"),d$Endpoint),]
 add_qc("Endpoint cohort N/events",all(x$Eligible_N==c(291,291,291,287))&&
    all(x$Eligible_Events==c(72,71,71,54))&&all(x$Common_CC_N==c(279,279,279,275))&&
    all(x$Common_CC_Events==c(70,70,69,53)),"OS archive/CDR, PFI, DSS")
})
check_table("DSS_NonPH","03_Static_17B_Reproduction.csv",function(d)
 add_qc("DSS static reproduction",nrow(d)==2L&&all(abs(d$Absolute_difference)<1e-6),
        "Expected two SE8 versions, absolute HR difference <1e-6"))
check_table("DSS_NonPH","01_Cohort_QC.csv",function(d)
 add_qc("DSS final model cohort",nrow(d)==1L&&d$N==275&&d$Events==53,"275 patients; 53 events"))
check_table("Baseline_Endpoints","02_Median_Followup_Reverse_KM.csv",function(d)
 add_qc("Follow-up cohort",all(c(291,112)%in%d$N)&&all(c(72,71)%in%d$Events),
        "TCGA 291/72; CGCI 112/71"))
check_table("PFI_DSS","10_Model_Warnings.csv",function(d)
 add_qc("17B warnings",nrow(d)==0L,paste(nrow(d),"warnings")))
check_table("DSS_NonPH","09_Model_Warnings.csv",function(d)
 add_qc("17C warnings",nrow(d)==0L,paste(nrow(d),"warnings")))
q<-do.call(rbind,qc)
write_out(q,"05_Key_Result_QC.csv")
pending<-st[st$Required&st$Status!="Verified",,drop=FALSE]
write_out(pending,"06_Unresolved_Required_Files.csv")
group_summary<-do.call(rbind,lapply(names(groups),function(g) {
 x<-st[st$Group==g,]
 data.frame(Group=g,Review_item=groups[[g]]$reviewer,Required=sum(x$Required),
        Verified_required=sum(x$Required&x$Status=="Verified"),
        Unresolved_required=sum(x$Required&x$Status!="Verified"),
        Resolved_folder=if(g%in%names(group_paths)) group_paths[[g]] else "")
}))
write_out(group_summary,"07_Freeze_Group_Summary.csv")
writeLines(c("PRIVATE MANUSCRIPT REVIEW PACKAGE. Not approved for public release.",
 "No analysis rerun; no patient-level tables, raw clinical data, expression matrices, RDS or archives copied.",
 "Grade categories in Selection_Bias/10_Categorical_Baseline_Comparison.csv may use old GX encoding. Use Grade_QC for the final grade comparison.",
 "Original S13 SE8 is sensitivity; recomputed TPM SE8 used in primary revised bulk analysis; numerical choices require author confirmation.",
 "Clinicopathological grade audit retained.",
 "The exact MD5 manifest proves byte identity only, not statistical validity or permission to share.",
 "Review scripts inventory and public release provenance separately; do not upload this package to a repository.",
 "Review 06_Unresolved_Required_Files.csv and 05_Key_Result_QC.csv before using the results.",
 "If an anchor is ambiguous, set the relevant named directory in overrides and rerun; a new timestamped directory will be created."),
 file.path(out,"08_README_PRIVATE.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"09_SessionInfo.txt"))
cat("\n===== R1 PRIVATE EVIDENCE FREEZE =====\n")
print(group_summary[,c("Group","Required","Verified_required","Unresolved_required")],row.names=FALSE)
print(q,row.names=FALSE)
cat("Verified copies:",sum(st$Status=="Verified"),"\n")
cat("Unresolved required files:",nrow(pending),"\n")
cat("Output:",out,"\n")
if(nrow(pending)||any(q$Status!="PASS")) {
 cat("STATUS: REVIEW REQUIRED. Do not treat evidence freeze as complete.\n")
} else {
 cat("STATUS: AGGREGATE EVIDENCE COPIED AND KEY CHECKS PASSED. Author review still required.\n")
}
