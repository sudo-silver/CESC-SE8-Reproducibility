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

# R1 reviewer 2 comment 3: selection audit, 305 S13 patients vs 291 archived OS patients.
# Reads archived original clinical cache; never redefines the eligible survival cohort.
# No online download, no new survival endpoints, no modification of source files.
root <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")
s13_file <- file.path(root,"data/processed/CESC_SE_original_S13.csv")
included_file <- file.path(root,"data/processed/CESC_SE_clinical_merged_patient_level.csv")
clinical_file <- file.path(root,"data/raw/TCGA_CESC_clinical_GDC.csv")
out <- file.path(root,"R1_Revision/04_Results/15_TCGA_Selection_Bias")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
find_input <- function(path,optional=FALSE) {
  if (file.exists(path)) return(path)
  search_roots <- file.path(root,c("data","R1_Revision","results"))
  all <- unlist(lapply(search_roots[dir.exists(search_roots)],function(p)
    list.files(p,recursive=TRUE,full.names=TRUE)),use.names=FALSE)
  hit <- unique(all[tolower(basename(all))==tolower(basename(path))])
  if (length(hit)==1L) return(hit)
  print(hit)
  if (optional) {
    warning("No unique archived GDC clinical cache. Only SE-abundance comparison will run.")
    return(NA_character_)
  }
  stop("Set the exact input path at the top of the script: ",basename(path))
}
s13_file <- find_input(s13_file)
included_file <- find_input(included_file)
clinical_file <- find_input(clinical_file,TRUE)
if (is.na(clinical_file)) {
  out <- paste0(out,"_PARTIAL")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
}
read_csv <- function(p) read.csv(p,stringsAsFactors=FALSE,check.names=FALSE,
                                na.strings=c("","NA"))
write_out <- function(x,name) write.csv(x,file.path(out,name),row.names=FALSE,na="")
files <- c(S13=s13_file,Archived_included=included_file,Original_GDC_cache=clinical_file)
provenance <- data.frame(Source=names(files),Path=unname(files),
  Exists=!is.na(files)&file.exists(files),MD5=NA_character_)
ok <- which(provenance$Exists)
provenance$MD5[ok] <- unname(tools::md5sum(provenance$Path[ok]))
write_out(provenance,"00_Input_Provenance.csv")
cat("Input provenance:\n"); print(provenance,row.names=FALSE)

s <- read_csv(s13_file); a <- read_csv(included_file)
req_s <- c("patient_id","Sample","Cancer","NonSE","SE8")
req_a <- c("patient_id","Sample","NonSE","SE8","age","stage_raw","stage_group",
           "diagnosis_raw","histology_group","OS_days","OS_event")
stopifnot(all(req_s%in%names(s)),all(req_a%in%names(a)),
          !anyNA(s$patient_id),!anyNA(a$patient_id),!anyDuplicated(a$patient_id),
          !anyNA(s$Sample),!anyDuplicated(s$Sample),all(s$Cancer=="CESC"),
          all(substr(s$Sample,1,12)==s$patient_id),all(a$OS_days>0),
          all(a$OS_event%in%c(0,1)),all(a$patient_id%in%s$patient_id))
# Reuse actual archived retained sample for included patients, do not select anew.
key <- function(p,q) paste(p,q,sep="|")
ix <- match(key(a$patient_id,a$Sample),key(s$patient_id,s$Sample))
stopifnot(!anyNA(ix),max(abs(a$SE8-s$SE8[ix]))<1e-8,
          max(abs(a$NonSE-s$NonSE[ix]))<1e-8)
ex <- s[!s$patient_id%in%a$patient_id,,drop=FALSE]
if (anyDuplicated(ex$patient_id)) stop("An excluded patient has multiple samples; audit before aggregation.")
stopifnot(nrow(s)==307,length(unique(s$patient_id))==305,nrow(a)==291,
          nrow(ex)==14)
p <- rbind(data.frame(patient_id=a$patient_id, Sample=a$Sample,
     Inclusion="Included",SE8=a$SE8,NonSE=a$NonSE),
     data.frame(patient_id=ex$patient_id,Sample=ex$Sample,
     Inclusion="Excluded",SE8=ex$SE8,NonSE=ex$NonSE))
p$Inclusion <- factor(p$Inclusion,levels=c("Included","Excluded"))
stopifnot(nrow(p)==305,!anyDuplicated(p$patient_id))
flow <- data.frame(Step=c("Original S13 samples","Unique S13 patients",
  "Extra sample records (not extra patients)","Archived OS included patients",
  "Archived OS excluded patients","Archived OS included deaths"),
  N=c(nrow(s),length(unique(s$patient_id)),nrow(s)-length(unique(s$patient_id)),
    nrow(a),nrow(ex),sum(a$OS_event)))
write_out(flow,"01_Cohort_Flow.csv")
dup <- s[s$patient_id%in%s$patient_id[duplicated(s$patient_id)],,drop=FALSE]
dup$Kept_in_archived_cohort <- key(dup$patient_id,dup$Sample)%in%key(a$patient_id,a$Sample)
write_out(dup,"02_Duplicate_Sample_Audit.csv")
write_out(p,"03_Patient_Inclusion_Abundance.csv")

# Two groups: statistical tests and SMD, with missing data shown separately.
# Continuous SMD = (excluded mean - included mean)/sqrt(mean of group variances).
smd_cont <- function(x,y) {
  if (length(x)<2 || length(y)<2) return(NA_real_)
  den <- sqrt((var(x)+var(y))/2)
  if (!is.finite(den)||den==0) return(NA_real_)
  (mean(y)-mean(x))/den
}
smd_binary <- function(p0,p1) {
  den <- sqrt((p0*(1-p0)+p1*(1-p1))/2)
  if (!is.finite(den)||den==0) return(NA_real_)
  (p1-p0)/den
}
safe_fisher <- function(x) {
  if (nrow(x)<2 || ncol(x)<2 || any(rowSums(x)==0)||any(colSums(x)==0))
    return(NA_real_)
  tryCatch(fisher.test(x,workspace=2e7)$p.value,
    error=function(e) { warning(conditionMessage(e)); NA_real_ })
}
miss_table <- function(x,g) {
  m <- is.na(x)
  c(Included=sum(m&g=="Included"),Excluded=sum(m&g=="Excluded"),
    P=safe_fisher(table(g,factor(m,levels=c(FALSE,TRUE)))))
}
cq <- function(x) if (length(x)) unname(quantile(x,c(.25,.5,.75),type=7)) else rep(NA_real_,3)
continuous <- function(x,g,label) {
  x[!is.finite(x)] <- NA_real_; i <- x[g=="Included"&!is.na(x)]
  e <- x[g=="Excluded"&!is.na(x)]; q0 <- cq(i); q1 <- cq(e); m <- miss_table(x,g)
  pv <- if (length(i)&&length(e)) wilcox.test(i,e,exact=FALSE)$p.value else NA_real_
  data.frame(Variable=label,N_included=length(i),Median_included=q0[2],
    Q1_included=q0[1],Q3_included=q0[3],N_excluded=length(e),Median_excluded=q1[2],
    Q1_excluded=q1[1],Q3_excluded=q1[3],Missing_included=m["Included"],
    Missing_excluded=m["Excluded"],Missingness_P=m["P"],Wilcoxon_P=pv,
    SMD_excluded_minus_included=smd_cont(i,e),row.names=NULL)
}
categorical <- function(x,g,label) {
  m <- miss_table(x,g); keep <- !is.na(x)
  lev <- sort(unique(as.character(x[keep])))
  if (!length(lev)) lev <- "(No observed values)"
  n0 <- sum(keep&g=="Included"); n1 <- sum(keep&g=="Excluded")
  tab <- table(factor(g[keep],levels=c("Included","Excluded")),factor(x[keep],levels=lev))
  pv <- safe_fisher(tab)
  do.call(rbind,lapply(seq_along(lev),function(j) {
    p0 <- if(n0) tab[1,j]/n0 else NA_real_
    p1 <- if(n1) tab[2,j]/n1 else NA_real_
    data.frame(Variable=label,Level=lev[j],N_observed_included=n0,
      Count_included=tab[1,j],Pct_among_observed_included=100*p0,
      N_observed_excluded=n1,Count_excluded=tab[2,j],Pct_among_observed_excluded=100*p1,
      Missing_included=m["Included"],Missing_excluded=m["Excluded"],Missingness_P=m["P"],
      Fisher_global_P=pv,SMD_excluded_minus_included=smd_binary(p0,p1),row.names=NULL)
  }))
}
res_cont <- list(continuous(100*p$SE8,p$Inclusion,"SE8 (%)"),
                 continuous(100*p$NonSE,p$Inclusion,"NonSE (%)"))
write_out(do.call(rbind,res_cont),"04_Continuous_Baseline_Comparison.csv")

if (is.na(clinical_file)) {
  cat("\n===== PARTIAL COMPLETION =====\n")
  cat("S13 and inclusion data verified; GDC cache is missing.\n")
  cat("Locate TCGA_CESC_clinical_GDC.csv from original 02_merge_TCGA_clinical_and_survival.R.\n")
  cat("Do not infer missing age/stage/histology from the 291 included records.\n")
  print(flow,row.names=FALSE); print(do.call(rbind,res_cont),row.names=FALSE)
} else {
  raw <- read_csv(clinical_file)
  # GDC cache contained snake_case fields in original 02 script; normalize headers.
  nm <- tolower(gsub("[^A-Za-z0-9]+","_",names(raw)))
  nm <- gsub("^_+|_+$","",nm)
  stopifnot(!anyDuplicated(nm)); names(raw) <- nm
  writeLines(names(raw),file.path(out,"05_Original_GDC_Column_Names.txt"))
  # Reproduce original ordered column fallback, retaining audit provenance.
  first_existing <- function(candidates,required=FALSE) {
    hit <- intersect(candidates,names(raw))
    if (!length(hit)) {
      if (required) stop("Missing original GDC field(s): ",paste(candidates,collapse=", "))
      return(rep(NA_character_,nrow(raw)))
    }
    v <- as.character(raw[[hit[1]]])
    if(length(hit)>1) for(k in hit[-1]) {
      miss <- is.na(v)|v%in%c("","not reported","Not Reported")
      v[miss] <- as.character(raw[[k]])[miss]
    }
    v
  }
  num <- function(x) suppressWarnings(as.numeric(x))
  clean_missing <- function(x) {
    x <- trimws(as.character(x)); x[tolower(x)%in%c("","na","n/a","unknown","not reported",
      "not available","not applicable","[not available]","[not applicable]","--")] <- NA_character_; x
  }
  pid <- substr(first_existing(c("submitter_id","case_submitter_id","bcr_patient_barcode"),TRUE),1,12)
  age <- num(first_existing(c("age_at_index","age_at_diagnosis"),TRUE))
  if (any(is.finite(age)) && median(age[is.finite(age)])>200) age <- age/365.25
  vital <- first_existing("vital_status",TRUE)
  death <- num(first_existing("days_to_death"))
  follow <- num(first_existing(c("days_to_last_follow_up","days_to_last_known_alive")))
  stage <- first_existing(c("figo_stage","ajcc_pathologic_stage","ajcc_clinical_stage","tumor_stage"))
  hist <- first_existing(c("primary_diagnosis","morphology","histological_type"))
  grade <- first_existing(c("tumor_grade","grade","histological_grade"))
  # Legacy original code treated any status other than dead/deceased as 0.
  # Mirror only for reproducing archival selection: flag unrecognized vital status separately.
  vlow <- tolower(vital)
  event_legacy <- as.integer(vlow%in%c("dead","deceased"))
  os_legacy <- ifelse(event_legacy==1,death,follow)
  status_known <- tolower(trimws(vital))%in%c("dead","deceased","alive","living")
  x <- data.frame(patient_id=pid,Original_row=seq_len(nrow(raw)),age=age,
    vital_status_raw=vital,days_to_death=death,days_to_last_follow_up=follow,
    OS_event_legacy=event_legacy,OS_days_legacy=os_legacy,
    Status_known=status_known,stage_raw=stage,diagnosis_raw=hist,grade_raw=grade)
  x <- x[!is.na(x$patient_id)&grepl("^TCGA-",x$patient_id),,drop=FALSE]
  if (!nrow(x)) stop("No patient barcodes found in original GDC cache.")
  # Original arrange(patient_id, desc(!is.na(OS_months))) then distinct(patient_id).
  x <- x[order(x$patient_id,is.na(x$OS_days_legacy),x$Original_row),,drop=FALSE]
  x$Multiple_clinical_rows <- duplicated(x$patient_id)|duplicated(x$patient_id,fromLast=TRUE)
  x <- x[!duplicated(x$patient_id),,drop=FALSE]
  j <- match(p$patient_id,x$patient_id)
  audit <- cbind(p,Clinical_match=!is.na(j),x[j,setdiff(names(x),"patient_id"),drop=FALSE])
  audit$Legacy_positive_OS <- !is.na(j)&is.finite(audit$OS_days_legacy)&audit$OS_days_legacy>0
  audit$Reason <- ifelse(audit$Inclusion=="Included","Archived included",
    ifelse(!audit$Clinical_match,"No matched GDC clinical record",
      ifelse(!is.finite(audit$OS_days_legacy),"Missing/nonfinite original OS time",
        ifelse(audit$OS_days_legacy<=0,"Nonpositive original OS time",
          "Positive original OS time but excluded: investigate"))))
  # Compare baseline characteristics from same cached GDC source for both groups.
  # Stage uses explicit Roman FIGO codes to avoid classifying 'not applicable' as stage I.
  st <- toupper(clean_missing(audit$stage_raw))
  st <- gsub("^(FIGO[[:space:]]+)?STAGE[[:space:]]*","",st)
  st <- gsub("^FIGO[[:space:]]*","",st)
  st <- gsub("[[:space:]]+","",st)
  audit$stage_group <- ifelse(grepl("^(III|IV)[ABC]?[0-9]?$",st),"III-IV",
    ifelse(grepl("^(I|II)[ABC]?[0-9]?$",st),"I-II",NA_character_))
  dx <- tolower(clean_missing(audit$diagnosis_raw))
  audit$histology_group <- ifelse(is.na(dx),NA_character_,
    ifelse(grepl("squamous",dx),"Squamous",
      ifelse(grepl("adenocarcinoma",dx),"Adenocarcinoma","Other")))
  audit$grade <- clean_missing(audit$grade_raw)
  write_out(audit,"06_305_Patient_Clinical_Selection_Audit.csv")
  reasons <- as.data.frame(table(audit$Reason[audit$Inclusion=="Excluded"]))
  names(reasons) <- c("Exclusion_reason","N")
  write_out(reasons,"07_Exclusion_Reasons.csv")
  write_out(audit[audit$Inclusion=="Excluded",,drop=FALSE],"08_14_Excluded_Patients.csv")
  inc <- audit[match(a$patient_id,audit$patient_id),,drop=FALSE]
  same_num <- function(x,y) (is.na(x)&is.na(y))|
    (!is.na(x)&!is.na(y)&abs(x-y)<1e-8)
  same_str <- function(x,y) (is.na(x)&is.na(y))|(!is.na(x)&!is.na(y)&x==y)
  match_qc <- data.frame(Field=c("Age","OS_days","OS_event_legacy","Stage_group","Histology_group"),
    Matched=c(sum(same_num(inc$age,a$age)),sum(same_num(inc$OS_days_legacy,a$OS_days)),
      sum(same_num(inc$OS_event_legacy,a$OS_event)),sum(same_str(inc$stage_group,a$stage_group)),
      sum(same_str(inc$histology_group,a$histology_group))),N=nrow(a))
  match_qc$Disagreement <- match_qc$N-match_qc$Matched
  write_out(match_qc,"09_Archived_Cohort_Reproduction_QC.csv")
  # Never overwrite the cohort: flag a mismatch for investigation.
  if (any(match_qc$Disagreement>0)) warning("GDC cache differs from archived cohort: inspect QC before reporting.")
  if(any(audit$Inclusion=="Excluded"&audit$Legacy_positive_OS))
    warning("Excluded patients with potentially usable original OS: investigate.")
  if(any(audit$Inclusion=="Included"&!audit$Status_known,na.rm=TRUE))
    warning("Original code censored an unrecognized status; audit before interpretation.")
  res_cont <- c(res_cont,list(continuous(audit$age,audit$Inclusion,"Age (years)")))
  write_out(do.call(rbind,res_cont),"04_Continuous_Baseline_Comparison.csv")
  cats <- rbind(categorical(audit$stage_group,audit$Inclusion,"Stage"),
                categorical(audit$histology_group,audit$Inclusion,"Histology"),
                categorical(audit$grade,audit$Inclusion,"Grade (if available)"))
  write_out(cats,"10_Categorical_Baseline_Comparison.csv")
  cat("\n===== EXCLUSION REASONS =====\n"); print(reasons,row.names=FALSE)
  cat("\n===== ARCHIVED COHORT AGREEMENT =====\n"); print(match_qc,row.names=FALSE)
  cat("\n===== CONTINUOUS COMPARISON =====\n"); print(do.call(rbind,res_cont),row.names=FALSE)
  cat("\n===== CATEGORICAL COMPARISON =====\n"); print(cats,row.names=FALSE)
  cat("\n===== 15 ANALYSIS OUTPUT WRITTEN =====\n")
}
writeLines(capture.output(sessionInfo()),file.path(out,"11_SessionInfo.txt"))
cat("Output directory:",out,"\n")
