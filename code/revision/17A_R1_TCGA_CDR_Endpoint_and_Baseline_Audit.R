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

if (!nzchar(Sys.getenv("CGCI_LEGACY_ROOT", unset=""))) stop("Set CGCI_LEGACY_ROOT inside the isolated copy.")
# R1 step 17A: cohort baseline table, reverse-KM follow-up, and TCGA-CDR endpoint audit.
# No endpoint models or data downloads. No modification of prior analyses.
# Keep TCGA-CESC and TCGA-UCEC strictly separate.
root <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")
rev <- file.path(root,"R1_Revision")
out <- file.path(rev,"04_Results/17A_Endpoint_and_Baseline_Audit")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
# Set explicit paths only if the automatic search reports missing/ambiguous inputs.
tcga_audit_file <- NULL
tcga_model_file <- NULL
cgci_file <- NULL
cdr_file <- file.path(root,"R1_Revision","02_Data","TCGA-CDR.xlsx")
tcga_treatment_file <- file.path(root,"data/raw/TCGA_CESC_clinical_GDC.csv")
cgci_treatment_file <- file.path(Sys.getenv("CGCI_LEGACY_ROOT", unset = ""), "08_CGCI_external_validation/clinical.tsv")
if (!requireNamespace("survival",quietly=TRUE)) stop("Install survival first.")
read_csv <- function(p) read.csv(p,check.names=FALSE,stringsAsFactors=FALSE,
                                na.strings=c("","NA"))
write_out <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na="")
find_unique <- function(p,name) {
  if(!is.null(p)) {stopifnot(file.exists(p));return(p)}
  candidates <- list.files(rev,recursive=TRUE,full.names=TRUE)
  hits <- candidates[tolower(basename(candidates))==tolower(name)]
  if(length(hits)==1L) return(hits)
  print(hits)
  stop("Set the exact input path at the top of the script: ",name)
}
tcga_audit_file <- find_unique(tcga_audit_file,"06_305_Patient_Clinical_Selection_Audit.csv")
tcga_model_file <- find_unique(tcga_model_file,"03_TCGA_SE8_Immune_Model_Data.csv")
cgci_file <- find_unique(cgci_file,"03_CGCI_Validated_OS_Cohort.csv")
tcga_all <- read_csv(tcga_audit_file)
tm <- read_csv(tcga_model_file)
cg <- read_csv(cgci_file)
stopifnot(all(c("patient_id","Inclusion","age","stage_group","diagnosis_raw","grade",
                "OS_days_legacy","OS_event_legacy","SE8","histology_group")%in%names(tcga_all)))
stopifnot(all(c("patient_id","SE8_original","SE8_recomputed","OS_months","OS_event")%in%names(tm)))
stopifnot(all(c("patient_id","age","stage","histology","grade","HIV","OS_days","OS_event")%in%names(cg)))
for(d in list(tcga_all,tm,cg))
  stopifnot(!anyNA(d$patient_id),!anyDuplicated(d$patient_id))
tc <- tcga_all[tcga_all$Inclusion=="Included"&!is.na(tcga_all$Inclusion),,drop=FALSE]
stopifnot(nrow(tcga_all)==305L,nrow(tc)==291L,nrow(cg)==112L,
          nrow(tm)==291L,setequal(tc$patient_id,tm$patient_id))
stopifnot(all(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$",tcga_all$patient_id)),
          all(grepl("^HTMCP-",cg$patient_id)))
tm <- tm[match(tc$patient_id,tm$patient_id),,drop=FALSE]
stopifnot(identical(as.character(tm$patient_id),as.character(tc$patient_id)))
if(!all(tc$OS_event_legacy==tm$OS_event)) stop("Archived OS events differ from model data.")
if(!all(is.finite(tc$OS_days_legacy)&tc$OS_days_legacy>0&
        tc$OS_event_legacy%in%c(0,1)) ||
   !all(is.finite(cg$OS_days)&cg$OS_days>0&cg$OS_event%in%c(0,1)))
  stop("Invalid existing OS endpoint; check prior audit.")
cat("\n===== COHORTS AND INPUTS =====\n")
cat("TCGA original source: ",nrow(tcga_all),"patients.\n")
cat("TCGA archived OS cohort: ",nrow(tc),"patients;",sum(tc$OS_event_legacy),"events.\n")
cat("CGCI validated OS cohort: ",nrow(cg),"patients;",sum(cg$OS_event),"events.\n")
paths <- c(TCGA_selection=tcga_audit_file,TCGA_model=tcga_model_file,CGCI_validated=cgci_file)
prov <- data.frame(Source=names(paths),Path=unname(paths),
                   MD5=unname(tools::md5sum(paths)), stringsAsFactors=FALSE)
write_out(prov,"00_Input_Provenance.csv")

# Baseline table: use each full audited OS cohort, not complete-case adjusted models.
# All categorical percentages use the full cohort denominator and include Unknown.
# Separate adenosquamous from pure squamous for the descriptive table ONLY;
# do not retrospectively change original modelling groups.
clean <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x)|toupper(x)%in%c("","NA","N/A","NOT REPORTED","NOT AVAILABLE",
                             "UNKNOWN","NOT APPLICABLE","--","NULL","GX")] <- NA_character_
  x
}
grade_group <- function(x) {
  x <- toupper(clean(x))
  x[!x%in%paste0("G",1:4)] <- NA_character_
  x
}
stage_group <- function(x) {
  x <- toupper(clean(x)); x <- sub("^STAGE[[:space:]]*","",x)
  x <- gsub("[[:space:]]","",x)
  ifelse(grepl("^(III|IV)[ABC]?[0-9]?$",x)|x=="III-IV","III-IV",
    ifelse(grepl("^(I|II)[ABC]?[0-9]?$",x)|x=="I-II","I-II",NA_character_))
}
hist_group <- function(x) {
  y <- tolower(clean(x))
  ifelse(is.na(y),NA_character_,
    ifelse(grepl("adenosquamous",y),"Adenosquamous",
    ifelse(grepl("squamous",y),"Squamous",
    ifelse(grepl("adenocarcinoma",y),"Adenocarcinoma",
    ifelse(grepl("neuroendocrine",y),"Neuroendocrine",
    ifelse(grepl("undifferentiated",y),"Undifferentiated","Other"))))))
}
tcstage <- stage_group(tc$stage_group); cgstage <- stage_group(cg$stage)
tchist <- hist_group(tc$diagnosis_raw); cghist <- hist_group(cg$histology)
tcgrade <- grade_group(tc$grade); cggrade <- grade_group(cg$grade)
cghiv <- clean(cg$HIV)
cghiv <- ifelse(tolower(cghiv)=="positive","Positive",
          ifelse(tolower(cghiv)=="negative","Negative",NA_character_))
with_unknown <- function(x) ifelse(is.na(x),"Unknown",x)
n1 <- nrow(tc); n2 <- nrow(cg)
fmt_n <- function(n,den) sprintf("%d (%.1f%%)",n,100*n/den)
fmt_age <- function(x) {
  v <- x[is.finite(x)]
  if(!length(v)) return("Not available")
  q <- quantile(v,c(.25,.5,.75),names=FALSE)
  sprintf("%.1f (%.1f-%.1f)",q[2],q[1],q[3])
}
rows <- list()
row <- function(v,l,a,b,note="") {
  rows[[length(rows)+1L]] <<- data.frame(Variable=v,Level=l,TCGA_CESC=a,CGCI=b,
                                          Note=note,stringsAsFactors=FALSE)
}
row("Cohort","Patients",as.character(n1),as.character(n2),"Audited OS cohorts")
row("Age (years)","Median (IQR)",fmt_age(tc$age),fmt_age(cg$age))
row("Age (years)","Available N",as.character(sum(is.finite(tc$age))),as.character(sum(is.finite(cg$age))))
row("Age (years)","Missing",fmt_n(sum(!is.finite(tc$age)),n1),fmt_n(sum(!is.finite(cg$age)),n2))
categorical <- function(var, x, y, levels, note="") {
  x <- with_unknown(x); y <- with_unknown(y)
  stopifnot(all(x%in%levels),all(y%in%levels))
  for(l in levels) row(var,l,fmt_n(sum(x==l),n1),fmt_n(sum(y==l),n2),note)
}
categorical("Stage",tcstage,cgstage,c("I-II","III-IV","Unknown"),
            "Source stage group; staging systems may differ between cohorts.")
categorical("Histology",tchist,cghist,c("Squamous","Adenocarcinoma","Adenosquamous",
            "Neuroendocrine","Undifferentiated","Other","Unknown"),
            "Descriptive categories; adenosquamous separate. Modelling groups unchanged.")
categorical("Grade",tcgrade,cggrade,c("G1","G2","G3","G4","Unknown"),
            "GX and other unclassified/missing grades treated as Unknown.")
for(l in c("Positive","Negative","Unknown"))
  row("HIV status",l,"Not available",fmt_n(sum(with_unknown(cghiv)==l),n2),
      "No verified TCGA HIV field in these inputs.")
# Treatment documentation is descriptive, not a baseline treatment covariate.
# "No" requires explicit no on every applicable record; absence is Unknown.
status <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[!x%in%c("yes","no")] <- "unknown"
  if(!length(x)) return("Unknown")
  if(any(x=="yes")) return("Recorded yes")
  if(all(x=="no")) return("Recorded no")
  "Unknown"
}
collapse_by_id <- function(ids,source_id,values) {
  groups <- split(values,source_id)
  vapply(ids,function(id) status(groups[[as.character(id)]]),character(1))
}
tct <- data.frame(patient_id=tc$patient_id, Radiation="Unknown", Pharmaceutical="Unknown")
cgt <- data.frame(patient_id=cg$patient_id, Radiation="Unknown", Pharmaceutical="Unknown", Surgery="Unknown")
tc_tr_available <- FALSE; cg_tr_available <- FALSE
if(file.exists(tcga_treatment_file)) {
  tr <- read_csv(tcga_treatment_file)
  req <- c("bcr_patient_barcode","treatments_radiation_treatment_or_therapy",
           "treatments_pharmaceutical_treatment_or_therapy")
  if(all(req%in%names(tr))) {
    ids <- toupper(trimws(tr$bcr_patient_barcode))
    tct$Radiation <- collapse_by_id(tc$patient_id,ids,tr[[req[2]]])
    tct$Pharmaceutical <- collapse_by_id(tc$patient_id,ids,tr[[req[3]]])
    tc_tr_available <- any(tc$patient_id%in%ids)
  }
}
if(file.exists(cgci_treatment_file)) {
  tr <- read.delim(cgci_treatment_file,check.names=FALSE,stringsAsFactors=FALSE,
                   quote="",comment.char="",na.strings=c("","NA"))
  req <- c("project.project_id","cases.submitter_id","treatments.treatment_type",
           "treatments.treatment_or_therapy")
  if(all(req%in%names(tr))) {
    tr <- tr[!is.na(tr[[req[1]]])&tr[[req[1]]]=="CGCI-HTMCP-CC",,drop=FALSE]
    ids <- trimws(tr[[req[2]]])
    ty <- tolower(as.character(tr[[req[3]]]))
    for(mod in c("Radiation","Pharmaceutical","Surgery")) {
      pat <- switch(mod,Radiation="radiation|brachytherapy",
                    Pharmaceutical="chemotherapy|pharmaceutical",Surgery="surgery")
      sel <- !is.na(ty)&grepl(pat,ty)
      cgt[[mod]] <- collapse_by_id(cg$patient_id,ids[sel],tr[[req[4]]][sel])
    }
    cg_tr_available <- any(cg$patient_id%in%ids)
  }
}
for(mod in c("Radiation","Pharmaceutical","Surgery")) for(st in c("Recorded yes","Recorded no","Unknown")) {
  a <- if(tc_tr_available&&mod%in%names(tct)) fmt_n(sum(tct[[mod]]==st),n1) else "Not available"
  b <- if(cg_tr_available&&mod%in%names(cgt)) fmt_n(sum(cgt[[mod]]==st),n2) else "Not available"
  row(paste("Treatment:",mod),st,a,b,
      "Documented modality only; not confirmed regimen, timing or baseline exposure. Unknown includes absent/conflicting no/unknown records.")
}
write_out(tct,"10_TCGA_Treatment_Documentation_Audit.csv")
write_out(cgt,"11_CGCI_Treatment_Documentation_Audit.csv")
write_out(data.frame(Cohort=c("TCGA-CESC","CGCI"),Path=c(tcga_treatment_file,cgci_treatment_file),
   Source_matched=c(tc_tr_available,cg_tr_available)),
   "12_Treatment_Source_Check.csv")
row("Treatment","Specific regimen","Not harmonized","Not harmonized",
    "Treatment outcomes are not treatment exposure. Full regimen/timing not established.")
row("OS","Deaths",fmt_n(sum(tc$OS_event_legacy),n1),fmt_n(sum(cg$OS_event),n2))
rk <- function(t,e) {
  fit <- survival::survfit(survival::Surv(t,1-e)~1)
  med <- as.numeric(summary(fit)$table["median"])
  med
}
f1 <- rk(tc$OS_days_legacy,tc$OS_event_legacy); f2 <- rk(cg$OS_days,cg$OS_event)
row("Follow-up","Reverse Kaplan-Meier median (months)",
    ifelse(is.finite(f1),sprintf("%.2f",f1/30.4375),"Not reached"),
    ifelse(is.finite(f2),sprintf("%.2f",f2/30.4375),"Not reached"))
baseline <- do.call(rbind,rows)
write_out(baseline,"01_Cohort_Baseline_Table.csv")
follow <- data.frame(Cohort=c("TCGA-CESC","CGCI"),N=c(n1,n2),
                     Events=c(sum(tc$OS_event_legacy),sum(cg$OS_event)),
                     Reverse_KM_median_days=c(f1,f2),Reverse_KM_median_months=c(f1,f2)/30.4375)
write_out(follow,"02_Median_Followup_Reverse_KM.csv")
write_out(data.frame(Cohort=c(rep("TCGA-CESC",n1),rep("CGCI",n2)),
    patient_id=c(tc$patient_id,cg$patient_id),
    Stage_raw=c(tc$stage_group,cg$stage),Stage=c(tcstage,cgstage),
    Histology_raw=c(tc$diagnosis_raw,cg$histology),Histology=c(tchist,cghist),
    Grade_raw=c(tc$grade,cg$grade),Grade=c(tcgrade,cggrade)),
    "03_Baseline_Encoding_Audit.csv")
cat("\n===== BASELINE TABLE =====\n")
print(baseline,row.names=FALSE)
print(follow,row.names=FALSE)

# Look only in known input folders for the public pan-cancer CDR workbook.
# The workbook must be provided in the isolated input directory.
# Only verified type == CESC records are used.
cat("\n===== TCGA-CDR SOURCE =====\n")
if (!file.exists(cdr_file)) stop("Provide the verified TCGA-CDR.xlsx in R1_Revision/02_Data before running 17A.")
if(!is.null(cdr_file)) {
  stopifnot(file.exists(cdr_file))
  if(!requireNamespace("readxl",quietly=TRUE))
    stop("Install readxl with install.packages('readxl'), then rerun.")
  cat("CDR file:",cdr_file,"\n")
  sheets <- readxl::excel_sheets(cdr_file)
  stopifnot("TCGA-CDR"%in%sheets)
  # Text import to avoid automatic mixed-type guesses in clinical endpoint fields.
  cdr <- as.data.frame(readxl::read_excel(cdr_file,sheet="TCGA-CDR",col_types="text"),
                       stringsAsFactors=FALSE)
  need <- c("bcr_patient_barcode","type","OS","OS.time","PFI","PFI.time","DSS","DSS.time")
  stopifnot(all(need%in%names(cdr)))
  cdr$type <- toupper(trimws(cdr$type))
  cdr$bcr_patient_barcode <- toupper(trimws(cdr$bcr_patient_barcode))
  print(table(cdr$type,useNA="ifany"))
  cesc <- cdr[!is.na(cdr$type)&cdr$type=="CESC",,drop=FALSE]
  stopifnot(!anyNA(cesc$bcr_patient_barcode),!anyDuplicated(cesc$bcr_patient_barcode))
  cat("CDR CESC patients:",nrow(cesc),"\n")
  idx <- match(tcga_all$patient_id,cesc$bcr_patient_barcode)
  j <- match(tcga_all$patient_id, tm$patient_id)
  data <- data.frame(patient_id=tcga_all$patient_id,
    Inclusion=tcga_all$Inclusion,CDR_matched=!is.na(idx),CDR_type=cesc$type[idx],
    age=tcga_all$age,stage_group=tcga_all$stage_group,histology_group=tcga_all$histology_group,
    OS_days_archive=tcga_all$OS_days_legacy,OS_event_archive=tcga_all$OS_event_legacy,
    SE8_original=tcga_all$SE8,SE8_recomputed=tm$SE8_recomputed[j],
    stringsAsFactors=FALSE)
  # No endpoints inferred from event times. Keep explicit source status and reason.
  numeric_strict <- function(x) suppressWarnings(as.numeric(trimws(as.character(x))))
  for(ep in c("OS","PFI","DSS")) {
    eraw <- cesc[[ep]][idx]; traw <- cesc[[paste0(ep,".time")]][idx]
    e <- numeric_strict(eraw); t <- numeric_strict(traw)
    reason <- ifelse(is.na(idx),"No matching CESC record",
               ifelse(is.na(e)|!is.finite(e)|!e%in%c(0,1),"Missing/invalid event status",
               ifelse(is.na(t)|!is.finite(t),"Missing/invalid time",
               ifelse(t<=0,"Nonpositive time","Eligible"))))
    data[[paste0(ep,"_event_CDR_raw")]] <- eraw
    data[[paste0(ep,"_days_CDR_raw")]] <- traw
    data[[paste0(ep,"_event_CDR")]] <- e
    data[[paste0(ep,"_days_CDR")]] <- t
    data[[paste0(ep,"_status")]] <- reason
  }
  write_out(data,"04_TCGA_CDR_305_Patient_Endpoint_Audit.csv")
  counts <- list()
  for(gr in c("Included","Excluded")) for(ep in c("OS","PFI","DSS")) {
    dd <- data[data$Inclusion==gr,,drop=FALSE]
    eligible <- dd[[paste0(ep,"_status")]]=="Eligible"
    e <- dd[[paste0(ep,"_event_CDR")]]
    counts[[length(counts)+1L]] <- data.frame(Cohort=gr,Endpoint=ep,N=nrow(dd),
      Matched=sum(dd$CDR_matched),Eligible=sum(eligible),
      Events=sum(e[eligible]==1),Censored=sum(e[eligible]==0),Unavailable=sum(!eligible))
  }
  counts <- do.call(rbind,counts)
  write_out(counts,"05_Endpoint_Availability.csv")
  print(counts,row.names=FALSE)
  d <- data[data$Inclusion=="Included",,drop=FALSE]
  ok <- d$OS_status=="Eligible"
  same_e <- ok&!is.na(d$OS_event_CDR)&d$OS_event_CDR==d$OS_event_archive
  same_t <- ok&!is.na(d$OS_days_CDR)&abs(d$OS_days_CDR-d$OS_days_archive)<=1e-8
  same_e[is.na(same_e)] <- FALSE; same_t[is.na(same_t)] <- FALSE
  compare <- data.frame(N=nrow(d),CDR_eligible=sum(ok),
                 Event_equal=sum(same_e),Time_equal=sum(same_t),
                 Both_equal=sum(same_e&same_t))
  write_out(compare,"06_Archived_OS_vs_CDR_OS_QC.csv")
  write_out(d[!(same_e&same_t),,drop=FALSE],"07_Archived_OS_vs_CDR_OS_Differences.csv")
  print(compare,row.names=FALSE)
  prov <- rbind(prov,data.frame(Source="TCGA-CDR",Path=cdr_file,
                  MD5=unname(tools::md5sum(cdr_file)),stringsAsFactors=FALSE))
  write_out(prov,"00_Input_Provenance.csv")
  write_out(d,"08_TCGA_291_Endpoint_Model_Input.csv")
  cat("CDR workbook matched CESC only; archived OS unchanged.\n")
} else cat("Endpoint audit pending CDR workbook; no endpoints fabricated.\n")
writeLines(capture.output(sessionInfo()),file.path(out,"09_SessionInfo.txt"))
cat("\n===== STEP 17A COMPLETED (see CDR status above) =====\n",out,"\n")
