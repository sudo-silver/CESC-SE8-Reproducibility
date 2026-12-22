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

# R1 17C: targeted DSS sensitivity to non-proportional ImmuneScore/stage hazards.
# Does not rerun PFI, original OS or CGCI. Uses the exact 17B DSS complete cases
# and the exact same fixed scaling. No case exclusions based on model results.
# Time-varying coefficient: beta(t) = beta_12mo + gamma*log(t/12mo).
# Stage strata allow a different unspecified baseline hazard by stage.
# Likelihood comparisons are ONLY within the same strata specification.
root <- file.path(Sys.getenv("CESC_PROJECT_ROOT", unset = ""), "R1_Revision")
epfile <- file.path(root,"04_Results/17A_Endpoint_and_Baseline_Audit/08_TCGA_291_Endpoint_Model_Input.csv")
imfile <- file.path(root,"04_Results/12_Immune_Adjusted_Analysis/03_TCGA_SE8_Immune_Model_Data.csv")
prior <- file.path(root,"04_Results/17B_PFI_DSS_Cox")
out <- file.path(root,"04_Results/17C_DSS_PH_Sensitivity")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(!requireNamespace("survival",quietly=TRUE)) stop("Install survival first.")
library(survival)
read_csv <- function(p) {
 if(!file.exists(p)) stop("Missing input: ",p)
 read.csv(p,stringsAsFactors=FALSE,check.names=FALSE,na.strings=c("","NA"))
}
write_out <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na="")
d <- read_csv(epfile)
m <- read_csv(imfile)
sc <- read_csv(file.path(prior,"01_Fixed_Scaling_Parameters.csv"))
membership <- read_csv(file.path(prior,"03_Patient_Model_Membership.csv"))
old <- read_csv(file.path(prior,"08_SE8_Endpoint_Cox_Summary.csv"))
stopifnot(nrow(d)==291L,nrow(m)==291L,!anyNA(d$patient_id),!anyNA(m$patient_id),
 !anyDuplicated(d$patient_id),!anyDuplicated(m$patient_id),setequal(d$patient_id,m$patient_id),
 all(d$CDR_type=="CESC"),all(d$Inclusion=="Included"))
m <- m[match(d$patient_id,m$patient_id),,drop=FALSE]
d$ImmuneScore_TPM <- m$ImmuneScore_TPM
for(v in c("SE8_original","SE8_recomputed"))
 stopifnot(all(is.finite(d[[v]])),all(abs(d[[v]]-m[[v]])<1e-8))
scale_fixed <- function(x,v) {
 s <- sc[sc$Variable==v,,drop=FALSE]
 stopifnot(nrow(s)==1L,is.finite(s$SD),s$SD>0)
 (x-s$Mean)/s$SD
}
d$Immune_z <- scale_fixed(d$ImmuneScore_TPM,"ImmuneScore_TPM")
d$age10 <- d$age/10
d$stage <- factor(d$stage_group,levels=c("I-II","III-IV"))
d$histology <- factor(d$histology_group,levels=c("Adenocarcinoma","Squamous"))
d$time <- d$DSS_days_CDR/(365.25/12)
d$event <- d$DSS_event_CDR
eligible <- !is.na(d$DSS_status)&d$DSS_status=="Eligible"&
 is.finite(d$time)&d$time>0&!is.na(d$event)&d$event%in%c(0,1)
cc <- eligible&is.finite(d$age10)&!is.na(d$stage)&!is.na(d$histology)&is.finite(d$Immune_z)
dd <- d[cc,,drop=FALSE]
check <- membership[membership$Endpoint=="DSS_CDR"&membership$Common_CC==TRUE,,drop=FALSE]
stopifnot(sum(eligible)==287L,sum(d$event[eligible])==54L,nrow(dd)==275L,
 sum(dd$event)==53L,nrow(check)==275L,setequal(dd$patient_id,check$patient_id))
paths <- c(Endpoint=epfile,Immune=imfile,Scale=file.path(prior,"01_Fixed_Scaling_Parameters.csv"),
 Membership=file.path(prior,"03_Patient_Model_Membership.csv"),Static_summary=file.path(prior,"08_SE8_Endpoint_Cox_Summary.csv"))
write_out(data.frame(Source=names(paths),Path=unname(paths),
                     MD5=unname(tools::md5sum(paths))),"00_Input_Provenance.csv")
write_out(data.frame(N=nrow(dd),Events=sum(dd$event),Endpoint_eligible=sum(eligible),
                      Endpoint_events=sum(d$event[eligible])),"01_Cohort_QC.csv")
stage_qc <- do.call(rbind,lapply(levels(dd$stage),function(s) {
 x <- dd[dd$stage==s,,drop=FALSE]
 data.frame(Stage=s,N=nrow(x),Events=sum(x$event))
}))
write_out(stage_qc,"02_Stage_Stratum_QC.csv")
print(stage_qc,row.names=FALSE)
ttfun <- function(x,t,...) x*log(t/12)
modrows <- list();coefrows <- list();phrows <- list();cmprows <- list()
hrrows <- list();warnrows <- list();repro <- list()
push <- function(x,y) {x[[length(x)+1L]]<-y;x}
logwarn <- function(version,model,msg) {
 warnrows <<- push(warnrows,data.frame(SE8_version=version,Model=model,Message=msg))
}
run <- function(x,terms,version,model,stratum) {
 f <- reformulate(terms,response="Surv(time,event)")
 obj <- withCallingHandlers(
  coxph(f,data=x,ties="efron",tt=ttfun,na.action=na.fail,
        x=!any(grepl("^tt\\(",terms)),y=TRUE),
  warning=function(w) {
   logwarn(version,model,conditionMessage(w));invokeRestart("muffleWarning")
  })
 ll <- logLik(obj); sm <- summary(obj)
 modrows <<- push(modrows,data.frame(SE8_version=version,Model=model,
  Stage_specification=stratum,N=nrow(x),Events=sum(x$event),LogLik=as.numeric(ll),
  DF=attr(ll,"df"),AIC=AIC(obj)))
 b <- as.matrix(sm$coefficients)
 coefrows <<- push(coefrows,data.frame(SE8_version=version,Model=model,
  Stage_specification=stratum,Term=rownames(b),Beta=b[,"coef"],SE=b[,"se(coef)"],
  P=b[,"Pr(>|z|)"],row.names=NULL))
 if(any(!is.finite(coef(obj)))) logwarn(version,model,"Nonfinite coefficient; do not interpret.")
 if(!any(grepl("^tt\\(",terms))) {
  ph <- tryCatch(cox.zph(obj,transform="km")$table,error=function(e) {
    logwarn(version,model,paste("PH test:",conditionMessage(e)));NULL
  })
  if(!is.null(ph)) phrows <<- push(phrows,data.frame(SE8_version=version,
    Model=model,Term=rownames(ph),Chisq=ph[,"chisq"],DF=ph[,"df"],P_PH=ph[,"p"],row.names=NULL))
 }
 obj
}
compare <- function(f0,f1,version,stratum,label) {
 a<-logLik(f0);b<-logLik(f1)
 df<-attr(b,"df")-attr(a,"df")
 lr<-2*(as.numeric(b)-as.numeric(a))
 if(df<=0||lr< -1e-6) stop("Invalid nested comparison: ",label)
 cmprows <<- push(cmprows,data.frame(SE8_version=version,Stage_specification=stratum,
   Comparison=label,N=nrow(dd),Events=sum(dd$event),LRT=max(0,lr),DF=df,
   P_LRT=pchisq(max(0,lr),df,lower.tail=FALSE),AIC_reduced=AIC(f0),
   AIC_full=AIC(f1),Delta_AIC=AIC(f1)-AIC(f0)))
}
record_hr <- function(f,version,mod,stratum,term,t) {
 b<-coef(f); v<-vcov(f)
 a<-setNames(rep(0,length(b)),names(b))
 stopifnot(term%in%names(b))
 a[term]<-1;tv<-paste0("tt(",term,")")
 if(tv%in%names(b)) a[tv]<-log(t/12)
 loghr<-sum(a*b);se<-sqrt(drop(t(a)%*%v%*%a))
 nr<-sum(dd$time>=t)
 # Pointwise, not simultaneous CIs; sparse timepoints flagged, not discarded.
 hrrows <<- push(hrrows,data.frame(SE8_version=version,Model=mod,Stage_specification=stratum,
  Term=term,Months=t,N_at_risk=nr,Events_to_time=sum(dd$event==1&dd$time<=t),
  HR=exp(loghr),CI_lower=exp(loghr-qnorm(.975)*se),
  CI_upper=exp(loghr+qnorm(.975)*se),P=2*pnorm(-abs(loghr/se)),
  Sparse_risk_set=nr<20,
  Time_varying_term=tv%in%names(b)))
}
for(version in c("SE8_recomputed","SE8_original")) {
 dd$SE8_z<-scale_fixed(dd[[version]],version)
 for(stratum in c("Stage_covariate","Stage_stratified")) {
  cv<-c("age10","histology",if(stratum=="Stage_covariate") "stage" else "strata(stage)")
  terms<-c("SE8_z",cv,"Immune_z")
  mods<-list(
   M0_Static=terms,
   M1_Immune_time=c(terms,"tt(Immune_z)"),
   M2_Both_time=c(terms,"tt(Immune_z)","tt(SE8_z)"),
   Reduced_Immune_time=c(cv,"Immune_z","tt(Immune_z)"))
  fits<-lapply(names(mods),function(n) run(dd,mods[[n]],version,n,stratum))
  names(fits)<-names(mods)
  if(stratum=="Stage_covariate") {
   ref<-old[old$Endpoint=="DSS_CDR"&old$SE8_version==version&
              old$Model=="Clinical_immune_adjusted",,drop=FALSE]
   stopifnot(nrow(ref)==1)
   hr<-exp(coef(fits$M0_Static)["SE8_z"])
   repro<-push(repro,data.frame(SE8_version=version,HR_17B=ref$HR,
                  HR_17C=unname(hr),Absolute_difference=abs(hr-ref$HR)))
   if(abs(hr-ref$HR)>1e-6) stop("Static DSS not reproduced: ",version)
  }
  compare(fits$M0_Static,fits$M1_Immune_time,version,stratum,"Add_Immune_time")
  compare(fits$M1_Immune_time,fits$M2_Both_time,version,stratum,"Add_SE8_time_given_Immune_time")
  compare(fits$Reduced_Immune_time,fits$M1_Immune_time,version,stratum,"Add_constant_SE8_given_Immune_time")
  compare(fits$Reduced_Immune_time,fits$M2_Both_time,version,stratum,"Add_SE8_and_SE8_time_given_Immune_time")
  for(mod in c("M0_Static","M1_Immune_time","M2_Both_time")) {
   for(term in c("SE8_z","Immune_z")) {
    for(t in c(12,36,60)) record_hr(fits[[mod]],version,mod,stratum,term,t)
   }
  }
 }
}
write_out(do.call(rbind,repro),"03_Static_17B_Reproduction.csv")
write_out(do.call(rbind,modrows),"04_DSS_Model_Fit.csv")
write_out(do.call(rbind,coefrows),"05_DSS_Coefficients.csv")
write_out(do.call(rbind,cmprows),"06_DSS_Nested_LRT.csv")
hr<-do.call(rbind,hrrows)
write_out(hr,"07_DSS_Time_Specific_HR.csv")
if(length(phrows)) {
 write_out(do.call(rbind,phrows),"08_DSS_Static_PH.csv")
} else {
 write_out(data.frame(Note="PH tests unavailable; inspect warnings."),"08_DSS_Static_PH.csv")
}
w<-if(length(warnrows)) do.call(rbind,warnrows) else data.frame(
 SE8_version=character(),Model=character(),Message=character())
write_out(w,"09_Model_Warnings.csv")
writeLines(c("Primary DSS non-PH sensitivity: M1_Immune_time, standard stage covariate.",
 "Stage-stratified M1 is a secondary sensitivity; do not compare partial likelihood/AIC between stratified and unstratified fits.",
 "M2 includes two time interactions to test incremental SE8 time dependence; exploratory given 53 events.",
 "Use the exact archived 17B scaling and same 275 patients. Cox time in months.",
 "Time-specific HRs at 12,36,60 months; sparse risk sets flagged; pointwise Wald CIs.",
 "Models without SE8 used for nested tests, not claims of external prediction or causality."),
 file.path(out,"10_Analysis_Notes.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"11_SessionInfo.txt"))
cat("\n===== STATIC MODEL REPRODUCTION =====\n")
print(do.call(rbind,repro),row.names=FALSE)
cat("\n===== DSS LRT =====\n")
print(do.call(rbind,cmprows),row.names=FALSE)
cat("\n===== SE8 HR: IMMUNE TIME MODEL =====\n")
print(hr[hr$Term=="SE8_z"&hr$Model=="M1_Immune_time",],row.names=FALSE)
cat("\n===== STEP 17C COMPLETED =====\n",out,"\n")
