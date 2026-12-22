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

# R1 Step 17B: additional TCGA-CESC endpoints and OS-source sensitivity.
# Inputs: 17A audited endpoint data and existing TCGA immune model data.
# No downloads, no changes to archived OS or previous models.
# Primary additional analyses: recomputed TPM SE8; PFI and DSS; clinical and TPM ImmuneScore adjustment.
# Original S13 SE8 and CDR OS are sensitivity analyses. OS_archive is the original primary endpoint.
# SE8 z scale is fixed to the 291-patient archived cohort for each SE8 version.
# Cox complete-case nested contrasts use exactly the same patients.

root <- file.path(Sys.getenv("CESC_PROJECT_ROOT", unset = ""), "R1_Revision")
endpoint_file <- file.path(root,"04_Results/17A_Endpoint_and_Baseline_Audit/08_TCGA_291_Endpoint_Model_Input.csv")
immune_file <- file.path(root,"04_Results/12_Immune_Adjusted_Analysis/03_TCGA_SE8_Immune_Model_Data.csv")
out <- file.path(root,"04_Results/17B_PFI_DSS_Cox")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(!requireNamespace("survival",quietly=TRUE)) stop("Install survival first.")
library(survival)
read_csv <- function(p) {
  if(!file.exists(p)) stop("Input missing: ",p)
  read.csv(p,stringsAsFactors=FALSE,check.names=FALSE,na.strings=c("","NA"))
}
write_out <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE,na="")
d <- read_csv(endpoint_file); m <- read_csv(immune_file)
req <- c("patient_id","Inclusion","CDR_matched","CDR_type","age","stage_group",
         "histology_group","SE8_original","SE8_recomputed","OS_days_archive","OS_event_archive",
         unlist(lapply(c("OS","PFI","DSS"),function(v)
           paste0(v,c("_days_CDR","_event_CDR","_status")))))
stopifnot(all(req%in%names(d)), all(c("patient_id","SE8_original","SE8_recomputed",
  "age","stage_group","histology_group","ImmuneScore_TPM","OS_event")%in%names(m)))
stopifnot(nrow(d)==291L,nrow(m)==291L,!anyNA(d$patient_id),!anyNA(m$patient_id),
          !anyDuplicated(d$patient_id),!anyDuplicated(m$patient_id),
          setequal(d$patient_id,m$patient_id),all(d$Inclusion=="Included"),
          all(d$CDR_matched==TRUE),all(d$CDR_type=="CESC"))
m <- m[match(d$patient_id,m$patient_id),,drop=FALSE]
eq <- function(a,b) {
  if(length(a)!=length(b)) return(FALSE)
  z <- is.na(a)&is.na(b)
  if(is.numeric(a)&&is.numeric(b)) {
    z <- z|(!is.na(a)&!is.na(b)&abs(a-b)<1e-8)
  } else z <- z|(!is.na(a)&!is.na(b)&as.character(a)==as.character(b))
  all(!is.na(z)&z)
}
for(v in c("SE8_original","SE8_recomputed","age","stage_group","histology_group"))
  if(!eq(d[[v]],m[[v]])) stop("Endpoint and immune input differ: ",v)
stopifnot(eq(d$OS_event_archive,m$OS_event))
stopifnot(all(d$stage_group%in%c("I-II","III-IV")|is.na(d$stage_group)),
          all(d$histology_group%in%c("Adenocarcinoma","Squamous")|is.na(d$histology_group)))
for(v in c("SE8_original","SE8_recomputed")) {
  stopifnot(is.numeric(d[[v]]),all(is.finite(d[[v]])),
            all(d[[v]]>=0&d[[v]]<=1+1e-8),sd(d[[v]])>0)
}
stopifnot(is.numeric(m$ImmuneScore_TPM),sum(is.finite(m$ImmuneScore_TPM))>1)
d$ImmuneScore_TPM <- m$ImmuneScore_TPM
d$stage <- factor(d$stage_group,levels=c("I-II","III-IV"))
d$histology <- factor(d$histology_group,levels=c("Adenocarcinoma","Squamous"))

# Scaling parameters are fixed before endpoint-specific exclusion.
# ImmuneScore: mean/SD of finite TPM values across the original 291-patient cohort.
scales <- do.call(rbind,lapply(c("SE8_original","SE8_recomputed","ImmuneScore_TPM","age"),
 function(v) {
   x <- d[[v]][is.finite(d[[v]])]
   stopifnot(length(x)>1,sd(x)>0)
   data.frame(Variable=v,N=length(x),Mean=mean(x),SD=sd(x))
 }))
write_out(scales,"01_Fixed_Scaling_Parameters.csv")
scale_fixed <- function(x,v) {
  s <- scales[scales$Variable==v,]
  (x-s$Mean)/s$SD
}
d$age10 <- d$age/10
d$Immune_z <- scale_fixed(d$ImmuneScore_TPM,"ImmuneScore_TPM")
valid_time <- function(t,e) is.finite(t)&t>0&!is.na(e)&e%in%c(0,1)
endpoints <- data.frame(Endpoint=c("OS_archive","OS_CDR","PFI_CDR","DSS_CDR"),
   Time=c("OS_days_archive","OS_days_CDR","PFI_days_CDR","DSS_days_CDR"),
   Event=c("OS_event_archive","OS_event_CDR","PFI_event_CDR","DSS_event_CDR"),
   Status=c(NA,"OS_status","PFI_status","DSS_status"),
   Expected_N=c(291,291,291,287),Expected_Events=c(72,71,71,54),
   stringsAsFactors=FALSE)
prov <- data.frame(Source=c("17A_endpoint","Immune_model"),Path=c(endpoint_file,immune_file),
                  MD5=unname(tools::md5sum(c(endpoint_file,immune_file))))
write_out(prov,"00_Input_Provenance.csv")
models <- list(); phrows <- list(); comparisons <- list(); attenuation <- list()
cohorts <- list(); membership <- list(); warns <- list(); fitsaved <- list()

fit <- function(dd,terms) {
  f <- if(length(terms)) reformulate(terms,response="Surv(time,event)") else
                         as.formula("Surv(time,event)~1")
  coxph(f,data=dd,ties="efron",x=TRUE,y=TRUE,model=TRUE,na.action=na.fail)
}
warn_log <- function(endpoint,version,model,message) {
  warns[[length(warns)+1L]] <<- data.frame(Endpoint=endpoint,SE8_version=version,
                                           Model=model,Message=message)
}
record <- function(f,ep,version,model,cohort) {
  s <- summary(f)
  if(length(coef(f))) {
    cf <- as.matrix(s$coefficients); ci <- as.matrix(s$conf.int)
    models[[length(models)+1L]] <<- data.frame(Endpoint=ep,SE8_version=version,
       Cohort=cohort,Model=model,Term=rownames(cf),N=f$n,Events=f$nevent,
       Beta=cf[,"coef"],SE=cf[,"se(coef)"],HR=ci[,"exp(coef)"],
       CI_lower=ci[,"lower .95"],CI_upper=ci[,"upper .95"],
       P=cf[,"Pr(>|z|)"],C_index=unname(s$concordance[1]),AIC=AIC(f),
       stringsAsFactors=FALSE,row.names=NULL)
    zz <- tryCatch(cox.zph(f,transform="km"),error=function(e) {
      warn_log(ep,version,model,paste("cox.zph:",conditionMessage(e)));NULL
    })
    if(!is.null(zz)) {
      tb <- as.matrix(zz$table)
      phrows[[length(phrows)+1L]] <<- data.frame(Endpoint=ep,SE8_version=version,
        Cohort=cohort,Model=model,Term=rownames(tb),Chisq=tb[,"chisq"],DF=tb[,"df"],
        P_PH=tb[,"p"],stringsAsFactors=FALSE,row.names=NULL)
    }
  }
}
runfit <- function(dd,term,ep,version,model,cohort) {
  f <- withCallingHandlers(fit(dd,term),warning=function(w) {
    warn_log(ep,version,model,conditionMessage(w));invokeRestart("muffleWarning")
  })
  if(any(!is.finite(coef(f)))) warn_log(ep,version,model,"Non-finite coefficient; do not interpret.")
  record(f,ep,version,model,cohort)
  f
}
compare <- function(reduced,full,ep,version,label) {
  stopifnot(reduced$n==full$n,reduced$nevent==full$nevent,
            identical(rownames(reduced$model),rownames(full$model)))
  ll0 <- logLik(reduced); ll1 <- logLik(full)
  lr <- max(0,2*(as.numeric(ll1)-as.numeric(ll0)))
  df <- attr(ll1,"df")-attr(ll0,"df")
  c0 <- if(length(coef(reduced))) unname(summary(reduced)$concordance[1]) else NA_real_
  c1 <- if(length(coef(full))) unname(summary(full)$concordance[1]) else NA_real_
  comparisons[[length(comparisons)+1L]] <<- data.frame(Endpoint=ep,SE8_version=version,
     Comparison=label,N=full$n,Events=full$nevent,LR=lr,DF=df,
     P_LRT=if(df>0)pchisq(lr,df,lower.tail=FALSE) else NA_real_,
     AIC_reduced=AIC(reduced),AIC_full=AIC(full),Delta_AIC=AIC(full)-AIC(reduced),
     C_reduced=c0,C_full=c1,Delta_C_index=c1-c0)
}
for(i in seq_len(nrow(endpoints))) {
  e <- endpoints[i,]
  ep <- e$Endpoint
  dd <- d
  dd$time <- dd[[e$Time]];dd$event <- dd[[e$Event]]
  valid <- valid_time(dd$time,dd$event)
  if(!is.na(e$Status)) valid <- valid&!is.na(dd[[e$Status]])&dd[[e$Status]]=="Eligible"
  eligible <- dd[valid,,drop=FALSE]
  stopifnot(nrow(eligible)==e$Expected_N,sum(eligible$event)==e$Expected_Events)
  cc <- eligible[is.finite(eligible$age10)&!is.na(eligible$stage)&
         !is.na(eligible$histology)&is.finite(eligible$Immune_z),,drop=FALSE]
  stopifnot(nrow(cc)>0,sum(cc$event)>0)
  cohorts[[length(cohorts)+1L]] <- data.frame(Endpoint=ep,Eligible_N=nrow(eligible),
       Eligible_Events=sum(eligible$event),Common_CC_N=nrow(cc),Common_CC_Events=sum(cc$event),
       Missing_endpoint=sum(!valid),Excluded_from_CC=nrow(eligible)-nrow(cc))
  membership[[length(membership)+1L]] <- data.frame(patient_id=dd$patient_id,Endpoint=ep,
       Endpoint_eligible=valid,Common_CC=dd$patient_id%in%cc$patient_id)
  for(version in c("SE8_recomputed","SE8_original")) {
    eligible$SE8_z <- scale_fixed(eligible[[version]],version)
    cc$SE8_z <- scale_fixed(cc[[version]],version)
    # Retain full endpoint cohort for unadjusted association.
    f_all <- runfit(eligible,"SE8_z",ep,version,"Unadjusted_all","Endpoint_eligible")
    clin <- c("age10","stage","histology")
    # All subsequent models use identical complete cases.
    f_u <- runfit(cc,"SE8_z",ep,version,"Unadjusted_matched","Common_CC")
    f_c0 <- runfit(cc,clin,ep,version,"Clinical_only","Common_CC")
    f_c <- runfit(cc,c("SE8_z",clin),ep,version,"Clinical_adjusted","Common_CC")
    f_i0 <- runfit(cc,c(clin,"Immune_z"),ep,version,"Clinical_immune_only","Common_CC")
    f_i <- runfit(cc,c("SE8_z",clin,"Immune_z"),ep,version,"Clinical_immune_adjusted","Common_CC")
    compare(f_c0,f_c,ep,version,"Add_SE8_to_clinical")
    compare(f_c,f_i,ep,version,"Add_Immune_to_clinical_SE8")
    compare(f_i0,f_i,ep,version,"Add_SE8_to_clinical_immune")
    b0 <- unname(coef(f_u)["SE8_z"]);b1 <- unname(coef(f_c)["SE8_z"])
    b2 <- unname(coef(f_i)["SE8_z"])
    att <- function(a,b) if(is.finite(a)&&abs(a)>1e-8) 100*(1-b/a) else NA_real_
    attenuation[[length(attenuation)+1L]] <- data.frame(Endpoint=ep,SE8_version=version,
      N=f_i$n,Events=f_i$nevent,Beta_unadjusted=b0,Beta_clinical=b1,Beta_joint=b2,
      Clinical_change_pct_from_unadjusted=att(b0,b1),
      Joint_change_pct_from_unadjusted=att(b0,b2),
      Immune_change_pct_from_clinical=att(b1,b2),
      Direction_changed_unadjusted_to_joint=if(is.finite(b0)&&is.finite(b2))sign(b0)!=sign(b2) else NA)
    # Keep fitted models for reproducibility but not needed in shared review ZIP.
    fitsaved[[paste(ep,version,"all",sep="_")]] <- f_all
    fitsaved[[paste(ep,version,"joint",sep="_")]] <- f_i
  }
}
cohort <- do.call(rbind,cohorts); results <- do.call(rbind,models)
ph <- if(length(phrows)) do.call(rbind,phrows) else data.frame()
cmp <- do.call(rbind,comparisons); att <- do.call(rbind,attenuation)
write_out(cohort,"02_Endpoint_Model_Cohorts.csv")
write_out(do.call(rbind,membership),"03_Patient_Model_Membership.csv")
write_out(results,"04_All_Cox_Coefficients.csv")
write_out(ph,"05_PH_Diagnostics.csv")
write_out(cmp,"06_Nested_Model_Comparisons.csv")
write_out(att,"07_SE8_Coefficient_Attenuation.csv")
se8 <- results[results$Term=="SE8_z",,drop=FALSE]
se8$BH_two_additional_endpoints <- NA_real_
# PFI/DSS multiplicity, separately by exposure version and model specification.
# This is not a nine-ecotype screen or a correction over every sensitivity model.
for(v in unique(se8$SE8_version)) for(mod in unique(se8$Model)) {
  j <- which(se8$SE8_version==v&se8$Model==mod&
              se8$Endpoint%in%c("PFI_CDR","DSS_CDR"))
  if(length(j)==2L) se8$BH_two_additional_endpoints[j] <- p.adjust(se8$P[j],method="BH")
}
write_out(se8,"08_SE8_Endpoint_Cox_Summary.csv")
if (nrow(ph) > 0) {
  
  write_out(
    ph[
      ph$Term %in% c("SE8_z", "GLOBAL") &
        is.finite(ph$P_PH) &
        ph$P_PH < 0.05,
      ,
      drop = FALSE
    ],
    "09_PH_Flags.csv"
  )
  
} else {
  
  write_out(
    data.frame(
      Note = "No PH tests available. Inspect warnings."
    ),
    "09_PH_Flags.csv"
  )
  
}
warn_table <- if(length(warns)) do.call(rbind,warns) else
 data.frame(Endpoint=character(),SE8_version=character(),Model=character(),Message=character())
write_out(warn_table,"10_Model_Warnings.csv")
saveRDS(fitsaved,file.path(out,"TCGA_Endpoint_Fitted_Models.rds"))
# Forest summary of recomputed SE8, with 4 endpoint sources.
# Models on same complete cases; all-cohort unadjusted models retained in CSV.
sel <- se8[se8$SE8_version=="SE8_recomputed"&se8$Model%in%
   c("Unadjusted_matched","Clinical_adjusted","Clinical_immune_adjusted"),]
sel <- sel[order(match(sel$Endpoint,endpoints$Endpoint),
  match(sel$Model,c("Unadjusted_matched","Clinical_adjusted","Clinical_immune_adjusted"))),]
plot_forest <- function() {
  good <- is.finite(sel$HR)&is.finite(sel$CI_lower)&is.finite(sel$CI_upper)&sel$CI_lower>0
  ss <- sel[good,,drop=FALSE]; if(!nrow(ss)) return(invisible(NULL))
  lab <- c(OS_archive="OS (archived)",OS_CDR="OS (CDR)",PFI_CDR="PFI",DSS_CDR="DSS")
  ml <- c(Unadjusted_matched="Unadjusted",Clinical_adjusted="Clinical",
          Clinical_immune_adjusted="Clinical + ImmuneScore")
  y <- rev(seq_len(nrow(ss)))
  lim <- range(c(ss$CI_lower,ss$CI_upper,1))
  op <- par(mar=c(4.5,13,2.4,2));on.exit(par(op))
  plot(ss$HR,y,log="x",xlim=lim*c(.85,1.18),ylim=c(.5,nrow(ss)+.5),
       yaxt="n",ylab="",xlab="Hazard ratio per 1 SD of recomputed SE8",pch=19,
       col="#1B5269",main="TCGA-CESC endpoint sensitivity",cex=.9)
  abline(v=1,lty=2,col="grey55")
  segments(ss$CI_lower,y,ss$CI_upper,y,lwd=1.5,col="#1B5269")
  points(ss$HR,y,pch=19,col="#1B5269")
  axis(2,at=y,labels=paste(lab[ss$Endpoint],ml[ss$Model],sep=": "),las=2,cex.axis=.78)
  box()
}
pdf(file.path(out,"Figure_TCGA_Endpoint_Forest.pdf"),width=10,height=7)
plot_forest();dev.off()
tiff(file.path(out,"Figure_TCGA_Endpoint_Forest.tiff"),width=10,height=7,units="in",res=300,compression="lzw")
plot_forest();dev.off()
writeLines(c("SE8 scaling: fixed SD and mean in archived 291-patient cohort, separately for each SE8 version.",
 "PFI/DSS are additional endpoints; CDR OS is a source sensitivity; original OS unchanged.",
 "Clinical adjustment: age per 10 years, original stage group, original histology group.",
 "Immune adjustment: newly computed TPM ImmuneScore, same complete cases.",
 "Percent coefficient change is descriptive, not causal mediation; sign reversal is flagged.",
 "PH diagnostics are supplied; time-varying follow-up is warranted if important non-PH is detected.",
 "The forest plot is a review draft of matched complete-case models only."),
 file.path(out,"11_Analysis_Notes.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"12_SessionInfo.txt"))
cat("\n===== ENDPOINT MODEL COHORTS =====\n");print(cohort,row.names=FALSE)
cat("\n===== RECOMPUTED SE8: PFI / DSS / OS SENSITIVITY =====\n")
print(se8[se8$SE8_version=="SE8_recomputed",c("Endpoint","Model","N","Events","HR","CI_lower","CI_upper","P","BH_two_additional_endpoints")],row.names=FALSE)
cat("\n===== PH FLAGS =====\n")
if(nrow(ph)) print(ph[ph$Term%in%c("SE8_z","GLOBAL")&is.finite(ph$P_PH)&ph$P_PH<.05,,drop=FALSE],row.names=FALSE)
cat("\n===== STEP 17B COMPLETED =====\n",out,"\n")
