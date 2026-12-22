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

# R1 14B/14C: prespecified tertiles and three-knot restricted cubic spline.
# Uses existing patient-level files, no new data download or source overwrite.
root <- file.path(Sys.getenv("CESC_PROJECT_ROOT", unset = ""), "R1_Revision")
tcga_file <- NULL
cgci_file <- NULL
if (!requireNamespace("survival", quietly=TRUE))
  stop("Install survival first: install.packages('survival')")
library(survival)
find_input <- function(path,name) {
  if (!is.null(path)) { stopifnot(file.exists(path)); return(path) }
  x <- list.files(root,recursive=TRUE,full.names=TRUE)
  x <- x[tolower(basename(x))==tolower(name)]
  if (length(x)!=1L) { print(x); stop("Set exact input path at top: ",name) }
  x
}
tcga_file <- find_input(tcga_file,"03_TCGA_SE8_Immune_Model_Data.csv")
cgci_file <- find_input(cgci_file,"03_CGCI_Validated_OS_Cohort.csv")
out <- file.path(dirname(tcga_file),"14B_14C_Tertile_and_RCS")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
cat("TCGA:",tcga_file,"\nCGCI:",cgci_file,"\nOutput:",out,"\n")
push <- function(x,y) { x[[length(x)+1L]] <- y; x }
z <- function(x) { stopifnot(all(is.finite(x)),sd(x)>0); as.numeric(scale(x)) }
valid <- function(x) is.finite(x$OS_months)&x$OS_months>0&
  !is.na(x$OS_event)&x$OS_event %in% c(0,1)
clin <- function(x) x[is.finite(x$age)&!is.na(x$stage)&!is.na(x$histology),,drop=FALSE]
check_abundance <- function(x) stopifnot(is.numeric(x),all(is.finite(x)),all(x>=0),all(x<=1+1e-8))
qs <- function(x,p) as.numeric(quantile(x,probs=p,type=7,names=FALSE))
grp <- function(x,cuts) {
  stopifnot(length(unique(cuts))==2L)
  cut(x,breaks=c(-Inf,cuts,Inf),labels=c("Low","Intermediate","High"),
      right=TRUE,include.lowest=TRUE)
}
# Three knots (10, 50, 90 percentiles), one nonlinear basis, linear tails.
rcs_h <- function(x,k) {
  a <- k[1]; b <- k[2]; c <- k[3]
  stopifnot(a<b,b<c)
  (pmax(x-a,0)^3-pmax(x-b,0)^3*(c-a)/(c-b)+
     pmax(x-c,0)^3*(b-a)/(c-b))/(c-a)^2
}
tt_fun <- function(x,t,...) x*log(t/12)
fit <- function(dd,terms) {
  form <- if (length(terms)) reformulate(terms,response="Surv(OS_months,OS_event)") else
    as.formula("Surv(OS_months,OS_event)~1")
  coxph(form,data=dd,ties="efron",tt=tt_fun,na.action=na.fail,
        x=!any(grepl("^tt",terms)),y=TRUE)
}
ll <- function(f) tail(f$loglik,1)
df <- function(f) sum(!is.na(coef(f)))
aic <- function(f) -2*ll(f)+2*df(f)
lrt <- function(f0,f1) {
  lr <- 2*(ll(f1)-ll(f0)); dof <- df(f1)-df(f0)
  stopifnot(dof>0,lr> -1e-5)
  c(LRT=max(0,lr),DF=dof,P=pchisq(max(0,lr),dof,lower.tail=FALSE),
    Delta_AIC=aic(f0)-aic(f1))
}
Design <- list(); Counts <- list(); Tertile <- list(); TertileTest <- list()
SplineTest <- list(); SplineCurve <- list(); PH <- list(); KM <- list()
KMfit <- list()
record_ph <- function(f,dataset,cohort,adjustment,kind,dd) {
  if (any(grepl("^tt",names(coef(f))))) return(invisible(NULL))
  p <- tryCatch(cox.zph(f,transform="km")$table,
                error=function(e) { warning(conditionMessage(e)); NULL })
  if (!is.null(p)) PH <<- push(PH,data.frame(Dataset=dataset,Cohort=cohort,
    Adjustment=adjustment,Model=kind,N=nrow(dd),Term=rownames(p),
    ChiSq=p[,"chisq"],DF=p[,"df"],P=p[,"p"],row.names=NULL))
}
make_design <- function(x,label) {
  check_abundance(x)
  cuts <- qs(x,c(1/3,2/3)); knots <- qs(x,c(.1,.5,.9))
  stopifnot(length(unique(cuts))==2L,length(unique(knots))==3L)
  Design <<- push(Design,data.frame(Dataset=label,Full_OS_N=length(x),
     Tertile_cut1=cuts[1],Tertile_cut2=cuts[2],Knot10=knots[1],
     Knot50=knots[2],Knot90=knots[3],Plot_min=qs(x,.05),Plot_max=qs(x,.95)))
  list(cuts=cuts,knots=knots,grid=sort(unique(c(seq(qs(x,.05),qs(x,.95),length.out=151),knots[2]))))
}
make_count <- function(dd,label,cohort,cut_source) {
  for (g in levels(dd$Group)) {
    keep <- dd$Group==g
    Counts <<- push(Counts,data.frame(Dataset=label,Cohort=cohort,Cut_source=cut_source,
      Group=g,N=sum(keep),Events=sum(dd$OS_event[keep]),Median_SE8=median(dd$SE8[keep]),
      Min_SE8=if (any(keep)) min(dd$SE8[keep]) else NA_real_,
      Max_SE8=if (any(keep)) max(dd$SE8[keep]) else NA_real_))
  }
}
run_tertile <- function(dd,label,cohort,adjustment,terms,cut_source) {
  if (any(table(dd$Group)==0)) {
    warning("Empty tertile: ",label," ",cohort); return(invisible(NULL))
  }
  dd$Trend <- as.numeric(dd$Group)-1
  f0 <- fit(dd,terms); f1 <- fit(dd,c(terms,"Group")); ft <- fit(dd,c(terms,"Trend"))
  a <- lrt(f0,f1); b <- lrt(f0,ft)
  TertileTest <<- push(TertileTest,data.frame(Dataset=label,Cohort=cohort,
    Adjustment=adjustment,Cut_source=cut_source,N=nrow(dd),Events=sum(dd$OS_event),
    Global_LRT=a["LRT"],Global_DF=a["DF"],Global_P=a["P"],Delta_AIC=a["Delta_AIC"],
    Trend_LRT=b["LRT"],Trend_P=b["P"],row.names=NULL))
  for (g in c("Low","Intermediate","High")) {
    if (g=="Low") h <- c(1,NA,NA,NA) else {
      term <- paste0("Group",g); beta <- coef(f1)[[term]]; se <- sqrt(vcov(f1)[term,term])
      h <- c(exp(beta),exp(beta-qnorm(.975)*se),exp(beta+qnorm(.975)*se),
             2*pnorm(-abs(beta/se)))
    }
    Tertile <<- push(Tertile,data.frame(Dataset=label,Cohort=cohort,Adjustment=adjustment,
      Cut_source=cut_source,Group=g,N_model=nrow(dd),Events_model=sum(dd$OS_event),
      N_group=sum(dd$Group==g),Events_group=sum(dd$OS_event[dd$Group==g]),
      HR=h[1],CI_lower=h[2],CI_upper=h[3],P=h[4]))
  }
  record_ph(f1,label,cohort,adjustment,"Tertiles",dd)
}
run_spline <- function(dd,label,cohort,adjustment,terms,design) {
  k <- design$knots; ref <- k[2]
  # Use percentage points for numerical stability; both models are nested.
  dd$SE8_pct <- 100*dd$SE8
  dd$RCS_nl <- 100*rcs_h(dd$SE8,k)
  f0 <- fit(dd,terms); fl <- fit(dd,c(terms,"SE8_pct"))
  fs <- fit(dd,c(terms,"SE8_pct","RCS_nl"))
  all <- lrt(f0,fs); nl <- lrt(fl,fs); linear <- lrt(f0,fl)
  SplineTest <<- push(SplineTest,data.frame(Dataset=label,Cohort=cohort,
    Adjustment=adjustment,N=nrow(dd),Events=sum(dd$OS_event),
    Knot10=k[1],Knot50=k[2],Knot90=k[3],Reference=ref,
    Overall_LRT=all["LRT"],Overall_DF=all["DF"],Overall_P=all["P"],
    Nonlinear_LRT=nl["LRT"],Nonlinear_DF=nl["DF"],Nonlinear_P=nl["P"],
    Linear_P=linear["P"],AIC_linear=aic(fl),AIC_spline=aic(fs),row.names=NULL))
  # Pointwise Wald intervals from the contrast against the median.
  # With an immune-time covariate the immune term cancels at the same time.
  # SE8 itself remains a constant association in these shape models.
  beta <- coef(fs)[c("SE8_pct","RCS_nl")]
  V <- vcov(fs)[c("SE8_pct","RCS_nl"),c("SE8_pct","RCS_nl"),drop=FALSE]
  x <- design$grid
  D <- cbind(100*(x-ref),100*(rcs_h(x,k)-rcs_h(ref,k)))
  bh <- drop(D%*%beta); se <- sqrt(pmax(0,rowSums((D%*%V)*D)))
  SplineCurve <<- push(SplineCurve,data.frame(Dataset=label,Cohort=cohort,
    Adjustment=adjustment,SE8=x,SE8_pct=x*100,Reference=ref,HR=exp(bh),
    CI_lower=exp(bh-qnorm(.975)*se),CI_upper=exp(bh+qnorm(.975)*se)))
  record_ph(fs,label,cohort,adjustment,"RCS",dd)
}
run <- function(dd,label,cohort,design,adj,cut_source="Cohort_full_OS",spline=TRUE) {
  dd$Group <- grp(dd$SE8,design$cuts)
  make_count(dd,label,cohort,cut_source)
  for (nm in names(adj)) {
    run_tertile(dd,label,cohort,nm,adj[[nm]],cut_source)
    if (spline) run_spline(dd,label,cohort,nm,adj[[nm]],design)
  }
}
get_km <- function(dd,label,design,months) {
  dd$Group <- grp(dd$SE8,design$cuts)
  sf <- survfit(Surv(OS_months,OS_event)~Group,data=dd)
  sdif <- survdiff(Surv(OS_months,OS_event)~Group,data=dd)
  lp <- pchisq(sdif$chisq,length(sdif$n)-1,lower.tail=FALSE)
  for (g in levels(dd$Group)) for (m in months) {
    sel <- dd$Group==g
    KM <<- push(KM,data.frame(Dataset=label,Group=g,Time_months=m,
      N_at_risk=sum(sel & dd$OS_months>=m),
      Events_to_time=sum(sel & dd$OS_event==1 & dd$OS_months<=m),
      Logrank_P=lp))
  }
  KMfit[[label]] <<- list(fit=sf,p=lp,months=months,n=table(dd$Group))
}

d <- read.csv(tcga_file,stringsAsFactors=FALSE,check.names=FALSE)
req <- c("patient_id","SE8_original","SE8_recomputed","OS_months","OS_event",
         "age","stage_group","histology_group","ImmuneScore_original","ImmuneScore_TPM")
stopifnot(all(req%in%names(d)),!anyNA(d$patient_id),!anyDuplicated(d$patient_id),all(valid(d)))
stopifnot(all(is.na(d$stage_group)|d$stage_group%in%c("I-II","III-IV")),
          all(is.na(d$histology_group)|d$histology_group%in%c("Adenocarcinoma","Squamous")))
d$stage <- factor(d$stage_group,levels=c("I-II","III-IV"))
d$histology <- factor(d$histology_group,levels=c("Adenocarcinoma","Squamous"))
cv <- c("age","stage","histology")
tcga_design <- list()
for (src in c("original","recomputed")) {
  label <- paste0("TCGA_",src)
  d$SE8 <- d[[paste0("SE8_",src)]]
  des <- make_design(d$SE8,label); tcga_design[[src]] <- des
  run(d,label,"All_OS",des,list(Unadjusted=character(0)))
  get_km(d,label,des,c(0,12,24,36,48,60))
  co <- d[is.finite(d$ImmuneScore_original)&is.finite(d$ImmuneScore_TPM),,drop=FALSE]
  cc <- clin(co)
  iv <- if (src=="original") "ImmuneScore_original" else "ImmuneScore_TPM"
  cc$Immune_z <- z(cc[[iv]])
  models <- list(Unadjusted=character(0),Clinical=cv,Clinical_Immune=c(cv,"Immune_z"),
                 Clinical_Immune_time=c(cv,"Immune_z","tt(Immune_z)"))
  run(cc,label,"Common_clinical",des,models)
  if (src=="recomputed") {
    fc <- clin(d[is.finite(d$ImmuneScore_TPM),,drop=FALSE])
    fc$Immune_z <- z(fc$ImmuneScore_TPM)
    run(fc,label,"New_only_clinical",des,models)
  }
}
g <- read.csv(cgci_file,stringsAsFactors=FALSE,check.names=FALSE)
req <- c("patient_id","OS_days","OS_event","SE8","age","stage","histology","HIV")
stopifnot(all(req%in%names(g)),!anyNA(g$patient_id),!anyDuplicated(g$patient_id))
g$OS_months <- g$OS_days/(365.25/12); stopifnot(all(valid(g)))
g$stage <- factor(ifelse(is.na(g$stage),NA_character_,
  ifelse(grepl("^Stage (III|IV)",g$stage),"III-IV",
    ifelse(grepl("^Stage (I|II)",g$stage),"I-II",NA_character_))),levels=c("I-II","III-IV"))
g$histology <- factor(ifelse(is.na(g$histology),NA_character_,
  ifelse(g$histology=="Squamous","Squamous","Non_squamous")),
  levels=c("Non_squamous","Squamous"))
g$HIV <- factor(g$HIV,levels=c("Negative","Positive"))
gd <- make_design(g$SE8,"CGCI_recomputed")
run(g,"CGCI_recomputed","All_OS",gd,list(Unadjusted=character(0)))
get_km(g,"CGCI_recomputed",gd,c(0,6,12,18,24))
gm <- clin(g); gm <- gm[!is.na(gm$HIV),,drop=FALSE]
gmods <- list(Unadjusted=character(0),Clinical=cv,Clinical_HIV=c(cv,"HIV"))
run(gm,"CGCI_recomputed","Matched_clinical_HIV",gd,gmods)
# Supplementary transportability check: use fixed TCGA cut points in external data.
run(gm,"CGCI_recomputed","Matched_TCGA_cutpoints",tcga_design$recomputed,
    list(Clinical_HIV=c(cv,"HIV")),cut_source="TCGA_recomputed_full_OS",spline=FALSE)

save <- function(x,name) {
  y <- do.call(rbind,x); write.csv(y,file.path(out,name),row.names=FALSE); y
}
D <- save(Design,"01_Tertile_Cutpoints_and_RCS_Knots.csv")
C <- save(Counts,"02_Tertile_Group_QC.csv")
T <- save(Tertile,"03_Tertile_Cox.csv")
L <- save(TertileTest,"04_Tertile_Global_and_Trend_Tests.csv")
S <- save(SplineTest,"05_RCS_Overall_and_Nonlinear_Tests.csv")
R <- save(SplineCurve,"06_RCS_Curve_Data.csv")
P <- save(PH,"07_PH_Diagnostics.csv")
K <- save(KM,"08_KM_At_Risk_and_Logrank.csv")
writeLines(capture.output(sessionInfo()),file.path(out,"09_SessionInfo.txt"))

# Export editable vector PDF pages; full-cohort KM curves are descriptive.
pdf(file.path(out,"Figure_Tertile_KM.pdf"),width=7,height=5.5)
cols <- c("#405C83","#D39B3F","#12837D")
for (label in names(KMfit)) {
  v <- KMfit[[label]]
  ending <- max(v$months)
  par(mar=c(4.7,4.7,3.5,1))
  plot(v$fit,xlim=c(0,ending),ylim=c(0,1),col=cols,lwd=2,
       conf.int=FALSE,mark.time=TRUE,xlab="Follow-up (months)",ylab="Overall survival probability",
       main=gsub("_"," ",label),bty="l",xaxt="n")
  axis(1,at=v$months)
  legend("bottomleft",legend=paste0(names(v$n)," (n=",as.integer(v$n),")"),
         col=cols,lwd=2,bty="n",cex=.86)
  mtext(sprintf("Unadjusted log-rank P = %.3g (all follow-up)",v$p),side=3,line=.2,cex=.83)
}
dev.off()

# Primary adjusted curves; plot 5th-95th percentile, fit uses entire cohort.
pdf(file.path(out,"Figure_RCS_Adjusted.pdf"),width=7,height=5.5)
for (label in c("TCGA_original","TCGA_recomputed","CGCI_recomputed")) {
  cohort <- if (label=="CGCI_recomputed") "Matched_clinical_HIV" else "Common_clinical"
  adjustment <- if (label=="CGCI_recomputed") "Clinical_HIV" else "Clinical_Immune_time"
  rr <- R[R$Dataset==label&R$Cohort==cohort&R$Adjustment==adjustment,,drop=FALSE]
  ss <- S[S$Dataset==label&S$Cohort==cohort&S$Adjustment==adjustment,,drop=FALSE]
  stopifnot(nrow(rr)>1,nrow(ss)==1)
  par(mar=c(4.7,4.7,3.8,1))
  yr <- range(c(rr$CI_lower,rr$CI_upper,1),finite=TRUE)
  plot(rr$SE8_pct,rr$HR,type="n",log="y",ylim=yr,
       xlab="SE8 abundance (%)",ylab="Hazard ratio (reference: median)",
       main=gsub("_"," ",label),bty="l")
  polygon(c(rr$SE8_pct,rev(rr$SE8_pct)),c(rr$CI_lower,rev(rr$CI_upper)),
          col=adjustcolor("#12837D",alpha.f=.19),border=NA)
  abline(h=1,lty=2,col="#777777")
  abline(v=100*c(ss$Knot10,ss$Knot50,ss$Knot90),lty=3,col="#A0A0A0")
  lines(rr$SE8_pct,rr$HR,col="#12837D",lwd=2.2)
  mtext(sprintf("Overall P = %.3g; nonlinearity P = %.3g",ss$Overall_P,ss$Nonlinear_P),
        side=3,line=.2,cex=.83)
}
dev.off()

cat("\n===== CUTPOINTS AND KNOTS =====\n"); print(D,row.names=FALSE)
cat("\n===== PRIMARY TERTILE COX =====\n")
print(subset(T,(Dataset=="TCGA_recomputed"&Cohort=="Common_clinical"&Adjustment=="Clinical_Immune_time") |
   (Dataset=="CGCI_recomputed"&Cohort=="Matched_clinical_HIV"&Adjustment=="Clinical_HIV")),
   row.names=FALSE)
cat("\n===== PRIMARY RCS TESTS =====\n")
print(subset(S,(grepl("^TCGA",Dataset)&Cohort=="Common_clinical"&Adjustment=="Clinical_Immune_time") |
   (Dataset=="CGCI_recomputed"&Cohort=="Matched_clinical_HIV"&Adjustment=="Clinical_HIV")),
   row.names=FALSE)
cat("\n===== 14B/14C COMPLETED =====\n",out,"\n")
