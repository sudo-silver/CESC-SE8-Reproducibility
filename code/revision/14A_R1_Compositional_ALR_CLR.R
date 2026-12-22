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

# R1 14A: compositional sensitivity analysis with prespecified pseudocounts.
# Reads patient-level files generated previously; does not modify source files.
root <- file.path(Sys.getenv("CESC_PROJECT_ROOT", unset = ""), "R1_Revision")
tcga_file <- NULL
cgci_file <- NULL
if (!requireNamespace("survival",quietly=TRUE))
  stop("Install survival first: install.packages('survival')")
library(survival)
find_input <- function(path,name) {
  if (!is.null(path)) { stopifnot(file.exists(path)); return(path) }
  x <- list.files(root,recursive=TRUE,full.names=TRUE)
  x <- x[tolower(basename(x))==tolower(name)]
  if (length(x)!=1L) { print(x); stop("Set the exact input path at the top: ",name) }
  x
}
tcga_file <- find_input(tcga_file,"03_TCGA_SE8_Immune_Model_Data.csv")
cgci_file <- find_input(cgci_file,"03_CGCI_Validated_OS_Cohort.csv")
out <- file.path(dirname(tcga_file),"14A_Compositional_ALR_CLR")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
cat("TCGA:",tcga_file,"\nCGCI:",cgci_file,"\nOutput:",out,"\n")
components <- c("NonSE",paste0("SE",1:9))
eps_values <- c(1e-6,1e-4)
z <- function(x) {
  stopifnot(all(is.finite(x)), sd(x)>0)
  as.numeric(scale(x))
}
push <- function(x,y) { x[[length(x)+1L]] <- y; x }
QC <- list(); CQC <- list(); Counts <- list(); Cor <- list()
Results <- list(); PH <- list(); Nine <- list(); Hist <- list()
Joint <- list(); Time <- list()
matrix_of <- function(d,suffix="") {
  cols <- paste0(components,suffix)
  stopifnot(all(cols %in% names(d)))
  x <- as.matrix(d[,cols,drop=FALSE]); colnames(x) <- components
  stopifnot(is.numeric(x),all(is.finite(x)),all(x>=0),
            max(abs(rowSums(x)-1))<1e-5)
  x
}
qc_comp <- function(x,label) {
  QC <<- push(QC,data.frame(Dataset=label,N=nrow(x),
    Sum_min=min(rowSums(x)),Sum_max=max(rowSums(x)),
    Max_closure_error=max(abs(rowSums(x)-1)),N_exact_zero=sum(x==0),
    N_le_1e_minus6=sum(x<=1e-6),N_le_1e_minus4=sum(x<=1e-4)))
  CQC <<- push(CQC,data.frame(Dataset=label,Component=colnames(x),
    Min=apply(x,2,min),Median=apply(x,2,median),Max=apply(x,2,max),
    Exact_zero=colSums(x==0),N_le_1e_minus6=colSums(x<=1e-6),N_le_1e_minus4=colSums(x<=1e-4)))
}
transform_comp <- function(x,method,eps=NA_real_) {
  if (method=="Raw") return(x[,components[-1],drop=FALSE])
  stopifnot(is.finite(eps),eps>0)
  # Closure after adding a constant cancels in the log-ratios.
  lx <- log2(x+eps)
  y <- if (method=="ALR") sweep(lx,1,lx[,"NonSE"],"-") else
    if (method=="CLR") sweep(lx,1,rowMeans(lx),"-") else stop("Unknown method")
  y[,components[-1],drop=FALSE]
}
spec <- rbind(data.frame(Method="Raw",Epsilon=NA_real_),
  expand.grid(Method=c("ALR","CLR"),Epsilon=eps_values,stringsAsFactors=FALSE))
tt_fun <- function(x,t,...) x*log(t/12)
fit <- function(dd,terms) {
  coxph(reformulate(terms,response="Surv(OS_months,OS_event)"),
    data=dd,ties="efron",tt=tt_fun,na.action=na.fail,
    x=!any(grepl("^tt",terms)),y=TRUE)
}
fit_row <- function(f,term,dd,method,eps,sd_log,dataset,cohort,model,component,
                    time=FALSE) {
  b <- unname(coef(f)[term]); s <- sqrt(vcov(f)[term,term]); ci <- b+c(-1,1)*qnorm(.975)*s
  ratio_hr <- if (method=="Raw") rep(NA_real_,3) else exp(c(b,ci)/sd_log)
  is_tv <- any(grepl("^tt",names(coef(f))))
  data.frame(Dataset=dataset,Cohort=cohort,Method=method,Epsilon=eps,Model=model,
    Component=component,N=nrow(dd),Events=sum(dd$OS_event),Scale_SD=sd_log,
    Beta=b,SE=s,HR=exp(b),CI_lower=exp(ci[1]),CI_upper=exp(ci[2]),
    P=2*pnorm(-abs(b/s)),HR_per_log2_unit=ratio_hr[1],
    Log2_CI_lower=ratio_hr[2],Log2_CI_upper=ratio_hr[3],
    HR_interpretation=if (time) "per SD at 12 months" else "per SD constant coefficient",
    AIC=AIC(f),C_index=if (is_tv) NA_real_ else unname(summary(f)$concordance[1]))
}
record_ph <- function(f,dd,dataset,cohort,method,eps,model) {
  p <- tryCatch(cox.zph(f,transform="km")$table,
                error=function(e) { warning(conditionMessage(e)); NULL })
  if (!is.null(p)) PH <<- push(PH,data.frame(Dataset=dataset,Cohort=cohort,Method=method,
    Epsilon=eps,Model=model,N=nrow(dd),Term=rownames(p),
    ChiSq=p[,"chisq"],DF=p[,"df"],P=p[,"p"],row.names=NULL))
}
cmp <- function(f0,f1,dataset,cohort,method,eps,label,dd) {
  l0 <- logLik(f0); l1 <- logLik(f1)
  lr <- 2*(as.numeric(l1)-as.numeric(l0)); df <- attr(l1,"df")-attr(l0,"df")
  stopifnot(df>0,lr> -1e-6)
  Time <<- push(Time,data.frame(Dataset=dataset,Cohort=cohort,Method=method,Epsilon=eps,
    Comparison=label,N=nrow(dd),Events=sum(dd$OS_event),LRT=max(0,lr),DF=df,
    LRT_P=pchisq(max(0,lr),df,lower.tail=FALSE),Delta_AIC=AIC(f0)-AIC(f1)))
}
run_se8 <- function(dd,x,dataset,cohort,covars=character(),imm=NULL,do_time=FALSE,
                    cgci_time=FALSE,do_hist=FALSE,do_joint=FALSE) {
  stopifnot(nrow(dd)==nrow(x))
  Counts <<- push(Counts,data.frame(Dataset=dataset,Cohort=cohort,
    N=nrow(dd),Events=sum(dd$OS_event)))
  if (!is.null(imm)) dd$Immune_z <- z(dd[[imm]])
  for (i in seq_len(nrow(spec))) {
    m <- spec$Method[i]; ep <- spec$Epsilon[i]
    y <- transform_comp(x,m,ep)
    dd$SE8_z <- z(y[,"SE8"]); s <- sd(y[,"SE8"])
    Cor <<- push(Cor,data.frame(Dataset=dataset,Cohort=cohort,Method=m,Epsilon=ep,
      N=nrow(dd),Spearman_raw_SE8=cor(y[,"SE8"],x[,"SE8"],method="spearman"),
      Spearman_NonSE=cor(y[,"SE8"],x[,"NonSE"],method="spearman")))
    # In the same subset, compare before and after adjustment.
    termsets <- list(Unadjusted="SE8_z")
    if (length(covars)) termsets$Clinical <- c(covars[covars!="HIV"],"SE8_z")
    if ("HIV" %in% covars) termsets$Clinical_HIV <- c(covars,"SE8_z")
    if (!is.null(imm)) {
      nm_imm <- if (length(covars)) "Clinical_Immune" else "Immune_only_adjusted"
      termsets[[nm_imm]] <- c(covars,"SE8_z","Immune_z")
    }
    fits <- lapply(termsets,function(v) fit(dd,v))
    for (nm in names(fits)) {
      f <- fits[[nm]]
      Results <<- push(Results,fit_row(f,"SE8_z",dd,m,ep,s,dataset,cohort,nm,"SE8"))
      record_ph(f,dd,dataset,cohort,m,ep,nm)
    }
    if (do_time && !is.null(imm)) {
      terms <- c(covars,"SE8_z","Immune_z")
      m2 <- fit(dd,c(terms,"tt(Immune_z)"))
      m3 <- fit(dd,c(terms,"tt(Immune_z)","tt(SE8_z)"))
      red <- fit(dd,c(covars,"Immune_z","tt(Immune_z)"))
      Results <<- push(Results,fit_row(m2,"SE8_z",dd,m,ep,s,dataset,cohort,
                                     "Immune_time","SE8"))
      Results <<- push(Results,fit_row(m3,"SE8_z",dd,m,ep,s,dataset,cohort,
                                     "Both_time","SE8",TRUE))
      cmp(fits$Clinical_Immune,m2,dataset,cohort,m,ep,"Static_vs_Immune_time",dd)
      cmp(m2,m3,dataset,cohort,m,ep,"Add_SE8_time",dd)
      cmp(red,m2,dataset,cohort,m,ep,"Add_constant_SE8_to_Immune_time",dd)
      cmp(red,m3,dataset,cohort,m,ep,"Add_SE8_and_SE8_time",dd)
    }
    if (cgci_time && "HIV" %in% covars) {
      f <- fit(dd,c(covars,"SE8_z","tt(SE8_z)"))
      Results <<- push(Results,fit_row(f,"SE8_z",dd,m,ep,s,dataset,cohort,
                        "Clinical_HIV_SE8_time","SE8",TRUE))
      cmp(fits$Clinical_HIV,f,dataset,cohort,m,ep,"Static_vs_SE8_time",dd)
    }
    if (do_hist && m!="Raw" && !is.null(imm)) {
      dd$Outcome <- y[,"SE8"]
      hfits <- list(Before=lm(Outcome~age+stage+histology,data=dd,na.action=na.fail),
                    After=lm(Outcome~age+stage+histology+Immune_z,data=dd,na.action=na.fail))
      for (nm in names(hfits)) {
        h <- hfits[[nm]]; term <- "histologySquamous"; ci <- confint(h,term)
        Hist <<- push(Hist,data.frame(Dataset=dataset,Cohort=cohort,Method=m,Epsilon=ep,
          Model=nm,N=nobs(h),Beta=coef(h)[[term]],CI_lower=ci[1,1],CI_upper=ci[1,2],
          P=summary(h)$coefficients[term,"Pr(>|t|)"],row.names=NULL))
      }
    }
    # Exploratory joint model: nine identifiable ALR coordinates, not ten CLRs.
    # Event counts limit reliability; do not use for selection or definitive claims.
    if (do_joint && m=="ALR") {
      zz <- paste0(colnames(y),"_z")
      for (j in seq_along(zz)) dd[[zz[j]]] <- z(y[,j])
      f <- fit(dd,c(covars,zz))
      for (j in seq_along(zz))
        Joint <<- push(Joint,fit_row(f,zz[j],dd,m,ep,sd(y[,j]),dataset,cohort,
                                    "Exploratory_joint_9_ALR",colnames(y)[j]))
    }
  }
}
run_nine <- function(dd,x,dataset,cohort) {
  for (i in seq_len(nrow(spec))) {
    m <- spec$Method[i]; ep <- spec$Epsilon[i]; y <- transform_comp(x,m,ep)
    rows <- lapply(colnames(y),function(v) {
      dd$Component_z <- z(y[,v])
      f <- fit(dd,"Component_z")
      fit_row(f,"Component_z",dd,m,ep,sd(y[,v]),dataset,cohort,"Univariate",v)
    })
    tab <- do.call(rbind,rows)
    tab$FDR_BH <- p.adjust(tab$P,method="BH")
    Nine <<- push(Nine,tab)
  }
}
valid <- function(d) is.finite(d$OS_months)&d$OS_months>0&
  !is.na(d$OS_event)&d$OS_event %in% c(0,1)
clin <- function(d) d[is.finite(d$age)&!is.na(d$stage)&!is.na(d$histology),,drop=FALSE]
d <- read.csv(tcga_file,check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(!anyNA(d$patient_id),!anyDuplicated(d$patient_id),all(valid(d)),
          all(is.na(d$stage_group)|d$stage_group %in% c("I-II","III-IV")),
          all(is.na(d$histology_group)|d$histology_group %in% c("Adenocarcinoma","Squamous")))
d$stage <- factor(d$stage_group,levels=c("I-II","III-IV"))
d$histology <- factor(d$histology_group,levels=c("Adenocarcinoma","Squamous"))
co <- d[is.finite(d$ImmuneScore_original)&is.finite(d$ImmuneScore_TPM),,drop=FALSE]
fresh <- d[is.finite(d$ImmuneScore_TPM),,drop=FALSE]
for (src in c("original","recomputed")) {
  dataset <- paste0("TCGA_",src); suffix <- paste0("_",src)
  x <- matrix_of(d,suffix); qc_comp(x,dataset)
  run_nine(d,x,dataset,"All_OS")
  run_se8(d,x,dataset,"All_OS")
  iv <- if (src=="original") "ImmuneScore_original" else "ImmuneScore_TPM"
  run_se8(co,matrix_of(co,suffix),dataset,"Common",imm=iv)
  cc <- clin(co)
  run_se8(cc,matrix_of(cc,suffix),dataset,"Common_clinical",
          c("age","stage","histology"),iv,do_time=TRUE,do_hist=TRUE,do_joint=TRUE)
  if (src=="recomputed") {
    run_se8(fresh,matrix_of(fresh,suffix),dataset,"New_only",imm=iv)
    fc <- clin(fresh)
    run_se8(fc,matrix_of(fc,suffix),dataset,"New_only_clinical",
      c("age","stage","histology"),iv,do_time=TRUE)
  }
}
g <- read.csv(cgci_file,check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(!anyNA(g$patient_id),!anyDuplicated(g$patient_id))
g$OS_months <- g$OS_days/(365.25/12); stopifnot(all(valid(g)))
g$stage <- factor(ifelse(is.na(g$stage),NA_character_,
  ifelse(grepl("^Stage (III|IV)",g$stage),"III-IV",
    ifelse(grepl("^Stage (I|II)",g$stage),"I-II",NA_character_))),levels=c("I-II","III-IV"))
g$histology <- factor(ifelse(is.na(g$histology),NA_character_,
                            ifelse(g$histology=="Squamous","Squamous","Non_squamous")),
                      levels=c("Non_squamous","Squamous"))
g$HIV <- factor(g$HIV,levels=c("Negative","Positive"))
xg <- matrix_of(g); qc_comp(xg,"CGCI_recomputed")
run_nine(g,xg,"CGCI_recomputed","All_OS")
run_se8(g,xg,"CGCI_recomputed","All_OS")
gm <- clin(g); gm <- gm[!is.na(gm$HIV),,drop=FALSE]
run_se8(gm,matrix_of(gm),"CGCI_recomputed","Matched_clinical_HIV",
        c("age","stage","histology","HIV"),cgci_time=TRUE,do_joint=TRUE)

save_rows <- function(rows,name) {
  a <- do.call(rbind,rows); write.csv(a,file.path(out,name),row.names=FALSE); a
}
Q <- save_rows(QC,"01_Compositional_QC.csv")
save_rows(CQC,"02_Component_Near_Zero_QC.csv")
C <- save_rows(Counts,"03_Cohort_QC.csv")
R <- save_rows(Results,"04_SE8_Cox_ALR_CLR.csv")
save_rows(PH,"05_PH_Diagnostics_ALR_CLR.csv")
save_rows(Nine,"06_Nine_SE_Univariate_FDR.csv")
H <- save_rows(Hist,"07_Histology_ALR_CLR.csv")
save_rows(Joint,"08_Exploratory_Joint_ALR.csv")
save_rows(Time,"09_Time_Varying_LRT_ALR_CLR.csv")
save_rows(Cor,"10_Transform_Spearman_Correlations.csv")
writeLines(capture.output(sessionInfo()),file.path(out,"11_SessionInfo.txt"))
cat("\n===== COMPOSITIONAL QC =====\n"); print(Q,row.names=FALSE)
cat("\n===== SAMPLE QC =====\n"); print(C,row.names=FALSE)
cat("\n===== PRIMARY ADJUSTED SE8 RESULTS =====\n")
print(subset(R,(Dataset=="TCGA_recomputed"&Cohort=="Common_clinical"&Model %in% c("Clinical_Immune","Immune_time")) |
          (Dataset=="CGCI_recomputed"&Model=="Clinical_HIV"),
  select=c(Dataset,Cohort,Method,Epsilon,Model,N,Events,HR,CI_lower,CI_upper,P)),row.names=FALSE)
cat("\n===== HISTOLOGY LOG-RATIO RESULTS =====\n"); print(H,row.names=FALSE)
cat("\n===== 14A COMPLETED =====\n",out,"\n")
