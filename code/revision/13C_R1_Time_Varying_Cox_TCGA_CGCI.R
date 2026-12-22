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

# R1 13C: time-varying hazard ratios, TCGA-CESC and CGCI.
# Inputs are already-generated CSVs; no extraction/download, no source overwrite.
root <- file.path(Sys.getenv("CESC_PROJECT_ROOT", unset = ""), "R1_Revision")
tcga_file <- NULL  # Set an exact CSV path if automatic detection finds duplicates.
cgci_file <- NULL  # Set an exact CSV path if not found automatically.
if (!requireNamespace("survival", quietly=TRUE))
  stop("Install survival: install.packages('survival')")
library(survival)

find_input <- function(path, name, optional=FALSE) {
  if (!is.null(path)) {
    stopifnot(file.exists(path))
    return(path)
  }
  candidates <- list.files(root, recursive=TRUE, full.names=TRUE)
  candidates <- candidates[tolower(basename(candidates)) == tolower(name)]
  if (length(candidates)==1L) return(candidates)
  print(candidates)
  if (optional) {
    warning("CGCI input missing/ambiguous; TCGA will run. Set cgci_file and rerun.")
    return(NULL)
  }
  stop("Set the exact input path at the top of the script: ", name)
}
tcga_file <- find_input(tcga_file, "03_TCGA_SE8_Immune_Model_Data.csv")
cgci_file <- find_input(cgci_file, "03_CGCI_Validated_OS_Cohort.csv", TRUE)
out <- file.path(dirname(tcga_file), "13C_Time_Varying_Cox")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
cat("TCGA input:", tcga_file, "\nCGCI input:", cgci_file, "\nOutput:", out, "\n")
z <- function(x) {
  stopifnot(is.numeric(x), all(is.finite(x)), sd(x)>0)
  as.numeric(scale(x))
}
valid <- function(x) is.finite(x$OS_months) & x$OS_months>0 &
                     !is.na(x$OS_event) & x$OS_event %in% c(0,1)
clinical_cc <- function(x) x[is.finite(x$age) & !is.na(x$stage) &
                              !is.na(x$histology),,drop=FALSE]
finite_cols <- function(x, cols) Reduce(`&`, lapply(cols, function(v) is.finite(x[[v]])))
# Time is months. beta of the main effect is the log-HR at 12 months.
tt_fun <- function(x, t, ...) x * log(t/12)

qc <- list(); models <- list(); coefs <- list(); comparisons <- list()
time_hr <- list(); ph_rows <- list()
push <- function(x, value) { x[[length(x)+1L]] <- value; x }
fit <- function(dd, terms) {
  f <- reformulate(terms, response="Surv(OS_months, OS_event)")
  # model=TRUE is not supported for tt() terms.
  coxph(f, data=dd, ties="efron", tt=tt_fun, na.action=na.fail,
        x=!any(grepl("^tt",terms)), y=TRUE)
}
record <- function(f, cohort, analysis, model, dd, static=FALSE) {
  # Use patient counts from the unchanged input; tt() expands risk sets internally.
  ll <- logLik(f); sm <- summary(f); cc <- sm$coefficients
  models <<- push(models, data.frame(Cohort=cohort, Analysis=analysis, Model=model,
    N=nrow(dd), Events=sum(dd$OS_event), LogLik=as.numeric(ll),
    DF=attr(ll,"df"), AIC=AIC(f)))
  coefs <<- push(coefs, data.frame(Cohort=cohort, Analysis=analysis, Model=model,
    Term=rownames(cc), Beta=cc[,"coef"], SE=cc[,"se(coef)"],
    P=cc[,"Pr(>|z|)"], row.names=NULL))
  if (static) {
    p <- cox.zph(f, transform="km")$table
    ph_rows <<- push(ph_rows, data.frame(Cohort=cohort, Analysis=analysis, Model=model,
      Term=rownames(p), ChiSq=p[,"chisq"], DF=p[,"df"], P=p[,"p"], row.names=NULL))
  }
}
compare <- function(a,b,cohort,analysis,label,dd) {
  la <- logLik(a); lb <- logLik(b)
  df <- attr(lb,"df")-attr(la,"df")
  lr <- 2*(as.numeric(lb)-as.numeric(la))
  if (df<=0 || lr < -1e-6) stop("Invalid nested comparison: ",label)
  comparisons <<- push(comparisons, data.frame(Cohort=cohort, Analysis=analysis,
    Comparison=label, N=nrow(dd), Events=sum(dd$OS_event), LRT=max(0,lr), DF=df,
    LRT_P=pchisq(max(0,lr),df,lower.tail=FALSE), AIC_reduced=AIC(a),
    AIC_full=AIC(b), Delta_AIC=AIC(a)-AIC(b)))
}
get_hr <- function(f, term, m) {
  b <- coef(f); V <- vcov(f); a <- setNames(rep(0,length(b)),names(b))
  stopifnot(term %in% names(b))
  a[term] <- 1
  tv <- paste0("tt(",term,")")
  if (tv %in% names(b)) a[tv] <- log(m/12)
  loghr <- sum(a*b); se <- sqrt(drop(t(a)%*%V%*%a))
  c(HR=exp(loghr), Lower=exp(loghr-qnorm(.975)*se),
    Upper=exp(loghr+qnorm(.975)*se), P=2*pnorm(-abs(loghr/se)))
}
record_times <- function(f, dd, cohort, analysis, model, terms, months) {
  for (v in terms) for (m in months) {
    h <- get_hr(f,v,m)
    at_risk <- sum(dd$OS_months>=m)
    time_hr <<- push(time_hr,data.frame(Cohort=cohort, Analysis=analysis, Model=model,
      Term=v, Time_months=m, N_at_risk=at_risk,
      Events_to_time=sum(dd$OS_event==1 & dd$OS_months<=m),
      HR=h["HR"], CI_lower=h["Lower"], CI_upper=h["Upper"], P=h["P"],
      Sparse_risk_set=at_risk<20, row.names=NULL))
  }
}
# TCGA data: mirror 13B cohort definitions and scaling.
d <- read.csv(tcga_file, stringsAsFactors=FALSE, check.names=FALSE)
spec <- data.frame(Analysis=c("A_original","B_recomputed_oldImmune","C_recomputed_TPM",
  "D_recomputed_CD8_GZMB","E_recomputed_CYT"),
  SE=c("SE8_original",rep("SE8_recomputed",4)),
  Immune=c("ImmuneScore_original","ImmuneScore_original","ImmuneScore_TPM","CD8_GZMB","log2_CYT"))
req <- unique(c("patient_id","age","stage_group","histology_group","OS_months","OS_event",spec$SE,spec$Immune))
stopifnot(all(req %in% names(d)), !anyNA(d$patient_id), !anyDuplicated(d$patient_id))
stopifnot(all(is.na(d$stage_group)|d$stage_group %in% c("I-II","III-IV")),
          all(is.na(d$histology_group)|d$histology_group %in% c("Adenocarcinoma","Squamous")))
d$stage <- factor(d$stage_group, levels=c("I-II","III-IV"))
d$histology <- factor(d$histology_group, levels=c("Adenocarcinoma","Squamous"))
common <- d[valid(d) & finite_cols(d,unique(c(spec$SE,spec$Immune))),,drop=FALSE]
fresh <- d[valid(d) & finite_cols(d,unique(c(spec$SE[3:5],spec$Immune[3:5]))),,drop=FALSE]
sets <- list(Common=common,Common_clinical=clinical_cc(common),
  New_only=fresh,New_only_clinical=clinical_cc(fresh))

for (cohort in names(sets)) {
  dd <- sets[[cohort]]
  qc <- push(qc,data.frame(Cohort=cohort,N=nrow(dd),Events=sum(dd$OS_event)))
  covars <- if (grepl("clinical",cohort)) c("age","stage","histology") else character()
  for (k in if (grepl("^Common",cohort)) 1:5 else 3:5) {
    tag <- spec$Analysis[k]
    dd$SE8_z <- z(dd[[spec$SE[k]]]); dd$Immune_z <- z(dd[[spec$Immune[k]]])
    x <- c(covars,"SE8_z","Immune_z")
    m0 <- fit(dd,x)
    m1 <- fit(dd,c(x,"tt(SE8_z)"))
    m2 <- fit(dd,c(x,"tt(Immune_z)"))
    m3 <- fit(dd,c(x,"tt(SE8_z)","tt(Immune_z)"))
    red <- fit(dd,c(covars,"Immune_z","tt(Immune_z)"))
    fts <- list(M0_static=m0,M1_SE8_time=m1,M2_Immune_time=m2,
                M3_both_time=m3,Reduced_Immune_time=red)
    for (nm in names(fts)) record(fts[[nm]],cohort,tag,nm,dd,nm=="M0_static")
    compare(m0,m3,cohort,tag,"M0_vs_M3_both_time",dd)
    compare(m2,m3,cohort,tag,"M2_vs_M3_add_SE8_time",dd)
    compare(m1,m3,cohort,tag,"M1_vs_M3_add_Immune_time",dd)
    compare(m0,m2,cohort,tag,"M0_vs_M2_add_Immune_time",dd)
    compare(red,m3,cohort,tag,"Add_SE8_and_SE8_time_to_Immune_time",dd)
    compare(red,m2,cohort,tag,"Add_constant_SE8_to_Immune_time",dd)
    # M3 pointwise Wald intervals for both terms; also parsimonious M2.
    record_times(m3,dd,cohort,tag,"M3_both_time",c("SE8_z","Immune_z"),c(12,36,60))
    record_times(m2,dd,cohort,tag,"M2_Immune_time",c("SE8_z","Immune_z"),c(12,36,60))
  }
}

# CGCI: validated 112 patients, plus common clinical/HIV complete cases (109).
if (!is.null(cgci_file)) {
  g <- read.csv(cgci_file,stringsAsFactors=FALSE,check.names=FALSE)
  req <- c("patient_id","OS_days","OS_event","SE8","age","stage","histology","HIV")
  stopifnot(all(req %in% names(g)),!anyNA(g$patient_id),!anyDuplicated(g$patient_id))
  g$OS_months <- g$OS_days/(365.25/12)
  g <- g[valid(g)&is.finite(g$SE8),,drop=FALSE]
  g$stage_group <- ifelse(is.na(g$stage),NA_character_,
      ifelse(grepl("^Stage (III|IV)",g$stage),"III-IV",
        ifelse(grepl("^Stage (I|II)",g$stage),"I-II",NA_character_)))
  g$stage <- factor(g$stage_group,levels=c("I-II","III-IV"))
  g$histology <- factor(ifelse(is.na(g$histology),NA_character_,
    ifelse(g$histology=="Squamous","Squamous","Non_squamous")),
    levels=c("Non_squamous","Squamous"))
  g$HIV <- factor(g$HIV,levels=c("Negative","Positive"))
  gm <- clinical_cc(g); gm <- gm[!is.na(gm$HIV),,drop=FALSE]
  qc <- push(qc,data.frame(Cohort="CGCI_all",N=nrow(g),Events=sum(g$OS_event)))
  qc <- push(qc,data.frame(Cohort="CGCI_matched",N=nrow(gm),Events=sum(gm$OS_event)))
  for (tag in c("All_unadjusted","Matched_unadjusted","Matched_clinical","Matched_clinical_HIV")) {
    dd <- if (tag=="All_unadjusted") g else gm
    cohort <- if (tag=="All_unadjusted") "CGCI_all" else "CGCI_matched"
    dd$SE8_z <- z(dd$SE8)
    cv <- if (tag=="Matched_clinical") c("age","stage","histology") else
      if (tag=="Matched_clinical_HIV") c("age","stage","histology","HIV") else character()
    x <- c(cv,"SE8_z")
    f0 <- fit(dd,x); f1 <- fit(dd,c(x,"tt(SE8_z)"))
    if (tag=="Matched_clinical_HIV" && abs(exp(coef(f0)["SE8_z"])-0.8657128)>1e-4)
      warning("CGCI static HR differs from archived 12B; check input/covariate encoding.")
    record(f0,cohort,tag,"Static",dd,TRUE)
    record(f1,cohort,tag,"SE8_time",dd)
    compare(f0,f1,cohort,tag,"Static_vs_SE8_time",dd)
    record_times(f1,dd,cohort,tag,"SE8_time","SE8_z",c(6,12,18,24))
  }
}
write_rows <- function(x,name) {
  y <- do.call(rbind,x); write.csv(y,file.path(out,name),row.names=FALSE); y
}
Q <- write_rows(qc,"01_Time_Varying_Cohort_QC.csv")
M <- write_rows(models,"02_Time_Varying_Model_Fit.csv")
B <- write_rows(coefs,"03_Time_Varying_Coefficients.csv")
L <- write_rows(comparisons,"04_Time_Varying_LRT.csv")
H <- write_rows(time_hr,"05_Time_Specific_HR.csv")
P <- write_rows(ph_rows,"06_Static_PH_Check.csv")
writeLines(capture.output(sessionInfo()),file.path(out,"07_SessionInfo.txt"))
cat("\n===== COHORT QC =====\n"); print(Q,row.names=FALSE)
cat("\n===== TCGA PRIMARY CLINICAL LRT =====\n")
print(subset(L,Cohort=="Common_clinical" & Analysis=="C_recomputed_TPM"),row.names=FALSE)
cat("\n===== TCGA PRIMARY SE8 TIME-SPECIFIC HR =====\n")
print(subset(H,Cohort=="Common_clinical" & Analysis=="C_recomputed_TPM" &
               Model=="M3_both_time" & Term=="SE8_z"),row.names=FALSE)
cat("\n===== CGCI TIME-VARYING COMPARISONS =====\n")
print(subset(L,grepl("^CGCI",Cohort)),row.names=FALSE)
cat("\n===== CGCI HIV-ADJUSTED SE8 TIME-SPECIFIC HR =====\n")
print(subset(H,Analysis=="Matched_clinical_HIV"),row.names=FALSE)
cat("\n===== 13C COMPLETED =====\n",out,"\n")
