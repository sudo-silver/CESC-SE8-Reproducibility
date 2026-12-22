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

# Main and supplementary figures for the cervical cancer study.
# Publication-size figure and supplementary material generation.
# Output sizes are working targets; retain prior exports.
# No changed analytic populations, coefficients, tests or underlying tables.
# Read the audited freeze and analysis files; never re-fit Cox models or overwrite
# old analyses. KM estimates are reproduced descriptively from the verified OS cohorts.
# Outputs: Figure 1-4 (PDF, TIFF 600 dpi, PNG preview), figure captions, QC, input MD5.
# Run with source() in RStudio. Edit ONLY the path settings if your folders differ.

project_dir <- Sys.getenv("CESC_PROJECT_ROOT", unset = "")
root <- file.path(project_dir, "R1_Revision")
results <- file.path(root, "04_Results")
freeze_name <- Sys.getenv("CESC_FREEZE_NAME", unset="R1_Evidence_20261221_135906")
stopifnot(grepl("^R1_Evidence_[0-9]{8}_[0-9]{6}$", freeze_name))
freeze <- file.path(root, "05_Freeze", freeze_name)
# Optional: if the freeze is elsewhere, set freeze to the folder containing Evidence/.
stopifnot(dir.exists(root), dir.exists(results))
if (!dir.exists(file.path(freeze, "Evidence"))) {
  cat("Available evidence folders:\n")
  print(list.dirs(file.path(root, "05_Freeze"), recursive = FALSE))
  stop("Set 'freeze' to the exact audited R1_Evidence folder. Do not mix different freezes.")
}
out_parent <- file.path(root, "Manuscript_Outputs", "03_Figures", "20A_Main_Figures_Publication")
out <- file.path(out_parent, format(Sys.time(), "%Y%m%d_%H%M%S"))
if (dir.exists(out)) stop("Output directory already exists; retry in a new second.")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out)) stop("Cannot create figure output folder.")

pkgs <- c("ggplot2", "patchwork", "survival")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing packages first: install.packages(c(",
                          paste(sprintf('"%s"', missing), collapse = ", "), "))")
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(survival)
})
options(stringsAsFactors = FALSE)
read_csv <- function(path) {
  if (!file.exists(path)) stop("Required file is missing: ", path)
  read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
           na.strings = c("", "NA"))
}
manifest <- read_csv(file.path(freeze, "02_Freeze_MD5_Manifest.csv"))
stopifnot(all(c("Relative_copy", "Copy_MD5", "Source_MD5") %in% names(manifest)))
inputs <- list()
qc <- list()
add_qc <- function(check, pass, detail = "") {
  qc[[length(qc) + 1L]] <<- data.frame(Check = check, Pass = isTRUE(pass), Detail = detail)
  write.csv(do.call(rbind, qc), file.path(out, "20A_Figure_QC.csv"), row.names = FALSE)
  if (!isTRUE(pass)) stop("QC FAILED: ", check, " / ", detail,
                         "\nSee ", file.path(out, "20A_Figure_QC.csv"))
}
read_record <- function(path, role, expected_md5 = NULL) {
  if (!file.exists(path)) stop("Required file is missing: ", path)
  actual <- unname(tools::md5sum(path))
  if (!is.null(expected_md5))
    add_qc(paste0("Frozen MD5: ", role), identical(tolower(actual), tolower(expected_md5)))
  inputs[[length(inputs) + 1L]] <<- data.frame(Role = role, Path = normalizePath(path, winslash = "/"),
                                        MD5 = actual)
  read_csv(path)
}
frozen <- function(group, name) {
  rel <- paste("Evidence", group, name, sep = "/")
  i <- which(chartr(intToUtf8(92), "/", manifest$Relative_copy) == rel)
  if (length(i) != 1L) stop("Exactly one frozen manifest entry required: ", rel)
  add_qc(paste0("Source/copy MD5 recorded: ", name),
         identical(tolower(manifest$Source_MD5[i]), tolower(manifest$Copy_MD5[i])))
  read_record(file.path(freeze, rel), paste(group, name, sep = "/"), manifest$Copy_MD5[i])
}
need <- function(d, cols, title) {
  miss <- setdiff(cols, names(d))
  if (length(miss)) stop(title, ": missing columns: ", paste(miss, collapse = ", "))
  invisible(d)
}
one <- function(d, title) {
  if (nrow(d) != 1L) stop(title, ": expected exactly one row, got ", nrow(d))
  d
}
by_order <- function(d, key, wanted, title) {
  if (nrow(d) != length(wanted) || anyDuplicated(d[[key]]) ||
      !setequal(as.character(d[[key]]), wanted))
    stop(title, ": expected rows ", paste(wanted, collapse = ", "))
  d[match(wanted, as.character(d[[key]])), , drop = FALSE]
}
near <- function(x, y, tol = 1e-7) {
  length(x) == length(y) && all(is.finite(x)) && all(is.finite(y)) &&
    all(abs(x-y) <= tol * pmax(1, abs(x), abs(y)))
}
ses <- paste0("SE", 1:9)
components <- c("NonSE", ses)
num <- function(x) formatC(x, digits = 3, format = "g", flag = "")
pstr <- function(x) ifelse(is.na(x), "", sprintf("%.3g", x))
hrstr <- function(x, lo, hi) sprintf("%.2f (%.2f–%.2f)", x, lo, hi)
check_hr <- function(d, title) {
  need(d, c("HR", "CI_lower", "CI_upper", "N", "Events", "P"), title)
  add_qc(title, all(is.finite(d$HR) & is.finite(d$CI_lower) & is.finite(d$CI_upper) &
                      d$CI_lower > 0 & d$CI_lower <= d$HR & d$HR <= d$CI_upper &
                      d$Events <= d$N & d$P >= 0 & d$P <= 1))
}

# ==== Input data (precise filenames cross-checked against 18A and 19A) ====
flow <- frozen("Selection_Bias", "01_Cohort_Flow.csv")
uniform <- frozen("Uniform_deconvolution", "Uniform_SE_Deconvolution_Summary.csv")
dist_tc <- frozen("Uniform_deconvolution", "TCGA_CESC_SE_Distribution_Summary.csv")
dist_cg <- frozen("Uniform_deconvolution", "CGCI_SE_Distribution_Summary.csv")
agree <- frozen("Paired_SE", "02_SE_Agreement_Statistics.csv")
paired_cox <- frozen("Paired_SE", "04_Paired_SE_Cox_Results.csv")
pair <- read_record(file.path(results, "10_SE_Deconvolution_Agreement",
                              "01_Paired_SE_Abundance.csv"), "10 paired abundance")
tc <- read_record(file.path(results, "10_SE_Deconvolution_Agreement",
                            "03_Paired_TCGA_Survival_Cohort.csv"), "10 TCGA OS cohort")
cg <- read_record(file.path(results, "11_CGCI_Survival",
                            "03_CGCI_Validated_OS_Cohort.csv"), "11 CGCI audited OS cohort")
cg_all <- frozen("CGCI_Survival", "04_CGCI_Nine_SE_Univariate_Cox.csv")
cg_nested <- frozen("CGCI_Survival", "06_CGCI_Nested_Cox_Models.csv")
cg_sq <- frozen("CGCI_Survival", "07_CGCI_Squamous_Sensitivity.csv")
cg_legacy <- frozen("CGCI_Survival", "08_CGCI_Legacy_OS_Sensitivity.csv")
cg_summary <- frozen("CGCI_Survival", "09_CGCI_Cohort_Summary.csv")
immcor <- frozen("Immune_Correlations", "02_Immune_Correlation_Matrix.csv")
immcox <- frozen("Immune_Cox", "02_Immune_Cox_Results.csv")
immfit <- frozen("Immune_Cox", "03_Immune_Nested_Model_Comparison.csv")
histom <- frozen("Immune_Cox", "05_Histology_Immune_Adjusted_Models.csv")
comp <- frozen("Compositional", "04_SE8_Cox_ALR_CLR.csv")
endpoint <- frozen("PFI_DSS", "08_SE8_Endpoint_Cox_Summary.csv")
cuts <- frozen("Tertile_RCS", "01_Tertile_Cutpoints_and_RCS_Knots.csv")
km_group <- frozen("Tertile_RCS", "02_Tertile_Group_QC.csv")
km_risk <- frozen("Tertile_RCS", "08_KM_At_Risk_and_Logrank.csv")
rcs <- frozen("Tertile_RCS", "06_RCS_Curve_Data.csv")
rcs_test <- frozen("Tertile_RCS", "05_RCS_Overall_and_Nonlinear_Tests.csv")
a19 <- file.path(results, "19A_All_Nine_Association_FDR")
groups19 <- read_record(file.path(a19, "01_Group_Count_QC.csv"), "19A group-count QC")
assoc <- read_record(file.path(a19, "02_All_Nine_Association_FDR.csv"), "19A global associations")
qc19 <- read_record(file.path(a19, "03_Focused_Reproduction_QC.csv"), "19A reproduction QC")
write.csv(do.call(rbind, inputs), file.path(out, "20A_Input_MD5.csv"), row.names = FALSE)

# ==== Key cohort and estimate QC; stop rather than silently change data ====
need(pair, c("patient_id", paste0(components, "_original"), paste0(components, "_recomputed")), "Paired data")
need(tc, c("patient_id", "SE8_recomputed", "OS_months", "OS_event"), "TCGA OS")
need(cg, c("patient_id", "SE8", "OS_days", "OS_event"), "CGCI OS")
unique_ids <- function(d) !anyNA(d$patient_id) && !anyDuplicated(d$patient_id)
valid_os <- function(time, event) all(is.finite(time) & time > 0 & !is.na(event) & event %in% 0:1)
add_qc("TCGA paired 304", nrow(pair) == 304 && unique_ids(pair))
add_qc("TCGA OS 291 / 72", nrow(tc) == 291 && unique_ids(tc) &&
         valid_os(tc$OS_months, tc$OS_event) && sum(tc$OS_event) == 72)
add_qc("CGCI OS 112 / 71", nrow(cg) == 112 && unique_ids(cg) &&
         valid_os(cg$OS_days, cg$OS_event) && sum(cg$OS_event) == 71)
ii <- match(tc$patient_id, pair$patient_id)
add_qc("Paired and survival SE8 identical on shared patients",
       !anyNA(ii) && near(tc$SE8_recomputed, pair$SE8_recomputed[ii]))
add_qc("SE8 abundance bounds", all(is.finite(c(pair$SE8_original, pair$SE8_recomputed, tc$SE8_recomputed, cg$SE8))) &&
       all(c(pair$SE8_original, pair$SE8_recomputed, tc$SE8_recomputed, cg$SE8) >= 0 &
           c(pair$SE8_original, pair$SE8_recomputed, tc$SE8_recomputed, cg$SE8) <= 1))
add_qc("19A 36 rows and original P values reproduced",
       nrow(assoc) == 36 && nrow(groups19) == 10 && all(groups19$Match) &&
         all(groups19$Expected == groups19$Observed) && nrow(qc19) == 12 &&
         all(qc19$P_reproduced_with_rounding_tolerance))
exposures <- c("histology_group","molecular_subtype","hpv_group","hpv_integration")
for (e in exposures) {
  a <- assoc[assoc$Exposure == e, , drop = FALSE]
  add_qc(paste("19A BH", e), nrow(a) == 9 && setequal(a$SE, ses) &&
         near(p.adjust(a$P, method = "BH"), a$BH_all_nine))
}
a8 <- one(agree[agree$SE == "SE8", , drop = FALSE], "SE8 agreement")
delta <- pair$SE8_recomputed - pair$SE8_original
add_qc("SE8 agreement matches freeze", near(c(cor(pair$SE8_original, pair$SE8_recomputed, method = "spearman"),
       cor(pair$SE8_original, pair$SE8_recomputed), mean(delta), mean(delta)-1.96*sd(delta),
       mean(delta)+1.96*sd(delta)), unlist(a8[1,c("Spearman_rho","Pearson_r","Mean_difference","Lower_LoA","Upper_LoA")])))


# ==== Common publication styling ====
ink <- "#181818"
teal <- "#006A70"
blue <- "#315C96"
warm <- "#B74727"
grey <- "#3F454B"
pale <- "#EAF3F3"
font_family <- "sans"
base_theme <- theme_classic(base_size = 9, base_family = font_family) +
  theme(text = element_text(colour = ink),
        plot.title = element_text(face = "bold", color = ink, size = 11.5,
                                  margin = margin(b = 3)),
        plot.subtitle = element_blank(),
        plot.title.position = "plot",
        axis.title = element_text(color = ink, size = 8.6),
        axis.text = element_text(color = ink, size = 8.0),
        axis.line = element_line(linewidth=.45, colour=ink),
        axis.ticks=element_line(linewidth=.42, colour=ink),
        axis.ticks.length=grid::unit(1.15,"mm"),
        legend.text = element_text(size = 8.0, colour=ink),
        legend.title = element_blank(),
        legend.key.width=grid::unit(5,"mm"),
        legend.key.height=grid::unit(3,"mm"),
        legend.spacing.x=grid::unit(1.2,"mm"),
        legend.margin=margin(0,0,0,0),
        legend.box.margin=margin(0,0,0,0),
        plot.margin = margin(5, 8, 4, 6),
        legend.position = "bottom")
# Panel letters are the only headings. Descriptive text is in the figure legends.
panel_letter <- function(title) {
  if (grepl("^[A-E] +", title)) tolower(substr(title, 1, 1)) else NULL
}
panel <- function(p, title, subtitle = NULL) {
  p + labs(title = panel_letter(title), subtitle = NULL) + base_theme
}
pct <- function(x) paste0(trimws(format(round(100*x, 2), trim=TRUE, scientific=FALSE)), "%")
# Each forest panel has four explicitly separated columns on a 0..1 canvas:
# row names, effect coordinates, estimates and probability values. Same log-HR limits for frozen
# figures; every CI must fit. Axis break labels show actual HR, not canvas values.
forest <- function(d, title, subtitle, ref = 1, kind = "HR", show_q = FALSE) {
  val <- if (kind == "HR") d$HR else d$Beta
  lo <- d$CI_lower; hi <- d$CI_upper
  if (kind == "HR") {
    check_hr(d, title)
    tr <- log2
    ticks <- c(.4,.6,1,1.5)
    liml <- log2(.32); limr <- log2(1.8)
    if(any(lo<.32 | hi>1.8)) stop("Frozen HR CI outside shared axis: ",title)
    lab <- hrstr(val, lo, hi)
    axis_lab <- "HR per SD (log scale)"
  } else {
    add_qc(paste(title, "finite coefficients"), all(is.finite(c(val,lo,hi))) &&
             all(lo <= val & val <= hi))
    tr <- identity
    ticks <- c(0,.5,1)
    liml <- min(-.24, min(lo)-.03); limr <- max(1.03,max(hi)+.03)
    lab <- sprintf("%.2f (%.2f–%.2f)", val, lo, hi)
    axis_lab <- "Logit-SE8 coefficient"
  }

  n <- nrow(d)
  probability <- if (show_q) pstr(d$FDR) else pstr(d$P)
  # Independent label, effect, estimate and probability columns.
  # The log-HR range and actual numerical estimates are unchanged.
  label_width <- max(nchar(unlist(strsplit(d$Label, "\n", fixed = TRUE))))
  left <- if (all(d$Label %in% ses)) .14 else if (label_width <= 8) .21 else .285
  # Reserve at least 44% of the panel width for two independent result columns.
  # The previous PDF review found text overlap in narrow, aligned forest panels.
  right <- .525
  text_x <- .555
  prob_x <- .995
  fx <- function(x) left+(right-left)*(tr(x)-liml)/(limr-liml)
  fd <- data.frame(y = rev(seq_len(n)), Label = d$Label,
                   x = fx(val), xmin = fx(lo), xmax = fx(hi),
                   estimate = lab, probability = probability,
                   Focus = d$Focus, color = ifelse(d$Focus, teal, grey),
                   face = ifelse(d$Focus, "bold", "plain"))
  tick_x <- fx(ticks)
  ggplot(fd, aes(y = y)) +
    annotate("segment", x=fx(ref), xend=fx(ref), y=.5, yend=n+.54,
             linewidth=.45,linetype="dashed",colour="#777777")+
    geom_segment(aes(x = xmin, xend = xmax, yend = y, color = color), linewidth = .82) +
    geom_point(aes(x = x, color = color), size = 2.15) +
    geom_text(aes(x=.006,label=Label,fontface=face),hjust=0,size=2.72,
              colour=ink,family=font_family,lineheight=.96) +
    geom_text(aes(x=text_x,label=estimate),hjust=0,size=if (kind == "HR") 2.65 else 2.50,
              colour=ink,family=font_family) +
    geom_text(aes(x=prob_x,label=probability),hjust=1,size=2.58,
              colour=ink,family=font_family) +
    annotate("text", x=text_x, y=n+.81,
             label=if (kind == "HR") "HR (95% CI)" else "Beta (95% CI)",
             hjust=0,fontface="bold",color=ink,size=2.68,family=font_family) +
    annotate("text", x=prob_x, y=n+.81,label=if (show_q) "q" else "P",
             hjust=1,fontface="bold.italic",color=ink,size=2.68,family=font_family) +
    scale_color_identity() +
    scale_y_continuous(limits=c(.45,n+1.12),expand=c(0,0),breaks=NULL) +
    scale_x_continuous(breaks=tick_x,labels=ticks,limits=c(0,1),expand=c(0,0))+
    coord_cartesian(clip="off")+
    labs(title=panel_letter(title),x=axis_lab,y=NULL)+base_theme+
    theme(axis.line.y=element_blank(),axis.ticks.y=element_blank(),
          axis.line.x=element_blank(),
          axis.text.x=element_text(size=7.6),
          axis.title.x=element_text(hjust=(left+right)/2,size=8.3))
}
select_models <- function(d, key, order, title) by_order(d, key, order, title)
km_colors <- c(Low = warm, Intermediate = blue, High = teal)
km_types <- c(Low="longdash",Intermediate="dotted",High="solid")

# KM helper: recalculate only the descriptive KM and reproduce frozen risk table/logrank.
# Do not re-estimate any Cox coefficient.
make_km <- function(d, dataset, time, abundance, title, expected_n, expected_events) {
  dd <- data.frame(time = time, event = d$OS_event, SE8 = abundance)
  design <- one(cuts[cuts$Dataset == dataset, , drop=FALSE], paste(dataset, "cutpoints"))
  cut_values <- as.numeric(quantile(dd$SE8, c(1/3,2/3), type=7, names=FALSE))
  add_qc(paste(dataset,"tertile thresholds"), near(cut_values, c(design$Tertile_cut1,design$Tertile_cut2)))
  dd$Group <- cut(dd$SE8, c(-Inf, cut_values, Inf), labels=names(km_colors),
                  right=TRUE, include.lowest=TRUE)
  zz <- km_group[km_group$Dataset == dataset & km_group$Cohort == "All_OS", ,drop=FALSE]
  zz <- by_order(zz, "Group", names(km_colors), paste(dataset,"tertile groups"))
  n_by <- as.integer(table(dd$Group))
  ev_by <- as.integer(tapply(dd$event, dd$Group, sum))
  add_qc(paste(dataset,"tertile counts/events"), identical(n_by, as.integer(zz$N)) &&
           identical(ev_by, as.integer(zz$Events)) &&
           sum(n_by)==expected_n && sum(ev_by)==expected_events)
  fit <- survival::survfit(survival::Surv(time,event) ~ Group, data=dd)
  test <- survival::survdiff(survival::Surv(time,event) ~ Group, data=dd)
  p <- pchisq(test$chisq,length(test$n)-1,lower.tail=FALSE)
  risk <- km_risk[km_risk$Dataset == dataset, ,drop=FALSE]
  add_qc(paste(dataset,"risk table and log-rank"),
         nrow(risk) > 0 && near(rep(p,nrow(risk)),risk$Logrank_P) &&
          all(vapply(seq_len(nrow(risk)), function(i)
            sum(dd$Group==risk$Group[i] & dd$time>=risk$Time_months[i])==risk$N_at_risk[i] &&
            sum(dd$Group==risk$Group[i] & dd$event==1 & dd$time<=risk$Time_months[i])==risk$Events_to_time[i], logical(1))))
  groups <- sub("^Group=", "", rep(names(fit$strata), fit$strata))
  st <- data.frame(time=fit$time, surv=fit$surv, censor=fit$n.censor,
                   Group=factor(groups,levels=names(km_colors)))
  s0 <- data.frame(time=0,surv=1,censor=0,Group=factor(names(km_colors),levels=names(km_colors)))
  st <- rbind(s0,st)
  st <- st[order(st$Group, st$time),]
  times <- sort(unique(risk$Time_months)); xmax <- max(times)
  # Curves displayed through the same horizon as the frozen risk table.
  # coord_cartesian retains later observations so the step line is correctly clipped.
  top <- ggplot(st, aes(time,surv,color=Group,linetype=Group,group=Group)) +
    geom_step(linewidth=.82,direction="hv") +
    geom_point(data=st[st$censor>0,],shape=3,size=.95,stroke=.45,show.legend=FALSE) +
    scale_color_manual(values=km_colors,drop=FALSE) +
    scale_linetype_manual(values=km_types,drop=FALSE) +
    scale_x_continuous(breaks=times,expand=c(0,0)) +
    scale_y_continuous(breaks=seq(0,1,0.25), labels=pct, expand=c(0,0)) +
    coord_cartesian(xlim=c(0,xmax),ylim=c(0,1.03),clip="on") +

    labs(title=panel_letter(title),y="Overall survival",x=NULL) +
    base_theme + theme(legend.position="top",legend.justification="left",
        axis.text.x=element_blank(),axis.ticks.x=element_blank(),
        plot.margin=margin(5,10,5,6),legend.key.width=grid::unit(6,"mm"),
        legend.text=element_text(size=7.7,colour=ink)) +
    guides(color=guide_legend(nrow=1),linetype=guide_legend(nrow=1))
  risk$Group <- factor(risk$Group, levels=rev(names(km_colors)))
  bottom <- ggplot(risk,aes(Time_months,Group,label=N_at_risk)) +
    geom_text(size=2.78,colour=ink,family=font_family,show.legend=FALSE) +
    scale_x_continuous(breaks=times,expand=c(0,0)) +
    coord_cartesian(xlim=c(0,xmax),clip="off") +
    labs(title="Number at risk",x="Months",y=NULL) +
    base_theme + theme(plot.title=element_text(size=8,face="bold",colour=ink,
                                              margin=margin(b=2)),
     plot.title.position="panel",plot.margin=margin(4,10,4,6),
     axis.ticks.y=element_blank(),axis.line=element_blank(),
     axis.text.y=element_text(size=7.8,hjust=1,margin=margin(r=12)))
  top / bottom + plot_layout(heights=c(2.8,1.35))
}

# ==== Figure 1. Design, harmonized quantification, agreement, clinical associations ====
get_flow <- function(s) one(flow[flow$Step==s,,drop=FALSE],s)$N
ut <- one(uniform[uniform$Cohort=="TCGA_CESC",,drop=FALSE],"TCGA uniform")
uc <- one(uniform[uniform$Cohort=="CGCI",,drop=FALSE],"CGCI uniform")
add_qc("Flow counts", get_flow("Original S13 samples")==307 &&
  get_flow("Unique S13 patients")==305 && get_flow("Archived OS included patients")==291 &&
  get_flow("Archived OS excluded patients")==14 && ut$Patients==304 && uc$Patients==118 &&
  cg_summary$N==112 && cg_summary$Deaths==71)
# Two branches use their own starting cohorts; do not imply CGCI 118 is a TCGA subset.
flow_boxes <- data.frame(x=c(1,3,5,1,3,5),y=c(2,2,2,1,1,1),
 label=c("TCGA-CESC\n307 samples\n305 patients",
         "Harmonized TPM\n304 paired patients","Original OS\n291 patients; 72 deaths",
         "CGCI-HTMCP-CC\n118 patients",
         "Harmonized TPM\n118 patients","Audited OS\n112 patients; 71 deaths"),
 fill=c("#F2F2F2",pale,"#F2F2F2","#F2F2F2",pale,"#F2F2F2"))
p1a <- ggplot(flow_boxes,aes(x,y)) +
 geom_segment(data=data.frame(x=c(1.77,3.77,1.77,3.77),xend=c(2.23,4.23,2.23,4.23),y=c(2,2,1,1)),
    aes(x=x,xend=xend,y=y,yend=y),inherit.aes=FALSE,colour=grey,
    arrow=grid::arrow(length=grid::unit(2.1,"mm"),type="closed"),linewidth=0.6) +
 geom_rect(aes(xmin=x-.77,xmax=x+.77,ymin=y-.43,ymax=y+.43,fill=fill),colour=grey,linewidth=.55) +
 geom_text(aes(label=label),size=2.9,color=ink,lineheight=.98,family=font_family) +
 scale_fill_identity()+ coord_cartesian(xlim=c(0.12,5.88),ylim=c(.50,2.50))+

 labs(title="a") +
 theme_void(base_family=font_family)+
 theme(plot.title=element_text(face="bold",size=11.5,color=ink,margin=margin(b=3)),
       plot.title.position="plot",plot.margin=margin(5,8,4,6))
pairmax <- max(pair$SE8_original,pair$SE8_recomputed)
p1b <- panel(ggplot(pair,aes(SE8_original,SE8_recomputed))+
 geom_abline(slope=1,intercept=0,linetype="dashed",colour=grey,linewidth=.55)+
 geom_point(size=1.25,alpha=.77,colour=teal)+
 coord_equal(xlim=c(0,pairmax*1.03),ylim=c(0,pairmax*1.03))+
 scale_x_continuous(labels=pct)+scale_y_continuous(labels=pct)+
 labs(x="Published SE8 abundance",y="TPM-derived SE8 abundance"),
 "B   Original vs re-estimated SE8",
 sprintf("N=%d; Spearman rho=%.3f; Pearson r=%.3f",a8$N,a8$Spearman_rho,a8$Pearson_r))
ba <- data.frame(Mean=(pair$SE8_original+pair$SE8_recomputed)/2,Difference=delta)
p1c <- panel(ggplot(ba,aes(Mean,Difference))+
 geom_hline(yintercept=c(a8$Lower_LoA,a8$Upper_LoA),linetype="dashed",color=grey,linewidth=.6)+
 geom_hline(yintercept=a8$Mean_difference,color=warm,linewidth=.75)+
 geom_point(color=teal,alpha=.77,size=1.2)+
 scale_x_continuous(labels=pct)+
 scale_y_continuous(labels=function(x) sprintf("%.1f",100*x))+
 labs(x="Mean of two SE8 estimates",y="Difference (percentage points)"),
 "C   Bland–Altman agreement",
 sprintf("Mean %.2f pp; 95%% limits %.2f to %.2f pp",100*a8$Mean_difference,100*a8$Lower_LoA,100*a8$Upper_LoA))
dist_tc <- by_order(dist_tc,"SE",components,"TCGA distribution")
dist_cg <- by_order(dist_cg,"SE",components,"CGCI distribution")
for (k in seq_along(components))
 add_qc(paste("TCGA mean abundance",components[k]),near(mean(pair[[paste0(components[k],"_recomputed")]]),dist_tc$Mean[k]))
dist <- rbind(data.frame(SE=dist_tc$SE,Mean=dist_tc$Mean,Cohort="TCGA (304)"),
              data.frame(SE=dist_cg$SE,Mean=dist_cg$Mean,Cohort="CGCI (118)"))
dist$SE <- factor(dist$SE, levels=components)
dist$Cohort <- factor(dist$Cohort, levels=c("TCGA (304)", "CGCI (118)"))
p1d <- panel(ggplot(dist,aes(SE,Mean,fill=Cohort))+
 geom_col(position=position_dodge(width=.82),width=.73,colour=ink,linewidth=.2)+
 scale_fill_manual(values=c("TCGA (304)"=teal,"CGCI (118)"="#A66B24"),breaks=c("TCGA (304)","CGCI (118)"))+
 scale_y_continuous(breaks=seq(0,.125,by=.025),labels=pct,expand=expansion(mult=c(0,.09)))+
 labs(x=NULL,y="Mean TPM-derived fraction"),"D   Ecotype abundance",
 "NonSE and SE1–SE9; both TPM cohorts")+
 theme(axis.text.x=element_text(angle=35,hjust=1,size=8))
exlab <- c(histology_group="Histology",molecular_subtype="Subtype",
            hpv_group="HPV group",hpv_integration="HPV integration")
assoc$ExposurePlot <- factor(unname(exlab[assoc$Exposure]),levels=unname(exlab))
assoc$SEPlot <- factor(assoc$SE,levels=rev(ses))
assoc$Strong <- assoc$BH_all_nine < 0.05
assoc$Label <- ifelse(assoc$Strong,paste0(formatC(assoc$BH_all_nine,digits=2,format="g"),"*"),
                       formatC(assoc$BH_all_nine,digits=2,format="g"))
p1e <- panel(ggplot(assoc,aes(ExposurePlot,SEPlot,fill=Strong))+
 geom_tile(color="white",linewidth=.6)+
 geom_text(aes(label=Label,color=Strong),size=2.75,family=font_family)+
 scale_fill_manual(values=c("TRUE"="#006A70","FALSE"="#F0F0F0"),guide="none")+
 scale_color_manual(values=c("TRUE"="white","FALSE"=ink),guide="none")+
 labs(x=NULL,y=NULL),"E   Clinical associations",
 "Published TCGA SEs; BH across nine per variable\n* q < 0.05")+
 theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.x=element_text(size=7.7,angle=18,hjust=1))
fig1 <- p1a + p1b + p1c + p1d + p1e + plot_layout(design="AA\nBC\nDE",heights=c(1.0,1.62,1.80))

# Assemble independent full-panel grobs to preserve equal physical panel widths.
# This leaves internal KM/risk-table alignment intact and prevents neighboring
# axes from narrowing any forest panel.
full_panel <- function(p) {
  patchwork::wrap_elements(full=p,clip=FALSE) +
    theme(plot.margin=margin(0,0,0,0))
}
two_by_two <- function(a,b,c,d,heights) {
  patchwork::wrap_plots(list(full_panel(a),full_panel(b),
                            full_panel(c),full_panel(d)),
                       ncol=2,byrow=TRUE,widths=c(1,1),heights=heights)
}

# ==== Figure 2. TCGA prognosis and robustness ====
tc9 <- by_order(paired_cox[paired_cox$Source=="recomputed",,drop=FALSE],"SE",ses,"TCGA nine SE")
add_qc("TCGA nine-SE cohort and FDR",all(tc9$N==291 & tc9$Events==72)&&near(p.adjust(tc9$P,"BH"),tc9$FDR))
tc9$Label <- tc9$SE; tc9$Focus <- tc9$SE=="SE8"
p2a <- forest(tc9,"A   Nine-ecotype OS models","TCGA: N=291, deaths=72; univariable, BH across nine",show_q=TRUE)
p2b <- make_km(tc,"TCGA_recomputed",tc$OS_months,tc$SE8_recomputed,"B   OS by SE8 tertiles",291,72)
ep <- endpoint[endpoint$SE8_version=="SE8_recomputed" & endpoint$Cohort=="Common_CC" &
                endpoint$Model=="Clinical_immune_adjusted" & endpoint$Term=="SE8_z",,drop=FALSE]
ep <- by_order(ep,"Endpoint",c("OS_archive","OS_CDR","PFI_CDR","DSS_CDR"),"TCGA endpoints")
ep$Label <- c("OS (original)","OS (CDR)","PFI","DSS")
ep$Focus <- TRUE
p2c <- forest(ep,"C   Survival endpoints","Clinical + ImmuneScore; nominal p-values")
co <- comp[comp$Dataset=="TCGA_recomputed" & comp$Cohort=="New_only_clinical" &
            comp$Model=="Clinical_Immune" & comp$Component=="SE8" &
            (comp$Method=="Raw" | (!is.na(comp$Epsilon) & abs(comp$Epsilon-1e-6)<1e-12)),,drop=FALSE]
co <- by_order(co,"Method",c("Raw","ALR","CLR"),"TCGA compositional models")
add_qc("TCGA compositional matched cohort",all(co$N==279 & co$Events==70))
co$Label <- c("Raw fraction","ALR","CLR")
co$Focus <- co$Method=="Raw"
p2d <- forest(co,"D   Compositional sensitivity","N=279; deaths=70; clinical + immune\nLog-ratio floor: 1e-6")
fig2 <- two_by_two(p2a,p2b,p2c,p2d,heights=c(1.35,.90))

# ==== Figure 3. Immune overlap and incremental apparent fit ====
immune_keys <- c("SE8_recomputed","ImmuneScore_TPM","CD8_GZMB","log2_CYT")
immune_names <- c("SE8","ImmuneScore","CD8A/GZMB","CYT")
stopifnot(all(immune_keys %in% names(immcor)),all(immune_keys %in% immcor[[1]]))
cm <- as.matrix(immcor[match(immune_keys,immcor[[1]]),immune_keys,drop=FALSE])
storage.mode(cm) <- "double"
add_qc("Immune correlation matrix", near(as.numeric(cm),as.numeric(t(cm))) &&
       all(abs(cm)<=1+1e-10) && near(diag(cm),rep(1,4)))
cmdata <- expand.grid(Row=immune_names,Col=immune_names)
cmdata$rho <- as.vector(cm)
cmdata$Row <- factor(cmdata$Row,levels=rev(immune_names))
cmdata$Col <- factor(cmdata$Col,levels=immune_names)
p3a <- panel(ggplot(cmdata,aes(Col,Row,fill=rho))+
 geom_tile(color="white",linewidth=.5)+
 geom_text(aes(label=sprintf("%.2f",rho),colour=abs(rho)>=.78),size=3.1,family=font_family)+
 scale_colour_manual(values=c("TRUE"="white","FALSE"=ink),guide="none")+
 scale_fill_gradient2(low="#A43E26",mid="#F8F8F8",high="#00565C",midpoint=0,
   limits=c(-1,1),name="Spearman rho",breaks=c(-1,-.5,0,.5,1),
   guide=guide_colourbar(barwidth=grid::unit(32,"mm"),barheight=grid::unit(3,"mm")))+
 labs(x=NULL,y=NULL),"A   Immune correlations","Spearman rho; TPM-derived estimates")+
 theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.x=element_text(angle=25,hjust=1),
       legend.title=element_text(size=7.8,colour=ink))
ia <- c("C_recomputed_TPM","D_recomputed_CD8_GZMB","E_recomputed_CYT")
joint <- immcox[immcox$Analysis %in% ia & immcox$Cohort=="New_only_clinical" &
                    immcox$Model=="Joint" & immcox$Term=="SE8_z",,drop=FALSE]
joint <- by_order(joint,"Analysis",ia,"TCGA joint immune models")
base <- one(immcox[immcox$Analysis==ia[1] & immcox$Cohort=="New_only_clinical" &
                   immcox$Model=="SE8" & immcox$Term=="SE8_z",,drop=FALSE],"Clinical SE8 model")
im <- rbind(base,joint)
add_qc("Immune models matched 279 / 70",all(im$N==279 & im$Events==70))
im$Label <- c("Clinical only","+ ImmuneScore","+ CD8A/GZMB","+ CYT"); im$Focus <- im$Label=="+ ImmuneScore"
p3b <- forest(im,"B   Immune-adjusted OS","N=279; deaths=70; age, stage, histology")
nf <- immfit[immfit$Analysis %in% ia & immfit$Cohort=="New_only_clinical" &
                immfit$Comparison=="Add_SE8_to_Immune",,drop=FALSE]
nf <- by_order(nf,"Analysis",ia,"Incremental fit")
add_qc("Nested immune models matched 279 / 70",all(nf$N==279 & nf$Events==70) &&
       near(nf$AIC_reduced-nf$AIC_full,nf$Delta_AIC) && near(nf$C_full-nf$C_reduced,nf$Delta_C))
nf$Signature <- factor(c("ImmuneScore","CD8A/GZMB","CYT"),levels=rev(c("ImmuneScore","CD8A/GZMB","CYT")))
nf$Note <- sprintf("%+.3f",nf$Delta_C)
nd <- rbind(data.frame(Signature=nf$Signature,Model="Clinical + immune",C=nf$C_reduced),
            data.frame(Signature=nf$Signature,Model="+ SE8",C=nf$C_full))
nd$Model <- factor(nd$Model,levels=c("Clinical + immune","+ SE8"))
nf$Row <- as.integer(nf$Signature)
nd$Row <- as.integer(nd$Signature)
# Separate reserved text area to avoid crowding when printed at 180 mm.
cf <- function(x) .30+(.72-.30)*(x-.60)/(.72-.60)
p3c <- panel(ggplot(nf,aes(y=Row))+
 geom_text(aes(x=.006,label=as.character(Signature)),hjust=0,color=ink,size=2.78,family=font_family)+
 geom_segment(aes(x=cf(C_reduced),xend=cf(C_full),yend=Row),color="#707070",linewidth=.8)+
 geom_point(data=nd,aes(x=cf(C),color=Model,shape=Model),size=2.5)+
 geom_text(aes(x=.975,label=Note),size=2.75,color=ink,hjust=1,family=font_family)+
 scale_color_manual(values=c("Clinical + immune"=grey,"+ SE8"=teal))+
 scale_shape_manual(values=c("Clinical + immune"=17,"+ SE8"=16))+
 scale_x_continuous(breaks=cf(c(.60,.65,.70)),labels=c("0.60","0.65","0.70"),limits=c(0,1),expand=c(0,0))+
 scale_y_continuous(limits=c(.45,4.0),breaks=NULL,expand=c(0,0))+
 annotate("text",x=.975,y=3.65,label="Change in C",hjust=1,size=2.68,fontface="bold",family=font_family,colour=ink)+
 labs(x="Apparent C-index",y=NULL),"C   Incremental fit after adding SE8",
 "Matched within-cohort models; not external prediction")+
 theme(axis.line.y=element_blank(),axis.ticks.y=element_blank(),axis.text.y=element_blank(),
       axis.line.x=element_blank(),axis.title.x=element_text(hjust=.47))
hm <- histom[histom$Analysis %in% c("A_original","C_recomputed_TPM") &
            abs(histom$Epsilon-1e-6)<1e-12 & histom$Term=="histologySquamous",,drop=FALSE]
hm2 <- histom[histom$Analysis=="C_recomputed_TPM" & abs(histom$Epsilon-1e-4)<1e-12 &
              histom$Term=="histologySquamous",,drop=FALSE]
hh <- rbind(hm,hm2)
hh$Key <- paste(hh$Analysis,ifelse(abs(hh$Epsilon-1e-6)<1e-12,"small","large"),hh$Model,sep="/")
hh <- by_order(hh,"Key",c("A_original/small/Before","A_original/small/After",
  "C_recomputed_TPM/small/Before","C_recomputed_TPM/small/After",
  "C_recomputed_TPM/large/Before","C_recomputed_TPM/large/After"),"Histology immune attenuation")
hh$Label <- c("Published\nclinical","Published\n+ immune","TPM 1e-6\nclinical",
 "TPM 1e-6\n+ immune","TPM 1e-4\nclinical","TPM 1e-4\n+ immune")
hh$Focus <- hh$Model=="After"
add_qc("Histology matched N=278",all(hh$N==278))
p3d <- forest(hh,"D   Histology and immune adjustment",
 "Logit-SE8: squamous vs glandular\nAge + stage; N=278",ref=0,kind="Beta")
fig3 <- two_by_two(p3a,p3b,p3c,p3d,heights=c(1,1.2))

# ==== Figure 4. CGCI external evaluation (include inconclusive adjusted estimate) ====
c9 <- by_order(cg_all,"SE",ses,"CGCI nine SE")
add_qc("CGCI nine-SE cohort and FDR",all(c9$N==112 & c9$Events==71)&&near(p.adjust(c9$P,"BH"),c9$FDR))
c9$Label <- c9$SE; c9$Focus <- c9$SE=="SE8"
p4a <- forest(c9,"A   Nine-ecotype OS models","CGCI: N=112, deaths=71; univariable, BH across nine",show_q=TRUE)
cn <- by_order(cg_nested,"Model",c("Unadjusted","Clinical_adjusted","Clinical_HIV_adjusted"),"CGCI nested")
add_qc("CGCI nested matched N=109 / 69",all(cn$N==109 & cn$Events==69) &&
       near(cn$Attenuation_pct,100*(1-cn$Beta/cn$Beta[1])))
cn$Label <- c("Unadjusted","+ Clinical","+ Clinical + HIV");cn$Focus <- c(FALSE,FALSE,TRUE)
p4b <- forest(cn,"B   SE8: clinical and HIV adjustment",
 sprintf("N=109; deaths=69; log-HR attenuation %.1f%%",cn$Attenuation_pct[3]))
p4c <- make_km(cg,"CGCI_recomputed",cg$OS_days/(365.25/12),cg$SE8,"C   OS by CGCI-specific SE8 tertiles",112,71)
s8 <- one(c9[c9$SE=="SE8",,drop=FALSE],"CGCI primary SE8")
# Use shared columns in the three audited estimates; populations differ.
common <- c("N","Events","HR","CI_lower","CI_upper","P")
cs <- rbind(s8[,common],cg_sq[,common],cg_legacy[,common])
cs$Label <- c("Primary OS","Squamous only","Alternative OS")
cs$Focus <- c(TRUE,FALSE,FALSE)
p4d <- forest(cs,"D   Unadjusted sensitivity","Different samples; nominal p-values")
fig4 <- two_by_two(p4a,p4b,p4c,p4d,heights=c(1.13,1.05))

# Supplementary RCS: use stored prediction grid, no refit.
rc <- rcs[rcs$Dataset=="TCGA_recomputed" & rcs$Cohort=="New_only_clinical" &
          rcs$Adjustment=="Clinical_Immune_time",,drop=FALSE]
rt <- one(rcs_test[rcs_test$Dataset=="TCGA_recomputed" &
    rcs_test$Cohort=="New_only_clinical" & rcs_test$Adjustment=="Clinical_Immune_time",,drop=FALSE],"RCS test")
add_qc("RCS prediction grid",nrow(rc)>10 && all(is.finite(rc$HR)&rc$CI_lower>0&rc$CI_upper>=rc$HR&rc$CI_lower<=rc$HR))
rc <- rc[order(rc$SE8),]
ps <- panel(ggplot(rc,aes(SE8_pct,HR))+
 geom_ribbon(aes(ymin=CI_lower,ymax=CI_upper),fill="#C6E4E3",alpha=1)+
 geom_hline(yintercept=1,linetype="dashed",colour=grey,linewidth=.5)+geom_line(colour=teal,linewidth=.95)+
 geom_vline(xintercept=100*rt$Reference,linetype="dotted",colour=grey,linewidth=.5)+
 scale_y_log10()+labs(x="Re-estimated SE8 abundance (%)",y="Hazard ratio (95% CI)"),
 "Restricted cubic spline: TCGA OS",
 sprintf("Clinical + time-varying immune; N=%d, deaths=%d\nOverall p=%.3g; nonlinear p=%.3g; reference %.2f%%",rt$N,rt$Events,rt$Overall_P,rt$Nonlinear_P,100*rt$Reference))

# ==== Export: PDF vector, LZW TIFF 600 dpi, and PNG for easy review ====
save_three <- function(plot, name, width, height) {
  # Native PDF (vector for geometry/text); PNG is only a review copy.
  if (capabilities("cairo")) {
    ggsave(file.path(out,paste0(name,".pdf")),plot=plot,device=grDevices::cairo_pdf,
           width=width,height=height,units="in",bg="white",family=font_family,limitsize=FALSE)
  } else {
    ggsave(file.path(out,paste0(name,".pdf")),plot=plot,device=grDevices::pdf,
           width=width,height=height,units="in",bg="white",useDingbats=FALSE,limitsize=FALSE)
  }
  ggsave(file.path(out,paste0(name,".tiff")),plot=plot,device="tiff",
         width=width,height=height,units="in",dpi=600,compression="lzw",bg="white",limitsize=FALSE)
  ggsave(file.path(out,paste0(name,".png")),plot=plot,device="png",
         width=width,height=height,units="in",dpi=300,bg="white",limitsize=FALSE)
  cat("EXPORTED:",name,"\n")
}
save_three(fig1,"Figure_1_Design_Agreement_Clinical",180/25.4,186/25.4)
save_three(fig2,"Figure_2_TCGA_Prognosis",180/25.4,154/25.4)
save_three(fig3,"Figure_3_Immune_Adjustment",180/25.4,153/25.4)
save_three(fig4,"Figure_4_CGCI_External_Evaluation",180/25.4,164/25.4)
save_three(ps,"Supplementary_RCS_TCGA_OS",140/25.4,100/25.4)


km_p_caption <- function(dataset) {
  x <- unique(km_risk$Logrank_P[km_risk$Dataset == dataset])
  stopifnot(length(x) >= 1L, all(is.finite(x)), near(x,rep(x[1],length(x))))
  pstr(x[1])
}
endpoint_counts <- paste(sprintf("%s: %d patients, %d events",
                          ep$Label, ep$N, ep$Events),collapse="; ")
sensitivity_counts <- paste(sprintf("%s: %d patients, %d deaths",
                             cs$Label, cs$N, cs$Events),collapse="; ")
incremental_details <- paste(sprintf("%s: change in C %+.3f, likelihood-ratio P=%s, AIC decrease %.2f",
                           as.character(nf$Signature), nf$Delta_C,
                           pstr(nf$LRT_P), nf$Delta_AIC),collapse="; ")
captions <- c(
"Figure legends.",
"",
paste0("Figure 1. Cohort design, harmonized ecotype quantification and clinical associations. a, Bulk RNA-seq study design with the same fixed pretrained SpatialEcoTyper model in both cohorts. In TCGA, the original S13 table contained 307 samples from 305 patients; the paired comparison included 304 patients, and original clinical OS included 291 patients (72 deaths). The CGCI discovery cohort included 118 patients, of whom 112 had audited OS (71 deaths). b, Published versus re-estimated TCGA SE8 (n=304); dashed line indicates equality. ",
       sprintf("Spearman rho=%.3f; Pearson r=%.3f. ",a8$Spearman_rho,a8$Pearson_r),
       "c, Bland–Altman plot in percentage points; dashed lines indicate mean difference ±1.96 SD and the solid line the mean difference. ",
       sprintf("Mean difference %.2f percentage points; limits of agreement %.2f to %.2f percentage points. ",100*a8$Mean_difference,100*a8$Lower_LoA,100*a8$Upper_LoA),
       "d, Mean relative abundance of all ten components in the two harmonized cohorts (TCGA, n=304; CGCI, n=118). e, Global tests using published TCGA SEs: histology (n=291), molecular subtype (n=176), HPV group (n=167) and HPV integration (n=167). Values are Benjamini–Hochberg (BH) q-values corrected separately across nine ecotypes within each clinical variable. Dark shading and an asterisk denote q<0.05."),
"",
paste0("Figure 2. TCGA survival and sensitivity analyses using harmonized estimates. a, Univariable Cox hazard ratios (HRs) per standard deviation (SD) and BH q-values across nine ecotypes (291 patients, 72 deaths). b, Descriptive Kaplan–Meier overall survival (OS) by cohort-specific SE8 tertiles defined in the full OS cohort (291 patients, 72 deaths). Plus signs denote censoring; low, intermediate and high groups differ by colour and line type. Display through 60 months with numbers at risk; the log-rank test includes full follow-up (P=",km_p_caption("TCGA_recomputed"),"). ",
       "c, SE8 HRs from endpoint-specific clinical- and ImmuneScore-adjusted models using complete cases (",endpoint_counts,"). OS (original) uses the original clinical OS definition; OS (CDR) uses TCGA Clinical Data Resource (CDR) OS. PFI, progression-free interval; DSS, disease-specific survival. P-values are nominal. ",
       "d, Raw fraction, additive log ratio (ALR, NonSE denominator) and centered log ratio (CLR, ten-component reference) estimates in common clinical/immune cases (279 patients, 70 deaths); log-ratio floor 10^-6. P-values are nominal. HR axes are logarithmic. Error bars represent 95% confidence intervals (CIs). Constant-coefficient Cox estimates are summaries; the proportional-hazards test for SE8 in the immune-adjusted original and CDR OS models yielded P=0.029 and P=0.029, respectively. Time-varying sensitivity results are reported separately."),
"",
paste0("Figure 3. Associations with immune measures and adjusted TCGA OS. a, Re-estimated SE8 and immune-signature Spearman correlations; colour scale ranges from -1 to 1. b, SE8 HRs per SD adjusted for age, stage and histology, with addition of one immune signature at a time (279 patients, 70 deaths). c, Apparent concordance with and without SE8 in models containing clinical factors and the specified immune measure (279 patients, 70 deaths). Change in C is full minus reduced concordance. ",incremental_details,". These within-cohort comparisons do not establish external prediction improvement. d, Histology coefficients (squamous versus glandular) from age- and stage-adjusted logit abundance models before and after ImmuneScore adjustment (278 patients); clipping floors of 10^-6 and 10^-4 are indicated for TPM-derived estimates. The HR axis is logarithmic; coefficient axes are linear. Error bars represent 95% CIs."),
"",
paste0("Figure 4. External evaluation in CGCI-HTMCP-CC. a, Univariable HRs per SD and nine-ecotype BH q-values (112 patients, 71 deaths). b, Nested SE8 models on the identical complete-case cohort (109 patients, 69 deaths); ",
       sprintf("log-HR attenuation after clinical and HIV adjustment was %.1f%%. ",cn$Attenuation_pct[3]),
       "The final CI includes 1. c, Descriptive OS by CGCI-specific SE8 tertiles (112 patients, 71 deaths), displayed through 24 months; colours and line types identify the tertiles, and plus signs indicate censoring. The log-rank test uses full follow-up (P=",km_p_caption("CGCI_recomputed"),"). d, Unadjusted sensitivity analyses in different audited populations (",sensitivity_counts,"). Alternative OS uses the previous OS assumption; these comparisons are not adjusted or mutually independent. HR axes are logarithmic. Error bars indicate 95% CIs. In the full unadjusted OS cohort, the SE8 proportional-hazards test P=0.04997 and the time-interaction likelihood-ratio test P=0.087; constant-coefficient results should be interpreted as summaries. The CGCI result does not establish externally validated independent prognostic value."),
"",
"Supplementary figure. Restricted cubic spline for re-estimated TCGA SE8 in the clinical plus time-varying ImmuneScore model. Curve and 95% CI from the validated prediction grid; the dotted line denotes the median reference (9.14%); the curve is displayed from the 5th to the 95th percentiles of the full recomputed TCGA OS cohort. The overall and nonlinear test P-values are 0.00402 and 0.728, respectively. The HR axis is logarithmic."
)
writeLines(enc2utf8(captions),file.path(out,"20A_Figure_Captions.txt"),useBytes=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,"20A_SessionInfo.txt"))
expected <- c("Figure_1_Design_Agreement_Clinical","Figure_2_TCGA_Prognosis","Figure_3_Immune_Adjustment",
              "Figure_4_CGCI_External_Evaluation","Supplementary_RCS_TCGA_OS")
files <- as.vector(outer(expected,c(".pdf",".tiff",".png"),paste0))
fi <- file.info(file.path(out,files))
add_qc("All 15 requested figure outputs exist",all(!is.na(fi$size) & fi$size>0))
write.csv(data.frame(File=files,Bytes=fi$size,MD5=unname(tools::md5sum(file.path(out,files)))),
          file.path(out,"20A_Figure_File_Manifest.csv"),row.names=FALSE)

cat("\n===== MAIN FIGURES COMPLETED =====\n")
cat("Output directory:\n",normalizePath(out,winslash="/"),"\n",sep="")
cat("All recorded QC checks passed:",length(qc),"\n")
print(list.files(out))
