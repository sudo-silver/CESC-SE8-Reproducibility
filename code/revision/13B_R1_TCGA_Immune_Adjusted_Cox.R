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

# R1 revision: TCGA-CESC immune-adjusted Cox models and histology.
# Reads the 13A CSV only. Does NOT overwrite the source data.
# An optional explicit input path can be set below if multiple copies exist.

root <- file.path(Sys.getenv("CESC_PROJECT_ROOT", unset = ""), "R1_Revision")
input_file <- NULL

if (!requireNamespace("survival", quietly = TRUE))
  stop("Install survival first: install.packages('survival')")
library(survival)

if (is.null(input_file)) {
  candidates <- list.files(root,
    pattern = "^03_TCGA_SE8_Immune_Model_Data[.]csv$",
    recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  if (length(candidates) != 1L) {
    print(candidates)
    stop("Expected one input CSV. Set input_file to its exact path at the top.")
  }
  input_file <- candidates[1]
}
stopifnot(file.exists(input_file))
out <- file.path(dirname(input_file), "13B_Cox_Immune_Adjusted")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
cat("Input:", input_file, "\nOutput:", out, "\n")

d <- read.csv(input_file, stringsAsFactors = FALSE, check.names = FALSE)
spec <- data.frame(
  analysis = c("A_original", "B_recomputed_oldImmune", "C_recomputed_TPM",
               "D_recomputed_CD8_GZMB", "E_recomputed_CYT"),
  se = c("SE8_original", rep("SE8_recomputed", 4)),
  immune = c("ImmuneScore_original", "ImmuneScore_original", "ImmuneScore_TPM",
             "CD8_GZMB", "log2_CYT"),
  stringsAsFactors = FALSE)
required <- unique(c("patient_id", "OS_months", "OS_event", "age",
  "stage_group", "histology_group", spec$se, spec$immune))
stopifnot(all(required %in% names(d)), !anyNA(d$patient_id),
          !anyDuplicated(d$patient_id))

numeric_cols <- unique(c("OS_months", "OS_event", "age", spec$se, spec$immune))
stopifnot(all(vapply(d[numeric_cols], is.numeric, logical(1))))
stopifnot(all(is.na(d$OS_event) | d$OS_event %in% c(0, 1)))
for (v in unique(spec$se))
  stopifnot(all(is.na(d[[v]]) | (d[[v]] >= 0 & d[[v]] <= 1 + 1e-8)))
stopifnot(all(is.na(d$stage_group) | d$stage_group %in% c("I-II", "III-IV")),
          all(is.na(d$histology_group) |
              d$histology_group %in% c("Adenocarcinoma", "Squamous")))
d$stage <- factor(d$stage_group, levels = c("I-II", "III-IV"))
d$histology <- factor(d$histology_group, levels = c("Adenocarcinoma", "Squamous"))

# Common complete-case datasets for direct cross-model comparisons.
valid_os <- is.finite(d$OS_months) & d$OS_months > 0 &
            !is.na(d$OS_event) & d$OS_event %in% c(0, 1)
common_vars <- unique(c(spec$se, spec$immune))
complete_finite <- function(x, vars) {
  Reduce(`&`, lapply(vars, function(v) is.finite(x[[v]])))
}
common <- d[valid_os & complete_finite(d, common_vars), , drop = FALSE]
clinical_cc <- function(x) {
  x[is.finite(x$age) & !is.na(x$stage) & !is.na(x$histology), , drop = FALSE]
}
common_clin <- clinical_cc(common)
# Secondary analysis retains all patients with new SE8 and new immune scores.
fresh_vars <- unique(c(spec$se[3:5], spec$immune[3:5]))
fresh <- d[valid_os & complete_finite(d, fresh_vars), , drop = FALSE]
fresh_clin <- clinical_cc(fresh)

qc <- data.frame(
  cohort = c("Common", "Common_clinical", "New_only", "New_only_clinical"),
  N = c(nrow(common), nrow(common_clin), nrow(fresh), nrow(fresh_clin)),
  Events = sapply(list(common, common_clin, fresh, fresh_clin),
                  function(x) sum(x$OS_event)))
print(qc, row.names = FALSE)
write.csv(qc, file.path(out, "01_Cohort_QC.csv"), row.names = FALSE)
z <- function(x) {
  stopifnot(all(is.finite(x)), sd(x) > 0)
  as.numeric(scale(x))
}

cox_rows <- list(); cmp_rows <- list(); att_rows <- list()
ph_rows <- list(); hist_rows <- list()
push <- function(x, value) { x[[length(x) + 1L]] <- value; x }
fit_model <- function(dd, terms) {
  fm <- reformulate(terms, response = "Surv(OS_months, OS_event)")
  coxph(fm, data = dd, ties = "efron", x = TRUE, y = TRUE,
        model = TRUE, na.action = na.fail)
}
model_compare <- function(reduced, full, tag, cohort, label) {
  stopifnot(reduced$n == full$n, reduced$nevent == full$nevent)
  lr <- 2 * (as.numeric(logLik(full)) - as.numeric(logLik(reduced)))
  df <- attr(logLik(full), "df") - attr(logLik(reduced), "df")
  c0 <- unname(summary(reduced)$concordance[1])
  c1 <- unname(summary(full)$concordance[1])
  data.frame(Analysis = tag, Cohort = cohort, Comparison = label,
    N = full$n, Events = full$nevent, LRT = lr, DF = df,
    LRT_P = pchisq(lr, df, lower.tail = FALSE),
    AIC_reduced = AIC(reduced), AIC_full = AIC(full),
    Delta_AIC = AIC(reduced) - AIC(full),
    C_reduced = c0, C_full = c1, Delta_C = c1 - c0)
}

run_one <- function(dd, sp, cohort, clinical = FALSE) {
  tag <- sp$analysis[[1]]
  dd$SE8_z <- z(dd[[sp$se[[1]]]])
  dd$Immune_z <- z(dd[[sp$immune[[1]]]])
  covars <- if (clinical) c("age", "stage", "histology") else character()
  fits <- list(
    SE8 = fit_model(dd, c(covars, "SE8_z")),
    Immune = fit_model(dd, c(covars, "Immune_z")),
    Joint = fit_model(dd, c(covars, "SE8_z", "Immune_z")))
  for (nm in names(fits)) {
    f <- fits[[nm]]
    sm <- summary(f)
    cc <- sm$coefficients; ci <- sm$conf.int
    ph <- tryCatch(cox.zph(f, transform = "km"),
                   error = function(e) { warning(conditionMessage(e)); NULL })
    ph_p <- if (is.null(ph)) NA_real_ else ph$table["GLOBAL", "p"]
    cox_rows <<- push(cox_rows, data.frame(
      Analysis = tag, Cohort = cohort, Model = nm, Term = rownames(cc),
      N = f$n, Events = f$nevent, Beta = cc[, "coef"],
      HR = ci[, "exp(coef)"], CI_lower = ci[, "lower .95"],
      CI_upper = ci[, "upper .95"], P = cc[, "Pr(>|z|)"],
      C_index = unname(sm$concordance[1]), AIC = AIC(f), PH_global = ph_p,
      row.names = NULL))
    if (!is.null(ph)) {
      pt <- as.data.frame(ph$table)
      ph_rows <<- push(ph_rows, data.frame(Analysis = tag, Cohort = cohort,
        Model = nm, Term = rownames(pt), ChiSq = pt$chisq,
        DF = pt$df, P = pt$p, row.names = NULL))
    }
  }
  cmp_rows <<- push(cmp_rows, model_compare(fits$Immune, fits$Joint,
               tag, cohort, "Add_SE8_to_Immune"))
  cmp_rows <<- push(cmp_rows, model_compare(fits$SE8, fits$Joint,
               tag, cohort, "Add_Immune_to_SE8"))
  b0 <- unname(coef(fits$SE8)["SE8_z"])
  b1 <- unname(coef(fits$Joint)["SE8_z"])
  att_rows <<- push(att_rows, data.frame(Analysis = tag, Cohort = cohort,
    N = nrow(dd), Events = sum(dd$OS_event), Beta_before = b0, Beta_after = b1,
    HR_before = exp(b0), HR_after = exp(b1),
    Attenuation_pct = if (abs(b0) > 1e-12) 100 * (1 - abs(b1)/abs(b0)) else NA,
    Sign_reversal = sign(b0) != sign(b1)))
  invisible(NULL)
}

for (k in seq_len(nrow(spec))) {
  run_one(common, spec[k, ], "Common")
  run_one(common_clin, spec[k, ], "Common_clinical", TRUE)
}
for (k in 3:5) {
  run_one(fresh, spec[k, ], "New_only")
  run_one(fresh_clin, spec[k, ], "New_only_clinical", TRUE)
}

# Histology enrichment: logit SE8, age + stage, before and after ImmuneScore.
# Report both fixed clipping thresholds: do not choose based on significance.
for (k in 1:3) {
  sp <- spec[k, ]
  dd <- common_clin
  dd$Immune_z <- z(dd[[sp$immune]])
  for (eps in c(1e-6, 1e-4)) {
    raw <- dd[[sp$se]]
    dd$Y <- qlogis(pmin(pmax(raw, eps), 1-eps))
    fits <- list(
      Before = lm(Y ~ age + stage + histology, data = dd, na.action = na.fail),
      After = lm(Y ~ age + stage + histology + Immune_z,
                 data = dd, na.action = na.fail))
    for (nm in names(fits)) {
      f <- fits[[nm]]; term <- "histologySquamous"
      ci <- confint(f, term)
      hist_rows <- push(hist_rows, data.frame(
        Analysis = sp$analysis, Epsilon = eps, Model = nm, N = nobs(f),
        N_clipped = sum(raw < eps | raw > 1-eps),
        Term = term, Beta = unname(coef(f)[term]),
        CI_lower = ci[1, 1], CI_upper = ci[1, 2],
        P = summary(f)$coefficients[term, "Pr(>|t|)"]))
    }
  }
}

write_table <- function(rows, name) {
  tab <- do.call(rbind, rows)
  write.csv(tab, file.path(out, name), row.names = FALSE)
  tab
}
cox <- write_table(cox_rows, "02_Immune_Cox_Results.csv")
cmp <- write_table(cmp_rows, "03_Immune_Nested_Model_Comparison.csv")
att <- write_table(att_rows, "04_SE8_Coefficient_Attenuation.csv")
hist <- write_table(hist_rows, "05_Histology_Immune_Adjusted_Models.csv")
ph <- write_table(ph_rows, "06_PH_Diagnostics.csv")
writeLines(capture.output(sessionInfo()), file.path(out, "07_SessionInfo.txt"))

cat("\n===== PRIMARY JOINT COX RESULTS (SAME PATIENTS) =====\n")
print(subset(cox, Cohort %in% c("Common", "Common_clinical") &
                   Model == "Joint" & Term == "SE8_z"), row.names = FALSE)
cat("\n===== NESTED MODEL COMPARISON: CLINICAL PRIMARY =====\n")
print(subset(cmp, Cohort == "Common_clinical" &
             Analysis == "C_recomputed_TPM"), row.names = FALSE)
cat("\n===== PH DIAGNOSTICS: PRIMARY JOINT MODELS =====\n")
print(subset(ph, Analysis == "C_recomputed_TPM" & Model == "Joint" &
                  Cohort %in% c("Common", "Common_clinical")), row.names = FALSE)
cat("\n===== HISTOLOGY ADJUSTMENT =====\n")
print(hist, row.names = FALSE)
cat("\n===== 13B COMPLETED =====\n", out, "\n")
