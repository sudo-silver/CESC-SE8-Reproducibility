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
# ============================================================
# 12A_R1_CGCI_Survival_Audit.R
# ============================================================

root <- file.path(Sys.getenv("CESC_PROJECT_ROOT", unset = ""), "R1_Revision")

raw <- file.path(Sys.getenv("CGCI_LEGACY_ROOT", unset = ""), "08_CGCI_external_validation")

out <- file.path(root, "04_Results", "11_CGCI_Survival")

dir.create(out, recursive = TRUE, showWarnings = FALSE)

f1 <- file.path(raw, "clinical.tsv")
f2 <- file.path(raw, "follow_up.tsv")

f3 <- file.path(
  root, "02_Data", "CGCI_Official_Discovery",
  "CGCI_Official_Discovery_Clinical.csv"
)

f4 <- file.path(
  root, "02_Data", "Uniform_SE_Deconvolution",
  "CGCI_SE_recomputed_from_TPM.csv"
)

stopifnot(all(file.exists(c(f1, f2, f3, f4))))

# 1. Read raw clinical and follow-up data

na_values <- c(
  "'--", "--", "", "NA", "N/A",
  "Unknown", "Not Reported", "not reported"
)

clinical <- read.delim(
  f1,
  check.names = FALSE,
  colClasses = "character",
  na.strings = na_values
)

followup <- read.delim(
  f2,
  check.names = FALSE,
  colClasses = "character",
  na.strings = na_values
)

annotation <- read.csv(f3, check.names = FALSE)
se <- read.csv(f4, check.names = FALSE)

clean_id <- function(x) toupper(trimws(x))

clinical$ID <- clean_id(clinical$cases.submitter_id)
followup$ID <- clean_id(followup$cases.submitter_id)
annotation$sample <- clean_id(annotation$sample)
se$patient_id <- clean_id(se$patient_id)

ids <- annotation$sample

stopifnot(
  length(ids) == 118,
  !anyDuplicated(ids),
  !anyDuplicated(se$patient_id),
  setequal(ids, se$patient_id),
  all(ids %in% clinical$ID),
  all(ids %in% followup$ID)
)

to_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

max_positive <- function(x) {
  
  x <- to_num(x)
  x <- x[is.finite(x) & x > 0]
  
  if (length(x) == 0) return(NA_real_)
  
  max(x)
}

# 2. Audit each patient

audit <- do.call(
  rbind,
  lapply(ids, function(id) {
    
    c <- clinical[clinical$ID %in% id, ]
    f <- followup[followup$ID %in% id, ]
    
    vital <- unique(
      na.omit(c$demographic.vital_status)
    )
    
    death <- unique(
      na.omit(
        to_num(c$demographic.days_to_death)
      )
    )
    
    last <- max_positive(
      c$diagnoses.days_to_last_follow_up
    )
    
    follow <- max_positive(
      f$follow_ups.days_to_follow_up
    )
    
    latest <- max_positive(c(last, follow))
    
    stopifnot(
      length(vital) == 1,
      vital %in% c("Alive", "Dead"),
      length(death) <= 1,
      all(c$cases.index_date %in% "Diagnosis")
    )
    
    death_day <- if (length(death) == 1) {
      death[1]
    } else {
      NA_real_
    }
    
    if (vital == "Alive" && !is.na(death_day)) {
      stop("Conflicting vital status: ", id)
    }
    
    if (
      vital == "Dead" &&
      !is.na(death_day) &&
      !is.na(latest) &&
      latest > death_day
    ) {
      stop("Follow-up after death: ", id)
    }
    
    os_days <- NA_real_
    os_event <- NA_integer_
    reason <- NA_character_
    
    if (vital == "Dead") {
      
      if (!is.na(death_day) && death_day > 0) {
        
        os_days <- death_day
        os_event <- 1L
        reason <- "Included"
        
      } else {
        
        reason <- "Missing valid death time"
      }
      
    } else {
      
      if (!is.na(latest)) {
        
        os_days <- latest
        os_event <- 0L
        reason <- "Included"
        
      } else {
        
        reason <- "No positive follow-up"
      }
    }
    
    data.frame(
      patient_id = id,
      Vital_Status = vital,
      Death_Day = death_day,
      Last_Positive_Followup = latest,
      Negative_Followup_Records = sum(
        to_num(f$follow_ups.days_to_follow_up) < 0,
        na.rm = TRUE
      ),
      OS_days = os_days,
      OS_event = os_event,
      Inclusion = reason
    )
  })
)

# 3. Add published clinical variables

idx <- match(audit$patient_id, annotation$sample)

audit$age <- annotation$age_published[idx]
audit$stage <- annotation$stage_published[idx]
audit$histology <- annotation$histology_published[idx]
audit$grade <- annotation$grade_published[idx]
audit$HIV <- annotation$HIV_status[idx]

# Preserve legacy outcomes for comparison

audit$Old_OS_days <- annotation$OS.time[idx]
audit$Old_OS_event <- annotation$OS[idx]

# 4. Save complete audit

write.csv(
  audit,
  file.path(out, "01_CGCI_118_Patient_OS_Audit.csv"),
  row.names = FALSE
)

excluded <- audit[audit$Inclusion != "Included", ]

write.csv(
  excluded,
  file.path(out, "02_CGCI_OS_Excluded_Patients.csv"),
  row.names = FALSE
)

# 5. Construct strict OS cohort

valid <- audit[audit$Inclusion == "Included", ]

stopifnot(
  nrow(valid) == 112,
  sum(valid$OS_event) == 71,
  all(valid$OS_days == valid$Old_OS_days),
  all(valid$OS_event == valid$Old_OS_event)
)

se_cols <- c(
  "patient_id",
  "NonSE",
  paste0("SE", 1:9)
)

d <- merge(
  valid,
  se[, se_cols],
  by = "patient_id"
)

stopifnot(nrow(d) == 112)

write.csv(
  d,
  file.path(out, "03_CGCI_Validated_OS_Cohort.csv"),
  row.names = FALSE
)

cat("\n===== CGCI OS AUDIT =====\n")
print(table(audit$Inclusion))

cat("\n===== EXCLUDED PATIENTS =====\n")
print(excluded[, c("patient_id", "Inclusion")])

cat("\n===== VALIDATED CGCI OS COHORT =====\n")
cat("Patients:", nrow(d), "\n")
cat("Events:", sum(d$OS_event), "\n")
print(table(d$OS_event))

cat("\nOS days:\n")
print(summary(d$OS_days))

cat("\n===== CGCI OS AUDIT COMPLETED =====\n")

# END OF SCRIPT
