# CESC SE8 analysis; run in a separate local project.
local({
  p <- Sys.getenv('CESC_PROJECT_ROOT', unset='')
  if (!nzchar(p) || !dir.exists(p) ||
      !identical(Sys.getenv('CESC_REPO_EXECUTION_APPROVED'), 'YES_ISOLATED_REPRODUCTION'))
    stop('Set an approved isolated project root.')
  p <- normalizePath(p,winslash='/',mustWork=TRUE)
  mark <- file.path(p,'.CESC_REPRODUCTION_ROOT')
  if (!file.exists(mark) || !identical(readLines(mark,warn=FALSE),'CESC ISOLATED REPRODUCTION ONLY'))
    stop('Missing isolated-root marker.')
  setwd(p)
})

library(tidyverse)

setwd(Sys.getenv("CESC_PROJECT_ROOT"))

focus_se <- c("SE2", "SE5", "SE8")

global <- read_csv(
  "results/tables/SE_formal_global_nonparametric_tests.csv",
  show_col_types = FALSE
)

lm_res <- read_csv(
  "results/tables/SE_formal_adjusted_LM.csv",
  show_col_types = FALSE
)

pairwise <- read_csv(
  "results/tables/SE_formal_pairwise_wilcoxon_tests.csv",
  show_col_types = FALSE
)

focus_global <- global |>
  filter(SE %in% focus_se) |>
  arrange(exposure, q_value)

write_csv(
  focus_global,
  "results/tables/Manuscript_focus_SE_global_tests.csv"
)

focus_pairwise <- pairwise |>
  filter(SE %in% focus_se) |>
  arrange(exposure, SE, q_value_pairwise)

write_csv(
  focus_pairwise,
  "results/tables/Manuscript_focus_SE_pairwise_tests.csv"
)

reference_map <- tibble(
  exposure = c(
    "hpv_group",
    "hpv_integration",
    "histology_group",
    "molecular_subtype"
  ),
  reference = c(
    "HPV16",
    "Integrated",
    "Adenocarcinoma",
    "Adenocarcinoma-rich"
  )
)

focus_lm <- lm_res |>
  filter(SE %in% focus_se) |>
  left_join(reference_map, by = "exposure") |>
  mutate(
    comparison_group = str_remove(term, "^exposure_factor"),
    contrast = paste0(comparison_group, " vs ", reference),
    significant_nominal = p.value < 0.05,
    significant_BH = q_value < 0.05
  ) |>
  arrange(exposure, SE, q_value)

write_csv(
  focus_lm,
  "results/tables/Manuscript_focus_SE_adjusted_LM_readable.csv"
)

cat("\n===== Global tests for SE2, SE5, SE8 =====\n")
print(focus_global, n = Inf)

cat("\n===== Pairwise tests for SE2, SE5, SE8 =====\n")
print(focus_pairwise, n = Inf)

cat("\n===== Adjusted LM for SE2, SE5, SE8 =====\n")
print(
  focus_lm |>
    select(
      exposure, SE, n, contrast,
      estimate, conf.low, conf.high,
      p.value, q_value,
      significant_nominal,
      significant_BH
    ),
  n = Inf
)

cat("\nFiles written:\n")
cat("results/tables/Manuscript_focus_SE_global_tests.csv\n")
cat("results/tables/Manuscript_focus_SE_pairwise_tests.csv\n")
cat("results/tables/Manuscript_focus_SE_adjusted_LM_readable.csv\n")
