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
library(broom)

setwd(Sys.getenv("CESC_PROJECT_ROOT"))

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

se_cols <- paste0("SE", 1:9)
focus_se <- c("SE2", "SE5", "SE8")
eps <- 1e-6

patient <- read_csv(
  "data/processed/CESC_SE_clinical_merged_patient_level.csv",
  show_col_types = FALSE
)

anno <- read_csv(
  "data/raw/cesc_hpv_subtype.csv",
  show_col_types = FALSE
)

if (!"histology_group" %in% names(patient)) {
  patient$histology_group <- NA_character_
}

anno2 <- anno |>
  transmute(
    patient_id,
    hpv_group = na_if(hpv_group, ""),
    hpv_integration = na_if(hpv_integration, ""),
    histology_group_anno = na_if(histology_group, ""),
    molecular_subtype = na_if(molecular_subtype, "")
  )

dat <- patient |>
  left_join(anno2, by = "patient_id") |>
  mutate(
    hpv_group = replace_na(hpv_group, "Unknown"),
    hpv_integration = replace_na(hpv_integration, "Unknown"),
    histology_group = coalesce(histology_group, histology_group_anno, "Unknown"),
    molecular_subtype = replace_na(molecular_subtype, "Unknown")
  )

first_existing <- function(candidates, nms) {
  hit <- intersect(candidates, nms)
  if (length(hit) == 0) NA_character_ else hit[1]
}

age_col <- first_existing(
  c("age", "age_years", "age_at_diagnosis", "age_at_initial_pathologic_diagnosis"),
  names(dat)
)

stage_col <- first_existing(
  c("stage_group", "clinical_stage_group", "figo_stage_group", "stage"),
  names(dat)
)

if (!is.na(age_col)) {
  dat <- dat |> mutate(age_for_model = suppressWarnings(as.numeric(.data[[age_col]])))
} else {
  dat$age_for_model <- NA_real_
}

if (!is.na(stage_col)) {
  dat <- dat |> mutate(stage_for_model = as.factor(.data[[stage_col]]))
} else {
  dat$stage_for_model <- NA_character_
}

formal_groups <- list(
  hpv_group = c("HPV16", "HPV18", "Other_non16_18_HPV"),
  hpv_integration = c("Integrated", "Non-integrated"),
  histology_group = c("Adenocarcinoma", "Squamous"),
  molecular_subtype = c(
    "Adenocarcinoma-rich",
    "Keratin-high Squamous",
    "Keratin-low Squamous"
  )
)

covariate_map <- list(
  hpv_group = c("age_for_model", "stage_for_model", "histology_group"),
  hpv_integration = c("age_for_model", "stage_for_model", "histology_group"),
  histology_group = c("age_for_model", "stage_for_model"),
  molecular_subtype = c("age_for_model", "stage_for_model")
)

valid_covars <- function(d, vars) {
  vars[
    map_lgl(
      vars,
      function(v) {
        v %in% names(d) &&
          sum(!is.na(d[[v]])) > 0 &&
          n_distinct(na.omit(d[[v]])) > 1
      }
    )
  ]
}

formal_counts <- imap_dfr(
  formal_groups,
  function(groups, exposure) {
    dat |>
      filter(.data[[exposure]] %in% groups) |>
      mutate(group = factor(.data[[exposure]], levels = groups)) |>
      count(group, name = "n") |>
      mutate(variable = exposure, .before = 1)
  }
)

write_csv(
  formal_counts,
  "results/tables/SE_formal_group_counts.csv"
)

print(formal_counts)

formal_long <- imap_dfr(
  formal_groups,
  function(groups, exposure) {
    dat |>
      filter(.data[[exposure]] %in% groups) |>
      mutate(
        exposure = exposure,
        group = factor(.data[[exposure]], levels = groups)
      ) |>
      pivot_longer(
        cols = all_of(se_cols),
        names_to = "SE",
        values_to = "abundance"
      ) |>
      select(exposure, group, SE, abundance, everything())
  }
)

formal_means <- formal_long |>
  group_by(exposure, group, SE) |>
  summarise(
    n = sum(!is.na(abundance)),
    mean = mean(abundance, na.rm = TRUE),
    median = median(abundance, na.rm = TRUE),
    sd = sd(abundance, na.rm = TRUE),
    q25 = quantile(abundance, 0.25, na.rm = TRUE),
    q75 = quantile(abundance, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(
  formal_means,
  "results/tables/SE_formal_group_means.csv"
)

global_tests <- formal_long |>
  group_by(exposure, SE) |>
  group_modify(
    ~ {
      d <- .x |> filter(!is.na(abundance), !is.na(group))
      k <- n_distinct(d$group)
      
      if (k == 2) {
        fit <- wilcox.test(abundance ~ group, data = d, exact = FALSE)
        tibble(
          n = nrow(d),
          groups = k,
          test = "Wilcoxon rank-sum",
          statistic = unname(fit$statistic),
          p_value = fit$p.value
        )
      } else {
        fit <- kruskal.test(abundance ~ group, data = d)
        tibble(
          n = nrow(d),
          groups = k,
          test = "Kruskal-Wallis",
          statistic = unname(fit$statistic),
          p_value = fit$p.value
        )
      }
    }
  ) |>
  ungroup() |>
  group_by(exposure) |>
  mutate(q_value = p.adjust(p_value, method = "BH")) |>
  ungroup()

write_csv(
  global_tests,
  "results/tables/SE_formal_global_nonparametric_tests.csv"
)

pairwise_tests <- formal_long |>
  group_by(exposure, SE) |>
  group_modify(
    ~ {
      d <- .x |> filter(!is.na(abundance), !is.na(group))
      gr <- levels(droplevels(d$group))
      
      if (length(gr) < 2) {
        return(tibble())
      }
      
      map_dfr(
        combn(gr, 2, simplify = FALSE),
        function(pair) {
          dd <- d |>
            filter(group %in% pair) |>
            mutate(group = droplevels(group))
          
          fit <- wilcox.test(abundance ~ group, data = dd, exact = FALSE)
          
          tibble(
            group1 = pair[1],
            group2 = pair[2],
            p_value = fit$p.value
          )
        }
      )
    }
  ) |>
  ungroup() |>
  group_by(exposure, SE) |>
  mutate(q_value_pairwise = p.adjust(p_value, method = "BH")) |>
  ungroup()

write_csv(
  pairwise_tests,
  "results/tables/SE_formal_pairwise_wilcoxon_tests.csv"
)

run_lm_one <- function(exposure, se) {
  groups <- formal_groups[[exposure]]
  
  d <- dat |>
    filter(.data[[exposure]] %in% groups) |>
    mutate(
      exposure_factor = factor(.data[[exposure]], levels = groups),
      y = qlogis(pmin(pmax(.data[[se]], eps), 1 - eps))
    )
  
  covars <- valid_covars(d, covariate_map[[exposure]])
  
  form <- reformulate(
    c("exposure_factor", covars),
    response = "y"
  )
  
  fit <- lm(form, data = d)
  
  broom::tidy(fit, conf.int = TRUE) |>
    filter(str_detect(term, "^exposure_factor")) |>
    mutate(
      exposure = exposure,
      SE = se,
      n = nobs(fit),
      model_formula = paste(deparse(form), collapse = " ")
    )
}

lm_results <- map_dfr(
  names(formal_groups),
  function(exposure) {
    map_dfr(
      se_cols,
      function(se) {
        run_lm_one(exposure, se)
      }
    )
  }
) |>
  select(
    exposure, SE, n, term,
    estimate, conf.low, conf.high,
    std.error, statistic, p.value,
    model_formula
  ) |>
  group_by(exposure) |>
  mutate(q_value = p.adjust(p.value, method = "BH")) |>
  ungroup()

write_csv(
  lm_results,
  "results/tables/SE_formal_adjusted_LM.csv"
)

focus_global <- global_tests |>
  filter(SE %in% focus_se) |>
  arrange(exposure, q_value)

focus_lm <- lm_results |>
  filter(SE %in% focus_se) |>
  arrange(exposure, SE, q_value)

write_csv(
  focus_global,
  "results/tables/SE_formal_focus_global_tests_SE2_SE5_SE8.csv"
)

write_csv(
  focus_lm,
  "results/tables/SE_formal_focus_adjusted_LM_SE2_SE5_SE8.csv"
)

plot_one_exposure <- function(exposure) {
  groups <- formal_groups[[exposure]]
  
  plot_df <- formal_long |>
    filter(
      .data$exposure == .env$exposure,
      SE %in% focus_se
    ) |>
    mutate(group = factor(group, levels = groups))
  
  p <- ggplot(plot_df, aes(x = group, y = abundance)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, alpha = 0.45, size = 1) +
    facet_wrap(~ SE, scales = "free_y", nrow = 1) +
    labs(
      title = paste("SE abundance by", exposure),
      x = exposure,
      y = "SE abundance"
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      plot.title = element_text(hjust = 0.5)
    )
  
  ggsave(
    filename = file.path(
      "results/figures",
      paste0("Figure_focus_SE_by_", exposure, ".png")
    ),
    plot = p,
    width = 8.5,
    height = 3.8,
    dpi = 300
  )
}

walk(names(formal_groups), plot_one_exposure)

heat_df <- formal_long |>
  group_by(exposure, group, SE) |>
  summarise(
    mean_abundance = mean(abundance, na.rm = TRUE),
    .groups = "drop"
  )

p_heat <- ggplot(
  heat_df,
  aes(x = SE, y = group, fill = mean_abundance)
) +
  geom_tile() +
  facet_wrap(~ exposure, scales = "free_y") +
  labs(
    title = "Mean SE abundance across formal clinical groups",
    x = "Spatial ecotype",
    y = "Clinical group",
    fill = "Mean abundance"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  "results/figures/Figure_SE_mean_abundance_heatmap_formal_groups.png",
  p_heat,
  width = 10,
  height = 7,
  dpi = 300
)

cat("\nFinished formal group analysis.\n")
cat("Key files:\n")
cat("results/tables/SE_formal_group_counts.csv\n")
cat("results/tables/SE_formal_global_nonparametric_tests.csv\n")
cat("results/tables/SE_formal_adjusted_LM.csv\n")
cat("results/tables/SE_formal_focus_global_tests_SE2_SE5_SE8.csv\n")
cat("results/tables/SE_formal_focus_adjusted_LM_SE2_SE5_SE8.csv\n")
