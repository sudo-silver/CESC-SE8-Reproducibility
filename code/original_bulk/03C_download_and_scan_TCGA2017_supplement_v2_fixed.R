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

# ============================================================
# 03C_download_and_scan_TCGA2017_supplement_v2.R
# 修复版：
# - 修复 which(..., arr.ind=TRUE) 在向量上返回一维结果的问题
# - 对空工作表、单行/单列工作表、读取失败工作表更稳健
# - 已手动下载并解压时不会重复下载
# ============================================================

library(tidyverse)
library(readxl)
library(janitor)

project_dir <- Sys.getenv("CESC_PROJECT_ROOT")
setwd(project_dir)

options(timeout = max(1200L, getOption("timeout")))

zip_url <- paste0(
  "https://static-content.springer.com/esm/",
  "art%3A10.1038%2Fnature21386/MediaObjects/",
  "41586_2017_BFnature21386_MOESM213_ESM.zip"
)

zip_file <- "data/raw/TCGA_CESC_2017_Supplementary_Tables.zip"
extract_dir <- "data/raw/TCGA_CESC_2017_supplement"

dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# ---------- A. 仅在既无 ZIP、又无解压数据时尝试下载 ----------
existing_extracted <- list.files(
  extract_dir,
  recursive = TRUE,
  full.names = TRUE
)

has_extracted_data <- length(existing_extracted) > 0

if (!has_extracted_data && (!file.exists(zip_file) || file.info(zip_file)$size < 1000000))
  stop("Supply the original official TCGA 2017 supplementary ZIP.")

# ---------- B. 若目录为空，则从 ZIP 解压 ----------
dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)

existing <- list.files(
  extract_dir,
  recursive = TRUE,
  all.files = FALSE
)

if (length(existing) == 0) {
  if (!file.exists(zip_file)) {
    stop(
      "既没有找到已解压数据，也没有找到 ZIP：\n",
      zip_file
    )
  }

  unzip(zip_file, exdir = extract_dir)
}

all_files <- list.files(
  extract_dir,
  recursive = TRUE,
  full.names = TRUE
)

data_files <- all_files[
  grepl("\\.(xlsx|xls|csv|tsv|txt)$",
        all_files,
        ignore.case = TRUE)
]

cat("解压目录：", normalizePath(extract_dir), "\n")
cat("发现数据文件数：", length(data_files), "\n")

if (length(data_files) == 0) {
  stop("没有在解压目录中找到 Excel/CSV/TSV/TXT 文件。")
}

# ---------- C. 辅助函数 ----------
read_sheet_raw <- function(file, sheet = NA_character_, n_max = 1000) {

  ext <- tolower(tools::file_ext(file))

  if (ext %in% c("xlsx", "xls")) {

    read_excel(
      file,
      sheet = sheet,
      col_names = FALSE,
      n_max = n_max,
      .name_repair = "unique_quiet"
    )

  } else if (ext == "csv") {

    read_csv(
      file,
      col_names = FALSE,
      n_max = n_max,
      show_col_types = FALSE,
      name_repair = "unique_quiet"
    )

  } else if (ext == "tsv") {

    read_tsv(
      file,
      col_names = FALSE,
      n_max = n_max,
      show_col_types = FALSE,
      name_repair = "unique_quiet"
    )

  } else {

    read_delim(
      file,
      delim = "\t",
      col_names = FALSE,
      n_max = n_max,
      show_col_types = FALSE,
      name_repair = "unique_quiet"
    )
  }
}

count_pattern <- function(df, pattern) {

  if (is.null(df) || nrow(df) == 0 || ncol(df) == 0) {
    return(0L)
  }

  values <- as.character(unlist(df, use.names = FALSE))

  sum(
    str_detect(
      values,
      regex(pattern, ignore_case = TRUE)
    ),
    na.rm = TRUE
  )
}

find_keyword_cells <- function(df, file, sheet) {

  if (is.null(df) || nrow(df) == 0 || ncol(df) == 0) {
    return(tibble())
  }

  mat <- as.matrix(df)

  pattern <- regex(
    paste0(
      "TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}",
      "|HPV",
      "|integration",
      "|integrated",
      "|episom",
      "|fusion",
      "|iCluster",
      "|keratin[- ]?low",
      "|keratin[- ]?high",
      "|adenocarcinoma[- ]?rich",
      "|histolog",
      "|squamous",
      "|adenocarcinoma"
    ),
    ignore_case = TRUE
  )

  # 关键修复：
  # str_detect(as.character(mat), ...) 返回向量。
  # 必须重新恢复为与原工作表相同维度的逻辑矩阵，
  # 才能使用 which(..., arr.ind=TRUE) 得到行列坐标。
  hit_vector <- str_detect(
    as.character(mat),
    pattern
  )

  hit_vector[is.na(hit_vector)] <- FALSE

  hit_matrix <- matrix(
    hit_vector,
    nrow = nrow(mat),
    ncol = ncol(mat),
    byrow = FALSE
  )

  idx <- which(
    hit_matrix,
    arr.ind = TRUE
  )

  # which 对二维矩阵无命中时通常返回 0×2 矩阵
  if (length(idx) == 0 || nrow(idx) == 0) {
    return(tibble())
  }

  # 每个工作表最多保存前300个命中，避免文件太大
  keep_n <- min(nrow(idx), 300L)
  idx <- idx[seq_len(keep_n), , drop = FALSE]

  hit_values <- map2_chr(
    idx[, 1],
    idx[, 2],
    ~ as.character(mat[.x, .y])
  )

  tibble(
    file = basename(file),
    full_path = normalizePath(file, winslash = "/", mustWork = FALSE),
    sheet = if_else(
      is.na(sheet),
      "(single text table)",
      as.character(sheet)
    ),
    row = as.integer(idx[, 1]),
    column = as.integer(idx[, 2]),
    value = hit_values
  )
}

# ---------- D. 扫描所有文件和工作表 ----------
inventory <- list()
keyword_hits <- list()
counter <- 0L

for (file in data_files) {

  ext <- tolower(tools::file_ext(file))

  sheets <- if (ext %in% c("xlsx", "xls")) {
    tryCatch(
      excel_sheets(file),
      error = function(e) character()
    )
  } else {
    NA_character_
  }

  if (length(sheets) == 0) {
    sheets <- NA_character_
  }

  for (sheet in sheets) {

    counter <- counter + 1L

    cat(
      sprintf(
        "[%d] 正在扫描：%s | 工作表：%s\n",
        counter,
        basename(file),
        ifelse(is.na(sheet), "(单个文本表)", sheet)
      )
    )

    raw <- tryCatch(
      read_sheet_raw(
        file = file,
        sheet = sheet,
        n_max = 1000
      ),
      error = function(e) {
        message(
          "读取失败：", basename(file),
          " | sheet=", sheet,
          " | ", conditionMessage(e)
        )
        NULL
      }
    )

    if (is.null(raw)) {

      inventory[[counter]] <- tibble(
        file = basename(file),
        full_path = normalizePath(
          file,
          winslash = "/",
          mustWork = FALSE
        ),
        sheet = as.character(sheet),
        n_rows_read = NA_integer_,
        n_columns = NA_integer_,
        tcga_barcode_hits = NA_integer_,
        hpv_hits = NA_integer_,
        integration_hits = NA_integer_,
        icluster_hits = NA_integer_,
        histology_hits = NA_integer_,
        status = "READ_FAILED"
      )

      keyword_hits[[counter]] <- tibble()
      next
    }

    inventory[[counter]] <- tibble(
      file = basename(file),
      full_path = normalizePath(
        file,
        winslash = "/",
        mustWork = FALSE
      ),
      sheet = if_else(
        is.na(sheet),
        "(single text table)",
        as.character(sheet)
      ),
      n_rows_read = nrow(raw),
      n_columns = ncol(raw),
      tcga_barcode_hits = count_pattern(
        raw,
        "TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}"
      ),
      hpv_hits = count_pattern(
        raw,
        "\\bHPV|papillomavirus"
      ),
      integration_hits = count_pattern(
        raw,
        "integrat|fusion|episom"
      ),
      icluster_hits = count_pattern(
        raw,
        paste0(
          "iCluster",
          "|keratin[- ]?low",
          "|keratin[- ]?high",
          "|adenocarcinoma[- ]?rich"
        )
      ),
      histology_hits = count_pattern(
        raw,
        "histolog|squamous|adenocarcinoma|adenosquamous"
      ),
      status = "OK"
    )

    keyword_hits[[counter]] <- tryCatch(
      find_keyword_cells(
        df = raw,
        file = file,
        sheet = sheet
      ),
      error = function(e) {
        message(
          "关键词坐标提取失败但继续扫描：",
          basename(file),
          " | sheet=", sheet,
          " | ", conditionMessage(e)
        )
        tibble()
      }
    )
  }
}

# ---------- E. 汇总结果 ----------
inventory_df <- bind_rows(inventory) |>
  mutate(
    relevance_score =
      5 * replace_na(tcga_barcode_hits, 0) +
      2 * replace_na(hpv_hits, 0) +
      2 * replace_na(integration_hits, 0) +
      2 * replace_na(icluster_hits, 0) +
      replace_na(histology_hits, 0)
  ) |>
  arrange(desc(relevance_score))

keyword_df <- bind_rows(keyword_hits)

write_csv(
  inventory_df,
  "results/tables/TCGA2017_supplement_sheet_inventory.csv"
)

write_csv(
  keyword_df,
  "results/tables/TCGA2017_supplement_keyword_cells.csv"
)

cat("\n========== 最相关工作表 ==========\n")

print(
  inventory_df |>
    select(
      file,
      sheet,
      n_rows_read,
      n_columns,
      tcga_barcode_hits,
      hpv_hits,
      integration_hits,
      icluster_hits,
      histology_hits,
      relevance_score,
      status
    ) |>
    slice_head(n = 20),
  n = 20,
  width = Inf
)

cat("\n========== 扫描完成 ==========\n")
cat("共扫描文件/工作表单元：", nrow(inventory_df), "\n")
cat("关键词命中单元格数：", nrow(keyword_df), "\n")

cat("\n输出文件：\n")
cat("1. results/tables/TCGA2017_supplement_sheet_inventory.csv\n")
cat("2. results/tables/TCGA2017_supplement_keyword_cells.csv\n")

cat(
  "\n下一步请打开 inventory 文件，优先查看：\n",
  "- TCGA条码命中较多的表\n",
  "- HPV和integration命中较多的表\n",
  "- iCluster/keratin命中较多的表\n"
)
