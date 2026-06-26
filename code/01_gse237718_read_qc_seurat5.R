########## Libraries ##########
library(Seurat)
library(tidyverse)

########## Paths and parameters ##########
setwd("~/Projects/APOE_TGP_scRNA_GSE237718/")
project <- getwd()

raw_dir <- file.path(project, "data/raw/GSE237718_RAW")
meta_file <- file.path(project, "metadata/Metadata.Ind.csv")

result_dir <- file.path(project, "results")
fig_dir <- file.path(result_dir, "figs")
table_dir <- file.path(result_dir, "tables")

qc_fig_dir <- file.path(fig_dir, "01_read_qc")
qc_table_dir <- file.path(table_dir, "01_read_qc")

rds_dir <- file.path(project, "data/processed/01_read_qc")
log_dir <- file.path(project, "logs")

dir.create(qc_fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

########## 

metadata <- read.csv(meta_file, stringsAsFactors = FALSE, check.names = FALSE)
metadata$APOE_definition <- dplyr::case_when(
  metadata$APOE == "APOE2" ~ "APOE epsilon2 carrier (E2/E3)",
  metadata$APOE == "APOE3" ~ "APOE epsilon3 homozygote (E3/E3)",
  metadata$APOE == "APOE4" ~ "APOE epsilon4 carrier (E3/E4 or E4/E4)",
  TRUE ~ NA_character_
)

########## functions ##########
find_matrix_dirs <- function(root) {
  matrices <- list.files(root, pattern = "^matrix\\.mtx(\\.gz)?$", recursive = TRUE, full.names = TRUE)
  unique(dirname(matrices))
}

sample_from_path <- function(path) {
  hit <- regmatches(path, regexpr("GEX_[0-9]+R", path))
  if (length(hit) == 0 || identical(hit, "")) basename(path) else hit
}

matrix_dirs <- find_matrix_dirs(raw_dir)
matrix_table <- tibble(
  matrix_dir = matrix_dirs,
  sample_title = vapply(matrix_dirs, sample_from_path, character(1))
) %>%
  left_join(metadata, by = "sample_title") %>%
  arrange(as.integer(gsub("^GEX_|R$", "", sample_title)))

write.csv(matrix_table, file.path(tab_dir, "01_matrix_dirs_with_metadata.csv"), row.names = FALSE)

missing_meta <- matrix_table %>% filter(is.na(orig.ident))
missing_matrix <- metadata %>% filter(!sample_title %in% matrix_table$sample_title)
write.csv(missing_meta, file.path(tab_dir, "01_matrix_dirs_missing_metadata.csv"), row.names = FALSE)
write.csv(missing_matrix, file.path(tab_dir, "01_metadata_missing_matrix_dirs.csv"), row.names = FALSE)

if (nrow(missing_meta) > 0 || nrow(missing_matrix) > 0) {
  stop("Matrix directories and metadata do not match. See tables in ", tab_dir)
}

group_counts <- metadata %>%
  count(Diagnosis, APOE, genotype_raw, group, Sex, name = "n_samples") %>%
  arrange(Diagnosis, APOE, genotype_raw, Sex)
write.csv(group_counts, file.path(tab_dir, "01_sample_counts_by_group_sex.csv"), row.names = FALSE)

message("Matched samples: ", nrow(matrix_table))

sample_qc <- list()
objects <- list()

for (idx in seq_len(nrow(matrix_table))) {
  row <- matrix_table[idx, , drop = FALSE]
  message(sprintf("[%02d/%02d] Reading %s", idx, nrow(matrix_table), row$sample_title))

  counts <- Read10X(data.dir = row$matrix_dir)
  if (is.list(counts)) {
    if ("Gene Expression" %in% names(counts)) {
      counts <- counts[["Gene Expression"]]
    } else {
      counts <- counts[[1]]
    }
  }

  obj <- CreateSeuratObject(
    counts = counts,
    project = row$sample_title,
    min.cells = 0,
    min.features = 0
  )

  for (nm in names(metadata)) {
    obj@meta.data[[nm]] <- row[[nm]][1]
  }
  obj@meta.data$sample_title <- row$sample_title
  obj@meta.data$matrix_dir <- row$matrix_dir
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj[["percent.rb"]] <- PercentageFeatureSet(obj, pattern = "^RP[SL]")
  obj[["percent.hb"]] <- PercentageFeatureSet(obj, pattern = "^HB[^(P)]")
  obj[["percent.malat1"]] <- PercentageFeatureSet(obj, features = intersect("MALAT1", rownames(obj)))

  sample_qc[[row$sample_title]] <- obj@meta.data %>%
    summarise(
      orig.ident = first(orig.ident),
      sample_title = first(sample_title),
      geo_accession = first(geo_accession),
      Diagnosis = first(Diagnosis),
      APOE = first(APOE),
      genotype_raw = first(genotype_raw),
      group = first(group),
      Sex = first(Sex),
      n_cells_raw = n(),
      median_nFeature_RNA = median(nFeature_RNA),
      median_nCount_RNA = median(nCount_RNA),
      median_percent_mt = median(percent.mt),
      median_percent_rb = median(percent.rb),
      median_percent_hb = median(percent.hb),
      median_percent_malat1 = median(percent.malat1),
      pct_cells_nFeature_lt_200 = mean(nFeature_RNA < 200) * 100,
      pct_cells_percent_mt_ge_10 = mean(percent.mt >= 10) * 100
    )

  objects[[row$sample_title]] <- obj
}

sample_qc <- bind_rows(sample_qc) %>%
  arrange(as.integer(gsub("^GEX_|R$", "", sample_title)))
write.csv(sample_qc, file.path(tab_dir, "01_per_sample_qc_summary_unfiltered.csv"), row.names = FALSE)

message("Merging raw unfiltered objects for diagnostic plots...")
combined <- Reduce(function(x, y) merge(x, y), objects)
rm(objects)
gc()

combined$group <- factor(
  combined$group,
  levels = c("Control_APOE2", "Control_APOE3", "Control_APOE4", "AD_APOE2", "AD_APOE3", "AD_APOE4")
)
combined$Diagnosis <- factor(combined$Diagnosis, levels = c("Control", "AD"))
combined$APOE <- factor(combined$APOE, levels = c("APOE2", "APOE3", "APOE4"))

saveRDS(combined, file.path(rds_dir, "GSE237718_01_raw_unfiltered_qc_metrics.rds"))

cell_qc_table <- combined@meta.data %>%
  tibble::rownames_to_column("cell_barcode") %>%
  select(
    cell_barcode, orig.ident, sample_title, geo_accession, Diagnosis, APOE,
    genotype_raw, group, Sex, nCount_RNA, nFeature_RNA,
    percent.mt, percent.rb, percent.hb, percent.malat1
  )
write_csv(cell_qc_table, file.path(tab_dir, "01_cell_qc_metrics_unfiltered.csv.gz"))

plot_theme <- theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

qc_long <- cell_qc_table %>%
  select(sample_title, group, nFeature_RNA, nCount_RNA, percent.mt, percent.rb, percent.hb, percent.malat1) %>%
  tidyr::pivot_longer(
    cols = c(nFeature_RNA, nCount_RNA, percent.mt, percent.rb, percent.hb, percent.malat1),
    names_to = "metric",
    values_to = "value"
  )

p_sample <- ggplot(qc_long, aes(sample_title, value, fill = group)) +
  geom_violin(scale = "width", linewidth = 0.15, outlier.shape = NA) +
  facet_wrap(~ metric, scales = "free_y", ncol = 1) +
  plot_theme +
  labs(x = NULL, y = NULL, title = "GSE237718 unfiltered QC metrics by sample")
ggsave(file.path(fig_dir, "01_qc_violin_by_sample_unfiltered.pdf"), p_sample, width = 18, height = 16)

p_group <- ggplot(qc_long, aes(group, value, fill = group)) +
  geom_violin(scale = "width", linewidth = 0.15, outlier.shape = NA) +
  facet_wrap(~ metric, scales = "free_y", ncol = 2) +
  plot_theme +
  theme(legend.position = "none") +
  labs(x = NULL, y = NULL, title = "GSE237718 unfiltered QC metrics by group")
ggsave(file.path(fig_dir, "01_qc_violin_by_group_unfiltered.pdf"), p_group, width = 12, height = 10)

p_scatter <- ggplot(cell_qc_table, aes(nCount_RNA, nFeature_RNA, color = percent.mt)) +
  geom_point(size = 0.1, alpha = 0.25) +
  scale_x_log10() +
  scale_color_viridis_c(option = "magma") +
  facet_wrap(~ group) +
  theme_bw(base_size = 10) +
  labs(title = "nCount_RNA vs nFeature_RNA before filtering")
ggsave(file.path(fig_dir, "01_qc_scatter_counts_features_unfiltered.pdf"), p_scatter, width = 12, height = 8)