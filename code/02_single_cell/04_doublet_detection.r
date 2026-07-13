########## 0. params ##########

library(Seurat)
library(tidyverse)
library(scDblFinder)
library(SingleCellExperiment)
library(BiocParallel)
library(patchwork)

setwd("~/Projects/AD_Project")

params <- list(
    project = "GSE237718",

    input_rds = "data/processed/03_preprocess_pca_umap/GSE237718_qc_filtered_preprocessed_pca_umap.rds",

    fig_dir = "results/figs/04_doublet_detection",
    table_dir = "results/tables/04_doublet_detection",
    rds_dir = "data/processed/04_doublet_detection"
)

dir.create(params$fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$rds_dir, recursive = TRUE, showWarnings = FALSE)


########## 1. read_preprocessed_object ##########

seu <- readRDS(params$input_rds)

DefaultAssay(seu) <- "RNA"

message(sprintf(
    "Loaded preprocessed object: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))


########## 2. build_counts_only_sce ##########

counts_mat <- GetAssayData(
    seu,
    assay = "RNA",
    layer = "counts"
)

sce <- SingleCellExperiment(
    assays = list(
        counts = counts_mat
    )
)

colData(sce)$sample_for_doublet <- seu$sample_title

message(sprintf(
    "Built counts-only SCE: %s nuclei, %s genes",
    format(ncol(sce), big.mark = ","),
    format(nrow(sce), big.mark = ",")
))


########## 3. run_scdblfinder ##########

bp <- SerialParam()

sce <- scDblFinder(
    sce,
    samples = "sample_for_doublet",
    BPPARAM = bp
)


########## 4. add_doublet_metadata ##########

seu$doublet_score <- sce$scDblFinder.score
seu$doublet_class <- sce$scDblFinder.class

doublet_summary <- seu@meta.data %>%
    dplyr::count(doublet_class) %>%
    mutate(percent = n / sum(n) * 100)

print(doublet_summary)

write.csv(
    doublet_summary,
    file.path(params$table_dir, "04_doublet_summary_global.csv"),
    row.names = FALSE
)


########## 5. summarize_doublet_by_sample ##########

doublet_summary_by_sample <- seu@meta.data %>%
    dplyr::count(sample_title, doublet_class) %>%
    group_by(sample_title) %>%
    mutate(
        total = sum(n),
        percent = n / total * 100
    ) %>%
    ungroup()

write.csv(
    doublet_summary_by_sample,
    file.path(params$table_dir, "04_doublet_summary_by_sample.csv"),
    row.names = FALSE
)

doublet_rate_by_sample <- doublet_summary_by_sample %>%
    filter(doublet_class == "doublet") %>%
    arrange(desc(percent))

print(doublet_rate_by_sample)


########## 6. plot_doublet_umap ##########

doublet_umap_pdf <- file.path(params$fig_dir, "04_doublet_umap_multipage.pdf")

umap_pt_size <- 1.0

theme_umap_clean <- theme_classic(base_size = 13) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid = element_blank()
    )

pdf(doublet_umap_pdf, width = 11, height = 8)

p <- DimPlot(
    seu,
    reduction = "umap",
    group.by = "doublet_class",
    pt.size = umap_pt_size,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("UMAP: scDblFinder class") +
    theme_umap_clean

print(p)

p <- FeaturePlot(
    seu,
    reduction = "umap",
    features = "doublet_score",
    pt.size = umap_pt_size,
    raster = TRUE,
    raster.dpi = c(1500, 1500),
    order = TRUE
) +
    ggtitle("UMAP: doublet score") +
    theme_umap_clean

print(p)

dev.off()

message(sprintf("Saved: %s", doublet_umap_pdf))


########## 7. plot_doublet_rate ##########

p <- ggplot(
    doublet_rate_by_sample,
    aes(
        x = reorder(sample_title, percent),
        y = percent
    )
) +
    geom_col() +
    coord_flip() +
    theme_bw(base_size = 11) +
    labs(
        title = "Doublet rate by sample",
        x = NULL,
        y = "Percent"
    )

ggsave(
    file.path(params$fig_dir, "04_doublet_rate_by_sample.pdf"),
    plot = p,
    width = 8,
    height = 10,
    limitsize = FALSE
)


########## 8. save_object ##########

saveRDS(
    seu,
    file.path(params$rds_dir, "GSE237718_with_doublet_flags.rds"),
    compress = FALSE
)

########## 9. remove_doublets ##########

seu_singlet <- subset(
    seu,
    subset = doublet_class == "singlet"
)

message(sprintf(
    "Singlets: %s / %s (%.2f%%)",
    format(ncol(seu_singlet), big.mark = ","),
    format(ncol(seu), big.mark = ","),
    ncol(seu_singlet) / ncol(seu) * 100
))

saveRDS(
    seu_singlet,
    file.path(params$rds_dir, "GSE237718_singlet.rds"),
    compress = FALSE
)