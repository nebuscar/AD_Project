########## 0. params ##########

library(Seurat)
library(tidyverse)
library(patchwork)

setwd("~/Projects/AD_Project")

source("utils/markers_for_anno.R")

params <- list(
    project = "GSE237718",

    input_rds = "data/processed/05_reprocess_singlet_pca_umap/GSE237718_singlet_preprocessed_pca_umap.rds",

    fig_dir = "results/figs/06_cluster_annotation",
    table_dir = "results/tables/06_cluster_annotation",
    rds_dir = "data/processed/06_cluster_annotation"
)

dir.create(params$fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$rds_dir, recursive = TRUE, showWarnings = FALSE)

########## 1. read_singlet_reprocessed_object ##########

seu <- readRDS(params$input_rds)

DefaultAssay(seu) <- "RNA"

cluster_col <- grep(
    "^RNA_snn_res\\.",
    colnames(seu@meta.data),
    value = TRUE
)

cluster_col <- cluster_col[length(cluster_col)]

message(sprintf("Using cluster column: %s", cluster_col))

message(sprintf(
    "Loaded singlet reprocessed object: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))

########## 2. prepare_marker_list ##########

marker_list_use <- lapply(
    marker_list,
    function(genes) {
        intersect(genes, rownames(seu))
    }
)

marker_list_use <- marker_list_use[lengths(marker_list_use) > 0]

marker_summary <- tibble(
    cell_type = names(marker_list_use),
    n_markers = lengths(marker_list_use),
    markers = sapply(marker_list_use, paste, collapse = ", ")
)

write.csv(
    marker_summary,
    file.path(params$table_dir, "06_marker_list_used.csv"),
    row.names = FALSE
)

print(marker_summary)

########## 3. plot_marker_dotplot_by_celltype ##########

marker_dotplot_pdf <- file.path(
    params$fig_dir,
    "06_marker_dotplot_by_celltype.pdf"
)

pdf(
    file = marker_dotplot_pdf,
    width = 12,
    height = 7,
    family = "sans"
)

for (cell_type in names(marker_list_use)) {
    genes_use <- marker_list_use[[cell_type]]

    p <- DotPlot(
        seu,
        features = genes_use,
        group.by = cluster_col
    ) +
        RotatedAxis() +
        ggtitle(paste0("3-1 Marker dotplot: ", cell_type)) +
        theme_bw(base_size = 11) +
        theme(
            plot.title = element_text(hjust = 0.5, face = "bold"),
            axis.text.x = element_text(angle = 45, hjust = 1)
        )

    print(p)
}

dev.off()

message(sprintf("Marker dotplot saved: %s", marker_dotplot_pdf))