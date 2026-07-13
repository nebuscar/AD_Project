########## 0. params ##########

library(Seurat)
library(tidyverse)
library(harmony)
library(patchwork)

setwd("~/Projects/AD_Project")

params <- list(
    input_rds = "data/processed/05_reprocess_singlet_pca_umap/GSE237718_singlet_preprocessed_pca_umap.rds",
    fig_dir = "results/figs/05b_harmony_test",
    rds_dir = "data/processed/05b_harmony_test",
    dims_use = 1:30,
    resolution = 0.6
)

dir.create(params$fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$rds_dir, recursive = TRUE, showWarnings = FALSE)


########## 1. read_object ##########

seu <- readRDS(params$input_rds)

DefaultAssay(seu) <- "RNA"

message(sprintf(
    "Loaded object: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))


########## 2. run_harmony_by_sample ##########

seu <- RunHarmony(
    object = seu,
    group.by.vars = "sample_title",
    reduction.use = "pca",
    dims.use = params$dims_use,
    reduction.save = "harmony"
)

seu <- FindNeighbors(
    seu,
    reduction = "harmony",
    dims = params$dims_use,
    graph.name = c("harmony_nn", "harmony_snn")
)

seu <- FindClusters(
    seu,
    graph.name = "harmony_snn",
    resolution = params$resolution
)

seu <- RunUMAP(
    seu,
    reduction = "harmony",
    dims = params$dims_use,
    reduction.name = "umap_harmony",
    reduction.key = "UMAPHARMONY_"
)

message("Available reductions:")
print(Reductions(seu))

message("Available graphs:")
print(names(seu@graphs))

message("Available clustering columns:")
print(grep("res", colnames(seu@meta.data), value = TRUE))


########## 3. plot_harmony_umap ##########

cluster_col <- grep(
    "^harmony_snn_res\\.",
    colnames(seu@meta.data),
    value = TRUE
)

cluster_col <- cluster_col[length(cluster_col)]

stopifnot(length(cluster_col) == 1)

message(sprintf("Using Harmony cluster column: %s", cluster_col))

theme_umap_clean <- theme_classic(base_size = 13) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid = element_blank()
    )

pdf(
    file = file.path(params$fig_dir, "05b_harmony_umap_overview.pdf"),
    width = 11,
    height = 8
)

p <- DimPlot(
    seu,
    reduction = "umap_harmony",
    group.by = cluster_col,
    label = TRUE,
    repel = TRUE,
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("3-1 Harmony UMAP clusters") +
    theme_umap_clean +
    NoLegend()

print(p)

p <- DimPlot(
    seu,
    reduction = "umap_harmony",
    group.by = "sample_title",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("3-2 Harmony UMAP by sample") +
    theme_umap_clean

print(p)

p <- DimPlot(
    seu,
    reduction = "umap_harmony",
    group.by = "Diagnosis",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("3-3 Harmony UMAP by Diagnosis") +
    theme_umap_clean

print(p)

p <- DimPlot(
    seu,
    reduction = "umap_harmony",
    group.by = "group",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("3-4 Harmony UMAP by group") +
    theme_umap_clean

print(p)

dev.off()

message(sprintf(
    "Harmony UMAP overview saved: %s",
    file.path(params$fig_dir, "05b_harmony_umap_overview.pdf")
))


########## 4. plot_harmony_marker_dotplot ##########

marker_genes <- c(
    "RBFOX3", "SYT1", "SNAP25",
    "SLC17A7", "GAD1", "GAD2",
    "AQP4", "GFAP",
    "MBP", "PLP1", "MOG",
    "PDGFRA", "VCAN",
    "P2RY12", "CX3CR1", "C3",
    "CLDN5", "FLT1", "VWF",
    "HBB", "HBA1", "HBA2"
)

marker_genes <- intersect(
    marker_genes,
    rownames(seu)
)

marker_dotplot_pdf <- file.path(
    params$fig_dir,
    "05b_harmony_marker_dotplot_by_cluster.pdf"
)

p_marker <- DotPlot(
    seu,
    features = marker_genes,
    group.by = cluster_col
) +
    RotatedAxis() +
    ggtitle("4-1 Harmony marker dotplot by cluster") +
    theme_bw(base_size = 10) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1)
    )

ggsave(
    marker_dotplot_pdf,
    plot = p_marker,
    width = 18,
    height = 9,
    limitsize = FALSE
)

message(sprintf("Harmony marker dotplot saved: %s", marker_dotplot_pdf))


########## 5. plot_harmony_cluster_qc_violin ##########

qc_violin_pdf <- file.path(
    params$fig_dir,
    "05b_harmony_cluster_qc_violin_res0.6.pdf"
)

p_qc <- VlnPlot(
    seu,
    features = c(
        "nCount_RNA",
        "nFeature_RNA",
        "percent.mt"
    ),
    group.by = cluster_col,
    pt.size = 0,
    ncol = 1,
    layer = "counts"
) +
    theme_bw(base_size = 10) +
    theme(
        axis.text.x = element_text(
            angle = 90,
            hjust = 1,
            vjust = 0.5,
            size = 6
        ),
        legend.position = "none"
    )

ggsave(
    qc_violin_pdf,
    plot = p_qc,
    width = 14,
    height = 10,
    limitsize = FALSE
)

message(sprintf("Harmony cluster QC violin saved: %s", qc_violin_pdf))


########## 6. save_harmony_object ##########

saveRDS(
    seu,
    file.path(params$rds_dir, "GSE237718_singlet_harmony_test.rds"),
    compress = FALSE
)

message(sprintf(
    "Harmony object saved: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))

message("05b_harmony_test finished.")