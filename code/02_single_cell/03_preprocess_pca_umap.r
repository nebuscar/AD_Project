########## 0. params ##########

library(Seurat)
library(tidyverse)
library(patchwork)

setwd("~/Projects/AD_Project")

params <- list(
    project = "GSE237718",

    input_rds = "data/processed/02_qc_filter/GSE237718_merged_qc_filtered.rds",

    fig_dir = "results/figs/03_preprocess_pca_umap",
    rds_dir = "data/processed/03_preprocess_pca_umap",

    nfeatures = 3000,
    npcs = 50,
    dims_use = 1:30,
    resolution = 0.6
)

dir.create(params$fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$rds_dir, recursive = TRUE, showWarnings = FALSE)


########## 1. read_qc_filtered_object ##########

seu <- readRDS(params$input_rds)

DefaultAssay(seu) <- "RNA"

message(sprintf(
    "Loaded QC-filtered object: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))


########## 2. normalize_log1p ##########

seu <- NormalizeData(
    object = seu,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = TRUE
)


########## 3. find_variable_features ##########

seu <- FindVariableFeatures(
    object = seu,
    selection.method = "vst",
    nfeatures = params$nfeatures,
    verbose = TRUE
)

p_variable <- VariableFeaturePlot(seu)

ggsave(
    file.path(params$fig_dir, "03_variable_features.pdf"),
    plot = p_variable,
    width = 7,
    height = 5,
    limitsize = FALSE
)


########## 4. scale_data ##########

seu <- ScaleData(
    object = seu,
    features = VariableFeatures(seu),
    verbose = TRUE
)


########## 5. run_pca ##########

seu <- RunPCA(
    object = seu,
    features = VariableFeatures(seu),
    npcs = params$npcs,
    verbose = TRUE
)

p_elbow <- ElbowPlot(
    seu,
    ndims = params$npcs
)

ggsave(
    file.path(params$fig_dir, "03_pca_elbowplot.pdf"),
    plot = p_elbow,
    width = 6,
    height = 4,
    limitsize = FALSE
)


########## 6. find_neighbors_and_clusters ##########

seu <- FindNeighbors(
    object = seu,
    reduction = "pca",
    dims = params$dims_use,
    verbose = TRUE
)

seu <- FindClusters(
    object = seu,
    resolution = params$resolution,
    verbose = TRUE
)

cluster_col <- paste0("RNA_snn_res.", params$resolution)

if (!cluster_col %in% colnames(seu@meta.data)) {
    cluster_col <- grep(
        "^RNA_snn_res\\.",
        colnames(seu@meta.data),
        value = TRUE
    )[1]
}

message(sprintf("Using cluster column: %s", cluster_col))


########## 7. run_umap ##########

seu <- RunUMAP(
    object = seu,
    reduction = "pca",
    dims = params$dims_use,
    umap.method = "uwot",
    metric = "cosine",
    verbose = TRUE
)

########## 8. plot_umap_overview_multipage ##########

umap_pdf <- file.path(params$fig_dir, "03_umap_overview_multipage.pdf")
umap_pt_size <- 1.0
umap_raster_dpi <- c(1500, 1500)

theme_umap_clean <- theme_classic(base_size = 13) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid = element_blank()
    )

umap_pages <- list(
    list(group_by = cluster_col, title = "8-1 UMAP clusters", label = TRUE, no_legend = TRUE),
    list(group_by = "sample_title", title = "8-2 UMAP by sample", label = FALSE, no_legend = FALSE),
    list(group_by = "group", title = "8-3 UMAP by group", label = FALSE, no_legend = FALSE),
    list(group_by = "Diagnosis", title = "8-4 UMAP by Diagnosis", label = FALSE, no_legend = FALSE),
    list(group_by = "qc_watch_sample", title = "8-5 UMAP: GEX_60R highlight", label = FALSE, no_legend = FALSE)
)

pdf(umap_pdf, width = 11, height = 8)

for (x in umap_pages) {
    p <- DimPlot(
        seu,
        reduction = "umap",
        group.by = x$group_by,
        label = x$label,
        repel = x$label,
        pt.size = umap_pt_size,
        raster = TRUE,
        raster.dpi = umap_raster_dpi
    ) +
        ggtitle(x$title) +
        theme_umap_clean

    if (x$no_legend) {
        p <- p + NoLegend()
    }

    print(p)
}
dev.off()
message(sprintf("UMAP overview saved: %s", umap_pdf))

########## 9. plot_cluster_qc_violin ##########

p_cluster_qc <- VlnPlot(
    seu,
    features = c(
        "nCount_RNA",
        "nFeature_RNA",
        "percent.mt"
    ),
    group.by = cluster_col,
    pt.size = 0,
    ncol = 1,
    layer = "counts",
    raster = FALSE
) &
    theme_bw(base_size = 10) &
    theme(
        axis.text.x = element_text(
            angle = 90,
            hjust = 1,
            vjust = 0.5
        ),
        legend.position = "none"
    )

ggsave(
    file.path(params$fig_dir, "03_cluster_qc_violin_res0.6.pdf"),
    plot = p_cluster_qc,
    width = 10,
    height = 9,
    limitsize = FALSE
)


########## 10. save_preprocessed_object ##########

saveRDS(
    seu,
    file.path(params$rds_dir, "GSE237718_qc_filtered_preprocessed_pca_umap.rds"),
    compress = FALSE
)

message(sprintf(
    "Preprocessed object saved: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))

########## 11. dotplot ##########
marker_dotplot_pdf <- file.path(
    params$fig_dir,
    "03_marker_dotplot_by_cluster.pdf"
)

pdf(
    file = marker_dotplot_pdf,
    width = 14,
    height = 8,
    family = "sans"
)

print(tmp)

dev.off()

message(sprintf("Marker dotplot saved: %s", marker_dotplot_pdf))