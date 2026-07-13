########## 0. params ##########

library(Seurat)
library(tidyverse)
library(patchwork)

setwd("~/Projects/AD_Project")

params <- list(
    project = "GSE237718",

    input_rds = "data/processed/04_doublet_detection/GSE237718_singlet.rds",

    fig_dir = "results/figs/05_reprocess_singlet_pca_umap",
    table_dir = "results/tables/05_reprocess_singlet_pca_umap",
    rds_dir = "data/processed/05_reprocess_singlet_pca_umap",

    nfeatures = 3000,
    npcs = 50,
    dims_use = 1:30,
    resolution = 0.6
)

dir.create(params$fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$rds_dir, recursive = TRUE, showWarnings = FALSE)


########## 1. read_singlet_object ##########

seu <- readRDS(params$input_rds)

DefaultAssay(seu) <- "RNA"

message(sprintf(
    "Loaded singlet object: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))


########## 2. clean_previous_reductions ##########

seu@reductions <- list()
seu@graphs <- list()
seu@neighbors <- list()
seu[["RNA"]]@layers$scale.data <- NULL

message("Removed previous reductions, graphs, and neighbors.")


########## 3. normalize_log1p ##########

seu <- NormalizeData(
    object = seu,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = TRUE
)


########## 4. find_variable_features ##########

seu <- FindVariableFeatures(
    object = seu,
    selection.method = "vst",
    nfeatures = params$nfeatures,
    verbose = TRUE
)

########## 5. scale_data ##########

seu <- ScaleData(
    object = seu,
    features = VariableFeatures(seu),
    verbose = TRUE
)


########## 6. run_pca ##########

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
    file.path(params$fig_dir, "05_pca_elbowplot.pdf"),
    plot = p_elbow,
    width = 6,
    height = 4,
    limitsize = FALSE
)


########## 7. find_neighbors_and_clusters ##########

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


########## 8. run_umap ##########

seu <- RunUMAP(
    object = seu,
    reduction = "pca",
    dims = params$dims_use,
    umap.method = "uwot",
    metric = "cosine",
    verbose = TRUE
)


########## 9. plot_umap_overview_multipage ##########

umap_pdf <- file.path(params$fig_dir, "05_umap_overview_multipage.pdf")
umap_pt_size <- 1.0
umap_raster_dpi <- c(1500, 1500)

theme_umap_clean <- theme_classic(base_size = 13) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid = element_blank()
    )

umap_pages <- list(
    list(group_by = cluster_col, title = "9-1 UMAP clusters", label = TRUE, no_legend = TRUE),
    list(group_by = "sample_title", title = "9-2 UMAP by sample", label = FALSE, no_legend = FALSE),
    list(group_by = "group", title = "9-3 UMAP by group", label = FALSE, no_legend = FALSE),
    list(group_by = "Diagnosis", title = "9-4 UMAP by Diagnosis", label = FALSE, no_legend = FALSE),
    list(group_by = "doublet_class", title = "9-5 UMAP by doublet class", label = FALSE, no_legend = FALSE)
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


########## 10. plot_cluster_qc_violin ##########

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
    file.path(params$fig_dir, "05_cluster_qc_violin_res0.6.pdf"),
    plot = p_cluster_qc,
    width = 10,
    height = 9,
    limitsize = FALSE
)


########## 11. summarize_cluster_composition ##########

cluster_sample_summary <- seu@meta.data %>%
    dplyr::count(
        cluster = .data[[cluster_col]],
        sample_title
    ) %>%
    dplyr::group_by(cluster) %>%
    dplyr::mutate(
        cluster_total = sum(n),
        percent_in_cluster = n / cluster_total * 100
    ) %>%
    dplyr::ungroup()

cluster_diagnosis_summary <- seu@meta.data %>%
    dplyr::count(
        cluster = .data[[cluster_col]],
        Diagnosis
    ) %>%
    dplyr::group_by(cluster) %>%
    dplyr::mutate(
        cluster_total = sum(n),
        percent_in_cluster = n / cluster_total * 100
    ) %>%
    dplyr::ungroup()

write.csv(
    cluster_sample_summary,
    file.path(params$table_dir, "05_cluster_sample_composition.csv"),
    row.names = FALSE
)

write.csv(
    cluster_diagnosis_summary,
    file.path(params$table_dir, "05_cluster_diagnosis_composition.csv"),
    row.names = FALSE
)


########## 12. marker_dotplot ##########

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

marker_genes <- intersect(marker_genes, rownames(seu))

p_marker <- DotPlot(
    seu,
    features = marker_genes,
    group.by = cluster_col
) +
    RotatedAxis() +
    ggtitle("12-1 Marker dotplot by cluster") +
    theme_bw(base_size = 11) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold")
    )

ggsave(
    file.path(params$fig_dir, "05_marker_dotplot_by_cluster.pdf"),
    plot = p_marker,
    width = 14,
    height = 8,
    limitsize = FALSE
)


########## 13. save_singlet_reprocessed_object ##########

saveRDS(
    seu,
    file.path(params$rds_dir, "GSE237718_singlet_preprocessed_pca_umap.rds"),
    compress = FALSE
)

message(sprintf(
    "Singlet reprocessed object saved: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))

message("05_reprocess_singlet_pca_umap finished.")