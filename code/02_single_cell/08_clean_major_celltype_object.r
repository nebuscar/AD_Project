########## 0. params ##########

library(Seurat)
library(tidyverse)
library(patchwork)

setwd("~/Projects/AD_Project")

params <- list(
    input_rds = "data/processed/07_major_celltype_annotation_harmony/GSE237718_harmony_manual_major_celltype.rds",
    fig_dir = "results/figs/08_clean_major_celltype_object",
    table_dir = "results/tables/08_clean_major_celltype_object",
    rds_dir = "data/processed/08_clean_major_celltype_object",
    cluster_col = "harmony_snn_res.0.6",
    clean_cluster_col = "harmony_clean_snn_res.0.6",
    dims_use = 1:30,
    resolution = 0.6
)

dir.create(params$fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$rds_dir, recursive = TRUE, showWarnings = FALSE)


########## 1. read_manual_annotated_object ##########

seu <- readRDS(params$input_rds)

DefaultAssay(seu) <- "RNA"

stopifnot(
    params$cluster_col %in% colnames(seu@meta.data),
    "manual_major_celltype" %in% colnames(seu@meta.data),
    "manual_annotation_confidence" %in% colnames(seu@meta.data),
    "qc_note" %in% colnames(seu@meta.data),
    "harmony" %in% Reductions(seu)
)

message(sprintf(
    "Loaded manual-annotated object: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))


########## 2. mark_cells_for_removal ##########

bad_clusters <- c(
    "21", "25", "31"
)

seu$clean_status <- ifelse(
    as.character(seu[[params$cluster_col]][, 1]) %in% bad_clusters,
    "remove_uncertain",
    "keep"
)

clean_status_summary <- seu@meta.data |>
    dplyr::count(
        clean_status,
        name = "n_cells"
    ) |>
    dplyr::mutate(
        percent = n_cells / sum(n_cells) * 100
    )

write.csv(
    clean_status_summary,
    file.path(params$table_dir, "08_clean_status_summary.csv"),
    row.names = FALSE
)

print(clean_status_summary)

removed_cluster_summary <- seu@meta.data |>
    dplyr::filter(clean_status == "remove_uncertain") |>
    dplyr::count(
        cluster = .data[[params$cluster_col]],
        manual_major_celltype,
        qc_note,
        manual_annotation_confidence,
        name = "n_cells"
    ) |>
    dplyr::arrange(cluster)

write.csv(
    removed_cluster_summary,
    file.path(params$table_dir, "08_removed_cluster_summary.csv"),
    row.names = FALSE
)

print(removed_cluster_summary)


########## 3. subset_clean_object ##########

seu_clean <- subset(
    seu,
    subset = clean_status == "keep"
)

message(sprintf(
    "Clean object retained: %s / %s nuclei (%.2f%%)",
    format(ncol(seu_clean), big.mark = ","),
    format(ncol(seu), big.mark = ","),
    ncol(seu_clean) / ncol(seu) * 100
))

seu_clean$clean_status <- "keep"


########## 4. rerun_neighbors_clusters_umap ##########

seu_clean <- FindNeighbors(
    seu_clean,
    reduction = "harmony",
    dims = params$dims_use,
    graph.name = c(
        "harmony_clean_nn",
        "harmony_clean_snn"
    )
)

seu_clean <- FindClusters(
    seu_clean,
    graph.name = "harmony_clean_snn",
    resolution = params$resolution
)

stopifnot(params$clean_cluster_col %in% colnames(seu_clean@meta.data))

seu_clean <- RunUMAP(
    seu_clean,
    reduction = "harmony",
    dims = params$dims_use,
    reduction.name = "umap_harmony_clean",
    reduction.key = "UMAPHARMONYCLEAN_"
)

message("Available clustering columns after clean clustering:")
print(grep("res", colnames(seu_clean@meta.data), value = TRUE))


########## 5. plot_clean_umap_overview ##########

theme_umap_clean <- theme_classic(base_size = 13) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid = element_blank()
    )

clean_umap_pdf <- file.path(
    params$fig_dir,
    "08_clean_umap_overview.pdf"
)

pdf(
    file = clean_umap_pdf,
    width = 11,
    height = 8
)

p <- DimPlot(
    seu_clean,
    reduction = "umap_harmony_clean",
    group.by = "manual_major_celltype",
    label = TRUE,
    repel = TRUE,
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("5-1 Clean UMAP by manual major cell type") +
    theme_umap_clean

print(p)

p <- DimPlot(
    seu_clean,
    reduction = "umap_harmony_clean",
    group.by = params$clean_cluster_col,
    label = TRUE,
    repel = TRUE,
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("5-2 Clean UMAP by clean Harmony cluster") +
    theme_umap_clean +
    NoLegend()

print(p)

p <- DimPlot(
    seu_clean,
    reduction = "umap_harmony_clean",
    group.by = params$cluster_col,
    label = TRUE,
    repel = TRUE,
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("5-3 Clean UMAP by original Harmony cluster") +
    theme_umap_clean +
    NoLegend()

print(p)

p <- DimPlot(
    seu_clean,
    reduction = "umap_harmony_clean",
    group.by = "manual_annotation_confidence",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("5-4 Clean UMAP by annotation confidence") +
    theme_umap_clean

print(p)

p <- DimPlot(
    seu_clean,
    reduction = "umap_harmony_clean",
    group.by = "qc_note",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("5-5 Clean UMAP by qc_note") +
    theme_umap_clean

print(p)

p <- DimPlot(
    seu_clean,
    reduction = "umap_harmony_clean",
    group.by = "Diagnosis",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("5-6 Clean UMAP by Diagnosis") +
    theme_umap_clean

print(p)

p <- DimPlot(
    seu_clean,
    reduction = "umap_harmony_clean",
    group.by = "group",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("5-7 Clean UMAP by group") +
    theme_umap_clean

print(p)

p <- DimPlot(
    seu_clean,
    reduction = "umap_harmony_clean",
    group.by = "sample_title",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("5-8 Clean UMAP by sample") +
    theme_umap_clean

print(p)

dev.off()

message(sprintf("Clean UMAP overview saved: %s", clean_umap_pdf))


########## 6. plot_clean_marker_dotplot_by_major_celltype ##########

major_marker_list <- list(
    `Excitatory neuron` = c(
        "SLC17A7", "SLC17A6", "CAMK2A", "SATB2", "CUX2",
        "RORB", "THEMIS", "TLE4", "FOXP2"
    ),

    `Inhibitory neuron` = c(
        "GAD1", "GAD2", "SLC32A1", "SST", "PVALB",
        "VIP", "RELN", "LAMP5", "ADARB2"
    ),

    Oligodendrocyte = c(
        "MBP", "PLP1", "MOG", "MOBP", "MAG",
        "CNP", "CLDN11", "OPALIN", "ERMN"
    ),

    OPC = c(
        "PDGFRA", "VCAN", "CSPG4", "OLIG1", "OLIG2",
        "SOX10", "BCAN", "TNR"
    ),

    Astrocyte = c(
        "AQP4", "GFAP", "ALDH1L1", "SLC1A2", "SLC1A3",
        "GLUL", "GJA1"
    ),

    Microglia = c(
        "P2RY12", "CX3CR1", "TMEM119", "AIF1", "C1QA",
        "C1QB", "C1QC", "CSF1R", "TYROBP", "LST1"
    ),

    Vascular = c(
        "CLDN5", "FLT1", "VWF", "PECAM1", "KDR",
        "ABCB1", "ESAM", "RAMP2",
        "PDGFRB", "RGS5", "ABCC9", "KCNJ8",
        "ACTA2", "TAGLN", "MYH11", "MYL9"
    )
)

major_marker_list <- lapply(
    major_marker_list,
    function(genes) {
        intersect(genes, rownames(seu_clean))
    }
)

major_marker_list <- major_marker_list[lengths(major_marker_list) > 0]

dotplot_pdf <- file.path(
    params$fig_dir,
    "08_clean_manual_major_celltype_marker_dotplot.pdf"
)

p_dot <- DotPlot(
    seu_clean,
    features = major_marker_list,
    group.by = "manual_major_celltype"
) +
    RotatedAxis() +
    ggtitle("6-1 Marker dotplot by clean manual major cell type") +
    theme_bw(base_size = 11) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1)
    )

ggsave(
    dotplot_pdf,
    plot = p_dot,
    width = 18,
    height = 7,
    limitsize = FALSE
)

message(sprintf("Clean marker dotplot saved: %s", dotplot_pdf))


########## 7. summarize_clean_celltype_composition ##########

clean_celltype_summary <- seu_clean@meta.data |>
    dplyr::count(
        manual_major_celltype,
        name = "n_cells"
    ) |>
    dplyr::mutate(
        percent = n_cells / sum(n_cells) * 100
    ) |>
    dplyr::arrange(dplyr::desc(n_cells))

write.csv(
    clean_celltype_summary,
    file.path(params$table_dir, "08_clean_manual_major_celltype_summary.csv"),
    row.names = FALSE
)

print(clean_celltype_summary)


########## 8. summarize_clean_celltype_by_sample ##########

clean_celltype_sample <- seu_clean@meta.data |>
    dplyr::count(
        sample_title,
        manual_major_celltype,
        name = "n_cells"
    ) |>
    dplyr::group_by(sample_title) |>
    dplyr::mutate(
        total_sample = sum(n_cells),
        percent_in_sample = n_cells / total_sample * 100
    ) |>
    dplyr::ungroup()

write.csv(
    clean_celltype_sample,
    file.path(params$table_dir, "08_clean_manual_major_celltype_by_sample.csv"),
    row.names = FALSE
)


########## 9. summarize_clean_celltype_by_diagnosis ##########

clean_celltype_diagnosis <- seu_clean@meta.data |>
    dplyr::count(
        manual_major_celltype,
        Diagnosis,
        name = "n_cells"
    ) |>
    dplyr::group_by(manual_major_celltype) |>
    dplyr::mutate(
        total_celltype = sum(n_cells),
        percent_in_celltype = n_cells / total_celltype * 100
    ) |>
    dplyr::ungroup()

write.csv(
    clean_celltype_diagnosis,
    file.path(params$table_dir, "08_clean_manual_major_celltype_by_diagnosis.csv"),
    row.names = FALSE
)


########## 10. summarize_clean_celltype_by_group ##########

clean_celltype_group <- seu_clean@meta.data |>
    dplyr::count(
        manual_major_celltype,
        group,
        name = "n_cells"
    ) |>
    dplyr::group_by(manual_major_celltype) |>
    dplyr::mutate(
        total_celltype = sum(n_cells),
        percent_in_celltype = n_cells / total_celltype * 100
    ) |>
    dplyr::ungroup()

write.csv(
    clean_celltype_group,
    file.path(params$table_dir, "08_clean_manual_major_celltype_by_group.csv"),
    row.names = FALSE
)


########## 11. summarize_clean_cluster_qc ##########

clean_cluster_qc_summary <- seu_clean@meta.data |>
    dplyr::group_by(
        clean_cluster = .data[[params$clean_cluster_col]],
        manual_major_celltype,
        qc_note
    ) |>
    dplyr::summarise(
        n_cells = dplyr::n(),
        median_nCount_RNA = median(nCount_RNA),
        median_nFeature_RNA = median(nFeature_RNA),
        median_percent_mt = median(percent.mt),
        .groups = "drop"
    ) |>
    dplyr::arrange(clean_cluster)

write.csv(
    clean_cluster_qc_summary,
    file.path(params$table_dir, "08_clean_cluster_qc_summary.csv"),
    row.names = FALSE
)

print(clean_cluster_qc_summary)


########## 12. save_clean_object ##########

saveRDS(
    seu_clean,
    file.path(params$rds_dir, "GSE237718_harmony_manual_major_celltype_clean.rds"),
    compress = FALSE
)

message(sprintf(
    "Clean object saved: %s nuclei, %s genes",
    format(ncol(seu_clean), big.mark = ","),
    format(nrow(seu_clean), big.mark = ",")
))

message("08_clean_major_celltype_object finished.")