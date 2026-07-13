########## 0. params ##########

library(Seurat)
library(tidyverse)
library(patchwork)

setwd("~/Projects/AD_Project")

source("/home/nizhu/Projects/AD_Project/utils/markers_for_anno.R")

params <- list(
    input_rds = "data/processed/05b_harmony_test/GSE237718_singlet_harmony_test.rds",
    fig_dir = "results/figs/06_cluster_annotation_harmony",
    table_dir = "results/tables/06_cluster_annotation_harmony",
    rds_dir = "data/processed/06_cluster_annotation_harmony",
    cluster_col = "harmony_snn_res.0.6"
)

dir.create(params$fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$rds_dir, recursive = TRUE, showWarnings = FALSE)


########## 1. read_harmony_object ##########

seu <- readRDS(params$input_rds)

DefaultAssay(seu) <- "RNA"

stopifnot(params$cluster_col %in% colnames(seu@meta.data))

message(sprintf(
    "Loaded Harmony object: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))

message(sprintf("Using cluster column: %s", params$cluster_col))


########## 2. add_qc_note ##########

remove_candidate_clusters <- c(
    "33", "35"
)

doublet_like_watch_clusters <- c(
    "31"
)

mt_or_low_quality_watch_clusters <- c(
    "8", "21", "27", "28"
)

small_or_bridge_watch_clusters <- c(
    "25", "26", "34", "36"
)

watch_clusters <- c(
    remove_candidate_clusters,
    doublet_like_watch_clusters,
    mt_or_low_quality_watch_clusters,
    small_or_bridge_watch_clusters
)

cluster_id <- as.character(seu[[params$cluster_col]][, 1])

seu$qc_note <- dplyr::case_when(
    cluster_id %in% remove_candidate_clusters ~ "remove_candidate",
    cluster_id %in% doublet_like_watch_clusters ~ "doublet_like_watch",
    cluster_id %in% mt_or_low_quality_watch_clusters ~ "mt_or_low_quality_watch",
    cluster_id %in% small_or_bridge_watch_clusters ~ "small_or_bridge_watch",
    TRUE ~ "keep"
)

seu$qc_note <- factor(
    seu$qc_note,
    levels = c(
        "keep",
        "mt_or_low_quality_watch",
        "small_or_bridge_watch",
        "doublet_like_watch",
        "remove_candidate"
    )
)

message("QC note summary:")
print(table(seu$qc_note))


########## 3. fix_metadata_gene_name_conflict ##########

stopifnot(exists("marker_list"))

if ("APOE" %in% colnames(seu@meta.data)) {
    colnames(seu@meta.data)[
        colnames(seu@meta.data) == "APOE"
    ] <- "APOE_genotype"
}

conflict_genes <- intersect(
    unique(unlist(marker_list)),
    colnames(seu@meta.data)
)

if (length(conflict_genes) > 0) {
    message(
        "Warning: marker genes also found in metadata: ",
        paste(conflict_genes, collapse = ", ")
    )
}


########## 4. prepare_marker_list ##########

marker_list_use <- lapply(
    marker_list,
    function(genes) {
        intersect(genes, rownames(seu))
    }
)

marker_list_use <- marker_list_use[lengths(marker_list_use) > 0]

stopifnot(length(marker_list_use) > 0)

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

message("Marker groups used:")
print(marker_summary)


########## 5. plot_umap_qc_note ##########

theme_umap_clean <- theme_classic(base_size = 13) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid = element_blank()
    )

umap_pdf <- file.path(
    params$fig_dir,
    "06_harmony_umap_annotation_overview.pdf"
)

pdf(
    file = umap_pdf,
    width = 11,
    height = 8
)

p <- DimPlot(
    seu,
    reduction = "umap_harmony",
    group.by = params$cluster_col,
    label = TRUE,
    repel = TRUE,
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("5-1 Harmony UMAP clusters") +
    theme_umap_clean +
    NoLegend()

print(p)

p <- DimPlot(
    seu,
    reduction = "umap_harmony",
    group.by = "qc_note",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("5-2 Harmony UMAP: qc_note") +
    theme_umap_clean

print(p)

p <- DimPlot(
    seu,
    reduction = "umap_harmony",
    group.by = "sample_title",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("5-3 Harmony UMAP by sample") +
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
    ggtitle("5-4 Harmony UMAP by Diagnosis") +
    theme_umap_clean

print(p)

dev.off()

message(sprintf("Harmony annotation UMAP saved: %s", umap_pdf))


########## 6. plot_marker_dotplot_by_celltype ##########

marker_dotplot_pdf <- file.path(
    params$fig_dir,
    "06_marker_dotplot_by_celltype_harmony.pdf"
)

pdf(
    file = marker_dotplot_pdf,
    width = 12,
    height = 7,
    family = "sans",
    onefile = TRUE
)

for (cell_type in names(marker_list_use)) {
    genes_use <- marker_list_use[[cell_type]]

    if (length(genes_use) == 0) {
        next
    }

    p <- DotPlot(
        seu,
        features = genes_use,
        group.by = params$cluster_col
    ) +
        RotatedAxis() +
        ggtitle(paste0("6-1 Marker dotplot: ", cell_type)) +
        theme_bw(base_size = 11) +
        theme(
            plot.title = element_text(hjust = 0.5, face = "bold"),
            axis.text.x = element_text(angle = 45, hjust = 1)
        )

    print(p)
}

dev.off()

message(sprintf("Marker dotplot saved: %s", marker_dotplot_pdf))


########## 7. summarize_cluster_composition ##########

cluster_sample_composition <- seu@meta.data |>
    dplyr::count(
        cluster = .data[[params$cluster_col]],
        sample_title,
        name = "n"
    ) |>
    dplyr::group_by(cluster) |>
    dplyr::mutate(
        total_cluster = sum(n),
        percent_in_cluster = n / total_cluster * 100
    ) |>
    dplyr::ungroup() |>
    dplyr::arrange(cluster, desc(percent_in_cluster))

write.csv(
    cluster_sample_composition,
    file.path(params$table_dir, "06_cluster_sample_composition.csv"),
    row.names = FALSE
)

cluster_diagnosis_composition <- seu@meta.data |>
    dplyr::count(
        cluster = .data[[params$cluster_col]],
        Diagnosis,
        name = "n"
    ) |>
    dplyr::group_by(cluster) |>
    dplyr::mutate(
        total_cluster = sum(n),
        percent_in_cluster = n / total_cluster * 100
    ) |>
    dplyr::ungroup() |>
    dplyr::arrange(cluster, desc(percent_in_cluster))

write.csv(
    cluster_diagnosis_composition,
    file.path(params$table_dir, "06_cluster_diagnosis_composition.csv"),
    row.names = FALSE
)

cluster_group_composition <- seu@meta.data |>
    dplyr::count(
        cluster = .data[[params$cluster_col]],
        group,
        name = "n"
    ) |>
    dplyr::group_by(cluster) |>
    dplyr::mutate(
        total_cluster = sum(n),
        percent_in_cluster = n / total_cluster * 100
    ) |>
    dplyr::ungroup() |>
    dplyr::arrange(cluster, desc(percent_in_cluster))

write.csv(
    cluster_group_composition,
    file.path(params$table_dir, "06_cluster_group_composition.csv"),
    row.names = FALSE
)


########## 8. summarize_cluster_qc ##########

cluster_qc_summary <- seu@meta.data |>
    dplyr::group_by(
        cluster = .data[[params$cluster_col]],
        qc_note
    ) |>
    dplyr::summarise(
        n_cells = dplyr::n(),
        median_nCount_RNA = median(nCount_RNA),
        median_nFeature_RNA = median(nFeature_RNA),
        median_percent_mt = median(percent.mt),
        .groups = "drop"
    ) |>
    dplyr::arrange(cluster)

write.csv(
    cluster_qc_summary,
    file.path(params$table_dir, "06_cluster_qc_summary.csv"),
    row.names = FALSE
)

print(cluster_qc_summary)


########## 9. create_initial_annotation_table ##########

clusters <- sort(
    unique(as.character(seu[[params$cluster_col]][, 1])),
    method = "radix"
)

cluster_annotation <- tibble(
    cluster = clusters,
    cell_type_major = NA_character_,
    cell_type_sub = NA_character_,
    confidence = NA_character_,
    qc_note = dplyr::case_when(
        clusters %in% remove_candidate_clusters ~ "remove_candidate",
        clusters %in% doublet_like_watch_clusters ~ "doublet_like_watch",
        clusters %in% mt_or_low_quality_watch_clusters ~ "mt_or_low_quality_watch",
        clusters %in% small_or_bridge_watch_clusters ~ "small_or_bridge_watch",
        TRUE ~ "keep"
    ),
    annotation_note = dplyr::case_when(
        clusters %in% remove_candidate_clusters ~ "small cluster with high complexity and/or sample bias; consider removal after marker review",
        clusters %in% doublet_like_watch_clusters ~ "high nCount/nFeature; possible residual doublet-like cluster",
        clusters %in% mt_or_low_quality_watch_clusters ~ "bridge or low-quality-like cluster; review marker specificity and percent.mt",
        clusters %in% small_or_bridge_watch_clusters ~ "small or bridge-like cluster; review sample composition and marker identity",
        TRUE ~ NA_character_
    )
)

write.csv(
    cluster_annotation,
    file.path(params$table_dir, "06_cluster_annotation_template.csv"),
    row.names = FALSE
)

message("Annotation template exported. Please manually fill cell_type_major / cell_type_sub / confidence.")


########## 10. save_annotation_ready_object ##########

saveRDS(
    seu,
    file.path(params$rds_dir, "GSE237718_harmony_annotation_ready.rds"),
    compress = FALSE
)

message(sprintf(
    "Annotation-ready Harmony object saved: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))

message("06_cluster_annotation_harmony finished.")