########## 0. params ##########

library(Seurat)
library(tidyverse)
library(patchwork)

setwd("~/Projects/AD_Project")

params <- list(
    input_rds = "data/processed/06_cluster_annotation_harmony/GSE237718_harmony_annotation_ready.rds",
    fig_dir = "results/figs/07_major_celltype_annotation_harmony",
    table_dir = "results/tables/07_major_celltype_annotation_harmony",
    rds_dir = "data/processed/07_major_celltype_annotation_harmony",
    cluster_col = "harmony_snn_res.0.6"
)

dir.create(params$fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$rds_dir, recursive = TRUE, showWarnings = FALSE)


########## 1. read_annotation_ready_object ##########

seu <- readRDS(params$input_rds)

DefaultAssay(seu) <- "RNA"

stopifnot(params$cluster_col %in% colnames(seu@meta.data))

message(sprintf(
    "Loaded object: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))


########## 2. define_major_celltype_markers ##########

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
        intersect(genes, rownames(seu))
    }
)

major_marker_list <- major_marker_list[lengths(major_marker_list) > 0]

stopifnot(length(major_marker_list) > 0)

marker_summary <- tibble(
    cell_type = names(major_marker_list),
    n_markers = lengths(major_marker_list),
    markers = sapply(major_marker_list, paste, collapse = ", ")
)

write.csv(
    marker_summary,
    file.path(params$table_dir, "07_major_marker_list_used.csv"),
    row.names = FALSE
)

print(marker_summary)


########## 3. calculate_module_scores ##########

for (cell_type in names(major_marker_list)) {
    score_name <- paste0(
        "score_",
        gsub("[^A-Za-z0-9]+", "_", cell_type)
    )

    seu <- AddModuleScore(
        object = seu,
        features = list(major_marker_list[[cell_type]]),
        name = score_name,
        assay = "RNA"
    )

    old_col <- paste0(score_name, "1")

    colnames(seu@meta.data)[
        colnames(seu@meta.data) == old_col
    ] <- score_name
}

score_cols <- grep(
    "^score_",
    colnames(seu@meta.data),
    value = TRUE
)

message("Module score columns:")
print(score_cols)


########## 4. summarize_cluster_scores ##########

cluster_score_summary <- seu@meta.data |>
    dplyr::group_by(
        cluster = .data[[params$cluster_col]]
    ) |>
    dplyr::summarise(
        dplyr::across(
            dplyr::all_of(score_cols),
            median
        ),
        n_cells = dplyr::n(),
        qc_note = dplyr::first(qc_note),
        .groups = "drop"
    )

write.csv(
    cluster_score_summary,
    file.path(params$table_dir, "07_cluster_major_celltype_score_wide.csv"),
    row.names = FALSE
)

cluster_score_long <- cluster_score_summary |>
    tidyr::pivot_longer(
        cols = dplyr::all_of(score_cols),
        names_to = "score_col",
        values_to = "score"
    ) |>
    dplyr::mutate(
        cell_type_major = gsub("^score_", "", score_col),
        cell_type_major = gsub("_", " ", cell_type_major)
    ) |>
    dplyr::group_by(cluster) |>
    dplyr::arrange(dplyr::desc(score), .by_group = TRUE) |>
    dplyr::mutate(rank = dplyr::row_number()) |>
    dplyr::ungroup()

write.csv(
    cluster_score_long,
    file.path(params$table_dir, "07_cluster_major_celltype_score_long.csv"),
    row.names = FALSE
)


########## 5. assign_auto_major_celltype ##########

auto_annotation <- cluster_score_long |>
    dplyr::filter(rank == 1) |>
    dplyr::select(
        cluster,
        auto_major_celltype = cell_type_major,
        auto_score = score
    ) |>
    dplyr::left_join(
        cluster_score_long |>
            dplyr::filter(rank == 2) |>
            dplyr::select(
                cluster,
                second_major_celltype = cell_type_major,
                second_score = score
            ),
        by = "cluster"
    ) |>
    dplyr::left_join(
        cluster_score_summary |>
            dplyr::select(
                cluster,
                n_cells,
                qc_note
            ),
        by = "cluster"
    ) |>
    dplyr::mutate(
        score_margin = auto_score - second_score,
        auto_confidence = dplyr::case_when(
            score_margin >= 0.25 ~ "high",
            score_margin >= 0.10 ~ "medium",
            TRUE ~ "low"
        ),
        manual_major_celltype = auto_major_celltype,
        manual_confidence = auto_confidence,
        annotation_note = NA_character_
    ) |>
    dplyr::arrange(as.numeric(as.character(cluster)))

write.csv(
    auto_annotation,
    file.path(params$table_dir, "07_cluster_auto_major_celltype_annotation.csv"),
    row.names = FALSE
)

print(auto_annotation)


########## 6. manual_curation_major_celltype ##########

manual_annotation <- auto_annotation |>
    dplyr::mutate(
        manual_major_celltype = dplyr::case_when(
            cluster %in% c("21", "25", "31") ~ "Uncertain",
            cluster %in% c("26") ~ "Vascular",
            TRUE ~ manual_major_celltype
        ),
        manual_confidence = dplyr::case_when(
            cluster %in% c("21", "25", "31") ~ "low",
            cluster %in% c("26", "33", "35", "36") ~ "low",
            cluster %in% c("8", "28", "34") ~ "medium",
            TRUE ~ manual_confidence
        ),
        annotation_note = dplyr::case_when(
            cluster == "21" ~ "weak marker score; bridge-like/low-quality watch cluster",
            cluster == "25" ~ "weak marker score; small or bridge-like watch cluster",
            cluster == "26" ~ "vascular mural/pericyte-like; Astrocyte and Vascular scores are close",
            cluster == "31" ~ "high-complexity doublet-like watch cluster; weak marker score",
            cluster == "33" ~ "small excitatory neuron-like cluster; interpret with caution",
            cluster == "35" ~ "very small excitatory neuron-like cluster; interpret with caution",
            cluster == "36" ~ "very small excitatory neuron-like cluster; interpret with caution",
            cluster == "8" ~ "excitatory neuron-like bridge cluster; mt/low-quality watch",
            cluster == "28" ~ "inhibitory neuron-like watch cluster; mt/low-quality watch",
            cluster == "34" ~ "microglia-like small/bridge watch cluster",
            TRUE ~ annotation_note
        )
    )

write.csv(
    manual_annotation,
    file.path(params$table_dir, "07_cluster_manual_major_celltype_annotation.csv"),
    row.names = FALSE
)

print(manual_annotation)


########## 7. add_annotation_to_object ##########

auto_vec <- setNames(
    manual_annotation$auto_major_celltype,
    as.character(manual_annotation$cluster)
)

auto_conf_vec <- setNames(
    manual_annotation$auto_confidence,
    as.character(manual_annotation$cluster)
)

manual_vec <- setNames(
    manual_annotation$manual_major_celltype,
    as.character(manual_annotation$cluster)
)

manual_conf_vec <- setNames(
    manual_annotation$manual_confidence,
    as.character(manual_annotation$cluster)
)

annotation_note_vec <- setNames(
    manual_annotation$annotation_note,
    as.character(manual_annotation$cluster)
)

cluster_id <- as.character(
    seu[[params$cluster_col]][, 1]
)

seu$auto_major_celltype <- unname(
    auto_vec[cluster_id]
)

seu$auto_annotation_confidence <- unname(
    auto_conf_vec[cluster_id]
)

seu$manual_major_celltype <- unname(
    manual_vec[cluster_id]
)

seu$manual_annotation_confidence <- unname(
    manual_conf_vec[cluster_id]
)

seu$manual_annotation_note <- unname(
    annotation_note_vec[cluster_id]
)

celltype_levels <- c(
    "Excitatory neuron",
    "Inhibitory neuron",
    "Oligodendrocyte",
    "OPC",
    "Astrocyte",
    "Microglia",
    "Vascular",
    "Uncertain"
)

seu$auto_major_celltype <- factor(
    seu$auto_major_celltype,
    levels = celltype_levels
)

seu$manual_major_celltype <- factor(
    seu$manual_major_celltype,
    levels = celltype_levels
)

seu$auto_annotation_confidence <- factor(
    seu$auto_annotation_confidence,
    levels = c("high", "medium", "low")
)

seu$manual_annotation_confidence <- factor(
    seu$manual_annotation_confidence,
    levels = c("high", "medium", "low")
)

message("Auto major cell type summary:")
print(table(seu$auto_major_celltype, useNA = "ifany"))

message("Manual major cell type summary:")
print(table(seu$manual_major_celltype, useNA = "ifany"))

message("Manual annotation confidence summary:")
print(table(seu$manual_annotation_confidence, useNA = "ifany"))

########## 8. plot_auto_annotation_umap ##########

theme_umap_clean <- theme_classic(base_size = 13) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid = element_blank()
    )

auto_umap_pdf <- file.path(
    params$fig_dir,
    "07_auto_major_celltype_umap.pdf"
)

pdf(
    file = auto_umap_pdf,
    width = 11,
    height = 8
)

p <- DimPlot(
    seu,
    reduction = "umap_harmony",
    group.by = "auto_major_celltype",
    label = TRUE,
    repel = TRUE,
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("8-1 Auto major cell type annotation") +
    theme_umap_clean

print(p)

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
    ggtitle("8-2 Harmony clusters") +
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
    ggtitle("8-3 QC note") +
    theme_umap_clean

print(p)

dev.off()

message(sprintf("Auto annotation UMAP saved: %s", auto_umap_pdf))


########## 9. plot_manual_annotation_umap ##########

manual_umap_pdf <- file.path(
    params$fig_dir,
    "07_manual_major_celltype_umap.pdf"
)

pdf(
    file = manual_umap_pdf,
    width = 11,
    height = 8
)

p <- DimPlot(
    seu,
    reduction = "umap_harmony",
    group.by = "manual_major_celltype",
    label = TRUE,
    repel = TRUE,
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("9-1 Manual major cell type annotation") +
    theme_umap_clean

print(p)

p <- DimPlot(
    seu,
    reduction = "umap_harmony",
    group.by = "manual_annotation_confidence",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("9-2 Manual annotation confidence") +
    theme_umap_clean

print(p)

p <- DimPlot(
    seu,
    reduction = "umap_harmony",
    group.by = "qc_note",
    pt.size = 1,
    raster = TRUE,
    raster.dpi = c(1500, 1500)
) +
    ggtitle("9-3 QC note") +
    theme_umap_clean

print(p)

dev.off()

message(sprintf("Manual annotation UMAP saved: %s", manual_umap_pdf))


########## 10. plot_major_celltype_marker_dotplot ##########

dotplot_pdf <- file.path(
    params$fig_dir,
    "07_manual_major_celltype_marker_dotplot.pdf"
)

p_dot <- DotPlot(
    seu,
    features = major_marker_list,
    group.by = "manual_major_celltype"
) +
    RotatedAxis() +
    ggtitle("10-1 Marker dotplot by manual major cell type") +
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

message(sprintf("Manual annotation marker dotplot saved: %s", dotplot_pdf))


########## 11. summarize_auto_celltype_composition ##########

auto_celltype_summary <- seu@meta.data |>
    dplyr::count(auto_major_celltype, name = "n_cells") |>
    dplyr::mutate(
        percent = n_cells / sum(n_cells) * 100
    ) |>
    dplyr::arrange(dplyr::desc(n_cells))

write.csv(
    auto_celltype_summary,
    file.path(params$table_dir, "07_auto_major_celltype_summary.csv"),
    row.names = FALSE
)

print(auto_celltype_summary)


########## 12. summarize_manual_celltype_composition ##########

manual_celltype_summary <- seu@meta.data |>
    dplyr::count(manual_major_celltype, name = "n_cells") |>
    dplyr::mutate(
        percent = n_cells / sum(n_cells) * 100
    ) |>
    dplyr::arrange(dplyr::desc(n_cells))

write.csv(
    manual_celltype_summary,
    file.path(params$table_dir, "07_manual_major_celltype_summary.csv"),
    row.names = FALSE
)

print(manual_celltype_summary)


########## 13. summarize_manual_celltype_by_diagnosis ##########

manual_celltype_diagnosis <- seu@meta.data |>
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
    manual_celltype_diagnosis,
    file.path(params$table_dir, "07_manual_major_celltype_by_diagnosis.csv"),
    row.names = FALSE
)


########## 14. summarize_manual_celltype_by_group ##########

manual_celltype_group <- seu@meta.data |>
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
    manual_celltype_group,
    file.path(params$table_dir, "07_manual_major_celltype_by_group.csv"),
    row.names = FALSE
)


########## 15. save_manual_annotated_object ##########

saveRDS(
    seu,
    file.path(params$rds_dir, "GSE237718_harmony_manual_major_celltype.rds"),
    compress = FALSE
)

message(sprintf(
    "Manual-annotated object saved: %s nuclei, %s genes",
    format(ncol(seu), big.mark = ","),
    format(nrow(seu), big.mark = ",")
))

message("07_major_celltype_annotation_harmony finished.")