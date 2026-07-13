########## 0. params ##########

library(Seurat)
library(tidyverse)
library(patchwork)

setwd("~/Projects/AD_Project")

params <- list(
    project = "GSE237718",

    input_rds = "data/processed/01_read_qc/GSE237718_merged_unfiltered.rds",

    fig_dir = "results/figs/02_qc_filter",
    table_dir = "results/tables/02_qc_filter",
    rds_dir = "data/processed/02_qc_filter",

    min_nFeature_RNA = 200,
    max_nFeature_RNA = 8000,
    max_percent_mt = 5,
    max_percent_hb = 1,

    watch_sample = "GEX_60R"
)

dir.create(params$fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$rds_dir, recursive = TRUE, showWarnings = FALSE)


########## 1. read_unfiltered_object ##########

merged_obj <- readRDS(params$input_rds)

stopifnot(
    all(c(
        "sample_title",
        "nCount_RNA",
        "nFeature_RNA",
        "percent.mt",
        "percent.rb",
        "percent.hb",
        "percent.malat1"
    ) %in% colnames(merged_obj@meta.data))
)

message(sprintf(
    "Loaded object: %s nuclei, %s genes",
    format(ncol(merged_obj), big.mark = ","),
    format(nrow(merged_obj), big.mark = ",")
))


########## 2. mark_qc_pass ##########

merged_obj$pass_qc <- with(
    merged_obj@meta.data,
    nFeature_RNA > params$min_nFeature_RNA &
        nFeature_RNA < params$max_nFeature_RNA &
        percent.mt < params$max_percent_mt &
        percent.hb < params$max_percent_hb
)

merged_obj$qc_fail_reason <- "pass"

merged_obj$qc_fail_reason[
    merged_obj$nFeature_RNA <= params$min_nFeature_RNA
] <- "low_nFeature"

merged_obj$qc_fail_reason[
    merged_obj$nFeature_RNA >= params$max_nFeature_RNA
] <- "high_nFeature"

merged_obj$qc_fail_reason[
    merged_obj$percent.mt >= params$max_percent_mt
] <- "high_percent_mt"

merged_obj$qc_fail_reason[
    merged_obj$percent.hb >= params$max_percent_hb
] <- "high_percent_hb"

merged_obj$qc_fail_reason <- factor(
    merged_obj$qc_fail_reason,
    levels = c(
        "pass",
        "low_nFeature",
        "high_nFeature",
        "high_percent_mt",
        "high_percent_hb"
    )
)

message("QC pass table:")
print(table(merged_obj$pass_qc))

message("QC fail reason table:")
print(table(merged_obj$qc_fail_reason))


########## 3. summarize_global_qc ##########

global_qc_summary <- data.frame(
    project = params$project,
    n_before = ncol(merged_obj),
    n_after = sum(merged_obj$pass_qc),
    n_removed = sum(!merged_obj$pass_qc),
    pct_removed = sum(!merged_obj$pass_qc) / ncol(merged_obj) * 100,
    min_nFeature_RNA = params$min_nFeature_RNA,
    max_nFeature_RNA = params$max_nFeature_RNA,
    max_percent_mt = params$max_percent_mt,
    max_percent_hb = params$max_percent_hb
)

# write.csv(
#     global_qc_summary,
#     file.path(params$table_dir, "02_global_qc_filter_summary.csv"),
#     row.names = FALSE
# )

print(global_qc_summary)


########## 4. summarize_sample_qc ##########

sample_qc_filter_summary <- merged_obj@meta.data |>
    group_by(
        sample_title,
        Diagnosis,
        APOE,
        genotype_raw,
        group,
        Sex
    ) |>
    summarise(
        n_before = n(),
        n_after = sum(pass_qc),
        n_removed = n_before - n_after,
        pct_removed = n_removed / n_before * 100,
        pct_retained = n_after / n_before * 100,

        median_nCount_RNA_before = median(nCount_RNA),
        median_nFeature_RNA_before = median(nFeature_RNA),
        median_percent_mt_before = median(percent.mt),
        median_percent_rb_before = median(percent.rb),
        median_percent_hb_before = median(percent.hb),
        median_percent_malat1_before = median(percent.malat1),

        .groups = "drop"
    ) |>
    arrange(desc(pct_removed))

write.csv(
    sample_qc_filter_summary,
    file.path(params$table_dir, "02_sample_qc_filter_summary.csv"),
    row.names = FALSE
)

message("Top samples by removed nuclei percentage:")
print(
    sample_qc_filter_summary |>
        select(
            sample_title,
            n_before,
            n_after,
            n_removed,
            pct_removed,
            pct_retained
        ) |>
        head(15)
)


########## 5. summarize_qc_fail_reason_by_sample ##########

qc_fail_reason_by_sample <- merged_obj@meta.data |>
    count(
        sample_title,
        qc_fail_reason,
        name = "n"
    ) |>
    group_by(sample_title) |>
    mutate(
        pct = n / sum(n) * 100
    ) |>
    ungroup()

write.csv(
    qc_fail_reason_by_sample,
    file.path(params$table_dir, "02_qc_fail_reason_by_sample.csv"),
    row.names = FALSE
)

watch_sample_qc_reason <- merged_obj@meta.data |>
    filter(sample_title == params$watch_sample) |>
    summarise(
        n_total = n(),
        low_nFeature = sum(nFeature_RNA <= params$min_nFeature_RNA),
        high_nFeature = sum(nFeature_RNA >= params$max_nFeature_RNA),
        high_percent_mt = sum(percent.mt >= params$max_percent_mt),
        high_percent_hb = sum(percent.hb >= params$max_percent_hb)
    ) |>
    pivot_longer(
        cols = -n_total,
        names_to = "reason",
        values_to = "n"
    ) |>
    mutate(
        pct = n / n_total * 100
    )

message(paste0("QC reason summary for ", params$watch_sample, ":"))
print(watch_sample_qc_reason)


########## 6. subset_filtered_object ##########

merged_obj_qc <- subset(
    merged_obj,
    subset = pass_qc
)

merged_obj_qc$qc_watch_sample <- ifelse(
    as.character(merged_obj_qc$sample_title) == params$watch_sample,
    paste0("watch_", params$watch_sample),
    "other"
)

message(sprintf(
    "Before QC: %s nuclei",
    format(ncol(merged_obj), big.mark = ",")
))

message(sprintf(
    "After QC: %s nuclei",
    format(ncol(merged_obj_qc), big.mark = ",")
))

message(sprintf(
    "Removed: %s nuclei",
    format(ncol(merged_obj) - ncol(merged_obj_qc), big.mark = ",")
))


########## 7. summarize_filtered_qc ##########

filtered_qc_summary <- merged_obj_qc@meta.data |>
    group_by(
        sample_title,
        Diagnosis,
        APOE,
        genotype_raw,
        group,
        Sex
    ) |>
    summarise(
        n_nuclei = n(),
        median_nCount_RNA = median(nCount_RNA),
        median_nFeature_RNA = median(nFeature_RNA),
        median_percent_mt = median(percent.mt),
        median_percent_rb = median(percent.rb),
        median_percent_hb = median(percent.hb),
        median_percent_malat1 = median(percent.malat1),
        .groups = "drop"
    )

write.csv(
    filtered_qc_summary,
    file.path(params$table_dir, "02_sample_qc_summary_filtered.csv"),
    row.names = FALSE
)


########## 8. plot_qc_violin_filtered ##########

qc_features <- c(
    "nCount_RNA",
    "nFeature_RNA",
    "percent.mt",
    "percent.rb",
    "percent.hb",
    "percent.malat1"
)

sample_levels <- merged_obj@meta.data |>
    distinct(sample_title) |>
    mutate(
        sample_num = as.integer(gsub("^GEX_|R$", "", sample_title))
    ) |>
    arrange(sample_num) |>
    pull(sample_title)

merged_obj_qc$sample_title <- factor(
    merged_obj_qc$sample_title,
    levels = sample_levels
)

pdf(
    file = file.path(
        params$fig_dir,
        "02_qc_violin_by_sample_filtered_multipage.pdf"
    ),
    width = 16,
    height = 5
)

for (feat in qc_features) {
    p <- VlnPlot(
        merged_obj_qc,
        features = feat,
        group.by = "sample_title",
        pt.size = 0,
        layer = "counts",
        raster = FALSE
    ) +
        ggtitle(paste0(feat, " after QC filtering")) +
        theme_bw(base_size = 10) +
        theme(
            plot.title = element_text(
                hjust = 0.5,
                face = "bold"
            ),
            axis.title.x = element_blank(),
            axis.text.x = element_text(
                angle = 90,
                hjust = 1,
                vjust = 0.5,
                size = 6
            ),
            legend.position = "none"
        )

    print(p)
}

dev.off()


########## 9. plot_qc_median_dotplot_filtered ##########

filtered_qc_summary_long <- filtered_qc_summary |>
    mutate(
        sample_title = factor(
            sample_title,
            levels = sample_levels
        )
    ) |>
    pivot_longer(
        cols = c(
            median_nCount_RNA,
            median_nFeature_RNA,
            median_percent_mt,
            median_percent_rb,
            median_percent_hb,
            median_percent_malat1
        ),
        names_to = "metric",
        values_to = "value"
    )

p_qc_summary_filtered <- ggplot(
    filtered_qc_summary_long,
    aes(
        x = sample_title,
        y = value
    )
) +
    geom_point(size = 1.6) +
    facet_wrap(
        ~ metric,
        scales = "free_y",
        ncol = 2
    ) +
    theme_bw(base_size = 10) +
    theme(
        axis.title.x = element_blank(),
        axis.text.x = element_text(
            angle = 90,
            hjust = 1,
            vjust = 0.5,
            size = 6
        )
    ) +
    ylab("Median value")

ggsave(
    file.path(
        params$fig_dir,
        "02_qc_median_dotplot_by_sample_filtered.pdf"
    ),
    plot = p_qc_summary_filtered,
    width = 14,
    height = 9,
    limitsize = FALSE
)


########## 10. plot_qc_removed_barplot ##########

p_removed <- sample_qc_filter_summary |>
    mutate(
        sample_title = factor(
            sample_title,
            levels = rev(sample_title)
        )
    ) |>
    ggplot(
        aes(
            x = sample_title,
            y = pct_removed
        )
    ) +
    geom_col() +
    coord_flip() +
    theme_bw(base_size = 10) +
    labs(
        x = NULL,
        y = "Removed nuclei (%)",
        title = "QC-filtered nuclei proportion by sample"
    )

ggsave(
    file.path(
        params$fig_dir,
        "02_qc_removed_percentage_by_sample.pdf"
    ),
    plot = p_removed,
    width = 8,
    height = 10,
    limitsize = FALSE
)


########## 11. plot_watch_sample_percent_mt ##########

watch_sample_mt_df <- bind_rows(
    merged_obj@meta.data |>
        filter(sample_title == params$watch_sample) |>
        mutate(qc_status = "Before QC"),
    merged_obj_qc@meta.data |>
        filter(sample_title == params$watch_sample) |>
        mutate(qc_status = "After QC")
)

p_watch_mt <- ggplot(
    watch_sample_mt_df,
    aes(
        x = qc_status,
        y = percent.mt
    )
) +
    geom_violin(trim = TRUE) +
    geom_boxplot(
        width = 0.12,
        outlier.size = 0.3
    ) +
    theme_bw(base_size = 11) +
    labs(
        x = NULL,
        y = "percent.mt",
        title = paste0(params$watch_sample, " percent.mt before and after QC")
    )

ggsave(
    file.path(
        params$fig_dir,
        paste0("02_", params$watch_sample, "_percent_mt_before_after_qc.pdf")
    ),
    plot = p_watch_mt,
    width = 5,
    height = 4,
    limitsize = FALSE
)


########## 12. save_filtered_object ##########

saveRDS(
    merged_obj,
    file.path(params$rds_dir, "GSE237718_merged_with_qc_flags.rds"),
    compress = FALSE
)

saveRDS(
    merged_obj_qc,
    file.path(params$rds_dir, "GSE237718_merged_qc_filtered.rds"),
    compress = FALSE
)

message(sprintf(
    "Filtered object saved: %s nuclei, %s genes",
    format(ncol(merged_obj_qc), big.mark = ","),
    format(nrow(merged_obj_qc), big.mark = ",")
))