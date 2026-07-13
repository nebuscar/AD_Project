########## 0. params ##########

library(Seurat)
library(Matrix)
library(tidyverse)
library(patchwork)

setwd("~/Projects/AD_Project")

params <- list(
    raw_dir = "data/raw/GSE237718_RAW",
    meta_file = "metadata/Metadata.Ind.csv",
    fig_dir = "results/figs/01_read_qc",
    table_dir = "results/tables/01_read_qc",
    rds_dir = "data/processed/01_read_qc",
    project = "GSE237718",
    expected_samples = 56,
    min_cells_gene = 5
)

dir.create(params$fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$rds_dir, recursive = TRUE, showWarnings = FALSE)


########## 1. read_metadata_and_matrix_paths ##########

metadata <- read.csv(
    params$meta_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
)

matrix_dirs <- dirname(list.files(
    params$raw_dir,
    pattern = "^matrix\\.mtx(\\.gz)?$",
    recursive = TRUE,
    full.names = TRUE
))

matrix_table <- data.frame(
    sample_title = regmatches(
        matrix_dirs,
        regexpr("GEX_[0-9]+R", matrix_dirs)
    ),
    matrix_dir = matrix_dirs,
    stringsAsFactors = FALSE
) |>
    left_join(metadata, by = "sample_title") |>
    mutate(
        sample_num = as.integer(gsub("^GEX_|R$", "", sample_title))
    ) |>
    arrange(sample_num)

stopifnot(
    nrow(matrix_table) == params$expected_samples,
    !anyNA(matrix_table$sample_title),
    !anyNA(matrix_table$orig.ident),
    setequal(matrix_table$sample_title, metadata$sample_title)
)


########## 2. read_10x_counts ##########

counts_list <- setNames(
    vector("list", nrow(matrix_table)),
    matrix_table$sample_title
)

cell_meta_list <- setNames(
    vector("list", nrow(matrix_table)),
    matrix_table$sample_title
)

sample_qc <- setNames(
    vector("list", nrow(matrix_table)),
    matrix_table$sample_title
)

for (i in seq_len(nrow(matrix_table))) {
    sample_id <- matrix_table$sample_title[i]

    counts <- Read10X(matrix_table$matrix_dir[i])

    colnames(counts) <- paste(
        sample_id,
        colnames(counts),
        sep = "_"
    )

    sample_meta <- metadata[
        metadata$sample_title == sample_id,
        ,
        drop = FALSE
    ]

    cell_meta <- sample_meta[
        rep(1, ncol(counts)),
        ,
        drop = FALSE
    ]

    cell_meta$matrix_dir <- matrix_table$matrix_dir[i]
    rownames(cell_meta) <- colnames(counts)

    counts_list[[sample_id]] <- counts
    cell_meta_list[[sample_id]] <- cell_meta

    sample_qc[[sample_id]] <- data.frame(
        sample_title = sample_id,
        n_genes = nrow(counts),
        n_nuclei = ncol(counts)
    )

    message(sprintf(
        "[%02d/%02d] %s: %s genes, %s nuclei",
        i,
        nrow(matrix_table),
        sample_id,
        format(nrow(counts), big.mark = ","),
        format(ncol(counts), big.mark = ",")
    ))
}

stopifnot(
    !any(vapply(counts_list, is.null, logical(1))),
    !any(vapply(cell_meta_list, is.null, logical(1)))
)


########## 3. merge_counts_and_metadata ##########

reference_genes <- rownames(counts_list[[1]])

stopifnot(all(vapply(
    counts_list,
    function(x) identical(rownames(x), reference_genes),
    logical(1)
)))

merged_counts <- do.call(
    cbind,
    unname(counts_list)
)

cell_metadata <- do.call(
    rbind,
    unname(cell_meta_list)
)

stopifnot(
    identical(colnames(merged_counts), rownames(cell_metadata)),
    !anyDuplicated(colnames(merged_counts))
)


########## 4. create_seurat_object ##########

merged_obj <- CreateSeuratObject(
    counts = merged_counts,
    project = params$project,
    assay = "RNA",
    min.cells = params$min_cells_gene,
    min.features = 0,
    meta.data = cell_metadata
)

message(sprintf(
    "Created Seurat object with min.cells = %s: %s nuclei, %s genes",
    params$min_cells_gene,
    format(ncol(merged_obj), big.mark = ","),
    format(nrow(merged_obj), big.mark = ",")
))


########## 5. calculate_qc_metrics ##########

merged_obj[["percent.mt"]] <- PercentageFeatureSet(
    merged_obj,
    pattern = "^MT-"
)

merged_obj[["percent.rb"]] <- PercentageFeatureSet(
    merged_obj,
    pattern = "^RP[SL]"
)

hb_genes <- grep(
    "^HB(?!P)",
    rownames(merged_obj),
    value = TRUE,
    perl = TRUE
)

merged_obj[["percent.hb"]] <- PercentageFeatureSet(
    merged_obj,
    features = hb_genes
)

merged_obj[["percent.malat1"]] <- PercentageFeatureSet(
    merged_obj,
    features = intersect("MALAT1", rownames(merged_obj))
)


########## 6. export_sample_qc_tables ##########

sample_qc <- bind_rows(sample_qc)

write.csv(
    sample_qc,
    file.path(params$table_dir, "01_sample_read_summary.csv"),
    row.names = FALSE
)

qc_summary <- merged_obj@meta.data |>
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
    qc_summary,
    file.path(params$table_dir, "01_sample_qc_summary_unfiltered.csv"),
    row.names = FALSE
)


########## 7. plot_qc_violin_by_feature ##########

qc_features <- c(
    "nCount_RNA",
    "nFeature_RNA",
    "percent.mt",
    "percent.rb",
    "percent.hb",
    "percent.malat1"
)

pdf(
    file = file.path(
        params$fig_dir,
        "01_qc_violin_by_sample_unfiltered_multipage.pdf"
    ),
    width = 16,
    height = 5
)

for (feat in qc_features) {
    p <- VlnPlot(
        merged_obj,
        features = feat,
        group.by = "sample_title",
        pt.size = 0,
        layer = "counts",
        raster = FALSE
    ) +
        ggtitle(feat) +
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


########## 8. plot_qc_summary_dotplot ##########

qc_summary_long <- qc_summary |>
    mutate(
        sample_num = as.integer(gsub("^GEX_|R$", "", sample_title)),
        sample_title = factor(
            sample_title,
            levels = matrix_table$sample_title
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

p_qc_summary <- ggplot(
    qc_summary_long,
    aes(
        x = sample_title,
        y = value
    )
) +
    geom_point(size = 1.6) +
    facet_wrap(
        ~metric,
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
    file.path(params$fig_dir, "01_qc_median_dotplot_by_sample_unfiltered.pdf"),
    plot = p_qc_summary,
    width = 14,
    height = 9,
    limitsize = FALSE
)


########## 9. save_unfiltered_object ##########

saveRDS(
    merged_obj,
    file.path(params$rds_dir, "GSE237718_merged_unfiltered.rds"),
    compress = FALSE
)

message(sprintf(
    "Completed: %s nuclei, %s genes",
    format(ncol(merged_obj), big.mark = ","),
    format(nrow(merged_obj), big.mark = ",")
))
