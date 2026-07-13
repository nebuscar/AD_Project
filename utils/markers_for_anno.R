########## markers_for_anno.R ##########

marker_list <- list(
    neuron = c(
        "RBFOX3", "SYT1", "SNAP25", "MAP2", "TUBB3"
    ),

    excitatory_neuron = c(
        "SLC17A7", "SLC17A6", "CAMK2A", "SATB2", "CUX2",
        "RORB", "THEMIS", "TLE4", "FOXP2"
    ),

    inhibitory_neuron = c(
        "GAD1", "GAD2", "SLC32A1", "SST", "PVALB",
        "VIP", "RELN", "LAMP5", "ADARB2"
    ),

    astrocyte = c(
        "AQP4", "GFAP", "ALDH1L1", "SLC1A2", "SLC1A3",
        "GLUL", "GJA1", "CLU", "APOE", "A2M"
    ),

    oligodendrocyte = c(
        "MBP", "PLP1", "MOG", "MOBP", "MAG",
        "CNP", "CLDN11", "OPALIN", "ERMN"
    ),

    opc = c(
        "PDGFRA", "VCAN", "CSPG4", "OLIG1", "OLIG2",
        "SOX10", "BCAN", "TNR"
    ),

    microglia = c(
        "P2RY12", "CX3CR1", "TMEM119", "AIF1", "C1QA",
        "C1QB", "C1QC", "CSF1R", "TYROBP", "LST1"
    ),

    inflammatory_microglia = c(
        "C3", "CD74", "HLA-DRA", "HLA-DRB1", "HLA-DPA1",
        "HLA-DPB1", "APOE", "TREM2", "SPP1", "ITGAX"
    ),

    endothelial = c(
        "CLDN5", "FLT1", "VWF", "PECAM1", "KDR",
        "ABCB1", "ESAM", "RAMP2"
    ),

    pericyte = c(
        "PDGFRB", "RGS5", "ABCC9", "KCNJ8", "CSPG4",
        "MCAM", "NOTCH3"
    ),

    smooth_muscle = c(
        "ACTA2", "TAGLN", "MYH11", "CNN1", "MYL9"
    ),

    fibroblast = c(
        "COL1A1", "COL1A2", "DCN", "LUM", "COL3A1",
        "FN1"
    ),

    ependymal = c(
        "FOXJ1", "PIFO", "DNAH5", "DNAH9", "TTR"
    ),

    choroid_plexus = c(
        "TTR", "KRT18", "KRT8", "KRT19", "AQP1"
    ),

    immune = c(
        "PTPRC", "CD74", "HLA-DRA", "LST1", "TYROBP"
    ),

    t_cell = c(
        "CD3D", "CD3E", "CD2", "TRAC", "IL7R", "NKG7"
    ),

    macrophage = c(
        "CD68", "CD163", "MRC1", "LYZ", "MSR1", "MARCO"
    ),

    erythrocyte_hb = c(
        "HBB", "HBA1", "HBA2", "ALAS2", "AHSP"
    ),

    stress = c(
        "FOS", "JUN", "JUNB", "DUSP1", "HSP90AA1",
        "HSPA1A", "HSPA1B"
    ),

    mitochondrial = c(
        "MT-ND1", "MT-ND2", "MT-CO1", "MT-CO2", "MT-CO3",
        "MT-CYB", "MT-ATP6"
    )
)