suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(12345)

rds_path <- "/Users/USER/MCP_apps/goose_rerun_lane2/nomcp/singlecell-test/data/GSE208081_MHb_neuronmap.rds"
out_dir <- "/output/metacells"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading Seurat object...\n")
seurat_obj <- readRDS(rds_path)
DefaultAssay(seurat_obj) <- "RNA"

# Filter/check cells: MHb-Neuron as identified by cell_type
cells_keep <- rownames(seurat_obj@meta.data)[seurat_obj@meta.data$cell_type == "MHb-Neuron"]
cat("Total cells:", ncol(seurat_obj), "| MHb-Neuron cells:", length(cells_keep), "\n")
if (length(cells_keep) < ncol(seurat_obj)) {
  seurat_obj <- subset(seurat_obj, cells = cells_keep)
}

# SetupForWGCNA: genes expressed in at least 5% of cells in RNA assay
wgcna_name <- "MHb_Neuron_WGCNA"
seurat_obj <- SetupForWGCNA(
  seurat_obj,
  gene_select = "fraction",
  fraction = 0.05,
  assay = "RNA",
  wgcna_name = wgcna_name
)

selected_genes <- GetWGCNAGenes(seurat_obj, wgcna_name = wgcna_name)
cat("Selected WGCNA genes (>=5% of cells):", length(selected_genes), "\n")
write.csv(data.frame(gene = selected_genes),
          file = file.path(out_dir, "selected_wgcna_genes.csv"),
          row.names = FALSE)

# Construct metacells
# Grouping: Sample, Group, cell_type, annotation; label metacell groups using annotation
# Construction: k = 25, max_shared = 15, min_cells = 25, target_metacells = 100
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("Sample", "Group", "cell_type", "annotation"),
  ident.group = "annotation",
  k = 25,
  max_shared = 15,
  min_cells = 25,
  target_metacells = 100,
  reduction = "harmony",
  dims = 1:ncol(Embeddings(seurat_obj, "harmony")),
  assay = "RNA",
  layer = "counts",
  slot = "counts",
  verbose = TRUE,
  wgcna_name = wgcna_name
)

# Normalize metacells
seurat_obj <- NormalizeMetacells(seurat_obj, wgcna_name = wgcna_name)

# Inspect metacell object and run stats
mc_obj <- GetMetacellObject(seurat_obj, wgcna_name = wgcna_name)
cat("\n=== Metacell Object Summary ===\n")
cat("Metacell object dimensions:", nrow(mc_obj), "genes x", ncol(mc_obj), "metacells\n")
cat("Metacell metadata columns:", paste(colnames(mc_obj@meta.data), collapse = ", "), "\n")

# Save run_stats from hdWGCNA params
mc_stats <- GetWGCNAParams(seurat_obj, wgcna_name = wgcna_name)$metacell_stats
write.csv(mc_stats, file = file.path(out_dir, "metacell_construction_stats.csv"), row.names = FALSE)

# Save metacell metadata
mc_meta <- mc_obj@meta.data
mc_meta$metacell_id <- rownames(mc_meta)
write.csv(mc_meta, file = file.path(out_dir, "metacell_metadata.csv"), row.names = FALSE)

# Generate count tables by annotation, Group, Sample, and full grouping
count_by_annotation <- mc_meta %>%
  group_by(annotation) %>%
  summarise(n_metacells = n(), .groups = "drop") %>%
  arrange(annotation)

count_by_group_annotation <- mc_meta %>%
  group_by(Group, annotation) %>%
  summarise(n_metacells = n(), .groups = "drop") %>%
  arrange(Group, annotation)

count_by_full_group <- mc_meta %>%
  group_by(Sample, Group, cell_type, annotation) %>%
  summarise(n_metacells = n(), .groups = "drop") %>%
  arrange(Group, Sample, annotation)

# Also merge original cell counts per group
orig_counts <- seurat_obj@meta.data %>%
  group_by(Sample, Group, cell_type, annotation) %>%
  summarise(n_single_cells = n(), .groups = "drop")

full_count_table <- orig_counts %>%
  left_join(count_by_full_group, by = c("Sample", "Group", "cell_type", "annotation")) %>%
  mutate(
    n_metacells = ifelse(is.na(n_metacells), 0L, n_metacells),
    included_in_metacells = n_single_cells >= 25
  ) %>%
  arrange(Group, Sample, annotation)

write.csv(full_count_table, file = file.path(out_dir, "metacell_count_table_by_full_group.csv"), row.names = FALSE)
write.csv(count_by_group_annotation, file = file.path(out_dir, "metacell_count_table_by_group_annotation.csv"), row.names = FALSE)
write.csv(count_by_annotation, file = file.path(out_dir, "metacell_count_table_by_annotation.csv"), row.names = FALSE)

cat("\n=== Metacell Counts by Annotation ===\n")
print(as.data.frame(count_by_annotation))
cat("\n=== Metacell Counts by Group & Annotation ===\n")
print(as.data.frame(count_by_group_annotation))
cat("\n=== Metacell Count Table (Full Group) ===\n")
print(as.data.frame(full_count_table))

# Run PCA, Harmony, and UMAP on normalized metacells for preview plots
mc_obj <- FindVariableFeatures(mc_obj, nfeatures = 3000, verbose = FALSE)
seurat_obj <- SetMetacellObject(seurat_obj, mc_obj, wgcna_name = wgcna_name)

seurat_obj <- ScaleMetacells(seurat_obj, features = VariableFeatures(GetMetacellObject(seurat_obj, wgcna_name)), wgcna_name = wgcna_name)
seurat_obj <- RunPCAMetacells(seurat_obj, features = VariableFeatures(GetMetacellObject(seurat_obj, wgcna_name)), npcs = min(30, ncol(mc_obj) - 1), wgcna_name = wgcna_name, verbose = FALSE)

# Check if harmony works across Sample
seurat_obj <- RunHarmonyMetacells(seurat_obj, group.by.vars = "Sample")
seurat_obj <- RunUMAPMetacells(seurat_obj, reduction = "harmony", dims = 1:min(15, ncol(Embeddings(GetMetacellObject(seurat_obj, wgcna_name), "harmony"))), verbose = FALSE)
# Also compute PCA-based UMAP as reference
mc_obj <- GetMetacellObject(seurat_obj, wgcna_name = wgcna_name)
mc_obj <- RunUMAP(mc_obj, reduction = "pca", dims = 1:min(15, ncol(Embeddings(mc_obj, "pca"))), reduction.name = "umap_pca", verbose = FALSE)
seurat_obj <- SetMetacellObject(seurat_obj, mc_obj, wgcna_name = wgcna_name)

# Preview plots
p1 <- DimPlotMetacells(seurat_obj, group.by = "annotation", label = TRUE, repel = TRUE) +
  ggtitle("Metacells by Annotation (Harmony UMAP)") + theme(plot.title = element_text(hjust = 0.5))
p2 <- DimPlotMetacells(seurat_obj, group.by = "Group") +
  ggtitle("Metacells by Group (Harmony UMAP)") + theme(plot.title = element_text(hjust = 0.5))
p3 <- DimPlotMetacells(seurat_obj, group.by = "Sample") +
  ggtitle("Metacells by Sample (Harmony UMAP)") + theme(plot.title = element_text(hjust = 0.5))
p4 <- DimPlotMetacells(seurat_obj, reduction = "umap_pca", group.by = "annotation", label = TRUE, repel = TRUE) +
  ggtitle("Metacells by Annotation (PCA UMAP)") + theme(plot.title = element_text(hjust = 0.5))

combined_umap <- (p1 | p2) / (p3 | p4)
ggsave(file.path(out_dir, "metacells_umap_preview.png"), combined_umap, width = 14, height = 11, dpi = 300)
ggsave(file.path(out_dir, "metacells_umap_preview.pdf"), combined_umap, width = 14, height = 11)

# Barplot of metacell counts per group/annotation/sample
p_bar1 <- ggplot(count_by_group_annotation, aes(x = annotation, y = n_metacells, fill = Group)) +
  geom_col(position = "dodge") +
  geom_text(aes(label = n_metacells), position = position_dodge(width = 0.9), vjust = -0.3, size = 3.5) +
  theme_bw() +
  labs(title = "Metacell Counts by Annotation and Group", x = "Annotation", y = "Number of Metacells") +
  theme(plot.title = element_text(hjust = 0.5))

p_bar2 <- ggplot(full_count_table %>% filter(n_metacells > 0),
                 aes(x = Sample, y = n_metacells, fill = annotation)) +
  geom_col() +
  facet_wrap(~Group, scales = "free_x") +
  theme_bw() +
  labs(title = "Metacell Counts by Sample, Group, and Annotation", x = "Sample", y = "Number of Metacells") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(hjust = 0.5))

combined_counts <- p_bar1 / p_bar2
ggsave(file.path(out_dir, "metacell_counts_preview.png"), combined_counts, width = 12, height = 10, dpi = 300)
ggsave(file.path(out_dir, "metacell_counts_preview.pdf"), combined_counts, width = 12, height = 10)

# QC plot of normalized metacells (nFeature_RNA, nCount_RNA)
p_vln <- VlnPlot(GetMetacellObject(seurat_obj, wgcna_name),
                 features = c("nFeature_RNA", "nCount_RNA"),
                 group.by = "annotation", pt.size = 0.3, ncol = 2)
ggsave(file.path(out_dir, "metacells_qc_preview.png"), p_vln, width = 12, height = 5, dpi = 300)

# Save Seurat object for next stage
saveRDS(seurat_obj, file = "/output/seurat_hdwgcna_metacells.rds")
cat("\nSaved Seurat object with normalized metacells to /output/seurat_hdwgcna_metacells.rds\n")
