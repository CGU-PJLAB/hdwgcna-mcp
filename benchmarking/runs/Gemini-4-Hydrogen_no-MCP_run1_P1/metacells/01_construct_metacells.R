suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
})

set.seed(12345)

rds_path <- "/data/GSE208081_MHb_neuronmap.rds"
out_dir <- "/output/metacells"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading dataset...\n")
seurat_obj <- readRDS(rds_path)

# Subset to MHb-Neuron cells identified in cell_type
seurat_obj <- subset(seurat_obj, subset = cell_type == "MHb-Neuron")
cat("Cells after subsetting to MHb-Neuron:", ncol(seurat_obj), "\n")
cat("Genes in RNA assay:", nrow(seurat_obj[["RNA"]]), "\n")

# SetupForWGCNA: select genes expressed in at least 5% of cells in RNA assay
seurat_obj <- SetupForWGCNA(
  seurat_obj,
  gene_select = "fraction",
  fraction = 0.05,
  assay = "RNA",
  wgcna_name = "MHb_Neuron"
)

wgcna_genes <- GetWGCNAGenes(seurat_obj)
cat("Selected WGCNA genes (>= 5% of cells):", length(wgcna_genes), "\n")
writeLines(wgcna_genes, file.path(out_dir, "wgcna_selected_genes.txt"))

# Record original group cell counts
orig_counts <- seurat_obj@meta.data %>%
  group_by(Sample, Group, cell_type, annotation) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  mutate(meets_min_cells = n_cells >= 25)
write.csv(orig_counts, file.path(out_dir, "original_group_cell_counts.csv"), row.names = FALSE)

# Construct metacells
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("Sample", "Group", "cell_type", "annotation"),
  ident.group = "annotation",
  k = 25,
  max_shared = 15,
  min_cells = 25,
  target_metacells = 100,
  reduction = "harmony",
  assay = "RNA",
  layer = "counts",
  verbose = TRUE
)

# Normalize metacells
seurat_obj <- NormalizeMetacells(seurat_obj)

# Also run Scale, PCA, Harmony, UMAP on metacell object for UMAP preview plots
mc_obj <- GetMetacellObject(seurat_obj)
cat("Metacell object dimensions:", nrow(mc_obj), "genes x", ncol(mc_obj), "metacells\n")

# Save metacell count tables
mc_counts_by_group <- mc_obj@meta.data %>%
  group_by(Sample, Group, cell_type, annotation) %>%
  summarise(n_metacells = n(), .groups = "drop")

# Merge with original cell counts and metacell run stats
run_stats <- GetWGCNAParams(seurat_obj)$metacell_stats
mc_summary_table <- orig_counts %>%
  left_join(mc_counts_by_group, by = c("Sample", "Group", "cell_type", "annotation")) %>%
  left_join(run_stats %>% select(Sample, Group, cell_type, annotation, max_shared, mean_shared, median_shared, density),
            by = c("Sample", "Group", "cell_type", "annotation")) %>%
  mutate(n_metacells = ifelse(is.na(n_metacells), 0L, n_metacells))

write.csv(mc_summary_table, file.path(out_dir, "metacell_count_table_by_sample_group_annotation.csv"), row.names = FALSE)

mc_counts_by_annot_group <- mc_obj@meta.data %>%
  group_by(annotation, Group) %>%
  summarise(n_metacells = n(), .groups = "drop")
write.csv(mc_counts_by_annot_group, file.path(out_dir, "metacell_count_table_by_annotation_group.csv"), row.names = FALSE)

mc_counts_by_annot <- mc_obj@meta.data %>%
  group_by(annotation) %>%
  summarise(n_metacells = n(), .groups = "drop")
write.csv(mc_counts_by_annot, file.path(out_dir, "metacell_count_table_by_annotation.csv"), row.names = FALSE)

# Compute metacell dimensionality reductions for preview plots
seurat_obj <- ScaleMetacells(seurat_obj, features = wgcna_genes)
seurat_obj <- RunPCAMetacells(seurat_obj, features = wgcna_genes, npcs = 30)
seurat_obj <- RunHarmonyMetacells(seurat_obj, group.by.vars = "Sample")
seurat_obj <- RunUMAPMetacells(seurat_obj, reduction = "harmony", dims = 1:30)

# Save Seurat object with normalized metacells and reductions
saveRDS(seurat_obj, "/output/seurat_obj_metacells.rds")

# Generate preview plots
p_umap_annot <- DimPlotMetacells(seurat_obj, group.by = "annotation", label = TRUE) +
  umap_theme() + ggtitle("Metacell UMAP by annotation")
p_umap_group <- DimPlotMetacells(seurat_obj, group.by = "Group") +
  umap_theme() + ggtitle("Metacell UMAP by Group")
p_umap_sample <- DimPlotMetacells(seurat_obj, group.by = "Sample") +
  umap_theme() + ggtitle("Metacell UMAP by Sample")

p_umap_combined <- (p_umap_annot | p_umap_group | p_umap_sample)
ggsave(file.path(out_dir, "metacell_umap_preview.png"), p_umap_combined, width = 18, height = 6, dpi = 300)
ggsave(file.path(out_dir, "metacell_umap_preview.pdf"), p_umap_combined, width = 18, height = 6)

# Count barplot preview
p_bar_annot <- ggplot(mc_counts_by_annot_group, aes(x = annotation, y = n_metacells, fill = Group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = n_metacells), position = position_dodge(width = 0.8), vjust = -0.3, size = 3.5) +
  theme_bw() +
  labs(title = "Metacell Counts by Annotation and Group", x = "Annotation", y = "Number of Metacells")

p_bar_sample <- ggplot(mc_counts_by_group, aes(x = Sample, y = n_metacells, fill = annotation)) +
  geom_col() +
  facet_wrap(~ Group, scales = "free_x") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Metacell Counts by Sample, Group, and Annotation", x = "Sample", y = "Number of Metacells")

p_counts_combined <- p_bar_annot / p_bar_sample
ggsave(file.path(out_dir, "metacell_counts_preview.png"), p_counts_combined, width = 12, height = 10, dpi = 300)
ggsave(file.path(out_dir, "metacell_counts_preview.pdf"), p_counts_combined, width = 12, height = 10)

# QC plot: nFeature_RNA & nCount_RNA & density/overlap
mc_meta <- GetMetacellObject(seurat_obj)@meta.data
p_qc <- VlnPlot(GetMetacellObject(seurat_obj), features = c("nFeature_RNA", "nCount_RNA"), group.by = "annotation", pt.size = 0.2)
ggsave(file.path(out_dir, "metacell_qc_preview.png"), p_qc, width = 10, height = 5, dpi = 300)

cat("\n=== METACELL COUNT TABLE (BY ANNOTATION & GROUP) ===\n")
print(as.data.frame(mc_counts_by_annot_group))
cat("\n=== METACELL COUNT TABLE (BY ANNOTATION) ===\n")
print(as.data.frame(mc_counts_by_annot))
cat("\n=== METACELL COUNT TABLE (BY SAMPLE, GROUP, ANNOTATION) ===\n")
print(as.data.frame(mc_summary_table))
cat("\nDone.\n")
