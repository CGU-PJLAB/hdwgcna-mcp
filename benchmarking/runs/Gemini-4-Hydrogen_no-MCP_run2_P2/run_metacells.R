library(Seurat)
library(hdWGCNA)
library(ggplot2)
library(dplyr)

set.seed(12345)

rds_path <- "/Users/USER/MCP_apps/goose_rerun_lane2/nomcp/singlecell-test/data/GSE208081_MHb_neuronmap.rds"
out_dir <- "/output/metacells"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load dataset and select MHb-Neuron cells using cell_type
seurat_obj <- readRDS(rds_path)
n_total_cells <- ncol(seurat_obj)
seurat_obj <- subset(seurat_obj, subset = cell_type == "MHb-Neuron")
n_selected_cells <- ncol(seurat_obj)
cat("Loaded cells:", n_total_cells, "| Selected MHb-Neuron cells:", n_selected_cells, "\n")

# Ensure default assay is RNA
DefaultAssay(seurat_obj) <- "RNA"

# 2. SetupForWGCNA: select genes expressed in at least 5% of cells
wgcna_name <- "MHb_Neuron_hdWGCNA"
seurat_obj <- SetupForWGCNA(
  seurat_obj,
  gene_select = "fraction",
  fraction = 0.05,
  assay = "RNA",
  wgcna_name = wgcna_name
)

wgcna_genes <- GetWGCNAGenes(seurat_obj, wgcna_name = wgcna_name)
cat("Selected WGCNA genes (>=5% of cells):", length(wgcna_genes), "\n")
writeLines(wgcna_genes, file.path(out_dir, "wgcna_selected_genes.txt"))

# 3. Construct metacells
# Independently for each combination of Sample, Group, cell_type, and annotation.
# Use annotation to label the metacell groups (ident.group = "annotation").
# k = 25, max_shared = 15, min_cells = 25, target_metacells = 100
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("Sample", "Group", "cell_type", "annotation"),
  ident.group = "annotation",
  k = 25,
  reduction = "harmony",
  assay = "RNA",
  layer = "counts",
  min_cells = 25,
  max_shared = 15,
  target_metacells = 100,
  verbose = FALSE,
  wgcna_name = wgcna_name
)

# 4. Normalize metacells
seurat_obj <- NormalizeMetacells(seurat_obj, wgcna_name = wgcna_name)

# Inspect metacell object and run stats
mc_obj <- GetMetacellObject(seurat_obj, wgcna_name = wgcna_name)
mc_meta <- mc_obj@meta.data
cat("Total metacells generated:", ncol(mc_obj), "\n")
cat("Metacell object dimensions:", nrow(mc_obj), "genes x", ncol(mc_obj), "metacells\n")
cat("Metacell metadata columns:", paste(colnames(mc_meta), collapse = ", "), "\n")

# Save metacell metadata and count table
write.csv(mc_meta, file.path(out_dir, "metacell_metadata.csv"), row.names = TRUE)

# Metacell count tables (by annotation, by Group, and by Sample x Group x cell_type x annotation)
mc_counts_by_group <- mc_meta %>%
  group_by(Sample, Group, cell_type, annotation) %>%
  summarise(n_metacells = n(), .groups = "drop")

cell_counts <- seurat_obj@meta.data %>%
  group_by(Sample, Group, cell_type, annotation) %>%
  summarise(n_input_cells = n(), .groups = "drop")

full_count_table <- cell_counts %>%
  full_join(mc_counts_by_group, by = c("Sample", "Group", "cell_type", "annotation")) %>%
  mutate(
    n_metacells = ifelse(is.na(n_metacells), 0L, n_metacells),
    met_min_cells_25 = n_input_cells >= 25
  ) %>%
  arrange(Group, Sample, annotation)

write.csv(full_count_table, file.path(out_dir, "metacell_count_table.csv"), row.names = FALSE)

# Summary count tables by annotation and by Group x annotation
mc_counts_by_annotation <- mc_meta %>%
  group_by(annotation) %>%
  summarise(n_metacells = n(), .groups = "drop") %>%
  arrange(annotation)
write.csv(mc_counts_by_annotation, file.path(out_dir, "metacell_counts_by_annotation.csv"), row.names = FALSE)

mc_counts_by_group_annot <- mc_meta %>%
  group_by(Group, annotation) %>%
  summarise(n_metacells = n(), .groups = "drop") %>%
  arrange(Group, annotation)
write.csv(mc_counts_by_group_annot, file.path(out_dir, "metacell_counts_by_Group_annotation.csv"), row.names = FALSE)

# Save run stats from hdWGCNA params
params <- GetWGCNAParams(seurat_obj, wgcna_name = wgcna_name)
if (!is.null(params$metacell_stats)) {
  write.csv(params$metacell_stats, file.path(out_dir, "metacell_run_stats.csv"), row.names = FALSE)
}

# 5. Compute PCA / Harmony / UMAP on metacell object for preview plots (standard hdWGCNA preview workflow)
seurat_obj <- ScaleMetacells(seurat_obj, features = wgcna_genes, wgcna_name = wgcna_name)
seurat_obj <- RunPCAMetacells(seurat_obj, features = wgcna_genes, npcs = 30, verbose = FALSE, wgcna_name = wgcna_name)
seurat_obj <- RunHarmonyMetacells(seurat_obj, group.by.vars = "Sample")
seurat_obj <- RunUMAPMetacells(seurat_obj, reduction = "harmony", dims = 1:30, verbose = FALSE)

# Preview plots
p_annot <- DimPlotMetacells(seurat_obj, group.by = "annotation", label = TRUE) +
  ggtitle("Metacells by Annotation (Harmony UMAP)")
p_group <- DimPlotMetacells(seurat_obj, group.by = "Group") +
  ggtitle("Metacells by Experimental Group (Harmony UMAP)")
p_sample <- DimPlotMetacells(seurat_obj, group.by = "Sample") +
  ggtitle("Metacells by Sample (Harmony UMAP)")

# Barplot of metacell counts per annotation split by Group
p_bar <- ggplot(mc_counts_by_group_annot, aes(x = annotation, y = n_metacells, fill = Group)) +
  geom_col(position = "dodge") +
  geom_text(aes(label = n_metacells), position = position_dodge(width = 0.9), vjust = -0.3, size = 3.5) +
  theme_bw() +
  labs(title = "Metacell Counts by Annotation and Group", x = "Annotation", y = "Number of Metacells")

# Barplot per Sample x Annotation
p_bar_sample <- ggplot(full_count_table %>% filter(n_metacells > 0),
                       aes(x = Sample, y = n_metacells, fill = annotation)) +
  geom_col() +
  facet_wrap(~ Group, scales = "free_x") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Metacell Counts by Sample, Group, and Annotation", x = "Sample", y = "Number of Metacells")

ggsave(file.path(out_dir, "metacells_umap_annotation.png"), p_annot, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(out_dir, "metacells_umap_group.png"), p_group, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(out_dir, "metacells_umap_sample.png"), p_sample, width = 7.5, height = 5.5, dpi = 300)
ggsave(file.path(out_dir, "metacells_counts_barplot_group_annotation.png"), p_bar, width = 7.5, height = 5, dpi = 300)
ggsave(file.path(out_dir, "metacells_counts_barplot_sample_annotation.png"), p_bar_sample, width = 9, height = 5.5, dpi = 300)

# Combined preview plot PDF
pdf(file.path(out_dir, "metacells_preview_plots.pdf"), width = 8, height = 6)
print(p_annot)
print(p_group)
print(p_sample)
print(p_bar)
print(p_bar_sample)
dev.off()

# Save updated Seurat object for subsequent stages
saveRDS(seurat_obj, "/output/seurat_hdwgcna_metacells.rds")

cat("\n--- Metacell Counts by Annotation ---\n")
print(as.data.frame(mc_counts_by_annotation))

cat("\n--- Metacell Counts by Group x Annotation ---\n")
print(as.data.frame(mc_counts_by_group_annot))

cat("\n--- Full Count Table (Sample x Group x cell_type x annotation) ---\n")
print(as.data.frame(full_count_table), row.names = FALSE)

cat("\nMetacell stage completed successfully.\n")
