suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(12345)

rds_path <- "/Users/USER/MCP_apps/goose_rerun_lane2/nomcp/singlecell-test/data/GSE208081_MHb_neuronmap.rds"
out_dir <- "/output/metacells"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("Loading Seurat object...\n")
seurat_obj <- readRDS(rds_path)
DefaultAssay(seurat_obj) <- "RNA"

# Identify MHb-Neuron cells using cell_type
cells_use <- colnames(seurat_obj)[seurat_obj$cell_type == "MHb-Neuron"]
cat("Identified", length(cells_use), "MHb-Neuron cells out of", ncol(seurat_obj), "total cells.\n")

# SetupForWGCNA: select genes expressed in at least 5% of cells in RNA assay
wgcna_name <- "MHb_Neuron"
seurat_obj <- SetupForWGCNA(
  seurat_obj,
  gene_select = "fraction",
  fraction = 0.05,
  assay = "RNA",
  wgcna_name = wgcna_name
)

wgcna_genes <- GetWGCNAGenes(seurat_obj)
cat("Selected", length(wgcna_genes), "WGCNA genes (expressed in >= 5% of cells).\n")

# Harmony dimensions
harmony_dims <- 1:ncol(Embeddings(seurat_obj, "harmony"))
cat("Using harmony reduction with dims 1:", max(harmony_dims), "\n", sep = "")

# Construct metacells
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("Sample", "Group", "cell_type", "annotation"),
  ident.group = "annotation",
  k = 25,
  reduction = "harmony",
  dims = harmony_dims,
  assay = "RNA",
  layer = "counts",
  cells.use = cells_use,
  min_cells = 25,
  max_shared = 15,
  target_metacells = 100,
  verbose = FALSE,
  wgcna_name = wgcna_name
)

# Normalize metacells
seurat_obj <- NormalizeMetacells(seurat_obj, wgcna_name = wgcna_name)

# Process metacells for preview UMAP / DimPlot visualization
seurat_obj <- ScaleMetacells(seurat_obj, features = VariableFeatures(seurat_obj), wgcna_name = wgcna_name)
seurat_obj <- RunPCAMetacells(seurat_obj, features = VariableFeatures(seurat_obj), npcs = 30, wgcna_name = wgcna_name, verbose = FALSE)
seurat_obj <- RunHarmonyMetacells(seurat_obj, group.by.vars = "Sample", verbose = FALSE)
seurat_obj <- RunUMAPMetacells(seurat_obj, reduction = "harmony", dims = 1:30, verbose = FALSE)

metacell_obj <- GetMetacellObject(seurat_obj, wgcna_name = wgcna_name)
cat("Metacell object created and normalized:\n")
print(metacell_obj)

# Save Seurat object with normalized metacells
saveRDS(seurat_obj, file = file.path(out_dir, "seurat_metacells_normalized.rds"))

# Save selected WGCNA genes
write.csv(data.frame(gene = wgcna_genes), file = file.path(out_dir, "wgcna_selected_genes_5pct.csv"), row.names = FALSE)

# Build count tables
mc_meta <- metacell_obj@meta.data
run_stats <- GetWGCNAParams(seurat_obj, wgcna_name = wgcna_name)$metacell_stats

# 1) Detailed count table per (Sample, Group, cell_type, annotation) including input cell counts and metacell counts + QC stats
input_counts <- seurat_obj@meta.data[cells_use, ] %>%
  group_by(Sample, Group, cell_type, annotation) %>%
  summarise(n_input_cells = n(), .groups = "drop") %>%
  mutate(across(c(Sample, Group, cell_type, annotation), as.character))

mc_counts_by_group <- mc_meta %>%
  group_by(Sample, Group, cell_type, annotation) %>%
  summarise(n_metacells = n(), .groups = "drop") %>%
  mutate(across(c(Sample, Group, cell_type, annotation), as.character))

run_stats_clean <- run_stats %>%
  mutate(across(c(Sample, Group, cell_type, annotation), as.character)) %>%
  select(Sample, Group, cell_type, annotation, max_shared, mean_shared, median_shared, density)

detailed_table <- input_counts %>%
  left_join(mc_counts_by_group, by = c("Sample", "Group", "cell_type", "annotation")) %>%
  left_join(run_stats_clean, by = c("Sample", "Group", "cell_type", "annotation")) %>%
  mutate(
    n_metacells = ifelse(is.na(n_metacells), 0L, n_metacells),
    status = case_when(
      n_input_cells < 25 ~ "excluded_below_min_cells_25",
      n_metacells == 0 ~ "failed_metacell_construction",
      TRUE ~ "constructed"
    )
  ) %>%
  arrange(Group, Sample, annotation)

write.csv(detailed_table, file = file.path(out_dir, "metacell_counts_by_sample_group_annotation.csv"), row.names = FALSE)

# 2) Summary count table by annotation and Group
summary_by_annotation_group <- mc_meta %>%
  group_by(annotation, Group) %>%
  summarise(n_metacells = n(), .groups = "drop") %>%
  pivot_wider(names_from = Group, values_from = n_metacells, values_fill = 0) %>%
  mutate(Total = rowSums(across(where(is.numeric)))) %>%
  arrange(annotation)

write.csv(summary_by_annotation_group, file = file.path(out_dir, "metacell_counts_summary_annotation_x_group.csv"), row.names = FALSE)

# 3) Summary count table by Sample and Group
summary_by_sample_group <- mc_meta %>%
  group_by(Sample, Group) %>%
  summarise(n_metacells = n(), .groups = "drop") %>%
  arrange(Group, Sample)

write.csv(summary_by_sample_group, file = file.path(out_dir, "metacell_counts_summary_sample_x_group.csv"), row.names = FALSE)

# Generate preview plots
p1 <- DimPlotMetacells(seurat_obj, group.by = "annotation", label = TRUE, repel = TRUE) +
  ggtitle("Metacells by annotation") + umap_theme()
p2 <- DimPlotMetacells(seurat_obj, group.by = "Group") +
  ggtitle("Metacells by Group") + umap_theme()
p3 <- DimPlotMetacells(seurat_obj, group.by = "Sample") +
  ggtitle("Metacells by Sample") + umap_theme()

combined_umap <- (p1 | p2 | p3) +
  plot_annotation(title = sprintf("MHb-Neuron Metacells UMAP Preview (n = %d metacells)", ncol(metacell_obj)))

ggsave(file.path(out_dir, "metacells_umap_preview.pdf"), combined_umap, width = 18, height = 5.5)
ggsave(file.path(out_dir, "metacells_umap_preview.png"), combined_umap, width = 18, height = 5.5, dpi = 300)

# Barplot of metacell counts per annotation x Group and per Sample
p_bar1 <- ggplot(mc_meta, aes(x = annotation, fill = Group)) +
  geom_bar(position = "dodge") +
  geom_text(stat = "count", aes(label = after_stat(count)), position = position_dodge(width = 0.9), vjust = -0.3, size = 3.5) +
  theme_bw() +
  labs(title = "Metacell Counts by Annotation and Group", x = "Annotation", y = "Number of Metacells")

p_bar2 <- ggplot(mc_meta, aes(x = Sample, fill = annotation)) +
  geom_bar(position = "stack") +
  facet_grid(~ Group, scales = "free_x", space = "free_x") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Metacell Counts by Sample, Group, and Annotation", x = "Sample", y = "Number of Metacells")

combined_counts_plot <- p_bar1 / p_bar2
ggsave(file.path(out_dir, "metacells_counts_barplot.pdf"), combined_counts_plot, width = 11, height = 9)
ggsave(file.path(out_dir, "metacells_counts_barplot.png"), combined_counts_plot, width = 11, height = 9, dpi = 300)

cat("\n--- Summary: Metacells by Annotation x Group ---\n")
print(as.data.frame(summary_by_annotation_group))

cat("\n--- Summary: Metacells by Sample x Group ---\n")
print(as.data.frame(summary_by_sample_group))

cat("\n--- Detailed Table (All 54 Combinations) ---\n")
print(as.data.frame(detailed_table))

cat("\nTotal metacells constructed:", ncol(metacell_obj), "\n")
cat("Metacell stage completed successfully. Results saved in:", out_dir, "\n")
