suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(ggplot2)
  library(patchwork)
})

set.seed(12345)

rds_path <- "/data/GSE208081_MHb_neuronmap.rds"
out_dir <- "/output/metacells"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading Seurat object...\n")
seurat_obj <- readRDS(rds_path)

# Subset to MHb-Neuron cells identified in cell_type
seurat_obj <- subset(seurat_obj, subset = cell_type == "MHb-Neuron")
cat("Filtered to MHb-Neuron cells:", ncol(seurat_obj), "cells x", nrow(seurat_obj), "genes\n")

# Setup for WGCNA: select genes expressed in at least 5% of cells using RNA assay
seurat_obj <- SetupForWGCNA(
  seurat_obj,
  gene_select = "fraction",
  fraction = 0.05,
  assay = "RNA",
  wgcna_name = "MHb_Neuron"
)

wgcna_genes <- GetWGCNAGenes(seurat_obj)
cat("Selected WGCNA genes (>= 5% cells):", length(wgcna_genes), "\n")

# Construct metacells
# Group by Sample, Group, cell_type, annotation; label metacell groups by annotation
# k = 25, max_shared = 15, min_cells = 25, target_metacells = 100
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
  slot = "counts",
  verbose = TRUE
)

# Normalize metacells
seurat_obj <- NormalizeMetacells(seurat_obj)

# Inspect metacell object and stats
mc_obj <- GetMetacellObject(seurat_obj)
cat("Metacell object:", ncol(mc_obj), "metacells x", nrow(mc_obj), "features\n")

# Print metacell run stats
run_stats <- seurat_obj@misc$MHb_Neuron$wgcna_params$metacell_stats
write.csv(run_stats, file.path(out_dir, "metacell_run_stats.csv"), row.names = FALSE)

# Generate count tables
# 1) Metacell counts by annotation
mc_meta <- mc_obj@meta.data
write.csv(mc_meta, file.path(out_dir, "metacell_metadata.csv"), row.names = TRUE)

count_by_group <- as.data.frame(table(
  Sample = mc_meta$Sample,
  Group = mc_meta$Group,
  cell_type = mc_meta$cell_type,
  annotation = mc_meta$annotation
))
count_by_group <- count_by_group[count_by_group$Freq > 0, ]
colnames(count_by_group)[colnames(count_by_group) == "Freq"] <- "n_metacells"

# Also merge original cell counts per group for completeness
orig_counts <- as.data.frame(table(
  Sample = seurat_obj$Sample,
  Group = seurat_obj$Group,
  cell_type = seurat_obj$cell_type,
  annotation = seurat_obj$annotation
))
colnames(orig_counts)[colnames(orig_counts) == "Freq"] <- "n_cells"
full_count_table <- merge(orig_counts, count_by_group,
                          by = c("Sample", "Group", "cell_type", "annotation"),
                          all.x = TRUE)
full_count_table <- full_count_table[full_count_table$n_cells > 0, ]
full_count_table$n_metacells[is.na(full_count_table$n_metacells)] <- 0
full_count_table$included_min_cells_25 <- full_count_table$n_cells >= 25
full_count_table <- full_count_table[order(full_count_table$Group, full_count_table$Sample, full_count_table$annotation), ]
write.csv(full_count_table, file.path(out_dir, "metacell_count_table_by_group.csv"), row.names = FALSE)

# Summary table by annotation and Group
count_by_annot <- as.data.frame.matrix(table(mc_meta$annotation, mc_meta$Group))
count_by_annot$Total_Metacells <- rowSums(count_by_annot)
count_by_annot <- cbind(annotation = rownames(count_by_annot), count_by_annot)
write.csv(count_by_annot, file.path(out_dir, "metacell_count_table_by_annotation.csv"), row.names = FALSE)

cat("\n--- Metacell Count Summary by Annotation & Group ---\n")
print(count_by_annot, row.names = FALSE)

cat("\n--- Metacell Count Table by (Sample, Group, cell_type, annotation) ---\n")
print(full_count_table, row.names = FALSE)

# Run standard metacell preview dimensionality reduction workflow
# Using VariableFeatures or WGCNA genes
cat("\nRunning ScaleMetacells, RunPCAMetacells, RunUMAPMetacells...\n")
seurat_obj <- ScaleMetacells(seurat_obj, features = VariableFeatures(seurat_obj))
seurat_obj <- RunPCAMetacells(seurat_obj, features = VariableFeatures(seurat_obj))
# Use harmony or pca on metacells; standard preview uses RunUMAPMetacells on pca
mc_pcs <- min(30, ncol(GetMetacellObject(seurat_obj)) - 1)
seurat_obj <- RunUMAPMetacells(seurat_obj, reduction = "pca", dims = 1:mc_pcs)

# Preview plots
p1 <- DimPlotMetacells(seurat_obj, group.by = "annotation") +
  ggtitle("Metacells colored by annotation") +
  umap_theme()
p2 <- DimPlotMetacells(seurat_obj, group.by = "Group") +
  ggtitle("Metacells colored by Group") +
  umap_theme()
p3 <- DimPlotMetacells(seurat_obj, group.by = "Sample") +
  ggtitle("Metacells colored by Sample") +
  umap_theme()

p_combined <- (p1 | p2) / (p3 | plot_spacer()) +
  plot_annotation(
    title = "hdWGCNA Metacells Preview (MHb-Neuron, k=25, max_shared=15, harmony reduction)",
    subtitle = paste0("Total metacells: ", ncol(mc_obj), " | WGCNA genes (>=5% cells): ", length(wgcna_genes))
  )

ggsave(file.path(out_dir, "metacells_preview_umap.png"), p_combined, width = 14, height = 10, dpi = 300)
ggsave(file.path(out_dir, "metacells_preview_by_annotation.png"), p1, width = 7, height = 6, dpi = 300)

# Barplot of metacell counts per annotation & Group
p_bar <- ggplot(full_count_table[full_count_table$n_metacells > 0, ],
                aes(x = annotation, y = n_metacells, fill = Group)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~Sample, scales = "free_y") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Metacell Counts per Sample, Group, and Annotation",
       x = "Annotation", y = "Number of Metacells")
ggsave(file.path(out_dir, "metacell_counts_barplot.png"), p_bar, width = 12, height = 8, dpi = 300)

# Save the Seurat object with normalized metacells for downstream steps
saveRDS(seurat_obj, file.path(out_dir, "seurat_metacells_normalized.rds"))
cat("\nSaved normalized metacell Seurat object and preview outputs to:", out_dir, "\n")
