suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(WGCNA)
  library(ggplot2)
  library(patchwork)
})

# Enable WGCNA multi-threading if available
allowWGCNAThreads()

rds_in <- "/output/metacells/seurat_metacells_normalized.rds"
out_dir <- "/output/network"
tom_dir <- file.path(out_dir, "TOM")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tom_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading normalized metacell Seurat object...\n")
seurat_obj <- readRDS(rds_in)

# Verify active WGCNA and metadata
cat("Active WGCNA:", seurat_obj@misc$active_wgcna, "\n")
mc_obj <- GetMetacellObject(seurat_obj)
cat("Metacell object dimensions:", nrow(mc_obj), "genes x", ncol(mc_obj), "metacells\n")
cat("WGCNA genes before SetDatExpr:", length(GetWGCNAGenes(seurat_obj)), "\n")

# SetDatExpr using normalized RNA expression data ("data" layer/slot) across all MHb-Neuron metacells
seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name = unique(as.character(mc_obj$annotation)),
  group.by = "annotation",
  assay = "RNA",
  slot = "data",
  layer = "data",
  use_metacells = TRUE
)

datExpr <- GetDatExpr(seurat_obj)
cat("datExpr dimensions (metacells x genes):", nrow(datExpr), "x", ncol(datExpr), "\n")
cat("WGCNA genes after goodGenes check:", length(GetWGCNAGenes(seurat_obj)), "\n")

# Test soft powers (signed network, Pearson correlation to match network construction; also note TestSoftPowers defaults)
# Wait: check whether TestSoftPowers should use corFnc="pearson" or default bicor?
# Let's run TestSoftPowers with networkType="signed", corFnc="pearson" (consistent with ConstructNetwork corType="pearson"),
# and check what RsquaredCut=0.8 gives. Let's inspect both or check standard hdWGCNA behavior.
seurat_obj <- TestSoftPowers(
  seurat_obj,
  networkType = "signed",
  corFnc = "cor",
  RsquaredCut = 0.8
)

power_table <- GetPowerTable(seurat_obj)
write.csv(power_table, file.path(out_dir, "soft_power_table.csv"), row.names = FALSE)
cat("\n--- Soft Power Table ---\n")
print(power_table)

# Determine automatically recommended power with R^2 >= 0.8 (matching hdWGCNA's Power > min_power = 3 / pickSoftThreshold R^2 >= 0.8)
r2_cut <- 0.8
rec_rows <- power_table[power_table$SFT.R.sq >= r2_cut, ]
auto_power_all <- if (nrow(rec_rows) > 0) min(rec_rows$Power) else NA
rec_rows_gt3 <- power_table[power_table$SFT.R.sq >= r2_cut & power_table$Power > 3, ]
auto_power_gt3 <- if (nrow(rec_rows_gt3) > 0) min(rec_rows_gt3$Power) else NA

cat(sprintf("\nAutomatically recommended soft power (SFT.R.sq >= 0.8): %s\n", as.character(auto_power_all)))
cat(sprintf("Automatically recommended soft power (SFT.R.sq >= 0.8 & Power > 3, hdWGCNA ConstructNetwork rule): %s\n", as.character(auto_power_gt3)))

# Save recommendation summary
rec_summary <- data.frame(
  r_squared_threshold = r2_cut,
  recommended_power_min = auto_power_all,
  recommended_power_gt3 = auto_power_gt3,
  sft_r_sq_at_recommended = if (!is.na(auto_power_all)) power_table$SFT.R.sq[power_table$Power == auto_power_all] else NA,
  mean_k_at_recommended = if (!is.na(auto_power_all)) power_table$mean.k.[power_table$Power == auto_power_all] else NA,
  specified_soft_power = 7,
  sft_r_sq_at_7 = power_table$SFT.R.sq[power_table$Power == 7],
  mean_k_at_7 = power_table$mean.k.[power_table$Power == 7]
)
write.csv(rec_summary, file.path(out_dir, "soft_power_recommendation.csv"), row.names = FALSE)

# Generate soft-power diagnostic plots (both highlighting auto-recommended and specified power=7)
plot_list_rec <- PlotSoftPowers(seurat_obj, selected_power = NULL)
p_soft_rec <- wrap_plots(plot_list_rec, ncol = 2) +
  plot_annotation(
    title = "Soft-Thresholding Power Diagnostics (Auto-recommended power highlighted)",
    subtitle = paste0("R^2 >= 0.8 recommended power = ", auto_power_all,
                      " | Specified network power = 7 (SFT.R.sq = ",
                      round(power_table$SFT.R.sq[power_table$Power == 7], 4), ")")
  )
ggsave(file.path(out_dir, "soft_power_diagnostics_recommended.png"), p_soft_rec, width = 11, height = 8, dpi = 300)

plot_list_7 <- PlotSoftPowers(seurat_obj, selected_power = 7)
p_soft_7 <- wrap_plots(plot_list_7, ncol = 2) +
  plot_annotation(
    title = "Soft-Thresholding Power Diagnostics (Selected Power = 7)",
    subtitle = paste0("Specified power = 7 (SFT.R.sq = ",
                      round(power_table$SFT.R.sq[power_table$Power == 7], 4),
                      ", mean.k = ", round(power_table$mean.k.[power_table$Power == 7], 2),
                      ") | Auto-recommended (R^2 >= 0.8) = ", auto_power_all)
  )
ggsave(file.path(out_dir, "soft_power_diagnostics.png"), p_soft_7, width = 11, height = 8, dpi = 300)

# Construct signed co-expression network with:
# - soft_power = 7
# - networkType = "signed"
# - TOMType = "signed"
# - corType = "pearson"
# - minModuleSize = 50
# - mergeCutHeight = 0.2
cat("\nConstructing co-expression network with soft_power = 7...\n")
seurat_obj <- ConstructNetwork(
  seurat_obj,
  soft_power = 7,
  tom_outdir = tom_dir,
  tom_name = "MHb_Neuron",
  overwrite_tom = TRUE,
  corType = "pearson",
  networkType = "signed",
  TOMType = "signed",
  minModuleSize = 50,
  mergeCutHeight = 0.2
)

# Extract and save module assignments and network object
modules <- GetModules(seurat_obj)
write.csv(modules, file.path(out_dir, "modules_table.csv"), row.names = FALSE)

mod_counts <- as.data.frame(table(module = modules$module, color = modules$color))
mod_counts <- mod_counts[mod_counts$Freq > 0, ]
mod_counts <- mod_counts[order(-mod_counts$Freq), ]
colnames(mod_counts)[3] <- "n_genes"
write.csv(mod_counts, file.path(out_dir, "module_gene_counts.csv"), row.names = FALSE)

cat("\n--- Module Gene Counts ---\n")
print(mod_counts, row.names = FALSE)

net <- GetNetworkData(seurat_obj)
saveRDS(net, file.path(out_dir, "wgcna_network.rds"))
saveRDS(seurat_obj, file.path(out_dir, "seurat_wgcna_network.rds"))

# Plot and save dendrogram
png(file.path(out_dir, "wgcna_dendrogram.png"), width = 12, height = 7, units = "in", res = 300)
PlotDendrogram(seurat_obj, main = "MHb-Neuron hdWGCNA Dendrogram (power=7, signed TOM, Pearson, minModuleSize=50, mergeCutHeight=0.2)")
dev.off()

pdf(file.path(out_dir, "wgcna_dendrogram.pdf"), width = 12, height = 7)
PlotDendrogram(seurat_obj, main = "MHb-Neuron hdWGCNA Dendrogram (power=7, signed TOM, Pearson, minModuleSize=50, mergeCutHeight=0.2)")
dev.off()

cat("\nNetwork construction complete. Files saved in:", out_dir, "\n")
