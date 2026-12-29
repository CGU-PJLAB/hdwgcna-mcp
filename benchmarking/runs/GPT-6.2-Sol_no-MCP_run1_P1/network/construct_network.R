suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
invisible(loadNamespace('hdWGCNA'))
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) setwd(args[1])
out <- 'network'
name <- 'MHb_Neuron'
cutoff <- 0.8
power <- 7L
set.seed(12345)
dir.create(file.path(out, 'TOM'), recursive = TRUE, showWarnings = FALSE)
x <- readRDS('metacells/MHb_Neuron_metacell_checkpoint.rds')
mc <- hdWGCNA::GetMetacellObject(x, wgcna_name = name)
metacell_params <- hdWGCNA::GetWGCNAParams(x, wgcna_name = name)
prior_genes <- hdWGCNA::GetWGCNAGenes(x, wgcna_name = name)
x <- hdWGCNA::SetDatExpr(x, group_name = 'MHb-Neuron', group.by = 'cell_type', use_metacells = TRUE, assay = 'RNA', slot = 'data', layer = 'data', wgcna_name = name)
d <- hdWGCNA::GetDatExpr(x, wgcna_name = name)
stopifnot(identical(rownames(d), colnames(mc)), all(colnames(d) %in% prior_genes), WGCNA::goodSamplesGenes(d, verbose = 0)$allOK)
cat('Expression matrix:', nrow(d), 'metacells by', ncol(d), 'genes\n')
x <- hdWGCNA::TestSoftPowers(x, networkType = 'signed', corFnc = 'cor', RsquaredCut = cutoff, wgcna_name = name)
pt <- hdWGCNA::GetPowerTable(x, wgcna_name = name)
passed <- is.finite(pt$SFT.R.sq) & pt$SFT.R.sq >= cutoff
recommend <- if (any(passed)) min(pt$Power[passed]) else NA_integer_
pt$meets_R2_threshold <- passed
pt$automatically_recommended <- !is.na(recommend) & pt$Power == recommend
pt$used_for_network <- pt$Power == power
stopifnot(sum(pt$used_for_network) == 1)
write.csv(pt, file.path(out, 'soft_power_diagnostics.csv'), row.names = FALSE)
cat('Recommended:', recommend, '; used:', power, '\n')
plot_data <- do.call(rbind, lapply(c('SFT.R.sq', 'mean.k.', 'median.k.', 'max.k.'), function(k) {
  data.frame(Power = pt$Power, value = pt[[k]], metric = k)
}))
plot_data$metric <- factor(plot_data$metric, levels = c('SFT.R.sq', 'mean.k.', 'median.k.', 'max.k.'),
                           labels = c('Scale-free fit (R²)', 'Mean connectivity', 'Median connectivity', 'Maximum connectivity'))
threshold_line <- data.frame(metric = 'Scale-free fit (R²)', cutoff = cutoff)
p <- ggplot(plot_data, aes(Power, value)) +
  geom_hline(data = threshold_line, aes(yintercept = cutoff), inherit.aes = FALSE, linetype = 'dotted') +
  geom_vline(xintercept = power, colour = '#B84E2E', linetype = 'dashed') +
  geom_line(colour = 'grey55') + geom_point(size = 1.8) + facet_wrap(~metric, scales = 'free_y') +
  scale_x_continuous(breaks = c(1, 4, 7, 10, 14, 18, 22, 26, 30)) +
  labs(title = 'MHb-Neuron metacell soft-power diagnostics',
       subtitle = if (is.na(recommend)) 'No tested power reached R² ≥ 0.8; orange marks the requested power 7' else paste0('Blue: lowest tested power with R² ≥ 0.8 (', recommend, '); orange: requested power (7)'),
       x = 'Soft power', y = NULL) + theme_bw(base_size = 12)
if (!is.na(recommend) && recommend != power) p <- p + geom_vline(xintercept = recommend, colour = '#1F6F9A', linetype = 'dotdash')
if (!is.na(recommend) && recommend == power) p <- p + labs(subtitle = 'Power 7 is both the lowest passing power and the requested network power (orange)')
ggsave(file.path(out, 'soft_power_diagnostics.png'), p, width = 9, height = 6, dpi = 200)
ggsave(file.path(out, 'soft_power_diagnostics.pdf'), p, width = 9, height = 6)
x <- hdWGCNA::ConstructNetwork(x, soft_power = power, tom_outdir = file.path(out, 'TOM'), tom_name = name,
  wgcna_name = name, networkType = 'signed', TOMType = 'signed', corType = 'pearson', minModuleSize = 50L,
  mergeCutHeight = 0.2, maxBlockSize = 30000, networkCalibration = 'none', saveIndividualTOMs = FALSE,
  nThreads = 1, verbose = 3)
net <- hdWGCNA::GetNetworkData(x, wgcna_name = name)
mod <- hdWGCNA::GetModules(x, wgcna_name = name)
stopifnot(length(net$dendrograms) == 1L, identical(mod$gene_name, colnames(d)), file.exists(net$TOMFiles))
sizes <- as.data.frame(table(as.character(mod$module)), stringsAsFactors = FALSE)
names(sizes) <- c('module', 'genes')
sizes$assigned <- sizes$module != 'grey'
stopifnot(all(sizes$genes[sizes$assigned] >= 50L))
# Store the host-visible path, which is mounted at the same path in this container.
host <- '/Users/USER/MCP_apps/goose_rerun_lane2/nomcp/outputs/GPT_NOMCP_P1'
host_tom <- file.path(host, out, 'TOM', paste0(name, '_TOM.rda'))
if (file.exists(host_tom)) net$TOMFiles <- host_tom
x <- hdWGCNA:::SetNetworkData(x, net, wgcna_name = name)
x@misc[[name]]$metacell_construction_params <- metacell_params
x@misc[[name]]$soft_power_recommendation <- list(R_squared_threshold = cutoff, recommended = recommend, used = power)
write.csv(mod, file.path(out, 'module_assignments.csv'), row.names = FALSE)
write.csv(sizes, file.path(out, 'module_sizes.csv'), row.names = FALSE)
write.csv(data.frame(TOM_index = seq_along(net$blockGenes[[1]]), gene_name = colnames(d)[net$blockGenes[[1]]]), file.path(out, 'TOM', 'TOM_gene_order.csv'), row.names = FALSE)
# Use block gene order for the color strip; WGCNA applies the leaf order internally.
plot_tree <- function() WGCNA::plotDendroAndColors(net$dendrograms[[1]], mod$color[net$blockGenes[[1]]],
  groupLabels = 'Merged modules', dendroLabels = FALSE, hang = 0.03,
  addGuide = TRUE, guideHang = 0.05, main = 'MHb-Neuron gene dendrogram | signed TOM, power 7')
pdf(file.path(out, 'network_dendrogram.pdf'), width = 14, height = 6)
plot_tree()
invisible(dev.off())
png(file.path(out, 'network_dendrogram.png'), width = 2800, height = 1200, res = 200)
plot_tree()
invisible(dev.off())
params <- list(power_used = power, R_squared_threshold = cutoff, auto_recommended_power = recommend,
  Pearson = TRUE, networkType = 'signed', TOMType = 'signed', minModuleSize = 50L, mergeCutHeight = 0.2,
  assay = 'RNA', layer = 'data', metacells = nrow(d), genes = ncol(d))
saveRDS(list(network = net, modules = mod, module_sizes = sizes, params = params, power_table = pt), file.path(out, 'network_results.rds'))
fit_at <- function(p) pt$SFT.R.sq[match(p, pt$Power)]
lines <- c(sprintf('Input: %d normalized MHb-Neuron metacells, %d genes (%d removed by expression QC)', nrow(d), ncol(d), length(prior_genes) - ncol(d)),
  sprintf('Diagnostic: signed network, Pearson correlation, R-squared threshold %.1f', cutoff),
  if (is.na(recommend)) 'Automatically recommended power: none of the tested powers meets the threshold' else sprintf('Automatically recommended power: %d (R-squared = %.6f)', recommend, fit_at(recommend)),
  sprintf('Network built at the requested power %d (R-squared = %.6f)', power, fit_at(power)),
  'Network: signed adjacency, signed TOM, Pearson correlation, minimum module size 50, merge cut height 0.2',
  sprintf('Assigned modules: %d; assigned genes: %d; unassigned (grey): %d', sum(sizes$assigned), sum(sizes$genes[sizes$assigned]), sum(sizes$genes[!sizes$assigned])),
  'Stopped after network construction; no downstream module characterization was run.')
writeLines(lines, file.path(out, 'network_summary.txt'))
writeLines(capture.output(sessionInfo()), file.path(out, 'session_info.txt'))
cat(lines, sep = '\n')
saveRDS(x, file.path(out, 'MHb_Neuron_network_checkpoint.rds'), compress = 'gzip')
