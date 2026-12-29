suppressPackageStartupMessages({library(Seurat); library(hdWGCNA); library(ggplot2); library(patchwork)})
name <- 'MHb_neurons'
input <- '../metacell_preprocessing/MHb_neurons_metacell_checkpoint.rds'
x <- readRDS(input)
mc <- GetMetacellObject(x, name)
original_genes <- GetWGCNAGenes(x, name)
stopifnot(ncol(mc)>0, 'data' %in% Layers(mc[['RNA']]))
groups <- sort(unique(as.character(mc$annotation)))
x <- SetDatExpr(x, group_name=groups, group.by='annotation', use_metacells=TRUE, assay='RNA', layer='data', slot='data', wgcna_name=name)
dat <- GetDatExpr(x, name)
stopifnot(nrow(dat)==ncol(mc),setequal(rownames(dat),colnames(mc)))
genes_removed <- setdiff(original_genes, colnames(dat))
write.table(data.frame(gene=genes_removed),'genes_excluded_by_WGCNA_QC.tsv',sep='\t',quote=FALSE,row.names=FALSE)
powers <- c(1:10, seq(12,30,by=2))
r2_threshold <- 0.8
construction_power <- 7L
x <- TestSoftPowers(x, powers=powers, networkType='signed', corFnc='cor', corOptions=list(use='p', method='pearson'), RsquaredCut=r2_threshold, wgcna_name=name)
fit <- GetPowerTable(x, name)
fit$passes_R2_0.8 <- !is.na(fit$SFT.R.sq) & fit$SFT.R.sq >= r2_threshold
# hdWGCNA ConstructNetwork automatic rule: lowest tested passing power > min_power (default 3).
auto <- if(any(fit$passes_R2_0.8 & fit$Power>3)) min(fit$Power[fit$passes_R2_0.8 & fit$Power>3]) else NA_integer_
first <- if(any(fit$passes_R2_0.8)) min(fit$Power[fit$passes_R2_0.8]) else NA_integer_
fit$automatic_recommendation <- !is.na(auto) & fit$Power==auto
fit$used_for_construction <- fit$Power==construction_power
write.table(fit,'soft_power_diagnostics.tsv',sep='\t',quote=FALSE,row.names=FALSE)
soft_info <- data.frame(threshold=r2_threshold, minimum_passing_power=first, hdWGCNA_recommended_power=auto, construction_power=construction_power, construction_power_R2=fit$SFT.R.sq[fit$Power==construction_power])
write.table(soft_info,'soft_power_selection.tsv',sep='\t',quote=FALSE,row.names=FALSE)
print(soft_info)
plot_metric <- function(col, label, threshold=FALSE) {
  p <- ggplot(fit,aes(x=Power,y=.data[[col]])) + geom_line(color='gray55') + geom_vline(xintercept=construction_power,color='#C45217',linetype='dashed')
  if(!is.na(auto)) p <- p + geom_vline(xintercept=auto,color='#2166AC',linetype='dotted')
  if(threshold) p <- p + geom_hline(yintercept=r2_threshold,linetype='dashed',color='gray40')
  p + geom_point(size=2) + scale_x_continuous(breaks=c(1, 4, 7, 10, 14, 18, 22, 26, 30)) + labs(x='Soft power',y=label) + theme_bw(base_size=11)
}
p <- (plot_metric('SFT.R.sq','Scale-free fit (R²)',TRUE) + plot_metric('mean.k.','Mean connectivity')) / (plot_metric('median.k.','Median connectivity') + plot_metric('max.k.','Maximum connectivity')) + plot_annotation(title='MHb neuron metacells: soft-power diagnostics',subtitle=sprintf('Orange dashed: power 7 (used); blue dotted: automatic recommendation (%s); horizontal dashed: R² = 0.8',ifelse(is.na(auto),'none',auto)))
for (ext in c('pdf','png')) ggsave(paste0('soft_power_diagnostics.',ext),p,width=11,height=8,dpi=180)
x <- SetMetacellParams(x, GetWGCNAParams(x,name), name)
x <- ConstructNetwork(x, soft_power=construction_power, corType='pearson', networkType='signed', TOMType='signed', minModuleSize=50, mergeCutHeight=0.2, tom_outdir='TOM', tom_name=name, wgcna_name=name, maxBlockSize=30000, randomSeed=12345, cacheBase='.MHb_cache', saveIndividualTOMs=FALSE, nThreads=1, verbose=3)
net <- GetNetworkData(x,name)
modules <- GetModules(x,name)
stopifnot(length(net$dendrograms)==1L, nrow(modules)==ncol(dat), file.exists(net$TOMFiles), file.info(net$TOMFiles)$size>0, identical(modules$gene_name,colnames(dat)))
write.table(modules,'gene_modules.tsv',sep='\t',quote=FALSE,row.names=FALSE)
module_sizes <- as.data.frame(table(module=modules$module),responseName='genes')
module_sizes <- module_sizes[order(module_sizes$module=='grey',-module_sizes$genes),]
write.table(module_sizes,'module_sizes.tsv',sep='\t',quote=FALSE,row.names=FALSE)
saveRDS(net,'MHb_neurons_network.rds')
for(ext in c('pdf','png')) {
  if(ext=='pdf') pdf('network_dendrogram.pdf',width=14,height=6,useDingbats=FALSE) else png('network_dendrogram.png',width=2520,height=1080,res=180)
  PlotDendrogram(x,wgcna_name=name,main='MHb neurons: signed co-expression network (power 7)',groupLabels='Merged modules')
  dev.off()
}
writeLines(c('# MHb neuron signed co-expression network','',sprintf('- Input: %s normalized RNA metacells, pooled across all annotations, samples, and conditions; %s genes passed WGCNA checks (%s dropped).',nrow(dat),ncol(dat),length(genes_removed)),sprintf('- Automatic power at R² ≥ %.1f: %s (lowest tested passing power above 3, matching the hdWGCNA default). Lowest passing power without that guard: %s.',r2_threshold,ifelse(is.na(auto),'none',auto),ifelse(is.na(first),'none',first)),sprintf('- Power used: %s (scale-free fit R² = %.4f).',construction_power,soft_info$construction_power_R2),'- Network: Pearson, signed adjacency and signed TOM, one block, minimum module size 50, merge cut height 0.2.',sprintf('- Modules: %s non-grey modules; %s unassigned genes (grey).',sum(module_sizes$module!='grey'),sum(module_sizes$genes[module_sizes$module=='grey'])),'- Stopped after network construction and dendrogram export; no downstream module analysis was run.','- TOM file: `TOM/MHb_neurons_TOM.rda`. The network stores the TOM path as seen in the analysis workspace; update it if moving the files.'),'network_summary.md')
writeLines(capture.output(sessionInfo()),'session_info.txt')
cat(paste(readLines('network_summary.md'),collapse='\n'),'\n')
saveRDS(x,'MHb_neurons_network_checkpoint.rds')
