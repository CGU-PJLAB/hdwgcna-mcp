options(warn=1)
suppressPackageStartupMessages({library(Seurat); library(hdWGCNA); library(ggplot2); library(patchwork)})
root <- '/Users/USER/MCP_apps/goose_rerun/nomcp/outputs/GPT_NOMCP_P5'
if (!file.exists(file.path(root,'metacell_construction','MHb_Neuron_metacell_prepared.rds'))) root <- '/output'
setwd(root)
out <- 'network_construction'
dir.create(out, showWarnings=FALSE)
write_tsv <- function(d, f) write.table(d, file.path(out,f), sep='\t', quote=FALSE, row.names=FALSE, na='NA')
input <- file.path('metacell_construction','MHb_Neuron_metacell_prepared.rds')
obj <- readRDS(input)
wname <- 'MHb_Neuron'
mc <- GetMetacellObject(obj,wname)
prior_genes <- GetWGCNAGenes(obj,wname)
stopifnot(ncol(mc)==1505L, length(prior_genes)==10321L, 'data' %in% Layers(mc[['RNA']]))
completed_mc_params <- obj@misc[[wname]]$wgcna_params
obj <- SetMetacellParams(obj, completed_mc_params, wgcna_name=wname)
obj <- SetDatExpr(obj, assay='RNA', layer='data', slot='data', use_metacells=TRUE, wgcna_name=wname, verbose=2)
x <- GetDatExpr(obj,wname)
stopifnot(identical(rownames(x),colnames(mc)), all(colnames(x) %in% prior_genes), nrow(x)==ncol(mc))
excluded <- setdiff(prior_genes,colnames(x))
write_tsv(data.frame(gene=excluded, reason=rep('Failed WGCNA goodGenes check',length(excluded))), 'excluded_genes.tsv')
cat('Network input:', nrow(x), 'metacells x',ncol(x),'genes; excluded',length(excluded),'genes\n')
threshold <- 0.8
actual <- 7L
powers <- c(1:10,seq(12,30,by=2))
obj <- TestSoftPowers(obj, powers=powers, networkType='signed', corFnc='cor', RsquaredCut=threshold, blockSize=1000, wgcna_name=wname)
pt <- as.data.frame(GetPowerTable(obj,wname))
stopifnot(all(pt$Power==powers), all(is.finite(pt$SFT.R.sq)))
eligible <- pt$Power[pt$SFT.R.sq >= threshold]
auto <- if (length(eligible)) min(eligible) else NA_integer_
# ConstructNetwork's optional automatic rule additionally requires Power > 3.
auto_hd <- if (any(eligible > 3)) min(eligible[eligible > 3]) else NA_integer_
pt$meets_r_squared_0_8 <- pt$SFT.R.sq >= threshold
pt$automatically_recommended <- !is.na(auto) & pt$Power==auto
pt$used_for_network <- pt$Power==actual
write_tsv(pt, 'soft_power_diagnostics.tsv')
write_tsv(data.frame(r_squared_threshold=threshold, recommended_power=auto, hdwgcna_auto_power_gt_3=auto_hd, network_power=actual, network_power_r_squared=pt$SFT.R.sq[pt$Power==actual]),'soft_power_selection.tsv')
print(pt)
label <- if (is.na(auto)) 'No tested power reached R² = 0.80' else paste0('Recommended power: ',auto,' (first tested power with R² ≥ 0.80)')
panel <- function(metric, ytitle, fit=FALSE) {
  p <- ggplot(pt, aes(x=Power,y=.data[[metric]])) +
    geom_vline(xintercept=actual,color='#00688B',linewidth=.5) +
    geom_line(color='grey65',linewidth=.4) + geom_point(color='grey30',size=1.3) +
    geom_point(data=pt[pt$used_for_network,],color='#00688B',size=2.1) +
    scale_x_continuous(breaks=c(1,seq(4,30,by=2))) +
    theme_bw(base_size=11) + labs(x='Soft power',y=ytitle)
  if (!is.na(auto) && auto!=actual) p <- p + geom_vline(xintercept=auto,color='#A04800',linetype='dotted',linewidth=.6) +
    geom_point(data=pt[pt$automatically_recommended,],color='#A04800',size=2.1)
  if (fit) p <- p + geom_hline(yintercept=threshold,linetype='dashed',color='grey35',linewidth=.5) + coord_cartesian(ylim=c(0,1))
  p
}
p <- (panel('SFT.R.sq','Scale-free topology fit (R²)',TRUE) + panel('mean.k.','Mean connectivity')) /
     (panel('median.k.','Median connectivity') + panel('max.k.','Maximum connectivity')) +
     plot_annotation(title='Soft-power diagnostics: MHb-Neuron metacells',subtitle=paste0(label,'\nNetwork power: 7 (solid blue line)'))
for (ext in c('pdf','png')) ggsave(file.path(out,paste0('soft_power_diagnostics.',ext)),p,width=11,height=8,dpi=200,bg='white')

tom_dir <- file.path(out,'TOM')
obj <- ConstructNetwork(obj, soft_power=actual, tom_outdir=tom_dir, tom_name='MHb_Neuron_signed_power7',
  wgcna_name=wname, maxBlockSize=30000, randomSeed=12345, corType='pearson', networkType='signed', TOMType='signed',
  minModuleSize=50, mergeCutHeight=0.2, networkCalibration='none', saveIndividualTOMs=FALSE,
  useDiskCache=FALSE, nThreads=1, verbose=3)
net <- GetNetworkData(obj,wname)
mods <- GetModules(obj,wname)
stopifnot(length(net$dendrograms)==1L, file.exists(net$TOMFiles[[1]]), identical(as.character(mods$gene_name),colnames(x)))
params <- obj@misc[[wname]]$wgcna_params
stopifnot(params$power==7, params$minModuleSize==50, params$mergeCutHeight==0.2, params$corType=='pearson', params$networkType=='signed', params$TOMType=='signed')
# Store a stand-alone copy of the network and a gene-order map for its TOM.
saveRDS(net,file.path(out,'MHb_Neuron_network.rds'),compress=FALSE)
write_tsv(data.frame(tom_index=seq_len(nrow(mods)),mods), 'gene_module_assignments.tsv')
size <- as.data.frame(table(module=as.character(mods$module)), stringsAsFactors=FALSE)
names(size)[2] <- 'gene_count'
size$assigned <- size$module != 'grey'
size <- size[order(!size$assigned,-size$gene_count,size$module),]
write_tsv(size,'module_sizes.tsv')
print(size)
# Use hclust order automatically in plotDendroAndColors via PlotDendrogram.
pdf(file.path(out,'network_dendrogram.pdf'),width=15,height=7,useDingbats=FALSE)
PlotDendrogram(obj,wgcna_name=wname,groupLabels='Merged modules', main='MHb-Neuron gene dendrogram | signed TOM, power 7')
dev.off()
png(file.path(out,'network_dendrogram.png'),width=3000,height=1400,res=200,type='cairo')
PlotDendrogram(obj,wgcna_name=wname,groupLabels='Merged modules', main='MHb-Neuron gene dendrogram | signed TOM, power 7')
dev.off()
saveRDS(net$dendrograms[[1]],file.path(out,'network_dendrogram.rds'))
saveRDS(obj,file.path(out,'MHb_Neuron_network_constructed.rds'),compress=FALSE)
num <- function(x) format(x,big.mark=',',trim=TRUE)
writeLines(c('# MHb-Neuron network construction', '',
  sprintf('- Input: %s existing metacells × %s genes from the normalized RNA `data` layer, pooled over all annotations, samples, and conditions. %d of the %s previously selected genes were excluded by `WGCNA::goodGenes`.',num(nrow(x)),num(ncol(x)),length(excluded),num(length(prior_genes))),
  sprintf('- Tested powers: %s, using Pearson correlation and a signed network.',paste(powers,collapse=', ')),
  if(is.na(auto)) '- Automatic recommendation at R² ≥ 0.80: none of the tested powers qualified.' else sprintf('- Automatic recommendation at R² ≥ 0.80: %d (lowest tested power that qualified; R² = %.4f).',auto,pt$SFT.R.sq[pt$Power==auto]),
  if(!identical(as.integer(auto),as.integer(auto_hd))) sprintf('- With hdWGCNA’s additional default requirement of power > 3, the recommendation is %s.',if(is.na(auto_hd)) 'none' else auto_hd) else NULL,
  sprintf('- Network power: **%d**, as specified (R² = %.4f at this power).',actual,pt$SFT.R.sq[pt$Power==actual]),
  '- Network: signed adjacency, signed TOM, Pearson correlation, minimum module size 50, merge cut height 0.2, one block.',
  sprintf('- Result: %s assigned modules (%s assigned genes); %s grey (unassigned) genes.',num(sum(size$assigned)),num(sum(size$gene_count[size$assigned])),num(sum(size$gene_count[!size$assigned]))),
  '- Network files: full Seurat checkpoint, stand-alone network RDS, TOM with its gene index in `gene_module_assignments.tsv`, module sizes, and the dendrogram (PDF, PNG, RDS).',
  '- Stopped after network construction and dendrogram. No downstream module or trait analysis was run.'),file.path(out,'network_summary.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
