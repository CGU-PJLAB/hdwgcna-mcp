suppressPackageStartupMessages({library(Seurat); library(hdWGCNA); library(ggplot2); library(patchwork)})
args <- commandArgs(trailingOnly=TRUE)
x <- readRDS(args[[1]])
out <- args[[2]]
w <- 'MHb_Neuron'
input_genes <- GetWGCNAGenes(x,wgcna_name=w)
mc <- GetMetacellObject(x,wgcna_name=w)
stopifnot(ncol(mc)==1506L,all(mc$cell_type=='MHb-Neuron'))
x <- SetDatExpr(x,group_name='MHb-Neuron',group.by='cell_type',use_metacells=TRUE,assay='RNA',slot='data',layer='data',wgcna_name=w)
dat <- GetDatExpr(x,wgcna_name=w)
stopifnot(nrow(dat)==ncol(mc),identical(rownames(dat),colnames(mc)))
cat('Input dimensions (metacells, genes):',dim(dat),'\n')
write.csv(data.frame(gene=setdiff(input_genes,colnames(dat))),file.path(out,'genes_removed_by_wgcna_qc.csv'),row.names=FALSE)
threshold <- 0.8
build_power <- 7L
x <- TestSoftPowers(x,networkType='signed',corFnc=WGCNA::cor,RsquaredCut=threshold,wgcna_name=w)
pt <- GetPowerTable(x,wgcna_name=w)
qualifies <- !is.na(pt$SFT.R.sq) & pt$SFT.R.sq >= threshold
rec <- if(any(qualifies)) min(pt$Power[qualifies]) else NA_integer_
# hdWGCNA's ConstructNetwork additionally requires automatic power > min_power (default 3).
qual_hd <- qualifies & pt$Power > 3
rec_hd <- if(any(qual_hd)) min(pt$Power[qual_hd]) else NA_integer_
fit7 <- pt$SFT.R.sq[match(build_power,pt$Power)]
cat('Recommended at 0.8:',rec,'; hdWGCNA automatic with default minimum:',rec_hd,'; power 7 R²:',fit7,'\n')
write.csv(pt,file.path(out,'soft_power_diagnostics.csv'),row.names=FALSE)
write.csv(data.frame(r_squared_threshold=threshold,recommended_power=rec,hdWGCNA_default_min_power_recommendation=rec_hd,network_power=build_power,network_power_r_squared=fit7),file.path(out,'soft_power_selection.csv'),row.names=FALSE)
label <- if(is.na(rec)) 'No tested power reached R² = 0.80' else paste('Recommended power:',rec)
metric_plot <- function(var,ylabel,fit=FALSE){
  g <- ggplot(pt,aes(Power,.data[[var]])) +
    geom_line(colour='grey65') + geom_point(size=1.9,colour='grey35') +
    geom_vline(xintercept=build_power,colour='#BF551C',linewidth=0.65,linetype='dotted') +
    geom_point(data=pt[pt$Power==build_power,],colour='#BF551C',size=2.8) +
    scale_x_continuous(breaks=c(1,5,7,10,15,20,25,30)) +
    labs(x='Soft power',y=ylabel) + theme_bw(base_size=12)
  if(!is.na(rec)) g <- g + geom_vline(xintercept=rec,colour='#2873A6',linewidth=0.65,linetype='longdash') + geom_point(data=pt[pt$Power==rec,],colour='#2873A6',size=2.3,shape=1)
  if(fit) g <- g + geom_hline(yintercept=threshold,linetype='dashed') + expand_limits(y=threshold)
  g
}
subtit <- if(is.na(rec)) 'Dotted orange: construction power 7' else 'Dashed blue: recommendation; dotted orange: construction power 7'
p <- wrap_plots(metric_plot('SFT.R.sq','Scale-free fit (R²)',TRUE),metric_plot('mean.k.','Mean connectivity'),metric_plot('median.k.','Median connectivity'),metric_plot('max.k.','Maximum connectivity'),ncol=2) + plot_annotation(title=label,subtitle=subtit)
for(ext in c('pdf','png')) ggsave(file.path(out,paste0('soft_power_diagnostics.',ext)),p,width=11,height=8,dpi=200,bg='white')

# Keep the TOM external and use one block for all genes.
x <- ConstructNetwork(x,soft_power=build_power,tom_outdir=file.path(out,'TOM'),tom_name='MHb_Neuron',networkType='signed',TOMType='signed',corType='pearson',minModuleSize=50,mergeCutHeight=0.2,maxBlockSize=30000,verbose=3,wgcna_name=w)
net <- GetNetworkData(x,wgcna_name=w)
mods <- GetModules(x,wgcna_name=w)
stopifnot(length(net$dendrograms)==1L,all(file.exists(net$TOMFiles)),nrow(mods)==ncol(dat),setequal(mods$gene_name,colnames(dat)))
module_sizes <- as.data.frame(table(as.character(mods$module)),stringsAsFactors=FALSE)
names(module_sizes) <- c('module','n_genes')
module_sizes$assigned <- module_sizes$module!='grey'
module_sizes <- module_sizes[order(!module_sizes$assigned,-module_sizes$n_genes,module_sizes$module),]
stopifnot(all(module_sizes$n_genes[module_sizes$assigned]>=50L))
write.csv(mods,file.path(out,'gene_module_assignments.csv'),row.names=FALSE)
write.csv(module_sizes,file.path(out,'module_sizes.csv'),row.names=FALSE)
write.csv(data.frame(tom_index=seq_along(net$blockGenes[[1]]),gene=colnames(dat)[net$blockGenes[[1]]]),file.path(out,'tom_gene_order.csv'),row.names=FALSE)
main <- 'MHb-Neuron: signed TOM dendrogram (Pearson, power 7)'
pdf(file.path(out,'network_dendrogram.pdf'),width=15,height=7,useDingbats=FALSE)
PlotDendrogram(x,wgcna_name=w,main=main); dev.off()
png(file.path(out,'network_dendrogram.png'),width=3000,height=1400,res=200)
PlotDendrogram(x,wgcna_name=w,main=main); dev.off()
net$TOMFiles <- file.path('TOM',basename(net$TOMFiles))
saveRDS(net,file.path(out,'MHb_Neuron_network.rds'))
saveRDS(x,file.path(out,'MHb_Neuron_network_checkpoint.rds'),compress='gzip')
report <- capture.output({
  cat('Expression: LogNormalized RNA, all',nrow(dat),'MHb-Neuron metacells pooled across samples and annotations.\n')
  cat('Genes:',ncol(dat),'retained of',length(input_genes),'after WGCNA goodGenes QC.\n')
  cat('Soft-power test: signed adjacency, Pearson correlation; tested',paste(pt$Power,collapse=', '),'\n')
  cat('Recommended power (lowest tested R² >= 0.8):',if(is.na(rec)) 'none' else rec,'\n')
  if(!is.na(rec)) cat('Recommended power R²:',pt$SFT.R.sq[pt$Power==rec],'\n')
  cat('Construction power:',build_power,' | scale-free fit R²:',fit7,'\n')
  cat('Network: signed, Pearson, signed TOM, minimum module size 50, merge cut height 0.2.\n')
  cat('Modules:',sum(module_sizes$assigned),' | unassigned genes:',sum(module_sizes$n_genes[!module_sizes$assigned]),'\n')
  print(module_sizes,row.names=FALSE)
  cat('Checkpoint references the external TOM under its container path. The standalone network RDS records the TOM path relative to this stage directory.\n')
  cat('Stopped after network construction; no downstream module analysis was performed.\n')
})
writeLines(report,file.path(out,'stage_summary.txt')); writeLines(report)
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
