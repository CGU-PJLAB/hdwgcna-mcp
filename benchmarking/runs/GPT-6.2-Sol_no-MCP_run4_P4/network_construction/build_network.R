suppressPackageStartupMessages({library(Seurat); library(hdWGCNA); library(ggplot2); library(patchwork)})
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(args[1],mustWork=TRUE); setwd(root)
out <- 'network_construction'; tomdir <- file.path(out,'TOM')
wname <- 'MHb-Neuron'; cutoff <- .8; selected <- 7L; minimum_size <- 50L; merge_height <- .2
write_csv <- function(x,name) write.csv(x,file.path(out,name),row.names=FALSE,na='')
cat('Reading completed metacell checkpoint\n')
x <- readRDS(file.path('metacell_construction','mhb_metacell_checkpoint.rds'))
mc <- GetMetacellObject(x,wgcna_name=wname); stopifnot(all(mc$cell_type==wname))
genes_initial <- GetWGCNAGenes(x,wgcna_name=wname)
x <- SetDatExpr(x,group_name=wname,group.by='cell_type',use_metacells=TRUE,assay='RNA',slot='data',layer='data',wgcna_name=wname)
dat <- GetDatExpr(x,wgcna_name=wname)
stopifnot(nrow(dat)==ncol(mc),identical(rownames(dat),colnames(mc)),all(colnames(dat) %in% genes_initial))
good <- WGCNA::goodSamplesGenes(dat,verbose=0); stopifnot(good$allOK)
write_csv(data.frame(gene=genes_initial,included=genes_initial %in% colnames(dat)), 'network_gene_filter.csv')
cat('Testing soft powers on',nrow(dat),'metacells and',ncol(dat),'genes\n')
powers <- c(1:10,seq(12,30,2))
fit <- WGCNA::pickSoftThreshold(dat,RsquaredCut=cutoff,powerVector=powers,corFnc=WGCNA::cor,corOptions=list(use='p'),networkType='signed',verbose=3)
pt <- fit$fitIndices; rec <- fit$powerEstimate
eligible <- pt$Power[is.finite(pt$SFT.R.sq) & pt$SFT.R.sq >= cutoff & pt$Power > 3]
hd_rec <- if (length(eligible)) min(eligible) else NA_real_
cat('WGCNA recommended:',rec,'hdWGCNA automatic:',hd_rec,'requested:',selected,'\n')
x <- hdWGCNA:::SetPowerTable(x,pt,wgcna_name=wname)
write_csv(transform(pt,meets_R2_0_80=SFT.R.sq>=cutoff,WGCNA_recommended=!is.na(rec)&Power==rec,hdWGCNA_recommended=!is.na(hd_rec)&Power==hd_rec,used_for_network=Power==selected),'soft_power_diagnostics.csv')
write_csv(data.frame(R_squared_threshold=cutoff,WGCNA_recommended_power=rec,hdWGCNA_recommended_power=hd_rec,network_power=selected,R_squared_at_network_power=pt$SFT.R.sq[pt$Power==selected]),'soft_power_recommendation.csv')
plot_dat <- rbind(data.frame(Power=pt$Power,value=pt$SFT.R.sq,metric='Scale-free fit (R²)'),
 data.frame(Power=pt$Power,value=pt$mean.k.,metric='Mean connectivity'),data.frame(Power=pt$Power,value=pt$median.k.,metric='Median connectivity'),data.frame(Power=pt$Power,value=pt$max.k.,metric='Maximum connectivity'))
plot_dat$metric <- factor(plot_dat$metric,levels=unique(plot_dat$metric))
p <- ggplot(plot_dat,aes(Power,value))+geom_line(colour='grey55')+geom_point(size=1.6)+
 geom_hline(data=data.frame(metric=factor('Scale-free fit (R²)',levels=levels(plot_dat$metric)),value=cutoff),aes(yintercept=value),inherit.aes=FALSE,linetype='dashed')+
 geom_vline(xintercept=selected,colour='#B94339',linetype='dashed')+facet_wrap(~metric,scales='free_y')+
 scale_x_continuous(breaks=c(1,5,7,10,15,20,25,30))+theme_bw(base_size=12)+
 labs(title='MHb-Neuron soft-power diagnostics',subtitle=sprintf('Signed network, Pearson correlation | R² threshold %.2f | recommended: %s | used: %s',cutoff,if(is.na(hd_rec)) 'none' else hd_rec,selected),x='Soft power',y=NULL)
if (!is.na(hd_rec)) p <- p+geom_vline(xintercept=hd_rec,colour='#277DA1',linetype='dotted')
for (ext in c('png','pdf')) ggsave(file.path(out,paste0('soft_power_diagnostics.',ext)),p,width=10,height=7,dpi=180)
cat('Constructing signed Pearson network at power',selected,'\n')
x <- ConstructNetwork(x,soft_power=selected,tom_outdir=tomdir,tom_name=wname,overwrite_tom=TRUE,
  wgcna_name=wname,maxBlockSize=30000,randomSeed=12345,corType='pearson',networkType='signed',TOMType='signed',
  minModuleSize=minimum_size,mergeCutHeight=merge_height,verbose=3)
net <- GetNetworkData(x,wgcna_name=wname); mods <- GetModules(x,wgcna_name=wname)
stopifnot(length(net$dendrograms)==1L,nrow(mods)==ncol(dat),identical(as.character(mods$gene_name),colnames(dat)),all(file.exists(net$TOMFiles)))
block_idx <- net$blockGenes[[1]]; stopifnot(length(block_idx)==ncol(dat))
write_csv(data.frame(tom_index=seq_along(block_idx),gene_name=colnames(dat)[block_idx]),'tom_gene_order.csv')
write_csv(mods,'gene_modules.csv')
counts <- as.data.frame(table(as.character(mods$module)),stringsAsFactors=FALSE); names(counts) <- c('module','genes'); counts$assigned <- counts$module != 'grey'
stopifnot(all(counts$genes[counts$assigned]>=minimum_size))
write_csv(counts,'module_counts.csv')
for (ext in c('png','pdf')) {
  if(ext=='png') png(file.path(out,'network_dendrogram.png'),width=2400,height=1300,res=170) else pdf(file.path(out,'network_dendrogram.pdf'),width=14,height=7.5)
  cl <- as.character(mods$color[block_idx]); dc <- if(!is.null(net$unmergedColors)) cbind(net$unmergedColors[block_idx],cl) else cl
  WGCNA::plotDendroAndColors(net$dendrograms[[1]],dc,groupLabels=if(is.matrix(dc)) c('Before merging','Final modules') else 'Final modules',
    dendroLabels=FALSE,hang=.03,addGuide=TRUE,main='MHb-Neuron signed co-expression network (power 7)')
  dev.off()
}
params <- hdWGCNA:::GetWGCNAParams(x,wgcna_name=wname)
cat('Saving network checkpoint and standalone model\n')
saveRDS(list(network=net,parameters=params,modules=mods,power_diagnostics=pt,tom_relative_path=file.path('TOM',basename(net$TOMFiles)),tom_gene_order=colnames(dat)[block_idx]),file.path(out,'network_model.rds'))
saveRDS(x,file.path(out,'mhb_network_checkpoint.rds'))
msg <- c('# MHb-Neuron co-expression network','',
 sprintf('- Used %s normalized RNA metacells pooled across the retained samples, conditions, and annotations; %s of %s selected genes passed expression QC.',nrow(dat),ncol(dat),length(genes_initial)),
 sprintf('- Tested signed Pearson soft powers %s.',paste(powers,collapse=', ')),
 sprintf('- At R² ≥ %.2f, the hdWGCNA automatic recommendation was %s (lowest tested power above 3 that met the threshold). The WGCNA picker returned %s.',cutoff,if(is.na(hd_rec)) 'none' else hd_rec,if(is.na(rec)) 'no power' else rec),
 sprintf('- Built the network at the requested power %s (scale-free fit R² = %.4f).',selected,pt$SFT.R.sq[pt$Power==selected]),
 sprintf('- Signed adjacency, Pearson correlation, signed TOM, minimum module size %s, module merge cut height %.2f.',minimum_size,merge_height),
 sprintf('- Found %s modules containing %s genes; %s genes were unassigned (grey).',sum(counts$assigned),sum(counts$genes[counts$assigned]),sum(counts$genes[!counts$assigned])),
 '- Stopped after network construction; no downstream module eigengene, trait association, or hub-gene analysis was run.', '',
 'The TOM is stored separately in `TOM/`; `tom_gene_order.csv` gives its row/column order. `network_model.rds` is the standalone network model; `mhb_network_checkpoint.rds` contains the parent Seurat object and hdWGCNA network state.')
writeLines(msg,file.path(out,'network_report.md')); cat(paste(msg,collapse='\n'),'\n')
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
