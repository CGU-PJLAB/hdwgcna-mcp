suppressPackageStartupMessages({library(Seurat);library(hdWGCNA);library(ggplot2);library(patchwork)})
args <- commandArgs(trailingOnly=TRUE)
x <- readRDS(args[[1]])
out <- args[[2]]
w <- 'MHb_Neuron'; seed <- 208081L
set.seed(seed)
stopifnot(all(x$cell_type=='MHb-Neuron'), !anyNA(x$Sample))
DefaultAssay(x) <- 'RNA'
org <- GetModules(x,wgcna_name=w)
mods <- setdiff(levels(org$module),'grey')
expr <- LayerData(x,assay='RNA',layer='data')
stopifnot(identical(colnames(expr),colnames(x)),all(org$gene_name %in% rownames(expr)),all(colnames(x) %in% rownames(Embeddings(x[['neuron_umap']]))))
cat('Cells:',ncol(x),'Samples:',length(unique(x$Sample)),'Modules:',length(mods),'RNA data:',dim(expr),'\n')
# ScaleData registers the preprocessing step required for hdWGCNA's Harmony option.
# The eigengene routine itself scales all of the genes independently within each module.
original_harmony <- x[['harmony']]
original_scale <- LayerData(x,assay='RNA',layer='scale.data')
if (!any(grepl('ScaleData',names(x@commands)))) x <- ScaleData(x,features=head(org$gene_name,100),verbose=FALSE)
x <- ModuleEigengenes(x,group.by.vars='Sample',assay='RNA',verbose=FALSE,wgcna_name=w,project.dim=FALSE)
x[['harmony']] <- original_harmony
if(nrow(original_scale)>0) LayerData(x[['RNA']],layer='scale.data') <- original_scale else if('scale.data' %in% Layers(x[['RNA']])) LayerData(x[['RNA']],layer='scale.data') <- NULL
rm(original_scale,original_harmony)
h <- as.matrix(GetMEs(x,harmonized=TRUE,wgcna_name=w)); u <- as.matrix(GetMEs(x,harmonized=FALSE,wgcna_name=w))
stopifnot(identical(rownames(h),colnames(x)),identical(rownames(u),colnames(x)),all(is.finite(h)),all(is.finite(u)))
cat('Eigengenes complete\n')
# Sparse Pearson correlation: gene expression vs Sample-harmonized module eigengene.
# Preserve the input network's gene assignments, rather than reassigning by kME.
expr_genes <- expr[org$gene_name,,drop=FALSE]; n <- ncol(expr_genes)
hc <- sweep(h,2,colMeans(h),'-')
xs <- sqrt(pmax(0,Matrix::rowSums(expr_genes^2)-Matrix::rowSums(expr_genes)^2/n)); hs <- sqrt(colSums(hc^2))
kme <- as.matrix(expr_genes %*% hc)/outer(xs,hs)
check <- stats::cor(as.matrix(Matrix::t(expr_genes[seq_len(12),])),h)
stopifnot(isTRUE(all.equal(unname(check),unname(kme[seq_len(12),]),tolerance=1e-8)))
colnames(kme) <- paste0('kME_',colnames(h)); rownames(kme) <- org$gene_name
m <- cbind(org,kme[,paste0('kME_',levels(org$module)),drop=FALSE]); rownames(m) <- m$gene_name
x <- SetModules(x,m,wgcna_name=w)
stopifnot(all(is.finite(as.matrix(m[,grep('^kME_',names(m)),drop=FALSE]))))

# Reuse the signed TOM from network construction; explicitly honor its on-disk order.
net <- GetNetworkData(x,wgcna_name=w)
net$TOMFiles <- normalizePath(file.path(dirname(args[[1]]),'TOM','MHb_Neuron_TOM.rda'),mustWork=TRUE)
x <- SetNetworkData(x,net,wgcna_name=w)
tom_order <- read.csv(file.path(dirname(args[[1]]),'tom_gene_order.csv'))
te <- new.env(); load(net$TOMFiles[1],envir=te)
TOM <- as.matrix(te$consTomDS); dimnames(TOM) <- list(tom_order$gene,tom_order$gene)
rm(te); stopifnot(all(dim(TOM)==nrow(org)),setequal(tom_order$gene,org$gene_name))
# Symmetric within-module TOM degree, without self-edges.
deg <- do.call(rbind,lapply(mods,function(mod){
  g <- m$gene_name[m$module==mod]; sub <- TOM[g,g,drop=FALSE]; d <- rowSums(sub)-diag(sub)
  data.frame(gene_name=g,module=mod,degree=unname(d),weighted_degree=unname(d/max(d)))
}))
x <- SetDegrees(x,deg,wgcna_name=w)
m$assigned_module_kME <- NA_real_; for(mod in mods){i <- m$module==mod; m$assigned_module_kME[i] <- m[i,paste0('kME_',mod)]}
m$within_module_TOM_degree <- deg$degree[match(m$gene_name,deg$gene_name)]
m$normalized_within_module_TOM_degree <- deg$weighted_degree[match(m$gene_name,deg$gene_name)]
ranked <- do.call(rbind,lapply(mods,function(mod){
  t <- m[m$module==mod,c('gene_name','module','assigned_module_kME','within_module_TOM_degree')]; t <- t[order(-t$assigned_module_kME,t$gene_name),]; t$rank <- seq_len(nrow(t)); t
}))
hubs10 <- ranked[ranked$rank<=10,]; top25 <- ranked[ranked$rank<=25,]
write.csv(m,file.path(out,'module_assignments_and_connectivity.csv'),row.names=FALSE,na='')
write.csv(hubs10,file.path(out,'top_10_hub_genes_per_module.csv'),row.names=FALSE)
write.csv(top25,file.path(out,'ucell_top_25_genes_per_module.csv'),row.names=FALSE)
meta <- x[[]][rownames(h),c('Sample','Group','cell_type','annotation'),drop=FALSE]
write_cells <- function(data,name) write.csv(data.frame(cell_id=rownames(data),meta[rownames(data),,drop=FALSE],data,check.names=FALSE),file.path(out,name),row.names=FALSE)
write_cells(h,'harmonized_module_eigengenes.csv'); write_cells(u,'unadjusted_module_eigengenes.csv')
uc_genes <- setNames(lapply(mods,function(mod)top25$gene_name[top25$module==mod]),mods)
stopifnot(all(lengths(uc_genes)==25))
scores <- as.data.frame(UCell::ScoreSignatures_UCell(matrix=expr,features=uc_genes,maxRank=1500L,ncores=1L))
stopifnot(identical(rownames(scores),colnames(x)),all(is.finite(as.matrix(scores))),all(paste0(mods,'_UCell') %in% names(scores)))
scores <- scores[,paste0(mods,'_UCell'),drop=FALSE]; names(scores) <- mods
x <- SetModuleScores(x,scores,wgcna_name=w)
write_cells(scores,'ucell_module_scores.csv')
newmeta <- cbind(as.data.frame(h[,mods,drop=FALSE]),scores); names(newmeta) <- c(paste0('hME_',mods),paste0('UCell_',mods)); x <- AddMetaData(x,newmeta)
cat('Connectivity and UCell complete\n')

save_plot <- function(p,file,width,height){for(ext in c('pdf','png'))ggsave(file.path(out,paste0(file,'.',ext)),p,width=width,height=height,dpi=200,bg='white')}
barplots <- lapply(mods,function(mod){
  a <- hubs10[hubs10$module==mod,]; a$gene_name <- factor(a$gene_name,levels=rev(a$gene_name));
  ggplot(a,aes(assigned_module_kME,gene_name))+geom_col(fill=mod,width=.75)+labs(title=mod,y=NULL,x='Pearson kME')+theme_bw(base_size=10)
})
save_plot(wrap_plots(barplots,ncol=3)+plot_annotation(title='Top 10 hub genes per module'), 'kME_top_hubs',12,10)
plot_h <- ModuleFeaturePlot(x,module_names=mods,wgcna_name=w,reduction='neuron_umap',features='hMEs',point_size=.45)
plot_uc <- ModuleFeaturePlot(x,module_names=mods,wgcna_name=w,reduction='neuron_umap',features='scores',ucell=TRUE,point_size=.45)
save_plot(wrap_plots(plot_h,ncol=3)+plot_annotation(title='Module activity on neuron UMAP',subtitle='Eigengenes harmonized by Sample'), 'module_activity_neuron_umap',12,11)
save_plot(wrap_plots(plot_uc,ncol=3)+plot_annotation(title='UCell module scores on neuron UMAP',subtitle='Top 25 genes per module by kME'), 'ucell_scores_neuron_umap',12,11)
cor_me <- cor(h[,mods,drop=FALSE]); write.csv(cor_me,file.path(out,'module_eigengene_correlations.csv'))
corplot <- function(){corrplot::corrplot(cor_me,type='upper',method='ellipse',tl.col='black',tl.srt=45,addCoef.col='grey20',number.cex=.7,mar=c(0,0,3,0),title='Pearson correlations of Sample-harmonized eigengenes')}
pdf(file.path(out,'module_correlogram.pdf'),width=8,height=7); corplot(); invisible(dev.off())
png(file.path(out,'module_correlogram.png'),width=1600,height=1400,res=200); corplot(); invisible(dev.off())
cat('Activity and correlogram plots complete\n')

# Plot simple undirected TOM networks (no self-edges or duplicate pairs).
# For the small plot sample five distinct non-hubs per module, then 75% of edges.
set.seed(seed+1L)
small <- do.call(rbind,lapply(mods,function(mod){
  r <- ranked[ranked$module==mod,]; a <- r[c(1:3,sample(4:nrow(r),5)),]; a$is_hub <- a$rank<=3; a
}))
sub <- TOM[small$gene_name,small$gene_name]; si <- which(upper.tri(sub)&sub>0,arr.ind=TRUE)
se <- data.frame(from=rownames(sub)[si[,1]],to=colnames(sub)[si[,2]],TOM=sub[si]); n_se <- nrow(se)
se <- se[sample.int(n_se,round(.75*n_se)),]
graph <- igraph::graph_from_data_frame(se,directed=FALSE,vertices=small$gene_name)
xy <- igraph::layout_with_fr(graph,weights=igraph::E(graph)$TOM,niter=1200)
small$UMAP1 <- xy[,1]; small$UMAP2 <- xy[,2]; small$label <- ifelse(small$is_hub,small$gene_name,'')
write.csv(small,file.path(out,'hub_gene_network_nodes.csv'),row.names=FALSE);write.csv(se,file.path(out,'hub_gene_network_edges.csv'),row.names=FALSE)

# Gene-network UMAP: embed all assigned genes by their signed TOM profiles to 10 hubs per module.
set.seed(seed+2L)
allg <- m$gene_name[m$module!='grey']; hg <- hubs10$gene_name
prof <- TOM[allg,hg,drop=FALSE]
uv <- uwot::umap(prof,n_neighbors=25,metric='cosine',spread=1,min_dist=.4,n_threads=1,n_sgd_threads=1,verbose=FALSE)
nu <- data.frame(gene_name=allg,module=as.character(m[allg,'module']),UMAP1=uv[,1],UMAP2=uv[,2],is_hub=allg %in% hg,assigned_module_kME=m[allg,'assigned_module_kME'])
nu$label <- ifelse(nu$gene_name %in% hubs10$gene_name[hubs10$rank<=5],nu$gene_name,'')
ui <- which(prof>0,arr.ind=TRUE); gid <- ui[,1]; hid <- match(hg[ui[,2]],allg)
keep <- gid!=hid & (!(allg[gid] %in% hg) | gid<hid)
ue <- data.frame(from=allg[gid[keep]],to=allg[hid[keep]],TOM=prof[ui[keep,,drop=FALSE]])
n_ue <- nrow(ue); ue <- ue[sample.int(n_ue,round(.05*n_ue)),]
write.csv(nu,file.path(out,'gene_network_umap_nodes.csv'),row.names=FALSE);write.csv(ue,file.path(out,'gene_network_umap_edges.csv'),row.names=FALSE)
z <- data.frame(UMAP1=nu$UMAP1,UMAP2=nu$UMAP2,gene=nu$gene_name,module=factor(nu$module,levels=mods),color=nu$module,hub=ifelse(nu$is_hub,'hub','other'),kME=nu$assigned_module_kME)
x <- SetModuleUMAP(x,z,wgcna_name=w)

plot_net <- function(nodes,edges,title,subtitle,big=FALSE){
  i <- match(edges$from,nodes$gene_name); j <- match(edges$to,nodes$gene_name)
  edges$x <- nodes$UMAP1[i]; edges$y <- nodes$UMAP2[i]; edges$xend <- nodes$UMAP1[j]; edges$yend <- nodes$UMAP2[j]
  same <- nodes$module[i]==nodes$module[j]; edges$edgecolor <- ifelse(same,as.character(nodes$module[i]),'grey55')
  strength <- pmax(0,pmin(1,edges$TOM/max(edges$TOM)))
  edges$alpha <- if(big) ifelse(same,.035+.30*strength,.015+.09*strength) else ifelse(same,.12+.63*strength,.025+.24*strength)
  edges <- edges[order(edges$alpha),]; nn <- nodes[order(nodes$is_hub),]; labels <- nn[nzchar(nn$label),]
  cols <- setNames(mods,mods)
  ggplot()+geom_segment(data=edges,aes(x,y,xend=xend,yend=yend,alpha=alpha),colour=edges$edgecolor,linewidth=if(big).22 else .36)+scale_alpha_identity()+
    geom_point(data=nn,aes(UMAP1,UMAP2,colour=module,size=is_hub))+
    scale_size_manual(values=if(big)c('FALSE'=.7,'TRUE'=2.4) else c('FALSE'=2.2,'TRUE'=4.6),guide='none')+
    scale_colour_manual(values=cols,breaks=mods,name='Module')+
    ggrepel::geom_text_repel(data=labels,aes(UMAP1,UMAP2,label=label),seed=seed,max.overlaps=Inf,max.time=4,max.iter=15000,size=if(big)2.9 else 3.15,box.padding=.32,segment.alpha=.5,min.segment.length=0)+
    coord_equal(clip='off') + theme_void(base_size=12)+theme(legend.position='bottom',plot.margin=margin(12,20,12,20))+labs(title=title,subtitle=subtitle)
}
save_plot(plot_net(small,se,'Hub-gene network','3 hubs and 5 other genes per module; 75% of TOM connections sampled'),'hub_gene_network',13,10)
save_plot(plot_net(nu,ue,'Gene-network UMAP','10 hubs per module; 5% of gene-to-hub TOM connections sampled; top 5 hubs labeled',TRUE),'gene_network_umap',13,10)
cat('Gene networks complete\n')
stopifnot(all(table(as.character(small$module))==8),all(table(as.character(small$module[small$is_hub]))==3),all(table(nu$module[nu$is_hub])==10),all(table(nu$module[nzchar(nu$label)])==5))
saveRDS(x,file.path(out,'MHb_Neuron_module_analysis.rds'),compress='gzip')
report <- c(sprintf('Cells: %d MHb-Neuron cells from %d samples.',ncol(x),length(unique(x$Sample))),sprintf('Modules: %d; grey genes retain their original unassigned status.',length(mods)), 'Eigengenes: RNA data, first module PC; Harmony adjusted by Sample. Original Harmony and neuron_umap cell reductions retained.', 'Connectivity: Pearson kME to sample-adjusted eigengenes, no reassignment. Within-module degree: sum of non-self signed TOM weights.', 'UCell: top 25 genes per module by kME, maxRank 1500.', sprintf('Hub-gene network: %d nodes, %d of %d unique positive-weight edges shown.',nrow(small),nrow(se),n_se),sprintf('Gene-network UMAP: %d nodes, %d hubs, %d labels and %d of %d eligible unique positive-weight edges shown.',nrow(nu),length(hg),sum(nzchar(nu$label)),nrow(ue),n_ue),'Finished after these calculations and visualizations.')
writeLines(report,file.path(out,'stage_summary.txt'));writeLines(report)
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
