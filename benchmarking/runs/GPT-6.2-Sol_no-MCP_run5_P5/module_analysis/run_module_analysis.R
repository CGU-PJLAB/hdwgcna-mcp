options(warn=1)
suppressPackageStartupMessages({library(Seurat);library(hdWGCNA);library(ggplot2);library(patchwork)})
root <- '/Users/USER/MCP_apps/goose_rerun/nomcp/outputs/GPT_NOMCP_P5'
if (!file.exists(file.path(root,'network_construction','MHb_Neuron_network_constructed.rds'))) root <- '/output'
setwd(root)
out <- 'module_analysis'
dir.create(out,showWarnings=FALSE)
write_tsv <- function(d,f) write.table(d,file.path(out,f),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
plot_files <- function(p,f,w,h) {
  ggsave(file.path(out,paste0(f,'.pdf')),p,device=grDevices::cairo_pdf,width=w,height=h,bg='white')
  ggsave(file.path(out,paste0(f,'.png')),p,width=w,height=h,dpi=200,bg='white')
}
seed <- 42L
set.seed(seed)
w <- 'MHb_Neuron'
obj <- readRDS('network_construction/MHb_Neuron_network_constructed.rds')
cells <- colnames(obj)
stopifnot(all(obj$cell_type=='MHb-Neuron'),!anyNA(obj$Sample),nrow(Embeddings(obj[['neuron_umap']]))==length(cells))
original_harmony <- Embeddings(obj[['harmony']])
mods <- GetModules(obj,w)
genes <- as.character(mods$gene_name)
active <- setdiff(levels(mods$module),'grey')
stopifnot(length(active)==10L, !anyDuplicated(genes))
message('Computing sample-adjusted module eigengenes')
obj <- ModuleEigengenes(obj, group.by.vars='Sample', assay='RNA', wgcna_name=w, verbose=FALSE, project.dim=FALSE)
hme <- as.matrix(GetMEs(obj, harmonized=TRUE,wgcna_name=w))
me <- as.matrix(GetMEs(obj, harmonized=FALSE,wgcna_name=w))
stopifnot(identical(rownames(hme),cells),all(is.finite(hme)),all(is.finite(me)),identical(Embeddings(obj[['harmony']]),original_harmony),!identical(hme,me))
write_tsv(data.frame(cell_id=cells,Sample=obj$Sample,hme[,active,drop=FALSE],check.names=FALSE),'module_eigengenes_harmony.tsv')
write_tsv(data.frame(cell_id=cells,Sample=obj$Sample,me[,active,drop=FALSE],check.names=FALSE),'module_eigengenes_unadjusted.tsv')
cor_me <- cor(hme[,active,drop=FALSE])
write_tsv(data.frame(module=rownames(cor_me),cor_me,check.names=FALSE),'module_eigengene_correlations.tsv')
message('Computing Pearson kME and symmetric TOM connectivity')
# Same sparse Pearson calculation as hdWGCNA ModuleConnectivity; keep existing assignments.
sparse <- LayerData(obj,assay='RNA',layer='data')[genes,cells,drop=FALSE]
kme <- hdWGCNA:::corSparse(Matrix::t(sparse),hme[,levels(mods$module),drop=FALSE])
colnames(kme) <- paste0('kME_',levels(mods$module))
stopifnot(all(is.finite(kme)))
mods <- cbind(GetModules(obj,w)[,1:3],as.data.frame(kme))
mods$assigned_module_kME <- kme[cbind(seq_along(genes),match(paste0('kME_',mods$module),colnames(kme)))]
mods$assigned_module_kME[mods$module=='grey'] <- NA_real_
# Validate the Pearson calculation against stats::cor on a small slice.
stopifnot(max(abs(kme[1:10,]-cor(t(as.matrix(sparse[1:10,])),hme[,levels(mods$module)])))<1e-9)
rm(sparse,kme)
tom <- GetTOM(obj,w)
stopifnot(identical(rownames(tom),genes),identical(colnames(tom),genes))
degrees <- do.call(rbind,lapply(active,function(m) {
  g <- genes[mods$module==m]
  sub <- tom[g,g,drop=FALSE]
  d <- rowSums(sub)-diag(sub)
  data.frame(gene_name=g,module=m,degree=unname(d),weighted_degree=unname(d/max(d)))
}))
degrees$module <- factor(degrees$module,levels=levels(mods$module))
obj <- hdWGCNA:::SetDegrees(obj,degrees,wgcna_name=w)
mods$TOM_intramodular_degree <- degrees$degree[match(genes,degrees$gene_name)]
mods$TOM_normalized_degree <- degrees$weighted_degree[match(genes,degrees$gene_name)]
obj <- SetModules(obj,mods,wgcna_name=w)
write_tsv(data.frame(tom_index=seq_along(genes),mods),'module_assignments_and_connectivity.tsv')
ranked <- setNames(lapply(active,function(m) {
  d <- mods[mods$module==m,c('gene_name','module','assigned_module_kME','TOM_intramodular_degree')]
  d <- d[order(-d$assigned_module_kME,d$gene_name),]
  rownames(d) <- NULL
  d$rank <- seq_len(nrow(d))
  d[,c('module','rank','gene_name','assigned_module_kME','TOM_intramodular_degree')]
}),active)
rank_table <- function(n) do.call(rbind,lapply(ranked,head,n))
hub10 <- rank_table(10L)
sig25 <- rank_table(25L)
stopifnot(all(table(hub10$module)[active]==10L),all(table(sig25$module)[active]==25L))
write_tsv(hub10,'top10_hub_genes.tsv')
write_tsv(sig25,'ucell_top25_genes.tsv')
cols <- setNames(as.character(mods$color[match(active,mods$module)]),active)

message('Computing UCell scores')
signatures <- setNames(lapply(ranked,function(d) head(d$gene_name,25L)),active)
counts <- LayerData(obj,assay='RNA',layer='counts')
stopifnot(all(unlist(signatures,use.names=FALSE) %in% rownames(counts)))
scores <- as.data.frame(UCell::ScoreSignatures_UCell(matrix=counts,features=signatures,ncores=1,maxRank=1500))
stopifnot(all(paste0(active,'_UCell') %in% names(scores)),all(cells %in% rownames(scores)))
scores <- scores[cells,paste0(active,'_UCell'),drop=FALSE]
colnames(scores) <- active
stopifnot(all(is.finite(as.matrix(scores))),all(as.matrix(scores)>=0 & as.matrix(scores)<=1))
obj <- SetModuleScores(obj,scores,wgcna_name=w)
obj <- AddMetaData(obj,setNames(scores,paste0(active,'_UCell')))
write_tsv(data.frame(cell_id=cells,Sample=obj$Sample,setNames(scores,paste0(active,'_UCell')),check.names=FALSE),'ucell_module_scores.tsv')
rm(counts)

message('Rendering kME, cell UMAPs, and correlogram')
kme_plots <- lapply(active,function(m) {
  d <- hub10[hub10$module==m,]
  d$gene_name <- factor(d$gene_name,levels=rev(d$gene_name))
  ggplot(d,aes(assigned_module_kME,gene_name)) + geom_col(fill=cols[[m]],width=.72) +
    scale_x_continuous(limits=c(0,1),breaks=c(0,.25,.5,.75,1)) +
    labs(title=m,x='Pearson kME',y=NULL) + theme_bw(base_size=10) + theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank())
})
plot_files(wrap_plots(kme_plots,ncol=5)+plot_annotation(title='Top 10 hub genes per module',subtitle='Single-cell RNA expression vs. module eigengenes adjusted for Sample'), 'module_kME',16,8)
emb <- Embeddings(obj[['neuron_umap']])[cells,1:2,drop=FALSE]
cell_umaps <- function(values,is_score=FALSE) {
  panels <- lapply(active,function(m) {
    v <- values[,m]
    d <- data.frame(x=emb[,1],y=emb[,2],value=v)
    d <- d[order(d$value),]
    p <- ggplot(d,aes(x,y,color=value)) + geom_point(size=.38) + coord_equal() +
      labs(title=m,x='Neuron UMAP 1',y='Neuron UMAP 2',color=if(is_score) 'UCell' else 'hME') +
      theme_bw(base_size=9) + theme(panel.grid=element_blank(),axis.text=element_blank(),axis.ticks=element_blank(),legend.key.height=grid::unit(8,'mm'),legend.key.width=grid::unit(2.7,'mm'))
    if (is_score) p + scale_color_viridis_c(option='C',begin=.05,end=.93,limits=c(0,1),breaks=c(0,.5,1))
    else p + scale_color_gradient2(low='#313695',mid='grey96',high='#A50026',midpoint=0,limits=c(-1,1)*max(abs(v)),n.breaks=3)
  })
  wrap_plots(panels,ncol=5)+plot_annotation(title=if(is_score) 'UCell module scores on neuron_umap' else 'Sample-adjusted module activity on neuron_umap',subtitle=if(is_score) 'Top 25 genes per module ranked by kME' else 'Harmony adjustment by Sample; color range set per module')
}
plot_files(cell_umaps(hme),'module_activity_neuron_umap',16,7)
plot_files(cell_umaps(scores,TRUE),'ucell_scores_neuron_umap',16,7)
cdf <- as.data.frame(as.table(cor_me),stringsAsFactors=FALSE)
names(cdf) <- c('module1','module2','r')
cdf$module1 <- factor(cdf$module1,levels=active)
cdf$module2 <- factor(cdf$module2,levels=rev(active))
p <- ggplot(cdf,aes(module1,module2,fill=r)) + geom_tile(color='white') + geom_text(aes(label=sprintf('%.2f',r),color=abs(r)>.65),size=3) +
  scale_color_manual(values=c('black','white'),guide='none') + scale_fill_gradient2(low='#313695',mid='white',high='#A50026',limits=c(-1,1),name='Pearson r') +
  coord_equal() + labs(title='Module eigengene correlogram',subtitle='Harmony-adjusted eigengenes across MHb-Neuron cells',x=NULL,y=NULL) +
  theme_minimal(base_size=11)+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=45,hjust=1))
plot_files(p,'module_correlogram',8,7)

message('Rendering 3-hub / 5-additional-gene network')
set.seed(seed)
node_groups <- do.call(rbind,lapply(active,function(m) {
  d <- ranked[[m]]
  ii <- c(1:3,sample(4:nrow(d),5L,replace=FALSE))
  data.frame(gene=d$gene_name[ii],module=m,rank=d$rank[ii],hub=rep(c(TRUE,FALSE),c(3,5)))
}))
sub <- tom[node_groups$gene,node_groups$gene,drop=FALSE]
ids <- which(upper.tri(sub)&sub>0,arr.ind=TRUE)
make_edges <- function(g,ij,weights,prop,seed) {
  set.seed(seed)
  keep <- sort(sample.int(nrow(ij),round(prop*nrow(ij)),replace=FALSE))
  data.frame(from=g[ij[keep,1]],to=g[ij[keep,2]],TOM=weights[keep])
}
e1 <- make_edges(node_groups$gene,ids,sub[ids],.75,seed)
ns1 <- nrow(ids)
graph <- igraph::graph_from_data_frame(e1,directed=FALSE,vertices=node_groups)
set.seed(seed)
xy1 <- igraph::layout_with_fr(graph,weights=igraph::E(graph)$TOM,niter=1500,grid='nogrid')
node_groups$x <- xy1[,1]; node_groups$y <- xy1[,2]; node_groups$label <- ifelse(node_groups$hub,node_groups$gene,'')
add_coords <- function(e,n) {
  a <- match(e$from,n$gene); b <- match(e$to,n$gene)
  data.frame(e,x=n$x[a],y=n$y[a],xend=n$x[b],yend=n$y[b],module=ifelse(n$module[a]==n$module[b],n$module[a],'Between modules'))
}
network_plot <- function(n,e,title,subtitle,show_axes=FALSE) {
  d <- add_coords(e,n)
  p <- ggplot() +
    geom_segment(data=d[d$module=='Between modules',],aes(x,y,xend=xend,yend=yend,alpha=TOM),color='grey62',linewidth=if(show_axes) .10 else .22) +
    geom_segment(data=d[d$module!='Between modules',],aes(x,y,xend=xend,yend=yend,alpha=TOM,color=module),linewidth=if(show_axes) .13 else .29,show.legend=FALSE) +
    geom_point(data=n[!n$hub,],aes(x,y,color=module),size=if(show_axes) .65 else 2,show.legend=TRUE) +
    geom_point(data=n[n$hub,],aes(x,y,fill=module),shape=21,color='grey12',stroke=.40,size=if(show_axes) 1.9 else 3.5,show.legend=FALSE) +
    ggrepel::geom_text_repel(data=n[nzchar(n$label),],aes(x,y,label=label),size=if(show_axes) 2.6 else 3.2,seed=seed,max.overlaps=Inf, max.iter=30000,max.time=10,box.padding=.31,min.segment.length=0,segment.alpha=.66,show.legend=FALSE) +
    scale_color_manual(values=cols,breaks=active,name='Module') + scale_fill_manual(values=cols,guide='none') +
    scale_alpha_continuous(range=if(show_axes) c(.025,.32) else c(.12,.78),guide='none') +
    scale_x_continuous(expand=expansion(mult=.1)) + scale_y_continuous(expand=expansion(mult=.1)) +
    coord_equal(clip='off')+labs(title=title,subtitle=subtitle,x=if(show_axes) 'Gene UMAP 1' else NULL,y=if(show_axes) 'Gene UMAP 2' else NULL)
  if (show_axes) p+theme_bw(base_size=11)+theme(panel.grid=element_blank()) else p+theme_void(base_size=11)+theme(plot.margin=margin(12,12,12,12),legend.position='right')
}
plot_files(network_plot(node_groups,e1,'Hub-gene network','3 hub genes and 5 additional genes per module | 75% of eligible TOM connections shown'),'hub_gene_network',12,10)
write_tsv(node_groups,'hub_gene_network_nodes.tsv')
write_tsv(e1,'hub_gene_network_edges.tsv')

message('Embedding and rendering gene-network UMAP')
# hdWGCNA's gene-network UMAP uses each assigned gene’s TOM similarities to the top hub genes as features.
g <- genes[mods$module!='grey']
h <- hub10$gene_name
feature_mat <- tom[g,h,drop=FALSE]
set.seed(seed)
xy2 <- uwot::umap(feature_mat,n_neighbors=25,metric='cosine',spread=1,min_dist=.4,n_threads=1,n_sgd_threads=1,verbose=FALSE)
stopifnot(all(is.finite(xy2)))
node2 <- data.frame(gene=g,module=mods$module[match(g,genes)],x=xy2[,1],y=xy2[,2],hub=g %in% h)
label_genes <- rank_table(5L)$gene_name
node2$label <- ifelse(node2$gene %in% label_genes,node2$gene,'')
node2$kME <- mods$assigned_module_kME[match(g,genes)]
scaled <- ave(node2$kME,node2$module,FUN=function(v) (v-min(v))/diff(range(v)))
obj <- SetModuleUMAP(obj,data.frame(UMAP1=node2$x,UMAP2=node2$y,gene=g,module=node2$module,color=unname(cols[as.character(node2$module)]),hub=ifelse(node2$hub,'hub','other'),kME=scaled),wgcna_name=w)
# Use undirected, distinct gene-to-hub edges; drop loops and duplicate hub-hub pairs.
ids <- which(feature_mat>0,arr.ind=TRUE)
b <- match(h,g)[ids[,2]]
i <- ids[,1]
a <- i!=b & (!(i %in% match(h,g)) | i<b)
ns2 <- sum(a)
e2 <- make_edges(g,cbind(i[a],b[a]),feature_mat[ids[a,,drop=FALSE]],.05,seed)
stopifnot(sum(node2$hub)==100L,sum(nzchar(node2$label))==50L,all(table(node_groups$module)==8L))
plot_files(network_plot(node2,e2,'Gene-network UMAP','10 hub genes per module define the embedding | 5% of gene-to-hub TOM connections shown | 5 hub labels per module',TRUE),'gene_network_umap',13,10)
write_tsv(node2,'gene_network_umap_nodes.tsv')
write_tsv(e2,'gene_network_umap_edges.tsv')
write_tsv(data.frame(plot=c('Hub-gene network','Gene-network UMAP'),nodes=c(nrow(node_groups),nrow(node2)),eligible_edges=c(ns1,ns2),displayed_edges=c(nrow(e1),nrow(e2)),requested_fraction=c(.75,.05),displayed_fraction=c(nrow(e1)/ns1,nrow(e2)/ns2)),'network_plot_edge_counts.tsv')
rm(tom,feature_mat)
obj@misc[[w]]$module_analysis_params <- list(eigengene_harmony_covariate='Sample',kME_correlation='Pearson',preserve_network_modules=TRUE,UCell_top_genes=signatures,UCell_maxRank=1500,plot_seed=seed,hub_network_edge_fraction=.75,gene_umap_edge_fraction=.05)
stopifnot(identical(as.character(GetModules(obj,w)$module),as.character(mods$module)),file.exists(GetNetworkData(obj,w)$TOMFiles[[1]]))
message('Saving updated Seurat object')
saveRDS(obj,file.path(out,'MHb_Neuron_module_analyzed.rds'),compress=FALSE)
writeLines(c('# MHb-Neuron module analysis','',
  sprintf('- Analyzed %s MHb-Neuron cells across %d samples using the previously constructed network. Original module assignments were retained.',format(length(cells),big.mark=','),length(unique(obj$Sample))),
  '- Eigengenes are first principal components of scaled single-cell RNA expression, with Harmony applied by `Sample`. kME is Pearson correlation with the adjusted eigengenes. TOM degree is the sum of within-module signed TOM weights, excluding self-connections.',
  '- Ranked hubs by descending signed kME in their assigned modules. Grey denotes unassigned genes and is excluded from hub ranking, score calculation, and plots.',
  '- UCell used the top 25 genes by kME per module, single-cell RNA counts, and maxRank 1,500. Scores are stored in both the hdWGCNA analysis and Seurat metadata.',
  sprintf('- Hub-gene network: %d nodes, %d of %d eligible undirected edges displayed (75%%); 3 hubs plus 5 other genes per module.',nrow(node_groups),nrow(e1),ns1),
  sprintf('- Gene-network UMAP: %d assigned genes embedded using TOM similarity to 10 hubs per module; %d of %d eligible gene-to-hub edges displayed (5%%, rounded); 5 hub labels per module.',nrow(node2),nrow(e2),ns2),
  '- Edge samples were drawn without replacement with a fixed seed; self-loops and duplicate edges were excluded.',
  '- Stopped after module calculations, exports, and visualizations. No trait association, enrichment, or other downstream analysis was run.'),file.path(out,'module_analysis_summary.md'))
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
