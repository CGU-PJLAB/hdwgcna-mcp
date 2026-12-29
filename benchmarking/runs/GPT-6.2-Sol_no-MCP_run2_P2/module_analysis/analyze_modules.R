suppressPackageStartupMessages({library(Seurat); library(hdWGCNA); library(ggplot2); library(patchwork)})
options(Seurat.object.assay.version='v5')
set.seed(2026)
name <- 'MHb_neurons'
x <- readRDS('../network_construction/MHb_neurons_network_checkpoint.rds')
stopifnot(all(x$cell_type=='MHb-Neuron'), !anyNA(x$Sample))
DefaultAssay(x) <- 'RNA'
net <- GetNetworkData(x,name)
net$TOMFiles <- normalizePath('../network_construction/TOM/MHb_neurons_TOM.rda',mustWork=TRUE)
x <- SetNetworkData(x,net,name)
mods <- GetModules(x,name)[,c('gene_name','module','color')]
allmods <- levels(mods$module)
realmods <- setdiff(allmods,'grey')
exp <- LayerData(x,assay='RNA',layer='data')[mods$gene_name,colnames(x),drop=FALSE]
meta <- x[[]]
write_tsv <- function(d, f) write.table(d,f,sep='\t',quote=FALSE,row.names=FALSE,na='NA')
write_cells <- function(mat,f) write_tsv(data.frame(cell_id=rownames(mat),Sample=meta[rownames(mat),'Sample'],Group=meta[rownames(mat),'Group'],mat,check.names=FALSE),f)
# Implement hdWGCNA's per-module ScaleData -> PCA -> Harmony workflow explicitly
# so the original cell-level harmony, PCA and scaled expression remain untouched.
mes <- hmes <- matrix(NA_real_,ncol(x),length(allmods),dimnames=list(colnames(x),allmods))
for (mod in allmods) {
  message('Sample-adjusted eigengene: ',mod)
  genes <- mods$gene_name[mods$module==mod]
  expr <- exp[genes,,drop=FALSE]
  sub <- CreateSeuratObject(counts=expr, assay='RNA')
  LayerData(sub,assay='RNA',layer='data') <- expr
  sub <- ScaleData(sub, features=genes, verbose=FALSE)
  sub <- RunPCA(sub, features=genes, npcs=50, seed.use=2026, verbose=FALSE)
  pca <- Embeddings(sub[['pca']])
  align <- if(cor(Matrix::colMeans(expr),pca[,1])<0) -1 else 1
  adj <- harmony::RunHarmony(data_mat=pca,meta_data=meta[rownames(pca),,drop=FALSE],vars_use='Sample',verbose=FALSE,ncores=1)
  stopifnot(identical(rownames(pca),colnames(x)), nrow(adj)==ncol(x), all(is.finite(adj[,1])))
  mes[,mod] <- align*pca[,1]
  hmes[,mod] <- align*adj[,1]
  loads <- Loadings(sub[['pca']])[,1]*align
  x <- SetMELoadings(x,loads,harmonized=FALSE,wgcna_name=name)
  x <- SetMELoadings(x,loads,harmonized=TRUE,wgcna_name=name)
  rm(sub,expr,pca,adj)
}
x <- SetMEs(x,mes,harmonized=FALSE,wgcna_name=name)
x <- SetMEs(x,hmes,harmonized=TRUE,wgcna_name=name)
write_cells(mes,'module_eigengenes_unadjusted.tsv')
write_cells(hmes,'module_eigengenes_sample_adjusted.tsv')
# Sparse Pearson correlation of normalized single-cell expression with adjusted eigengenes.
kmes <- get('corSparse',asNamespace('hdWGCNA'))(Matrix::t(exp),hmes)
stopifnot(identical(dim(kmes),c(nrow(mods),length(allmods))))
rownames(kmes) <- mods$gene_name; colnames(kmes) <- paste0('kME_',allmods)
mods <- cbind(mods,as.data.frame(kmes))
x <- SetModules(x,mods,name)
write_tsv(mods,'module_assignments_and_kME.tsv')
ranks <- do.call(rbind,lapply(realmods,function(mod) {
  a <- mods[mods$module==mod,]
  a <- data.frame(gene_name=a$gene_name,module=mod,kME=a[[paste0('kME_',mod)]])
  a <- a[order(-a$kME,a$gene_name,na.last=NA),]
  a$rank <- seq_len(nrow(a)); a
}))
top10 <- ranks[ranks$rank<=10,]; top25 <- ranks[ranks$rank<=25,]
stopifnot(all(table(top10$module)==10),all(table(top25$module)==25))
write_tsv(top10,'top_10_hub_genes.tsv')
write_tsv(top25,'top_25_UCell_signature_genes.tsv')
TOM <- GetTOM(x,name)
stopifnot(isSymmetric(TOM), identical(rownames(TOM),mods$gene_name))
degrees <- do.call(rbind,lapply(allmods,function(mod) {
  genes <- mods$gene_name[mods$module==mod]
  a <- TOM[genes,genes,drop=FALSE]; diag(a) <- 0
  d <- rowSums(a)
  data.frame(gene_name=genes,module=factor(mod,levels=allmods),degree=unname(d),weighted_degree=unname(if(max(d)>0) d/max(d) else d))
}))
x <- SetDegrees(x,degrees,name)
write_tsv(degrees,'intramodular_TOM_connectivity.tsv')
message('Computing UCell scores')
signatures <- split(top25$gene_name,top25$module)
scored <- UCell::AddModuleScore_UCell(x,features=signatures,assay='RNA',slot='counts',name='_UCell',ncores=1)
scores <- scored[[]][colnames(x),paste0(realmods,'_UCell'),drop=FALSE]
x <- AddMetaData(x,scores)
colnames(scores)<-realmods
x <- SetModuleScores(x,scores,name)
write_cells(scores,'UCell_scores.tsv')
rm(scored,exp); gc()
ggs <- function(p,stem,w,h) for(e in c('pdf','png')) ggsave(paste0(stem,'.',e),p,width=w,height=h,dpi=170,bg='white')
# Use display-friendly colors where WGCNA's canonical name is very light.
palette <- setNames(realmods,realmods); palette['yellow'] <- '#B18B00'; palette['turquoise'] <- '#008B8B'
barplots <- lapply(realmods,function(mod){
  a <- top10[top10$module==mod,]; a$gene_name <- factor(a$gene_name,levels=rev(a$gene_name))
  ggplot(a,aes(x=gene_name,y=kME)) + geom_col(fill=palette[mod],width=.75) + coord_flip() + labs(title=mod,x=NULL,y='Pearson kME') + theme_bw(base_size=10)
})
ggs(wrap_plots(barplots,ncol=3)+plot_annotation(title='Top 10 hub genes by module',subtitle='Pearson correlation with the Sample-adjusted eigengene'), 'kME_top_10_hubs',13,11)
emb <- Embeddings(x[['neuron_umap']])[colnames(x),1:2]
cell_umap <- function(values, is_score=FALSE) {
  lapply(realmods,function(mod) {
    a <- data.frame(x=emb[,1],y=emb[,2],value=values[colnames(x),mod]); a <- a[order(a$value),]
    p <- ggplot(a,aes(x,y,color=value)) + geom_point(size=.37,alpha=.9) + coord_equal() + theme_void(base_size=12) + labs(title=mod,color=if(is_score) 'UCell' else 'hME') + theme(plot.title=element_text(face='bold',colour=palette[mod]),legend.key.height=grid::unit(1,'cm'))
    if(is_score) p+scale_color_gradient(low='grey93',high=palette[mod],limits=c(0,max(a$value))) else p+scale_color_gradient2(low='#3E559C',mid='grey95',high=palette[mod],midpoint=0)
  })
}
ggs(wrap_plots(cell_umap(hmes),ncol=3)+plot_annotation(title='Module activity on neuron_umap',subtitle='Eigengenes adjusted with Harmony using Sample'), 'module_activity_neuron_umap',13,11)
ggs(wrap_plots(cell_umap(scores,TRUE),ncol=3)+plot_annotation(title='UCell scores on neuron_umap',subtitle='25 highest-ranked genes by within-module kME'), 'UCell_neuron_umap',13,11)
mc <- cor(hmes[,realmods]); write_tsv(data.frame(module=rownames(mc),mc,check.names=FALSE),'module_eigengene_correlations.tsv')
for(e in c('pdf','png')) {
  if(e=='pdf') pdf('module_correlogram.pdf',width=8,height=7) else png('module_correlogram.png',width=1360,height=1190,res=170)
  corrplot::corrplot(mc, method='color',type='upper',order='hclust',addCoef.col='black',number.cex=.75,tl.col='black',tl.srt=45,col=colorRampPalette(c('#2166AC','white','#B2182B'))(200),title='Pearson correlation of Sample-adjusted eigengenes',mar=c(0,0,2,0))
  dev.off()
}
# Draw undirected, unique TOM edges without self-loops. Sample by edge color
# (within-module or between-modules), as in the hdWGCNA network previews.
sample_edges <- function(edges,fraction) {
  edges$edge_group <- ifelse(edges$m1==edges$m2,edges$m1,'between')
  s <- split(seq_len(nrow(edges)),edges$edge_group)
  take <- lapply(s,function(i) {n<-floor(fraction*length(i)); if(n) i[sample.int(length(i),n)] else integer()})
  delta <- round(fraction*nrow(edges))-sum(lengths(take))
  if(delta>0) {
    which_groups <- order(-(fraction*lengths(s)-lengths(take)))[seq_len(delta)]
    for (i in which_groups) {left <- setdiff(s[[i]],take[[i]]); take[[i]] <- c(take[[i]],left[sample.int(length(left),1)])}
  }
  edges[unlist(take),,drop=FALSE]
}
make_edges <- function(i,j,genes,modules) {
  w <- TOM[cbind(match(genes[i],rownames(TOM)),match(genes[j],colnames(TOM)))]
  keep <- is.finite(w)&w>0
  data.frame(from=genes[i[keep]],to=genes[j[keep]],weight=w[keep],m1=modules[i[keep]],m2=modules[j[keep]])
}
plot_graph <- function(nodes,edges,title,subtitle,umap=FALSE) {
  d <- match(edges$from,nodes$gene); f <- match(edges$to,nodes$gene)
  edges$x <- nodes$x[d]; edges$y <- nodes$y[d]; edges$xend <- nodes$x[f]; edges$yend <- nodes$y[f]
  between <- edges$edge_group=='between'
  ggplot() + geom_segment(data=edges[between,],aes(x,y,xend=xend,yend=yend,alpha=weight),linewidth=if(umap) .15 else .22,color='grey52') + geom_segment(data=edges[!between,],aes(x,y,xend=xend,yend=yend,color=edge_group,alpha=weight),linewidth=if(umap) .16 else .25) + scale_alpha_continuous(range=if(umap)c(.015,.22) else c(.035,.46),guide='none') + geom_point(data=nodes[!nodes$hub,],aes(x,y,color=module),size=if(umap) .6 else 2,alpha=.8) + geom_point(data=nodes[nodes$hub,],aes(x,y,fill=module),shape=21,color='black',stroke=.35,size=if(umap) 2 else 3.2) + ggrepel::geom_text_repel(data=nodes[nodes$label,],aes(x,y,label=gene),size=if(umap) 2.45 else 2.75,seed=2026,max.overlaps=Inf,min.segment.length=0,box.padding=.25,max.time=3,max.iter=20000) + scale_color_manual(values=palette,name='Module') + scale_fill_manual(values=palette,guide='none') + coord_equal(clip='off') + theme_void(base_size=12) + labs(title=title,subtitle=subtitle) + theme(plot.margin=margin(14,24,14,24),legend.position='bottom')
}
message('Drawing hub network')
set.seed(2026)
hub_genes <- ranks[ranks$rank<=3,]
other <- do.call(rbind,lapply(realmods,function(m){d<-ranks[ranks$module==m & ranks$rank>3,];d[sample.int(nrow(d),5L),]}))
hnodes <- rbind(hub_genes,other); hnodes$hub <- hnodes$rank<=3; hnodes$label <- hnodes$hub; hnodes$gene <- hnodes$gene_name
hpairs <- combn(seq_len(nrow(hnodes)),2)
he0 <- make_edges(hpairs[1,],hpairs[2,],hnodes$gene,hnodes$module)
he <- sample_edges(he0,.75)
g <- igraph::graph_from_data_frame(he[,c('from','to','weight')],directed=FALSE,vertices=hnodes$gene)
layout <- igraph::layout_with_fr(g,weights=igraph::E(g)$weight,niter=2000)
hnodes$x <- layout[,1]; hnodes$y <- layout[,2]
write_tsv(hnodes,'hub_network_nodes.tsv'); write_tsv(he,'hub_network_edges.tsv')
ggs(plot_graph(hnodes,he,'Hub-gene network',sprintf('3 hubs and 5 other genes per module; %s of %s TOM connections shown (75%%)',nrow(he),nrow(he0))),'hub_gene_network',12,10)
message('Fitting gene-network UMAP')
set.seed(2026)
u <- ranks; u$gene <- u$gene_name; u$hub <- u$rank<=10; u$label <- u$rank<=5
fit <- uwot::umap(TOM[u$gene,u$gene[u$hub]],n_neighbors=25,metric='cosine',spread=1,min_dist=.4,n_threads=1,n_sgd_threads=1,verbose=FALSE)
u$x <- fit[,1]; u$y <- fit[,2]
ux <- data.frame(UMAP1=u$x,UMAP2=u$y,gene=u$gene,module=factor(u$module,levels=allmods),color=u$module,hub=ifelse(u$hub,'hub','other'),kME=u$kME)
x <- SetModuleUMAP(x,ux,name)
# Eligible edges connect any assigned gene to a top-10 hub. Keep each undirected pair once.
hub_indices <- which(u$hub); ij <- expand.grid(i=seq_len(nrow(u)),j=hub_indices)
ij <- ij[ij$i!=ij$j & (!u$hub[ij$i] | ij$i<ij$j),]
ue0 <- make_edges(ij$i,ij$j,u$gene,u$module)
ue <- sample_edges(ue0,.05)
write_tsv(u,'gene_network_umap_nodes.tsv'); write_tsv(ue,'gene_network_umap_edges.tsv')
ggs(plot_graph(u,ue,'Gene-network UMAP',sprintf('10 hubs per module used for embedding; 5 labeled; %s of %s hub-connected TOM edges shown (5%%)',nrow(ue),nrow(ue0)),TRUE),'gene_network_umap',13,10)
stopifnot(identical(Reductions(x),c('harmony','umap','pca','neuron_umap')), all(table(hnodes$module)==8), all(table(u$module[u$hub])==10), all(table(u$module[u$label])==5))
summary <- c('# MHb neuron module analysis','',sprintf('- %s individual MHb-Neuron cells, %s samples, and %s assigned modules. Network assignments were not changed.',ncol(x),length(unique(x$Sample)),length(realmods)),'- For each module, scaled normalized single-cell RNA expression was reduced by PCA. Harmony used `Sample` to adjust the module PC embeddings; the aligned first component was retained as the adjusted eigengene. Both adjusted and unadjusted eigengenes are exported.','- kME is Pearson correlation between each gene’s normalized single-cell expression and each Sample-adjusted eigengene. The top hubs and UCell signatures use the kME for the gene’s assigned module. Intramodular TOM degree sums all off-diagonal weights within each original assignment.','- Grey is unassigned and is excluded from hub lists, UCell signatures, activity panels, correlogram and gene network plots.','- UCell was calculated per cell from RNA count ranks (default maxRank 1500), with exactly 25 genes per module.','- Module activity and UCell maps use the original `neuron_umap`. The module correlogram is descriptive; no cell-level significance tests are reported.',sprintf('- Hub network: 3 top hubs plus 5 non-hub genes selected without replacement per module; %d/%d connections plotted.',nrow(he),nrow(he0)),sprintf('- Gene-network UMAP: all %s assigned genes embedded using TOM similarity to the top 10 hubs per module; 5 hubs per module labeled; %d/%d eligible unique hub-connected edges plotted.',nrow(u),nrow(ue),nrow(ue0)),'- Original random seed: 2026 for this stage. The checkpoint references the TOM in `../network_construction/TOM/`; rebase that path if moving the outputs.','- Stopped after module calculations and requested visualizations.')
writeLines(summary,'module_analysis_summary.md'); writeLines(capture.output(sessionInfo()),'session_info.txt')
cat(paste(summary,collapse='\n'),'\n')
rm(TOM);gc()
saveRDS(x,'MHb_neurons_module_analysis.rds')
