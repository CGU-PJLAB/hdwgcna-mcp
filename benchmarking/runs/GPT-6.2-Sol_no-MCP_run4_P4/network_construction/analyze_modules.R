suppressPackageStartupMessages({library(Seurat);library(hdWGCNA);library(ggplot2);library(patchwork)})
root <- normalizePath(commandArgs(TRUE)[1],mustWork=TRUE); setwd(root)
out <- 'network_construction'; w <- 'MHb-Neuron'; seed <- 208081L; set.seed(seed)
write_csv <- function(d,n) write.csv(d,file.path(out,paste0(n,'.csv')),row.names=FALSE,na='')
plotsave <- function(p,n,width,height) {
  ggsave(file.path(out,paste0(n,'.png')),p,width=width,height=height,dpi=170,device=ragg::agg_png)
  ggsave(file.path(out,paste0(n,'.pdf')),p,width=width,height=height,device=grDevices::cairo_pdf)
}
cat('Reading network checkpoint\n'); x <- readRDS(file.path(out,'mhb_network_checkpoint.rds'))
ids <- colnames(x)[x$cell_type == w]; stopifnot(identical(ids,colnames(x)),!anyNA(x$Sample))
md <- x[[]][ids,c('Sample','Group'),drop=FALSE]
mods <- GetModules(x,wgcna_name=w); genes <- as.character(mods$gene_name)
ml <- levels(mods$module); active <- setdiff(ml,'grey')
stopifnot(nrow(mods)==length(unique(genes)), all(table(mods$module)[active]>=25))
rna <- LayerData(x,assay='RNA',layer='data')[,ids,drop=FALSE]
stopifnot(all(genes %in% rownames(rna)),all(is.finite(rna@x)))
# Standard module eigengene: oriented PC1 of standardized log RNA. Harmony
# corrects each module's 30-PC cell embedding using Sample before taking PC1.
raw <- adjusted <- matrix(NA_real_,length(ids),length(ml),dimnames=list(ids,ml))
x@misc[[w]]$ME_loadings <- x@misc[[w]]$hME_loadings <- NULL
variance <- list()
for (m in ml) {
  cat('Eigengene:',m,'\n')
  g <- genes[mods$module==m]; e <- t(as.matrix(rna[g,ids,drop=FALSE])); s <- scale(e)
  stopifnot(all(is.finite(s))); s[s>10] <- 10
  pc <- irlba::prcomp_irlba(s,n=30,center=FALSE,scale.=FALSE)
  oriented <- if (cor(rowMeans(e),pc$x[,1]) < 0) -1 else 1
  raw[,m] <- oriented*pc$x[,1]
  corrected <- harmony::RunHarmony(pc$x,meta_data=md,vars_use='Sample',ncores=1,verbose=FALSE)
  stopifnot(nrow(corrected)==length(ids)); adjusted[,m] <- oriented*corrected[,1]
  load <- setNames(oriented*pc$rotation[,1],g)
  x <- SetMELoadings(x,load,harmonized=FALSE,wgcna_name=w)
  x <- SetMELoadings(x,load,harmonized=TRUE,wgcna_name=w)
  variance[[m]] <- data.frame(module=m,eigengene_PC1_variance_fraction=sum(pc$x[,1]^2)/sum(s^2))
}
stopifnot(all(is.finite(adjusted)))
x <- SetMEs(x,as.data.frame(WGCNA::orderMEs(raw)),harmonized=FALSE,wgcna_name=w)
x <- SetMEs(x,as.data.frame(WGCNA::orderMEs(adjusted)),harmonized=TRUE,wgcna_name=w)
write_csv(data.frame(cell_id=ids,md,raw),'module_eigengenes_unadjusted')
write_csv(data.frame(cell_id=ids,md,adjusted),'module_eigengenes_sample_adjusted')
write_csv(do.call(rbind,variance),'eigengene_variance')
cat('Calculating Pearson kME and within-module TOM connectivity\n')
kme <- hdWGCNA:::corSparse(Matrix::t(rna[genes,ids,drop=FALSE]),adjusted)
colnames(kme) <- paste0('kME_',ml); stopifnot(all(is.finite(kme)))
orig <- mods; mods <- cbind(mods,as.data.frame(kme)); rownames(mods) <- genes
x <- hdWGCNA:::SetModules(x,mods,wgcna_name=w)
net <- GetNetworkData(x,wgcna_name=w); stopifnot(length(net$TOMFiles)==1)
file_tom <- file.path(out,'TOM',basename(net$TOMFiles)); stopifnot(file.exists(file_tom))
net$TOMFiles <- normalizePath(file_tom); x <- hdWGCNA:::SetNetworkData(x,net,wgcna_name=w)
tom_env <- new.env(); load(file_tom,envir=tom_env); TOM <- as.matrix(tom_env$consTomDS); rm(tom_env)
order_genes <- read.csv(file.path(out,'tom_gene_order.csv'))$gene_name
stopifnot(nrow(TOM)==length(genes),setequal(order_genes,genes)); dimnames(TOM) <- list(order_genes,order_genes)
ranked <- degrees <- list()
for (m in active) {
  g <- genes[mods$module==m]; km <- mods[g,paste0('kME_',m)]; g <- g[order(-km,g)]; km <- mods[g,paste0('kME_',m)]
  sub <- TOM[g,g,drop=FALSE]; diag(sub) <- 0; deg <- rowSums(sub)
  degrees[[m]] <- data.frame(gene_name=g,module=m,degree=unname(deg),weighted_degree=unname(deg/max(deg)))
  ranked[[m]] <- data.frame(gene_name=g,module=m,kME=km,kME_rank=seq_along(g),TOM_degree=unname(deg))
}
deg <- do.call(rbind,degrees); x <- SetDegrees(x,deg,wgcna_name=w)
rank <- do.call(rbind,ranked); top10 <- subset(rank,kME_rank<=10); top25 <- subset(rank,kME_rank<=25)
stopifnot(all(table(top10$module)==10),all(table(top25$module)==25),identical(orig[,1:3],mods[match(genes,mods$gene_name),1:3]) || identical(lapply(orig[,1:3],as.character),lapply(mods[,1:3],as.character)))
ix <- match(genes,rank$gene_name)
write_csv(cbind(mods,assigned_module_kME=rank$kME[ix],kME_rank=rank$kME_rank[ix],TOM_degree=rank$TOM_degree[ix]),'module_assignments_and_kME')
write_csv(deg,'intramodular_TOM_connectivity'); write_csv(top10,'top_10_hub_genes'); write_csv(top25,'ucell_top_25_genes')
cat('Scoring UCell signatures\n')
sigs <- setNames(lapply(ranked,function(d) head(d$gene_name,25)),active)
scores <- as.data.frame(UCell::ScoreSignatures_UCell(rna,features=sigs,ncores=1,chunk.size=100))
stopifnot(identical(rownames(scores),ids),all(paste0(active,'_UCell') %in% colnames(scores)),all(is.finite(as.matrix(scores))))
scores <- scores[,paste0(active,'_UCell'),drop=FALSE]; x <- AddMetaData(x,scores)
colnames(scores) <- active; x <- SetModuleScores(x,scores,wgcna_name=w)
write_csv(data.frame(cell_id=ids,md,scores),'ucell_module_scores')
cat('Making cell-level module plots\n')
kmplots <- lapply(active,function(m){ d <- subset(top10,module==m); d$gene_name <- factor(d$gene_name,levels=rev(d$gene_name));
  ggplot(d,aes(kME,gene_name))+geom_col(fill=m,colour='grey30',linewidth=.2)+theme_bw(base_size=10)+labs(title=m,x='Pearson kME',y=NULL) })
plotsave(wrap_plots(kmplots,ncol=3)+plot_annotation(title='Top 10 hub genes per module'), 'kME_top_hubs',12,11)
u <- Embeddings(x,'neuron_umap')[ids,1:2,drop=FALSE]
feature_panel <- function(values,title,score=FALSE) {
  d <- data.frame(x=u[,1],y=u[,2],value=values); d <- d[order(d$value),]
  p <- ggplot(d,aes(x,y,colour=value))+geom_point(size=.42)+coord_equal()+theme_void(base_size=11)+labs(title=title,colour=if(score) 'UCell' else 'hME')+
    theme(plot.title=element_text(hjust=.5),legend.key.height=unit(.26,'cm'),legend.key.width=unit(.28,'cm'))
  if (score) p+scale_colour_viridis_c(option='C',begin=.12,end=.95) else p+scale_colour_gradient2(low='#2867A1',mid='grey94',high='#B62432',midpoint=0)
}
plotsave(wrap_plots(lapply(active,function(m) feature_panel(adjusted[,m],m)),ncol=3)+plot_annotation(title='Module activity on neuron UMAP',subtitle='Eigengenes adjusted for Sample with Harmony'), 'module_activity_neuron_umap',13,10)
plotsave(wrap_plots(lapply(active,function(m) feature_panel(scores[[m]],m,TRUE)),ncol=3)+plot_annotation(title='UCell module scores on neuron UMAP',subtitle='Top 25 genes per module, ranked by kME'), 'ucell_scores_neuron_umap',13,10)
me_order <- setdiff(colnames(GetMEs(x,harmonized=TRUE,wgcna_name=w)),'grey')
cm <- cor(adjusted[,me_order,drop=FALSE]); write_csv(data.frame(module=rownames(cm),cm),'module_eigengene_correlations')
cdf <- as.data.frame(as.table(cm)); names(cdf) <- c('a','b','r')
p <- ggplot(cdf,aes(a,b,fill=r))+geom_tile(colour='white')+geom_text(aes(label=sprintf('%.2f',r)),size=3.2)+
  scale_y_discrete(limits=rev(me_order))+scale_fill_gradient2(low='#2867A1',mid='white',high='#B62432',limits=c(-1,1))+coord_equal()+
  theme_minimal(base_size=12)+theme(axis.text.x=element_text(angle=45,hjust=1),panel.grid=element_blank())+labs(title='Module eigengene correlogram',subtitle='Pearson correlations of Sample-adjusted eigengenes',x=NULL,y=NULL,fill='Pearson r')
plotsave(p,'module_correlogram',8,7)
cat('Building hub network and gene UMAP\n')
# One edge per undirected pair; sample a seeded fraction of positive TOM links.
edge_sample <- function(i,j,val,genes,mod,proportion) {
  ok <- i!=j & is.finite(val) & val>0; i <- i[ok]; j <- j[ok]; val <- val[ok]
  a <- pmin(i,j); b <- pmax(i,j); keep <- !duplicated(data.frame(a,b)); a <- a[keep]; b <- b[keep]; val <- val[keep]; n <- length(val)
  take <- sample.int(n,round(n*proportion)); d <- data.frame(from=genes[a[take]],to=genes[b[take]],TOM=val[take],colour=ifelse(mod[a[take]]==mod[b[take]],mod[a[take]],'grey75'))
  list(data=d,total=n)
}
append_xy <- function(ee,v) {
  a <- match(ee$from,v$gene); b <- match(ee$to,v$gene); stopifnot(!anyNA(c(a,b)))
  transform(ee,x=v$x[a],y=v$y[a],xend=v$x[b],yend=v$y[b])
}
edge_panel <- function(v,e,title,subtitle,labelsize,other_size,hub_size) {
  e <- e[order(e$colour!='grey75',e$TOM),]
  p <- ggplot()+geom_segment(data=e,aes(x,y,xend=xend,yend=yend,colour=colour,alpha=TOM),linewidth=.26)+
    scale_alpha_continuous(range=c(.03,.48),guide='none')+geom_point(data=v,aes(x,y,colour=module,size=hub),alpha=.9)+
    scale_colour_identity(breaks=active,labels=active,guide='legend')+scale_size_manual(values=c(other_size,hub_size),guide='none')+
    ggrepel::geom_text_repel(data=subset(v,label!=''),aes(x,y,label=label),seed=seed,size=labelsize,max.overlaps=Inf,box.padding=.25,point.padding=.1,min.segment.length=0,segment.alpha=.5,max.time=6)+
    coord_equal(clip='off')+theme_void(base_size=11)+theme(legend.position='bottom',plot.margin=margin(13,20,13,20))+labs(title=title,subtitle=subtitle,colour='Module')
  p+guides(colour=guide_legend(override.aes=list(alpha=1,size=3)))
}
set.seed(seed)
v <- do.call(rbind,lapply(ranked,function(d) {
  h <- head(d$gene_name,3); other <- sample(setdiff(d$gene_name,h),5)
  data.frame(gene=c(h,other),module=d$module[1],hub=rep(c(TRUE,FALSE),c(3,5)),label=c(h,rep('',5)))
}))
st <- TOM[v$gene,v$gene]; ij <- which(upper.tri(st),arr.ind=TRUE)
he <- edge_sample(ij[,1],ij[,2],st[ij],v$gene,v$module,.75)
ig <- igraph::graph_from_data_frame(he$data,directed=FALSE,vertices=v$gene)
layout <- igraph::layout_with_fr(ig,weights=igraph::E(ig)$TOM,niter=1500)
v$x <- layout[,1]; v$y <- layout[,2]
hev <- append_xy(he$data,v)
plotsave(edge_panel(v,hev,'Hub-gene network',sprintf('3 hubs + 5 other genes per module; %s of %s positive TOM links shown (75%%)',nrow(hev),he$total),3.2,2.1,4),'hub_gene_network',12,10)
write_csv(v,'hub_network_nodes'); write_csv(he$data,'hub_network_edges_shown')
# Embed the assigned genes by similarity to the ten hub genes per module.
set.seed(seed)
g <- genes[mods$module!='grey']; h <- top10$gene_name; hindex <- match(h,g)
mat <- TOM[g,h,drop=FALSE]; stopifnot(!anyNA(hindex)); for (i in seq_along(hindex)) mat[hindex[i],i] <- 1
coords <- uwot::umap(mat,n_neighbors=25,metric='cosine',min_dist=.4,n_threads=1,n_sgd_threads=1,verbose=FALSE)
ix <- match(g,rank$gene_name)
uv <- data.frame(gene=g,module=rank$module[ix],hub=g %in% h,label=ifelse(rank$kME_rank[ix]<=5,g,''),x=coords[,1],y=coords[,2],kME=rank$kME[ix])
stopifnot(all(table(uv$module[uv$hub])==10),all(table(uv$module[uv$label!=''])==5))
ue <- edge_sample(rep(seq_along(g),length(h)),rep(hindex,each=length(g)),as.vector(mat),g,uv$module,.05)
plotsave(edge_panel(uv,append_xy(ue$data,uv),'Gene-network UMAP',sprintf('10 hubs per module; 5 labeled per module; %s of %s positive hub-linked TOM edges shown (5%%)',nrow(ue$data),ue$total),2.65,.55,2.6),'gene_network_umap',14,11)
write_csv(uv,'gene_network_umap_nodes'); write_csv(ue$data,'gene_network_umap_edges_shown')
scaled_kme <- ave(uv$kME,uv$module,FUN=function(k) (k-min(k))/(max(k)-min(k)))
umb <- data.frame(UMAP1=uv$x,UMAP2=uv$y,gene=uv$gene,module=factor(uv$module,levels=ml),color=uv$module,hub=ifelse(uv$hub,'hub','other'),kME=scaled_kme,row.names=uv$gene)
x <- hdWGCNA:::SetModuleUMAP(x,umb,wgcna_name=w)
x@misc[[w]]$module_analysis_parameters <- list(sample_variable='Sample',ME_method='Harmony-corrected PC1',PCA_dimensions=30L,kME='Pearson correlation to harmonized ME',modules_reassigned=FALSE,UCell_signatures=sigs,seed=seed,hub_network_edge_fraction=.75,gene_UMAP_edge_fraction=.05)
cat('Saving updated Seurat object\n')
out_rds <- file.path(out,'mhb_module_analysis.rds'); tmp_rds <- paste0(out_rds,'.tmp'); saveRDS(x,tmp_rds); stopifnot(file.rename(tmp_rds,out_rds))
msg <- c('# MHb-Neuron module analysis','',
 sprintf('- %s single MHb-Neuron cells from %s samples; normalized RNA. Existing module assignments were retained.',length(ids),length(unique(md$Sample))),
 sprintf('- %s assigned modules; unassigned grey genes are not treated as a biological module for summaries, signatures, or graphs.',length(active)),
 '- Eigengenes use module PC1, oriented toward mean module expression, with Harmony adjustment by `Sample` on each module’s 30-dimensional PCA. Both raw and adjusted values were exported.',
 '- kME is Pearson correlation of each gene’s log-normalized RNA with the Sample-adjusted eigengene. TOM degree is the sum of within-module TOM weights excluding self-links. The top 10 hubs and top 25 UCell signature genes are ranked by kME to their own module.',
 sprintf('- Hub network: 3 hubs and 5 distinct additional genes per module; %s of %s positive undirected TOM links shown (75%%).',nrow(he$data),he$total),
 sprintf('- Gene-network UMAP: %s assigned genes embedded using TOM similarity to 10 hubs per module; 5 labels per module; %s of %s positive undirected gene-to-hub TOM links shown (5%%).',nrow(uv),nrow(ue$data),ue$total),
 '- Cell-level activity and UCell scores use the existing `neuron_umap`. The gene-network UMAP is a separate embedding.',
 '- Completed the requested calculations and visualizations; no additional analysis was run.')
writeLines(msg,file.path(out,'module_analysis_report.md')); cat(paste(msg,collapse='\n'),'\n')
writeLines(capture.output(sessionInfo()),file.path(out,'module_analysis_session_info.txt'))
