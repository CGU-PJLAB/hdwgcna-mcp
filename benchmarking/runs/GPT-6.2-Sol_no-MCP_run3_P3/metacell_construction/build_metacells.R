suppressPackageStartupMessages({library(Seurat); library(hdWGCNA); library(ggplot2); library(patchwork)})
args <- commandArgs(trailingOnly=TRUE)
input <- args[[1]]
out <- args[[2]]
options(Seurat.object.assay.version='v5')
set.seed(208081)
keys <- c('Sample','Group','cell_type','annotation')
w <- 'MHb_Neuron'
x <- readRDS(input)
keep <- rownames(x[[]])[which(x$cell_type == 'MHb-Neuron')]
if (!identical(keep,colnames(x))) x <- subset(x,cells=keep)
DefaultAssay(x) <- 'RNA'
stopifnot('harmony' %in% Reductions(x), !anyNA(x[[]][,keys]), identical(Cells(x), rownames(Embeddings(x[['harmony']]))))
counts <- LayerData(x, assay='RNA', layer='counts')
stopifnot(identical(colnames(counts),colnames(x)))
detected <- Matrix::rowSums(counts > 0)
features <- names(detected)[detected >= ceiling(0.05*ncol(x))]
write.csv(data.frame(gene=features, cells_detected=unname(detected[features]), fraction_detected=unname(detected[features])/ncol(x)),file.path(out,'selected_genes.csv'),row.names=FALSE)
rm(counts)
x <- SetupForWGCNA(x,wgcna_name=w,features=features)
stopifnot(identical(GetWGCNAGenes(x,wgcna_name=w),features))
cat('Input cells:',ncol(x),' features selected:',length(features),'\n')
x <- MetacellsByGroups(x,group.by=keys,ident.group='annotation',k=25,reduction='harmony',assay='RNA',slot='counts',layer='counts',mode='average',min_cells=25,max_shared=15,target_metacells=100,wgcna_name=w)
x <- NormalizeMetacells(x,wgcna_name=w,assay='RNA',normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
mc <- GetMetacellObject(x,wgcna_name=w)
md <- mc[[]]
cat('Metacells:', ncol(mc), '\n')
stopifnot(identical(as.character(Idents(mc)),as.character(md$annotation)), all(dim(LayerData(mc,layer='data'))==dim(mc)))
orig <- x[[]]
key <- function(df) do.call(paste,c(df[keys],sep='#'))
orig_key <- setNames(key(orig),rownames(orig))
mc_key <- key(md)
mem <- strsplit(md$cells_merged,',',fixed=TRUE)
stopifnot(all(lengths(mem)==25L),all(vapply(mem,function(v) length(unique(v))==25L,logical(1))),all(vapply(seq_along(mem),function(i) all(orig_key[mem[[i]]]==mc_key[[i]]),logical(1))))
group_index <- split(seq_along(mc_key),mc_key)
max_overlap <- vapply(group_index,function(ii) {
  if(length(ii)<2L) return(NA_integer_)
  max(combn(ii,2,function(j) length(intersect(mem[[j[1]]],mem[[j[2]]]))))
},integer(1))
stopifnot(all(max_overlap<=15L,na.rm=TRUE), all(lengths(group_index)<=100L))
group_counts <- unique(orig[,keys,drop=FALSE])
group_counts <- group_counts[order(group_counts$Group,as.integer(sub('Sample-','',group_counts$Sample)),group_counts$annotation),,drop=FALSE]
gk <- key(group_counts)
group_counts$n_input_cells <- as.integer(table(orig_key)[gk])
group_counts$n_metacells <- as.integer(table(mc_key)[gk]); group_counts$n_metacells[is.na(group_counts$n_metacells)] <- 0L
group_counts$n_unique_cells_used <- vapply(gk,function(g) length(unique(unlist(mem[group_index[[g]]]))),integer(1))
group_counts$max_shared_cells <- unname(max_overlap[gk])
group_counts$status <- ifelse(group_counts$n_input_cells<25L,'below_min_cells',ifelse(group_counts$n_metacells==0L,'no_metacells_returned_by_hdWGCNA',ifelse(group_counts$n_metacells==100L,'target_reached','constructed_below_target')))
stopifnot(!any(group_counts$n_input_cells<25L & group_counts$n_metacells>0L),sum(group_counts$n_metacells)==ncol(mc))
write.csv(group_counts,file.path(out,'metacell_counts_by_group.csv'),row.names=FALSE,na='')
summary_counts <- aggregate(cbind(n_input_cells,n_metacells,n_unique_cells_used)~Group+annotation,group_counts,sum)
write.csv(summary_counts,file.path(out,'metacell_counts_by_condition_annotation.csv'),row.names=FALSE)
write.csv(data.frame(metacell_id=rownames(md),md[,c(keys,'cells_merged')]),file.path(out,'metacell_membership.csv'),row.names=FALSE)

# Preview only: UMAP of normalized RNA using PCA on selected, nonconstant genes.
# The existing Harmony embedding above is used for construction, not recomputed here.
mat <- LayerData(mc,assay='RNA',layer='data')[features,,drop=FALSE]
mu <- Matrix::rowMeans(mat)
vr <- Matrix::rowMeans(mat^2)-mu^2
pca_features <- features[which(vr > 1e-10)]
rm(mat)
mc <- ScaleData(mc,features=pca_features,verbose=FALSE)
mc <- RunPCA(mc,features=pca_features,npcs=30,seed.use=208081,verbose=FALSE)
mc <- RunUMAP(mc,reduction='pca',dims=1:30,seed.use=208081,verbose=FALSE)
# Discard the dense preview scaling layer; keep normalized RNA and the preview embeddings.
LayerData(mc[['RNA']],layer='scale.data') <- NULL
x <- SetMetacellObject(x,mc,wgcna_name=w)
plots <- lapply(c('annotation','Group','Sample'),function(v) DimPlot(mc,reduction='umap',group.by=v,pt.size=1.25)+ggtitle(v)+theme(legend.position='bottom'))
p <- wrap_plots(plots,nrow=1)+plot_annotation(title='Metacell preview: UMAP of normalized RNA')
for(ext in c('png','pdf')) ggsave(file.path(out,paste0('metacell_umap_preview.',ext)),p,width=15,height=5.4,dpi=200,bg='white')
group_counts$Sample <- factor(group_counts$Sample,levels=paste0('Sample-',sort(unique(as.integer(sub('Sample-','',group_counts$Sample))))))
q <- ggplot(group_counts,aes(x=Sample,y=n_metacells,fill=annotation))+geom_col()+facet_wrap(~Group,scales='free_x')+labs(title='Metacell counts by sample and annotation',x=NULL,y='Number of metacells',fill='Annotation')+theme_bw()+theme(axis.text.x=element_text(angle=45,hjust=1),legend.position='bottom')
for(ext in c('png','pdf')) ggsave(file.path(out,paste0('metacell_count_preview.',ext)),q,width=10,height=5,dpi=200,bg='white')

saveRDS(x,file.path(out,'MHb_Neuron_metacell_checkpoint.rds'),compress='gzip')
report <- capture.output({
  cat('Metacell construction and normalization only\n')
  cat('Input:',input,'\n')
  cat('Input cells:',ncol(x),'\n')
  cat('Selected genes:',length(features),'(nonzero RNA counts in at least',ceiling(.05*ncol(x)),'cells)\n')
  cat('Grouping:',paste(keys,collapse=', '),' | Identity: annotation\n')
  cat('Construction: RNA counts averaged, all',ncol(Embeddings(x[['harmony']])),'Harmony dimensions, k=25, max_shared=15, min_cells=25, target_metacells=100\n')
  cat('Normalization: LogNormalize, scale factor 10000\n')
  cat('Preview: 30 RNA PCs and UMAP on normalized metacells; seed 208081\n')
  cat('Metacells:',ncol(mc),'\n')
  cat('Unique input cells represented:',length(unique(unlist(mem))),'\n')
  cat('Maximum observed overlap:',max(max_overlap,na.rm=TRUE),'\n')
  print(table(group_counts$status))
  cat('\nCounts by condition and annotation:\n'); print(summary_counts,row.names=FALSE)
  cat('\nNo soft-threshold selection, network construction, or module detection was run.\n')
})
writeLines(report,file.path(out,'stage_summary.txt')); writeLines(report)
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
