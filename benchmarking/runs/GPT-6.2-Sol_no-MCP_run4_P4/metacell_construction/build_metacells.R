suppressPackageStartupMessages({library(Seurat); library(hdWGCNA); library(ggplot2)})
options(Seurat.object.assay.version='v5')
args <- commandArgs(trailingOnly=TRUE); out <- args[2]
seed <- 208081L; k <- 25L; overlap <- 15L; target <- 100L; min_cells <- 25L
set.seed(seed)
assay <- 'RNA'; wname <- 'MHb-Neuron'; keys <- c('Sample','Group','cell_type','annotation')
x <- readRDS(args[1]); DefaultAssay(x) <- assay
cells <- rownames(x[[]])[which(x$cell_type == 'MHb-Neuron')]
if (!identical(cells,colnames(x))) x <- subset(x,cells=cells)
md <- x[[]][cells,keys,drop=FALSE]; stopifnot(!anyNA(md))
counts <- LayerData(x,assay=assay,layer='counts')[,cells,drop=FALSE]
h <- Embeddings(x,'harmony')[cells,,drop=FALSE]
um <- Embeddings(x,'neuron_umap')[cells,1:2,drop=FALSE]
stopifnot(all(is.finite(h)), all(is.finite(um)))
detected <- Matrix::rowSums(counts > 0)
min_detect <- ceiling(.05 * length(cells))
genes <- names(detected)[detected >= min_detect]; stopifnot(length(genes)>0)
x <- SetupForWGCNA(x,wgcna_name=wname,features=genes,assay=assay)
write_csv <- function(d,file) write.csv(d,file.path(out,file),row.names=FALSE,na='')
write_csv(data.frame(gene=genes,cells_detected=unname(detected[genes]),fraction_detected=unname(detected[genes])/length(cells)), 'selected_genes.csv')
group_key <- function(m) do.call(paste,c(unname(as.list(m[,keys,drop=FALSE])),sep='#'))
groups <- split(cells,group_key(md)); objects <- list(); rows <- list()
for (g in names(groups)) {
  ids <- groups[[g]]; meta <- md[ids[1],,drop=FALSE]; row <- meta
  row$input_cells <- length(ids); row$target_metacells <- target
  row$metacells <- 0L; row$unique_cells_used <- 0L; row$max_shared_observed <- NA_integer_
  row$status <- 'below_min_cells'
  if (length(ids) >= min_cells) {
    cat('Building',g,'with',length(ids),'cells\n')
    s <- CreateSeuratObject(counts=counts[,ids,drop=FALSE],assay=assay)
    s[['harmony']] <- CreateDimReducObject(embeddings=h[ids,,drop=FALSE],key='harmony_',assay=assay)
    # hdWGCNA drops groups when it can retain only one neighborhood. Keep one
    # valid seed-plus-neighbors metacell in those groups instead.
    old_seed <- .Random.seed
    z <- withCallingHandlers(ConstructMetacells(s, name=g, ident.group='annotation', k=k,
      reduction='harmony', assay=assay, slot='counts', layer='counts', mode='average',
      meta=lapply(meta,as.character), return_metacell=TRUE, max_shared=overlap,
      target_metacells=target, max_iter=5000L), warning=function(w) {
        if (identical(conditionMessage(w),'Metacell failed')) invokeRestart('muffleWarning')
      })
    single <- is.null(z)
    if (single) {
      new_seed <- .Random.seed; .Random.seed <- old_seed
      nn <- FNN::knn.index(h[ids,,drop=FALSE],k=k-1L)
      i <- sample.int(length(ids),1); members <- ids[c(nn[i,],i)]
      .Random.seed <- new_seed
      m <- Matrix::Matrix(Matrix::rowMeans(counts[,members,drop=FALSE]),ncol=1,sparse=TRUE,
                          dimnames=list(rownames(counts),paste0(g,'_1')))
      options(Seurat.object.assay.version='v3')
      z <- CreateSeuratObject(counts=m,assay=assay)
      options(Seurat.object.assay.version='v5')
      z$cells_merged <- paste(members,collapse=',')
      for (nm in keys) z[[nm]] <- as.character(meta[[nm]])
    }
    members <- strsplit(z$cells_merged,',',fixed=TRUE)
    stopifnot(all(lengths(members)==k), all(vapply(members,function(m) length(unique(m))==k && all(m %in% ids),logical(1))))
    if (length(members)>1L) {
      mat <- Matrix::sparseMatrix(i=match(unlist(members),ids),j=rep(seq_along(members),each=k),x=1,dims=c(length(ids),length(members)))
      shared <- as.matrix(Matrix::crossprod(mat)); diag(shared) <- 0
      stopifnot(max(shared)<=overlap); row$max_shared_observed <- max(shared)
    }
    row$metacells <- ncol(z); row$unique_cells_used <- length(unique(unlist(members)))
    row$status <- if (single) 'single_valid_neighborhood' else if (ncol(z)==target) 'target_reached' else 'below_target'
    objects[[g]] <- z
  }
  rows[[g]] <- row
}
stats <- do.call(rbind,rows); rownames(stats) <- NULL
write_csv(stats,'metacell_counts.csv'); stopifnot(length(objects)>0)
agg <- do.call(cbind, unname(lapply(objects, function(z) LayerData(z,assay=assay,layer='counts'))))
agg_md <- do.call(rbind, unname(lapply(objects, function(z) z[[]][,c(keys,'cells_merged'),drop=FALSE])))
stopifnot(identical(rownames(agg_md),colnames(agg)))
mc <- CreateSeuratObject(counts=agg,assay=assay,meta.data=agg_md); Idents(mc) <- 'annotation'
rm(objects,agg,agg_md)
stopifnot(ncol(mc)==sum(stats$metacells), all(genes %in% rownames(mc)))
x <- SetMetacellObject(x,mc,wgcna_name=wname)
x <- hdWGCNA:::SetWGCNAParams(x,params=list(metacell_k=k,metacell_reduction='harmony',metacell_assay=assay,
  metacell_layer='counts',metacell_stats=transform(stats,name=group_key(stats),n=metacells,max_shared=max_shared_observed)),wgcna_name=wname)
x <- SetMetacellParams(x,params=list(group.by=keys,ident.group='annotation',sample_col='Sample',condition_col='Group',
  max_shared=overlap,min_cells=min_cells,target_metacells=target,seed=seed),wgcna_name=wname)
x <- NormalizeMetacells(x,wgcna_name=wname,assay=assay,normalization.method='LogNormalize',scale.factor=10000,verbose=FALSE)
mc <- GetMetacellObject(x,wgcna_name=wname)
ndata <- LayerData(mc,assay=assay,layer='data'); print(dim(ndata)); print(dim(mc)); stopifnot(all(dim(ndata)==dim(mc)),all(is.finite(ndata@x)))
centroids <- t(vapply(strsplit(mc$cells_merged,',',fixed=TRUE),function(m) colMeans(um[m,,drop=FALSE]),numeric(2)))
rownames(centroids) <- colnames(mc); colnames(centroids) <- c('previewUMAP_1','previewUMAP_2')
mc[['preview_umap']] <- CreateDimReducObject(embeddings=centroids,key='previewUMAP_',assay=assay)
x <- SetMetacellObject(x,mc,wgcna_name=wname)
d <- cbind(data.frame(metacell_id=colnames(mc),x=centroids[,1],y=centroids[,2]),mc[[]][,keys,drop=FALSE]); write_csv(d,'preview_coordinates.csv')
write_csv(data.frame(metacell_id=colnames(mc),mc[[]][,c(keys,'cells_merged'),drop=FALSE]),'metacell_membership.csv')
bg <- data.frame(x=um[,1],y=um[,2]); base <- ggplot() + geom_point(data=bg,aes(x,y),colour='grey85',size=.45) + coord_equal() + theme_bw(base_size=11) + labs(x='Neuron UMAP 1',y='Neuron UMAP 2',subtitle='Each colored point is the centroid of 25 member cells; gray points are input neurons')
plots <- list(annotation=base + geom_point(data=d,aes(x,y,colour=annotation),size=1,alpha=.8) + labs(title='Metacells by annotation',colour='Annotation'),
              group=base + geom_point(data=d,aes(x,y,colour=Group),size=1,alpha=.75) + facet_wrap(~Group) + labs(title='Metacells by experimental condition',colour='Group'),
              sample=base + geom_point(data=d,aes(x,y,colour=annotation),size=.75,alpha=.8) + facet_wrap(~Sample, ncol=4) + labs(title='Metacells by sample',colour='Annotation'))
for (nm in names(plots)) ggsave(file.path(out,paste0('preview_by_',nm,'.png')),plots[[nm]],width=if (nm=='sample') 12 else 9,height=if (nm=='sample') 9 else 6,dpi=160)
cat('Saving normalized metacells and parent checkpoint\n')
saveRDS(mc,file.path(out,'normalized_metacells.rds'))
saveRDS(x,file.path(out,'mhb_metacell_checkpoint.rds'))
summary <- c('# MHb-Neuron metacell construction','',sprintf('- Input neurons: %s; RNA features: %s.',length(cells),nrow(counts)),
 sprintf('- Selected %s genes detected in at least 5%% of input neurons (at least %s cells).',length(genes),min_detect),
 sprintf('- Built %s metacells across %s of %s observed Sample × Group × cell_type × annotation combinations.',ncol(mc),sum(stats$metacells>0),nrow(stats)),
 sprintf('- %s combinations were excluded for fewer than %s input cells; %s reached the target of %s metacells; %s eligible combinations retained a single valid neighborhood.',sum(stats$input_cells<min_cells),min_cells,sum(stats$metacells==target),target,sum(stats$status=='single_valid_neighborhood')),
 sprintf('- Used all %s Harmony dimensions; each metacell is a seed and its 24 nearest neighbors. The maximum observed shared cells within any group was %s.',ncol(h),max(stats$max_shared_observed,na.rm=TRUE)),
 '- Metacell identities are `annotation`; sample IDs are `Sample`; experimental conditions are `Group`.',
 '- Averaged raw RNA counts across member cells, then applied Seurat LogNormalize (scale factor 10,000) on the full RNA assay; the selected gene list is stored separately and registered in the hdWGCNA checkpoint.',
 '- Preview coordinates are centroids of members in the existing `neuron_umap`, not a newly fitted embedding.',
 sprintf('- Random seed: %s. No network analysis was run.',seed), '',
 '`metacell_counts.csv` contains every observed combination, including excluded groups. `normalized_metacells.rds` is the standalone metacell object, and `mhb_metacell_checkpoint.rds` is the parent Seurat object with the hdWGCNA setup and normalized metacells.')
writeLines(summary,file.path(out,'metacell_report.md')); cat(paste(summary,collapse='\n'),'\n')
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
