suppressPackageStartupMessages({library(Seurat); library(hdWGCNA); library(ggplot2)})
set.seed(2026)
options(Seurat.object.assay.version='v5')
input <- '/Users/USER/MCP_apps/goose_rerun_lane2/nomcp/singlecell-test/data/GSE208081_MHb_neuronmap.rds'
x <- readRDS(input)
group_vars <- c('Sample','Group','cell_type','annotation')
m <- x[[]]
cells <- rownames(m)[which(m$cell_type == 'MHb-Neuron')]
if (length(cells) != ncol(x)) x <- x[, cells]
DefaultAssay(x) <- 'RNA'
m <- x[[]][,group_vars,drop=FALSE]
stopifnot(!anyNA(m), !any(grepl('#', unlist(m), fixed=TRUE)))
x$metacell_grouping <- keys <- do.call(paste, c(m, sep='#'))
counts <- LayerData(x, assay='RNA', layer='counts')
stopifnot(identical(colnames(counts), colnames(x)))
threshold <- ceiling(0.05 * ncol(x))
detected <- Matrix::rowSums(counts > 0)
features <- names(detected)[detected >= threshold]
write.table(data.frame(gene=features, cells_with_positive_counts=unname(detected[features]), fraction=unname(detected[features])/ncol(x)), 'selected_genes.tsv', sep='\t', row.names=FALSE, quote=FALSE)
rm(counts)
x <- SetupForWGCNA(x, wgcna_name='MHb_neurons', features=features)
groups <- split(rownames(m),keys)
stats <- do.call(rbind,lapply(names(groups),function(key) {
  z <- groups[[key]]
  data.frame(m[z[1],,drop=FALSE], group_id=key, input_cells=length(z), target_metacells=100L, metacells=0L, cells_represented=0L, max_shared=NA_integer_, mean_shared=NA_real_, median_shared=NA_real_, density=NA_real_, status=if(length(z)<25L) 'below_min_cells' else 'no_metacells_returned')
}))
rownames(stats) <- NULL
pieces <- list()
for(i in which(stats$input_cells >= 25L)) {
  key <- stats$group_id[i]
  message('Constructing ', key, ' (',stats$input_cells[i],' cells)')
  agg <- ConstructMetacells(x[,groups[[key]]], name=key, ident.group='annotation', k=25, reduction='harmony', assay='RNA', layer='counts', slot='counts', mode='average', max_shared=15, target_metacells=100, meta=as.list(stats[i,group_vars]), return_metacell=TRUE)
  if(is.null(agg)) next
  parts <- strsplit(agg$cells_merged, ',', fixed=TRUE)
  stopifnot(all(lengths(parts)==25L), all(unlist(parts) %in% groups[[key]]), agg@misc$run_stats$max_shared <=15L, ncol(agg)<=100L)
  stats$metacells[i] <- ncol(agg)
  stats$cells_represented[i] <- length(unique(unlist(parts)))
  for (field in c('max_shared','mean_shared','median_shared','density')) stats[[field]][i] <- agg@misc$run_stats[[field]]
  stats$status[i] <- if(ncol(agg)==100L) 'target_reached' else 'below_target'
  agg$metacell_grouping <- key
  pieces[[key]] <- agg
}
stopifnot(length(pieces)>0L)
mc <- if(length(pieces)==1L) pieces[[1]] else JoinLayers(merge(pieces[[1]], unname(pieces[-1])))
Idents(mc) <- 'annotation'
x <- SetMetacellObject(x, mc)
runstats <- stats[stats$metacells>0,c(group_vars,'group_id','metacells','max_shared','mean_shared','median_shared','density')]
names(runstats)[names(runstats)=='group_id'] <- 'name'
names(runstats)[names(runstats)=='metacells'] <- 'n'
params <- list(metacell_k=25, metacell_reduction='harmony', metacell_assay='RNA', metacell_layer='counts', metacell_stats=runstats, max_shared=15, min_cells=25, target_metacells=100, group_by=group_vars, ident_group='annotation', normalization='LogNormalize', scale_factor=10000, seed=2026)
x <- SetWGCNAParams(x, params=params)
x <- NormalizeMetacells(x, normalization.method='LogNormalize', scale.factor=10000, verbose=FALSE)
mc <- GetMetacellObject(x)
stopifnot(ncol(mc)==sum(stats$metacells), identical(dim(LayerData(mc, layer='counts')),dim(LayerData(mc, layer='data'))))
# For preview only, project each metacell to the average position of its
# constituent cells on the pre-existing neuron UMAP (no new embedding fit).
u <- Embeddings(x[['neuron_umap']])[,1:2,drop=FALSE]
pos <- t(vapply(strsplit(mc$cells_merged, ',', fixed=TRUE), function(ids) colMeans(u[ids,,drop=FALSE]), numeric(2)))
rownames(pos) <- colnames(mc)
colnames(pos) <- c('mcpUMAP_1','mcpUMAP_2')
mc[['neuron_umap_centroid']] <- CreateDimReducObject(embeddings=pos, assay='RNA', key='mcpUMAP_')
x <- SetMetacellObject(x, mc)
write.table(stats,'metacell_counts.tsv',sep='\t',row.names=FALSE,quote=FALSE,na='NA')
write.table(cbind(metacell=colnames(mc), mc[[]], pos),'metacell_membership.tsv',sep='\t',row.names=FALSE,quote=FALSE,na='NA')
preview <- data.frame(mc[[]], x=pos[,1], y=pos[,2])
cell_plot <- data.frame(m[rownames(u),], x=u[,1], y=u[,2])
projection <- ggplot() + geom_point(data=cell_plot,aes(x,y),size=0.30,color='grey75') + geom_point(data=preview,aes(x,y,color=annotation),size=1.1,alpha=0.8) + coord_equal() + theme_bw() + labs(title='Metacells on the existing neuron UMAP',subtitle='Colored points: member-cell centroids; gray points: input cells',x='Neuron UMAP 1',y='Neuron UMAP 2',color='Annotation')
by_group <- ggplot(stats, aes(annotation, Sample)) + geom_tile(aes(fill=metacells), color='grey80') + geom_text(aes(label=ifelse(status=='below_min_cells', '0*', as.character(metacells))), size=3) + facet_wrap(~Group, scales='free_y') + scale_fill_gradient(low='white', high='#3B8BC2',limits=c(0,100)) + theme_bw() + labs(title='Metacell counts by sample, condition, and annotation',subtitle='0* = fewer than 25 input cells; blank = no input cells',x='Annotation',y='Sample',fill='Metacells') + theme(panel.grid=element_blank())
for (ext in c('pdf','png')) {
  ggsave(paste0('metacell_umap_preview.', ext), projection, width=8.5,height=6,dpi=180)
  ggsave(paste0('metacell_counts_preview.', ext), by_group, width=10,height=6,dpi=180)
}
summary <- c('# MHb neuron metacell preprocessing','',sprintf('- Input: %s MHb-Neuron cells; %s RNA genes selected (positive counts in at least %d cells, i.e. at least 5%%).', ncol(x), length(features), threshold),sprintf('- Metacells: %s across %s of %s observed groups (median %g per producing group; range %s).',ncol(mc),sum(stats$metacells>0),nrow(stats),median(stats$metacells[stats$metacells>0]),paste(range(stats$metacells[stats$metacells>0]),collapse='–')),sprintf('- Groups below the 25-cell minimum: %s. Eligible groups with no metacells returned: %s. Groups reaching the 100-metacell target: %s.',sum(stats$status=='below_min_cells'),sum(stats$status=='no_metacells_returned'),sum(stats$status=='target_reached')),sprintf('- All metacells contain 25 member cells; largest verified within-group overlap: %s cells.',max(stats$max_shared,na.rm=TRUE)),'- hdWGCNA constructed metacells independently by Sample (sample ID), Group (condition), cell_type, and annotation, using all 50 Harmony dimensions and averaged RNA counts, with annotation as the identity. Target 100 is an upper bound, not a guarantee under the overlap constraint.','- Normalization: Seurat LogNormalize, scale factor 10,000, using the full RNA assay. The selected gene list is stored separately and registered in the checkpoint for later use.','- UMAP preview: centroids of member cells on the existing neuron UMAP, not a newly fitted metacell UMAP.','- No network construction or downstream analysis was performed.','',paste0('Software: Seurat ',packageVersion('Seurat'),'; hdWGCNA ',packageVersion('hdWGCNA'),'. Random seed: 2026.'))
writeLines(summary,'metacell_summary.md')
writeLines(capture.output(sessionInfo()),'session_info.txt')
cat(paste(summary,collapse='\n'), '\n')
saveRDS(x,'MHb_neurons_metacell_checkpoint.rds',compress='gzip')
