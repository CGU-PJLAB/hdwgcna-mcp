options(warn=1, Seurat.object.assay.version="v3")
suppressPackageStartupMessages({library(Seurat); library(hdWGCNA); library(ggplot2)})
args <- commandArgs(trailingOnly=TRUE)
input <- if (length(args) >= 1L) args[[1L]] else '/data/GSE208081_MHb_neuronmap.rds'
out <- if (length(args) >= 2L) args[[2L]] else '/output/metacell_construction'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
write_tsv <- function(d, f) write.table(d, file.path(out,f), sep='\t', quote=FALSE, row.names=FALSE, na='NA')
seed <- 42L
set.seed(seed)
key_cols <- c('Sample', 'Group', 'cell_type', 'annotation')
k <- 25L
max_shared <- 15L
min_cells <- 25L
target <- 100L
fraction <- 0.05
wname <- 'MHb_Neuron'
obj <- readRDS(input)
DefaultAssay(obj) <- 'RNA'
md <- obj[[]]
keep <- rownames(md)[!is.na(md$cell_type) & md$cell_type == 'MHb-Neuron']
if (!identical(keep, colnames(obj))) obj <- subset(obj, cells=keep)
md <- obj[[]][colnames(obj),key_cols,drop=FALSE]
stopifnot(complete.cases(md), !any(grepl('#', unlist(lapply(md,as.character)), fixed=TRUE)))
counts <- LayerData(obj, assay='RNA', layer='counts')
detected <- Matrix::rowSums(counts > 0)
threshold <- ceiling(fraction*ncol(obj))
selected <- names(detected)[detected >= threshold]
stopifnot(length(selected) > 0L)
obj <- SetupForWGCNA(obj, wgcna_name=wname, features=selected)
write_tsv(data.frame(gene=selected, detected_cells=unname(detected[selected]), fraction_detected=unname(detected[selected])/ncol(obj)), 'selected_genes.tsv')
key <- do.call(paste, c(lapply(md, as.character), sep='#'))
idx <- split(seq_len(nrow(md)), key)
tab <- data.frame(group_id=names(idx), md[vapply(idx, `[`, integer(1), 1L),,drop=FALSE], input_cells=lengths(idx), metacell_count=0L, max_pairwise_overlap=NA_integer_, target_metacells=target, status='below_min_cells', row.names=NULL)

# Construct within each group. hdWGCNA drops any valid single-metacell group;
# keep one 25-cell neighborhood in that case (no pairwise overlap to test).
parts <- list()
for (i in which(tab$input_cells >= min_cells)) {
  group_id <- tab$group_id[i]
  sub <- obj[, colnames(obj)[idx[[group_id]]]]
  info <- lapply(tab[i,key_cols,drop=FALSE], as.character)
  state <- .Random.seed
  mc <- withCallingHandlers(
    ConstructMetacells(sub, name=group_id, ident.group='annotation', k=k, reduction='harmony', assay='RNA', slot='counts', layer='counts', meta=info, return_metacell=TRUE, mode='average', max_shared=max_shared, target_metacells=target, max_iter=5000, wgcna_name=wname),
    warning=function(w) if (identical(conditionMessage(w), 'Metacell failed')) invokeRestart('muffleWarning'))
  if (is.null(mc)) {
    # Recover the first neighborhood using the same seed and KNN convention.
    rng_after <- .Random.seed
    .Random.seed <- state
    h <- Embeddings(sub[['harmony']])
    nn <- FNN::knn.index(as.data.frame(h), k=k-1L)
    center <- sample.int(nrow(h), size=1L)
    .Random.seed <- rng_after
    members <- rownames(h)[c(nn[center,],center)]
    avg <- Matrix::rowMeans(counts[,members,drop=FALSE]); mat <- Matrix::sparseMatrix(i=which(avg != 0), j=rep(1L,sum(avg != 0)), x=avg[avg != 0], dims=c(length(avg),1L), dimnames=list(names(avg),NULL))
    colnames(mat) <- paste0(group_id,'_1')
    mc <- CreateSeuratObject(mat, assay='RNA')
    mc$cells_merged <- paste(members,collapse=',')
    for (nm in key_cols) mc[[nm]] <- info[[nm]]
  }
  mem <- strsplit(mc$cells_merged, ',', fixed=TRUE)
  pool <- colnames(sub)
  stopifnot(all(lengths(mem)==k), all(vapply(mem, function(x) length(unique(x))==k && all(x %in% pool),logical(1))))
  # Independently validate overlap and group membership from cell barcodes.
  incidence <- Matrix::sparseMatrix(i=match(unlist(mem,use.names=FALSE),pool),j=rep(seq_along(mem),each=k),x=1,dims=c(length(pool),length(mem)))
  overlap <- as.matrix(crossprod(incidence))
  mx <- if (length(mem)>1L) max(overlap[upper.tri(overlap)]) else NA_integer_
  stopifnot(is.na(mx) || mx<=max_shared, ncol(mc)<=target)
  tab$metacell_count[i] <- ncol(mc)
  tab$max_pairwise_overlap[i] <- mx
  tab$status[i] <- if (ncol(mc)==target) 'target_reached' else if(ncol(mc)==1L) 'single_metacell' else 'below_target'
  parts[[group_id]] <- mc
  message(group_id, ': ', ncol(mc), ' metacells from ',length(pool),' cells')
}
stopifnot(length(parts)>0L)
# Assemble the common feature space directly to handle mixed Seurat assay classes.
matrices <- lapply(parts, function(x) as(LayerData(x, assay='RNA', layer='counts'), 'dgCMatrix'))
stopifnot(all(vapply(matrices, function(x) identical(rownames(x),rownames(counts)), logical(1))))
mc_counts <- do.call(cbind, unname(matrices))
mc_metadata <- do.call(rbind, unname(lapply(parts, function(x) x[[]][,c(key_cols,'cells_merged'),drop=FALSE])))
stopifnot(identical(rownames(mc_metadata),colnames(mc_counts)), !anyDuplicated(colnames(mc_counts)))
mc <- CreateSeuratObject(mc_counts, assay='RNA', meta.data=mc_metadata)
rm(parts, matrices, mc_counts)
Idents(mc) <- 'annotation'
stopifnot(ncol(mc)==sum(tab$metacell_count), all(as.character(Idents(mc))==as.character(mc$annotation)))
write_tsv(tab, 'metacell_counts.tsv')
write_tsv(aggregate(cbind(input_cells,metacell_count) ~ annotation + Group,tab,sum), 'metacell_counts_by_annotation_condition.tsv')
meta_export <- mc[[]]
write_tsv(data.frame(metacell_id=rownames(meta_export), meta_export[,c(key_cols,'cells_merged')]),'metacell_membership.tsv')
obj <- SetMetacellObject(obj, mc, wgcna_name=wname)
params <- list(metacell_k=k, metacell_reduction='harmony', metacell_assay='RNA', metacell_layer='counts', metacell_stats=tab, group.by=key_cols, ident.group='annotation', max_shared=max_shared, min_cells=min_cells, target_metacells=target, seed=seed, gene_fraction=fraction)
obj@misc[[wname]]$wgcna_params <- params
obj <- NormalizeMetacells(obj, wgcna_name=wname, normalization.method='LogNormalize', scale.factor=10000, verbose=FALSE)

# PCA/UMAP are computed only to visualize the normalized metacells.
mc <- GetMetacellObject(obj, wgcna_name=wname)
normalized <- LayerData(mc, assay='RNA', layer='data')[selected,,drop=FALSE]
vv <- Matrix::rowSums(normalized^2) - Matrix::rowSums(normalized)^2/ncol(normalized)
plot_genes <- selected[vv > 1e-8]
mc <- ScaleData(mc, features=plot_genes, verbose=FALSE)
mc <- RunPCA(mc, features=plot_genes, npcs=30L, seed.use=seed, verbose=FALSE)
mc <- RunUMAP(mc, reduction='pca', dims=1:30, seed.use=seed, verbose=FALSE)
# Drop the visualization-only dense scaled layer; retain counts, normalized data, and embeddings.
if (inherits(mc[['RNA']], 'Assay5')) {
  LayerData(mc[['RNA']], layer='scale.data') <- NULL
} else {
  mc[['RNA']] <- SetAssayData(mc[['RNA']], layer='scale.data', new.data=matrix(numeric(),0,0))
}
obj <- SetMetacellObject(obj, mc, wgcna_name=wname)
for (field in c('annotation','Group','Sample')) {
  label <- switch(field, annotation='annotation', Group='experimental condition', Sample='sample')
  p <- DimPlotMetacells(obj, reduction='umap', group.by=field, shuffle=TRUE, seed=seed, pt.size=1) + ggtitle(paste('Metacell UMAP by',label))
  ggsave(file.path(out,paste0('metacell_umap_by_',tolower(field),'.png')), p, width=8, height=6, dpi=250, bg='white')
}
stopifnot(ncol(LayerData(mc, assay='RNA', layer='data'))==ncol(mc))
writeLines(c('# MHb-Neuron metacell construction', '',
  sprintf('- Single cells: %s', ncol(obj)),
  sprintf('- Genes selected: %s (nonzero RNA counts in ≥%d cells [≥5%%] across all MHb-Neuron cells, before excluding small groups).',length(selected),threshold),
  sprintf('- Four-field groups: %d observed; %d below the 25-cell minimum; %d constructed.',nrow(tab),sum(tab$input_cells<min_cells),sum(tab$metacell_count>0)),
  sprintf('- Metacells: %d total; %d groups reached 100; %d eligible groups yielded a single metacell.', ncol(mc), sum(tab$metacell_count==target), sum(tab$metacell_count==1L)),
  sprintf('- Maximum observed within-group pairwise overlap: %d.', max(tab$max_pairwise_overlap,na.rm=TRUE)),
  '- Grouping: `Sample` (sample), `Group` (condition), `cell_type`, `annotation`; metacell identities: `annotation`.',
  '- Aggregation: average RNA counts for each seed cell and its 24 nearest neighbors in all 50 Harmony dimensions. No metacell crosses group boundaries. A valid singleton neighborhood is retained if hdWGCNA cannot form a pair.',
  '- Normalization: Seurat LogNormalize (scale factor 10,000). The ≥5% genes were registered in the hdWGCNA setup, while the full RNA matrix was retained for aggregation and normalization.',
  '- Preview: UMAP from 30 PCs of normalized metacell expression for selected genes with nonzero variance. The three plots use the same embedding.',
  '- `metacell_counts.tsv` includes all observed groups and shows zero for groups below the minimum; `NA` overlap indicates fewer than two metacells.',
  '- `MHb_Neuron_metacell_prepared.rds` stores the parent Seurat object with the normalized metacell object embedded. Retrieve it with `hdWGCNA::GetMetacellObject(obj)`.',
  '- Stopped after normalization, preview plots, and counts. No soft-threshold testing, network construction, or module detection was run.'), file.path(out,'metacell_summary.md'))
saveRDS(obj,file.path(out,'MHb_Neuron_metacell_prepared.rds'),compress=FALSE)
writeLines(capture.output(sessionInfo()), file.path(out,'session_info.txt'))
