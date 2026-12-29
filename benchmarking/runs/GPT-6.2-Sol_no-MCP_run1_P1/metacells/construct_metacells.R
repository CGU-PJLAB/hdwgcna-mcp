suppressPackageStartupMessages({library(Seurat); library(ggplot2)})
loadNamespace('hdWGCNA')
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1] else '/data/GSE208081_MHb_neuronmap.rds'
out <- if (length(args) >= 2) args[2] else '/output/metacells'
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_csv <- function(x, f) write.csv(x, file.path(out, f), row.names = FALSE, na = '')
set.seed(42)
options(Seurat.object.assay.version = 'v3')
x <- readRDS(input)
group_cols <- c('Sample', 'Group', 'cell_type', 'annotation')
keep <- rownames(x[[]])[!is.na(x$cell_type) & x$cell_type == 'MHb-Neuron']
stopifnot(length(keep) > 0)
if (!identical(keep, colnames(x))) x <- x[, keep]
DefaultAssay(x) <- 'RNA'
meta <- x[[]][, group_cols, drop = FALSE]
stopifnot(!anyNA(meta), identical(rownames(meta), colnames(x)))
counts <- LayerData(x, assay = 'RNA', layer = 'counts')
stopifnot(identical(colnames(counts), colnames(x)))
chunk <- split(seq_len(nrow(counts)), ceiling(seq_len(nrow(counts)) / 1000))
detected <- unlist(lapply(chunk, function(i) Matrix::rowSums(counts[i, , drop = FALSE] > 0)), use.names = FALSE)
threshold <- ceiling(0.05 * ncol(x))
selected <- detected >= threshold
features <- rownames(counts)[selected]
stopifnot(length(features) > 0)
write_csv(data.frame(gene = features, detected_cells = detected[selected], fraction = detected[selected] / ncol(x)), 'selected_genes.csv')
x <- hdWGCNA::SetupForWGCNA(x, wgcna_name = 'MHb_Neuron', features = features)
# A counts-only working copy avoids repeatedly splitting the full input object.
work <- CreateSeuratObject(counts = counts[features, , drop = FALSE], meta.data = meta, assay = 'RNA')
work[['harmony']] <- x[['harmony']]
stopifnot(identical(rownames(work), features))
groups <- split(seq_len(nrow(meta)), do.call(paste, c(meta, sep = '#')))
k <- 25L; max_shared <- 15L; min_cells <- 25L; target <- 100L
qc <- vector('list', length(groups)); objs <- vector('list', length(groups))
for (i in seq_along(groups)) {
  ix <- groups[[i]]; nm <- names(groups)[i]; n <- length(ix)
  message(nm, " : ", n)
  labels <- lapply(meta[ix[1], , drop = FALSE], as.character)
  q <- data.frame(group_id = nm, as.data.frame(labels), input_cells = n, metacells = 0L,
                  used_input_cells = 0L, max_shared = NA_integer_, mean_shared = NA_real_, median_shared = NA_real_, density = NA_real_,
                  status = 'below_minimum_cells')
  if (n >= min_cells) {
    y <- work[, ix]
    mc <- NULL
    # The package discards groups if its greedy search returns only one bin.
    # For n < 2*k-max_shared, two bins are mathematically impossible.
    if (n >= 2L * k - max_shared) {
      mc <- withCallingHandlers(hdWGCNA::ConstructMetacells(y, name = nm, meta = labels,
        k = k, reduction = 'harmony', assay = 'RNA', slot = 'counts', layer = 'counts', mode = 'average',
        max_shared = max_shared, target_metacells = target, max_iter = 5000, return_metacell = TRUE,
        wgcna_name = 'MHb_Neuron'), warning = function(w) {
          if (identical(conditionMessage(w), 'Metacell failed')) invokeRestart('muffleWarning')
        })
    }
    if (is.null(mc)) {
      e <- Embeddings(y[['harmony']]); anchor <- sample.int(n, 1L)
      nn <- FNN::knn.index(e, k = k - 1L)
      members <- rownames(e)[c(nn[anchor, ], anchor)]
      expr <- LayerData(y, assay = 'RNA', layer = 'counts')[, members, drop = FALSE]
      agg <- expr %*% Matrix::Matrix(rep(1/k, k), ncol = 1L, sparse = TRUE)
      agg <- as(as(agg, "generalMatrix"), "CsparseMatrix")
      colnames(agg) <- paste0(nm, '_1')
      mc <- CreateSeuratObject(agg, assay = 'RNA')
      mc$cells_merged <- paste(members, collapse = ',')
      for (label in names(labels)) mc[[label]] <- labels[[label]]
    }
    bins <- strsplit(mc$cells_merged, ',', fixed = TRUE)
    stopifnot(all(lengths(lapply(bins, unique)) == k), all(unlist(bins) %in% colnames(y)), length(bins) <= target)
    used <- unique(unlist(bins, use.names = FALSE))
    if (length(bins) > 1L) {
      overlap <- combn(seq_along(bins), 2L, function(j) length(intersect(bins[[j[1]]], bins[[j[2]]])))
      stopifnot(max(overlap) <= max_shared)
      q$max_shared <- max(overlap); q$mean_shared <- mean(overlap); q$median_shared <- median(overlap)
    }
    mat <- LayerData(mc, assay = 'RNA', layer = 'counts')
    q$density <- Matrix::nnzero(mat) / prod(dim(mat))
    q$metacells <- ncol(mc); q$used_input_cells <- length(used)
    q$status <- if (q$metacells == target) 'target_reached' else if (q$metacells == 1L) 'single_metacell' else 'below_target'
    objs[[i]] <- mc
  }
  qc[[i]] <- q
}
qc <- do.call(rbind, qc)
objs <- Filter(Negate(is.null), objs)
mc_counts <- do.call(cbind, lapply(objs, function(z) LayerData(z, assay = 'RNA', layer = 'counts')))
mc_meta <- do.call(rbind, lapply(objs, function(z) z[[]][, c(group_cols, 'cells_merged'), drop = FALSE]))
stopifnot(identical(colnames(mc_counts), rownames(mc_meta)))
mc <- CreateSeuratObject(mc_counts, assay = 'RNA', meta.data = mc_meta)
Idents(mc) <- 'annotation'
stopifnot(ncol(mc) == sum(qc$metacells), identical(rownames(mc), features), all(table(Idents(mc)) > 0))
x <- hdWGCNA::SetMetacellObject(x, mc, wgcna_name = 'MHb_Neuron')
stats <- qc[qc$metacells > 0, ]
stats$name <- stats$group_id; stats$n <- stats$metacells
params <- list(metacell_k = k, metacell_reduction = 'harmony', metacell_assay = 'RNA',
               metacell_layer = 'counts', metacell_stats = stats, min_cells = min_cells,
               max_shared = max_shared, target_metacells = target, group.by = group_cols, ident.group = 'annotation',
               sample_col = 'Sample', condition_col = 'Group', gene_fraction = 0.05, seed = 42L)
x <- hdWGCNA:::SetWGCNAParams(x, params, wgcna_name = 'MHb_Neuron')
x <- hdWGCNA::NormalizeMetacells(x, wgcna_name = 'MHb_Neuron', assay = 'RNA', normalization.method = 'LogNormalize', scale.factor = 10000, verbose = FALSE)
mc <- hdWGCNA::GetMetacellObject(x, wgcna_name = 'MHb_Neuron')
check <- LayerData(mc, assay = 'RNA', layer = 'data')
stopifnot(identical(dim(check), dim(mc)), all(is.finite(check@x)), all(Matrix::colSums(check) > 0))
# Preview locations are centroids in the existing neuron UMAP, not a new embedding fit.
emb <- Embeddings(x[['neuron_umap']])
bins <- strsplit(mc$cells_merged, ',', fixed = TRUE)
centers <- t(vapply(bins, function(b) colMeans(emb[b, , drop = FALSE]), numeric(2)))
colnames(centers) <- c('NCUMAP_1', 'NCUMAP_2'); rownames(centers) <- colnames(mc)
mc[['neuron_umap_centroid']] <- CreateDimReducObject(embeddings = centers, key = 'NCUMAP_', assay = 'RNA')
x <- hdWGCNA::SetMetacellObject(x, mc, wgcna_name = 'MHb_Neuron')
write_csv(qc, 'metacell_counts.csv')
write_csv(aggregate(cbind(input_cells, metacells, used_input_cells) ~ Group + annotation, qc, sum), 'metacell_counts_by_condition_annotation.csv')
preview <- data.frame(metacell_id = colnames(mc), mc[[]], centers, check.names = FALSE)
write_csv(preview, 'metacell_metadata.csv')
parent <- data.frame(X = emb[, 1], Y = emb[, 2])
for (field in c('annotation', 'Sample', 'Group')) {
  p <- ggplot(preview, aes(NCUMAP_1, NCUMAP_2)) +
    geom_point(data = parent, aes(X, Y), inherit.aes = FALSE, color = 'grey88', size = 0.55) +
    geom_point(aes(colour = .data[[field]]), size = 1.55, alpha = 0.85) + coord_equal() +
    labs(title = paste('MHb metacells by', field), subtitle = 'Points are metacell centroids; grey points are input cells', x = 'Neuron UMAP 1', y = 'Neuron UMAP 2', colour = field) + theme_bw(base_size = 12)
  ggsave(file.path(out, paste0('preview_by_', tolower(field), '.png')), p, width = 8, height = 5.5, dpi = 180)
}
qc$sample_plot <- factor(qc$Sample, levels = paste0('Sample-', sort(unique(as.integer(sub('Sample-', '', qc$Sample))))))
p <- ggplot(qc, aes(annotation, sample_plot, fill = metacells)) + geom_tile(colour = 'white') +
  geom_text(aes(label = ifelse(input_cells < min_cells, '0*', metacells)), size = 3) +
  facet_grid(Group ~ ., scales = 'free_y', space = 'free_y') + scale_fill_gradient(low = 'grey96', high = '#5a98d2') +
  labs(title = 'Metacells per sample and annotation', subtitle = '* fewer than 25 input cells; blank = no input cells', x = 'Annotation', y = 'Sample', fill = 'Metacells') + theme_minimal(base_size = 12) + theme(panel.grid = element_blank())
ggsave(file.path(out, 'preview_metacell_counts.png'), p, width = 7, height = 6, dpi = 180)
single <- qc$group_id[qc$metacells == 1L]
summary_lines <- c(sprintf('Input: %s', basename(input)), sprintf('MHb-Neuron input cells: %d', ncol(x)),
  sprintf('RNA genes detected in at least 5%% of input cells: %d (minimum %d cells)', length(features), threshold),
  sprintf('Observed strata: %d; eligible: %d; excluded below 25: %d (%d cells)', nrow(qc), sum(qc$input_cells >= min_cells), sum(qc$input_cells < min_cells), sum(qc$input_cells[qc$input_cells < min_cells])),
  sprintf('Normalized metacells: %d; unique contributing input cells: %d', ncol(mc), sum(qc$used_input_cells)),
  sprintf('Metacells per eligible stratum: %d–%d; strata reaching target of %d: %d', min(qc$metacells[qc$metacells > 0]), max(qc$metacells), target, sum(qc$metacells == target)),
  sprintf('Single-metacell strata (%d): %s', length(single), paste(single, collapse = ', ')),
  sprintf('Maximum pairwise overlap: %d; all metacells have %d distinct members', max(qc$max_shared, na.rm = TRUE), k),
  'Counts were averaged from the selected RNA features and then LogNormalized at scale factor 10,000.',
  'Grouping: Sample × Group × cell_type × annotation. Active identities: annotation. Neighbors: all 50 Harmony dimensions.',
  'Preview coordinates are cell-member centroids in the pre-existing neuron UMAP.',
  'Stopped after normalization, previews and count tables; no network analysis was run.')
writeLines(summary_lines, file.path(out, 'metacell_summary.txt'))
writeLines(capture.output(sessionInfo()), file.path(out, 'session_info.txt'))
cat(paste(summary_lines, collapse = '\n'), '\n')
saveRDS(mc, file.path(out, 'normalized_metacells.rds'), compress = 'gzip')
saveRDS(x, file.path(out, 'MHb_Neuron_metacell_checkpoint.rds'), compress = 'gzip')
