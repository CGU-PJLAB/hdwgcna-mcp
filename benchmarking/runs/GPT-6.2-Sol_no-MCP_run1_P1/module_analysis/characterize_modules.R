suppressPackageStartupMessages({library(Seurat); library(ggplot2); library(patchwork)})
ns <- loadNamespace('hdWGCNA')
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) setwd(args[1])
out <- 'module_analysis'; name <- 'MHb_Neuron'
dir.create(out, showWarnings = FALSE)
options(Seurat.object.assay.version = 'v3')
set.seed(42L)
write_csv <- function(x, f) write.csv(x, file.path(out, paste0(f, '.csv')), row.names = FALSE)
write_cells <- function(x, f) write_csv(data.frame(cell_id = rownames(x), x, check.names = FALSE), f)
fig <- function(p, f, w, h) {
  ggsave(file.path(out, paste0(f, '.png')), p, width = w, height = h, dpi = 180, bg = 'white')
  ggsave(file.path(out, paste0(f, '.pdf')), p, width = w, height = h, bg = 'white')
}
x <- readRDS('network/MHb_Neuron_network_checkpoint.rds')
stopifnot(all(x$cell_type == 'MHb-Neuron'), !anyNA(x$Sample), 'neuron_umap' %in% Reductions(x))
net <- hdWGCNA::GetNetworkData(x, wgcna_name = name)
if (!file.exists(net$TOMFiles)) net$TOMFiles <- normalizePath('network/TOM/MHb_Neuron_TOM.rda', mustWork = TRUE)
stopifnot(identical(normalizePath(net$TOMFiles), normalizePath('network/TOM/MHb_Neuron_TOM.rda')) || file.info(net$TOMFiles)$size == file.info('network/TOM/MHb_Neuron_TOM.rda')$size)
x <- hdWGCNA:::SetNetworkData(x, net, wgcna_name = name)
original_harmony <- Embeddings(x[['harmony']])
message('Calculating module eigengenes with Sample Harmony correction')
x <- hdWGCNA::ModuleEigengenes(x, group.by.vars = 'Sample', assay = 'RNA', verbose = FALSE, wgcna_name = name)
stopifnot(identical(original_harmony, Embeddings(x[['harmony']])))
mods <- hdWGCNA::GetModules(x, wgcna_name = name)
me <- hdWGCNA::GetMEs(x, harmonized = FALSE, wgcna_name = name)
hme <- hdWGCNA::GetMEs(x, harmonized = TRUE, wgcna_name = name)
stopifnot(identical(rownames(hme), colnames(x)), identical(rownames(me), colnames(x)), all(is.finite(as.matrix(hme))))
assigned <- sort(setdiff(unique(as.character(mods$module)), 'grey'))
write_cells(me, 'module_eigengenes_raw')
write_cells(hme, 'module_eigengenes_sample_adjusted')
message('Calculating Pearson kME and symmetric intramodular TOM degree')
expr <- LayerData(x, assay = 'RNA', layer = 'data')[mods$gene_name, rownames(hme), drop = FALSE]
kme <- hdWGCNA:::corSparse(Matrix::t(expr), as.matrix(hme))
colnames(kme) <- paste0('kME_', colnames(hme))
stopifnot(all(is.finite(kme)), max(abs(kme[seq_len(10),] - stats::cor(t(as.matrix(expr[seq_len(10),])), hme))) < 1e-10)
mods <- cbind(mods, as.data.frame(kme))
rownames(mods) <- mods$gene_name
mods$kME_own <- NA_real_
for (m in assigned) mods$kME_own[mods$module == m] <- mods[mods$module == m, paste0('kME_', m)]
x <- hdWGCNA:::SetModules(x, mods, wgcna_name = name)
TOM <- hdWGCNA::GetTOM(x, wgcna_name = name)
stopifnot(identical(rownames(TOM), read.csv('network/TOM/TOM_gene_order.csv')$gene_name))
deg <- do.call(rbind, lapply(assigned, function(m) {
  genes <- mods$gene_name[mods$module == m]
  t <- TOM[genes, genes, drop = FALSE]; diag(t) <- 0
  degree <- rowSums(t)
  data.frame(gene_name = genes, module = m, degree = as.numeric(degree), weighted_degree = as.numeric(degree/max(degree)))
}))
x <- hdWGCNA:::SetDegrees(x, deg, wgcna_name = name)
mods$TOM_intramodular_degree <- deg$degree[match(mods$gene_name, deg$gene_name)]
mods$TOM_intramodular_degree_scaled <- deg$weighted_degree[match(mods$gene_name, deg$gene_name)]
x <- hdWGCNA:::SetModules(x, mods, wgcna_name = name)
write_csv(mods, 'module_assignments_and_connectivity')
write_csv(deg, 'TOM_intramodular_connectivity')
ranked <- do.call(rbind, lapply(assigned, function(m) {
  z <- mods[mods$module == m, ]; z <- z[order(-z$kME_own, z$gene_name), ]
  data.frame(module = m, rank = seq_len(nrow(z)), gene_name = z$gene_name, kME = z$kME_own, TOM_intramodular_degree = z$TOM_intramodular_degree)
}))
hubs <- ranked[ranked$rank <= 10L, ]; signatures <- ranked[ranked$rank <= 25L, ]
stopifnot(all(table(hubs$module) == 10), all(table(signatures$module) == 25))
write_csv(hubs, 'top_10_hub_genes_per_module')
write_csv(signatures, 'UCell_top_25_signatures')
kp <- lapply(assigned, function(m) {
  z <- hubs[hubs$module == m, ]; z$gene_name <- factor(z$gene_name, levels = rev(z$gene_name))
  ggplot(z, aes(kME, gene_name)) + geom_col(fill = m, alpha = 0.85) +
    coord_cartesian(xlim = c(min(0, min(hubs$kME)), 1)) +
    labs(title = m, x = 'Pearson kME', y = NULL) + theme_bw(base_size = 10) + theme(plot.title = element_text(face = 'bold'))
})
fig(wrap_plots(kp, ncol = 3) + plot_annotation(title = 'Top 10 hub genes per module', subtitle = 'Ranked by correlation with the Sample-adjusted eigengene'), 'kME_top_hubs', 12, 10)
embed <- Embeddings(x[['neuron_umap']])[colnames(x), , drop = FALSE]
stopifnot(identical(rownames(embed), rownames(hme)))
feature_panels <- function(mat, f, title, subtitle, diverging = FALSE) {
  stopifnot(identical(rownames(mat), rownames(embed)))
  p <- lapply(assigned, function(m) {
    z <- data.frame(X = embed[, 1], Y = embed[, 2], value = mat[, m]); z <- z[order(z$value), ]
    g <- ggplot(z, aes(X, Y, colour = value)) + geom_point(size = 0.45, alpha = 0.95) + coord_equal() +
      labs(title = m, x = 'Neuron UMAP 1', y = 'Neuron UMAP 2', colour = NULL) + theme_bw(base_size = 9) +
      theme(plot.title = element_text(face = 'bold'), legend.key.height = grid::unit(0.38, 'cm'))
    if (diverging) g + scale_colour_gradient2(low = '#24558C', mid = 'grey95', high = '#B32829', midpoint = 0) else g + scale_colour_viridis_c(option = 'magma', limits = c(0, 1))
  })
  fig(wrap_plots(p, ncol = 3) + plot_annotation(title = title, subtitle = subtitle), f, 12, 10)
}
feature_panels(hme, 'module_activity_neuron_umap', 'Module eigengene activity on neuron_umap', 'Harmony-adjusted by Sample; color scales are module-specific', TRUE)
rc <- stats::cor(hme[, assigned, drop = FALSE])
write_csv(data.frame(module = rownames(rc), rc, check.names = FALSE), 'module_eigengene_correlations')
cp <- function() corrplot::corrplot(rc, method = 'color', type = 'upper', order = 'original',
  col = grDevices::colorRampPalette(c('#24558C', 'white', '#B32829'))(201), tl.col = 'black', tl.srt = 45,
  addCoef.col = 'black', number.cex = 0.7, title = 'Sample-adjusted module eigengene correlations', mar = c(0, 0, 3, 0))
pdf(file.path(out, 'module_correlogram.pdf'), width = 8, height = 7); cp(); invisible(dev.off())
png(file.path(out, 'module_correlogram.png'), width = 1440, height = 1260, res = 180); cp(); invisible(dev.off())
message('Scoring top 25 signatures with UCell')
signature_list <- split(signatures$gene_name, signatures$module)
x <- UCell::AddModuleScore_UCell(x, features = signature_list, assay = 'RNA', slot = 'counts', ncores = 1, name = '_UCell')
scores <- x[[]][, paste0(assigned, '_UCell'), drop = FALSE]; colnames(scores) <- assigned
stopifnot(identical(rownames(scores), colnames(x)), all(is.finite(as.matrix(scores))), min(scores) >= 0, max(scores) <= 1)
x <- hdWGCNA:::SetModuleScores(x, scores, wgcna_name = name)
write_cells(scores, 'UCell_module_scores')
feature_panels(scores, 'UCell_scores_neuron_umap', 'UCell module scores on neuron_umap', 'Top 25 genes per module by kME; shared score scale from 0 to 1')
message('Generating TOM-based gene network visualizations')
set.seed(42L)
small <- do.call(rbind, lapply(assigned, function(m) {
  z <- ranked[ranked$module == m, ]; i <- c(1:3, sample(4:nrow(z), 5, replace = FALSE)); z[i, ]
}))
small$hub <- small$rank <= 3L
small$label <- ifelse(small$hub, small$gene_name, '')
make_edges <- function(source, target = source) {
  ix <- which(TOM[source, target, drop = FALSE] > 0, arr.ind = TRUE)
  a <- source[ix[, 1]]; b <- target[ix[, 2]]
  z <- data.frame(from = pmin(a, b), to = pmax(a, b), TOM_weight = TOM[cbind(match(a, rownames(TOM)), match(b, colnames(TOM)))])
  z <- z[z$from != z$to & !duplicated(z[c('from', 'to')]), ]
  g1 <- as.character(mods[z$from, 'module']); g2 <- as.character(mods[z$to, 'module'])
  z$edge_group <- ifelse(g1 == g2, g1, 'between modules')
  z
}
# Keep the strongest fraction within each module and among between-module edges.
thin <- function(edges, fraction) {
  z <- do.call(rbind, lapply(split(edges, edges$edge_group), function(e) {
    head(e[order(-e$TOM_weight, e$from, e$to), ], round(nrow(e) * fraction))
  }))
  z[order(z$edge_group != 'between modules', z$TOM_weight), ]
}
sm_all <- make_edges(small$gene_name)
sm_edges <- thin(sm_all, 0.75)
g <- igraph::graph_from_data_frame(sm_edges[, 1:3], directed = FALSE, vertices = data.frame(name = small$gene_name))
set.seed(42L)
xy <- igraph::layout_with_fr(g, weights = (igraph::E(g)$TOM_weight)^2, niter = 1500)
small$UMAP1 <- xy[, 1]; small$UMAP2 <- xy[, 2]
network_plot <- function(nodes, edges, title, subtitle, is_umap = FALSE) {
  i <- match(edges$from, nodes$gene_name); j <- match(edges$to, nodes$gene_name)
  edges$x <- nodes$UMAP1[i]; edges$y <- nodes$UMAP2[i]; edges$xend <- nodes$UMAP1[j]; edges$yend <- nodes$UMAP2[j]
  colours <- c(setNames(assigned, assigned), 'between modules' = 'grey70')
  ggplot() + geom_segment(data = edges, aes(x, y, xend = xend, yend = yend, colour = edge_group, alpha = TOM_weight), linewidth = if (is_umap) 0.12 else 0.25, show.legend = FALSE) +
    geom_point(data = nodes, aes(UMAP1, UMAP2, colour = module, size = hub), alpha = 0.9) +
    ggrepel::geom_text_repel(data = nodes[nzchar(nodes$label), ], aes(UMAP1, UMAP2, label = label),
      size = if (is_umap) 2.6 else 3.2, seed = 42, max.overlaps = Inf, max.iter = 20000, max.time = 5,
      box.padding = 0.35, min.segment.length = 0, segment.size = 0.2) +
    scale_colour_manual(values = colours, breaks = assigned) +
    scale_alpha_continuous(range = if (is_umap) c(0.025, 0.25) else c(0.035, 0.45)) +
    scale_size_manual(values = if (is_umap) c('FALSE' = 0.7, 'TRUE' = 2) else c('FALSE' = 2.2, 'TRUE' = 4), guide = 'none') +
    coord_equal() + labs(title = title, subtitle = subtitle, colour = 'Module', x = if (is_umap) 'Gene UMAP 1' else NULL, y = if (is_umap) 'Gene UMAP 2' else NULL) +
    (if (is_umap) theme_bw(base_size = 11) else theme_void(base_size = 11))
}
write_csv(small, 'hub_gene_network_nodes')
write_csv(sm_edges, 'hub_gene_network_edges')
fig(network_plot(small, sm_edges, 'MHb-Neuron hub-gene network', '3 hubs and 5 additional genes per module; strongest 75% of eligible TOM connections'), 'hub_gene_network', 11, 8.5)
all_genes <- ranked$gene_name
anchors <- hubs$gene_name
set.seed(42L)
coordinates <- uwot::umap(TOM[all_genes, anchors, drop = FALSE], n_neighbors = 25, metric = 'cosine', spread = 1,
  min_dist = 0.4, n_threads = 1, n_sgd_threads = 1, verbose = FALSE)
gu <- ranked
stopifnot(all(is.finite(coordinates)))
gu$UMAP1 <- coordinates[, 1]; gu$UMAP2 <- coordinates[, 2]; gu$hub <- gu$rank <= 10L
 gu$label <- ifelse(gu$rank <= 5L, gu$gene_name, '')
large_all <- make_edges(all_genes, anchors)
large_edges <- thin(large_all, 0.05)
write_csv(gu, 'gene_network_umap_coordinates')
write_csv(large_edges, 'gene_network_umap_edges')
# Store the standard hdWGCNA UMAP fields as well as rank and label for reproducibility.
gu_store <- data.frame(UMAP1 = gu$UMAP1, UMAP2 = gu$UMAP2, gene = gu$gene_name,
  module = factor(gu$module, levels = assigned), color = gu$module, hub = ifelse(gu$hub, 'hub', 'other'),
  kME = ave(gu$kME, gu$module, FUN = function(v) (v - min(v)) / diff(range(v))), rank = gu$rank, label = gu$label)
x <- hdWGCNA::SetModuleUMAP(x, gu_store, wgcna_name = name)
fig(network_plot(gu, large_edges, 'MHb-Neuron gene-network UMAP', '10 hubs per module as UMAP features; strongest 5% of gene-to-hub TOM connections; 5 labels per module', TRUE), 'gene_network_umap', 12, 9)
stopifnot(all(table(small$module) == 8L), all(table(small$module[small$hub]) == 3L), all(table(gu$module[gu$hub]) == 10L), all(table(gu$module[nzchar(gu$label)]) == 5L))
counts <- data.frame(plot = c('hub_gene_network', 'gene_network_umap'), genes = c(nrow(small), nrow(gu)), hubs = c(sum(small$hub), sum(gu$hub)),
  labels = c(sum(nzchar(small$label)), sum(nzchar(gu$label))), eligible_edges = c(nrow(sm_all), nrow(large_all)),
  displayed_edges = c(nrow(sm_edges), nrow(large_edges)), target_fraction = c(0.75, 0.05))
counts$displayed_fraction <- counts$displayed_edges / counts$eligible_edges
write_csv(counts, 'gene_network_plot_counts')
x@misc[[name]]$module_analysis <- list(sample_field = 'Sample', kME_correlation = 'Pearson', connectivity = 'symmetric signed TOM row sums excluding diagonal',
  UCell_signatures = signature_list, plot_counts = counts, hub_network_nodes = small, hub_network_edges = sm_edges, gene_network_umap_edges = large_edges)
writeLines(c(sprintf('MHb-Neuron cells: %d across %d samples', ncol(x), length(unique(x$Sample))),
  sprintf('Assigned modules: %d; assigned genes: %d; total network genes: %d', length(assigned), nrow(ranked), nrow(mods)),
  'Module eigengenes were computed by module-wise PCA on normalized RNA and Harmony-adjusted by Sample. Original module assignments were retained.',
  'Pearson kME uses normalized single-cell RNA expression and Sample-adjusted eigengenes. TOM intramodular degree sums same-module connections, excluding self-links.',
  'UCell scores use 25 genes per assigned module, ranked by own-module kME, evaluated against whole RNA counts.',
  'Each edge plot shows the strongest requested fraction within each edge group (within a module or between modules), rounding to a whole edge. Edges are undirected and self-links were excluded.',
  'The gene-network UMAP embeds all assigned genes using TOM similarities to the 10 top hubs per module.'), file.path(out, 'module_analysis_summary.txt'))
writeLines(capture.output(sessionInfo()), file.path(out, 'session_info.txt'))
message('Saving updated Seurat object')
saveRDS(x, file.path(out, 'MHb_Neuron_module_analysis_checkpoint.rds'), compress = 'gzip')
cat(readLines(file.path(out, 'module_analysis_summary.txt')), sep = '\n')
print(counts)
