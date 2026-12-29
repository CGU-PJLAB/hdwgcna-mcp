suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(ggplot2))
invisible(loadNamespace('hdWGCNA'))
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) setwd(args[1])
out <- 'module_analysis'; nd <- file.path(out, 'module_networks'); ed <- file.path(out, 'enrichment')
stopifnot(dir.exists(ed), dir.exists(nd))
name <- 'MHb_Neuron'
write_csv <- function(x, path) write.csv(x, path, row.names = FALSE, na = '')
x <- readRDS(file.path(out, 'MHb_Neuron_module_analysis_checkpoint.rds'))
mods <- hdWGCNA::GetModules(x, wgcna_name = name)
assigned <- sort(setdiff(unique(as.character(mods$module)), 'grey'))
stopifnot(length(assigned) > 0, all(table(mods$module)[assigned] >= 25))
TOM <- hdWGCNA::GetTOM(x, wgcna_name = name)
stopifnot(identical(rownames(TOM), read.csv('network/TOM/TOM_gene_order.csv')$gene_name))
ranked <- lapply(setNames(assigned, assigned), function(m) {
  z <- mods[mods$module == m, ]; stopifnot(all(is.finite(z$kME_own)))
  z <- z[order(-z$kME_own, z$gene_name), ]
  data.frame(module = m, rank = seq_len(nrow(z)), gene_name = z$gene_name, kME = z$kME_own)
})
manifest <- list(); node_tab <- list(); edge_tab <- list()
# Blocking loop: both devices are closed and checked before the next module begins.
for (m in assigned) {
  message('Starting module network: ', m)
  nodes <- head(ranked[[m]], 25)
  nodes$ring <- rep(c('Inner', 'Outer'), c(10L, 15L))
  theta <- c(seq(0, 2*pi, length.out = 11)[1:10], seq(0, 2*pi, length.out = 16)[1:15]) + pi/2
  rad <- ifelse(nodes$ring == 'Inner', 0.48, 1.0)
  nodes$x <- rad*cos(theta); nodes$y <- rad*sin(theta)
  lr <- ifelse(nodes$ring == 'Inner', 0.62, 1.12)
  nodes$label_x <- lr*cos(theta); nodes$label_y <- lr*sin(theta)
  nodes$hjust <- ifelse(cos(theta) > 0.15, 0, ifelse(cos(theta) < -0.15, 1, 0.5))
  t <- TOM[nodes$gene_name, nodes$gene_name, drop = FALSE]
  ij <- which(upper.tri(t) & t > 0, arr.ind = TRUE)
  links <- data.frame(module = m, from = nodes$gene_name[ij[, 1]], to = nodes$gene_name[ij[, 2]], TOM_weight = t[ij],
    x = nodes$x[ij[, 1]], y = nodes$y[ij[, 1]], xend = nodes$x[ij[, 2]], yend = nodes$y[ij[, 2]])
  links <- links[order(links$TOM_weight), ]; stopifnot(nrow(links) > 0)
  rings <- data.frame(ring = rep(c('Inner','Outer'), each = 201),
    x = rep(seq(0, 2*pi, length.out = 201), 2), r = rep(c(0.48, 1), each = 201))
  rings$y <- sin(rings$x)*rings$r; rings$x <- cos(rings$x)*rings$r
  p <- ggplot() + geom_path(data = rings, aes(x, y, group = ring), colour = 'grey86', linetype = 'dotted', linewidth = 0.3) +
    geom_segment(data = links, aes(x, y, xend = xend, yend = yend, alpha = TOM_weight, linewidth = TOM_weight), colour = m, show.legend = FALSE) +
    scale_alpha_continuous(range = c(0.035, 0.57)) + scale_linewidth_continuous(range = c(0.10, 0.75)) +
    geom_point(data = nodes, aes(x, y, size = ring), shape = 21, fill = m, colour = 'grey20', stroke = 0.4, show.legend = FALSE) +
    scale_size_manual(values = c(Inner = 4.4, Outer = 3.4)) +
    geom_text(data = nodes, aes(label_x, label_y, label = gene_name, hjust = hjust), size = 3.2) +
    coord_equal(xlim = c(-1.65, 1.65), ylim = c(-1.24, 1.24), clip = 'off') + theme_void(base_size = 13) +
    labs(title = paste0(m, ' module network'), subtitle = 'Inner: top 10 genes by kME  |  Outer: next 15 genes by kME',
         caption = 'Line opacity and width indicate signed TOM similarity.') +
    theme(plot.title = element_text(face = 'bold', hjust = 0.5), plot.subtitle = element_text(hjust = 0.5),
          plot.caption = element_text(hjust = 0.5, colour = 'grey35'), plot.margin = margin(15, 12, 15, 12))
  fp <- file.path(nd, paste0(m, '.pdf')); ip <- file.path(nd, paste0(m, '.png'))
  ggsave(fp, p, width = 8, height = 7, bg = 'white')
  ggsave(ip, p, width = 8, height = 7, dpi = 180, bg = 'white')
  stopifnot(all(file.info(c(fp, ip))$size > 0))
  manifest[[m]] <- data.frame(module = m, inner_genes = 10, outer_genes = 15, edges = nrow(links), pdf = basename(fp), png = basename(ip))
  node_tab[[m]] <- nodes; edge_tab[[m]] <- links[, 1:4]
  message('Finished module network: ', m, ' (PDF and PNG)')
}
manifest <- do.call(rbind, manifest)
write_csv(manifest, file.path(nd, 'module_network_manifest.csv'))
write_csv(do.call(rbind, node_tab), file.path(nd, 'module_network_nodes.csv'))
write_csv(do.call(rbind, edge_tab), file.path(nd, 'module_network_edges.csv'))
html <- c('<!doctype html><html lang="en"><meta charset="utf-8"><title>MHb module networks</title>',
  '<style>body{font:16px system-ui;margin:2em}main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,340px),1fr));gap:16px}figure{margin:0;border:1px solid #eee;padding:10px}img{width:100%}</style>',
  '<h1>MHb-Neuron module networks</h1><p>10 inner and 15 outer genes per module, ranked by kME.</p><main>',
  sprintf('<figure><figcaption><b>%s module</b> &middot; <a href="%s">PDF</a> &middot; <a href="%s">PNG</a></figcaption><img src="%s" alt="%s module network"></figure>', manifest$module, manifest$pdf, manifest$png, manifest$png, manifest$module), '</main></html>')
writeLines(html, file.path(nd, 'module_network_gallery.html'))
rm(TOM); invisible(gc())
message('All module networks complete; starting enrichment')
dbs <- c('GO_Biological_Process_2021', 'GO_Cellular_Component_2021', 'GO_Molecular_Function_2021', 'WikiPathways_2019_Mouse', 'KEGG_2019_Mouse')
input <- do.call(rbind, lapply(ranked, head, n = 100))
canon <- function(z) toupper(trimws(z))
input$library_symbol <- canon(input$gene_name)
write_csv(input, file.path(ed, 'enrichment_input_genes.csv'))
# Condition on a gene being in the WGCNA network and annotated by the library.
network_genes <- unique(canon(mods$gene_name))
tabs <- list(); cov <- list()
for (db in dbs) {
  message('Enriching against ', db)
  lines <- readLines(file.path(ed, 'libraries', paste0(db, '.gmt')), warn = FALSE)
  ls <- strsplit(lines[nzchar(trimws(lines))], '\t', fixed = TRUE)
  stopifnot(length(ls) > 0, all(lengths(ls) >= 3L))
  terms <- vapply(ls, `[[`, '', 1L)
  sets0 <- lapply(ls, function(z) unique(canon(z[-c(1L, 2L)])))
  bg <- intersect(network_genes, unique(unlist(sets0, use.names = FALSE)))
  sets <- lapply(sets0, intersect, y = bg)
  keep <- lengths(sets) > 0L
  terms <- terms[keep]; sets <- sets[keep]; K <- lengths(sets); N <- length(bg)
  stopifnot(N > 0L, length(terms) > 0L)
  for (m in assigned) {
    q <- unique(input$library_symbol[input$module == m]); hits <- lapply(sets, intersect, y = intersect(q, bg)); n <- length(intersect(q, bg)); k <- lengths(hits)
    p <- phyper(k - 1L, K, N - K, n, lower.tail = FALSE)
    fdr <- p.adjust(p, method = 'BH')
    el <- data.frame(Term = terms, Overlap = paste0(k, '/', K), P.value = p, Adjusted.P.value = fdr,
      Fold.Enrichment = if (n > 0) (k / n) / (K / N) else NA_real_, Genes = vapply(hits, paste, collapse = ';', FUN.VALUE = ''),
      db = db, module = m, overlap_count = k, term_genes_in_background = K, query_genes_in_background = n, background_genes = N)
    # Retain zero-overlap terms as tested rows for transparent reproducibility.
    tabs[[paste(m, db)]] <- el[order(el$Adjusted.P.value, el$P.value, -el$overlap_count, el$Term), ]
    cov[[paste(m, db)]] <- data.frame(module = m, db = db, input_genes = sum(input$module == m), unique_input_symbols = length(q),
      matched_input_genes = n, background_genes = N, tested_terms = length(terms), overlapping_terms = sum(k > 0), FDR_below_0.05 = sum(fdr < 0.05))
  }
}
tab <- do.call(rbind, tabs); rownames(tab) <- NULL
coverage <- do.call(rbind, cov)
stopifnot(all(coverage$matched_input_genes > 0), all(is.finite(tab$Adjusted.P.value)), length(tabs) == length(assigned)*length(dbs))
write_csv(tab, file.path(ed, 'functional_enrichment.csv'))
write_csv(coverage, file.path(ed, 'enrichment_coverage.csv'))
plot_terms <- list()
for (m in assigned) {
  pd <- file.path(ed, paste0(m, '_enrichment.pdf'))
  pdf(pd, width = 11, height = 6.5, onefile = TRUE)
  for (db in dbs) {
    el <- tabs[[paste(m, db)]]
    el <- head(el[el$overlap_count > 0, ], 10)
    if (nrow(el)) {
      el$plot_rank <- seq_len(nrow(el)); plot_terms[[paste(m, db)]] <- el
      el$term_id <- factor(el$plot_rank, levels = rev(el$plot_rank))
      labels <- setNames(vapply(el$Term, function(s) paste(strwrap(s, 57), collapse = '\n'), ''), el$plot_rank)
      p <- ggplot(el, aes(-log10(pmax(Adjusted.P.value, .Machine$double.xmin)), term_id)) +
        geom_col(aes(alpha = Adjusted.P.value < 0.05), fill = m, colour = 'grey25', linewidth = 0.18) +
        geom_vline(xintercept = -log10(0.05), linetype = 'dashed', colour = 'grey40') +
        scale_alpha_manual(values = c('TRUE' = 0.95, 'FALSE' = 0.35), guide = 'none') +
        scale_y_discrete(labels = labels) + labs(x = '-log10(BH-adjusted p-value)', y = NULL)
    } else {
      p <- ggplot() + annotate('text', x = 0, y = 0, label = 'No overlapping terms') + theme_void()
    }
    p <- p + labs(title = paste(m, 'module:', db),
      subtitle = sprintf('Top %d overlapping terms by adjusted p-value; dashed line marks FDR 0.05', nrow(el))) +
      theme_bw(base_size = 12) + theme(plot.title = element_text(face = 'bold'), panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 9))
    print(p)
    ggsave(file.path(ed, paste0(m, '_', db, '.png')), p, width = 11, height = 6.5, dpi = 150, bg = 'white')
  }
  invisible(dev.off())
  stopifnot(file.info(pd)$size > 0)
}
write_csv(do.call(rbind, plot_terms), file.path(ed, 'enrichment_plot_terms.csv'))
urls <- paste0('https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=', dbs)
write_csv(data.frame(db = dbs, source = urls, md5 = unname(tools::md5sum(file.path(ed, 'libraries', paste0(dbs, '.gmt'))))), file.path(ed, 'library_sources.csv'))
x <- hdWGCNA:::SetEnrichrTable(x, tab, wgcna_name = name)
x@misc[[name]]$functional_enrichment <- list(dbs = dbs, sources = urls, method = 'Local one-sided hypergeometric overrepresentation with Enrichr GMT libraries; BH per module and library',
  background = 'Network genes intersected with each library; case-insensitive gene symbol matching', input_genes = input, coverage = coverage)
x@misc[[name]]$per_module_networks <- list(manifest = manifest, nodes = node_tab, edges = edge_tab)
summary <- c(sprintf('Completed modules (%d): %s', length(assigned), paste(assigned, collapse = ', ')), 'Grey excluded.',
  sprintf('Network panels: %d PDFs and %d PNGs (10 inner and 15 outer genes per module).', nrow(manifest), nrow(manifest)),
  sprintf('Enrichment: %d module-library comparisons, %d tested term rows, %d rows with BH FDR < 0.05.', nrow(coverage), nrow(tab), sum(tab$Adjusted.P.value < .05)),
  'One-sided hypergeometric overrepresentation using the exact Enrichr GMT libraries. The background for each library was the intersection of network genes and library genes (case-insensitive symbol matching); BH correction per module and library across all testable terms.',
  'Up to 100 genes per module ranked by own-module kME. Plots show up to 10 overlapping terms ranked by BH-adjusted p-value (including nonsignificant terms if needed).',
  sprintf('Enrichment figures: %d module PDFs with five database pages each, plus %d individual PNGs.', length(assigned), nrow(coverage)),
  'Final Seurat object contains the enrichment table, coverage, input genes and module network plot data. Stopped after the requested outputs.')
writeLines(summary, file.path(out, 'final_analysis_summary.txt'))
writeLines(capture.output(sessionInfo()), file.path(ed, 'session_info.txt'))
message('Saving final Seurat object')
saveRDS(x, file.path(out, 'MHb_Neuron_final_seurat.rds'), compress = 'gzip')
cat(summary, sep = '\n')
