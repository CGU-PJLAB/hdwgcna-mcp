suppressPackageStartupMessages({
  library(Seurat)
  library(hdWGCNA)
  library(igraph)
  library(dplyr)
})

set.seed(12345)

out_dir <- "/output/network"
rds_in <- file.path(out_dir, "seurat_wgcna_network.rds")
tom_file <- file.path(out_dir, "TOM", "MHb_Neuron_power7_TOM.rda")
net_plots_dir <- file.path(out_dir, "ModuleNetworks_10_15")
dir.create(net_plots_dir, showWarnings = FALSE, recursive = TRUE)

cat("Loading Seurat object...\n")
seurat_obj <- readRDS(rds_in)
wgcna_name <- "MHb_Neuron"
seurat_obj <- SetActiveWGCNA(seurat_obj, wgcna_name)

# Ensure TOMFiles points to valid file
net_data <- GetNetworkData(seurat_obj, wgcna_name = wgcna_name)
net_data$TOMFiles <- tom_file
seurat_obj <- SetNetworkData(seurat_obj, net_data, wgcna_name = wgcna_name)

modules_df <- GetModules(seurat_obj, wgcna_name = wgcna_name)
mods <- levels(modules_df$module)
mods <- mods[mods != "grey"]
cat("Detected modules (excluding grey):", paste(mods, collapse = ", "), "\n")

# Load TOM once to verify and to render PNGs identically to ModuleNetworkPlot
TOM <- GetTOM(seurat_obj, wgcna_name = wgcna_name)

# Helper to render PNG identically to hdWGCNA::ModuleNetworkPlot logic (10 inner, 15 outer, n_conns = 500)
render_module_png <- function(seurat_obj, cur_mod, TOM, out_png, n_inner = 10, n_outer = 15, n_conns = 500,
                              plot_size = c(6, 6), edge.alpha = 0.25, edge.width = 1,
                              vertex.label.cex = 1, vertex.size = 6, wgcna_name = NULL) {
  modules <- GetModules(seurat_obj, wgcna_name)
  n_hubs <- n_inner + n_outer
  hub_df <- GetHubGenes(seurat_obj, n_hubs = n_hubs, wgcna_name = wgcna_name)

  cur_color <- modules %>% subset(module == cur_mod) %>% .$color %>% unique
  cur_genes <- subset(hub_df, module == cur_mod) %>% .$gene_name
  n_genes <- length(cur_genes)

  matchind <- match(cur_genes, colnames(TOM))
  reducedTOM <- TOM[matchind, matchind]
  orderind <- order(reducedTOM, decreasing = TRUE)

  if (n_conns > ncol(reducedTOM)^2) {
    cur_n_conns <- ncol(reducedTOM)^2
  } else {
    cur_n_conns <- n_conns
  }

  if (cur_n_conns < length(orderind)) {
    connections2drop <- orderind[(cur_n_conns + 1):length(orderind)]
    reducedTOM[connections2drop] <- 0
  }

  scale01_local <- function(x) {
    rng <- range(x, na.rm = TRUE)
    if (rng[2] == rng[1]) return(x * 0)
    (x - rng[1]) / (rng[2] - rng[1])
  }
  reducedTOM <- scale01_local(reducedTOM)

  edge_df <- reducedTOM %>% reshape2::melt()
  edge_df$color_alpha <- scales::alpha(cur_color, alpha = edge_df$value)

  gA <- igraph::graph.adjacency(as.matrix(reducedTOM[1:n_inner, 1:n_inner]), mode = "undirected", weighted = TRUE, diag = FALSE)
  gB <- igraph::graph.adjacency(as.matrix(reducedTOM[(n_inner + 1):n_genes, (n_inner + 1):n_genes]), mode = "undirected", weighted = TRUE, diag = FALSE)
  layoutCircle <- rbind(igraph::layout.circle(gA) / 2, igraph::layout.circle(gB))

  g1 <- igraph::graph_from_data_frame(edge_df, directed = FALSE)

  png(out_png, width = plot_size[1], height = plot_size[2], units = "in", res = 300)
  plot(g1,
    edge.color = adjustcolor(igraph::E(g1)$color_alpha, alpha.f = edge.alpha),
    edge.curved = 0,
    edge.width = edge.width,
    vertex.color = cur_color,
    vertex.label = as.character(cur_genes),
    vertex.label.dist = 1.1,
    vertex.label.degree = -pi / 4,
    vertex.label.color = "black",
    vertex.label.family = "Helvetica",
    vertex.label.font = 3,
    vertex.label.cex = vertex.label.cex,
    vertex.frame.color = "black",
    layout = jitter(layoutCircle),
    vertex.size = vertex.size,
    main = paste(cur_mod)
  )
  dev.off()
}

# Sequential loop: finish each module's PDF and PNG before starting the next
summary_list <- list()
for (cur_mod in mods) {
  cat(sprintf("\n--- Processing module: %s ---\n", cur_mod))
  set.seed(12345)
  ModuleNetworkPlot(
    seurat_obj,
    n_inner = 10,
    n_outer = 15,
    n_conns = 500,
    mods = cur_mod,
    outdir = net_plots_dir,
    wgcna_name = wgcna_name
  )
  pdf_path <- file.path(net_plots_dir, paste0(cur_mod, ".pdf"))
  png_path <- file.path(net_plots_dir, paste0(cur_mod, ".png"))

  set.seed(12345)
  render_module_png(
    seurat_obj,
    cur_mod = cur_mod,
    TOM = TOM,
    out_png = png_path,
    n_inner = 10,
    n_outer = 15,
    n_conns = 500,
    wgcna_name = wgcna_name
  )

  if (!file.exists(pdf_path) || !file.exists(png_path)) {
    stop("Failed to create PDF/PNG for module: ", cur_mod)
  }

  hub25 <- GetHubGenes(seurat_obj, n_hubs = 25, mods = cur_mod, wgcna_name = wgcna_name)
  n_mod_genes <- sum(modules_df$module == cur_mod)
  summary_list[[cur_mod]] <- data.frame(
    module = cur_mod,
    n_genes_in_module = n_mod_genes,
    inner_10_genes = paste(hub25$gene_name[1:10], collapse = ", "),
    outer_15_genes = paste(hub25$gene_name[11:25], collapse = ", "),
    pdf_path = pdf_path,
    png_path = png_path,
    stringsAsFactors = FALSE
  )
  cat(sprintf("Finished module %s -> PDF: %s (%d bytes), PNG: %s (%d bytes)\n",
              cur_mod, pdf_path, file.info(pdf_path)$size, png_path, file.info(png_path)$size))
}

summary_df <- do.call(rbind, summary_list)
write.csv(summary_df, file = file.path(net_plots_dir, "module_network_plots_summary.csv"), row.names = FALSE)
cat("\nAll per-module 10-inner/15-outer network plots completed.\n")
