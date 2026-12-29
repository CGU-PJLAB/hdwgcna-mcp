# MHb-Neuron module analysis

- Analyzed 7,498 MHb-Neuron cells across 11 samples using the previously constructed network. Original module assignments were retained.
- Eigengenes are first principal components of scaled single-cell RNA expression, with Harmony applied by `Sample`. kME is Pearson correlation with the adjusted eigengenes. TOM degree is the sum of within-module signed TOM weights, excluding self-connections.
- Ranked hubs by descending signed kME in their assigned modules. Grey denotes unassigned genes and is excluded from hub ranking, score calculation, and plots.
- UCell used the top 25 genes by kME per module, single-cell RNA counts, and maxRank 1,500. Scores are stored in both the hdWGCNA analysis and Seurat metadata.
- Hub-gene network: 80 nodes, 2370 of 3160 eligible undirected edges displayed (75%); 3 hubs plus 5 other genes per module.
- Gene-network UMAP: 5619 assigned genes embedded using TOM similarity to 10 hubs per module; 27842 of 556850 eligible gene-to-hub edges displayed (5%, rounded); 5 hub labels per module.
- Edge samples were drawn without replacement with a fixed seed; self-loops and duplicate edges were excluded.
- Stopped after module calculations, exports, and visualizations. No trait association, enrichment, or other downstream analysis was run.
