# MHb-Neuron co-expression network

- Used 1504 normalized RNA metacells pooled across the retained samples, conditions, and annotations; 10321 of 10321 selected genes passed expression QC.
- Tested signed Pearson soft powers 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30.
- At R² ≥ 0.80, the hdWGCNA automatic recommendation was 5 (lowest tested power above 3 that met the threshold). The WGCNA picker returned 5.
- Built the network at the requested power 7 (scale-free fit R² = 0.8191).
- Signed adjacency, Pearson correlation, signed TOM, minimum module size 50, module merge cut height 0.20.
- Found 9 modules containing 5904 genes; 4417 genes were unassigned (grey).
- Stopped after network construction; no downstream module eigengene, trait association, or hub-gene analysis was run.

The TOM is stored separately in `TOM/`; `tom_gene_order.csv` gives its row/column order. `network_model.rds` is the standalone network model; `mhb_network_checkpoint.rds` contains the parent Seurat object and hdWGCNA network state.
