# MHb neuron module analysis

- 7498 individual MHb-Neuron cells, 11 samples, and 9 assigned modules. Network assignments were not changed.
- For each module, scaled normalized single-cell RNA expression was reduced by PCA. Harmony used `Sample` to adjust the module PC embeddings; the aligned first component was retained as the adjusted eigengene. Both adjusted and unadjusted eigengenes are exported.
- kME is Pearson correlation between each gene’s normalized single-cell expression and each Sample-adjusted eigengene. The top hubs and UCell signatures use the kME for the gene’s assigned module. Intramodular TOM degree sums all off-diagonal weights within each original assignment.
- Grey is unassigned and is excluded from hub lists, UCell signatures, activity panels, correlogram and gene network plots.
- UCell was calculated per cell from RNA count ranks (default maxRank 1500), with exactly 25 genes per module.
- Module activity and UCell maps use the original `neuron_umap`. The module correlogram is descriptive; no cell-level significance tests are reported.
- Hub network: 3 top hubs plus 5 non-hub genes selected without replacement per module; 1917/2556 connections plotted.
- Gene-network UMAP: all 5626 assigned genes embedded using TOM similarity to the top 10 hubs per module; 5 hubs per module labeled; 25112/502245 eligible unique hub-connected edges plotted.
- Original random seed: 2026 for this stage. The checkpoint references the TOM in `../network_construction/TOM/`; rebase that path if moving the outputs.
- Stopped after module calculations and requested visualizations.
