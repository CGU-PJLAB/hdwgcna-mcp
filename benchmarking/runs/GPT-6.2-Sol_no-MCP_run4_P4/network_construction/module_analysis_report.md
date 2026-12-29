# MHb-Neuron module analysis

- 7498 single MHb-Neuron cells from 11 samples; normalized RNA. Existing module assignments were retained.
- 9 assigned modules; unassigned grey genes are not treated as a biological module for summaries, signatures, or graphs.
- Eigengenes use module PC1, oriented toward mean module expression, with Harmony adjustment by `Sample` on each module’s 30-dimensional PCA. Both raw and adjusted values were exported.
- kME is Pearson correlation of each gene’s log-normalized RNA with the Sample-adjusted eigengene. TOM degree is the sum of within-module TOM weights excluding self-links. The top 10 hubs and top 25 UCell signature genes are ranked by kME to their own module.
- Hub network: 3 hubs and 5 distinct additional genes per module; 1917 of 2556 positive undirected TOM links shown (75%).
- Gene-network UMAP: 5904 assigned genes embedded using TOM similarity to 10 hubs per module; 5 labels per module; 26363 of 527265 positive undirected gene-to-hub TOM links shown (5%).
- Cell-level activity and UCell scores use the existing `neuron_umap`. The gene-network UMAP is a separate embedding.
- Completed the requested calculations and visualizations; no additional analysis was run.
