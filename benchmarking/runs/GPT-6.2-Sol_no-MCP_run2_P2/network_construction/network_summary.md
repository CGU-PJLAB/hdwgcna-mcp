# MHb neuron signed co-expression network

- Input: 1500 normalized RNA metacells, pooled across all annotations, samples, and conditions; 10321 genes passed WGCNA checks (0 dropped).
- Automatic power at R² ≥ 0.8: 5 (lowest tested passing power above 3, matching the hdWGCNA default). Lowest passing power without that guard: 5.
- Power used: 7 (scale-free fit R² = 0.8312).
- Network: Pearson, signed adjacency and signed TOM, one block, minimum module size 50, merge cut height 0.2.
- Modules: 9 non-grey modules; 4695 unassigned genes (grey).
- Stopped after network construction and dendrogram export; no downstream module analysis was run.
- TOM file: `TOM/MHb_neurons_TOM.rda`. The network stores the TOM path as seen in the analysis workspace; update it if moving the files.
