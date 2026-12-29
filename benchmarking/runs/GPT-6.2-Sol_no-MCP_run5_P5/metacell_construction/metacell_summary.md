# MHb-Neuron metacell construction

- Single cells: 7498
- Genes selected: 10321 (nonzero RNA counts in ≥375 cells [≥5%] across all MHb-Neuron cells, before excluding small groups).
- Four-field groups: 54 observed; 16 below the 25-cell minimum; 38 constructed.
- Metacells: 1505 total; 7 groups reached 100; 5 eligible groups yielded a single metacell.
- Maximum observed within-group pairwise overlap: 15.
- Grouping: `Sample` (sample), `Group` (condition), `cell_type`, `annotation`; metacell identities: `annotation`.
- Aggregation: average RNA counts for each seed cell and its 24 nearest neighbors in all 50 Harmony dimensions. No metacell crosses group boundaries. A valid singleton neighborhood is retained if hdWGCNA cannot form a pair.
- Normalization: Seurat LogNormalize (scale factor 10,000). The ≥5% genes were registered in the hdWGCNA setup, while the full RNA matrix was retained for aggregation and normalization.
- Preview: UMAP from 30 PCs of normalized metacell expression for selected genes with nonzero variance. The three plots use the same embedding.
- `metacell_counts.tsv` includes all observed groups and shows zero for groups below the minimum; `NA` overlap indicates fewer than two metacells.
- `MHb_Neuron_metacell_prepared.rds` stores the parent Seurat object with the normalized metacell object embedded. Retrieve it with `hdWGCNA::GetMetacellObject(obj)`.
- Stopped after normalization, preview plots, and counts. No soft-threshold testing, network construction, or module detection was run.
