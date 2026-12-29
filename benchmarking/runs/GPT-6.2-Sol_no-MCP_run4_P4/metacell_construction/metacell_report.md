# MHb-Neuron metacell construction

- Input neurons: 7498; RNA features: 32285.
- Selected 10321 genes detected in at least 5% of input neurons (at least 375 cells).
- Built 1504 metacells across 38 of 54 observed Sample × Group × cell_type × annotation combinations.
- 16 combinations were excluded for fewer than 25 input cells; 7 reached the target of 100 metacells; 5 eligible combinations retained a single valid neighborhood.
- Used all 50 Harmony dimensions; each metacell is a seed and its 24 nearest neighbors. The maximum observed shared cells within any group was 15.
- Metacell identities are `annotation`; sample IDs are `Sample`; experimental conditions are `Group`.
- Averaged raw RNA counts across member cells, then applied Seurat LogNormalize (scale factor 10,000) on the full RNA assay; the selected gene list is stored separately and registered in the hdWGCNA checkpoint.
- Preview coordinates are centroids of members in the existing `neuron_umap`, not a newly fitted embedding.
- Random seed: 208081. No network analysis was run.

`metacell_counts.csv` contains every observed combination, including excluded groups. `normalized_metacells.rds` is the standalone metacell object, and `mhb_metacell_checkpoint.rds` is the parent Seurat object with the hdWGCNA setup and normalized metacells.
