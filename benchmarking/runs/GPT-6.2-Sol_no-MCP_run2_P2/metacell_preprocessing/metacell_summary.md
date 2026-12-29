# MHb neuron metacell preprocessing

- Input: 7498 MHb-Neuron cells; 10321 RNA genes selected (positive counts in at least 375 cells, i.e. at least 5%).
- Metacells: 1500 across 33 of 54 observed groups (median 31 per producing group; range 2–100).
- Groups below the 25-cell minimum: 16. Eligible groups with no metacells returned: 5. Groups reaching the 100-metacell target: 7.
- All metacells contain 25 member cells; largest verified within-group overlap: 15 cells.
- hdWGCNA constructed metacells independently by Sample (sample ID), Group (condition), cell_type, and annotation, using all 50 Harmony dimensions and averaged RNA counts, with annotation as the identity. Target 100 is an upper bound, not a guarantee under the overlap constraint.
- Normalization: Seurat LogNormalize, scale factor 10,000, using the full RNA assay. The selected gene list is stored separately and registered in the checkpoint for later use.
- UMAP preview: centroids of member cells on the existing neuron UMAP, not a newly fitted metacell UMAP.
- No network construction or downstream analysis was performed.

Software: Seurat 5.6.0; hdWGCNA 0.4.12. Random seed: 2026.
