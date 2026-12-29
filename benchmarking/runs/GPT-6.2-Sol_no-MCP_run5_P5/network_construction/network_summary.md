# MHb-Neuron network construction

- Input: 1,505 existing metacells × 10,321 genes from the normalized RNA `data` layer, pooled over all annotations, samples, and conditions. 0 of the 10,321 previously selected genes were excluded by `WGCNA::goodGenes`.
- Tested powers: 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, using Pearson correlation and a signed network.
- Automatic recommendation at R² ≥ 0.80: 5 (lowest tested power that qualified; R² = 0.8407).
- Network power: **7**, as specified (R² = 0.8312 at this power).
- Network: signed adjacency, signed TOM, Pearson correlation, minimum module size 50, merge cut height 0.2, one block.
- Result: 10 assigned modules (5,619 assigned genes); 4,702 grey (unassigned) genes.
- Network files: full Seurat checkpoint, stand-alone network RDS, TOM with its gene index in `gene_module_assignments.tsv`, module sizes, and the dendrogram (PDF, PNG, RDS).
- Stopped after network construction and dendrogram. No downstream module or trait analysis was run.
