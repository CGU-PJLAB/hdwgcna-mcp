# Output files

All paths are relative to the output folder selected for the analysis.

| App page | Files |
| --- | --- |
| 1. Start & inspect data | `dataset_inspection/explore_dataset.R`, `dataset_inspection/dataset_exploration.json` |
| 2. Prepare data | `state/02_prepare_data.rds`, `plots/metacell_distribution.png`, `plots/metacell_counts.png`, `tables/metacell_counts.csv` |
| 3. Select network | `state/03_network.rds`, `plots/soft_power.png`, `plots/dendrogram.png`, `tables/soft_power_table.csv`, `TOM/network_TOM.rda` |
| 4. Modules overview | `state/04_module_analysis.rds`, `tables/modules.csv`, `tables/hub_genes.csv`, and in `plots/`: `kme_distributions.png`, `module_eigengene_umap.png`, `module_correlogram.png`, `module_scores_umap.png`, `hub_gene_network.png`, `gene_network_umap.png` |
| 5. Explore module | `plots/module_networks/`, `tables/enrichment.csv`, `enrichr_plots/`, `analyzed_hdwgcna_seurat.rds` |
| 6. Review & finish | No new files |

## Records of each step

| Path | Content |
| --- | --- |
| `scripts/<step>.R` | R script that was run, with its parameters |
| `results/<step>_result.json` | Result summary, output paths, and R and package versions |
| `results/<step>.log` | R output |
| `app_jobs/` | Requests, status, and logs of background jobs |
| `history/` | Script, log, and results of earlier runs of a repeated step |

`generate_hdwgcna_report` can also create `hdwgcna_report.html` from the saved results.
