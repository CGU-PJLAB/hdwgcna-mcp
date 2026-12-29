# Per-module networks and functional enrichment

- Completed 9 modules, excluding unassigned grey: green, turquoise, yellow, blue, red, brown, black, magenta, pink.
- Each network shows the 25 highest-kME genes: ranks 1–10 on the inner ring and ranks 11–25 on the outer ring. All positive undirected TOM links between plotted genes are shown, weighted by TOM.
- Ran 45 Enrichr module–database tests; submitted up to 100 genes per module by within-module kME, using the standard Enrichr service background. Returned 9462 terms in total; 357 had adjusted p < 0.05 in their module–database result.
- Libraries: GO_Biological_Process_2021, GO_Cellular_Component_2021, GO_Molecular_Function_2021, WikiPathways_2019_Mouse, KEGG_2019_Mouse
- Plotted the top 10 results per module and database by adjusted p-value (or all available if fewer than 10), including nonsignificant results clearly distinguished from those with adjusted p < 0.05.
- Files: `module_networks/`, `enrichment/enrichment_results.csv`, `enrichment/enrichment_summary.csv`, `enrichment/enrichment_plots.pdf`, `enrichment/plots/`, and `mhb_final_analysis.rds`.
- The object retains previous module analysis and stores the Enrichr results under the active hdWGCNA experiment. No further analysis was run.
