# Per-module networks and functional enrichment

- Modules completed sequentially: brown, turquoise, yellow, black, blue, green, red, pink, magenta. Grey was not analyzed as a module.
- Network plots: 10 inner and 15 outer genes per module, ranked by assigned-module kME. Edges are unique positive signed-TOM weights between displayed genes. PDF and PNG pairs are in `module_networks/`.
- Functional enrichment: 5 Enrichr libraries and all 9 modules. Module PDFs hold one page per database, and each module/database has a separate PNG.
- Complete and top-term tables, plots, input genes, background, exact libraries and their provenance are in `functional_enrichment/`.
- The final Seurat object is `MHb_neurons_final.rds` and retains results from prior stages.

Over-representation: one-sided hypergeometric test; BH correction within each module × library across all library terms with at least one background gene.
Background: all ranked-network genes passing network QC, including unassigned grey genes. Case-folded names were deduplicated; no orthology inference was performed.
Input: up to 100 unique top-kME genes per assigned module. All query genes enter the test denominator, including those not annotated by the library.
Full results include zero overlaps. Plots show the top 10 terms with nonzero overlap (or all available if fewer) by adjusted P, then raw P, overlap count, and term name. Terms above FDR 0.05 are shown for context and distinguished visually.
These are local tests on versioned Enrichr gene sets, not Enrichr API scores.
