# Individual module networks and functional enrichment

- Completed 10 module networks sequentially, writing both file formats before proceeding to the next module. Every plot has 10 inner hubs (ranks 1–10), 15 outer genes (ranks 11–25), and unique within-module signed TOM edges. Grey was excluded.
- Tested 50 module–library combinations using the five exact Enrichr library versions (archived GMT files in `enrichment/libraries`).
- Used 58–100 highest-kME genes per module and 10,321 network gene symbols as the background. Enrichr libraries were tested locally using a one-sided hypergeometric test, with BH correction within each module and database over every testable term.
- Plots show up to 10 overlapping terms per module and library (all available if fewer than 10), ordered by adjusted p-value, then raw p-value. Non-significant terms are shown in grey.
- Saved 80,570 term-test rows, including zero-overlap terms; 120 rows had BH FDR < 0.05.
- Final checkpoint: `MHb_Neuron_final.rds`, with the enrichment results and analysis provenance embedded. It uses the existing TOM file in `network_construction/TOM`.
- Stopped after plotting and enrichment.
