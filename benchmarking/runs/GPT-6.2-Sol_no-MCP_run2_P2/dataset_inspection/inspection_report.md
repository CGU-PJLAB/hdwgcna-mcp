# Seurat dataset inspection

Source: `/Users/USER/MCP_apps/goose_rerun_lane2/nomcp/singlecell-test/data/GSE208081_MHb_neuronmap.rds`

- Cells: **7,498**
- Genes/features in the default assay (`RNA`): **32,285**

## Assays

- `RNA`: 32,285 features × 7,498 cells

## Dimensional reductions

- `harmony`: 7,498 cells × 50 dimensions
- `umap`: 7,498 cells × 2 dimensions
- `pca`: 7,498 cells × 30 dimensions
- `neuron_umap`: 7,498 cells × 2 dimensions

## Metadata columns (14)

- `Sample`
- `Assignment`
- `Group`
- `n_genes_by_counts`
- `total_counts`
- `total_counts_mt`
- `pct_counts_mt`
- `cell_type`
- `annotation`
- `UMAP_1`
- `UMAP_2`
- `cell_identity`
- `neuron_UMAP_1`
- `neuron_UMAP_2`

## Metadata preview: first five cells

Rows are in dataset order. Cell IDs are in the first column.

```text
                         Sample Assignment  Group n_genes_by_counts total_counts total_counts_mt pct_counts_mt  cell_type annotation     UMAP_1   UMAP_2 cell_identity neuron_UMAP_1 neuron_UMAP_2
GAGTTACGTGCGACAA-1-0-0 Sample-1     Group1 Nurr2c              5669        21835               0     0.0000000 MHb-Neuron      MHb-5  6.9295206 14.67469         MHb-5      5.003729      2.430818
CTGCATCAGTAGGTTA-1-0-0 Sample-1     Group1 Nurr2c              6457        22039             236     1.0708290 MHb-Neuron      MHb-3 -0.6605690 16.57760         MHb-3     -6.762615     -5.146592
TTAATCCTCATGGCCG-1-0-0 Sample-1     Group1 Nurr2c              4842        21381               0     0.0000000 MHb-Neuron      MHb-1  8.8699170 14.93595         MHb-1      4.580557     -2.049367
AACGAAATCTGCGGCA-1-0-0 Sample-1     Group1 Nurr2c              6326        21586             121     0.5605485 MHb-Neuron      MHb-3 -0.2855048 16.42230         MHb-3     -5.195445     -4.133617
TAACACGCAAAGCTCT-1-0-0 Sample-1     Group1 Nurr2c              6479        21032             111     0.5277672 MHb-Neuron      MHb-3 -0.2973366 17.20145         MHb-3     -6.725384     -4.137002
```

## Distinct metadata values

Up to 20 values per column, in order of first appearance. `NA` denotes a missing value; the TSV has an explicit `is_missing` field. Distinct counts include missing values when present.

- `Sample` (11): `Sample-1`, `Sample-2`, `Sample-3`, `Sample-4`, `Sample-5`, `Sample-8`, `Sample-9`, `Sample-11`, `Sample-13`, `Sample-14`, `Sample-16`
- `Assignment` (2): `Group1`, `Group2`
- `Group` (2): `Nurr2c`, `GFP`
- `n_genes_by_counts` (3,259): `5669`, `6457`, `4842`, `6326`, `6479`, `6366`, `5209`, `5025`, `6262`, `6075`, `4642`, `4765`, `4651`, `4760`, `5249`, `5079`, `5760`, `4876`, `5851`, `4726`
- `total_counts` (5,629): `21835`, `22039`, `21381`, `21586`, `21032`, `20112`, `19654`, `19840`, `19779`, `19563`, `19324`, `19038`, `19061`, `18890`, `18323`, `18278`, `18139`, `17359`, `17607`, `16478`
- `total_counts_mt` (230): `0`, `236`, `121`, `111`, `59`, `172`, `139`, `306`, `11`, `86`, `75`, `154`, `64`, `115`, `148`, `133`, `77`, `246`, `98`, `38`
- `pct_counts_mt` (2,094): `0`, `1.070829`, `0.5605485`, `0.52776724`, `0.2933572`, `0.8696091`, `0.710525`, `1.6869727`, `0.06247515`, `0.53562534`, `0.48936448`, `1.0627285`, `1.1855528`, `0.45881426`, `0.9026688`, `1.1748829`, `1.1797056`, `0.69507134`, `2.3361824`, `0.99230456`
- `cell_type` (1): `MHb-Neuron`
- `annotation` (5): `MHb-5`, `MHb-3`, `MHb-1`, `MHb-4`, `MHb-2`
- `UMAP_1` (7,497): `6.9295206`, `-0.66056895`, `8.869917`, `-0.28550485`, `-0.2973366`, `-0.6560364`, `5.3204145`, `4.067282`, `-0.24774928`, `-0.092031196`, `8.155631`, `8.0067625`, `8.36677`, `9.051283`, `8.485854`, `9.3633375`, `-0.71117145`, `5.827383`, `-0.09450345`, `6.9152308`
- `UMAP_2` (7,491): `14.674685`, `16.577597`, `14.9359455`, `16.4223`, `17.201452`, `16.344036`, `16.21638`, `17.262733`, `17.392504`, `16.26384`, `14.875833`, `15.271333`, `16.191849`, `16.45838`, `15.59222`, `16.250536`, `16.682472`, `14.37844`, `16.231497`, `14.161987`
- `cell_identity` (5): `MHb-5`, `MHb-3`, `MHb-1`, `MHb-4`, `MHb-2`
- `neuron_UMAP_1` (7,497): `5.00372910645127`, `-6.76261544082046`, `4.5805566325438`, `-5.19544505927444`, `-6.72538399550796`, `-6.18885159346939`, `2.52028751518845`, `4.24077201035141`, `-6.91762232634902`, `-6.1535422787416`, `5.43536114838242`, `5.99532675888657`, `7.13515544083237`, `6.61525225784897`, `6.94149947311997`, `6.8808267131102`, `-7.4287903294313`, `2.78067040588974`, `-5.98986840102554`, `3.94920611527085`
- `neuron_UMAP_2` (7,498): `2.43081841924374`, `-5.14659227869327`, `-2.04936661264713`, `-4.1336170627814`, `-4.13700212976749`, `-5.71483768961246`, `8.97969899633114`, `9.97154508092587`, `-4.28560747644717`, `-4.45588793299014`, `-0.71664156458194`, `-0.687163968298981`, `-1.88241924784`, `-1.88286389849002`, `-1.7774604751807`, `-2.80315460703189`, `-4.91937031290347`, `5.21116123655026`, `-5.01456179163272`, `-0.00340725920016549`

Inspection only; no hdWGCNA analysis was started.
