# Seurat dataset inspection

Input: `GSE208081_MHb_neuronmap.rds`

- **Total cells:** 7,498
- **Total genes/features (default assay, `RNA`):** 32,285
- **Distinct feature identifiers across all assays:** 32,285
- **Metadata columns:** 14

## Assays

| assay | default | features | cells |
| --- | --- | --- | --- |
| RNA | TRUE | 32285 | 7498 |

## Dimensional reductions

| reduction | cells | dimensions |
| --- | --- | --- |
| harmony | 7498 | 50 |
| umap | 7498 | 2 |
| pca | 7498 | 30 |
| neuron_umap | 7498 | 2 |

## Metadata columns

- `Sample` (factor)
- `Assignment` (factor)
- `Group` (factor)
- `n_genes_by_counts` (integer)
- `total_counts` (numeric)
- `total_counts_mt` (numeric)
- `pct_counts_mt` (numeric)
- `cell_type` (factor)
- `annotation` (factor)
- `UMAP_1` (numeric)
- `UMAP_2` (numeric)
- `cell_identity` (factor)
- `neuron_UMAP_1` (numeric)
- `neuron_UMAP_2` (numeric)

## Metadata preview: first five cells in Seurat object order

| cell_id | Sample | Assignment | Group | n_genes_by_counts | total_counts | total_counts_mt | pct_counts_mt | cell_type | annotation | UMAP_1 | UMAP_2 | cell_identity | neuron_UMAP_1 | neuron_UMAP_2 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GAGTTACGTGCGACAA-1-0-0 | Sample-1 | Group1 | Nurr2c | 5669 | 21835 | 0 | 0 | MHb-Neuron | MHb-5 | 6.9295206 | 14.674685 | MHb-5 | 5.00372910645127 | 2.43081841924374 |
| CTGCATCAGTAGGTTA-1-0-0 | Sample-1 | Group1 | Nurr2c | 6457 | 22039 | 236 | 1.070829 | MHb-Neuron | MHb-3 | -0.66056895 | 16.577597 | MHb-3 | -6.76261544082046 | -5.14659227869327 |
| TTAATCCTCATGGCCG-1-0-0 | Sample-1 | Group1 | Nurr2c | 4842 | 21381 | 0 | 0 | MHb-Neuron | MHb-1 | 8.869917 | 14.9359455 | MHb-1 | 4.5805566325438 | -2.04936661264713 |
| AACGAAATCTGCGGCA-1-0-0 | Sample-1 | Group1 | Nurr2c | 6326 | 21586 | 121 | 0.5605485 | MHb-Neuron | MHb-3 | -0.28550485 | 16.4223 | MHb-3 | -5.19544505927444 | -4.1336170627814 |
| TAACACGCAAAGCTCT-1-0-0 | Sample-1 | Group1 | Nurr2c | 6479 | 21032 | 111 | 0.52776724 | MHb-Neuron | MHb-3 | -0.2973366 | 17.201452 | MHb-3 | -6.72538399550796 | -4.13700212976749 |

## Distinct metadata values

Up to 20 values per column, in first-observed order. Counts include missing values when present. Quoted values are strings; `<NA>` indicates a missing value.

### `Sample`

Showing 11 of 11 distinct values.

```text
"Sample-1"
"Sample-2"
"Sample-3"
"Sample-4"
"Sample-5"
"Sample-8"
"Sample-9"
"Sample-11"
"Sample-13"
"Sample-14"
"Sample-16"
```

### `Assignment`

Showing 2 of 2 distinct values.

```text
"Group1"
"Group2"
```

### `Group`

Showing 2 of 2 distinct values.

```text
"Nurr2c"
"GFP"
```

### `n_genes_by_counts`

Showing 20 of 3,259 distinct values.

```text
5669L
6457L
4842L
6326L
6479L
6366L
5209L
5025L
6262L
6075L
4642L
4765L
4651L
4760L
5249L
5079L
5760L
4876L
5851L
4726L
```

### `total_counts`

Showing 20 of 5,629 distinct values.

```text
21835
22039
21381
21586
21032
20112
19654
19840
19779
19563
19324
19038
19061
18890
18323
18278
18139
17359
17607
16478
```

### `total_counts_mt`

Showing 20 of 230 distinct values.

```text
0
236
121
111
59
172
139
306
11
86
75
154
64
115
148
133
77
246
98
38
```

### `pct_counts_mt`

Showing 20 of 2,094 distinct values.

```text
0
1.070829
0.5605485
0.52776724
0.2933572
0.8696091
0.710525
1.6869727
0.06247515
0.53562534
0.48936448
1.0627285
1.1855528
0.45881426
0.9026688
1.1748829
1.1797056
0.69507134
2.3361824
0.99230456
```

### `cell_type`

Showing 1 of 1 distinct values.

```text
"MHb-Neuron"
```

### `annotation`

Showing 5 of 5 distinct values.

```text
"MHb-5"
"MHb-3"
"MHb-1"
"MHb-4"
"MHb-2"
```

### `UMAP_1`

Showing 20 of 7,497 distinct values.

```text
6.9295206
-0.66056895
8.869917
-0.28550485
-0.2973366
-0.6560364
5.3204145
4.067282
-0.24774928
-0.092031196
8.155631
8.0067625
8.36677
9.051283
8.485854
9.3633375
-0.71117145
5.827383
-0.09450345
6.9152308
```

### `UMAP_2`

Showing 20 of 7,491 distinct values.

```text
14.674685
16.577597
14.9359455
16.4223
17.201452
16.344036
16.21638
17.262733
17.392504
16.26384
14.875833
15.271333
16.191849
16.45838
15.59222
16.250536
16.682472
14.37844
16.231497
14.161987
```

### `cell_identity`

Showing 5 of 5 distinct values.

```text
"MHb-5"
"MHb-3"
"MHb-1"
"MHb-4"
"MHb-2"
```

### `neuron_UMAP_1`

Showing 20 of 7,497 distinct values.

```text
5.00372910645127
-6.76261544082046
4.5805566325438
-5.19544505927444
-6.72538399550796
-6.18885159346939
2.52028751518845
4.24077201035141
-6.91762232634902
-6.1535422787416
5.43536114838242
5.99532675888657
7.13515544083237
6.61525225784897
6.94149947311997
6.8808267131102
-7.4287903294313
2.78067040588974
-5.98986840102554
3.94920611527085
```

### `neuron_UMAP_2`

Showing 20 of 7,498 distinct values.

```text
2.43081841924374
-5.14659227869327
-2.04936661264713
-4.1336170627814
-4.13700212976749
-5.71483768961246
8.97969899633114
9.97154508092587
-4.28560747644717
-4.45588793299014
-0.71664156458194
-0.687163968298981
-1.88241924784
-1.88286389849002
-1.7774604751807
-2.80315460703189
-4.91937031290347
5.21116123655026
-5.01456179163272
-0.00340725920016549
```

Inspection only; no hdWGCNA analysis was initiated.
