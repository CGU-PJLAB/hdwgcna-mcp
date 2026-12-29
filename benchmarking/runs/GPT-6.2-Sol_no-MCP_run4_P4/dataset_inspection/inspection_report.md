# Seurat dataset inspection

- Input: `GSE208081_MHb_neuronmap.rds`
- Cells: 7498
- Features in default assay (`RNA`): 32285
- Metadata columns: 14
- Inspection only; no hdWGCNA analysis run.

## Assays

```text
 assay features cells default
 RNA   32285    7498  TRUE   
```

## Dimensional reductions

```text
 reduction   cells dimensions assay
 harmony     7498  50         RNA  
 umap        7498   2         RNA  
 pca         7498  30         RNA  
 neuron_umap 7498   2         RNA  
```

## Metadata columns

```text
 column            type    distinct_excluding_missing missing_cells
 Sample            factor    11                       0            
 Assignment        factor     2                       0            
 Group             factor     2                       0            
 n_genes_by_counts integer 3259                       0            
 total_counts      numeric 5629                       0            
 total_counts_mt   numeric  230                       0            
 pct_counts_mt     numeric 2094                       0            
 cell_type         factor     1                       0            
 annotation        factor     5                       0            
 UMAP_1            numeric 7497                       0            
 UMAP_2            numeric 7491                       0            
 cell_identity     factor     5                       0            
 neuron_UMAP_1     numeric 7497                       0            
 neuron_UMAP_2     numeric 7498                       0            
 values_shown
 11          
  2          
  2          
 20          
 20          
 20          
 20          
  1          
  5          
 20          
 20          
  5          
 20          
 20          
```

## Metadata for the first five cells

See `first_five_cells.csv` for all columns and cell IDs in object order.

## Distinct metadata values

See `metadata_distinct_values.csv` for up to 20 observed distinct values per column, in order of first appearance. Missing values are flagged in `is_missing` and, if shown, count toward the 20-value limit. `metadata_columns.csv` gives the number of distinct non-missing values and number of cells with missing metadata for each column.
