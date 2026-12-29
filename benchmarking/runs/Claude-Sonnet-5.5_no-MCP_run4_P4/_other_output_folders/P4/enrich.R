options(future.globals.maxSize=20*1024^3)
suppressMessages({library(Seurat);library(hdWGCNA);library(enrichR);library(ggplot2)})
o <- readRDS("seurat_hdwgcna_modules.rds"); DefaultAssay(o) <- "RNA"
dbs <- c("GO_Biological_Process_2021","GO_Cellular_Component_2021","GO_Molecular_Function_2021","WikiPathways_2019_Mouse","KEGG_2019_Mouse")
o <- RunEnrichr(o, dbs=dbs, max_genes=100)
tab <- GetEnrichrTable(o); write.csv(tab,"enrichr_table.csv",row.names=FALSE)
print(table(tab$module,tab$db))
EnrichrBarPlot(o, outdir="enrichr_plots", n_terms=10, plot_size=c(5,7), logscale=TRUE)
saveRDS(o,"seurat_final.rds")
