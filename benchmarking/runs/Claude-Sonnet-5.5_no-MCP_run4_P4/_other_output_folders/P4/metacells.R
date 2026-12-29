suppressMessages({library(Seurat);library(hdWGCNA);library(WGCNA);library(ggplot2);library(patchwork)})
o <- readRDS("/data/GSE208081_MHb_neuronmap.rds")
DefaultAssay(o) <- "RNA"
o <- subset(o, subset = cell_type == "MHb-Neuron")
cat("cells after subset:", ncol(o), "\n")
o <- SetupForWGCNA(o, gene_select="fraction", fraction=0.05, wgcna_name="MHb")
cat("genes selected:", length(GetWGCNAGenes(o)), "\n")
o <- MetacellsByGroups(o, group.by=c("Sample","Group","cell_type","annotation"),
  ident.group="annotation", reduction="harmony", k=25, max_shared=15,
  min_cells=25, target_metacells=100, assay="RNA", slot="counts")
o <- NormalizeMetacells(o)
m <- GetMetacellObject(o)
cat("metacells:", ncol(m), "\n")
md <- m@meta.data
tab <- as.data.frame(table(Sample=md$Sample, Group=md$Group, cell_type=md$cell_type, annotation=md$annotation))
tab <- tab[tab$Freq>0,]
write.csv(tab,"metacell_counts_per_group.csv",row.names=FALSE)
print(tab)
# preview plots on metacells
m <- NormalizeData(m) 
m <- FindVariableFeatures(m,verbose=FALSE); m <- ScaleData(m,verbose=FALSE)
m <- RunPCA(m,verbose=FALSE); m$annotation <- factor(m$annotation)
m <- RunUMAP(m,dims=1:15,verbose=FALSE)
p1 <- DimPlot(m,group.by="annotation")+ggtitle("Metacells by annotation")
p2 <- DimPlot(m,group.by="Sample")+ggtitle("Metacells by Sample")
p3 <- DimPlot(m,group.by="Group")+ggtitle("Metacells by Group")
ggsave("metacell_umap_preview.png",p1+p2+p3,width=18,height=5.5)
p4 <- ggplot(tab,aes(paste(Sample,Group,annotation,sep="|"),Freq,fill=annotation))+geom_col()+
  theme_bw()+theme(axis.text.x=element_text(angle=90,hjust=1,size=6))+labs(x="group",y="metacells")
ggsave("metacell_counts_barplot.png",p4,width=14,height=5)
saveRDS(o,"seurat_with_metacells.rds")
