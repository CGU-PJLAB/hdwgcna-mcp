suppressMessages(library(Seurat))
o<-readRDS("/data/GSE208081_MHb_neuronmap.rds")
d<-"/output/dataset_inspection/"
sink(paste0(d,"summary.txt"))
cat("Class:",class(o),"\nCells:",ncol(o),"\nGenes:",nrow(o),"\n")
cat("Assays:",Assays(o),"\nDefault:",DefaultAssay(o),"\nReductions:",Reductions(o),"\n")
for(a in Assays(o)){cat(a,"dim:",dim(o[[a]]),"\n")}
for(r in Reductions(o))cat(r,"dims:",dim(Embeddings(o[[r]])),"\n")
m<-o@meta.data
cat("Metadata columns:\n");print(sapply(m,function(x)class(x)[1]))
cat("\nFirst five cells:\n");print(head(m,5))
cat("\nDistinct values (up to 20):\n")
for(n in names(m)){u<-unique(m[[n]]);cat("\n##",n,"- n distinct:",length(u),"\n");print(head(u,20))}
sink()
write.csv(head(m,5),paste0(d,"metadata_preview.csv"))
