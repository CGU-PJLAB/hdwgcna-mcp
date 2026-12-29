suppressMessages(library(Seurat))
o<-readRDS("/data/GSE208081_MHb_neuronmap.rds")
cat("Class:",class(o),"\nCells:",ncol(o),"Genes:",nrow(o),"\n")
print(Assays(o)); cat("Default:",DefaultAssay(o),"\n"); print(Reductions(o))
for(a in Assays(o)) cat(a,dim(o[[a]]),"layers/slots:",tryCatch(paste(Layers(o[[a]]),collapse=","),error=function(e)"NA"),"\n")
m<-o@meta.data
cat("Metadata columns:\n");print(sapply(m,function(x)class(x)[1]))
options(width=250)
cat("First 5 cells:\n");print(head(m,5))
for(n in colnames(m)){u<-unique(m[[n]]);cat("\n##",n,"- n distinct:",length(u),"\n");print(head(sort(u),20))}
