suppressPackageStartupMessages(library(Seurat))
args <- commandArgs(trailingOnly=TRUE)
x <- readRDS(args[[1]])
stopifnot(inherits(x,'Seurat'))
out <- args[[2]]
m <- x[[]]
a <- Assays(x)
r <- Reductions(x)
first <- data.frame(cell_id=rownames(m)[seq_len(min(5,nrow(m)))], head(m, 5), row.names=NULL, check.names=FALSE)
vals <- lapply(m, unique)
values <- do.call(rbind, lapply(names(vals), function(n) {
  v <- head(vals[[n]],20)
  data.frame(column=n, rank=seq_along(v), value=as.character(v), is_missing=is.na(v))
}))
write.csv(first,file.path(out,'first_five_cells.csv'), row.names=FALSE)
write.csv(values,file.path(out,'metadata_distinct_values.csv'),row.names=FALSE)
report <- capture.output({
  cat('Seurat object:',class(x),'\n')
  cat('Cells:',ncol(x),'\n')
  cat('Features (default assay):',nrow(x),'\n')
  cat('Default assay:',DefaultAssay(x),'\n')
  cat('\nAssays (features x cells):\n')
  for (i in a) cat(i, ': ', paste(dim(x[[i]]), collapse=' x '),'\n',sep='')
  cat('\nDimensional reductions (cells x dimensions):\n')
  for (i in r) cat(i, ': ', paste(dim(Embeddings(x[[i]])), collapse=' x '),'\n',sep='')
  cat('\nMetadata columns:', ncol(m),'\n')
  cat('\nFirst five cells (tab-separated):\n')
  write.table(first,stdout(),sep='\t',row.names=FALSE,quote=FALSE)
  cat('\nDistinct metadata values (first 20 in order of appearance; totals include missing values):\n')
  for (n in names(vals)) {
    v <- head(vals[[n]],20)
    s <- encodeString(as.character(v),quote='"',na.encode=FALSE)
    s[is.na(v)] <- '<NA>'
    cat(n,' [', length(vals[[n]]), ']: ', paste(s, collapse=', '),'\n',sep='')
  }
})
writeLines(report,file.path(out,'inspection_report.txt'))
writeLines(report)
