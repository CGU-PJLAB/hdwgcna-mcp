suppressPackageStartupMessages(library(SeuratObject))
args <- commandArgs(trailingOnly = TRUE)
x <- readRDS(args[1]); out <- args[2]
stopifnot(inherits(x, 'Seurat'))
md <- x[[]]; default <- DefaultAssay(x)
assays <- Assays(x); reds <- Reductions(x)
write_csv <- function(x, file) write.csv(x, file.path(out, file), row.names = FALSE, na = 'NA')
a <- do.call(rbind, lapply(assays, function(n) {
  obj <- x[[n]]
  data.frame(assay=n, features=nrow(obj), cells=ncol(obj), default=n==default)
}))
r <- if (length(reds)) do.call(rbind, lapply(reds, function(n) {
  obj <- x[[n]]; e <- Embeddings(obj)
  data.frame(reduction=n, cells=nrow(e), dimensions=ncol(e), assay=DefaultAssay(obj))
})) else data.frame(reduction=character(), cells=integer(), dimensions=integer(), assay=character())
first <- head(md, 5); write_csv(data.frame(cell_id=rownames(first), first, check.names=FALSE), 'first_five_cells.csv')
vals <- lapply(md, unique)
cols <- data.frame(column=names(md), type=vapply(md, function(v) paste(class(v), collapse='/'), character(1)), distinct_excluding_missing=vapply(vals, function(v) sum(!is.na(v)), integer(1)), missing_cells=vapply(md, function(v) sum(is.na(v)), integer(1)), values_shown=pmin(20L,lengths(vals)))
examples <- do.call(rbind, lapply(seq_along(vals), function(i) {
  v <- head(vals[[i]], 20); displayed <- as.character(v)
  if (is.double(v) && !is.object(v)) displayed[!is.na(v)] <- sprintf('%.17g', v[!is.na(v)])
  data.frame(column=rep(names(md)[i], length(v)), order=seq_along(v), value=displayed, is_missing=is.na(v))
}))
write_csv(cols, 'metadata_columns.csv'); write_csv(examples, 'metadata_distinct_values.csv')
write_csv(a, 'assays.csv'); write_csv(r, 'reductions.csv')
show_table <- function(d) capture.output(print(d, row.names=FALSE, right=FALSE))
lines <- c('# Seurat dataset inspection', '', paste0('- Input: `', basename(args[1]), '`'), paste0('- Cells: ', ncol(x)), paste0('- Features in default assay (`', default, '`): ', nrow(x)), paste0('- Metadata columns: ', ncol(md)), '- Inspection only; no hdWGCNA analysis run.', '', '## Assays', '', '```text', show_table(a), '```', '', '## Dimensional reductions', '', '```text', show_table(r), '```', '', '## Metadata columns', '', '```text', show_table(cols), '```', '', '## Metadata for the first five cells', '', 'See `first_five_cells.csv` for all columns and cell IDs in object order.', '', '## Distinct metadata values', '', 'See `metadata_distinct_values.csv` for up to 20 observed distinct values per column, in order of first appearance. Missing values are flagged in `is_missing` and, if shown, count toward the 20-value limit. `metadata_columns.csv` gives the number of distinct non-missing values and number of cells with missing metadata for each column.')
writeLines(lines, file.path(out, 'inspection_report.md'))
cat(paste(lines, collapse='\n'), '\n')
