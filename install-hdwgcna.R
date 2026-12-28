lib <- file.path(getwd(), ".r-library")
dir.create(lib, recursive=TRUE, showWarnings=FALSE)
.libPaths(c(lib, .libPaths()))
options(repos=c(CRAN="https://cloud.r-project.org"), Ncpus=4, timeout=1200)
ensure_cran <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
  if (length(missing)) install.packages(missing, lib=lib, dependencies=NA)
}
ensure_cran(c("BiocManager", "remotes"))
bioc <- c("UCell", "GeneOverlap", "GenomicRanges", "SummarizedExperiment", "impute", "preprocessCore", "GO.db", "AnnotationDbi")
missing <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) BiocManager::install(missing, lib=lib, ask=FALSE, update=FALSE)
ensure_cran(c("Seurat", "tidyverse", "cowplot", "patchwork", "WGCNA", "harmony", "enrichR", "tester", "proxy", "ggraph", "tidygraph", "ggrepel"))
if (!requireNamespace("hdWGCNA", quietly=TRUE)) remotes::install_github("smorabit/hdWGCNA", ref="dev", lib=lib, upgrade="never", dependencies=NA)
packages <- c("Seurat", "tidyverse", "cowplot", "patchwork", "WGCNA", "hdWGCNA")
for (p in packages) { library(p, character.only=TRUE); cat(p, as.character(packageVersion(p)), find.package(p), "\n") }
writeLines(capture.output(sessionInfo()), "hdwgcna-session-info.txt")
