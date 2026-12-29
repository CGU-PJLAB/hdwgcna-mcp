options(warn=1)
suppressPackageStartupMessages({library(Seurat);library(hdWGCNA);library(ggplot2)})
root <- '/output/module_analysis'; out <- file.path(root,'enrichment'); libdir <- file.path(out,'libraries'); pd <- file.path(out,'plots'); dir.create(pd,recursive=TRUE,showWarnings=FALSE)
write_tsv <- function(d,f) write.table(d,file.path(out,f),sep='\t',quote=TRUE,qmethod='double',row.names=FALSE,na='NA')
w <- 'MHb_Neuron'
obj <- readRDS(file.path(root,'MHb_Neuron_module_analyzed.rds'))
mods <- GetModules(obj,w)
active <- setdiff(levels(mods$module),'grey')
manifest <- read.delim(file.path(root,'module_networks','module_network_manifest.tsv'))
stopifnot(identical(manifest$module,active),all(manifest$inner==10L),all(manifest$outer==15L),all(file.exists(file.path(root,'module_networks',c(manifest$pdf,manifest$png)))))
dbs <- c('GO_Biological_Process_2021','GO_Cellular_Component_2021','GO_Molecular_Function_2021','WikiPathways_2019_Mouse','KEGG_2019_Mouse')
files <- setNames(file.path(libdir,paste0(dbs,'.gmt')),dbs)
stopifnot(all(file.info(files)$size>1000))
norm <- function(x) toupper(trimws(x))
parse <- function(f) {
  a <- strsplit(readLines(f,warn=FALSE),'\t',fixed=TRUE)
  a <- Filter(function(x) length(x)>0L && nzchar(trimws(x[1L])), a)
  stopifnot(all(lengths(a)>=3L))
  terms <- vapply(a,`[`,character(1),1L)
  stopifnot(!anyDuplicated(terms))
  setNames(lapply(a,function(x) unique(norm(x[-c(1L,2L)][nzchar(x[-c(1L,2L)])]))),terms)
}
raw <- lapply(files,parse)
universe <- unique(norm(mods$gene_name))
M <- length(universe)
libs <- lapply(raw,function(z) lapply(z,intersect,y=universe))
source <- data.frame(db=dbs,source=paste0('https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=',dbs),library_terms=lengths(raw),testable_terms=vapply(libs,function(x) sum(lengths(x)>0L),integer(1)),md5=unname(tools::md5sum(files)))
write_tsv(source,'library_sources.tsv')
write_tsv(data.frame(gene_symbol=universe),'enrichment_background_genes.tsv')
inputs <- do.call(rbind,lapply(active,function(m) {
  d <- mods[mods$module==m,c('gene_name','assigned_module_kME')]
  d <- d[order(-d$assigned_module_kME,d$gene_name),]
  d$symbol <- norm(d$gene_name)
  d <- head(d[!duplicated(d$symbol),],100L)
  data.frame(module=m,rank=seq_len(nrow(d)),d,row.names=NULL)
}))
write_tsv(inputs,'enrichment_input_genes.tsv')
res <- list(); counts <- list(); k <- 0L
for (m in active) {
  message('Testing module ',m)
  query <- inputs$symbol[inputs$module==m]
  for (db in dbs) {
    k <- k+1L
    z <- libs[[db]]
    z <- z[lengths(z)>0L]
    overlap <- lapply(z,intersect,y=query)
    h <- lengths(overlap)
    P <- phyper(h-1L,lengths(z),M-lengths(z),length(query),lower.tail=FALSE)
    Q <- p.adjust(P,'BH')
    d <- data.frame(module=m,db=db,Term=names(z),Background.Size=M,Query.Size=length(query),Library.Term.Size=lengths(raw[[db]])[names(z)],Term.Size=lengths(z),Overlap=h,Expected.Overlap=lengths(z)*length(query)/M,Fold.Enrichment=h/(lengths(z)*length(query)/M),P.value=P,Adjusted.P.value=Q,Genes=vapply(overlap,paste,collapse=';',FUN.VALUE=character(1)),row.names=NULL)
    res[[k]] <- d[order(d$Adjusted.P.value,d$P.value,-d$Overlap,d$Term),]
    counts[[k]] <- data.frame(module=m,db=db,input_genes=length(query),testable_terms=nrow(d),overlapping_terms=sum(h>0L),fdr_below_0_05=sum(Q<.05),plotted_terms=min(10L,sum(h>0L)))
  }
}
res <- do.call(rbind,res); counts <- do.call(rbind,counts)
stopifnot(nrow(counts)==length(active)*length(dbs),all(counts$input_genes<=100L),all(counts$testable_terms>0),all(is.finite(res$Adjusted.P.value)))
write_tsv(res,'module_enrichment.tsv')
write_tsv(counts,'module_enrichment_summary.tsv')
cols <- setNames(as.character(mods$color[match(active,as.character(mods$module))]),active)
for (m in active) {
  pdf(file.path(pd,paste0(m,'_enrichment.pdf')),width=11,height=7.2,useDingbats=FALSE)
  for (db in dbs) {
    d <- head(res[res$module==m & res$db==db & res$Overlap>0L,],10L)
    if (nrow(d)) {
      d$label <- paste0(stringr::str_wrap(d$Term,56),'  [',d$Overlap,'/',d$Term.Size,']')
      d$label <- factor(d$label,levels=rev(d$label))
      d$score <- -log10(pmax(d$Adjusted.P.value,.Machine$double.xmin))
      d$sig <- ifelse(d$Adjusted.P.value < .05,'FDR < 0.05','FDR ≥ 0.05')
      color <- if (m=='yellow') '#AD8000' else cols[[m]]
      p <- ggplot(d,aes(score,label,fill=sig)) + geom_vline(xintercept=-log10(.05),linetype=2,color='grey45') + geom_col(width=.65) +
        scale_x_continuous(limits=c(0,max(1.45,d$score)*1.12)) +
        scale_fill_manual(values=setNames(c(color,'grey68'),c('FDR < 0.05','FDR ≥ 0.05')),name=NULL) +
        labs(x=expression(-log[10]~'BH-adjusted p-value'),y=NULL,caption='Brackets show overlapping genes / genes in term within the network background.') +
        theme_bw(base_size=11)+theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),legend.position='bottom',axis.text.y=element_text(size=8.6))
    } else {
      p <- ggplot()+annotate('text',x=0,y=0,label='No overlapping terms in this library')+theme_void()
    }
    p <- p+labs(title=paste0(tools::toTitleCase(m),' module | ',db),subtitle=sprintf('%d terms shown, ranked by FDR; %d input genes',nrow(d),sum(inputs$module==m)))
    print(p)
    ggsave(file.path(pd,paste0(m,'_',db,'.png')),p,width=11,height=7.2,dpi=165,bg='white')
  }
  dev.off()
}
obj <- hdWGCNA:::SetEnrichrTable(obj,res,wgcna_name=w)
obj@misc[[w]]$module_enrichment_params <- list(method='One-sided hypergeometric over-representation using Enrichr GMT libraries',background='Full constructed-network gene set, including grey genes',background_genes=universe, case_normalization='Uppercase gene symbols',multiplicity='BH across all testable terms within each module-library combination',source=source,query_genes=inputs,max_genes=100,n_terms=10)
obj@misc[[w]]$individual_module_plot_manifest <- manifest
stopifnot(identical(hdWGCNA:::GetEnrichrTable(obj,w),res),file.exists(GetNetworkData(obj,w)$TOMFiles[[1]]))
saveRDS(obj,file.path(root,'MHb_Neuron_final.rds'),compress=FALSE)
writeLines(c('# Individual module networks and functional enrichment','',sprintf('- Completed %d module networks sequentially, writing both file formats before proceeding to the next module. Every plot has 10 inner hubs (ranks 1–10), 15 outer genes (ranks 11–25), and unique within-module signed TOM edges. Grey was excluded.',length(active)),
  sprintf('- Tested %d module–library combinations using the five exact Enrichr library versions (archived GMT files in `enrichment/libraries`).',nrow(counts)),
  sprintf('- Used 58–100 highest-kME genes per module and %s network gene symbols as the background. Enrichr libraries were tested locally using a one-sided hypergeometric test, with BH correction within each module and database over every testable term.',format(M,big.mark=',')),
  '- Plots show up to 10 overlapping terms per module and library (all available if fewer than 10), ordered by adjusted p-value, then raw p-value. Non-significant terms are shown in grey.',
  sprintf('- Saved %s term-test rows, including zero-overlap terms; %s rows had BH FDR < 0.05.',format(nrow(res),big.mark=','),format(sum(counts$fdr_below_0_05),big.mark=',')),
  '- Final checkpoint: `MHb_Neuron_final.rds`, with the enrichment results and analysis provenance embedded. It uses the existing TOM file in `network_construction/TOM`.',
  '- Stopped after plotting and enrichment.'),file.path(root,'final_analysis_summary.md'))
print(aggregate(cbind(overlapping_terms,fdr_below_0_05,plotted_terms)~module,counts,sum))
