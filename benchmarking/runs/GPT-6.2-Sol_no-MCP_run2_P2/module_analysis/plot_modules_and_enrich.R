suppressPackageStartupMessages({library(Seurat);library(hdWGCNA);library(ggplot2);library(patchwork)})
name <- 'MHb_neurons'
x <- readRDS('MHb_neurons_module_analysis.rds')
net <- GetNetworkData(x,name)
net$TOMFiles <- normalizePath('../network_construction/TOM/MHb_neurons_TOM.rda',mustWork=TRUE)
x <- SetNetworkData(x,net,name)
m <- GetModules(x,name)
mods <- setdiff(levels(m$module),'grey')
ranks <- setNames(lapply(mods,function(mod) {
  a <- m[m$module==mod,]; k <- a[[paste0('kME_',mod)]]
  i <- order(-k,a$gene_name,na.last=NA)
  data.frame(module=mod,rank=seq_along(i),gene=a$gene_name[i],kME=k[i])
}),mods)
pal <- setNames(mods,mods); pal['yellow'] <- '#A78400'; pal['turquoise'] <- '#008B8B'
write_tsv <- function(x,file) write.table(x,file,sep='\t',row.names=FALSE,quote=FALSE,na='NA')
ggs <- function(p,base,w,h,dpi=165) for(ext in c('pdf','png')) ggsave(paste0(base,'.',ext),p,width=w,height=h,dpi=dpi,bg='white',device=if(ext=='pdf') cairo_pdf else 'png')
if (Sys.getenv('RESUME_ENRICHMENT') != '1') {
tom <- GetTOM(x,name)
stopifnot(length(mods)>0,isSymmetric(tom))
all_nodes <- all_edges <- previews <- list()
for (mod in mods) {
  message('Starting module plot: ',mod)
  d <- head(ranks[[mod]],25L)
  stopifnot(nrow(d)==25L)
  d$ring <- factor(rep(c('Inner','Outer'),c(10,15)),levels=c('Inner','Outer'))
  th <- pi/2 - 2*pi*c((0:9)/10,(0:14)/15)
  rad <- rep(c(.50,1.00),c(10,15)); d$x <- rad*cos(th); d$y <- rad*sin(th)
  d$label_x <- (rad+ifelse(d$ring=='Inner',.10,.12))*cos(th)
  d$label_y <- (rad+ifelse(d$ring=='Inner',.10,.12))*sin(th)
  d$hjust <- ifelse(abs(cos(th))<.01,.5,ifelse(cos(th)>0,0,1))
  mat <- tom[d$gene,d$gene]
  ij <- which(upper.tri(mat)&mat>0,arr.ind=TRUE)
  w <- mat[ij]; o <- order(w)
  ij<-ij[o,,drop=FALSE]; w<-w[o]
  edges <- data.frame(module=mod,from=d$gene[ij[,1]],to=d$gene[ij[,2]],weight=w,x=d$x[ij[,1]],y=d$y[ij[,1]],xend=d$x[ij[,2]],yend=d$y[ij[,2]])
  circles <- do.call(rbind,lapply(c(.5,1),function(r)data.frame(r=r,x=r*cos(seq(0,2*pi,length.out=361)),y=r*sin(seq(0,2*pi,length.out=361)))))
  p <- ggplot() + geom_path(data=circles,aes(x,y,group=r),color='gray86',linewidth=.32) + geom_segment(data=edges,aes(x,y,xend=xend,yend=yend,alpha=weight,linewidth=weight),color=pal[mod]) + scale_alpha_continuous(range=c(.018,.55),guide='none') + scale_linewidth_continuous(range=c(.10,.85),guide='none') + geom_point(data=d,aes(x,y,fill=ring,size=ring),shape=21,color=pal[mod],stroke=.75) + scale_fill_manual(values=c(Inner=pal[mod],Outer='white'),guide='none') + scale_size_manual(values=c(Inner=3.7,Outer=3),guide='none') + geom_text(data=d,aes(label_x,label_y,label=gene,hjust=hjust,fontface=ifelse(ring=='Inner','bold','plain')),size=3.25,color='gray12') + coord_equal(xlim=c(-1.62,1.62),ylim=c(-1.28,1.28),clip='off') + theme_void(base_size=12) + labs(title=paste('Module:',mod),subtitle='Inner: kME ranks 1–10  |  Outer: ranks 11–25  |  Edges: signed TOM') + theme(plot.title=element_text(face='bold',color=pal[mod]),plot.margin=margin(13,17,13,17))
  stem <- file.path('module_networks',mod)
  ggs(p,stem,8.2,7)
  ggsave(paste0(stem,'_preview.png'),p,width=8.2,height=7,dpi=78,bg='white')
  stopifnot(all(file.info(paste0(stem,c('.png','.pdf','_preview.png')))$size>0))
  all_nodes[[mod]] <- d
  all_edges[[mod]] <- edges[,c('module','from','to','weight')]
  previews[[mod]] <- p + labs(subtitle=NULL) + theme(plot.title=element_text(size=11))
  message('Completed module plot: ',mod)
}
write_tsv(do.call(rbind,all_nodes),'module_networks/network_nodes.tsv')
write_tsv(do.call(rbind,all_edges),'module_networks/network_edges.tsv')
ggs(wrap_plots(previews,ncol=3)+plot_annotation(title='MHb neuron module networks'), 'module_networks/module_network_gallery',16,14,145)
rm(tom); gc()
}
stopifnot(all(file.info(file.path('module_networks',paste0(rep(mods,each=3),rep(c('.pdf','.png','_preview.png'),times=length(mods)))))$size>0))
message('All module networks complete; beginning functional enrichment')
# Local hypergeometric over-representation analysis on the exact named
# Enrichr library versions. No gene lists are submitted to the service.
out <- 'functional_enrichment'
dir.create(file.path(out,'gene_set_libraries'),showWarnings=FALSE)
dir.create(file.path(out,'plots'),showWarnings=FALSE)
dbs <- c('GO_Biological_Process_2021','GO_Cellular_Component_2021','GO_Molecular_Function_2021','WikiPathways_2019_Mouse','KEGG_2019_Mouse')
source_url <- setNames(paste0('https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=',dbs),dbs)
canon <- function(v) toupper(trimws(as.character(v)))
background <- unique(canon(m$gene_name))
stopifnot(!anyNA(background),all(nzchar(background)))
write_tsv(data.frame(symbol=background),file.path(out,'enrichment_background.tsv'))
query <- lapply(ranks,function(a) {
  a$tested_symbol <- canon(a$gene)
  head(a[!duplicated(a$tested_symbol),],100L)
})
write_tsv(do.call(rbind,query),file.path(out,'enrichment_input_genes.tsv'))
N <- length(background)
refs <- results <- list()
for (db in dbs) {
  message('Loading ',db)
  dest <- file.path(out,'gene_set_libraries',paste0(db,'.gmt'))
  ok <- system2('curl',c('-fLsS','--retry','3','--max-time','60','-o',shQuote(dest),shQuote(source_url[[db]])))
  stopifnot(ok==0L)
  lines <- strsplit(readLines(dest,warn=FALSE),'\t',fixed=TRUE)
  lines <- Filter(function(x) length(x)>=1L && nzchar(trimws(x[1])), lines)
  stopifnot(length(lines)>10L, all(lengths(lines)>=3L))
  term <- vapply(lines,`[`,character(1),1L)
  g <- lapply(lines,function(line) {
    symbols <- canon(sub(',.*$','',line[-c(1L,2L)]))
    intersect(unique(symbols[nzchar(symbols)]),background)
  })
  names(g)<-term
  g <- g[lengths(g)>0L]
  stopifnot(length(g)>10L, !anyDuplicated(names(g)))
  refs[[db]] <- data.frame(db=db,source_url=source_url[[db]],terms_downloaded=length(term),terms_tested=length(g),downloaded_utc=format(Sys.time(),tz='UTC',usetz=TRUE),md5=unname(tools::md5sum(dest)))
  K <- lengths(g)
  results[[db]] <- lapply(mods,function(mod) {
    q <- query[[mod]]$tested_symbol
    stopifnot(length(q)<=100, all(q %in% background))
    og <- lapply(g,intersect,y=q)
    hits <- lengths(og); n <- length(q)
    p <- phyper(hits-1,K,N-K,n,lower.tail=FALSE)
    data.frame(module=mod,db=db,Term=names(g),P.value=p,Adjusted.P.value=p.adjust(p,method='BH'),Fold.enrichment=hits/(n*K/N),Overlap=paste(hits,K,sep='/'),Overlap.count=hits,Term.background.size=K,Query.size=n,Background.size=N,Genes=vapply(og,paste,character(1),collapse=';'),row.names=NULL)
  })
}
write_tsv(do.call(rbind,refs),file.path(out,'enrichment_library_manifest.tsv'))
enrich <- do.call(rbind,unlist(results,recursive=FALSE))
enrich <- enrich[order(match(enrich$module,mods),match(enrich$db,dbs),enrich$Adjusted.P.value,enrich$P.value,-enrich$Overlap.count,enrich$Term),]
rownames(enrich) <- NULL
stopifnot(nrow(enrich)>0,all(is.finite(enrich$P.value)))
x <- SetEnrichrTable(x,enrich,name)
write_tsv(enrich,file.path(out,'enrichment_results.tsv'))
notes <- c('Over-representation: one-sided hypergeometric test; BH correction within each module × library across all library terms with at least one background gene.','Background: all ranked-network genes passing network QC, including unassigned grey genes. Case-folded names were deduplicated; no orthology inference was performed.','Input: up to 100 unique top-kME genes per assigned module. All query genes enter the test denominator, including those not annotated by the library.','Full results include zero overlaps. Plots show the top 10 terms with nonzero overlap (or all available if fewer) by adjusted P, then raw P, overlap count, and term name. Terms above FDR 0.05 are shown for context and distinguished visually.','These are local tests on versioned Enrichr gene sets, not Enrichr API scores.')
writeLines(notes,file.path(out,'enrichment_methods.txt'))
x@misc[[name]]$functional_enrichment <- list(methods=notes,libraries=do.call(rbind,refs),input_genes=do.call(rbind,query),background=background)
short <- c('GO: biological process (2021)','GO: cellular component (2021)','GO: molecular function (2021)','WikiPathways: mouse (2019)','KEGG: mouse (2019)')
all_top <- qc <- list()
for (mod in mods) {
  message('Plotting enrichment: ',mod)
  cairo_pdf(file.path(out,'plots',paste0(mod,'_enrichment.pdf')),width=10,height=6.8)
  for (i in seq_along(dbs)) {
    db <- dbs[i]
    rows <- enrich[enrich$module==mod&enrich$db==db,]
    d <- head(rows[rows$Overlap.count>0,],10L)
    key <- paste(mod,db,sep='__')
    all_top[[key]] <- d
    qc[[key]] <- data.frame(module=mod,db=db,query_genes=length(query[[mod]]$tested_symbol),tested_terms=nrow(rows),overlapping_terms=sum(rows$Overlap.count>0),significant_terms_FDR_0.05=sum(rows$Adjusted.P.value<.05),plotted_terms=nrow(d),best_term=if(nrow(d)) d$Term[1] else NA_character_,best_FDR=if(nrow(d)) d$Adjusted.P.value[1] else NA_real_)
    if (nrow(d)) {
      short_term <- sub(' \\((GO:[0-9]+)\\)$',' [\\1]',d$Term)
      d$label <- factor(stringr::str_wrap(short_term,52),levels=rev(unique(stringr::str_wrap(short_term,52))))
      d$fdr_status <- ifelse(d$Adjusted.P.value<.05,'FDR < 0.05','FDR ≥ 0.05'); d$log_fdr <- -log10(pmax(d$Adjusted.P.value,.Machine$double.xmin))
      p <- ggplot(d,aes(log_fdr,label,fill=fdr_status)) + geom_col(width=.73) + geom_vline(xintercept=-log10(.05),linetype=2,color='gray45') + scale_fill_manual(values=setNames(c(pal[mod],'#C7CDD4'),c('FDR < 0.05','FDR ≥ 0.05')),name=NULL) + labs(x='−log10(BH-adjusted P value)',y=NULL) + theme_bw(base_size=11) + theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),legend.position='bottom')
    } else p <- ggplot()+annotate('text',x=0,y=0,label='No terms overlap this gene list')+theme_void()
    p <- p + labs(title=paste0('Module ',mod,' | ',short[i]),subtitle=sprintf('%d of %d overlapping terms shown | %d query genes',nrow(d),sum(rows$Overlap.count>0),length(query[[mod]]$tested_symbol)))
    print(p)
    ggsave(file.path(out,'plots',paste0(key,'.png')),p,width=10,height=6.8,dpi=150,bg='white')
  }
  dev.off()
}
q <- do.call(rbind,qc)
write_tsv(do.call(rbind,all_top),file.path(out,'enrichment_top_terms_plotted.tsv'))
write_tsv(q,file.path(out,'enrichment_summary_by_module_and_library.tsv'))
print(aggregate(significant_terms_FDR_0.05~module,q,sum)); print(table(q$plotted_terms)); print(aggregate(significant_terms_FDR_0.05~db,q,sum))
writeLines(c('# Per-module networks and functional enrichment','',sprintf('- Modules completed sequentially: %s. Grey was not analyzed as a module.',paste(mods,collapse=', ')),'- Network plots: 10 inner and 15 outer genes per module, ranked by assigned-module kME. Edges are unique positive signed-TOM weights between displayed genes. PDF and PNG pairs are in `module_networks/`.','- Functional enrichment: 5 Enrichr libraries and all 9 modules. Module PDFs hold one page per database, and each module/database has a separate PNG.','- Complete and top-term tables, plots, input genes, background, exact libraries and their provenance are in `functional_enrichment/`.','- The final Seurat object is `MHb_neurons_final.rds` and retains results from prior stages.','',notes),'module_networks_and_enrichment_summary.md')
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
stopifnot(nrow(q)==length(mods)*length(dbs),all(q$plotted_terms<=10),all(file.info(list.files(file.path(out,'plots'),full.names=TRUE))$size>0))
saveRDS(x,'MHb_neurons_final.rds')
