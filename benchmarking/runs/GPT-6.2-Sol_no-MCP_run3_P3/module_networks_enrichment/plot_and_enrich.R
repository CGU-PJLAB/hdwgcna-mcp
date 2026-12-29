suppressPackageStartupMessages({library(Seurat);library(hdWGCNA);library(ggplot2);library(patchwork)})
a <- commandArgs(trailingOnly=TRUE)
x <- readRDS(a[[1]]); out <- a[[2]]; net_dir <- a[[3]]
w <- 'MHb_Neuron'
mods_df <- GetModules(x,wgcna_name=w)
mods <- sort(setdiff(unique(as.character(mods_df$module)),'grey'))
base_dirs <- setNames(file.path(out,c('module_networks','enrichment_plots','reference_gene_sets')),c('net','plot','ref'))
for(d in base_dirs) dir.create(d,recursive=TRUE,showWarnings=FALSE)
write_plot <- function(p,path,width,height){
  for(ext in c('pdf','png')) ggsave(paste0(path,'.',ext),p,width=width,height=height,dpi=185,bg='white',device=if(ext=='pdf') grDevices::cairo_pdf else 'png')
  stopifnot(all(file.info(paste0(path,c('.pdf','.png')))$size > 0))
}
network_data <- GetNetworkData(x,wgcna_name=w)
network_data$TOMFiles <- normalizePath(file.path(net_dir,'TOM','MHb_Neuron_TOM.rda'),mustWork=TRUE)
x <- SetNetworkData(x,network_data,wgcna_name=w)
te <- new.env(); load(network_data$TOMFiles[[1]],envir=te)
tom_order <- read.csv(file.path(net_dir,'tom_gene_order.csv'))$gene
TOM <- as.matrix(te$consTomDS); dimnames(TOM) <- list(tom_order,tom_order); rm(te)
stopifnot(nrow(TOM)==nrow(mods_df),setequal(tom_order,mods_df$gene_name))
ranked <- setNames(lapply(mods,function(m){
  k <- mods_df[as.character(mods_df$module)==m,]
  d <- data.frame(gene=k$gene_name,kME=k[[paste0('kME_',m)]],module=m)
  stopifnot(all(is.finite(d$kME)))
  d <- d[order(-d$kME,d$gene),]; d$rank <- seq_len(nrow(d)); d
}),mods)
network_nodes <- network_edges <- list()
for(m in mods){
  cat('Starting network:',m,'\n'); flush.console()
  d <- head(ranked[[m]],25)
  stopifnot(nrow(d)==25, !anyDuplicated(d$gene))
  d$ring <- rep(c('Inner: ranks 1–10','Outer: ranks 11–25'),c(10,15))
  d$theta <- c(pi/2 - (0:9)*2*pi/10, pi/2 - (0:14)*2*pi/15 + pi/15)
  d$r <- rep(c(.52,1),c(10,15)); d$x <- cos(d$theta)*d$r; d$y <- sin(d$theta)*d$r
  d$lx <- cos(d$theta)*(d$r+c(rep(.115,10),rep(.14,15))); d$ly <- sin(d$theta)*(d$r+c(rep(.115,10),rep(.14,15)))
  d$just <- ifelse(cos(d$theta)>.15,0,ifelse(cos(d$theta) < -.15,1,.5))
  z <- TOM[d$gene,d$gene]; ij <- which(upper.tri(z)&z>0,arr.ind=TRUE)
  e <- data.frame(module=m,from=d$gene[ij[,1]],to=d$gene[ij[,2]],tom=z[ij],x=d$x[ij[,1]],y=d$y[ij[,1]],xend=d$x[ij[,2]],yend=d$y[ij[,2]])
  e <- e[order(e$tom),]
  e$opacity <- .07+.55*(e$tom/max(e$tom))^2
  d$ring <- factor(d$ring,levels=unique(d$ring))
  p <- ggplot()+geom_segment(data=e,aes(x,y,xend=xend,yend=yend,alpha=opacity),colour=m,linewidth=.45)+scale_alpha_identity()+
    geom_point(data=d,aes(x,y,shape=ring,size=ring),fill=m,colour='grey15',stroke=.55)+
    scale_shape_manual(values=c(21,22),name=NULL)+scale_size_manual(values=c(4,3),name=NULL)+
    geom_text(data=d,aes(lx,ly,label=gene,hjust=just),size=3.45,fontface='italic',colour='grey12')+
    coord_equal(xlim=c(-1.43,1.43),ylim=c(-1.24,1.24),clip='off')+theme_void(base_size=12)+
    theme(legend.position='bottom',plot.margin=margin(14,28,12,28),plot.title=element_text(face='bold',margin=margin(b=6)))+
    labs(title=paste0(tools::toTitleCase(m),' module network'),subtitle='Top 25 genes by kME | Edge intensity indicates signed TOM weight')
  write_plot(p,file.path(base_dirs[['net']],paste0(m,'_module_network')),8.2,7.3)
  network_nodes[[m]] <- d[,c('module','gene','rank','kME','ring','x','y')]; network_edges[[m]] <- e[,c('module','from','to','tom')]
  cat('Finished network:',m,'(both formats)\n'); flush.console()
}
write.csv(do.call(rbind,network_nodes),file.path(out,'module_network_nodes.csv'),row.names=FALSE)
write.csv(do.call(rbind,network_edges),file.path(out,'module_network_edges.csv'),row.names=FALSE)
rm(TOM)
cat('All network plots finished; starting enrichment.\n')
libs <- c('GO_Biological_Process_2021','GO_Cellular_Component_2021','GO_Molecular_Function_2021','WikiPathways_2019_Mouse','KEGG_2019_Mouse')
src <- paste0('https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=',libs)
lib_paths <- file.path(base_dirs[['ref']],paste0(libs,'.gmt'))
for(i in seq_along(libs)){
  if(file.exists(lib_paths[i]) && file.info(lib_paths[i])$size>500L) next
  status <- system2('curl',c('-fsSL','--retry','2','--max-time','30','-o',shQuote(lib_paths[i]),shQuote(src[i])))
  stopifnot(status==0L,file.info(lib_paths[i])$size>500L)
}
read_sets <- function(path){
  rows <- readLines(path,warn=FALSE,encoding='UTF-8')
  lines <- strsplit(rows[nzchar(trimws(rows))],'\t',fixed=TRUE)
  stopifnot(all(lengths(lines)>2))
  term <- vapply(lines,`[[`,character(1),1L)
  stopifnot(!anyDuplicated(term))
  setNames(lapply(lines,function(f){g <- toupper(trimws(f[-c(1,2)])); unique(g[nzchar(g)])}),term)
}
sets <- setNames(lapply(lib_paths,read_sets),libs)
write.csv(data.frame(database=libs,url=src,terms=lengths(sets),md5=unname(tools::md5sum(lib_paths))),file.path(out,'enrichment_library_manifest.csv'),row.names=FALSE)
background <- unique(toupper(mods_df$gene_name))
query <- do.call(rbind,lapply(ranked,head,100)); write.csv(query,file.path(out,'enrichment_query_genes.csv'),row.names=FALSE)
writeLines(sort(background),file.path(out,'network_gene_universe.txt'))
res <- stats_by_test <- list()
for(db in libs){
  raw <- sets[[db]]
  universe <- intersect(background,unique(unlist(raw,use.names=FALSE)))
  gs <- lapply(raw,intersect,y=universe); gs <- gs[lengths(gs)>0]
  M <- lengths(gs); N <- length(universe)
  for(m in mods){
    input <- head(ranked[[m]],100)$gene
    q <- intersect(toupper(input),universe); n <- length(q)
    stopifnot(n>0L)
    ov <- lapply(gs,intersect,y=q); k <- lengths(ov)
    p <- phyper(k-1,M,N-M,n,lower.tail=FALSE)
    adj <- p.adjust(p,'BH')
    d <- data.frame(module=m,db=db,Term=names(gs),Overlap=paste(k,M,sep='/'),P.value=unname(p),Adjusted.P.value=unname(adj),Genes=vapply(ov,function(v)paste(input[match(v,toupper(input))],collapse=';'),character(1)),overlap_count=unname(k),term_size=unname(M),module_genes_submitted=length(input),module_genes_in_background=n,background_size=N,fold_enrichment=unname(k/(n*M/N)),row.names=NULL)
    # BH covers all testable terms, including zero hits; only hit terms are displayed/exported in the main table.
    key <- paste(m,db,sep='|')
    res[[key]] <- d[order(d$Adjusted.P.value,d$P.value,-d$overlap_count,d$Term),]
    stats_by_test[[key]] <- data.frame(module=m,db=db,input_genes=length(input),mapped_genes=n,background_genes=N,terms_tested=nrow(d),terms_with_overlap=sum(k>0),terms_at_FDR_0.05=sum(adj<=.05))
  }
}
all_tests <- do.call(rbind,res); hits <- all_tests[all_tests$overlap_count>0,]; summary <- do.call(rbind,stats_by_test)
write.csv(all_tests,file.path(out,'enrichment_all_tests.csv'),row.names=FALSE)
write.csv(hits,file.path(out,'enrichment_table.csv'),row.names=FALSE)
write.csv(summary,file.path(out,'enrichment_summary_by_module_library.csv'),row.names=FALSE)
plot_top <- function(m,db){
  d <- head(hits[hits$module==m & hits$db==db,],10)
  if(!nrow(d)) return(ggplot()+annotate('text',x=0,y=0,label='No terms with overlapping genes')+theme_void()+labs(title=paste(m,db,sep=' — ')))
  d$plot_term <- factor(d$Term,levels=rev(d$Term)); d$strength <- -log10(pmax(d$Adjusted.P.value,.Machine$double.xmin))
  d$threshold <- ifelse(d$Adjusted.P.value<=.05,'FDR ≤ 0.05','FDR > 0.05')
  lab <- function(t) vapply(t,function(s)paste(strwrap(s,width=55),collapse='\n'),character(1))
  ggplot(d,aes(strength,plot_term))+geom_col(aes(fill=threshold),width=.7)+
    geom_text(aes(label=overlap_count),hjust=-.18,size=3.1)+
    geom_vline(xintercept=-log10(.05),linetype='dashed',colour='grey45',linewidth=.4)+
    scale_y_discrete(labels=lab)+ scale_x_continuous(expand=expansion(mult=c(0,.12)))+
    scale_fill_manual(values=c('FDR ≤ 0.05'=m,'FDR > 0.05'='grey73'),guide='none')+
    labs(title=paste0(tools::toTitleCase(m),' module — ',db),subtitle=paste0('Top ',nrow(d),' terms by adjusted P | Labels show overlap counts'),y=NULL,x=expression(-log[10]('BH-adjusted P')))+
    theme_bw(base_size=11)+theme(plot.title=element_text(face='bold'),panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),axis.text.y=element_text(size=9))
}
for(m in mods){
  for(db in libs) write_plot(plot_top(m,db),file.path(base_dirs[['plot']],paste0(m,'__',db)),10,7.2)
  cat('Enrichment plots finished:',m,'\n');flush.console()
}
x <- SetEnrichrTable(x,hits,wgcna_name=w)
x@misc[[w]]$functional_enrichment <- list(method='One-sided hypergeometric; per-module per-library BH, including zero hits',background='Network genes annotated in each library',libraries=libs,summary=summary,query_genes=query)
saveRDS(x,file.path(out,'MHb_Neuron_final.rds'),compress='gzip')
report <- c(paste('Modules:',paste(mods,collapse=', ')),sprintf('Networks plotted serially: %d. Each has 10 inner and 15 outer genes ordered by kME.',length(mods)),sprintf('Enrichment completed for %d module–library combinations using %d query genes per module; %d plots each in PDF and PNG.',nrow(summary),min(summary$input_genes),nrow(summary)),sprintf('Terms with overlap: %d; results with BH FDR <= 0.05: %d.',nrow(hits),sum(summary$terms_at_FDR_0.05)), 'Source: exact named Enrichr libraries, downloaded as GMT. Tests were local; no gene lists submitted to an external service. Background is network genes annotated in each library.', 'Final Seurat object retains module-analysis results and adds enrichment results. Grey was excluded throughout.')
writeLines(report,file.path(out,'stage_summary.txt')); writeLines(report)
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
