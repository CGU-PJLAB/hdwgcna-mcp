suppressPackageStartupMessages({library(Seurat);library(hdWGCNA);library(ggplot2)})
root <- normalizePath(commandArgs(TRUE)[1],mustWork=TRUE); setwd(root)
out <- 'network_construction'; w <- 'MHb-Neuron'; netdir <- file.path(out,'module_networks'); enrdir <- file.path(out,'enrichment')
for (d in c(netdir,enrdir,file.path(enrdir,c('plots','api_responses')))) dir.create(d,recursive=TRUE,showWarnings=FALSE)
write_csv <- function(d,f) write.csv(d,f,row.names=FALSE,na='')
cat('Reading saved module analysis\n'); x <- readRDS(file.path(out,'mhb_module_analysis.rds'))
mods <- GetModules(x,wgcna_name=w); active <- setdiff(levels(mods$module),'grey'); stopifnot(length(active)>0)
net <- GetNetworkData(x,wgcna_name=w); tf <- file.path(out,'TOM',basename(net$TOMFiles)); stopifnot(length(tf)==1,file.exists(tf))
order_genes <- read.csv(file.path(out,'tom_gene_order.csv'),stringsAsFactors=FALSE)$gene_name
stopifnot(setequal(order_genes,mods$gene_name)); ee <- new.env(); load(tf,envir=ee); TOM <- as.matrix(ee$consTomDS); rm(ee); dimnames(TOM) <- list(order_genes,order_genes)
palette <- c(green='#22854b',turquoise='#008880',yellow='#a97b00',blue='#2860b5',red='#bc3438',brown='#834c2c',black='#333842',magenta='#aa2886',pink='#cb5474')
col_for <- function(m) if (m %in% names(palette)) unname(palette[m]) else m
ranked <- setNames(lapply(active,function(m) {
 d <- mods[mods$module==m,c('gene_name','module',paste0('kME_',m))]; names(d)[3] <- 'kME'
 d <- d[order(-d$kME,d$gene_name),]; stopifnot(nrow(d)>=25L,all(is.finite(d$kME)))
 d$kME_rank <- seq_len(nrow(d)); d
}),active)
ring_pos <- function(n,r,phase=0) {
 a <- pi/2+phase-2*pi*(seq_len(n)-1)/n
 data.frame(x=r*cos(a),y=r*sin(a),h=ifelse(abs(cos(a))<.01,.5,ifelse(cos(a)>0,0,1)))
}
node_all <- edge_all <- list()
for (m in active) {
 cat('Starting network plot:',m,'\n')
 v <- head(ranked[[m]],25); v$ring <- factor(rep(c('Inner','Outer'),c(10,15)),levels=c('Inner','Outer'))
 v <- cbind(v,rbind(ring_pos(10,.52),ring_pos(15,1,pi/15))); v$label_x <- v$x+c(rep(.105,10),rep(.082,15))*ifelse(v$h==0,1,ifelse(v$h==1,-1,0)); v$label_y <- v$y+ifelse(v$h==.5,.077,0)
 d <- TOM[v$gene_name,v$gene_name]; ij <- which(upper.tri(d) & d>0,arr.ind=TRUE)
 ed <- data.frame(module=m,from=v$gene_name[ij[,1]],to=v$gene_name[ij[,2]],TOM=d[ij],x=v$x[ij[,1]],y=v$y[ij[,1]],xend=v$x[ij[,2]],yend=v$y[ij[,2]])
 ed <- ed[order(ed$TOM),]; color <- col_for(m)
 p <- ggplot()+geom_segment(data=ed,aes(x,y,xend=xend,yend=yend,alpha=TOM,linewidth=TOM),colour=color,lineend='round')+
   geom_point(data=v,aes(x,y,fill=ring,size=ring),shape=21,colour=color,stroke=.84)+
   geom_text(data=v,aes(label_x,label_y,label=gene_name,hjust=h,fontface=ring),size=3.65,colour='#232932')+
   scale_alpha_continuous(range=c(.025,.62),guide='none')+scale_linewidth_continuous(range=c(.17,1.05),guide='none')+
   scale_fill_manual(values=c(Inner=color,Outer='white'),guide='none')+scale_size_manual(values=c(Inner=4.0,Outer=3.2),guide='none')+
   scale_discrete_manual(aesthetics='fontface',values=c(Inner='bold',Outer='plain'),guide='none')+
   coord_equal(xlim=c(-1.48,1.48),ylim=c(-1.15,1.18),clip='off')+theme_void(base_size=13)+
   theme(plot.title=element_text(face='bold',colour=color,size=21),plot.subtitle=element_text(colour='#424952'),plot.caption=element_text(hjust=0,colour='#424952'),plot.margin=margin(20,25,20,25),plot.background=element_rect(fill='white',colour=NA))+
   labs(title=paste0(tools::toTitleCase(m),' module'),subtitle='10 inner genes (kME ranks 1–10) · 15 outer genes (ranks 11–25)',caption='Each line represents a positive TOM connection. Darker, thicker lines indicate stronger connections.')
 f <- file.path(netdir,paste0('module_',m))
 ggsave(paste0(f,'.pdf'),p,width=9.4,height=7.3,device=grDevices::cairo_pdf,bg='white')
 ggsave(paste0(f,'.png'),p,width=9.4,height=7.3,dpi=180,device=ragg::agg_png,bg='white')
 stopifnot(all(file.info(paste0(f,c('.pdf','.png')))$size>0))
 node_all[[m]] <- v[,c('module','gene_name','kME','kME_rank','ring','x','y')]; edge_all[[m]] <- ed[,c('module','from','to','TOM')]
 cat('Finished PDF and PNG:',m,'\n')
}
write_csv(do.call(rbind,node_all),file.path(netdir,'module_network_nodes.csv'))
write_csv(do.call(rbind,edge_all),file.path(netdir,'module_network_edges.csv')); rm(TOM,d); invisible(gc())
dbs <- c('GO_Biological_Process_2021','GO_Cellular_Component_2021','GO_Molecular_Function_2021','WikiPathways_2019_Mouse','KEGG_2019_Mouse')
inputs <- do.call(rbind,lapply(ranked,head,100)); write_csv(inputs,file.path(enrdir,'enrichment_input_genes.csv'))
api <- 'https://maayanlab.cloud/Enrichr'
request <- function(url,path,query=NULL,body=NULL) {
  res <- if (is.null(body)) httr::RETRY('GET',url,query=query,httr::timeout(45),times=5) else
    httr::RETRY('POST',url,body=body,encode='multipart',httr::timeout(45),times=5)
  httr::stop_for_status(res)
  text <- httr::content(res,as='text',encoding='UTF-8'); value <- jsonlite::fromJSON(text,simplifyVector=FALSE)
  writeLines(text,path,useBytes=TRUE); value
}
result <- status <- list()
for (m in active) {
 g <- head(ranked[[m]]$gene_name,100); cat('=== Enrichr',m,'input genes:',length(g),'===\n')
 list_response <- request(paste0(api,'/addList'),file.path(enrdir,'api_responses',paste0(m,'_addList.json')),
  body=list(list=paste(g,collapse='\n'),description=paste('MHb-Neuron',m,'module top kME genes')))
 stopifnot(!is.null(list_response$userListId))
 for (db in dbs) {
  cat('Enrichr:',m,db,'\n'); key <- paste(m,db,sep='__')
  response <- request(paste0(api,'/enrich'),file.path(enrdir,'api_responses',paste0(key,'.json')),query=list(userListId=list_response$userListId,backgroundType=db))
  stopifnot(db %in% names(response), is.list(response[[db]])); rows <- response[[db]]
  if (length(rows)) result[[key]] <- do.call(rbind,lapply(rows,function(a) {
    stopifnot(length(a)==9L,is.numeric(a[[3]]),is.numeric(a[[7]])); overlap <- as.character(unlist(a[[6]]))
    data.frame(Term=a[[2]],Rank=a[[1]],P.value=a[[3]],Adjusted.P.value=a[[7]],Odds.Ratio=a[[4]],Combined.Score=a[[5]],
              Genes=paste(overlap,collapse=';'),Overlap.Count=length(overlap),db=db,module=m,Input.Genes=length(g))
  }))
  status[[key]] <- data.frame(module=m,db=db,input_genes=length(g),terms_returned=length(rows),terms_plotted=min(10,length(rows)),terms_FDR_lt_0_05=if (length(rows)) sum(result[[key]]$Adjusted.P.value<.05,na.rm=TRUE) else 0L)
 }
}
tab <- do.call(rbind,result); st <- do.call(rbind,status); rownames(tab) <- rownames(st) <- NULL
stopifnot(nrow(st)==length(active)*length(dbs),all(is.finite(tab$Adjusted.P.value)),all(tab$Adjusted.P.value>=0 & tab$Adjusted.P.value<=1))
write_csv(tab,file.path(enrdir,'enrichment_results.csv')); write_csv(st,file.path(enrdir,'enrichment_summary.csv'))
x <- SetEnrichrTable(x,tab,wgcna_name=w)
x@misc[[w]]$module_enrichment_parameters <- list(service=api,databases=dbs,max_genes=100L,genes_ranked_by='kME',top_terms_plotted=10L,significance_display_cutoff=.05,inputs=inputs,summary=st)
all_plotted <- list(); all_pdf <- file.path(enrdir,'enrichment_plots.pdf'); grDevices::cairo_pdf(all_pdf,width=10.5,height=6.5,onefile=TRUE,bg='white')
for (i in seq_len(nrow(st))) {
 m <- st$module[i]; db <- st$db[i]; key <- paste(m,db,sep='__'); dx <- result[[key]]
 if (!is.null(dx) && nrow(dx)) {
   dx <- head(dx[order(dx$Adjusted.P.value,dx$P.value,dx$Rank,dx$Term),],10L)
   dx$Plot.Rank <- seq_len(nrow(dx)); all_plotted[[key]] <- dx
   wrap <- vapply(dx$Term,function(term) paste(strwrap(term,width=52),collapse='\n'),character(1))
   dx$display <- factor(seq_len(nrow(dx)),levels=rev(seq_len(nrow(dx)))); dx$logFDR <- -log10(pmax(dx$Adjusted.P.value,.Machine$double.xmin))
   p <- ggplot(dx,aes(logFDR,display))+geom_vline(xintercept=-log10(.05),colour='grey55',linetype='dashed')+
     geom_col(aes(fill=Adjusted.P.value < .05),width=.68)+scale_fill_manual(values=c('FALSE'='#c6cbd1','TRUE'=col_for(m)),guide='none')+
     scale_y_discrete(labels=function(i) wrap[as.integer(i)])+scale_x_continuous(expand=expansion(mult=c(0,.08)))+
     labs(x=expression(-log[10]~'(adjusted p-value)'),y=NULL,caption='Dashed line: FDR = 0.05. Grey bars did not pass this threshold.')
 } else p <- ggplot()+annotate('text',x=0,y=0,label='No terms returned by Enrichr.')+theme_void()
 p <- p+theme_bw(base_size=12)+theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),plot.title=element_text(face='bold',colour=col_for(m)),plot.margin=margin(12,19,12,12),legend.position='none')+
   labs(title=paste(tools::toTitleCase(m),'module —',gsub('_',' ',db)),subtitle=sprintf('Top %s terms by adjusted p-value | %s input genes',st$terms_plotted[i],st$input_genes[i]))
 print(p); ggsave(file.path(enrdir,'plots',paste0(key,'.png')),p,width=10.5,height=6.5,dpi=150,device=ragg::agg_png,bg='white')
}
dev.off(); write_csv(do.call(rbind,all_plotted),file.path(enrdir,'enrichment_terms_plotted.csv'))
final <- file.path(out,'mhb_final_analysis.rds'); cat('Saving final Seurat object\n'); saveRDS(x,paste0(final,'.tmp')); stopifnot(file.rename(paste0(final,'.tmp'),final))
lines <- c('# Per-module networks and functional enrichment','',sprintf('- Completed %s modules, excluding unassigned grey: %s.',length(active),paste(active,collapse=', ')),
 '- Each network shows the 25 highest-kME genes: ranks 1–10 on the inner ring and ranks 11–25 on the outer ring. All positive undirected TOM links between plotted genes are shown, weighted by TOM.',
 sprintf('- Ran %s Enrichr module–database tests; submitted up to 100 genes per module by within-module kME, using the standard Enrichr service background. Returned %s terms in total; %s had adjusted p < 0.05 in their module–database result.',nrow(st),nrow(tab),sum(st$terms_FDR_lt_0_05)),
 paste('- Libraries:',paste(dbs,collapse=', ')),
 '- Plotted the top 10 results per module and database by adjusted p-value (or all available if fewer than 10), including nonsignificant results clearly distinguished from those with adjusted p < 0.05.',
 '- Files: `module_networks/`, `enrichment/enrichment_results.csv`, `enrichment/enrichment_summary.csv`, `enrichment/enrichment_plots.pdf`, `enrichment/plots/`, and `mhb_final_analysis.rds`.',
 '- The object retains previous module analysis and stores the Enrichr results under the active hdWGCNA experiment. No further analysis was run.')
writeLines(lines,file.path(out,'final_analysis_report.md')); writeLines(capture.output(sessionInfo()),file.path(out,'final_analysis_session_info.txt'))
cat(paste(lines,collapse='\n'),'\n')
