options(warn=1)
suppressPackageStartupMessages({library(Seurat);library(hdWGCNA);library(ggplot2)})
base <- '/output/module_analysis'; out <- file.path(base,'module_networks')
dir.create(out,showWarnings=FALSE)
obj <- readRDS(file.path(base,'MHb_Neuron_module_analyzed.rds'))
modules <- GetModules(obj)
mods <- setdiff(levels(modules$module),'grey')
TOM <- GetTOM(obj)
stopifnot(identical(rownames(TOM),as.character(modules$gene_name)))
plot_list <- list(); manifest <- list(); nodes <- list(); edges <- list()
for (m in mods) {
  message('Starting ',m)
  d <- modules[modules$module==m,]
  d <- d[order(-d$assigned_module_kME,d$gene_name),]
  d <- head(d,25L)
  stopifnot(nrow(d)==25L, all(is.finite(d$assigned_module_kME)))
  angle <- c(pi/2-2*pi*(0:9)/10, pi/2+pi/15-2*pi*(0:14)/15)
  radius <- rep(c(.44,1),c(10,15))
  n <- data.frame(module=m,gene=d$gene_name,rank=seq_len(25),ring=rep(c('Inner','Outer'),c(10,15)),kME=d$assigned_module_kME,x=radius*cos(angle),y=radius*sin(angle),angle=angle)
  t <- TOM[n$gene,n$gene,drop=FALSE]
  ix <- which(upper.tri(t)&t>0,arr.ind=TRUE)
  e <- data.frame(module=m,from=n$gene[ix[,1]],to=n$gene[ix[,2]],TOM=t[ix],x=n$x[ix[,1]],y=n$y[ix[,1]],xe=n$x[ix[,2]],ye=n$y[ix[,2]])
  e <- e[order(e$TOM),]
  color <- unique(d$color)
  if (color=='yellow') color <- '#C79900'
  p <- ggplot() +
    geom_segment(data=e,aes(x,y,xend=xe,yend=ye,alpha=TOM,linewidth=TOM),color=color) +
    geom_point(data=n,aes(x,y,shape=ring),size=3.6,fill=color,color='grey15',stroke=.5) +
    scale_shape_manual(values=c(Inner=21,Outer=24),guide='none') +
    scale_alpha_continuous(range=c(.025,.58),guide='none') + scale_linewidth_continuous(range=c(.16,.65),guide='none') +
    coord_equal(xlim=c(-1.45,1.45),ylim=c(-1.27,1.31),expand=FALSE,clip='off') +
    labs(title=paste0(tools::toTitleCase(m),' module'),subtitle='10 inner hubs and 15 outer genes ranked by kME',caption='Edges: within-module signed TOM; stronger weights appear darker.') +
    theme_void(base_size=12)+theme(plot.title=element_text(face='bold',hjust=.5),plot.subtitle=element_text(hjust=.5,margin=margin(t=5)),plot.caption=element_text(hjust=.5,color='grey35'),plot.margin=margin(15,22,15,22))
  outer <- n[n$ring=='Outer',]; inner <- n[n$ring=='Inner',]
  outer$lx <- (1.072)*cos(outer$angle); outer$ly <- (1.072)*sin(outer$angle)
  outer$hj <- ifelse(abs(cos(outer$angle))<.18,.5,ifelse(cos(outer$angle)>0,0,1))
  inner$lx <- .355*cos(inner$angle); inner$ly <- .355*sin(inner$angle)
  p <- p+geom_text(data=outer,aes(lx,ly,label=gene,hjust=hj),size=3.05)+
    geom_text(data=inner,aes(lx,ly,label=gene),size=2.63,fontface='bold',check_overlap=FALSE)
  pdfpath <- file.path(out,paste0(m,'.pdf')); pngpath <- file.path(out,paste0(m,'.png'))
  ggsave(pdfpath,p,device=grDevices::cairo_pdf,width=8.5,height=7.5,bg='white')
  ggsave(pngpath,p,width=8.5,height=7.5,dpi=200,bg='white')
  stopifnot(all(file.info(c(pdfpath,pngpath))$size>0))
  manifest[[m]] <- data.frame(module=m,inner=10,outer=15,edges=nrow(e),pdf=basename(pdfpath),png=basename(pngpath))
  nodes[[m]] <- n; edges[[m]] <- e[,c('module','from','to','TOM')]
  message('Completed ',m)
}
stopifnot(length(manifest)==length(mods))
for (nm in c('manifest','nodes','edges')) write.table(do.call(rbind,get(nm)),file.path(out,paste0('module_network_',nm,'.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
