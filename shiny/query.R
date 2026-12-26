# Run from GeneExplorer. Each cache stores gene-major sparse RNA counts.
.libPaths(c(file.path(Sys.getenv("LOCALAPPDATA"),"R/win-library/4.5"),
            .libPaths()))
library(ggplot2)
labels <- c("08"="Liver sn","09"="Liver sc","10"="Kidney sn","11"="Kidney sc","13"="Brain sn","16"="BAT sc")
groups <- c("Y-NCD","Y-HFD","O-NCD")
pal <- setNames(c("#352033","#ED6153","#AF7935"),groups)
read_index <- function(ids=names(labels)){
 setNames(lapply(ids,function(id){
  path <- paste0("cache/",id)
  a <- readRDS(paste0(path,".rds"))
  stopifnot(all(file.size(paste0(path,c(".i",".x")))==4*as.double(tail(a$p,1))),
            a$size==file.size(paste0("../OMIX016384-",id,".rds.gz")))
  a
 }),ids)
}
gene_counts <- function(a,id,gene){
 k <- which(toupper(a$genes)==toupper(trimws(gene)))
 if(length(k)>1) k <- which(a$genes==trimws(gene))
 if(length(k)!=1)return(NULL)
 getpart <- function(ext){
  f <- file(paste0("cache/",id,ext),"rb");on.exit(close(f))
  seek(f,where=4*as.double(a$p[k]),origin="start")
  readBin(f,integer(),a$p[k+1]-a$p[k],size=4)
 }
 x <- numeric(nrow(a$meta));x[getpart(".i")+1L] <- getpart(".x")
 list(gene=a$genes[k],x=x)
}
# One subset per dataset. Multiple cell types within a subset are pooled.
query <- function(idx,gene,ids=names(idx),types=NULL,min_cells=20){
 stopifnot(length(ids)>0,all(ids %in% names(idx)),length(gene)==1,nzchar(trimws(gene)),min_cells>=1)
 ss <- pp <- dd <- um <- list();notes <- character()
 for(id in unique(ids)){
  a <- idx[[id]];m <- a$meta;v <- gene_counts(a,id,gene)
  if(is.null(v)){notes <- c(notes,paste(id,"未找到唯一匹配基因，已跳过"));next}
  keep <- if(is.null(types)) rep(TRUE,nrow(m)) else m$CellType %in% types[[id]]
  if(!any(keep)){notes <- c(notes,paste(id,"无所选细胞，已跳过"));next}
  key <- if(is.null(types)) "All" else paste(sort(unique(m$CellType[keep])),collapse=" + ")
  base <- data.frame(id=paste0("OMIX016384-",id),dataset=unname(labels[id]),gene=v$gene,subset=key)
  repok <- id %in% c("08","10")
  x <- v$x;cp <- 1e4*x/m$lib
  um[[id]] <- data.frame(group=factor(m$group,groups),u=m$U1,w=m$U2,keep=keep,
                         expr=log1p(cp),type=m$CellType,raw=x,lib=m$lib,sample=as.character(m$orig.ident))
  p <- do.call(rbind,lapply(split(which(keep),as.character(m$orig.ident[keep])),function(j){
   stopifnot(length(unique(m$group[j]))==1)
   data.frame(base,sample=as.character(m$orig.ident[j[1]]),group=as.character(m$group[j[1]]),
     n=length(j),UMI=sum(x[j]),library=sum(m$lib[j]),CPM=1e6*sum(x[j])/sum(m$lib[j]),
     eligible=repok && length(j)>=min_cells)
  }))
  pp[[id]] <- p
  s <- do.call(rbind,lapply(groups,function(g){
   j <- which(keep & m$group==g);n <- length(j)
   data.frame(base,group=g,n=n,positive=sum(x[j]>0),meanCP10K=if(n)mean(cp[j]) else NA_real_,
      detected_pct=if(n)100*mean(x[j]>0) else NA_real_,composition_pct=100*n/sum(m$group==g),
      independent=repok)
  }))
  ss[[id]] <- s
  dd[[id]] <- do.call(rbind,lapply(list(c(2,1),c(3,1),c(2,3)),function(pair){
   i <- pair[1];j <- pair[2]
   vals <- function(g)log2(p$CPM[p$eligible & p$group==g]+1)
   u <- vals(groups[i]);b <- vals(groups[j])
   ok <- min(length(u),length(b))>=2
   pv <- if(ok)tryCatch(t.test(u,b)$p.value,error=function(e) NA_real_) else NA_real_
   data.frame(base,contrast=paste(groups[i],"vs",groups[j]),
    log2FC_CP10K=log2((s$meanCP10K[i]+0.01)/(s$meanCP10K[j]+0.01)),
    delta_detected_pp=s$detected_pct[i]-s$detected_pct[j],
    mice_A=length(u),mice_B=length(b),delta_mouse_logCPM=if(ok)mean(u)-mean(b) else NA_real_,
    P=pv,status=if(!repok)"pooled" else if(!ok)"too few mice" else if(is.na(pv))"no variance" else "Welch")
  }))
 }
 if(!length(ss))stop("未找到可用记录。请检查基因符号、组织和细胞类型。")
 bind <- function(l)do.call(rbind,unname(l))
 d <- bind(dd);d$BH <- p.adjust(d$P,"BH",n=sum(is.finite(d$P)))
 d$significance <- stars(d$BH)
 list(summary=bind(ss),samples=bind(pp),diff=d,umap=um,notes=notes,min_cells=min_cells)
}
style <- function()theme_minimal(base_size=12)+theme(panel.grid.minor=element_blank(),
 plot.title=element_text(face="bold",size=17,colour="#381C2E"),legend.position="top",
 strip.text=element_text(face="bold"),plot.caption=element_text(colour="#475569"),
 plot.margin=margin(14,18,12,12))
abundance <- function(q){
 s <- q$summary
 d <- do.call(rbind,lapply(c("meanCP10K","detected_pct","composition_pct"),function(k)
  data.frame(s,metric=k,value=s[[k]])))
 if(all(s$subset=="All"))d <- d[d$metric!="composition_pct",]
 d$metric <- factor(d$metric,c("meanCP10K","detected_pct","composition_pct"),
                    c("Mean RNA counts per 10,000","Detected cells / nuclei (%)","Selected cells / nuclei within group (%)"))
 d$dataset <- factor(d$dataset,unique(s$dataset));d$group <- factor(d$group,groups)
 marks <- vapply(levels(d$dataset),function(nm){
   a <- q$diff[q$diff$dataset==nm,]
   paste0(nm,"\n",if(all(a$status=="pooled"))"NT" else paste(a$significance,collapse=" / "))
 },character(1))
 ggplot(d,aes(dataset,value,fill=group))+geom_col(position=position_dodge(.8),width=.69,na.rm=TRUE)+
 scale_x_discrete(labels=marks)+facet_wrap(~metric,ncol=1,scales="free_y")+scale_fill_manual(values=pal)+
 scale_y_continuous(expand=expansion(mult=c(0,.12)))+
 labs(title=paste(s$gene[1]," |  Expression and abundance"),subtitle=paste(strwrap(paste(unique(paste(s$dataset,s$subset,sep=": ")),collapse="   "),width=92),collapse="\n"),
 x=NULL,y=NULL,fill=NULL,caption="Mouse expression only (BH):   HFD vs young   /   old vs young   /   HFD vs old     |     NT: not tested")+
 style()+theme(panel.grid.major.x=element_blank(),strip.text=element_text(hjust=0))
}
umap_plot <- function(q,id){
 d <- q$umap[[id]];stopifnot(!is.null(d))
 s <- q$summary[q$summary$dataset==labels[id],]
 pos <- d[d$keep & d$expr>0,];pos <- pos[order(pos$expr),]
 lim <- max(c(0.01,pos$expr));sz <- if(nrow(d)>50000).25 else .42
 ggplot(d,aes(u,w))+geom_point(size=sz,colour="#E1E6EC",stroke=0)+
 geom_point(data=d[d$keep & d$expr==0,],size=sz,colour="#B9C5D1",stroke=0)+
 geom_point(data=pos,aes(colour=expr),size=sz*1.7,stroke=0)+
 scale_colour_gradientn(colours=c("#FCAB64","#E74C41","#982C4E","#301729"),limits=c(0,lim))+
 facet_wrap(~group,nrow=1,drop=FALSE)+coord_equal()+
 labs(title=paste(s$gene[1]," | ",labels[id]," | ",s$subset[1]),
 subtitle=paste(sprintf("%s: %d / %d detected",s$group,s$positive,s$n),collapse="       "),
 x="UMAP 1",y="UMAP 2",colour="ln(1 + CP10K)",caption="Original embedding  /  Light grey: excluded   Blue-grey: zero   Colour: detected")+
 style()+theme(panel.grid=element_blank(),legend.position="bottom",axis.text=element_blank())
}
png_plot <- function(p,file,w,h){
 ragg::agg_png(file,width=w,height=h,units="in",res=170,background="white")
 on.exit(dev.off());print(p)
}
export_query <- function(q,out,violin=violin_data(q)){
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
 for(k in c("summary","samples","diff"))write.csv(q[[k]],file.path(out,paste0(k,".csv")),row.names=FALSE,na="")
 writeLines(c(paste("Minimum cells per mouse:",q$min_cells),q$notes),file.path(out,"settings.txt"))
 export_organs(q,out)
 export_violin(violin,out)
 png_plot(abundance(q),file.path(out,"abundance.png"),12,9)
 if(any(q$summary$independent))png_plot(mouse_plot(q),file.path(out,"mice.png"),10,5)
 for(id in names(q$umap)){
  png_plot(cluster_plot(q,id),file.path(out,paste0("CellTypes_",id,".png")),10,8)
  png_plot(cluster_plot(q,id,TRUE),file.path(out,paste0("CellTypes_groups_",id,".png")),13,7)
  png_plot(umap_plot(q,id),file.path(out,paste0("UMAP_",id,".png")),13,5.4)
 }
 writeLines(c(siglegend,"Group order on abundance chart: HFD vs young / old vs young / HFD vs old"),file.path(out,"legend.txt"))
 if(file.exists("README.md"))file.copy("README.md",file.path(out,"methods.md"),overwrite=TRUE)
}

source("figures.R",local=TRUE,encoding="UTF-8")
source("organs.R",local=TRUE,encoding="UTF-8")
source("violin.R",local=TRUE,encoding="UTF-8")

