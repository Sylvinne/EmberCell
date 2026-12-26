# Each row represents one dataset and one selected population.
violin_choices <- function(q){
 unlist(lapply(names(q$umap),function(id){
  d <- q$umap[[id]]
  t <- sort(unique(as.character(d$type[d$keep])))
  setNames(paste0(id,"|",t),paste(id,labels[id],t,sep=" · "))
 }),use.names=TRUE)
}
violin_rows <- function(q,picks=NULL){
 if(length(picks)){
  picks <- intersect(picks,unname(violin_choices(q)))
  if(!length(picks))stop("请重新选择当前查询中的细胞类型。")
  ids <- substr(picks,1,2);types <- substring(picks,4)
 }else{
  ids <- names(q$umap);types <- q$summary$subset[match(labels[ids],q$summary$dataset)]
 }
 data.frame(id=ids,type=types,row=paste(labels[ids],types,sep=" / "),
  assay=ifelse(endsWith(labels[ids]," sn"),"snRNA-seq","scRNA-seq"))
}
violin_data <- function(q,picks=NULL,reference="Y-NCD",pairs=NULL){
 rows <- violin_rows(q,picks)
 if(!reference %in% c(groups,rows$row))stop("请重新选择参照。")
 if(!is.null(pairs)){
  if(!all(c("sample","mouse") %in% names(pairs))||anyNA(pairs[,c("sample","mouse")])||
     anyDuplicated(pairs$sample)||any(!nzchar(trimws(pairs$mouse)))||any(!nzchar(trimws(pairs$sample))))
    stop("配对文件需含 sample 和 mouse 两列，非空且 sample 唯一。")
  pairs$mouse <- trimws(pairs$mouse)
  a <- unique(q$samples[q$samples$dataset %in% labels[c("08","10")],c("sample","dataset","group")])
  a <- merge(a,pairs[,c("sample","mouse")],by="sample")
  if(anyDuplicated(a[c("mouse","dataset")])||anyDuplicated(unique(a[c("mouse","group")])$mouse))
   stop("同一只小鼠不能对应同一器官的多个样本或多个实验组。")
 }
 cells <- units <- list()
 for(i in seq_len(nrow(rows))){
  r <- rows[i,];d <- q$umap[[r$id]]
  j <- d$keep
  if(length(picks))j <- j & d$type==r$type
  cells[[i]] <- data.frame(r,group=d$group[j],expr=d$expr[j],row.names=NULL)
  units[[i]] <- do.call(rbind,lapply(split(which(j),as.character(d$sample[j])),function(k){
    sm <- as.character(d$sample[k[1]])
    data.frame(r,group=as.character(d$group[k[1]]),sample=sm,n=length(k),
     mouse=if(is.null(pairs))NA_character_ else pairs$mouse[match(sm,pairs$sample)],
     eligible=r$id %in% c("08","10") && length(k)>=q$min_cells,
     value=log2(1+1e6*sum(d$raw[k])/sum(d$lib[k])))
  }))
 }
 v <- do.call(rbind,cells);u <- do.call(rbind,units)
 tests <- do.call(rbind,lapply(seq_len(nrow(rows)),function(i)do.call(rbind,lapply(groups,function(g){
  r <- rows[i,];bygroup <- reference %in% groups
  rr <- if(bygroup)r$row else reference
  rg <- if(bygroup)reference else g
  a <- u[u$row==r$row & u$group==g & u$eligible,]
  b <- u[u$row==rr & u$group==rg & u$eligible,]
  status <- "Welch";pv <- NA_real_
  if(r$row==rr && g==rg)status <- "ref" else if(!bygroup && rows$assay[match(rr,rows$row)]!=r$assay)status <- "different assay" else if(!r$id %in% c("08","10") || !rows$id[match(rr,rows$row)] %in% c("08","10"))status <- "pooled" else {
   if(!bygroup){
    key <- if(r$row!=rr && r$id==rows$id[match(rr,rows$row)])"sample" else "mouse"
    shared <- na.omit(intersect(a[[key]],b[[key]]))
    a <- a[match(shared,a[[key]]),];b <- b[match(shared,b[[key]]),]
    status <- if(key=="mouse" && is.null(pairs))"pairing unknown" else "paired"
   }
   if(status!="pairing unknown"){
    if(min(nrow(a),nrow(b))<2)status <- "too few mice" else {
     pv <- tryCatch(t.test(a$value,b$value,paired=!bygroup)$p.value,error=function(e)NA_real_)
     if(!is.finite(pv))status <- "no variance"
    }
   }
  }
  values <- v$expr[v$row==r$row & v$group==g]
  data.frame(gene=q$summary$gene[1],r,group=g,reference=reference,n=length(values),
   median=if(length(values))median(values) else NA_real_,mice=nrow(a),ref_mice=nrow(b),
   status=status,P=pv)
 }))))
 tests$BH <- p.adjust(tests$P,"BH",n=sum(is.finite(tests$P)))
 tests$symbol <- ifelse(tests$status=="ref","ref",stars(tests$BH))
 list(v=v,units=u,tests=tests,ref=reference,rows=rows)
}
violin_plot <- function(obj,show=groups){
 v <- obj$v;t <- obj$tests
 v$row <- factor(v$row,rev(obj$rows$row));t$row <- factor(t$row,levels(v$row))
 t$group <- factor(t$group,groups)
 cap <- max(.5,v$expr)
 t <- t[t$group %in% show,];v <- v[v$group %in% show,]
 v$organ <- sub(" .*","",as.character(v$row))
 ok <- ave(v$expr,interaction(v$row,v$group,drop=TRUE),FUN=function(x)as.numeric(length(unique(x))>1))
 t$mark <- ifelse(t$n==0,"NA",t$symbol)
 ggplot(v,aes(expr,row))+
  geom_violin(data=v[ok==1,],aes(fill=organ,group=row),orientation="y",scale="width",trim=TRUE,
              colour=NA,alpha=.88,width=.88)+
  geom_point(data=t,aes(x=median,y=row),inherit.aes=FALSE,shape=21,size=2.3,stroke=.7,colour="#372032",fill="white",na.rm=TRUE)+
  geom_text(data=t,aes(x=cap*1.14,y=row,label=mark),inherit.aes=FALSE,size=3.4,fontface="bold",colour="#862C37")+
  facet_grid(assay~group,scales="free_y",space="free_y")+
  scale_x_continuous(limits=c(-.04*cap,1.25*cap),breaks=function(x){b<-pretty(c(0,cap),4);b[b>=0 & b<=cap]})+
  scale_fill_manual(values=c(Liver="#CA4238",Kidney="#492241",Brain="#287B81",BAT="#AD721B"),guide="none")+
  labs(title=paste(t$gene[1]," |  Cell-level expression"),subtitle=paste("Reference:",obj$ref,"   /   White dot: median including zeros   /   Width: relative density"),
   x="ln(1 + CP10K)",y=NULL,caption="Mouse-level BH tests   /   ref: reference    ns: not significant    NT: not tested    NA: no cells")+
  style()+theme(panel.grid.major.y=element_line(colour="#EFE5E2"),strip.text.y=element_text(size=9))
}
export_violin <- function(obj,out){
 png_plot(violin_plot(obj),file.path(out,"organ_violin.png"),12,max(5,2.6+.61*nrow(obj$rows)))
 write.csv(obj$tests,file.path(out,"violin_tests.csv"),row.names=FALSE,na="")
 write.csv(obj$units,file.path(out,"violin_samples.csv"),row.names=FALSE,na="")
}

