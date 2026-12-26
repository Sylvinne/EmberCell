# BH adjustment is across the estimable contrasts in one gene query.
stars <- function(x)ifelse(!is.finite(x),"NT",ifelse(x<1e-4,"****",
 ifelse(x<.001,"***",ifelse(x<.01,"**",ifelse(x<.05,"*","ns")))))
siglegend <- "Mouse Welch / BH:  * < 0.05    ** < 0.01    *** < 0.001    **** < 0.0001    ns: not significant    NT: not tested"
mouse_plot <- function(q){
 p <- subset(q$samples,dataset %in% labels[c("08","10")])
 if(!nrow(p))return(ggplot()+theme_void()+labs(title="No independent mouse IDs in this selection"))
 p$x <- match(p$group,groups);p$y <- log2(p$CPM+1)
 span <- max(1,diff(range(p$y)))
 b <- do.call(rbind,lapply(unique(p$dataset),function(nm){
   z <- q$diff[q$diff$dataset==nm,]
   stopifnot(identical(z$contrast,c("Y-HFD vs Y-NCD","O-NCD vs Y-NCD","Y-HFD vs O-NCD")))
   data.frame(dataset=nm,left=c(1,1,2),right=c(2,3,3),mark=z$significance,
              level=max(p$y[p$dataset==nm])+span*c(.14,.58,.36))
 }))
 ticks <- rbind(transform(b,at=left),transform(b,at=right))
 ggplot(p,aes(x,y))+
 geom_point(aes(colour=group,shape=eligible),position=position_jitter(width=.09,height=0,seed=30),size=3.6,stroke=1.2)+
 geom_segment(data=b,aes(x=left,xend=right,y=level,yend=level),inherit.aes=FALSE,colour="#583346")+
 geom_segment(data=ticks,aes(x=at,xend=at,y=level,yend=level-span*.04),inherit.aes=FALSE,colour="#583346")+
 geom_text(data=b,aes(x=(left+right)/2,y=level+.075*span,label=mark),inherit.aes=FALSE,fontface="bold",colour="#842D36")+
 facet_wrap(~dataset,nrow=1)+scale_colour_manual(values=pal,guide="none")+
 scale_shape_manual(values=c("TRUE"=16,"FALSE"=1),name="Included in test")+
 scale_x_continuous(breaks=1:3,labels=groups,limits=c(.6,3.4))+style()+
 labs(title=paste(q$summary$gene[1]," |  Mouse-level expression"),x=NULL,y="log2(pseudobulk CPM + 1)",
 subtitle=paste("One point per mouse with captured cells. Minimum for testing:",q$min_cells,"cells / nuclei."),caption=siglegend)
}
cluster_plot <- function(q,id,split=FALSE){
 d <- q$umap[[id]]
 d$type <- as.character(d$type)
 d$type[is.na(d$type)|d$type==""] <- "Unassigned"
 types <- sort(unique(d$type))
 colors <- setNames(grDevices::hcl.colors(length(types),"Dynamic")[order((seq_along(types)*.618034)%%1)],types)
 shown <- d[d$keep,]
 p <- ggplot(d,aes(u,w))+geom_point(size=.25,colour="#e7dedc",stroke=0)+
  geom_point(data=shown,aes(colour=type),size=if(split).44 else .52,stroke=0)+
  scale_colour_manual(values=colors)+coord_equal()+style()+
  theme(panel.grid=element_blank(),axis.text=element_blank(),legend.position="bottom")+
  labs(title=paste(labels[id]," |  Cell types"),subtitle=paste(length(unique(shown$type)),"annotated types in selection  / ",nrow(shown),"cells or nuclei"),
       x="UMAP 1",y="UMAP 2",colour=NULL,caption="Author annotations   /   Grey: outside selection")
 if(split)return(p+facet_wrap(~group,nrow=1,drop=FALSE)+guides(colour=guide_legend(ncol=4,byrow=TRUE,override.aes=list(size=3))))
 centers <- do.call(rbind,lapply(split.data.frame(shown,shown$type),function(z){
  z[which.min((z$u-median(z$u))^2+(z$w-median(z$w))^2),,drop=FALSE]
 }))
 p+ggrepel::geom_label_repel(data=centers,aes(label=type),seed=4,size=3.25,box.padding=.42,
  max.overlaps=Inf,min.segment.length=0,segment.color="#705762",fill="#fffaf5ed",colour="#331927")+
  guides(colour="none")
}
