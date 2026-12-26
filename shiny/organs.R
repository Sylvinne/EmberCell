# Organ comparisons are descriptive. Never combine sc and sn denominators.
organ_summary <- function(q){
 s <- q$summary
 s$organ <- sub(" .*","",s$dataset)
 s$assay <- ifelse(endsWith(s$dataset," sn"),"snRNA-seq","scRNA-seq")
 s$group <- factor(s$group,groups)
 s[order(s$assay,s$group,-s$meanCP10K),]
}
organ_pairs <- function(s){
 a <- s[s$n>0,c("gene","assay","group","organ","subset","n","meanCP10K","detected_pct")]
 p <- merge(a,a,by=c("gene","assay","group"),suffixes=c("_A","_B"))
 p <- p[p$organ_A<p$organ_B,]
 p$log2FC_A_B <- log2((p$meanCP10K_A+.01)/(p$meanCP10K_B+.01))
 p$delta_pct_points <- p$detected_pct_A-p$detected_pct_B
 p[,c("assay","group","organ_A","organ_B","log2FC_A_B","delta_pct_points","meanCP10K_A","meanCP10K_B","detected_pct_A","detected_pct_B","subset_A","subset_B","n_A","n_B","gene")]
}
organ_heat <- function(s,show=groups){
 a <- s[s$group %in% show,]
 a$row <- paste(a$organ,ifelse(a$subset=="All","",a$subset))
 a$row <- factor(a$row,levels=rev(unique(a$row[order(a$organ)])))
 peak <- max(c(0,log1p(s$meanCP10K)),na.rm=TRUE)
 z <- rbind(transform(a,metric="Mean CP10K",score=log1p(meanCP10K)/max(peak,1e-9),
             txt=ifelse(n==0,"NA",formatC(meanCP10K,digits=3,format="g"))),
            transform(a,metric="Detection (%)",score=detected_pct/100,
             txt=ifelse(n==0,"NA",sprintf("%.1f%%",detected_pct))))
 z$metric <- factor(z$metric,c("Mean CP10K","Detection (%)"))
 ggplot(z,aes(group,row))+
 geom_tile(aes(fill=score),width=.975,height=.94)+
 geom_text(aes(label=txt,colour=ifelse(score>.55,"white","#321c2a")),fontface="bold",size=3.8)+
 scale_colour_identity(na.value="#503c48")+scale_fill_gradientn(colours=c("#FFF1DE","#FFB28D","#D54640","#391B32"),
 limits=c(0,1),na.value="#E7E4E3",guide="none")+
 facet_grid(assay~metric,scales="free_y",space="free_y")+
 labs(title=paste(s$gene[1]," |  Organ expression"),subtitle="Mean expression and detection within each group   /   BAT = brown adipose tissue",
      caption="Mean: log1p colour scale, raw values shown     |     Detection: 0 to 100%     |     NA: no selected cells",x=NULL,y=NULL)+
 style()+theme(panel.grid=element_blank(),axis.text=element_text(colour="#341f2c"),strip.text.y=element_text(size=9))
}
organ_curves <- function(q,show=groups){
 s <- organ_summary(q)
 xmax <- max(.01,vapply(q$umap,function(d)max(d$expr[d$keep]),numeric(1)))
 grid <- seq(0,xmax,length.out=401)
 a <- s[s$group %in% show & s$n>0,]
 if(!nrow(a))return(ggplot()+theme_void()+labs(title="No selected cells in this group"))
 d <- do.call(rbind,lapply(seq_len(nrow(a)),function(i){
  u <- q$umap[[sub("OMIX016384-","",a$id[i])]]
  v <- sort(u$expr[u$keep & u$group==a$group[i]])
  data.frame(assay=a$assay[i],organ=a$organ[i],group=a$group[i],cut=grid,
             pct=100*(length(v)-findInterval(grid,v))/length(v))
 }))
 ggplot(d,aes(cut,pct,colour=organ))+
 scale_x_continuous(sec.axis=sec_axis(~expm1(.),name="Equivalent CP10K",breaks=c(0,1,3,10,30,100,300,1000)))+
 geom_line(linewidth=.85)+geom_point(data=d[d$cut==0,],size=2)+
 facet_grid(assay~group)+scale_y_continuous(limits=c(0,100))+
 scale_colour_manual(values=c(Liver="#CA4238",Kidney="#492241",Brain="#287B81",BAT="#AD721B"))+
 labs(title=paste(s$gene[1]," |  Expression distribution"),x="Threshold: ln(1 + CP10K)",y="Cells or nuclei above threshold (%)",
      colour=NULL,caption="At zero, the dot shows the detection rate. Only selected cells or nuclei are included.")+style()
}
export_organs <- function(q,out){
 s <- organ_summary(q)
 write.csv(organ_pairs(s),file.path(out,"organ_pairs.csv"),row.names=FALSE,na="")
 write.csv(s,file.path(out,"organ_summary.csv"),row.names=FALSE,na="")
 png_plot(organ_heat(s),file.path(out,"organ_heatmap.png"),11,6)
 png_plot(organ_curves(q),file.path(out,"organ_distribution.png"),11,6)
}
