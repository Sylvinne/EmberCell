library(Matrix)
dir.create("cache",showWarnings=FALSE)
build <- function(id){
 path <- paste0("../OMIX016384-",id,".rds.gz")
 prefix <- paste0("cache/",id)
 index <- paste0(prefix,".rds")
 if(file.exists(index) && identical(readRDS(index)$size,file.size(path)))return()
 message("Reading ",id," ",Sys.time())
 f <- gzcon(gzfile(path,"rb"))
 obj <- tryCatch(readRDS(f),finally=close(f))
 m <- attr(obj,"meta.data")
 mat <- attr(attr(obj,"assays")[["RNA"]],"counts")
 red <- attr(obj,"reductions")
 print(names(red))
 u <- attr(red[[match("umap",tolower(names(red)))]],"cell.embeddings")
 rm(obj,red);gc()
 stopifnot(inherits(mat,"dgCMatrix"),!anyDuplicated(rownames(mat)),!anyDuplicated(rownames(m)),setequal(colnames(mat),rownames(m)),setequal(rownames(u),rownames(m)),ncol(u)==2)
 m <- m[colnames(mat),]
 m$U1 <- u[rownames(m),1]; m$U2 <- u[rownames(m),2]
 m$lib <- Matrix::colSums(mat)
 stopifnot(all(m$lib>0),all(is.finite(m$U1+m$U2)),all(m$group %in% c("Y-NCD","Y-HFD","O-NCD")))
 print(table(m$group));print(range(m$lib-m$nCount_RNA))
 ref <- as.numeric(mat[match("Lars2",rownames(mat)),])
 a <- Matrix::t(mat);rm(mat);gc()
 for(k in c("i","x")){
  h <- file(paste0(prefix,".",k),"wb")
  v <- slot(a,k)
  for(j in seq(1,length(v),by=2000000)){
   z <- v[j:min(length(v),j+1999999)]
   stopifnot(all(z==as.integer(z)))
   writeBin(as.integer(z),h,size=4)
  }
  close(h)
 }
 saveRDS(list(meta=m,genes=colnames(a),p=a@p,size=file.size(path),ref=ref),index)
 message("Ready ",id," ",Sys.time())
}
for(id in c("11","16","13","09","08","10")){
 tryCatch(build(id),error=function(e)message(id," ERROR ",conditionMessage(e)))
 gc()
}
