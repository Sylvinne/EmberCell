# Vectorised two-sided Welch tests. Input: gene x type x group x mouse.
d <- commandArgs(TRUE)[1]
for(id in c("08","10")){
 f <- file.path(d,paste0(id,".pb"))
 x <- readBin(f,"double",file.size(f)/8)
 x <- matrix(x,9)
 calc <- function(i){
  a <- x[(3*i-2):(3*i),,drop=FALSE];n <- colSums(is.finite(a));m <- colMeans(a,na.rm=TRUE)
  list(n=n,m=m,v=colSums((a-rep(m,each=3))^2,na.rm=TRUE)/(n-1)/n)
 }
 one <- function(i,j){
  a <- calc(i);b <- calc(j);se <- sqrt(a$v+b$v)
  df <- se^4/(a$v^2/(a$n-1)+b$v^2/(b$n-1))
  pv <- 2*pt(-abs(a$m-b$m)/se,df)
  pv[!is.finite(pv)|a$n<2|b$n<2|se<10*.Machine$double.eps*pmax(abs(a$m),abs(b$m))] <- -1
  pv
 }
 writeBin(as.vector(rbind(one(2,1),one(3,1),one(2,3))),file.path(d,paste0(id,".test")),size=4)
}
