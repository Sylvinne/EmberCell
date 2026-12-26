# From the local Shiny working directory. These companion files must remain private.
invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
source("query.R",encoding="UTF-8")
for(id in names(labels)){
 a <- read_index(id)[[id]]
 m <- a$meta
 dest <- file.path("cache",paste0(id,".ec"))
 stopifnot(all(is.finite(m$lib)),all(m$lib>0))
 con <- file(dest,"wt",encoding="UTF-8")
 writeLines(c("EmberCell-1",paste(a$genes,collapse="\t"),paste(a$p,collapse="\t")),con)
 write.table(data.frame(m$U1,m$U2,m$lib,match(m$group,groups)-1,m$CellType,m$orig.ident),
   con,sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE)
 close(con)
}
