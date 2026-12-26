# Run from shiny/ after build.R, using a private temporary directory as the first argument.
invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
source("query.R",encoding="UTF-8")
d <- commandArgs(TRUE)[1]
dir.create(d,showWarnings=FALSE)
for(id in names(labels)){
 a <- read_index(id)[[id]]
 m <- a$meta
 z <- data.frame(g=match(m$group,groups)-1,t=m$CellType,l=m$lib,x=m$U1,y=m$U2,
                 rep=as.integer(factor(m$orig.ident)))
 write.csv(z,file.path(d,paste0(id,".csv")),row.names=FALSE)
 writeLines(a$genes,file.path(d,paste0(id,".txt")))
 writeBin(as.integer(a$p),file.path(d,paste0(id,".p")),endian="little")
}
