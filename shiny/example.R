invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
source("query.R",encoding="UTF-8")
idx <- read_index()
# Change the gene here, or run Rscript example.R Apoe
args <- commandArgs(trailingOnly=TRUE)
gene <- if(length(args)) args[1] else "Lars2"
ids <- names(idx) # e.g. c("08","10","13")
types <- NULL     # whole tissue, or use the following named list:
# types <- list("08"="Kup","09"="Kup","10"="Mac1","11"="KRM","13"="Micro","16"=c("Mac1","Mac2"))
for(id in ids)stopifnot(identical(gene_counts(idx[[id]],id,"Lars2")$x,idx[[id]]$ref))
q <- query(idx,gene,ids,types,min_cells=20)
print(q$summary);print(q$diff);print(q$notes)
export_query(q,file.path("results",paste0(q$summary$gene[1],"_",format(Sys.time(),"%Y%m%d_%H%M%S"))))
