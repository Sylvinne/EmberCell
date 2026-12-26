invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
source("query.R",encoding="UTF-8")
if(!all(file.exists(paste0("cache/",names(labels),".rds"))))source("build.R")
shiny::runApp(".",host="127.0.0.1",launch.browser=TRUE)
