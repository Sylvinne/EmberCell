source("query.R",local=TRUE,encoding="UTF-8")
library(shiny)
idx <- read_index()
gene_names <- sort(unique(unlist(lapply(idx,"[[","genes"))))
choices <- setNames(names(labels),c("08  肝脏 · 单核","09  肝脏 · 单细胞","10  肾脏 · 单核","11  肾脏 · 单细胞","13  脑 · 单核","16  棕色脂肪 · 单细胞"))
method <- function(title,...){
 tags$details(class="method",open=NA,tags$summary(paste("如何计算 ·",title)),lapply(list(...),tags$p))
}
key <- function()div(class="sigkey","BH 校正　* < 0.05　** < 0.01　*** < 0.001　**** < 0.0001　ns 未显著　NT 未检验")
ui <- fluidPage(title="EmberCell · 多组织表达图谱",
 tags$head(tags$link(rel="stylesheet",href="ember.css"),tags$link(rel="icon",href="ember.svg")),
 tags$header(tags$img(src="ember.svg",alt="EmberCell"),
   div(tags$strong("Ember",span("Cell")),tags$small("多组织基因表达图谱  /  OMIX016384")),
   div(class="cohorts",div(style="border-color:#ddbbd3",tags$b("Y-NCD"),"年轻普通饮食"),
    div(style="border-color:#ef6355",tags$b("Y-HFD"),"年轻高脂饮食"),
    div(style="border-color:#ecb669",tags$b("O-NCD"),"老年普通饮食"))),
 sidebarLayout(sidebarPanel(width=3,h4("查询条件"),
 selectizeInput("gene","小鼠基因符号",choices=NULL,options=list(placeholder="输入 Lars2、Apoe 等")),
 checkboxGroupInput("ids","组织与测序方式",choices=choices,selected=names(labels)),
 checkboxInput("filter","按组织指定细胞类型",FALSE),
 conditionalPanel("input.filter",p("每个组织可多选，所选类型合并统计。留空会跳过该组织。"),
 lapply(names(labels),function(id)selectizeInput(paste0("type",id),labels[id],choices=sort(unique(idx[[id]]$meta$CellType)),multiple=TRUE))),
 numericInput("minn","每只小鼠最低细胞数（统计检验）",20,min=1,step=1),
 actionButton("go","查询 / 更新图表",class="btn-primary btn-block"),
 actionButton("save","导出本次查询的全部 PNG 和 CSV"),textOutput("saved"),
 p(class="hint","更改条件后点击查询。导出内容以当前已显示的结果为准。")),
 mainPanel(width=9,textOutput("info"),
 tabsetPanel(
 tabPanel("表达与丰度",
 method("表达均值与比例","单个细胞或核的 CP10K = 目标基因 UMI ÷ 全部 RNA UMI × 10,000。按文件和组别取算术平均，包含零值。",
 "检出率 = 目标基因计数大于零的数量 ÷ 所选数量。筛选后显示组成比例 = 所选数量 ÷ 该组全部数量。两项均换算为百分比。",
 "横轴下方的符号仅对应独立小鼠表达检验，依次为高脂对年轻、老年对年轻、高脂对老年。比例未做检验。"),
 key(),plotOutput("bars",height="670px")),
 tabPanel("器官间对比",
 radioButtons("organGroup","实验组",choices=c("全部三组"="all",setNames(groups,groups)),selected="all",inline=TRUE),
 method("同组内的器官差异",
 "按测序方式分别比较。单核为肝、肾、脑，单细胞为肝、肾、棕色脂肪。筛选细胞类型后仅统计所选类型。热图左列显示平均 CP10K，按 ln(1 + 均值) 着色，右列显示检出率，色阶为 0 到 100%。灰色 NA 表示该组无所选细胞。",
 "分布曲线的横轴为 ln(1 + CP10K) 阈值，纵轴为超过该阈值的细胞或核百分比。最左端圆点是检出率。相同阈值下曲线越高，超过该表达水平的细胞比例越大。",
 "表中 log₂FC = log₂[(器官 A 均值 + 0.01) / (器官 B 均值 + 0.01)]，检出率差 = A − B，单位为百分点。组织组成、捕获效率与混样会影响比较，未确认跨器官个体配对，仅报告描述性差异。导出包含全部三组。"),
 h4("01　各器官表达与检出率"),plotOutput("organHeat",height="460px"),
 h4("02　表达水平分布"),plotOutput("organCurves",height="465px"),
 p(class="hint","曲线下轴是表达阈值 x，上轴为对应的 CP10K = exp(x) − 1。例如 x = 2 时，纵轴为 CP10K > 6.39 的比例。"),
 h4("03　不同器官与细胞类型的小提琴图"),
 selectizeInput("vtypes","选择细胞类型（可多选，每个类型单独成行）",choices=NULL,multiple=TRUE,options=list(placeholder="留空时按左侧查询范围，每份数据一行")),
 selectInput("vref","显著性参照",choices=groups,selected="Y-NCD"),
 method("小提琴与显著性","横轴是每个细胞或核的 ln(1 + CP10K)，越靠右表达越高。每行单独缩放宽度，越宽表示该水平越集中。白点是含零值的中位数，恒定值只绘点。切换上方实验组仅改变显示。",
 "选实验组为参照时，同一行与该组做双侧 Welch 检验。选细胞行为参照时，在同组内比较，按相同小鼠做双侧配对 t 检验。同一文件按样本编号配对，跨文件需要已核实的对应表。",
 "仅 08、10 的合格小鼠参与。对每只小鼠计算 log₂(1 + pseudobulk CPM)，至少两只或两对。所有三组内本次小提琴图的有效检验一起做 BH 校正。ref 为参照，NA 为没有细胞。"),
 tags$details(tags$summary("可选 · 已核实的跨器官小鼠配对"),p("仅适用于 08 肝和 10 肾。上传 CSV，sample 列为原始样本名，mouse 列为已确认的动物 ID。同一只动物须使用相同 ID，不能只凭编号后缀推断。"),
 fileInput("vmapping","配对 CSV",accept=".csv"),checkboxInput("vpaired","使用已核实的配对表",FALSE)),
 key(),uiOutput("vpanel"),DT::DTOutput("vstats"),
 h4("04　同组器官两两比较"),DT::DTOutput("organPairs")),
 tabPanel("小鼠表达",
 method("小鼠水平的三组比较","按 orig.ident 汇总所选细胞的 UMI。纵轴 = log₂(1 + 目标基因 UMI 总和 ÷ 全部 RNA UMI 总和 × 10⁶)。每只小鼠一个点，空心点不参与检验。",
 "仅 08 和 10 有独立小鼠。按当前最低细胞数筛选后，两组各至少 2 只才做双侧 Welch t 检验。括号使用本次单基因查询内所有有效比较的 BH 校正值。"),
 key(),plotOutput("mice",height="470px")),
 tabPanel("UMAP 分群",
 selectInput("view","组织与测序方式",choices=NULL),
 method("细胞分群与表达投影","按条码对齐作者已有的 UMAP 坐标与 CellType 注释。总图用每类最靠近两轴中位数的真实细胞定位标签，再避让文字。分组图沿用同一套颜色和坐标。筛选只会淡化其余细胞，不重新聚类。",
 "表达图按 ln(1 + CP10K) 着色，高表达点最后绘制。浅灰为未选，灰蓝为零。三组共用色标，不同文件的坐标与色标分别计算。"),
 h4("01　细胞类型总览"),plotOutput("clusters",height="595px"),
 h4("02　三组细胞分布"),plotOutput("splitmap",height="540px"),
 h4("03　目标基因表达"),plotOutput("map",height="460px")),
 tabPanel("组间差异",method("差异幅度与显著性",
 "每行以 A vs B 表示比较方向。log₂FC = log₂[(A 组平均 CP10K + 0.01) ÷ (B 组平均 CP10K + 0.01)]。检出率差为 A 减 B，单位是百分点。",
 "小鼠效应量为两组小鼠 log₂(CPM + 1) 均值之差。对小鼠做双侧 Welch t 检验，并在本次单基因查询中作 BH 校正。混样、合格小鼠不足或无法估计方差时不标星。"),
 key(),DT::DTOutput("diff")),
 tabPanel("分组统计",method("按组汇总",
 "每行对应一个文件的一个饮食年龄组。n 为所选细胞或核数量，positive 为目标基因 UMI > 0 的数量。meanCP10K 对所有所选细胞取均值，detected_pct = positive / n × 100。composition_pct 以该组全部细胞为分母。"),
 DT::DTOutput("summary")),
 tabPanel("样本明细",method("从细胞到样本",
 "按文件和 orig.ident 合并原始 RNA 计数。CPM = 目标基因 UMI 总和 / RNA 文库总量 × 10⁶。eligible 表示有独立小鼠编号且满足本次细胞数门槛。混样仍显示计数，未捕获所选类型的样本没有记录。"),
 DT::DTOutput("samples"))),
 p(class="hint","同一文件内比较三组。不同组织的细胞组成和测序方式会影响表达量。"))))
server <- function(input,output,session){
 updateSelectizeInput(session,"gene",choices=gene_names,selected="Lars2",server=TRUE)
 result <- reactiveVal();saved <- reactiveVal("")
 observeEvent(input$go,{
  req(input$gene)
  if(!length(input$ids)||!isTRUE(input$minn>=1)){showNotification("请至少选择一个组织，并设置有效细胞数。");return()}
  tt <- if(isTRUE(input$filter))setNames(lapply(input$ids,function(i)input[[paste0("type",i)]]),input$ids) else NULL
  q <- tryCatch(query(idx,input$gene,input$ids,tt,input$minn),error=function(e){showNotification(conditionMessage(e),type="error");NULL})
  if(!is.null(q)){
   result(q);saved("");ids <- names(q$umap)
   updateSelectInput(session,"view",choices=setNames(ids,labels[ids]),selected=ids[1])
  }
 },ignoreNULL=FALSE)
 observeEvent(input$gene,{if(is.null(result())&&input$gene=="Lars2"){
  result(query(idx,"Lars2"));updateSelectInput(session,"view",choices=choices,selected="08")
 }})
 output$info <- renderText({q<-req(result());paste(q$summary$gene[1]," · ",sum(q$summary$n)," cells / nuclei　",paste(q$notes,collapse="  "))})
 organGroup <- reactive({if(is.null(input$organGroup)||input$organGroup=="all")groups else input$organGroup})
 output$organHeat <- renderPlot({organ_heat(organ_summary(req(result())),organGroup())},res=94)
 output$organCurves <- renderPlot({organ_curves(req(result()),organGroup())},res=94)
 observeEvent(result(),{
  updateSelectizeInput(session,"vtypes",choices=violin_choices(result()),selected=character(0))
 })
 vpicks <- reactive(intersect(input$vtypes,unname(violin_choices(req(result())))))
 observe({
  rows <- violin_rows(req(result()),vpicks())$row
  ref <- isolate(input$vref)
  updateSelectInput(session,"vref",choices=list("同一行与实验组比较"=groups,"同组与细胞行比较"=rows),
    selected=if(length(ref)&&ref %in% c(groups,rows))ref else groups[1])
 })
 vo <- reactive({
  q <- req(result());p <- vpicks()
  ref <- input$vref
  if(!length(ref)||!ref %in% c(groups,violin_rows(q,p)$row))ref <- groups[1]
  tryCatch({
   mapping <- NULL
   if(isTRUE(input$vpaired)){
    if(is.null(input$vmapping))stop("请先上传配对表。")
    mapping <- read.csv(input$vmapping$datapath,colClasses="character",fileEncoding="UTF-8-BOM")
   }
   violin_data(q,p,ref,mapping)
  },error=function(e)validate(need(FALSE,conditionMessage(e))))
 })
 output$vpanel <- renderUI({plotOutput("vplot",height=paste0(max(390,210+54*nrow(vo()$rows)),"px"))})
 output$vplot <- renderPlot({violin_plot(vo(),organGroup())},res=95)
 output$vstats <- DT::renderDT({
   a <- vo()$tests
   a <- a[a$group %in% organGroup(),c("row","group","reference","symbol","BH","P","status","n","median","mice","ref_mice")]
   for(k in c("BH","P","median"))a[[k]] <- signif(a[[k]],4)
   DT::datatable(a,rownames=FALSE,options=list(pageLength=6,scrollX=TRUE,dom="tp"))
 })
 output$organPairs <- DT::renderDT({
  d <- organ_pairs(organ_summary(req(result())))
  d <- d[d$group %in% organGroup(),]
  validate(need(nrow(d)>0,"请在同一测序方式下选择至少两个有数据的器官。"))
  for(j in names(d))if(is.numeric(d[[j]]))d[[j]]<-signif(d[[j]],4)
  names(d)[1:10] <- c("测序方式","分组","器官 A","器官 B","log₂FC (A/B)","检出率差 (百分点)","A 均值","B 均值","A 检出率 (%)","B 检出率 (%)")
  DT::datatable(d,rownames=FALSE,options=list(scrollX=TRUE,pageLength=18,dom="t"))
 })
 output$bars <- renderPlot({abundance(req(result()))},res=100)
 output$mice <- renderPlot({mouse_plot(req(result()))},res=100)
 output$clusters <- renderPlot({q<-req(result());req(input$view %in% names(q$umap));cluster_plot(q,input$view)},res=100)
 output$splitmap <- renderPlot({q<-req(result());req(input$view %in% names(q$umap));cluster_plot(q,input$view,TRUE)},res=100)
 output$map <- renderPlot({q<-req(result());req(input$view %in% names(q$umap));umap_plot(q,input$view)},res=105)
 for(k in c("diff","samples","summary"))local({
  name <- k
  output[[name]] <- DT::renderDT({
   d <- req(result())[[name]]
   if(name=="diff")d <- d[,c("dataset","contrast","significance","BH","P",setdiff(names(d),c("dataset","contrast","significance","BH","P")))]
   for(j in names(d))if(is.numeric(d[[j]]))d[[j]]<-signif(d[[j]],4)
   DT::datatable(d,rownames=FALSE,options=list(scrollX=TRUE,pageLength=20))
  })
 })
 observeEvent(input$save,{
  q<-req(result())
  dest <- file.path("results",paste0(q$summary$gene[1],"_",format(Sys.time(),"%Y%m%d_%H%M%S")))
  withProgress(message="正在生成图表",value=.5,export_query(q,dest,vo()))
  saved(paste("已导出至",dest))
 })
 output$saved <- renderText(saved())
}
shinyApp(ui,server)
