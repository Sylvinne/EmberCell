# EmberCell · 多器官基因表达图谱

[在线查询](https://sylvinne.github.io/EmberCell/) · [权利和引用说明](NOTICE.md) · [本地分析指南](shiny/README.md)

雄性小鼠的高脂饮食与自然衰老研究。基于 Ma 等的 [Nature Aging 论文](https://doi.org/10.1038/s43587-026-01285-x) 及 [NGDC OMIX016384](https://ngdc.cncb.ac.cn/omix/release/OMIX016384) 独立计算。仅供学术研究。公开可见，未授予额外复用许可。

## 在线版

使用支持 DecompressionStream 的现代浏览器，输入基因符号，按组织选细胞类型并导出 CSV。33,044 个基因是六份文件的并集。Y-NCD 和 Y-HFD 为 8 月龄，O-NCD 为 24 月龄。

|文件|材料|观察数|
|---|---|---:|
|08|肝脏单核|82,207|
|09|肝脏单细胞|18,993|
|10|肾脏单核|115,733|
|11|肾脏单细胞|6,811|
|13|脑单核，按原文方法归类|25,784|
|16|棕色脂肪单细胞|15,538|

- 每组至少 10 个细胞或核才显示表达量。均值含零，检出率按计数大于零计算。分布和小提琴图采用对数分箱近似。UMAP 分群以 148 × 148 栅格上 7 × 7 邻域的优势类型标注。表达图显示全组织 48 × 48 网格均值，邻域和网格都要求至少 10 个观察值。缺失基因不按零值处理。
- 仅 08 和 10 的组间比较有独立小鼠。按每只至少 20 核、每组至少两只对 log₂(CPM+1) 做 Welch 检验。当前选择内 BH 校正。细胞均值与小鼠均值是不同估计量。跨器官无已验证配对关系，未进行推断性检验。
- 所有计算在浏览器本地完成。GitHub Pages 提供静态文件，每次查询按需加载一个包含 64 个基因的数据块。未设置账号、分析追踪或上传端点。

## 本地 Shiny

自行从官方来源取得上述六个 OMIX016384-XX.rds.gz 文件，放在 shiny 目录的上一级。安装 R 4.5、Matrix、ggplot2、ggrepel、shiny、DT、ragg。进入 shiny 目录执行 Rscript launch.R。首次建索引需要较大可用内存和磁盘空间。该版本支持原始 UMAP 点、样本级统计和经核实的配对表。不要将原始数据、个人文件、缓存或本机结果提交到仓库。

## 汇总流程

tools 中的脚本记录了从已建立的本地索引到网页汇总的步骤。工作目录为 shiny，PRIVATE_STAGE 表示仓库以外的私有临时目录。需要安装 NumPy。请遵守 [权利与引用](NOTICE.md)。

```
Rscript ../tools/extract.R PRIVATE_STAGE
python ../tools/summarize.py PRIVATE_STAGE
Rscript ../tools/tests.R PRIVATE_STAGE
python ../tools/pack.py PRIVATE_STAGE ../docs/data
python ../tools/atlas.py PRIVATE_STAGE ../docs/data
python ../tools/pairs.py PRIVATE_STAGE ../docs/data
```

Pages 从 main 分支的 docs 目录提供服务。没有部署服务器端 R 进程。

## 浏览器本地精细模式

在已有本地 Shiny 缓存的电脑上，从 Shiny 工作目录运行 `Rscript ../tools/browser.R`，生成私有 .ec 文件。如果使用单独下载的 browser.R，请把命令中的路径换为它的位置。该文件含坐标、细胞注释、文库总量和样本名，不应公开。在网页左侧展开「本地精细模式」，选择 cache 中相同编号的 .ec、.i、.x 三个文件。可一次多选六套。刷新或断开后重新选择。仅连接本人有权限使用且与本站完全相同的数据版本。本站在浏览器内读取所选文件，不上传。仍会向 Pages 请求公开基因分块。若必须物理隔离，下载仓库后使用本地静态服务器提供 docs。

每份文件可多选细胞类型，分别成行。小提琴图默认与 Y-NCD 比较，也可选择任意实验组或已选的细胞行为参照。公开版使用分箱平滑与近似中位数，精细模式使用逐细胞核密度与真实中位数。KDE 采样网格、带宽和标注布局可能与 R 图略有差别。

同一行比较组别沿用小鼠 Welch 检验。同组同器官比较不同类型时，网站使用根据小鼠伪汇总值预计算的双侧配对 t 检验 P 值。只在 08、10 各自内部进行。每只每类至少 20 核，每组至少两只或两对。公开包不含小鼠级表达量。小提琴图单独对当前选择与参照的有效比较做 BH 校正，切换显示组不改变校正范围。无可靠配对时跨器官为 NT。确有凭据时可在 08 和 10 均已连接后，选择本地 UTF-8 CSV，标题为 sample,mouse，每行填一个 orig.ident 和经确认的动物编号。不能按后缀推断配对。

