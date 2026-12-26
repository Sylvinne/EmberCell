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

- 每组至少 10 个细胞或核才显示表达量。均值含零，检出率按计数大于零计算。分布和小提琴图采用对数分箱近似。UMAP 为作者坐标的 48 × 48 网格摘要，每格至少 10 个观察值。细胞类型图按优势类型标注，表达图显示全组织。缺失基因不按零值处理。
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
```

Pages 从 main 分支的 docs 目录提供服务。没有部署服务器端 R 进程。
