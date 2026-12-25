# scAnnoCheck 0.2.0 | GSE164378 配对注释敏感性分析

输入来自 [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164378) 的 3′ 元数据和 GSM5008738 的 ADT 原始矩阵。见 [Hao 等的原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC8238499/) 中的 PBMC 实验设计。GEO time 为 0、2、7，论文图注标注第 0、3、7 天。保留原始编码，用“早期随访”表示 2，不推断准确采样日期。分析对象没有 RNA assay。

## 从公开数据重建 Seurat 对象

在 analysis/GSE164378 目录运行，使用 R 4.6.2、SeuratObject 5.4.0 测试。Seurat 接口不需要加载完整 Seurat 包。

```r
if (!requireNamespace("SeuratObject",quietly=TRUE)) install.packages("SeuratObject")
remotes::install_github("yihengp2/scAnnoCheck")
library(scAnnoCheck)
library(SeuratObject)
source("prepare.R")  # GEO download, about 1.47 GB
obj <- readRDS("data/obj.rds")
fit <- anno_seurat(obj,label="celltype.l1",sample="donor",group="time",
                   case=7,control=0,target="DC",candidates="pred",paired=TRUE)
print(fit)
anno_bounds(fit,c(83,84,597))
fit$plan
plot(fit,max_budget=597)
```

传入自己的 Seurat 时，将字段名换成对象元数据的列名。candidates 可传入多个替代标签列名。NULL 意味着所有标签都允许修改。paired=TRUE 要求每位供者在两次访视都有细胞，同一供者同一访视会合并。cap 按供者和访视单独限制。每个目标单独计算，多个最坏情景不一定能同时出现。每个细胞权重是组内供者数与该供者该次访视细胞数乘积的倒数。函数只读元数据，不修改对象。

## 完整重跑

```r
dir.create("data",showWarnings=FALSE)

# 若要从 GEO 重新获取原始数据并训练，改用下一行，下载约 1.47 GB
# source("prepare.R")
source("analyse.R")
source("verify_blocks.R")
source("figures.R",encoding="UTF-8")
```

默认在 results 覆盖同名文件。绘制中文需要中文字体，非 Windows 可用 Sys.setenv(SC_FONT="Noto Sans CJK SC") 指定已安装的字体。原始文件校验见 inputs.csv。所有条码唯一并完全匹配。ADT 原始列和与作者元数据总量相关 0.9991，只有 2536 个完全相同，中位差为 −22，原因未确认。对象中 geo_total 保留元数据值，归一化按矩阵列和重算。

## 模型与验证

以 celltype.l1 八类为参照，每次留出一位供者的所有访视，使用其他七人的作者标签训练多输出岭回归。输入为 228 个蛋白的 log1p(每细胞计数 / 总数 × 10000)，截距不惩罚，平方误差按训练细胞数取均值，岭系数 0.01，无调参。pred、second 为得分最高和次高的类型，分数不是概率。作者标签也参考蛋白信息。96.98% 是细胞加权的一致率，没有外部金标准。

主分析从作者标签出发，仅允许按 pred 切换。每项预算最多是目标类型归属不同的细胞数。两个时间点的样本比例先在供者内作差再取均值。16 项中整套替换方向一致，9 项在所有允许的逐细胞替换下方向不变。对每项枚举 16 份样本各选一套标签的 65536 种组合，共 1048576 次检查，全部符合对应预算的边界。这是可行方案下的计算核对，不能估计真实覆盖率。另从 pred 出发只允许次选标签，按实际分歧数给预算，作为候选集敏感性补充。无显著性检验或因果推断。

- contrasts.csv 包含两套差异、分歧数、最少修改、严格反向数、上下界、次选分析及供者方向一致数。除 minimum_pct 为百分数，其余效应和上下界为比例。Inf 为约束下无解。
- blocks.csv 为整份样本切换结果。changed 表示失去原方向的组合数，不是概率。block_minimum 是这种约束下最少需要改变的目标归属数量。
- labels.csv、counts.csv、paired.csv、plans.csv、curves.csv 分别保存逐细胞标签、样本计数、配对差异、一种最小方案和绘图数据。
- confusion.csv 与 agreement.csv 为模型和作者标签的对照。


