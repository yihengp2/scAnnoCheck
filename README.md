# scAnnoCheck 0.2.0

Estimate how many cell labels must change to erase or reverse a difference in mean sample proportions. Supports paired Seurat metadata, alternative annotation columns and per-sample edit caps.

```r
install.packages(c("remotes", "SeuratObject"))
remotes::install_github("yihengp2/scAnnoCheck")
library(scAnnoCheck)
# obj is a Seurat object with the metadata columns below
fit <- anno_seurat(obj, label="celltype.l1", sample="donor", group="time",
                   case=7, control=0, target="DC", candidates="pred", paired=TRUE)
anno_bounds(fit, c(0, 83, 84))
plot(fit, max_budget=597)
```

[Reproduce the GSE164378 analysis](analysis/GSE164378/README.md). The sensitivity bounds are conditional on the allowed label changes. They are not confidence intervals or estimates of annotation accuracy.

![GSE164378 paired contrasts](analysis/GSE164378/results/overview.png)

## 模拟验证


本地研究原型，R ≥ 4.1，核心算法无第三方依赖，Seurat 接口需要 SeuratObject。由每位患者的目标细胞比例计算病例组均值减对照组均值。每人一行，分母固定。使用源码压缩包时，在压缩包所在目录执行

```r
install.packages("scAnnoCheck_0.2.0.tar.gz", repos=NULL, type="source")
library(scAnnoCheck)
source(system.file("scripts","run.R",package="scAnnoCheck"), encoding="UTF-8")
```

运行脚本会在当前工作目录的 results 下写入或替换同名模拟结果。绘制中文图需中文字体。非 Windows 系统可先用 Sys.setenv(SC_FONT="Noto Sans CJK SC") 指定本机已有字体。直接使用源码时可在源码根目录执行 source("R/core.R")，无需安装即可使用三个函数。

## 四位患者示例

```r
d <- data.frame(sample=1:4, group=c("C","C","D","D"),
                total=c(1000,2000,1000,2000),observed=c(100,240,180,400))
d$loss <- d$observed
d$gain <- d$total-d$observed
x <- anno_check(d,case="D")
print(x)
x$plan
anno_bounds(x,159:161)
plot(x,max_budget=300)
anno_check(d,"D",cap=floor(0.02*d$total))
```

loss 和 gain 分别指允许改出和改入目标类型的细胞数。cap 是按行排列的每人最大改动数。budget 是整数上限，百分比预算可用 floor(x$total * 0.03)。effect、lower、upper 均为比例，乘 100 得百分点。minimum 表示让原严格方向不再成立的最小数，reversal 表示严格反向。无解为 Inf，原差异为零时二者分别为 0 和 NA。plan 的 change 表示目标数有符号变化，给出一种最小方案，不能据此判断具体哪个细胞错了。

## 从逐细胞注释生成计数

```r
d <- anno_counts(sample=c("A","A","B","B"),group=c("C","C","D","D"),
                 label=c("x","y","x","x"),target="x",
                 candidates=list(NULL,"x","y",NULL))
anno_check(d,case="D")
```

列表与细胞逐一对应，空元素锁定该细胞，省略整个列表代表所有细胞均可改动。保留原标签始终可行。每次改动成本相同，各细胞可独立改变。一个目标相对于所有其余标签，多个目标各自的极值未必能同时实现。未实现整群联动、配对推断、P 值或真实错误率估计。

## 复现与解读

- oracle.csv 使用种子 7103。500 个小案例逐一穷举各患者可行的净变动向量。对于给定净改动，互相抵消的改动只会浪费预算，因此净变动枚举足够。逐一核对上下界、最小数、反向数和最小方案。绝对容差 1e-12。
- simulations.csv 使用种子 20261224，500 个队列各 20 人，每人 500 至 3000 个细胞。两组目标比例中心分别为 0.12 和 0.16，logit 尺度加标准差 0.16 的正态波动。对照和病例的假阴性率分别为 10% 和 4%，假阳性率分别为 1% 和 4%。truth 指模拟标签得到的真实样本差异。minimum_primary 始终对应主情景。
- 主情景 Eligible 允许所有错误和约 8% 的正确标签改动。另比较全部可改、预算缩至四分之一、只允许约 20% 错误和 0.5% 正确标签改动。除缩减预算外，预算设为实际错误数。模拟借助已知真值构造约束，用于验证算法和演示假设失效。summary.csv 报告包含率和平均宽度。
- example_plan.csv、curve.csv 和 validation.png 对应第一个队列，four_samples.csv 对应四人算例。sensitivity.png 是包内 plot 方法绘图。图中上下界是可达极值，中间的每个实数未必可达。
- 若真实改动满足所有约束，真实样本差异必在边界内。这种条件性保证不涉及总体抽样置信度或真实数据的标签识别能力。


