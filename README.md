# BulkObject

`BulkObject` 用于统一管理 bulk RNA 分析中的 FPKM、count、group、
survival 和 phenotype 数据。

不同数据可以包含不同样本。创建对象时使用所有数据的样本并集，缺失样本
自动补为 `NA`。如果提供了 `group`，创建后默认按 group 排序。

## 安装

在 R 中运行：

```r
install.packages(
  "E:/codex/Rstudy/BulkObject",
  repos = NULL,
  type = "source"
)
```

加载包：

```r
library(BulkObject)
```

## 创建对象

`fpkm` 和 `count` 的样本名放在列名中：

```r
fpkm <- matrix(
  1:6,
  nrow = 2,
  dimnames = list(c("Gene1", "Gene2"), c("S1", "S2", "S3"))
)
```

`group` 可以是一列数据框，样本名放在行名中：

```r
group <- data.frame(
  group = c("Control", "Case"),
  row.names = c("S1", "S2")
)

phenotype <- data.frame(
  response = c("Yes", "No"),
  row.names = c("S2", "S3")
)

obj <- CreateBulkObject(
  fpkm = fpkm,
  group = group,
  phenotype = phenotype
)

obj
obj$group
```

输入的 `group` 是数据框时，`obj$group` 仍是数据框；输入命名向量时，
输出仍是命名向量。

## 提取数据

默认使用所选变量的样本交集，去掉缺失样本：

```r
x <- GetBulkData(
  obj,
  data = c("fpkm", "group")
)
```

需要保留缺失样本时：

```r
x <- GetBulkData(
  obj,
  data = c("fpkm", "group"),
  drop_missing = FALSE
)
```

## 排序

按照基因表达量从高到低排序：

```r
obj2 <- SortBulkObject(
  obj,
  by = "Gene1",
  assay = "fpkm",
  decreasing = TRUE
)
```

按照指定的 group 顺序排序：

```r
obj2 <- SortBulkObject(
  obj,
  by = "group",
  group_order = c("Control", "Case")
)
```

排序后，FPKM、count、group 和 survival 的样本顺序会同时更新。

## 按 group 筛选

可以保留一个或多个分组：

```r
obj2 <- SubsetBulkObject(
  obj,
  group = c("control", "Tumor", "ccRCC")
)
```

## Combined filters

Named conditions accept one or more values. Conditions separated by commas
must all be satisfied:

```r
obj2 <- SubsetBulkObject(
  obj,
  group = c("control", "Tumor", "ccRCC"),
  stage = c("T1", "T2"),
  OS.time > 30
)
```

Genes can be used directly in expressions:

```r
obj2 <- SubsetBulkObject(
  obj,
  stage = c("T1", "T2"),
  EGFR > median(EGFR, na.rm = TRUE)
)
```

Variables are searched in group, phenotype, and survival data. Otherwise,
they are treated as genes. Gene filters use FPKM when available and
automatically use count when FPKM is absent. Use `.assay = "count"` to force
count data.

筛选后，FPKM、count、group、survival 和 phenotype 会同步保留这些
分组对应的样本。分组名称默认区分大小写。
