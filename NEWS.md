# BulkObject 0.5.0

- Renamed clinical data to survival across all public interfaces and object
  fields. The old clinical name is no longer supported.

# BulkObject 0.4.0

- `SubsetBulkObject()` supports combined conditions across sample metadata
  and gene expression.
- Named conditions support multiple allowed values.
- Gene filters use FPKM by default and fall back to count when FPKM is absent.

# BulkObject 0.3.0

- 新增 `SubsetBulkObject()`，支持同时筛选一个或多个 group。

# BulkObject 0.1.1

- `GetBulkData()` 现在默认去掉所选数据中缺失的样本。
- 设置 `drop_missing = FALSE` 可以保留缺失样本并以 `NA` 补齐。

# BulkObject 0.2.0

- 新增 phenotype 数据。
- 创建对象时使用所有数据的样本并集。
- 提供 group 时，创建对象后默认按 group 排序。
- 获取数据时默认使用所选变量的样本交集。

# BulkObject 0.1.0

- 创建 `BulkObject` 数据对象。
- 支持 FPKM、count、group 和 survival 数据。
- 支持缺失样本保留或删除。
- 支持按照 group 或基因表达量统一排序。
- 保持 group 的命名向量、数据框或矩阵输入格式。
