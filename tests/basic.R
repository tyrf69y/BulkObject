library(BulkObject)

fpkm <- matrix(
  c(3, 1, 2, 10, 20, 30),
  nrow = 2,
  byrow = TRUE,
  dimnames = list(c("TP53", "EGFR"), c("S1", "S2", "S3"))
)

count <- matrix(
  c(20, 30, 40, 2, 3, 4),
  nrow = 2,
  byrow = TRUE,
  dimnames = list(c("TP53", "EGFR"), c("S2", "S3", "S4"))
)

group <- data.frame(
  group = c("Case", "Control", "Case"),
  row.names = c("S1", "S2", "S3"),
  stringsAsFactors = FALSE
)

survival <- data.frame(
  age = c(50, 60),
  row.names = c("S2", "S4")
)

phenotype <- data.frame(
  status = c("A", "B"),
  row.names = c("S3", "S5"),
  stringsAsFactors = FALSE
)

object <- CreateBulkObject(
  fpkm = fpkm,
  count = count,
  group = group,
  survival = survival,
  phenotype = phenotype
)

stopifnot(
  inherits(object, "BulkObject"),
  identical(object$samples, c("S1", "S3", "S2", "S4", "S5")),
  is.data.frame(object$group),
  identical(rownames(object$group), object$samples),
  identical(colnames(object$fpkm), object$samples),
  identical(colnames(object$count), object$samples),
  identical(rownames(object$survival), object$samples),
  identical(rownames(object$phenotype), object$samples),
  is.na(object$fpkm["TP53", "S4"]),
  is.na(object$group["S4", "group"]),
  identical(object$phenotype["S3", "status"], "A"),
  is.na(object$phenotype["S1", "status"])
)

complete <- GetBulkData(
  object,
  data = c("fpkm", "group")
)

stopifnot(
  identical(colnames(complete$fpkm), c("S1", "S3", "S2")),
  identical(rownames(complete$group), c("S1", "S3", "S2"))
)

survival_complete <- GetBulkData(
  object,
  data = c("fpkm", "survival")
)

stopifnot(
  identical(colnames(survival_complete$fpkm), "S2"),
  identical(rownames(survival_complete$survival), "S2")
)

with_missing <- GetBulkData(
  object,
  data = c("fpkm", "group"),
  drop_missing = FALSE
)

stopifnot(
  identical(colnames(with_missing$fpkm), object$samples),
  identical(rownames(with_missing$group), object$samples)
)

phenotype_complete <- GetBulkData(
  object,
  data = c("group", "phenotype")
)

stopifnot(
  identical(rownames(phenotype_complete$group), "S3"),
  identical(rownames(phenotype_complete$phenotype), "S3")
)

by_gene <- SortBulkObject(
  object,
  by = "TP53",
  assay = "fpkm",
  decreasing = TRUE
)

stopifnot(
  identical(by_gene$samples, c("S1", "S3", "S2", "S4", "S5")),
  identical(colnames(by_gene$fpkm), by_gene$samples),
  identical(colnames(by_gene$count), by_gene$samples),
  identical(rownames(by_gene$group), by_gene$samples),
  identical(rownames(by_gene$survival), by_gene$samples),
  identical(rownames(by_gene$phenotype), by_gene$samples)
)

by_group <- SortBulkObject(
  object,
  by = "group",
  group_order = c("Control", "Case")
)

stopifnot(
  identical(by_group$samples, c("S2", "S1", "S3", "S4", "S5"))
)

vector_group <- c(S1 = "Case", S2 = "Control")
vector_object <- CreateBulkObject(fpkm = fpkm, group = vector_group)
stopifnot(
  is.vector(vector_object$group),
  identical(names(vector_object$group), vector_object$samples),
  identical(vector_object$samples, c("S1", "S2", "S3"))
)

filtered <- SubsetBulkObject(
  object,
  group = c("Control", "Case")
)

stopifnot(
  identical(filtered$samples, c("S1", "S3", "S2")),
  identical(colnames(filtered$fpkm), filtered$samples),
  identical(colnames(filtered$count), filtered$samples),
  identical(rownames(filtered$group), filtered$samples),
  identical(rownames(filtered$survival), filtered$samples),
  identical(rownames(filtered$phenotype), filtered$samples)
)

control_only <- SubsetBulkObject(object, group = "Control")
stopifnot(
  identical(control_only$samples, "S2"),
  identical(rownames(control_only$group), "S2")
)

filter_fpkm <- matrix(
  c(2, 8, 12, 20),
  nrow = 1,
  dimnames = list("EGFR", c("P1", "P2", "P3", "P4"))
)

filter_group <- data.frame(
  group = c("control", "Tumor", "Tumor", "ccRCC"),
  row.names = c("P1", "P2", "P3", "P4"),
  stringsAsFactors = FALSE
)

filter_phenotype <- data.frame(
  stage = c("T1", "T1", "T2", "T3"),
  row.names = c("P1", "P2", "P3", "P4"),
  stringsAsFactors = FALSE
)

filter_survival <- data.frame(
  OS.time = c(50, 20, 60, 100),
  row.names = c("P1", "P2", "P3", "P4")
)

filter_object <- CreateBulkObject(
  fpkm = filter_fpkm,
  group = filter_group,
  phenotype = filter_phenotype,
  survival = filter_survival
)

multi_filter <- SubsetBulkObject(
  filter_object,
  group = c("control", "Tumor", "ccRCC"),
  stage = c("T1", "T2"),
  OS.time > 30,
  EGFR > median(EGFR, na.rm = TRUE)
)

stopifnot(
  identical(multi_filter$samples, "P3"),
  identical(colnames(multi_filter$fpkm), "P3"),
  identical(rownames(multi_filter$group), "P3"),
  identical(rownames(multi_filter$phenotype), "P3"),
  identical(rownames(multi_filter$survival), "P3")
)

clinical_create_error <- try(
  CreateBulkObject(clinical = filter_survival),
  silent = TRUE
)
clinical_get_error <- try(
  GetBulkData(filter_object, data = "clinical"),
  silent = TRUE
)

stopifnot(
  inherits(clinical_create_error, "try-error"),
  inherits(clinical_get_error, "try-error")
)

count_only <- CreateBulkObject(
  count = filter_fpkm,
  phenotype = filter_phenotype
)
count_filter <- SubsetBulkObject(
  count_only,
  stage = c("T2", "T3"),
  EGFR >= median(EGFR, na.rm = TRUE)
)

stopifnot(
  identical(count_filter$samples, c("P3", "P4")),
  identical(colnames(count_filter$count), count_filter$samples)
)
