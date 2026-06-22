#' Create a BulkObject
#'
#' Create a lightweight object containing FPKM, count, group, survival, and
#' phenotype data. Samples do not need to be present in every dataset. All
#' datasets are aligned using the union of their samples, and absent samples
#' are filled with \code{NA}. If group is supplied, samples are sorted by
#' group automatically.
#'
#' @param fpkm A matrix or data frame with genes in rows and samples in
#'   columns.
#' @param count A matrix or data frame with genes in rows and samples in
#'   columns.
#' @param group A named vector, a one-column data frame, or a one-column
#'   matrix. For a table, sample names must be row names.
#' @param survival A data frame or matrix with samples in rows. Sample names
#'   must be row names.
#' @param phenotype A data frame or matrix with samples in rows. Sample names
#'   must be row names.
#'
#' @return A \code{BulkObject}.
#' @export
#'
#' @examples
#' fpkm <- matrix(
#'   1:6,
#'   nrow = 2,
#'   dimnames = list(c("Gene1", "Gene2"), c("S1", "S2", "S3"))
#' )
#' group <- data.frame(
#'   group = c("Control", "Case"),
#'   row.names = c("S1", "S2")
#' )
#' object <- CreateBulkObject(fpkm = fpkm, group = group)
CreateBulkObject <- function(fpkm = NULL,
                             count = NULL,
                             group = NULL,
                             survival = NULL,
                             phenotype = NULL) {
  inputs <- list(fpkm, count, group, survival, phenotype)
  if (all(vapply(inputs, is.null, logical(1)))) {
    stop(
      paste(
        "At least one of fpkm, count, group, survival,",
        "or phenotype is required."
      ),
      call. = FALSE
    )
  }

  validate_expression(fpkm, "fpkm")
  validate_expression(count, "count")
  validate_metadata(survival, "survival")
  validate_metadata(phenotype, "phenotype")

  group_info <- prepare_group(group)
  group_samples <- group_info$samples

  all_samples <- unique(c(
    colnames(fpkm),
    colnames(count),
    group_samples,
    rownames(survival),
    rownames(phenotype)
  ))
  validate_sample_names(all_samples, "combined data")

  present <- list(
    fpkm = named_presence(all_samples, colnames(fpkm)),
    count = named_presence(all_samples, colnames(count)),
    group = named_presence(all_samples, group_samples),
    survival = named_presence(all_samples, rownames(survival)),
    phenotype = named_presence(all_samples, rownames(phenotype))
  )

  object <- list(
    fpkm = align_expression(fpkm, all_samples),
    count = align_expression(count, all_samples),
    group = align_group(group_info, all_samples),
    survival = align_metadata(survival, all_samples),
    phenotype = align_metadata(phenotype, all_samples),
    samples = all_samples,
    present = present
  )

  class(object) <- "BulkObject"

  # 有 group 时，创建后默认按 group 排序；group 缺失的样本放在最后。
  if (!is.null(group)) {
    object <- SortBulkObject(object, by = "group")
  }

  object
}
