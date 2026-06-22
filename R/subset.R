#' Subset a BulkObject
#'
#' Filter samples with simple named conditions or R expressions. Conditions
#' separated by commas are combined with AND. A named condition such as
#' \code{stage = c("T1", "T2")} means that stage must be one of those values.
#' Variables are searched in group, phenotype, survival, and then gene
#' expression. Gene expression uses FPKM when available, otherwise count.
#'
#' @param object A \code{BulkObject}.
#' @param ... Filtering conditions.
#' @param .assay Optional expression assay, either \code{"fpkm"} or
#'   \code{"count"}. By default, FPKM is used when available; otherwise count.
#'
#' @return A filtered \code{BulkObject}.
#' @export
#'
#' @examples
#' fpkm <- matrix(
#'   c(1, 5, 10),
#'   nrow = 1,
#'   dimnames = list("EGFR", c("S1", "S2", "S3"))
#' )
#' group_data <- data.frame(
#'   group = c("control", "Tumor", "ccRCC"),
#'   row.names = c("S1", "S2", "S3")
#' )
#' phenotype <- data.frame(
#'   stage = c("T1", "T2", "T3"),
#'   row.names = c("S1", "S2", "S3")
#' )
#' object <- CreateBulkObject(
#'   fpkm = fpkm,
#'   group = group_data,
#'   phenotype = phenotype
#' )
#' SubsetBulkObject(object, group = c("control", "ccRCC"))
#' SubsetBulkObject(
#'   object,
#'   stage = c("T1", "T2"),
#'   EGFR > median(EGFR, na.rm = TRUE)
#' )
SubsetBulkObject <- function(object, ..., .assay = NULL) {
  if (!inherits(object, "BulkObject")) {
    stop("object must be a BulkObject.", call. = FALSE)
  }

  conditions <- as.list(substitute(list(...)))[-1L]
  condition_names <- names(conditions)
  if (!length(conditions)) {
    stop("At least one filtering condition is required.", call. = FALSE)
  }
  if (is.null(condition_names)) {
    condition_names <- rep("", length(conditions))
  }

  assay <- choose_subset_assay(object, .assay)
  requested_names <- unique(c(
    condition_names[nzchar(condition_names)],
    unlist(
      lapply(
        conditions[!nzchar(condition_names)],
        all.vars
      ),
      use.names = FALSE
    )
  ))

  data_values <- lapply(requested_names, function(variable) {
    find_subset_variable(object, variable, assay)
  })
  names(data_values) <- requested_names

  data_environment <- list2env(
    data_values,
    parent = parent.frame()
  )

  keep <- rep(TRUE, length(object$samples))
  names(keep) <- object$samples

  for (index in seq_along(conditions)) {
    condition_name <- condition_names[index]

    if (nzchar(condition_name)) {
      selected_values <- eval(conditions[[index]], parent.frame())
      result <- data_values[[condition_name]] %in% selected_values
    } else {
      result <- eval(conditions[[index]], data_environment)
    }

    if (!is.logical(result) || length(result) != length(object$samples)) {
      stop(
        "Each filtering condition must return one logical value per sample.",
        call. = FALSE
      )
    }

    result[is.na(result)] <- FALSE
    keep <- keep & result
  }

  subset_bulk_object(object, object$samples[keep])
}
