#' Sort Samples in a BulkObject
#'
#' Sort samples by group or by the expression of one gene. Every dataset in
#' the returned object is rearranged to the same sample order.
#'
#' @param object A \code{BulkObject}.
#' @param by Use \code{"group"} to sort by group, or supply a gene name.
#' @param assay Expression dataset used when \code{by} is a gene name. Must be
#'   \code{"fpkm"} or \code{"count"}.
#' @param decreasing Logical; sort in decreasing order?
#' @param group_order Optional character vector defining the desired group
#'   order, for example \code{c("Control", "Case")}.
#'
#' @return A reordered \code{BulkObject}. The original object is unchanged.
#' @export
#'
#' @examples
#' fpkm <- matrix(
#'   c(3, 1, 2),
#'   nrow = 1,
#'   dimnames = list("TP53", c("S1", "S2", "S3"))
#' )
#' group <- c(S1 = "Case", S2 = "Control", S3 = "Case")
#' object <- CreateBulkObject(fpkm = fpkm, group = group)
#' SortBulkObject(object, by = "TP53", decreasing = TRUE)
#' SortBulkObject(
#'   object,
#'   by = "group",
#'   group_order = c("Control", "Case")
#' )
SortBulkObject <- function(object,
                           by,
                           assay = "fpkm",
                           decreasing = FALSE,
                           group_order = NULL) {
  if (!inherits(object, "BulkObject")) {
    stop("object must be a BulkObject.", call. = FALSE)
  }
  if (length(by) != 1L || is.na(by)) {
    stop("by must be one group or gene name.", call. = FALSE)
  }

  if (identical(by, "group")) {
    if (is.null(object$group)) {
      stop("group data are not available.", call. = FALSE)
    }

    if (is.data.frame(object$group) || is.matrix(object$group)) {
      sort_value <- object$group[, 1L]
      names(sort_value) <- rownames(object$group)
    } else {
      sort_value <- object$group
    }

    if (!is.null(group_order)) {
      observed <- unique(as.character(sort_value[!is.na(sort_value)]))
      if (!all(observed %in% group_order)) {
        stop(
          "group_order must include every observed group.",
          call. = FALSE
        )
      }
      sort_value <- factor(sort_value, levels = group_order)
    }
  } else {
    if (!assay %in% c("fpkm", "count")) {
      stop("assay must be fpkm or count.", call. = FALSE)
    }
    if (is.null(object[[assay]])) {
      stop(assay, " data are not available.", call. = FALSE)
    }
    if (is.null(rownames(object[[assay]])) ||
        !by %in% rownames(object[[assay]])) {
      stop("Gene not found in ", assay, ": ", by, call. = FALSE)
    }
    sort_value <- object[[assay]][by, ]
  }

  new_order <- order(
    sort_value,
    decreasing = decreasing,
    na.last = TRUE
  )
  new_samples <- object$samples[new_order]

  for (data_name in c(
    "fpkm", "count", "group", "survival", "phenotype"
  )) {
    if (!is.null(object[[data_name]])) {
      object[[data_name]] <- subset_bulk_component(
        object[[data_name]],
        data_name,
        new_samples
      )
    }
  }

  object$samples <- new_samples
  object$present <- lapply(object$present, function(x) x[new_samples])
  object
}
