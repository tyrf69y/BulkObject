#' Print a BulkObject
#'
#' @param x A \code{BulkObject}.
#' @param ... Additional arguments, currently unused.
#'
#' @return The object, invisibly.
#' @export
print.BulkObject <- function(x, ...) {
  available <- c("fpkm", "count", "group", "survival", "phenotype")
  available <- available[!vapply(x[available], is.null, logical(1))]

  cat("A BulkObject\n")
  cat("Samples:", length(x$samples), "\n")
  cat("Data:", paste(available, collapse = ", "), "\n")
  invisible(x)
}
