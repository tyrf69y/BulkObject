#' Extract Data from a BulkObject
#'
#' Extract one or more datasets while keeping their sample order consistent.
#'
#' @param object A \code{BulkObject}.
#' @param data Character vector containing one or more of \code{"fpkm"},
#'   \code{"count"}, \code{"group"}, \code{"survival"}, and
#'   \code{"phenotype"}.
#' @param drop_missing If \code{TRUE} (the default), retain only samples
#'   originally present in every selected dataset. If \code{FALSE}, retain
#'   absent samples as \code{NA}.
#'
#' @return A named list containing the selected datasets.
#' @export
#'
#' @examples
#' fpkm <- matrix(
#'   1:4,
#'   nrow = 2,
#'   dimnames = list(c("Gene1", "Gene2"), c("S1", "S2"))
#' )
#' group <- c(S1 = "Control")
#' object <- CreateBulkObject(fpkm = fpkm, group = group)
#' GetBulkData(object, c("fpkm", "group"))
#' GetBulkData(object, c("fpkm", "group"), drop_missing = FALSE)
GetBulkData <- function(object,
                        data = c(
                          "fpkm", "count", "group", "survival", "phenotype"
                        ),
                        drop_missing = TRUE) {
  if (!inherits(object, "BulkObject")) {
    stop("object must be a BulkObject.", call. = FALSE)
  }

  allowed <- c("fpkm", "count", "group", "survival", "phenotype")
  data <- unique(as.character(data))
  if (!length(data) || any(!data %in% allowed)) {
    stop(
      paste(
        "data must contain fpkm, count, group, survival,",
        "or phenotype."
      ),
      call. = FALSE
    )
  }

  unavailable <- data[vapply(object[data], is.null, logical(1))]
  if (length(unavailable)) {
    stop(
      "Data not available: ",
      paste(unavailable, collapse = ", "),
      call. = FALSE
    )
  }

  samples <- object$samples
  if (isTRUE(drop_missing)) {
    keep <- Reduce(`&`, object$present[data])
    samples <- samples[keep]
  }

  result <- lapply(data, function(data_name) {
    subset_bulk_component(object[[data_name]], data_name, samples)
  })
  names(result) <- data
  attr(result, "samples") <- samples
  result
}
