\name{SortBulkObject}
\alias{SortBulkObject}
\title{Sort Samples in a BulkObject}
\usage{
SortBulkObject(object, by, assay = "fpkm", decreasing = FALSE,
  group_order = NULL)
}
\arguments{
  \item{object}{A \code{BulkObject}.}
  \item{by}{Use \code{"group"} to sort by group, or supply a gene name.}
  \item{assay}{Expression dataset used when \code{by} is a gene name. Must be
  \code{"fpkm"} or \code{"count"}.}
  \item{decreasing}{Logical; sort in decreasing order?}
  \item{group_order}{Optional character vector defining the desired group
  order, for example \code{c("Control", "Case")}.}
}
\value{
A reordered \code{BulkObject}. The original object is unchanged.
}
\description{
Sorts samples by group or by the expression of one gene. Every dataset in
the returned object is rearranged to the same sample order.
}
\examples{
fpkm <- matrix(
  c(3, 1, 2),
  nrow = 1,
  dimnames = list("TP53", c("S1", "S2", "S3"))
)
group <- c(S1 = "Case", S2 = "Control", S3 = "Case")
object <- CreateBulkObject(fpkm = fpkm, group = group)
SortBulkObject(object, by = "TP53", decreasing = TRUE)
SortBulkObject(
  object,
  by = "group",
  group_order = c("Control", "Case")
)
}
