\name{SubsetBulkObject}
\alias{SubsetBulkObject}
\title{Subset a BulkObject}
\usage{
SubsetBulkObject(object, ..., .assay = NULL)
}
\arguments{
  \item{object}{A \code{BulkObject}.}
  \item{...}{Filtering conditions. Conditions separated by commas are
  combined with AND. A named condition such as
  \code{stage = c("T1", "T2")} retains either value.}
  \item{.assay}{Optional expression assay, either \code{"fpkm"} or
  \code{"count"}. By default, FPKM is used when available; otherwise count.}
}
\value{
A filtered \code{BulkObject}.
}
\description{
Filters samples using columns from group, phenotype, or survival data, or
using gene expression. The complete object is filtered to the same samples
in the same order.
}
\examples{
fpkm <- matrix(
  c(1, 5, 10),
  nrow = 1,
  dimnames = list("EGFR", c("S1", "S2", "S3"))
)
group_data <- data.frame(
  group = c("control", "Tumor", "ccRCC"),
  row.names = c("S1", "S2", "S3")
)
phenotype <- data.frame(
  stage = c("T1", "T2", "T3"),
  row.names = c("S1", "S2", "S3")
)
object <- CreateBulkObject(
  fpkm = fpkm,
  group = group_data,
  phenotype = phenotype
)
SubsetBulkObject(object, group = c("control", "ccRCC"))
SubsetBulkObject(
  object,
  stage = c("T1", "T2"),
  EGFR > median(EGFR, na.rm = TRUE)
)
}
