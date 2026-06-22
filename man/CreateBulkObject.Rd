\name{CreateBulkObject}
\alias{CreateBulkObject}
\title{Create a BulkObject}
\usage{
CreateBulkObject(fpkm = NULL, count = NULL, group = NULL,
  survival = NULL, phenotype = NULL)
}
\arguments{
  \item{fpkm}{A matrix or data frame with genes in rows and samples in
  columns.}
  \item{count}{A matrix or data frame with genes in rows and samples in
  columns.}
  \item{group}{A named vector, a one-column data frame, or a one-column
  matrix. For a table, sample names must be row names.}
  \item{survival}{A data frame or matrix with samples in rows. Sample names
  must be row names.}
  \item{phenotype}{A data frame or matrix with samples in rows. Sample names
  must be row names.}
}
\value{
A \code{BulkObject}.
}
\description{
Creates a lightweight object containing FPKM, count, group, survival, and
phenotype data. Samples do not need to occur in every dataset. All datasets
are aligned using the union of their samples, and absent samples are filled
with \code{NA}. If group is supplied, samples are sorted by group
automatically.
}
\examples{
fpkm <- matrix(
  1:6,
  nrow = 2,
  dimnames = list(c("Gene1", "Gene2"), c("S1", "S2", "S3"))
)
group <- data.frame(
  group = c("Control", "Case"),
  row.names = c("S1", "S2")
)
object <- CreateBulkObject(fpkm = fpkm, group = group)
}
