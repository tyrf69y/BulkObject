\name{GetBulkData}
\alias{GetBulkData}
\title{Extract Data from a BulkObject}
\usage{
GetBulkData(object,
  data = c("fpkm", "count", "group", "survival", "phenotype"),
  drop_missing = TRUE)
}
\arguments{
  \item{object}{A \code{BulkObject}.}
  \item{data}{Character vector containing one or more of \code{"fpkm"},
  \code{"count"}, \code{"group"}, \code{"survival"}, and
  \code{"phenotype"}.}
  \item{drop_missing}{If \code{TRUE} (the default), retain only samples
  originally present in every selected dataset. If \code{FALSE}, retain
  absent samples as \code{NA}.}
}
\value{
A named list containing the selected datasets.
}
\description{
Extracts one or more datasets while keeping their sample order consistent.
}
\examples{
fpkm <- matrix(
  1:4,
  nrow = 2,
  dimnames = list(c("Gene1", "Gene2"), c("S1", "S2"))
)
group <- c(S1 = "Control")
object <- CreateBulkObject(fpkm = fpkm, group = group)
GetBulkData(object, c("fpkm", "group"))
GetBulkData(object, c("fpkm", "group"), drop_missing = FALSE)
}
