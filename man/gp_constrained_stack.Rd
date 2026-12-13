\name{gp_constrained_stack}
\alias{gp_constrained_stack}
\title{Combine out-of-fold genomic predictions}
\usage{
gp_constrained_stack(oof, y, target = NULL)
}
\arguments{
\item{oof}{Finite numeric matrix of source predictions, with unique sample row names and two to nine unique model column names. Each prediction must come from a fit that excluded that sample.}
\item{y}{Finite source outcomes named by sample ID.}
\item{target}{Optional finite numeric prediction matrix with distinct target IDs and the same model names.}
}
\description{Estimate nonnegative weights summing to one by minimizing squared error with a small numerical stabilization penalty. Align samples and models by name. Use \code{gp_benchmark(..., ensemble = TRUE)} to generate out-of-fold predictions automatically.}
\value{A list of named weights and optional target predictions.}
\examples{
x <- cbind(first = 1:4, second = 4:1)
rownames(x) <- letters[1:4]
gp_constrained_stack(x, x[,1])
}
