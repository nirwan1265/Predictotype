\name{gp_metrics}
\alias{gp_metrics}
\title{Genomic Prediction: metrics}
\description{Genomic Prediction: metrics with explicit genotype encoding and sample alignment.}
\usage{
gp_metrics (observed, predicted)
}
\arguments{
\item{observed}{Observed numeric outcomes.}
\item{predicted}{Predicted numeric outcomes.}
}
\details{Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.}
\value{A one-row data frame with n, correlation, rmse and mae.}
