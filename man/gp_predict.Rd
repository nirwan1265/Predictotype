\name{gp_predict}
\alias{gp_predict}
\title{Predict Outcomes for New Genotypes}
\description{Predict Outcomes for New Genotypes with explicit genotype encoding and sample alignment.}
\usage{
gp_predict (object, X)
}
\arguments{
\item{object}{Result returned by gp_fit, including its live fitted backend model.}
\item{X}{Numeric sample-by-marker matrix with unique sample row names and marker column names. Raw missing values are allowed for preprocessing and tuning.}
}
\details{Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.}
\value{A numeric vector of predictions named by sample.}
