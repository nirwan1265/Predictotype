\name{gp_apply_preprocessor}
\alias{gp_apply_preprocessor}
\title{Genomic Prediction: apply_preprocessor}
\description{Genomic Prediction: apply_preprocessor with explicit genotype encoding and sample alignment.}
\usage{
gp_apply_preprocessor (X, preprocessor)
}
\arguments{
\item{X}{Numeric sample-by-marker matrix with unique sample row names and marker column names. Raw missing values are allowed for preprocessing and tuning.}
\item{preprocessor}{Object returned by gp_fit_preprocessor.}
}
\details{Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.}
\value{A list containing data, preprocessing, split, model or experiment results as appropriate; inspect names() for components.}
