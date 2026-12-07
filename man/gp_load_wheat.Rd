\name{gp_load_wheat}
\alias{gp_load_wheat}
\title{Genomic Prediction: load_wheat}
\description{Genomic Prediction: load_wheat with explicit genotype encoding and sample alignment.}
\usage{
gp_load_wheat (environment = 1L)
}
\arguments{
\item{environment}{Wheat environment index, 1 through 4.}
}
\details{Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.}
\value{A list containing data, preprocessing, split, model or experiment results as appropriate; inspect names() for components.}
