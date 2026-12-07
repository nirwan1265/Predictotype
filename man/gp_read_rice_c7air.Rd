\name{gp_read_rice_c7air}
\alias{gp_read_rice_c7air}
\title{Genomic Prediction: read_rice_c7air}
\description{Genomic Prediction: read_rice_c7air with explicit genotype encoding and sample alignment.}
\usage{
gp_read_rice_c7air (path)
}
\arguments{
\item{path}{Path to the input file.}
}
\details{Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.}
\value{A list containing data, preprocessing, split, model or experiment results as appropriate; inspect names() for components.}
