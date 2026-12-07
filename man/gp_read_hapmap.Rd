\name{gp_read_hapmap}
\alias{gp_read_hapmap}
\title{Genomic Prediction: read_hapmap}
\description{Genomic Prediction: read_hapmap with explicit genotype encoding and sample alignment.}
\usage{
gp_read_hapmap (path, invalid_calls = c("error", "drop_marker"))
}
\arguments{
\item{path}{Path to the input file.}
\item{invalid_calls}{Whether unsupported HapMap calls cause an error or audited marker exclusion.}
}
\details{Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.}
\value{A list containing data, preprocessing, split, model or experiment results as appropriate; inspect names() for components.}
