\name{gp_read_tassel_traits}
\alias{gp_read_tassel_traits}
\title{Genomic Prediction: read_tassel_traits}
\description{Genomic Prediction: read_tassel_traits with explicit genotype encoding and sample alignment.}
\usage{
gp_read_tassel_traits (path, trait, missing_codes = -999)
}
\arguments{
\item{path}{Path to the input file.}
\item{trait}{Phenotype column name.}
\item{missing_codes}{Numeric genotype or phenotype missing sentinels, as applicable.}
}
\details{Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.}
\value{A list containing data, preprocessing, split, model or experiment results as appropriate; inspect names() for components.}
