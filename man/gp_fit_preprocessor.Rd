\name{gp_fit_preprocessor}
\alias{gp_fit_preprocessor}
\title{Genomic Prediction: fit_preprocessor}
\description{Genomic Prediction: fit_preprocessor with explicit genotype encoding and sample alignment.}
\usage{
gp_fit_preprocessor (X_train, encoding = c("dosage012", "additive101", "binary01"), missing_codes = -9,
    max_missing = 0.2, min_maf = 0)
}
\arguments{
\item{X_train}{Raw training genotype matrix.}
\item{encoding}{Genotype encoding: dosage012, additive101, or binary01.}
\item{missing_codes}{Numeric genotype or phenotype missing sentinels, as applicable.}
\item{max_missing}{Maximum training missing fraction per marker.}
\item{min_maf}{Minimum training minor allele frequency; use zero for binary01 DArT.}
}
\details{Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.}
\value{A list containing data, preprocessing, split, model or experiment results as appropriate; inspect names() for components.}
