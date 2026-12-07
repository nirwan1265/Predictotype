\name{gp_select_gwas}
\alias{gp_select_gwas}
\title{Genomic Prediction: select_gwas}
\description{Genomic Prediction: select_gwas with explicit genotype encoding and sample alignment.}
\usage{
gp_select_gwas (X_train, y_train, map, encoding = "dosage012", p_threshold = 0.05, n_pcs = 3L)
}
\arguments{
\item{X_train}{Raw training genotype matrix.}
\item{y_train}{Named training outcomes.}
\item{map}{Marker data frame with marker, chromosome and numeric position columns.}
\item{encoding}{Genotype encoding: dosage012, additive101, or binary01.}
\item{p_threshold}{Training GWAS screening p-value threshold.}
\item{n_pcs}{Number of training GWAS principal components.}
}
\details{Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.}
\value{A list containing data, preprocessing, split, model or experiment results as appropriate; inspect names() for components.}
