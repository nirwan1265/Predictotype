\name{gp_split}
\alias{gp_split}
\title{Genomic Prediction: split}
\description{Genomic Prediction: split with explicit genotype encoding and sample alignment.}
\usage{
gp_split (X, y, train_fraction = 0.8, seed = 123L, groups = NULL, missing_codes = -9)
}
\arguments{
\item{X}{Numeric sample-by-marker matrix with unique sample row names and marker column names. Raw missing values are allowed for preprocessing and tuning.}
\item{y}{Numeric phenotype vector named by sample ID.}
\item{train_fraction}{Fraction of eligible samples assigned to outer training.}
\item{seed}{Integer random seed.}
\item{groups}{Optional named group labels. Groups remain together in outer splits and tuning folds.}
\item{missing_codes}{Numeric genotype or phenotype missing sentinels, as applicable.}
}
\details{Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.}
\value{A list containing data, preprocessing, split, model or experiment results as appropriate; inspect names() for components.}
