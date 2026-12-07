\name{gp_prepare}
\alias{gp_prepare}
\title{Genomic Prediction: prepare}
\description{Genomic Prediction: prepare with explicit genotype encoding and sample alignment.}
\usage{
gp_prepare (X, y, map = NULL, selection = c("all", "gwas"), encoding = "dosage012", train_fraction = 0.8,
    seed = 123L, groups = NULL, missing_codes = -9, max_missing = 0.2, min_maf = 0, p_threshold = 0.05,
    n_pcs = 3L)
}
\arguments{
\item{X}{Numeric sample-by-marker matrix with unique sample row names and marker column names. Raw missing values are allowed for preprocessing and tuning.}
\item{y}{Numeric phenotype vector named by sample ID.}
\item{map}{Marker data frame with marker, chromosome and numeric position columns.}
\item{selection}{Use all QC-passing markers or training-only GWAS-selected markers.}
\item{encoding}{Genotype encoding: dosage012, additive101, or binary01.}
\item{train_fraction}{Fraction of eligible samples assigned to outer training.}
\item{seed}{Integer random seed.}
\item{groups}{Optional named group labels. Groups remain together in outer splits and tuning folds.}
\item{missing_codes}{Numeric genotype or phenotype missing sentinels, as applicable.}
\item{max_missing}{Maximum training missing fraction per marker.}
\item{min_maf}{Minimum training minor allele frequency; use zero for binary01 DArT.}
\item{p_threshold}{Training GWAS screening p-value threshold.}
\item{n_pcs}{Number of training GWAS principal components.}
}
\details{Missing genotypes must be represented by NA or an explicitly documented sentinel. Means and marker QC are learned on training genotypes only. Do not use test outcomes for GWAS selection. Rice import reconciles complementary allele labels and audits ambiguous strands; external-panel harmonization requires additional care.}
\value{A list containing data, preprocessing, split, model or experiment results as appropriate; inspect names() for components.}
