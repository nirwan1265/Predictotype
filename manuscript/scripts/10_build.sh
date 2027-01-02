#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export LC_ALL=en_US.UTF-8
mkdir -p results/benchmark
Rscript scripts/08_render.R >results/benchmark/render.log
latexmk -pdf -interaction=nonstopmode -halt-on-error predictotype.tex
Rscript scripts/09_verify.R
