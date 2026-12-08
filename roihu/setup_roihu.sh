#!/bin/bash
#SBATCH --job-name=meta_setup
#SBATCH --account=project_2021180
#SBATCH --partition=small
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=meta_setup_%j.out
# One-off setup on Roihu: R packages into a private library + Snakemake in a Python venv.
#   sbatch ~/meta_pipeline/roihu/setup_roihu.sh        (or run it with bash on an interactive node)
# If the module names below are wrong, find the right ones with:  module spider R ; module spider r-env
set -euo pipefail

ROOT=/scratch/project_2021180
RLIB=$ROOT/meta_Rlib
SMK_ENV=$ROOT/snakemake_env
R_MODULE=${R_MODULE:-r-env}          # change if `module spider` shows another name
PY_MODULE=${PY_MODULE:-}             # leave empty to use the default python3

module load "$R_MODULE"
[ -n "$PY_MODULE" ] && module load "$PY_MODULE"
command -v Rscript >/dev/null || { echo "Rscript not found after 'module load $R_MODULE'"; exit 1; }
command -v python3 >/dev/null || { echo "python3 not found"; exit 1; }
mkdir -p "$RLIB"

echo "== R packages into $RLIB =="
Rscript - <<RSCRIPT
lib <- "$RLIB"
.libPaths(c(lib, .libPaths()))
repos <- "https://cloud.r-project.org"
cran <- c("BiocManager", "metafor", "ggplot2", "pheatmap", "RColorBrewer", "Rtsne", "scales", "gridExtra")
need <- cran[!sapply(cran, requireNamespace, quietly = TRUE)]
if (length(need)) install.packages(need, lib = lib, repos = repos, Ncpus = 4)
bioc <- c("limma", "edgeR", "DESeq2", "SummarizedExperiment")
needb <- bioc[!sapply(bioc, requireNamespace, quietly = TRUE)]
if (length(needb)) BiocManager::install(needb, lib = lib, update = FALSE, ask = FALSE, Ncpus = 4)
ok <- sapply(c(cran[-1], bioc), requireNamespace, quietly = TRUE)
print(ok)
if (!all(ok)) quit(status = 1)
RSCRIPT

echo "== Snakemake into $SMK_ENV =="
if [ ! -x "$SMK_ENV/bin/snakemake" ]; then
  python3 -m venv "$SMK_ENV"
  "$SMK_ENV/bin/pip" install --upgrade pip
  "$SMK_ENV/bin/pip" install snakemake pandas numpy scipy
fi
"$SMK_ENV/bin/snakemake" --version
echo "setup finished"
