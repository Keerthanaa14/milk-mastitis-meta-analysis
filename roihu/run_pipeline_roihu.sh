#!/bin/bash
#SBATCH --job-name=meta_pipe
#SBATCH --account=project_2021180
#SBATCH --partition=small
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=meta_pipe_%j.out
# Code lives in the home directory ($PIPE); the run (config, data, results, logs) lives in scratch ($RUN).
# The whole workflow runs inside ONE Slurm allocation (the steps are light, so no job-per-rule is needed).
#
#   mkdir -p /scratch/project_2021180/meta/meta_run && cd /scratch/project_2021180/meta/meta_run   # sbatch writes its .out here
#   sbatch ~/meta_pipeline/roihu/run_pipeline_roihu.sh                                    # real data
#   sbatch --export=ALL,DRYRUN=1 ~/meta_pipeline/roihu/run_pipeline_roihu.sh              # only check the plan
#   sbatch --export=ALL,TEST=1   ~/meta_pipeline/roihu/run_pipeline_roihu.sh              # simulated test data
set -euo pipefail

ROOT=/scratch/project_2021180
PIPE=${PIPE:-$HOME/meta_pipeline}
RUN=${RUN:-$ROOT/meta/meta_run}
RLIB=$ROOT/meta_Rlib
SMK_ENV=$ROOT/snakemake_env
R_MODULE=${R_MODULE:-r-env}
PY_MODULE=${PY_MODULE:-}

[ -f "$PIPE/Snakefile" ] || { echo "pipeline code not found: $PIPE/Snakefile"; exit 1; }
module load "$R_MODULE"
[ -n "$PY_MODULE" ] && module load "$PY_MODULE"
export R_LIBS_USER=$RLIB
export R_LIBS=$RLIB
export PATH=$SMK_ENV/bin:$PATH
command -v snakemake >/dev/null || { echo "snakemake not found; run roihu/setup_roihu.sh first"; exit 1; }
Rscript -e 'for (p in c("metafor","edgeR","limma","DESeq2","ggplot2","pheatmap")) if (!requireNamespace(p, quietly=TRUE)) stop("missing R package: ", p)'

# run directory with its own editable copy of the config
mkdir -p "$RUN/config" "$RUN/data"
cd "$RUN"
[ -f config/config.yaml ] || cp "$PIPE/config/config.yaml" config/config.yaml
if [ "${TEST:-0}" = "1" ]; then
  python3 "$PIPE/scripts/simulate_test_data.py"        # writes tests/ and config/*.test.* in $RUN
  CONFIGFILE=config/config.test.yaml
else
  CONFIGFILE=config/config.yaml
  if [ ! -f config/studies.tsv ]; then
    cp "$PIPE/config/studies.roihu.template.tsv" config/studies.tsv
    echo "created $RUN/config/studies.tsv from the template: edit it (TODO rows, sample sheets), then rerun"; exit 1
  fi
fi

SMK="snakemake --snakefile $PIPE/Snakefile --directory $RUN --configfile $CONFIGFILE"
if [ "${DRYRUN:-0}" = "1" ]; then
  $SMK -n -p
else
  $SMK --cores "${SLURM_CPUS_PER_TASK:-4}" --rerun-incomplete --keep-going
fi
echo "pipeline finished; results in $RUN/results"
