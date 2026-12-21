#!/bin/bash
#SBATCH --account=PAS2942
#SBATCH --job-name=biomarker
#SBATCH --partition=nextgen
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=biomarker_%j.out
#SBATCH --error=biomarker_%j.err
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
module load miniconda3/24.1.2-py310
export PYTHONNOUSERSITE=1
export NUMBA_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export NUMBA_CACHE_DIR="${TMPDIR:-$PWD}/numba_$SLURM_JOB_ID"
mkdir -p "$NUMBA_CACHE_DIR"
clinical="${1:?Provide clinical table}"
rna="${2:?Provide RNA matrix or folder}"
shift 2
exec "$PWD/.env/bin/python" -u biomarker.py --clinical "$clinical" --rna "$rna" \
    --out "results_$SLURM_JOB_ID" --jobs "$SLURM_CPUS_PER_TASK" "$@"
