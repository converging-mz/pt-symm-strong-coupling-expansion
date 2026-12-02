#!/bin/bash
#SBATCH --job-name=pt-sc-cache
#SBATCH --partition=cpu
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=128
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=24:00:00

set -euo pipefail

ORDER="${ORDER:?Set ORDER (e.g. ORDER=9)}"
REPO_DIR="${REPO_DIR:-$PWD}"
BUCKET_DIR="${BUCKET_DIR:-$REPO_DIR/work/order_${ORDER}_buckets}"
BUCKET_COUNT="${BUCKET_COUNT:-128}"
WORKERS="${WORKERS:-128}"
CHUNKS_PER_WORKER="${CHUNKS_PER_WORKER:-8}"
PYTHON_BIN="${PYTHON_BIN:-python3}"

srun --ntasks="$SLURM_NNODES" --ntasks-per-node=1 "$PYTHON_BIN" "$REPO_DIR/src/hpc_shardlog_runner.py" \
  build-cache \
  --order "$ORDER" \
  --bucket-dir "$BUCKET_DIR" \
  --bucket-count "$BUCKET_COUNT" \
  --workers "$WORKERS" \
  --chunks-per-worker "$CHUNKS_PER_WORKER"
