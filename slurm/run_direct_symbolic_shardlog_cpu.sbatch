#!/bin/bash
#SBATCH --job-name=pt-sc-symbolic-d
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --cpus-per-task=1
#SBATCH --time=02:00:00

set -euo pipefail

ORDER="${ORDER:?Set ORDER (e.g. ORDER=9)}"
REPO_DIR="${REPO_DIR:-$PWD}"
BUCKET_DIR="${BUCKET_DIR:?Set BUCKET_DIR pointing to completed order bucket cache}"
WORK_DIR="${WORK_DIR:-$REPO_DIR/work/order_${ORDER}_chunks}"
RUN_DIR="${RUN_DIR:-$REPO_DIR/work/order_${ORDER}_symbolic_run}"
OUTPUT_JSON="${OUTPUT_JSON:-$REPO_DIR/massless_G123_order_${ORDER}_symbolic_D.json}"
CHUNK_COUNT="${CHUNK_COUNT:-19902}"
PYTHON_BIN="${PYTHON_BIN:-python3}"

"$PYTHON_BIN" "$REPO_DIR/src/hpc_shardlog_runner.py" prepare-chunks \
  --order "$ORDER" \
  --bucket-dir "$BUCKET_DIR" \
  --work-dir "$WORK_DIR" \
  --chunk-count "$CHUNK_COUNT"

srun --ntasks="$SLURM_NTASKS" "$PYTHON_BIN" "$REPO_DIR/src/hpc_shardlog_runner.py" run-worker \
  --order "$ORDER" \
  --work-dir "$WORK_DIR" \
  --run-dir "$RUN_DIR"

"$PYTHON_BIN" "$REPO_DIR/src/hpc_shardlog_runner.py" merge-shards \
  --work-dir "$WORK_DIR" \
  --run-dir "$RUN_DIR" \
  --output "$OUTPUT_JSON"
