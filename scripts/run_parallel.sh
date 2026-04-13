#!/bin/bash
# scripts/run_parallel.sh
# Run multiple RNA-seq QC pipelines in parallel
#
# Usage:
#   bash scripts/run_parallel.sh config/config_DLPFC.yaml config/config_PCC.yaml
#   bash scripts/run_parallel.sh config/config_*.yaml
#
# Options:
#   -j N    Max parallel jobs (default: number of configs or nproc, whichever is smaller)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
MAX_JOBS=""

# Parse options
while getopts "j:" opt; do
  case $opt in
    j) MAX_JOBS="$OPTARG" ;;
    *) echo "Usage: $0 [-j max_jobs] config1.yaml [config2.yaml ...]" >&2; exit 1 ;;
  esac
done
shift $((OPTIND - 1))

if [ $# -eq 0 ]; then
  echo "Error: No config files provided."
  echo "Usage: $0 [-j max_jobs] config1.yaml [config2.yaml ...]"
  echo "Example: $0 config/config_*.yaml"
  exit 1
fi

CONFIGS=("$@")
N_CONFIGS=${#CONFIGS[@]}

# Default max jobs
if [ -z "$MAX_JOBS" ]; then
  N_PROC=$(nproc 2>/dev/null || echo 4)
  MAX_JOBS=$(( N_CONFIGS < N_PROC ? N_CONFIGS : N_PROC ))
fi

echo "============================================"
echo "  RNA-seq QC — Parallel Runner"
echo "  Configs: ${N_CONFIGS}"
echo "  Max parallel jobs: ${MAX_JOBS}"
echo "============================================"

# Check if GNU parallel is available
if command -v parallel &>/dev/null; then
  echo "Using GNU parallel"
  printf '%s\n' "${CONFIGS[@]}" | \
    parallel -j "$MAX_JOBS" --bar --halt soon,fail=1 \
    "echo '[START] {}' && Rscript ${SCRIPT_DIR}/run_qc.R {} 2>&1 | tee {.}.log && echo '[DONE] {}'"
else
  echo "GNU parallel not found — using background jobs"
  PIDS=()
  RUNNING=0

  for cfg in "${CONFIGS[@]}"; do
    # Wait if at max capacity
    while [ "$RUNNING" -ge "$MAX_JOBS" ]; do
      wait -n 2>/dev/null || true
      RUNNING=$((RUNNING - 1))
    done

    LOG="${cfg%.yaml}.log"
    echo "[START] $cfg (log: $LOG)"
    Rscript "${SCRIPT_DIR}/run_qc.R" "$cfg" > "$LOG" 2>&1 &
    PIDS+=($!)
    RUNNING=$((RUNNING + 1))
  done

  # Wait for all remaining
  FAILED=0
  for pid in "${PIDS[@]}"; do
    if ! wait "$pid"; then
      FAILED=$((FAILED + 1))
    fi
  done

  echo "============================================"
  if [ "$FAILED" -eq 0 ]; then
    echo "  All ${N_CONFIGS} QC runs completed successfully"
  else
    echo "  WARNING: ${FAILED}/${N_CONFIGS} runs failed. Check logs."
    exit 1
  fi
fi
