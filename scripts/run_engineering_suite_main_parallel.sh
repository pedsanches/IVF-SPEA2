#!/usr/bin/env bash
set -uo pipefail

ROOT="/home/pedro/desenvolvimento/ivfspea2"
RUNNER="$ROOT/experiments/run_engineering_suite_rwmop.m"
PROCESSOR="$ROOT/experiments/process_engineering_suite.m"
LOG_DIR="$ROOT/logs"
mkdir -p "$LOG_DIR"
TS="$(date +%Y%m%d_%H%M%S)"

run_group() {
  local grp="$1"
  local log_file="$LOG_DIR/engineering_suite_main_${grp}_${TS}.log"

  ENG_SUITE_STAGE=MAIN \
  ENG_SUITE_GROUP="$grp" \
  ENG_SUITE_RUNS=60 \
  ENG_SUITE_RUNBASE=1 \
  ENG_SUITE_WORKERS=6 \
  matlab -batch "run('${RUNNER}')" > "$log_file" 2>&1
}

(run_group G1) & p1=$!
(run_group G2) & p2=$!
(run_group G3) & p3=$!

status=0
wait "$p1" || status=1
wait "$p2" || status=1
wait "$p3" || status=1

if [[ $status -ne 0 ]]; then
  exit 1
fi

ENG_SUITE_STAGE=MAIN ENG_SUITE_TARGET_RUNS=60 matlab -batch "run('${PROCESSOR}')"
