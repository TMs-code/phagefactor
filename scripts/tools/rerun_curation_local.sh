#!/usr/bin/env bash
# rerun_curation_local.sh — regression harness for curation-layer changes (no database, no GPU).
#
# Re-runs ONLY the cheap, deterministic steps on a copy of a finished run, with a chosen code tree:
#   02d --parse_only  (re-scores the existing per-DB FoldSeek m8 files: tiers, top-3, boosts)
#   03 compare  ->  04 curate  ->  05 build output
# and leaves the expensive steps (phold, FoldSeek search) untouched. Then diff the result against
# the frozen run with scripts/tools/compare_final_tables.py.
#
# usage: rerun_curation_local.sh <code_dir> <frozen_run_dir> <work_run_dir> [config.yaml]
#   code_dir        phageFACTor checkout to test (e.g. this worktree)
#   frozen_run_dir  a finished run (never modified; copied)
#   work_run_dir    scratch copy, overwritten
#   config.yaml     scientific config used by the frozen run (default: <code_dir>/config/config.yaml)
# SKIP_PARSE=1 starts at 03 (runs without per_db_hits/*.m8; FoldSeek scoring changes are then NOT exercised).
# Python: needs pandas/numpy/biopython/pyyaml (e.g. the pharokka tools env); set PYTHON=... to choose.
set -euo pipefail
CODE=$(realpath "$1"); SRC=$(realpath "$2"); WORK=$3; CFG=${4:-$CODE/config/config.yaml}
PY=${PYTHON:-python3}
rm -rf "$WORK"; mkdir -p "$WORK"; WORK=$(realpath "$WORK")
# copy everything except the per-gene raw hit cache (rebuilt by --parse_only) and Windows ADS junk
rsync -a --exclude 'raw_hits/' --exclude '*:Zone.Identifier' --exclude 'logs/' "$SRC/" "$WORK/"
mkdir -p "$WORK/logs"
# never compare against stale copies: the steps re-run here must recreate their outputs
rm -rf "$WORK/03_comparison" "$WORK/04_output"
export PHAGEFACTOR_RUN_DIR="$WORK" PHAGEFACTOR_PROJECT=$(dirname "$WORK") PHAGEFACTOR_CONFIG=$(realpath "$CFG")
export PHAGEFACTOR_HOME="$CODE"
cd "$PHAGEFACTOR_PROJECT"
run() { local s=$1; shift; echo "== $s"; "$PY" "$CODE/scripts/$s" "$@" > "$WORK/logs/${s%.py}.log" 2>&1 || {
          echo "FAILED: $s (see $WORK/logs/${s%.py}.log)"; tail -20 "$WORK/logs/${s%.py}.log"; exit 1; }; }
# genome-mode runs copied without the merged phold table: rebuild it (cheap, deterministic)
if [ ! -f "$WORK/01_phold/combined/phold_all.tsv" ] && [ -f "$CODE/scripts/01c_merge_phold.py" ]; then run 01c_merge_phold.py; fi
if [ "${SKIP_PARSE:-0}" = 1 ]; then echo "== 02d skipped (SKIP_PARSE=1: reuse best_hit/top3)"; else run 02d_foldseek_3di.py --parse_only; fi
run 03_compare_annotations.py
run 04_curate_annotations.py
run 05_build_output.py
echo "done: $WORK/04_output/final_annotations_table.csv"
