#!/bin/bash
# Runs sage_baseline.py on one point list and restarts the worker when a single point takes longer than LIMIT seconds
# (some Sage calls ignore the 60 s alarm); the stuck point is then recorded as timeout_hard and skipped.
# Usage, from the repository root: SAGE_PYTHON=/path/to/sage-venv/bin/python code/checks/sage_watchdog.sh IN.tsv OUT.tsv [LIMIT]
IN=$1; OUT=$2; LIMIT=${3:-180}
PY=${SAGE_PYTHON:-python3}
HERE=$(cd "$(dirname "$0")" && pwd)
while true; do
  nice -n 2 "$PY" "$HERE/sage_baseline.py" "$IN" "$OUT" 60 >> "$OUT.log" 2>&1 &
  PID=$!
  while kill -0 $PID 2>/dev/null; do
    sleep 10
    if [ -f "$OUT.current" ]; then
      age=$(( $(date +%s) - $(stat -c %Y "$OUT.current") ))
      if [ $age -gt $LIMIT ]; then kill -9 $PID; fi
    fi
  done
  [ -f "$OUT.current" ] || break      # finished normally
done
