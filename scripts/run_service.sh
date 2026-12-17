#!/usr/bin/env bash
# Run a long step as a transient systemd --user service with capped memory, so that an
# out-of-memory event kills the step (and not the desktop session), and it can be resumed.
# Usage: scripts/run_service.sh <unit-name> <script.py> [args...]
set -euo pipefail
unit="$1"; shift
here="$(cd "$(dirname "$0")/.." && pwd)"
py="${SWOT_PYTHON:-python}"
data="${SWOT_COASTAL_DATA:-$here/data}"
mkdir -p "$data/logs"
systemd-run --user --unit="$unit" --collect \
  -p MemoryMax="${SWOT_MEMORY_MAX:-3G}" -p OOMScoreAdjust=900 \
  --setenv=SWOT_COASTAL_DATA="$data" --setenv=PYTHONUNBUFFERED=1 \
  --working-directory="$here" \
  -p StandardOutput=append:"$data/logs/$unit.log" -p StandardError=append:"$data/logs/$unit.log" \
  "$py" "$@"
echo "started $unit ; log: $data/logs/$unit.log"
