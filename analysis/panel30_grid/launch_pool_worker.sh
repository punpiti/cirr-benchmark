#!/usr/bin/env bash
# Usage: bash launch_pool_worker.sh /local/path/worker.log <pool_worker.py arguments>
set -euo pipefail
worker_log="${1:?first argument must be the local worker log path}"
shift
python_bin="${POOL_PYTHON:-$HOME/.local/share/mamba/envs/genome/bin/python}"
worker_script="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/pool_worker.py"
mkdir -p -- "$(dirname -- "$worker_log")"
setsid -f "$python_bin" -I -B "$worker_script" "$@" >> "$worker_log" 2>&1 < /dev/null
printf 'Worker launch requested. Check %s and work-dir/worker_status.json.\n' "$worker_log"
