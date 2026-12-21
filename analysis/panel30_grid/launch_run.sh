#!/usr/bin/env bash
# Detach the frozen pipeline so terminal closure does not stop the run.
set -euo pipefail
run_root="${1:-$HOME/reruns/cirr-20261030}"
if [[ -e "$run_root/pool.sqlite3" || -e "$run_root/pool_handoff.json" ]]; then
    printf 'This run has a pool handoff. Use pool_worker.py; do not restart the standalone grid.\n' >&2
    exit 1
fi
python_bin="$HOME/.local/share/mamba/envs/genome/bin/python"
# The supervisor may receive resume fixes; scientific workers stay frozen and
# are hash-verified by the supervisor before any phase is started.
pipeline="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)/run_pipeline.py"
test -f "$pipeline"
setsid -f "$python_bin" -I "$pipeline" --root "$run_root" >> "$run_root/pipeline.log" 2>&1 < /dev/null
printf 'Launch requested. Check progress with status_run.py --root %s\n' "$run_root"
