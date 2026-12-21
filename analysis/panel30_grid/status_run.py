"""Read-only progress report; no AI or benchmark imports needed."""
import argparse
import collections
import csv
import fcntl
import json
import sqlite3
import time
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("--root", type=Path, default=Path.home() / "reruns/cirr-20261030")
parser.add_argument("--json", action="store_true")
args = parser.parse_args()
state_path = args.root / "pipeline_status.json"
state = json.loads(state_path.read_text()) if state_path.exists() else {"status": "not started"}
lock_path = args.root / '.pipeline.lock'
if state.get('status') == 'running' and lock_path.exists():
    with lock_path.open('r') as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            state['status'] = 'stopped (stale status file; supervisor lock is free)'
        except BlockingIOError:
            pass
progress = {}
for name, expected, filename in (("runtime", 108, "runtime_results.csv"), ("read_length", 189, "results.csv"),
                                  ("real_reads", 144, "results.csv"), ("panel30", 146160, "results.csv")):
    path = args.root / name / filename
    rows = list(csv.DictReader(path.open(newline=""))) if path.exists() else []
    progress[name] = {"done": len(rows), "total": expected,
                      "statuses": dict(collections.Counter(r.get("status") for r in rows)),
                      "methods": dict(collections.Counter(r.get("method") for r in rows))}
state["progress"] = progress
pool_path = args.root / 'pool.sqlite3'
if pool_path.exists():
    db = sqlite3.connect(pool_path.resolve().as_uri() + '?mode=ro', uri=True)
    try:
        db.execute('BEGIN')
        counts = dict(db.execute('SELECT state,count(*) FROM jobs GROUP BY state'))
        expired = db.execute("SELECT count(*) FROM jobs WHERE state='leased' AND expires<=?", (time.time(),)).fetchone()[0]
        panel = progress['panel30']
        panel['done'] = counts.get('done', 0)
        statuses, methods = collections.Counter(), collections.Counter()
        for (raw,) in db.execute("SELECT row_json FROM jobs WHERE state='done'"):
            row = json.loads(raw)
            statuses[row['status']] += 1
            methods[row['method']] += 1
        panel.update(statuses=dict(statuses), methods=dict(methods))
        state.update(phase='panel30 pool', status='all jobs returned; evidence review pending' if counts.get('done') == 146160 else 'awaiting or processing jobs',
                     pool={**counts, 'expired_leases': expired})
    finally:
        db.close()
elif (args.root / 'pool_handoff.json').exists():
    state.update(phase='panel30 pool', status='handed off; query coordinator for current progress',
                 pool_handoff=json.loads((args.root / 'pool_handoff.json').read_text()))
if args.json:
    print(json.dumps(state, indent=2))
else:
    print(f"{state.get('phase', 'pipeline')}: {state['status']}")
    for name, counts in progress.items():
        print(f"{name}: {counts['done']:,}/{counts['total']:,} {counts['statuses']}")
