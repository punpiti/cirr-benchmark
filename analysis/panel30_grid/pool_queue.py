"""Transactional panel30 pull queue. Run RPC over SSH; no network listener.

The SQLite database is local to the always-on coordinator, never a synchronised folder.
Scientific workers remain in the original hash-verified snapshot.
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import sqlite3
import sys
import time
import uuid

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def ordered_pairs():
    # Do not preload this module in workers before their frozen data path is set.
    from panel30_species import ordered_pairs as pairs
    return pairs()

METHODS = ('ASEM', 'ASEM_Hybrid', 'SRSC', 'Pilon', 'MIA', 'NOVOPlasty', 'GetOrganelle')
KEYS = ('method', 'reference', 'target', 'depth', 'replicate')
LEASE_SECONDS = 240


def key(row):
    return json.dumps([row['method'], row['reference'], row['target'],
                       int(row['depth']), int(row['replicate'])], separators=(',', ':'))


def signature(root):
    return hashlib.sha256((root / 'snapshot.json').read_bytes()).hexdigest()


def verify_snapshot(root):
    metadata = json.loads((root / 'snapshot.json').read_text())
    for relative, digest in {**metadata['input_sha256'], **metadata['source_sha256']}.items():
        if hashlib.sha256((root / 'snapshot' / relative).read_bytes()).hexdigest() != digest:
            raise ValueError(f'snapshot mismatch: {relative}')
    return metadata


def checked_result(row, encoded):
    if row.get('status') not in {'completed', 'error', 'timeout', 'no_output'}:
        raise ValueError('invalid result status')
    blob = None
    if row['status'] == 'completed':
        for field in ('f1', 'identity_pct', 'recall', 'precision'):
            if not math.isfinite(float(row[field])):
                raise ValueError(f'invalid metric: {field}')
        if not 0 <= float(row['f1']) <= 1:
            raise ValueError('F1 outside [0,1]')
        blob = base64.b64decode(encoded, validate=True)
        contents = gzip.decompress(blob).decode()
        if not contents.startswith('>'):
            raise ValueError('invalid FASTA')
        sequence = ''.join(contents.splitlines()[1:])
        if hashlib.sha256(sequence.encode()).hexdigest() != row['theta_sha256']:
            raise ValueError('assembly SHA256 mismatch')
        if len(sequence) != int(row['theta_len']):
            raise ValueError('assembly length mismatch')
        expected = f"thetas/{row['method']}/{row['reference']}__{row['target']}__{int(row['depth'])}X__r{int(row['replicate'])}.fa.gz"
        if row['theta_fasta'] != expected:
            raise ValueError('unexpected assembly path')
    elif encoded:
        raise ValueError('assembly supplied for failed job')
    return blob


def connect(root, create=False):
    if not create and not (root / 'pool.sqlite3').is_file():
        raise ValueError('pool is not initialized at this root')
    db = sqlite3.connect(root / 'pool.sqlite3', timeout=60, isolation_level=None)
    db.execute('PRAGMA journal_mode=WAL')
    db.execute('PRAGMA synchronous=FULL')
    return db


def initialize(root):
    verify_snapshot(root)
    # Refuse migration while the old writer owns either lock.
    import fcntl
    locks = []
    for path in (root / '.pipeline.lock', root / 'panel30/.lock'):
        handle = path.open('a+')
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BaseException:
            handle.close()
            for previous in locks:
                previous.close()
            raise
        locks.append(handle)
    db = connect(root, create=True)
    db.execute('BEGIN IMMEDIATE')
    try:
        db.execute('CREATE TABLE IF NOT EXISTS meta (name TEXT PRIMARY KEY, value TEXT NOT NULL)')
        if db.execute('SELECT count(*) FROM meta').fetchone()[0]:
            raise ValueError('pool already initialized; do not import twice')
        db.execute('''CREATE TABLE jobs (id TEXT PRIMARY KEY, state TEXT NOT NULL DEFAULT 'pending',
                   owner TEXT, token TEXT, expires REAL, row_json TEXT, assembly BLOB)''')
        jobs = [(json.dumps([m, r, t, d, rep], separators=(',', ':')),)
                for d in range(1, 9) for rep in range(3) for r, t in ordered_pairs() for m in METHODS]
        db.executemany('INSERT INTO jobs(id) VALUES (?)', jobs)
        with (root / 'panel30/execution_contract.json').open() as handle:
            contract = json.load(handle)
        db.executemany('INSERT INTO meta VALUES (?,?)', [
            ('snapshot', signature(root)), ('contract', json.dumps(contract, sort_keys=True))])
        imported = 0
        seen = set()
        with (root / 'panel30/results.csv').open(newline='') as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            for row in reader:
                job_id = key(row)
                if job_id in seen:
                    raise ValueError('duplicate imported result')
                seen.add(job_id)
                encoded = base64.b64encode((root / 'panel30' / row['theta_fasta']).read_bytes()).decode() if row['status'] == 'completed' else ''
                blob = checked_result(row, encoded)
                changed = db.execute("UPDATE jobs SET state='done',row_json=?,assembly=? WHERE id=?",
                                     (json.dumps(row), blob, job_id)).rowcount
                if changed != 1:
                    raise ValueError('imported result outside grid')
                imported += 1
        db.execute('INSERT INTO meta VALUES (?,?)', ('fields', json.dumps(fields)))
        db.execute('COMMIT')
        return {'total': len(jobs), 'imported': imported}
    except BaseException:
        db.execute('ROLLBACK')
        raise
    finally:
        db.close()
        for handle in locks:
            handle.close()


def dispatch(db, request, now=None):
    now = time.time() if now is None else now
    db.execute('BEGIN IMMEDIATE')
    try:
        meta = dict(db.execute('SELECT name,value FROM meta'))
        op = request['op']
        if op != 'status':
            if request.get('snapshot') != meta['snapshot']:
                raise ValueError('worker snapshot differs from pool')
            if json.dumps(request.get('contract'), sort_keys=True) != meta['contract']:
                raise ValueError('worker source/input/environment contract differs from pool')
        if op == 'status':
            result = dict(db.execute('SELECT state,count(*) FROM jobs GROUP BY state'))
            result['expired'] = db.execute("SELECT count(*) FROM jobs WHERE state='leased' AND expires<=?", (now,)).fetchone()[0]
        elif op == 'claim':
            owner = request['owner']
            record = db.execute("SELECT id FROM jobs WHERE state='pending' OR (state='leased' AND expires<=?) ORDER BY rowid LIMIT 1", (now,)).fetchone()
            if record:
                job_id = record[0]
                token = uuid.uuid4().hex
                db.execute("UPDATE jobs SET state='leased',owner=?,token=?,expires=? WHERE id=?", (owner, token, now + LEASE_SECONDS, job_id))
                result = {'job': json.loads(job_id), 'token': token, 'lease_seconds': LEASE_SECONDS}
            else:
                result = {'job': None, 'finished': not db.execute("SELECT 1 FROM jobs WHERE state!='done' LIMIT 1").fetchone()}
        elif op in {'heartbeat', 'submit'}:
            job_id = json.dumps(request['job'], separators=(',', ':'))
            record = db.execute('SELECT state,token FROM jobs WHERE id=?', (job_id,)).fetchone()
            if not record or record[1] != request['token']:
                result = {'accepted': False, 'reason': 'lease replaced'}
            elif record[0] == 'done':
                result = {'accepted': True, 'already_done': True}
            elif op == 'heartbeat':
                db.execute('UPDATE jobs SET expires=? WHERE id=?', (now + LEASE_SECONDS, job_id))
                result = {'accepted': True}
            else:
                row = request['row']
                if key(row) != job_id or row['host'] != request['owner']:
                    raise ValueError('result does not match claimed job/host')
                blob = checked_result(row, request.get('assembly', ''))
                db.execute("UPDATE jobs SET state='done',row_json=?,assembly=?,expires=NULL WHERE id=?", (json.dumps(row), blob, job_id))
                result = {'accepted': True}
        else:
            raise ValueError('unknown operation')
        db.execute('COMMIT')
        return result
    except BaseException:
        db.execute('ROLLBACK')
        raise


def dispatch_batch(db, request, now=None):
    """Run several operations in one RPC (one SSH round trip).

    Shared identity fields (owner, snapshot, contract) are sent once and apply
    to every sub-request. Each sub-request is its own transaction with the
    same checks as a single call; a failure is reported in its slot and does
    not undo or block the others.
    """
    base = {k: request[k] for k in ('owner', 'snapshot', 'contract') if k in request}
    results = []
    for sub in request['requests']:
        try:
            results.append(dispatch(db, {**base, **sub}, now=now))
        except Exception as exc:  # reported per slot; the worker decides how to retry
            results.append({'error': f'{type(exc).__name__}: {exc}'[:500]})
    return {'results': results}


def export(root, output):
    """Export a consistent view; the SQLite database remains authoritative."""
    output.mkdir(parents=True, exist_ok=True)
    db = connect(root)
    db.execute('BEGIN')
    fields = json.loads(db.execute("SELECT value FROM meta WHERE name='fields'").fetchone()[0])
    temp = output / 'results.csv.tmp'
    count = 0
    with temp.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, extrasaction='ignore')
        writer.writeheader()
        for row_json, blob in db.execute("SELECT row_json,assembly FROM jobs WHERE state='done' ORDER BY rowid"):
            row = json.loads(row_json)
            if blob is not None:
                dest = output / row['theta_fasta']
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(blob)
            writer.writerow(row)
            count += 1
        import os
        handle.flush()
        os.fsync(handle.fileno())
    temp.replace(output / 'results.csv')
    db.execute('COMMIT')
    db.close()
    return {'exported': count, 'output': str(output)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True, type=Path)
    parser.add_argument('command', choices=('init', 'rpc', 'status', 'export'))
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.command == 'init':
        result = initialize(args.root)
    elif args.command == 'export':
        if not args.output or args.output.resolve() == (args.root / 'panel30').resolve():
            parser.error('export requires a separate --output directory')
        result = export(args.root, args.output)
    else:
        db = connect(args.root)
        try:
            request = json.load(sys.stdin) if args.command == 'rpc' else {'op': 'status'}
            result = dispatch_batch(db, request) if request.get('op') == 'batch' else dispatch(db, request)
        finally:
            db.close()
    print(json.dumps(result))


if __name__ == '__main__':
    main()
