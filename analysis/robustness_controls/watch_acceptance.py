"""Check newly completed P8 stages; does not modify or restart method jobs."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);a=ap.parse_args()
    root=a.root;last_stage=None
    while True:
        status=json.loads((root/'status.json').read_text())
        stage=status['stage']
        try:os.kill(status['pid'],0);alive=True
        except ProcessLookupError:alive=False
        finished=status['finished']==status['planned']
        if stage!=last_stage or finished or not alive:
            proc=subprocess.run([sys.executable,str(root/'code/accept_revision.py'),'--root',str(root)])
            if proc.returncode:
                (root/'acceptance-watch.json').write_text(json.dumps({'status':'validation_failed','stage':stage,'time':time.time()})+'\n')
                raise SystemExit(proc.returncode)
            last_stage=stage
        if finished or not alive:
            (root/'acceptance-watch.json').write_text(json.dumps({'status':'complete' if finished else 'runner_stopped_incomplete',
                'recorded':status['finished'],'planned':status['planned'],'time':time.time()})+'\n')
            break
        time.sleep(30)

if __name__=='__main__':main()
