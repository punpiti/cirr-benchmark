#!/usr/bin/env python3
"""i9 -> P8 MATLAB CLI; passwords are entered only in the interactive terminal."""
import argparse
import json
import os
import re
import shlex
import subprocess
import sys

MATLAB='/home/benchmark/research-work/comparators-20261103/runtime/matlab/R2026b/bin/matlab'
ROOT='/home/benchmark/research-work/comparators-20261103'

def build(args):
    matlab=[MATLAB,'-licmode','onlinelicensing','-nodisplay']
    if args.login:
        if not sys.stdin.isatty():raise SystemExit('--login requires your interactive terminal; do not enter passwords in chat.')
        matlab += ['-batch',"disp('MATLAB_READY');"]
        return ['ssh','-t','worker-p',shlex.join(matlab)]
    if args.status:
        remote=['python3','-c',"import pathlib,json; r=pathlib.Path("+repr(ROOT)+"); print(json.dumps({p.name:json.loads(p.read_text()) for p in r.glob('status-*.json')},indent=2))"]
    elif args.job_status:
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,79}',args.job_status):raise SystemExit('Invalid job name')
        code="""import pathlib,json,os,sys
r=pathlib.Path(sys.argv[1])/'matlab-cli-jobs'/sys.argv[2]
p=r/'launch.json'
if not p.exists():raise SystemExit('Unknown job name')
x=json.loads(p.read_text())
try:os.kill(x['pid'],0);x['process_present']=True
except ProcessLookupError:x['process_present']=False
done=r/'completion.json'
if done.exists():x['completion']=json.loads(done.read_text())
log=r/'run.log'
x['log_tail']=log.read_text(errors='replace').splitlines()[-15:] if log.exists() else []
print(json.dumps(x,indent=2))
"""
        remote=['python3','-c',code,ROOT,args.job_status]
    else:
        expr=args.batch
        if args.check:
            expr="fprintf('MATLAB_VERSION=%s\\n',version);fprintf('MATLAB_READY\\n');fprintf('BIOINFORMATICS_LICENSE=%d\\n',license('test','Bioinformatics_Toolbox'));fprintf('PARALLEL_LICENSE=%d\\n',license('test','Distrib_Computing_Toolbox'));"
        remote=matlab+['-singleCompThread','-batch',expr]
        if args.submit:
            if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,79}',args.submit):raise SystemExit('Invalid job name')
            worker="""import json,pathlib,subprocess,time,sys
r=pathlib.Path(sys.argv[1]);command=json.loads(sys.argv[2])
with (r/'run.log').open('ab') as log:
 p=subprocess.run(command,stdin=subprocess.DEVNULL,stdout=log,stderr=log)
(r/'completion.json').write_text(json.dumps({'returncode':p.returncode,'finished_unix':time.time()},indent=2)+'\\n')
"""
            code="""import pathlib,subprocess,json,time,sys
root,name,worker,command=sys.argv[1:]
r=pathlib.Path(root)/'matlab-cli-jobs'/name;r.mkdir(parents=True,exist_ok=False)
p=subprocess.Popen(['python3','-c',worker,str(r),command],stdin=subprocess.DEVNULL,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,start_new_session=True)
x={'pid':p.pid,'job':name,'command':json.loads(command),'submitted_unix':time.time(),'detached':True}
(r/'launch.json').write_text(json.dumps(x,indent=2)+'\\n');print(json.dumps(x))
"""
            remote=['python3','-c',code,ROOT,args.submit,worker,json.dumps(remote)]
    return ['ssh','-o','BatchMode=yes','worker-p',shlex.join(remote)]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--login',action='store_true',help='Interactive KU MathWorks sign-in; credentials stay in terminal')
    g.add_argument('--check',action='store_true',help='Check MATLAB startup and license availability flags')
    g.add_argument('--status',action='store_true',help='Read P8 comparator statuses without starting MATLAB')
    g.add_argument('--job-status',metavar='NAME',help='Read a detached MATLAB job status and log tail')
    g.add_argument('--batch',metavar='EXPRESSION',help='Run one MATLAB batch expression on P8 and wait for completion')
    p.add_argument('--submit',metavar='NAME',help='With --batch: submit a named detached P8 job; existing names are preserved')
    a=p.parse_args()
    if a.submit and not a.batch:p.error('--submit requires --batch')
    command=build(a)
    os.execvp(command[0],command)
if __name__=='__main__':main()
