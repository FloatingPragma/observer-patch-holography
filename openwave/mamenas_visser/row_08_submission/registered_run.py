"""Run declared held-out draws only after an owner-supplied public registration receipt."""
import argparse
from hashlib import sha256
import importlib
import json
from pathlib import Path
import subprocess
import sys

JOBS={'observer_time':[928101,928103],'matched_clock_wire':[928111,928113],'acceptance_controls':[928121,928123]}


def plain(value):
    if isinstance(value,dict):return {k:plain(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [plain(v) for v in value]
    if isinstance(value,float):return round(value,12) or 0.
    if hasattr(value,'item'):return plain(value.item())
    return value


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source-root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--registration',type=Path);a=p.parse_args()
    if a.registration is None:raise SystemExit('No execution: supply the reviewed public registration receipt after owner release.')
    registration=json.loads(a.registration.read_text())
    if any(not registration.get(k) for k in ('public_source_commit','upstream_task_url','published_at')):raise SystemExit('Incomplete registration receipt')
    root=a.source_root.resolve();head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=root,text=True).strip()
    if head!=registration['public_source_commit']:raise SystemExit('Checkout differs from the registered public source commit')
    if a.output.exists():raise SystemExit('Output must be a fresh directory')
    a.output.mkdir(parents=True)
    sys.path.insert(0,str(root));reports={}
    for name,seeds in JOBS.items():
        module=importlib.import_module('model.candidate_laws.mamenas_visser.openwave.row_08.'+name+'.__main__')
        source=Path(module.__file__).resolve()
        if not source.is_relative_to(root):raise RuntimeError('Producer imported outside frozen checkout')
        module.SEEDS=tuple(seeds)
        data=plain(module.run());target=a.output/(name+'.json')
        target.write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
        reports[name]={'seeds':seeds,'producer':str(source.relative_to(root)),'producer_sha256':sha256(source.read_bytes()).hexdigest(),'receipt_sha256':sha256(target.read_bytes()).hexdigest()}
    (a.output/'EXECUTION.json').write_text(json.dumps({'source_commit':head,'registration_sha256':sha256(a.registration.read_bytes()).hexdigest(),'execution':'calculated full instruments and seeded record draws','jobs':reports},indent=2)+'\n')

if __name__=='__main__':main()
