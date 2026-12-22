"""Run declared held-out draws only after an owner-supplied public registration receipt."""
import argparse
from hashlib import sha256
import importlib
import json
from pathlib import Path
import subprocess
import sys

JOBS={'current_attachment':[939101,939103],'weak_inertia':[959101,959103]}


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
    dirty=subprocess.check_output(['git','status','--porcelain','--untracked-files=all'],cwd=root,text=True)
    if dirty:raise SystemExit('Execute from a clean public checkout; changed or untracked files are present.')
    if a.output.resolve().is_relative_to(root):raise SystemExit('Held-out receipts must be written outside the frozen checkout.')
    version_path=Path(__file__).with_name('SOURCE_VERSION.json')
    if not version_path.is_file():raise SystemExit('Missing reviewed source dependency manifest')
    source_version=json.loads(version_path.read_text())
    if subprocess.run(['git','merge-base','--is-ancestor',source_version['source_commit'],'HEAD'],cwd=root).returncode:
        raise SystemExit('Public checkout does not retain the nominated source ancestry')
    for name,digest in source_version['files'].items():
        path=root/name
        if not path.is_file() or sha256(path.read_bytes()).hexdigest()!=digest:raise SystemExit('Registered source/dependency changed: '+name)
    for name,target in source_version.get('symlinks',{}).items():
        path=root/name
        if not path.is_symlink() or path.readlink().as_posix()!=target:raise SystemExit('Registered source alias changed: '+name)
    if a.output.exists():raise SystemExit('Output must be a fresh directory')
    a.output.mkdir(parents=True)
    sys.path.insert(0,str(root));reports={}
    for name,seeds in JOBS.items():
        module=importlib.import_module('model.candidate_laws.mamenas_visser.openwave.row_09.'+name+'.__main__')
        source=Path(module.__file__).resolve()
        if not source.is_relative_to(root):raise RuntimeError('Producer imported outside frozen checkout')
        for key,value in list(sys.modules.items()):
            if key.startswith(('model.','code.','tools.')) and getattr(value,'__file__',None):
                imported=Path(value.__file__).resolve()
                if not imported.is_relative_to(root):raise RuntimeError('Project module imported outside frozen checkout: '+key)
                relative=imported.relative_to(root).as_posix()
                if relative not in source_version['files'] or sha256(imported.read_bytes()).hexdigest()!=source_version['files'][relative]:raise RuntimeError('Project module outside frozen source closure: '+key)
        module.SEEDS=tuple(seeds)
        data=plain(module.run());target=a.output/(name+'.json')
        target.write_text(json.dumps(data,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
        reports[name]={'seeds':seeds,'producer':str(source.relative_to(root)),'producer_sha256':sha256(source.read_bytes()).hexdigest(),'receipt_sha256':sha256(target.read_bytes()).hexdigest()}
    (a.output/'EXECUTION.json').write_text(json.dumps({'source_commit':head,'registration_sha256':sha256(a.registration.read_bytes()).hexdigest(),'execution':'calculated full instruments and seeded record draws','jobs':reports},indent=2)+'\n')

if __name__=='__main__':main()
