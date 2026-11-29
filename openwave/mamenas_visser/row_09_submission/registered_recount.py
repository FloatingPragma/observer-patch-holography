"""Read future registered receipts by the same authors' finite equations; no draws."""
import argparse
from hashlib import sha256
import importlib.util
import json
from pathlib import Path


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('receipt_directory',type=Path);args=parser.parse_args()
    directory=args.receipt_directory.resolve();execution=json.loads((directory/'EXECUTION.json').read_text())
    spec=importlib.util.spec_from_file_location('_registered_ow09_authors_recount',Path(__file__).with_name('headline.py'))
    reader=importlib.util.module_from_spec(spec);spec.loader.exec_module(reader);reader.integrity()
    inputs={}
    for name,seeds in {'current_attachment':[939101,939103],'weak_inertia':[959101,959103]}.items():
        job=execution['jobs'][name];path=directory/(name+'.json')
        if job['seeds']!=seeds or sha256(path.read_bytes()).hexdigest()!=job['receipt_sha256']:raise ValueError('Wrong registered seed/receipt custody: '+name)
        inputs[name]=json.loads(path.read_text())
    if {r['seed'] for r in inputs['current_attachment']['labs']}!={939101,939103}:raise ValueError('Missing registered current station')
    reader.read=lambda name:inputs[name]
    print(json.dumps({'mode':'Fresh registered receipt recount; no new trials executed','source_commit':execution['source_commit'],
        'charge':reader.current_attachment(),'lightness':reader.weak_inertia([959101,959103])},indent=2))


if __name__=='__main__':main()
