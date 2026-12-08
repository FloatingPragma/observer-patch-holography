"""Require changed source, missing outcomes and optimized Python to fail verification."""

from __future__ import annotations

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]


def require_failed(command, label):
    result = subprocess.run(command, cwd=ROOT, text=True, capture_output=True)
    if result.returncode == 0:
        raise ValueError(f"The {label} mutation passed scientific verification.")
    return {"name": label, "rejected": True, "returncode": result.returncode,
            "lastDiagnostic": (result.stderr or result.stdout).strip().splitlines()[-1]}


def run(ldc_root, write=False):
    command = [sys.executable, str(HERE/'verify.py'), str(ROOT)]
    receipt = json.loads((HERE/'receipt.json').read_text())
    with TemporaryDirectory(prefix='oph-row12-negative-') as temporary:
        folder = Path(temporary)
        modified_ldc = folder/'ldc'
        for relative in receipt['sources']['sha256']:
            destination = modified_ldc/relative
            destination.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(ldc_root/relative,destination)
        changed = modified_ldc/'src/electric.rs'
        changed.write_bytes(changed.read_bytes()+b'\n// deliberate source custody mutation\n')
        source_failure = require_failed(command+[str(modified_ldc)], 'changed-native-source')
        modified_receipt = folder/'receipt'
        modified_receipt.mkdir()
        for name in ('receipt.json','verification.json'):
            shutil.copyfile(HERE/name,modified_receipt/name)
        raw = json.loads(gzip.decompress((HERE/'branches.json.gz').read_bytes()))
        raw['records'][0]['branches'] = raw['records'][0]['branches'][:2]
        encoded = json.dumps(raw,separators=(',',':')).encode()
        compressed = gzip.compress(encoded,mtime=0)
        (modified_receipt/'branches.json.gz').write_bytes(compressed)
        # Recompute outer hashes so the scientific complete-outcome gate must reject it.
        modified = json.loads((modified_receipt/'receipt.json').read_text())
        modified['branchArtifact'].update(compressedSha256=sha256(compressed).hexdigest(),
            uncompressedSha256=sha256(encoded).hexdigest(),uncompressedBytes=len(encoded),
            compressedBytes=len(compressed))
        (modified_receipt/'receipt.json').write_text(json.dumps(modified))
        outcome_failure = require_failed(command+[str(ldc_root),'--receipt-dir',str(modified_receipt)],
                                         'missing-refused-outcome-with-consistent-file-hashes')
        optimized_failure = require_failed([sys.executable,'-O',str(HERE/'verify.py'),str(ROOT),str(ldc_root)],
                                           'optimized-python')
    result = {'allMutationsRejected':True,'tests':[source_failure,outcome_failure,optimized_failure]}
    target = HERE/'mutation-checks.json'
    if write:
        target.write_text(json.dumps(result,indent=2)+'\n')
    elif result != json.loads(target.read_text()):
        raise ValueError('Mutation gate results differ from the retained receipt.')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ldc_root',type=Path)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    run(args.ldc_root.resolve(),args.write)
