"""Matched Level 2 settlements. The Collider supplies all forward load repairs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from ..unison import versions
from ..unison_dwell.read import receive
from ..unison_loom import law as loom
from . import law

KERNEL = '1510d6f5e11f963990f80451bf813f30eab4ccac'
SEEDS = tuple(range(106093, 114093, 1000))
FILES = ('home.json', 'pass.npz', 'versions.npz')
ARCHIVE = {'loom': 'e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902',
           'spindle': 'ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767'}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def forward(collider, seed, spindle):
    if spindle:
        return law.settle(2, seed, collider)
    with subprocess.Popen(['node', law.HERE/'repair.mjs', collider],
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as proc:
        first = True

        def repair(order, visits, loads, winner):
            nonlocal first
            message = dict(start=loads.tolist(), coins=winner.tolist())
            if first:
                message.update(order=order, visits=visits)
                first = False
            print(json.dumps(message), file=proc.stdin, flush=True)
            final, codes = json.loads(proc.stdout.readline())
            loads[:] = final
            return np.array(codes, np.uint8).reshape(len(loads), 3)

        out = loom.simulate(2, seed, collider=repair)
        proc.stdin.close()
        if proc.wait():
            raise RuntimeError('Collider service failed')
        return out


def settle(root, collider):
    pin = subprocess.check_output(['git', '-C', collider, 'rev-parse', 'HEAD'], text=True).strip()
    if pin != KERNEL:
        raise ValueError('wrong Collider revision')
    subprocess.run(['git', '-C', collider, 'diff', '--exit-code', 'HEAD', '--',
                    'docs/arc/kernel', 'tools/arc.mjs'], check=True)
    root.mkdir(parents=True, exist_ok=False)
    for name in ('spindle', 'loom'):
        manifest = {}
        base = root/name
        for seed in SEEDS:
            key = f'L2-{seed}'
            log, tape, book = forward(collider, seed, name == 'spindle')
            versions.audit(log, tape, book)
            ref = (law.settle if name == 'spindle' else loom.simulate)(2, seed)
            if log != ref[0]:
                raise ValueError('different service record')
            for x, y in zip((tape, book), ref[1:], strict=True):
                for col in x:
                    np.testing.assert_array_equal(x[col], y[col], strict=True)
            folder = base/'records'/key
            folder.mkdir(parents=True)
            (folder/'home.json').write_text(json.dumps(log, sort_keys=True, separators=(',', ':'))+'\n')
            np.savez_compressed(folder/'pass.npz', **tape)
            np.savez_compressed(folder/'versions.npz', **book)
            receipts = receive(folder)[3]
            files = {f:digest(folder/f) for f in FILES}
            manifest[key] = dict(writes=log['passes'], strict=log['strict_repairs'],
                                 files=files, receipts=receipts)
            print(name, key, log['passes'], log['strict_repairs'], flush=True)
        (base/'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
        with tempfile.TemporaryDirectory() as tmp:
            script = Path(tmp)/'receipts.mjs'
            check = (law.HERE/'delivery.mjs').read_text().replace(
                "fileURLToPath(new URL('.', import.meta.url))", 'resolve(process.argv[3])')
            script.write_text(check)
            subprocess.run(['node', script, collider, base], check=True)
    for seed in SEEDS:
        for f in FILES[:2]:
            if len({digest(root/name/'records'/f'L2-{seed}'/f) for name in ('spindle', 'loom')}) != 1:
                raise ValueError('mismatched electric or load records')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('collider', type=Path)
    args = parser.parse_args()
    settle(args.root, args.collider)
