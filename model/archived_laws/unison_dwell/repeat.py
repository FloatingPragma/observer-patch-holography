"""Further no-launch settlements for a fresh same-instrument comparison."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import tempfile

import numpy as np

from ..unison import versions
from . import counter, read
from .law import settle, busy


HERE = Path(__file__).parent
BOOKINGS = [(level, seed+100) for level,seed in counter.FRESH]


def generate(root):
    for level,seed in BOOKINGS:
        settle(level,seed,True,root,cls=counter.Counter)


def verify(root):
    rows = {}
    for level,seed in BOOKINGS:
        key = f"L{level}-{seed}"
        folder = root/key
        log,tape,signs,receipts = read.receive(folder)
        if (log['level'] != level or (0 in log['final_loads'] and 2 in log['final_loads'])
                or len(signs)!=log['passes'] or tape['rate'][:,:,3].any()):
            raise ValueError('wrong booking or stop')
        if log['passes'] and (tape['lab'][0].any() or not np.array_equal(
                busy(tape['rate'][:-1,:,1])[:,log['faces']],tape['lab'][1:])):
            raise ValueError('changed decision')
        meta = json.loads((folder/'home.json').read_bytes())
        if meta['seed']!=seed:
            raise ValueError('booking mismatch')
        with np.load(folder/'versions.npz',allow_pickle=False) as z:
            versions.audit(meta, tape, dict(z))
        rows[key] = dict(variant='Counter',writes=log['passes'],strict=log['strict_repairs'],
                         receipts=receipts,files={name:sha256((folder/name).read_bytes()).hexdigest()
                                                 for name in ('home.json','pass.npz','versions.npz')})
    return rows


def check(root, regenerate=False):
    reference = json.loads((HERE/'repeat.json').read_text())
    if verify(root)!=reference:
        raise ValueError('archive changed')
    if regenerate:
        with tempfile.TemporaryDirectory() as tmp:
            generate(Path(tmp))
            if verify(Path(tmp))!=reference:
                raise ValueError('fresh files differ')


if __name__=='__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('root', type=Path, nargs='?', default=HERE/'repeat')
    ap.add_argument('--generate', action='store_true')
    ap.add_argument('--regenerate', action='store_true')
    opt = ap.parse_args()
    if opt.generate:
        generate(opt.root)
        HERE.joinpath('repeat.json').write_text(json.dumps(verify(opt.root),indent=2)+'\n')
    else:
        check(opt.root,opt.regenerate)
