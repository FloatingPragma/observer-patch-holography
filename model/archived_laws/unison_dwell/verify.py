"""Verify all 48 raw archives, stops, journal commitments and reported receivers."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..unison import candidate, versions
from .action import Action, BOOKINGS
from .counter import Counter, FRESH as COUNTER
from .curvature import Conformal, CURVED
from .law import Dwell, RUNS, busy
from .read import receive
from .reserve import Reserve, FRESH

HERE = Path(__file__).parent
TRIALS = ([(l,s,Dwell,e) for l,s,e in RUNS] +
          [(l,s,cls,True) for cases,cls in [(BOOKINGS,Action),(CURVED,Conformal),(FRESH,Reserve),(COUNTER,Counter)]
           for l,s in cases])


def verify(root, regenerate=False):
    rows = {}
    for filename, key in [('read', 'rows'), ('curvature', None), ('reserve', 'trials'), ('counter', 'trials')]:
        result = json.loads((HERE/(filename+'.json')).read_text())
        for r in result[key] if key else result:
            rows.setdefault(r['key'], []).append(r)
    manifest = {}
    for level,seed,cls,enabled in TRIALS:
        label = f'L{level}-{seed}'
        folder = root/label
        log, tape, hands, receipts = receive(folder)
        if (log['level'] != level or (0 in log['final_loads'] and 2 in log['final_loads'])
                or np.any(tape['rate'][:, :, 3]) or len(hands) != log['passes']):
            raise ValueError('unverified preparation')
        bits = np.zeros(tape['rate'].shape[:2], dtype=np.int32)
        bits[1:] = busy(tape['rate'][:-1, :, 1])
        if not np.array_equal(bits[:, log['faces']], tape['lab']):
            raise ValueError('bad memory')
        for r in rows[label]:
            if (r['receipts'] != receipts or r['writes'] != log['passes']
                    or r['strict'] != log['strict_repairs']):
                raise ValueError('mismatched summary')
        meta = json.loads((folder/'home.json').read_text())
        with np.load(folder/'versions.npz', allow_pickle=False) as z:
            book = dict(z)
        versions.audit(meta, tape, book)
        if meta['seed']!=seed:
            raise ValueError('booking mismatch')
        if regenerate:
            meter = cls(enabled)
            fresh, data, journal = candidate.simulate(level, seed, meter=meter, lab=meter,
                                                        drift_share=getattr(meter, 'share', None))
            if fresh != meta:
                raise ValueError('different repair')
            for ref, reproduced in [(tape,data),(book,journal)]:
                for name in ref:
                    np.testing.assert_array_equal(ref[name], reproduced[name])
        files = {f:sha256((folder/f).read_bytes()).hexdigest()
                 for f in ('home.json','pass.npz','versions.npz')}
        manifest[label] = dict(variant=cls.__name__ if enabled else 'fixed', files=files,
                               active_sha256=receipts[0]['active_sha256'], writes=log['passes'],
                               strict=log['strict_repairs'])
        print(label, flush=True)
    if len(manifest)!=48 or manifest.keys()!=rows.keys():
        raise ValueError('incomplete inventory')
    return manifest


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--root', type=Path, default=HERE/'records')
    ap.add_argument('--regenerate', action='store_true')
    ap.add_argument('--write', action='store_true')
    opts=ap.parse_args()
    result=verify(opts.root, opts.regenerate)
    manifest=HERE/'manifest.json'
    if opts.write:
        manifest.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    elif result != json.loads(manifest.read_text()):
        raise ValueError('changed files')
