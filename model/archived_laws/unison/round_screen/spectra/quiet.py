"""Matched, source-free Arc settlement. Never reuse this tape as an independent trial of the driven preparation."""
from pathlib import Path
import argparse
import json
from .campaign import RUNS
from .. import law, receive
from .verify import digest,write
import numpy as np


def acquire(root, level, seed):
    if (level,seed) not in RUNS:
        raise ValueError("unregistered allocation")
    folder = root / f"L{level}-{seed}"
    if folder.exists():
        raise FileExistsError(folder)
    law.acquire(level,seed,[],folder)
    log,tape,receipts=receive.both(seed,folder=folder)
    if np.any(tape['rate'][:,:,3]):
        raise ValueError("unexpected launch")
    receive.loads(log,tape)
    if 0 in log["final_loads"] and 2 in log["final_loads"]:
        raise ValueError("unfinished")
    write(folder/'manifest.json', dict(law="Unison Arc",level=level,seed=seed,
          release="20261218-unforced-v1", complete_sphere=True,settled=True,
          settlement={k:log[k] for k in ('passes','strict_repairs','initial_loads','final_loads','records_sha256')},
          receipts=receipts,detector="No pulse. Active rate, pin and seam records. Two delivered inboxes.",
          clock="one Planck time assigned per active write",
          files={k:digest(folder/k) for k in ('home.json','pass.npz','versions.npz')}))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument("root",type=Path)
    ap.add_argument("levels",nargs="+",type=int)
    opts=ap.parse_args()
    for l,s in RUNS:
        if l in opts.levels:
            acquire(opts.root,l,s)
