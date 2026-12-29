"""Record the exterior receipt profile of a point drive with its side return on and off."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "acquire.py"))
G = L["G"]
BATCH = 128
DOSE = 65536


def acquire(level):
    mesh = G["prepare"](level, placement=1)
    path, sides = G["GUIDE"](mesh)
    hand = np.zeros_like(mesh.hand)
    for i,u in enumerate(path):
        hand[u] = (list(mesh.near[u]).index(sides[i][0])+1)%3
    pockets=[sides[i][0] for i in (11,19)]
    for u,i in zip(pockets,(11,19),strict=True):
        exit_neighbour=next(v for v in mesh.near[u] if v!=path[i])
        hand[u]=(list(mesh.near[u]).index(exit_neighbour)+1)%3
    panels={}
    all_sites=set()
    for mode in ("on","off"):
        live=pockets if mode=="on" else pockets[:1]
        workers=path+live
        outer={int(v) for u in workers for v in mesh.near[u]}-set(workers)
        assert mesh.sink not in outer
        all_sites.update(workers+sorted(outer))
        opening_stock=np.zeros_like(mesh.stock)
        opening_stock[workers]=1
        opening_stock[path[19]]+=BATCH
        current=hand.copy()
        blocks=[]
        for _ in range(DOSE//BATCH):
            b=G["Settlement"](replace(mesh,stock=opening_stock,hand=current,mask=np.zeros_like(mesh.mask)))
            while True:
                tasks=[u for u in workers for _ in range(int(b.stock[u])-1)]
                if not tasks: break
                assert L["mounted"](b,tasks)==0
            assert np.all(b.stock[workers]==1)
            assert sum(int(b.stock[u]) for u in outer)==BATCH
            assert not any(b.debit[u] for u in outer)
            blocks.append(L["words"](b))
            current=b.hand.copy()
        panels[mode]=blocks
    return dict(path=path, pockets=pockets, doors={int(u):[mesh.near[u].tolist(),mesh.priority[u].tolist()] for u in all_sites},
                panels=panels)

if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record creates missing archives.")
    for level in (3,202):
        payload=json.dumps(acquire(level),separators=(",",":"),sort_keys=True).encode()
        dest=HERE/f"level{level}.json.gz"
        if sys.argv[1:] and not dest.exists():
            with dest.open("xb") as f:f.write(gzip.compress(payload,compresslevel=6,mtime=0))
        assert gzip.decompress(dest.read_bytes())==payload
        print("Reproduced both remote capture trains on level",level,flush=True)
