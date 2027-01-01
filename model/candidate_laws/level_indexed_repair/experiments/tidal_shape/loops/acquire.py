"""Check complete Level 202 addresses and collect compact words until 18 pays again."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
DESIGN = run_path(str(HERE/"setup_routes.py"))
sys.path.insert(0,str(HERE.parents[1]/"particle_identification/photon"))
from patch_addresses import LEVEL, M, address, links, opposite_side
from engine import Settlement


def atlas():
    sites = set()
    for name,signal,ref in DESIGN["schedule"]():
        sites.update(signal+ref)
    doors = {u:list(links(u)) for u in sorted(sites)}
    collar = sites.union(*(set(v) for v in doors.values()))
    assert LEVEL==202
    for u in collar:
        assert 0 <= address(u)[0] < 20*4**202 and address(u)[0]%257 != 139 and M.active[u]
    for u,ns in doors.items():
        assert len(ns)==3
        for k,v in enumerate(ns):
            h,lane = address(u)
            other,b = opposite_side(LEVEL,h,k)
            assert address(v)==(other,1-lane) and opposite_side(LEVEL,other,b)==(h,k)
    return doors, {str(u):address(u) for u in sorted(collar)}


def native(doors, hands, flip, backward):
    stock = M.active.astype(np.int32)
    stock[18] += 2
    priority = M.priority.copy()
    hand = M.hand.copy()
    for u,ns in doors.items():
        priority[u] = sorted(ns,key=address,reverse=(flip and u==18))
    for u,k in hands.items():
        hand[u] = k
    bank = Settlement(replace(M,stock=stock,mask=np.zeros_like(M.mask),hand=hand,priority=priority))
    while bank.debit[18] < 3:
        assert not bank.settled and bank.progress[0]<20
        bank.advance(limit=1, reverse=backward)
    active = np.flatnonzero(bank.debit+bank.credit)
    assert set(active) <= set(doors)
    return {str(u):bank.words(int(u)).tobytes().hex() for u in active}


def acquire():
    doors, positions = atlas()
    result = {}
    for name,signal,ref in DESIGN["schedule"]():
        hands = DESIGN["enrol"](doors,signal,ref)
        row = []
        for flip in (False,True):
            words = native(doors,hands,flip,False)
            assert words == native(doors,hands,flip,True)
            row.append(words)
        result[name]=row
    return dict(positions=positions,doors={str(u):v for u,v in doors.items()},cases=result)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    path=HERE/"books.json.gz"
    raw=json.dumps(acquire(),sort_keys=True,separators=(",",":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes())==raw
    print("36 two-path releases agree under both service orders.")
