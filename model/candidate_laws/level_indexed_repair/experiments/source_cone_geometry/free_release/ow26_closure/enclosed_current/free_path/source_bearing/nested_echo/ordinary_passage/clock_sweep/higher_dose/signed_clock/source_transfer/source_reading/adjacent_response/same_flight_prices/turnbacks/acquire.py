"""Buy the six independent missing endpoint prices on the original 97 opening."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parent/"acquire.py"))
F = PREVIOUS["F"]
A, shot, weak = PREVIOUS["A"], PREVIOUS["shot"], PREVIOUS["weak"]


def capture():
    data, _, _, _ = F["calibration"]()
    origin = F["BASE"]["load_file"](F["HERE"]/"books.json.gz")
    mesh = A["prepare"](202,seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    blank = A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    for reverse in (False,True):
        panel = data["panels"]["97"]
        opened, source = shot(blank,5,97,reverse=reverse)
        assert source == panel["source"]
        science = weak(opened,panel["trials"]["18/1/1"],reverse)
        start, tape = shot(science,0,1,reverse=reverse)
        assert tape == origin["books"]["97"]["flights"]["0"]
        by_bid = {str(k):{str(v):shot(start,v,k,reverse=reverse)[1] for v in (16,33)} for k in (6,12,24)}
        if not reverse:
            books = by_bid
        else:
            assert books == by_bid
    roster = {}
    for centers in books.values():
        for tape in centers.values():
            for u in map(int,tape):
                roster[str(u)] = [mesh.near[u].tolist(),mesh.priority[u].tolist()]
    return dict(books=books,roster=roster)


if __name__=="__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. Use --record only to create the archive.")
    assert (HERE/"forecast.json").is_file()
    raw=json.dumps(capture(),sort_keys=True,separators=(",",":")).encode()
    dest=HERE/"books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as out:
            out.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(dest.read_bytes())==raw
    print("Verified all six endpoint purchases in both service orders.")
