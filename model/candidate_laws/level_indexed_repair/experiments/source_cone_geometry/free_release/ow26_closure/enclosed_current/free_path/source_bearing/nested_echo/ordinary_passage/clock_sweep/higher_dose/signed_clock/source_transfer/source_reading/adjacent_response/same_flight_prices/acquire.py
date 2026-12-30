"""Independently buy the same work rulers on copies of the two verified openings."""
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE.parents[1]/"acquire.py"))
F = PREVIOUS["F"]
A, shot, weak = PREVIOUS["A"], PREVIOUS["shot"], PREVIOUS["weak"]


def capture():
    data, _, _, _ = F["calibration"]()
    old = F["BASE"]["load_file"](HERE.parents[1] / "books.json.gz")
    mesh = A["prepare"](202, seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    blank = A["Settlement"](replace(mesh, stock=residents, mask=np.zeros_like(mesh.mask))).advance()
    books = {}
    roster = {}
    for q in (95,97):
        for reverse in (False,True):
            opened, source = shot(blank,5,q,reverse=reverse)
            panel = data["panels"][str(q)]
            assert source == panel["source"]
            science = weak(opened,panel["trials"]["18/1/1"],reverse)
            start, tape = shot(science,0,1,reverse=reverse)
            assert tape == old["books"][str(q)]["flights"]["0"]
            bids = {}
            for n in (6,12,24):
                bids[str(n)] = {str(u):shot(start,u,n,reverse=reverse)[1] for u in (5,12,25,7,18,35,52)}
            opening = [shot(start,388,n,first=True,reverse=reverse)[1] for n in (1,2)]
            report = dict(opening=opening, bids=bids)
            if reverse:
                assert books[str(q)] == report
            else:
                books[str(q)] = report
                for tape in [*opening,*(t for group in bids.values() for t in group.values())]:
                    for u in map(int,tape):
                        roster[str(u)] = [mesh.near[u].tolist(),mesh.priority[u].tolist()]
    return dict(books=books,roster=roster)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only to create the archive.")
    assert (HERE/"forecast.json").is_file()
    raw = json.dumps(capture(),sort_keys=True,separators=(",",":")).encode()
    dest = HERE/"books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as out:
            out.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Verified 42 independent work purchases and both entrance bids on each opening, both service orders.")
