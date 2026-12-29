"""Reverse two admissions on one continuing bank; read the four real deposits."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
TRI = runpy.run_path(str(HERE.parent / "triangle/acquire.py"))
LAB, S, PROBE, RING, RIM = (TRI[k] for k in ("LAB", "S", "PROBE", "RING", "RIM"))
HANDS = (0, 0, 1, 1, 0, 0)
A, B = RING[3:5]
PROGRAMS = {
    "AB": ((A, A), (B, B)),
    "BA": ((B, B), (A, A)),
    "joint": ((A, A, B, B),),
    "A": ((A, A),),
    "B": ((B, B),),
    "quiet": ((),),
}


def campaign(width):
    mesh, ids, stock = LAB["apparatus"](width)
    hands = np.zeros_like(mesh.hand)
    hands[[ids[u] for u in RING]] = HANDS
    groups = []
    for reversed_order in (False, True):
        priority = mesh.priority
        if reversed_order:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        cold = S.Settlement(
            replace(mesh, stock=stock, hand=hands, priority=priority)
        ).advance()
        roster, cases = {}, {}
        for name, stages in PROGRAMS.items():
            bank, reports = cold, []
            for grants in stages:
                row = PROBE["record"](bank, ids, RING + RIM, roster, list(grants))
                local = [ids[u] for u in grants]
                bank = S.reserve(bank, local)
                S.advance_reserved(bank, local)
                assert bank.settled
                reports.append(row)
            cases[name] = reports
        groups.append(dict(roster=roster, cases=cases))
    return dict(ring=RING, rim=RIM, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = campaign(3)
    assert data == campaign(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Both admission orders and all controls match on collars three and six.")
