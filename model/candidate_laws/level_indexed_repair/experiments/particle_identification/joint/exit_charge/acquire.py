"""Acquire priced inventories at each actual transfer of the isolated ring."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[1]
RING_LAB = runpy.run_path(str(PARTICLES / "charge/buried_target/acquire.py"))
PROBE = runpy.run_path(str(PARTICLES / "charge/transfer/acquire.py"))
sphere = RING_LAB["sphere"]
RING, RIM, SITES = (RING_LAB[k] for k in ("RING", "RIM", "SITES"))


def apparatus(width):
    cover = set(SITES)
    for _ in range(width):
        cover |= {v for u in cover for v in sphere.chart(u)}
    mesh = sphere.native_map(cover)
    ids = {2*h + lane: 2*i + lane for i, h in enumerate(mesh.names) for lane in (0, 1)}
    stock = np.zeros_like(mesh.stock)
    stock[[ids[u] for u in RING]] = 1
    return mesh, ids, stock


def acquire(width):
    mesh, ids, stock = apparatus(width)
    cases, roster, settings = {}, {}, {}
    challenge = RING_LAB["ring_lab"]["lab"]["challenge"]
    for setting, sources in (
        ("forward", ((), (0,), (3,))),
        ("reverse", ((), (2,), (5,))),
        ("out", ((), (0,), (3,), (0, 3), *((i,) for i in range(6, 12)))),
    ):
        hand = np.zeros_like(mesh.hand)
        for i, u in enumerate(RING):
            aim = RIM[i] if setting == "out" else RING[(i + (1 if setting == "forward" else -1)) % 6]
            hand[ids[u]] = sphere.chart(u).index(aim)
        cold = sphere.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        for source in sources:
            key = setting + "/" + ("+".join(map(str, source)) or "blank")
            grants = [SITES[i] for i in source]
            cases[key] = PROBE["record"](cold, ids, SITES, roster, grants)
            for side in range(3):
                aimed = hand.copy()
                aimed[[ids[u] for u in RIM]] = side
                ready = sphere.Settlement(replace(mesh, stock=stock, hand=aimed)).advance()
                funds = [ids[u] for u in grants]
                bank = sphere.reserve(ready, funds)
                sphere.advance_reserved(bank, funds)
                assert bank.settled and not bank.debit[[ids[u] for u in RIM]].any()
                settings[f"{key}/{side}"] = dict(
                    science=[bank.words(ids[u]).tobytes().hex() for u in SITES],
                    work=[challenge(bank, ids, u) for u in RIM],
                )
    primary = dict(ring=RING, rim=RIM, roster=roster, cases=cases)
    return {"books.json.gz": primary, "tasks.json.gz": settings}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions enabled. --record creates a missing archive.")
    result = acquire(3)
    assert result == acquire(6)
    for name, rows in result.items():
        raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / name
        if "--record" in sys.argv and not path.exists():
            with path.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    print("All science tickets and 12-site paid panels match on physical collars 3 and 6.")
