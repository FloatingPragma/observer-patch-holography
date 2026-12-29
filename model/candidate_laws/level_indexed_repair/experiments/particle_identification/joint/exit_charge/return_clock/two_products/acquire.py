"""Measure the unassisted double payout and its independently priced two-arm cut."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "acquire.py"))
S, RING, RIM, PROBE = (LAB[k] for k in ("sphere", "RING", "RIM", "PROBE"))
NATIVE = LAB["RING_LAB"]["ring_lab"]["lab"]


def held(cold, ids, roster, source):
    sites = RING + RIM

    def price(bank):
        return PROBE["prices"](bank, ids, sites, roster, through_cost=True)

    funds = [ids[source], ids[source]]
    bank = S.reserve(cold, funds)
    S.advance_reserved(bank, funds, limit=0)
    row = dict(
        cold=price(cold), grants=[source, source], admission=price(bank), cuts=[]
    )
    for _ in range(2):
        start = NATIVE["counts"](bank)
        assert NATIVE["mounted"](bank, [ids[source]]) == 0
        row["cuts"].append(
            dict(entries=NATIVE["delta"](bank, start), panel=price(bank))
        )
    tail = PROBE["record"](bank, ids, sites, roster, [])
    assert tail["admission"] == tail["cold"] == row["cuts"][-1]["panel"]
    row["cuts"].extend(tail["cuts"])
    return row


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    hand = np.zeros_like(mesh.hand)
    for i, u in enumerate(RING):
        v = RIM[i] if i in (1, 4) else RING[(i + (1 if i in (0, 3) else -1)) % 6]
        hand[ids[u]] = S.chart(u).index(v)
    groups, separated = [], []
    for rev in (False, True):
        order = mesh.priority
        if rev:
            order = np.sort(mesh.near, axis=1)
            order[order == mesh.sink] = -1
        cold = S.Settlement(
            replace(mesh, stock=stock, hand=hand, priority=order)
        ).advance()
        assert cold.settled and not NATIVE["counts"](cold).any()
        cases, roster = {}, {}
        menu = {"blank": [], "catchers": [RIM[1], RIM[4]]}
        for i in (2, 5):
            a, b, s = RING[i - 1], RING[(i + 1) % 6], RING[i]
            menu.update(
                {
                    f"{i}/pair": [s, s],
                    f"{i}/one": [s],
                    f"{i}/entries": [a, b],
                    f"{i}/first": [a],
                    f"{i}/second": [b],
                }
            )
            cases[f"{i}/held"] = held(cold, ids, roster, s)
        for key, grants in menu.items():
            cases[key] = PROBE["record"](cold, ids, RING + RIM, roster, grants)
        later = {}
        for i in (2, 5):
            source = RING[i]
            first = S.reserve(cold, [ids[source]])
            S.advance_reserved(first, [ids[source]])
            assert first.settled
            later[str(i)] = dict(
                first=NATIVE["delta"](first, NATIVE["counts"](cold)),
                second=PROBE["record"](first, ids, RING + RIM, roster, [source]),
            )
        separated.append(later)
        groups.append(dict(roster=roster, cases=cases))
    return {
        "books.json.gz": dict(ring=RING, rim=RIM, groups=groups),
        "separate.json.gz": separated,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    rows = acquire(3)
    assert rows == acquire(6)
    for name, data in rows.items():
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / name
        if sys.argv[1:] and not target.exists():
            with target.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
    print(
        "All 28 preparations and four staggered releases reproduce on both physical collars."
    )
