"""Measure a paid two-bond current and the signed free releases that follow it."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "acquire.py"))
S, RING, RIM = (LAB[k] for k in ("sphere", "RING", "RIM"))
PROBE = LAB["PROBE"]
PHYSICAL = LAB["RING_LAB"]["ring_lab"]["lab"]
MODES = ("00", "++", "--", "+-", "-+")


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    sites = RING + RIM
    endpoints = [RING[i] for i in (1, 2, 4, 5)]
    stock[[ids[u] for u in endpoints]] = 0
    original = np.zeros_like(mesh.hand)
    for i, u in enumerate(RING):
        v = RING[(i + (1 if i % 3 < 2 else -1)) % 6]
        original[ids[u]] = S.chart(u).index(v)
    groups = []
    for reversed_order in (False, True):
        priority = mesh.priority
        if reversed_order:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        roster, settings = {}, {}
        for mode in MODES:
            for sham in (False,) if mode == "00" else (False, True):
                hand = original.copy()
                field_grants = []
                for k, sense in enumerate(mode):
                    b, t = endpoints[2 * k : 2 * k + 2]
                    if sense == "0":
                        field_grants.extend((b, t))
                        continue
                    sender = b if sense == "+" else t
                    if sham:
                        hand[ids[sender]] = (hand[ids[sender]] + 1) % 3
                        field_grants.extend((b, t))
                    else:
                        field_grants.extend((sender, sender))
                cold = S.Settlement(
                    replace(mesh, stock=stock, hand=hand, priority=priority)
                ).advance()
                assert cold.settled and not PHYSICAL["counts"](cold).any()
                opening = PROBE["prices"](cold, ids, sites, roster, through_cost=True)
                funds = [ids[u] for u in field_grants]
                bank = S.reserve(cold, funds)
                S.advance_reserved(bank, funds)
                assert bank.settled and not bank.stock[mesh.sink]
                field = PHYSICAL["delta"](bank, PHYSICAL["counts"](cold))
                pre = PROBE["prices"](bank, ids, sites, roster, through_cost=True)
                cases = {}
                for label in ("blank", "0", "3"):
                    grants = [] if label == "blank" else [RING[int(label)]]
                    row = PROBE["record"](bank, ids, sites, roster, grants)
                    assert row.pop("cold") == pre
                    cases[label] = row
                name = f"{mode}/{'preset' if sham else 'live'}"
                settings[name] = dict(
                    grants=field_grants,
                    opening=opening,
                    field=field,
                    pre=pre,
                    cases=cases,
                )
        groups.append(dict(settings=settings, roster=roster))
    return dict(ring=RING, rim=RIM, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    result = acquire(3)
    assert result == acquire(6)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both collars reproduced 54 releases and blanks with their field preparations and price panels."
    )
