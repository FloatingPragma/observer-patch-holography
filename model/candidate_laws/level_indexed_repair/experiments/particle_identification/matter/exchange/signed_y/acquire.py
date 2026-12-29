"""Acquire collision-free exchange, identity and collision cuts on both signed Y's."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[2] / "joint/exit_charge/acquire.py"))
RING, RIM, S, PROBE = (LAB[k] for k in ("RING", "RIM", "sphere", "PROBE"))
NATIVE = LAB["RING_LAB"]["ring_lab"]["lab"]


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    goals = {}
    for i in (1, 4):
        a, c, t = RING[i - 1 : i + 2]
        d = RIM[i]
        stock[ids[d]] = 1
        goals.update({a: c, t: c, d: c, c: d})
    hand = np.zeros_like(mesh.hand)
    for u, v in goals.items():
        hand[ids[u]] = S.chart(u).index(v)
    groups = []
    for reverse in (False, True):
        order = mesh.priority
        if reverse:
            order = np.sort(mesh.near, axis=1)
            order[order == mesh.sink] = -1
        cases, roster = {}, {}
        for i in (1, 4):
            a, c, t = RING[i - 1 : i + 2]
            d = RIM[i]
            assert all(
                S.chart(c)[(hand[ids[c]] + k) % 3] == v for k, v in enumerate((d, a, t))
            )
            for mark in (False, True):
                mask = np.zeros_like(mesh.mask)
                if mark:
                    mask[ids[a]] = 1
                cold = S.Settlement(
                    replace(mesh, stock=stock, hand=hand, mask=mask, priority=order)
                ).advance()
                assert cold.settled and not NATIVE["counts"](cold).any()

                def panel(bank):
                    return (
                        None
                        if mark
                        else PROBE["prices"](
                            bank, ids, RING + RIM, roster, through_cost=True
                        )
                    )

                base = panel(cold)
                for name, sequence in (
                    ("exchange", (a, c, t, c, d, c)),
                    ("direct", (t, c, a, c, d, c)),
                    ("collision", (a, t, c, c, d, c)),
                ):
                    funds = [ids[a], ids[t]]
                    bank = S.reserve(cold, funds)
                    S.advance_reserved(bank, funds, limit=0)
                    admitted = panel(bank)
                    cuts = []
                    for u in sequence:
                        before = NATIVE["counts"](bank)
                        assert NATIVE["mounted"](bank, [ids[u]]) == 0
                        cuts.append(
                            dict(
                                entries=NATIVE["delta"](bank, before), panel=panel(bank)
                            )
                        )
                    before = NATIVE["counts"](bank)
                    bank.advance()
                    assert bank.settled and not bank.stock[mesh.sink]
                    cases[f"{i}/{int(mark)}/{name}"] = dict(
                        cold=base,
                        grants=[a, t],
                        admission=admitted,
                        cuts=cuts,
                        future=NATIVE["delta"](bank, before),
                    )
        groups.append(dict(cases=cases, roster=roster))
    return dict(ring=RING, rim=RIM, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record creates the missing archive.")
    rows = acquire(3)
    assert rows == acquire(6)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("24 signed two-input trials reproduced on both physical collars.")
