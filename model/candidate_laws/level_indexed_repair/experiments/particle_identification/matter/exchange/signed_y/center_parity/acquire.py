"""Reacquire a matched direct passage, a free launch and a longer third arm."""
from dataclasses import replace
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE.parent / "acquire.py"))
S, NATIVE = lab["S"], lab["NATIVE"]
RING, RIM = lab["RING"], lab["RIM"]


def acquire(width):
    mesh, ids, stock = lab["LAB"]["apparatus"](width)
    stock[[ids[RIM[1]], ids[RIM[4]]]] = 1
    physical = {j: u for u, j in ids.items()}
    runs = []
    for reverse in (False, True):
        priority = mesh.priority
        if reverse:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        trials, roster = {}, {}
        for i in (1, 4):
            a, c, t = RING[i-1:i+2]
            d, deep = RIM[i], RING[(i+2) % 6]
            assert t in S.chart(deep)
            for label, turns in {
                "exchange": (a, c, t, c, d, c),
                "same_first": (a, c, d, c, t, c),
                "free": (),
                "long_arm": (a, c, t, c, d, c),
            }.items():
                hand = np.zeros_like(mesh.hand)
                # Preserve the published opening at both signed junctions.
                for j in (1, 4):
                    x, k, y = RING[j-1:j+2]
                    for u, v in ((x,k),(y,k),(RIM[j],k),(k,RIM[j])):
                        hand[ids[u]] = S.chart(u).index(v)
                if label == "long_arm":
                    hand[ids[c]] = S.chart(c).index(t)
                raw = S.Settlement(replace(mesh, stock=stock, hand=hand,
                                            mask=np.zeros_like(mesh.mask), priority=priority)).advance()
                assert raw.settled and not NATIVE["counts"](raw).any()
                origins = [a, deep if label == "long_arm" else t]
                funds = [ids[u] for u in origins]
                bank = S.reserve(raw, funds)
                S.advance_reserved(bank, funds, limit=0)
                cuts = []
                for u in turns or (None,):
                    before = NATIVE["counts"](bank)
                    if u is None:
                        bank.advance()
                        assert bank.settled
                    else:
                        assert NATIVE["mounted"](bank, [ids[u]]) == 0
                    page = NATIVE["delta"](bank, before)
                    cuts.append(page)
                    for site in map(int, page):
                        neighbours = [physical.get(int(v)) for v in mesh.near[ids[site]]]
                        incoming = [physical.get(int(v)) for v in priority[ids[site]]]
                        assert roster.setdefault(site, [neighbours, incoming]) == [neighbours, incoming]
                assert bank.stock[mesh.sink] == 0
                trials[f"{i}/{label}"] = {"origins": origins, "cuts": cuts}
        runs.append({"roster":roster, "trials":trials})
    return {"ring":RING, "rim":RIM, "runs":runs}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(3)
    assert data == acquire(6)
    payload = json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "tickets.json"
    if sys.argv[1:] and not path.exists():
        with path.open("x") as target:
            target.write(payload)
    assert path.read_text() == payload
    print("16 native trials, two independent collars, both receiving priorities.")
