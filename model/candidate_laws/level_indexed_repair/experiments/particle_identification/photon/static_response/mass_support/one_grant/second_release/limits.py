"""Run the two extremal free flights with the actual six near/far collectors."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
BENCH, S = LAB["BENCH"], LAB["S"]


def measure(level, width=4):
    ref = "small.json.gz" if level == 1 else "books.json.gz"
    with gzip.open(BENCH["STATIC"] / ref) as f:
        survey = json.load(f)
    sites = survey["sites"]
    if level == 1:
        mesh = BENCH["SMALL"]["prepare"](1, placement=1, stock=1)
        ids = {i: i for i in range(mesh.sink)}
    else:
        mesh, ids, _ = BENCH["API"]["LAB"]["apparatus"](width)
    loc = [ids[u] for u in sites]
    named = {u: i for i, u in enumerate(loc)}
    roster = [
        [
            [named.get(int(j)) for j in mesh.near[u]],
            [named.get(int(j)) for j in mesh.priority[u] if j >= 0],
        ]
        for u in loc
    ]
    for i, u in enumerate(sites):
        assert roster[i] == [
            [sites.index(v) if v in sites else None for v in vs]
            for vs in survey["chart"][str(u)]
        ]
    hands = np.zeros_like(mesh.hand)
    for i in range(6):
        hands[loc[i]] = roster[i][0].index((i - 1) % 6)
        hands[loc[6 + i]] = roster[6 + i][0].index(i)
    out = {}
    for mount, active in (("near", 6), ("far", 12)):
        stock = np.zeros_like(mesh.stock)
        stock[loc[:active]] = 1
        cold = S.Settlement(
            replace(mesh, stock=stock, hand=hands.copy(), mask=np.zeros_like(mesh.mask))
        ).advance()
        assert cold.settled and not len(cold.tape)
        b = S.reserve(cold, {loc[0]: 1})
        S.advance_reserved(b, {loc[0]: 1})
        assert b.settled
        words = [b.words(u).tobytes().hex() for u in loc]
        assert sum(map(len, words)) == 2 * len(b.tape)
        out[mount] = words
    return dict(names=sites, chart=roster, books=out)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates missing receipts.")
    results = {str(lv): measure(lv) for lv in (1, 202)}
    assert results["202"] == measure(202, 6)
    stored = HERE / "limits.json"
    if sys.argv[1:] and not stored.exists():
        with stored.open("x") as f:
            json.dump(results, f, separators=(",", ":"))
            f.write("\n")
    assert json.loads(stored.read_bytes()) == results
    print(
        "Both freely released extremal flights reacquired, including two Level 202 collars."
    )
