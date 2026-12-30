"""Test the five-contact forecast by pricing held copies of ordinary service."""

from dataclasses import replace
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
route = runpy.run_path(str(HERE / "reach.py"))
native = runpy.run_path(str(HERE / "collect.py"))
whole, measure, record = (native[k] for k in ("whole", "measure", "record"))


def exposures(mesh, ids, group, roster, marked):
    w, _, v, z = group[:4]
    edges, (_, _, _, t) = route["route"](group, whole.chart)
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    for i, j in edges.items():
        stock[ids[i]] = 1
        hand[ids[i]] = whole.chart(i).index(j)
    if marked:
        mask = mesh.mask.copy()
        mask[ids[v]], mask[ids[z]] = 1, 2
        mesh = replace(mesh, mask=mask, sources=[ids[v], ids[z]])
    cold = whole.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    assert not cold.tape.size
    cases = [measure(cold, ids, list(pair), roster)[1]
             for pair in combinations_with_replacement(edges, 2)]
    missing = stock.copy()
    missing[ids[t]] = 0
    gap = whole.Settlement(replace(mesh, stock=missing, hand=hand)).advance()
    if marked:
        def alternative(donor):
            turned = hand.copy()
            turned[ids[donor]] = whole.chart(donor).index(w)
            changed = whole.Settlement(replace(mesh, stock=stock, hand=turned)).advance()
            return measure(changed, ids, [w, donor], roster)[1]

        one, first = measure(cold, ids, [w], roster)
        return dict(cases=cases, gap=measure(gap, ids, [w, w], roster)[1],
                    first=first, second=measure(one, ids, [w], roster)[1],
                    from_v=alternative(v), from_z=alternative(z))

    paired = record(cold, ids, edges, roster, [w, w])
    first = record(cold, ids, edges, roster, [w])
    bank = whole.reserve(cold, [ids[w]])
    whole.advance_reserved(bank, [ids[w]])
    assert bank.settled
    second = record(bank, ids, edges, roster, [w])
    return dict(paired=paired, gap=record(gap, ids, edges, roster, [w, w]),
                first=first, second=second, cases=cases)


def run(width, marked):
    rosters = [{}, {}]
    data = {}
    for priority, roster in enumerate(rosters):
        mesh, ids, _ = native["assemble"](width, priority, False)
        mesh = replace(mesh, mask=np.zeros_like(mesh.mask), sources=[])
        for index, group in enumerate(route["layouts"]()):
            data[f"{index}/{priority}"] = exposures(mesh, ids, group, roster, marked)
    return dict(rosters=rosters, data=data)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--marked", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    path = HERE / ("witness.json.gz" if args.marked else "range.json.gz")
    data = run(4, args.marked)
    assert data == run(7, args.marked)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data["data"]), "panels and launch slates at both widths")
