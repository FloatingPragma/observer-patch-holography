"""Run ordinary service, using the charge experiment's price probes on copies."""

from dataclasses import replace
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[1] / "particle_identification/charge"
guides = runpy.run_path(str(HERE / "guides.py"))["guides"]
lab = runpy.run_path(str(CHARGE / "transfer/acquire.py"))
whole, assemble, record = (lab[k] for k in ("physical", "assemble", "record"))
from acquire import Q, measure  # noqa: E402


def opening(mesh, ids, group, arm):
    w, u, v, z, x, a, b, c, n, y = group
    exit_site, = set(whole.chart(x)) - {u, y}
    edges = {w: z if arm == "neutral" else u, u: w, v: a, z: n, a: b,
             b: c, c: u, n: y, y: x, x: exit_site}
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    gap = {"gap_a": a, "gap_n": n}.get(arm)
    for i, j in edges.items():
        stock[ids[i]] = int(i != gap)
        hand[ids[i]] = whole.chart(i).index(j)
    return whole.Settlement(replace(mesh, stock=stock, hand=hand)).advance()


def exposure(mesh, ids, group, roster, arm):
    w, u, v = group[:3]
    cold = opening(mesh, ids, group, arm)
    if arm == "serial":
        first = record(cold, ids, group, roster, [w])
        bank = whole.reserve(cold, [ids[w]])
        whole.advance_reserved(bank, [ids[w]])
        assert bank.settled
        return [first, record(bank, ids, group, roster, [w])]
    grants = [u, v] if arm == "neutral" else [w, w]
    return [record(cold, ids, group, roster, grants)]


def run(width, sources):
    groups = list(guides(whole.chart, Q, lambda i: not whole.drain(i // 2)))
    rosters = [{}, {}]
    cases = {}
    for priority, roster in enumerate(rosters):
        mesh, ids, _ = assemble(width, priority, False)
        for index, group in enumerate(groups):
            key = f"{index}/{priority}"
            if sources:
                cold = opening(mesh, ids, group, "pair")
                cases[key] = [
                    measure(cold, ids, sites, roster)[1]
                    for sites in combinations_with_replacement(group, 2)
                ]
            else:
                cases[key] = {
                    arm: exposure(mesh, ids, group, roster, arm)
                    for arm in ("pair", "gap_a", "gap_n", "neutral", "serial")
                }
    return dict(guides=groups, rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    for sources, name in enumerate(("books", "sources")):
        data = run(4, sources)
        assert data == run(7, sources)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"{name}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(name, len(data["guides"]), "guides reproduced with two collar widths.")
