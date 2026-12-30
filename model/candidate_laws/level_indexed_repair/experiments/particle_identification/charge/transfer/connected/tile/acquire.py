"""One admission, two possible destinations and a sale on a second mounting."""

from dataclasses import replace
import gzip
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parents[1] / "acquire.py"))
P = SOURCE["physical"]
HUBS = (
    119336151,
    119319345,
    119309461,
    119309535,
    119333483,
    119333391,
    119336063,
    119294465,
    119334421,
)


def setup(hub, width, reverse):
    sites = {hub}
    for _ in range(width):
        sites.update(v for u in tuple(sites) for v in P.chart(u))
    mesh = P.native_map(sites)
    ids = {2 * h + d: 2 * i + d for i, h in enumerate(mesh.names) for d in range(2)}
    priority = np.sort(mesh.near, axis=1)
    priority[priority == mesh.sink] = -1
    if reverse:
        priority = np.sort(priority, axis=1)[:, ::-1].copy()
    return replace(mesh, priority=priority), ids


def sale(u, hub):
    return next(
        v
        for v in P.chart(u)
        if v != hub
        and not P.drain(v // 2)
        and not any(P.drain(w // 2) for w in P.chart(v))
    )


def run(width):
    records = []
    for reverse in (False, True):
        roster, cases = {}, []
        for hub in HUBS:
            mesh, ids = setup(hub, width, reverse)
            arms = P.chart(hub)
            for source, target in permutations(arms, 2):
                buyer = sale(target, hub)
                fixture = source, hub, target, buyer
                for mode in ("blank", "catch", "sell"):
                    stock = np.zeros_like(mesh.stock)
                    hand = np.zeros_like(mesh.hand)
                    stock[ids[hub]] = 1
                    hand[ids[hub]] = arms.index(target)
                    for u in arms:
                        stock[ids[u]] = int(u == source or mode == "sell")
                        v = hub if u == source else sale(u, hub)
                        hand[ids[u]] = P.chart(u).index(v)
                    cold = P.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
                    assert cold.settled and not len(cold.tape)
                    grants = [] if mode == "blank" else [source]
                    row = SOURCE["record"](cold, ids, fixture, roster, grants)
                    cases.append((fixture, mode, row))
        records.append(dict(roster=roster, cases=cases))
    return records


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    records = run(4)
    assert records == run(6)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("324 launch, sale and blank trials reproduced on both collar widths.")
