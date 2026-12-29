"""Buy the next job on independent copies of each local cut of the six free paths."""

import ctypes as ct
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "acquire.py"))
READ = run_path(str(HERE.parent / "read.py"))
BASE = F["BASE"]


def acquire():
    load = READ["load"]
    g = load(F["GUIDE"] / "level202.json.gz")
    archive = load(HERE.parents[1] / "level202.json.gz")
    free = load(HERE.parent / "books.json.gz")["202"]
    case = archive["settings"]["4/4"]
    mesh = BASE["prepare"](202, placement=1)
    mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
    sites = g["sites"]
    pockets = [g["sides"][i][0] for i in (11, 19)]
    active = set(range(31)) | set(pockets)
    stock = np.zeros_like(mesh.stock)
    stock[[sites[i] for i in active]] = 1
    hand = np.zeros_like(mesh.hand)
    hand[sites] = g["hands"]
    for i, half in enumerate(([*range(15), pockets[0]], [*range(16, 31), pockets[1]])):
        h = READ["ready_doors"](g, archive, case, active, i)
        for u in half:
            hand[sites[u]] = h[u]
    records = {}
    charts = {}
    pool = {}

    def buy(bank, u):
        quote = F["assay"](bank, u)
        for _, words in quote:
            for v, _ in words:
                charts[v] = [
                    list(map(int, mesh.near[v])),
                    list(map(int, mesh.priority[v])),
                ]
        return pool.setdefault(json.dumps(quote, separators=(",", ":")), len(pool))

    for name, row in free["cases"].items():
        arm, side = map(int, name.split("/"))
        source = free["sources"][arm]
        path = READ["flight"](row, source, free["chart"])
        roster = sorted(set(path))
        hand[free["center"]] = side
        blank = F["Settlement"](
            replace(mesh, stock=stock.copy(), hand=hand.copy())
        ).advance()
        blank_prices = [buy(blank, u) for u in roster]
        loaded = stock.copy()
        loaded[source] += 1
        b = F["Settlement"](replace(mesh, stock=loaded, hand=hand.copy()))
        view = F["View"](*(getattr(b, k).ctypes.data for k in F["FIELDS"]))
        samples = []
        for i, u in enumerate(path):
            samples.append([buy(b, v) for v in roster])
            if i + 1 < len(path):
                cmd = np.array([u], dtype=np.int32)
                assert (
                    F["native"]().mounted(
                        ct.byref(view),
                        mesh.sink,
                        mesh.bea,
                        b.front.shape[1],
                        cmd.ctypes.data,
                        1,
                    )
                    == 0
                )
        assert [[u, b.words(u).tobytes().hex()] for u in roster] == row["books"]
        records[name] = dict(roster=roster, blank=blank_prices, cuts=samples)
    # These two one-unit donations independently exercise the original remote
    # sign conventions while every guide door remains at its blank setting.
    standards = {}
    for u in (2536, 2537):
        before = F["Settlement"](replace(mesh, stock=stock.copy(), hand=hand.copy()))
        loaded = stock.copy()
        loaded[u] += 1
        after = F["Settlement"](replace(mesh, stock=loaded, hand=hand.copy()))
        standards[u] = [buy(before, u), buy(after, u)]
    return dict(
        quotes=[json.loads(s) for s in pool],
        chart=charts,
        standards=standards,
        records=records,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "prices.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
    print("Verified all local price and ready-door probes.")
