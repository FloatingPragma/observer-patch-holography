"""Place two independently occupied aperture banks on one ordinary Level 3 flight."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
OLD = LAW / "experiments/particle_identification/matter/spin/turn_aperture"
sys.path.insert(0, str(LAW))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

stars = runpy.run_path(str(OLD / "read.py"))["group_and_stars"]()[2]


def acquire():
    old = json.loads(gzip.decompress((OLD / "books.json.gz").read_bytes()))
    layout = old["design"]
    base = prepare(layout["level"], stock=1)
    w, clock = layout["detector"], layout["clock"]
    anti = next(i for i, star in enumerate(stars) if star.isdisjoint(stars[0]))
    menu = {str(i): star for i, star in enumerate(stars)} | {"all": set(range(12))}
    books = {}
    for power in (0, 1):
        routes = layout["guides"][power]
        directions = {int(u): v for u, v in layout["tree"].items()} | {clock: w}
        ready = base.hand.copy()
        for route in routes:
            for u, v in zip(route, route[1:]):
                assert directions.setdefault(u, v) == v
        for u, v in directions.items():
            ready[u] = base.near[u].tolist().index(v)
        for first in ("0", str(anti), "all"):
            for second, open_second in menu.items():
                stock = base.stock.copy()
                stock[w] = 0
                for j, (inlet, gate) in enumerate(
                    zip(layout["inlets"], layout["gates"], strict=True)
                ):
                    stock[inlet] = int(j in menu[first])
                    stock[gate] = int(j in open_second)
                cold = Settlement(
                    replace(
                        base, hand=ready, stock=stock, mask=np.zeros_like(base.mask)
                    )
                ).advance()
                assert cold.settled and not (cold.debit + cold.credit).any()
                for v in range(-1, 12):
                    source = [] if v < 0 else [layout["sources"][v]]
                    trial = reserve(cold, [*source, clock])
                    advance_reserved(trial, source)
                    assert trial.settled and trial.credit[w] <= 1
                    assert not (trial.debit[clock] or trial.credit[clock])
                    before = int(trial.credit.sum())
                    advance_reserved(trial, [clock], limit=0)
                    while not trial.debit[clock]:
                        trial.advance(limit=1)
                    assert (
                        trial.credit.sum() == before + 1 and not trial.stock[base.sink]
                    )
                    entries = {}
                    for i in np.flatnonzero(trial.credit + trial.debit):
                        u = int(i)
                        assert old["rosters"][str(u)] == [
                            base.near[u].tolist(),
                            base.priority[u].tolist(),
                        ]
                        entries[str(u)] = trial.words(u).tobytes().hex()
                    books[f"{power}/{first}/{second}/{v}"] = entries
    return books


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create the archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Both stages, the rotated guide, direct controls and blanks reproduce.")
